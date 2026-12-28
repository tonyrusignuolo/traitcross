"""Read the genotype at a single position from a VCF or gVCF."""

from dataclasses import dataclass
from itertools import islice
from pathlib import Path

import pysam

# Chromosome lengths that identify the genome build, for the chromosomes we query.
GRCH38_LENGTHS = {"2": 242193529, "7": 159345973, "15": 101991189, "16": 90338345}
SYMBOLIC = {"<NON_REF>", "<*>"}
MIN_DEPTH = 5


class VcfError(Exception):
    pass


@dataclass(frozen=True)
class Call:
    """Two bases at a site, or None if the file does not say."""

    bases: tuple[str, str] | None
    reason: str = ""
    assumed: bool = False


def _bare(chrom: str) -> str:
    return chrom.removeprefix("chr")


class Sample:
    def __init__(self, path: str | Path, sample: str | None = None, assume_ref: bool = False):
        self.path = str(path)
        try:
            with pysam.VariantFile(self.path) as vf:
                names = list(vf.header.samples)
                self._contigs = {_bare(c): c for c in vf.header.contigs}
                self._check_build(vf)
                self.indexed = vf.index is not None
                if not self.indexed and self.path.endswith((".gz", ".bcf")):
                    raise VcfError(f"{self.path} has no index; run: tabix -p vcf {self.path}")
                self.has_ref_records = any(
                    self._is_ref_record(r) for r in islice(vf.fetch(), 10_000)
                )
        except (OSError, ValueError) as e:
            raise VcfError(f"could not read {self.path}: {e}") from e

        if sample is None:
            if len(names) != 1:
                raise VcfError(f"{self.path} has {len(names)} samples; choose one with --sample")
            sample = names[0]
        elif sample not in names:
            raise VcfError(f"sample {sample!r} is not in {self.path}")
        self.sample = sample
        # A file with reference records says what it covered, so gaps in it stay unknown.
        self.assume_ref = assume_ref and not self.has_ref_records
        self._cache: list | None = None

    def _check_build(self, vf) -> None:
        for name, contig in vf.header.contigs.items():
            expected = GRCH38_LENGTHS.get(_bare(name))
            if expected and contig.length and contig.length != expected:
                raise VcfError(f"{self.path} is not GRCh38 (chromosome {name} length differs)")

    def _is_ref_record(self, record) -> bool:
        return not record.alts or set(record.alts) <= SYMBOLIC

    def _records(self, chrom: str, pos: int) -> list:
        """All records whose reference span covers the 1-based position."""
        with pysam.VariantFile(self.path) as vf:
            if self.indexed:
                for name in (chrom, f"chr{chrom}"):
                    try:
                        return list(vf.fetch(name, pos - 1, pos))
                    except ValueError:  # contig not present under this name
                        continue
                return []
            if self._cache is None:
                self._cache = list(vf.fetch())
        return [r for r in self._cache if _bare(r.chrom) == chrom and r.start < pos <= r.stop]

    def call(self, chrom: str, pos: int, ref: str) -> Call:
        records = self._records(chrom, pos)
        if not records:
            if self.assume_ref:
                return Call((ref, ref), assumed=True)
            return Call(None, "no record")

        alts: list[str] = []
        for record in records:
            data = record.samples[self.sample]
            gt = data.get("GT")
            if not gt or None in gt:
                return Call(None, "no genotype call")
            if len(gt) != 2:
                return Call(None, "not a diploid call")
            if set(record.filter.keys()) - {"PASS"}:
                return Call(None, "failed quality filter")
            depth = data.get("MIN_DP", data.get("DP"))
            if depth is not None and depth < MIN_DEPTH:
                return Call(None, "low read depth")

            offset = pos - record.pos
            if offset == 0 and record.ref[0].upper() != ref:
                return Call(None, "reference base mismatch (wrong genome build?)")
            for index in gt:
                if index == 0:
                    continue
                alt = record.alleles[index]
                # Only same-length substitutions tell us the base at this position.
                if alt in SYMBOLIC or alt == "*" or len(alt) != len(record.ref):
                    return Call(None, "overlapping indel or symbolic allele")
                base = alt[offset].upper()
                if base != ref:
                    alts.append(base)

        if len(alts) > 2:
            return Call(None, "conflicting records")
        first, second = ([ref] * (2 - len(alts)) + alts)
        return Call((first, second))
