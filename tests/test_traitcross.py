from pathlib import Path

import pysam
import pytest

from traitcross.cli import main
from traitcross.traits import genotype, load_traits, offspring
from traitcross.vcf import Sample, VcfError

EXAMPLES = Path(__file__).parents[1] / "examples"
TRAITS = {t["id"]: t for t in load_traits()}


def make_vcf(tmp_path, rows, chrom="16", length=90338345, index=False):
    """rows: (pos, ref, alt, filter, info, format, sample)"""
    path = tmp_path / "t.vcf"
    header = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=FAIL,Description="x">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="x">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="x">',
        f"##contig=<ID={chrom},length={length}>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS",
    ]
    body = [
        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{flt}\t{info}\t{fmt}\t{value}"
        for pos, ref, alt, flt, info, fmt, value in rows
    ]
    path.write_text("\n".join(header + body) + "\n")
    if index:
        return pysam.tabix_index(str(path), preset="vcf")
    return path


def row(pos, ref, alt, gt="0/1", flt="PASS", info=".", depth=30):
    return (pos, ref, alt, flt, info, "GT:DP", f"{gt}:{depth}")


@pytest.mark.parametrize("index", [False, True])
@pytest.mark.parametrize("chrom", ["16", "chr16"])
def test_finds_variant_by_position_without_rsid(tmp_path, chrom, index):
    path = make_vcf(tmp_path, [row(48224287, "C", "T", "1/1")], chrom=chrom, index=index)
    assert Sample(path).call("16", 48224287, "C").bases == ("T", "T")


def test_missing_position_is_unknown_unless_assumed(tmp_path):
    path = make_vcf(tmp_path, [row(100, "A", "G")])
    assert Sample(path).call("16", 48224287, "C").bases is None
    assumed = Sample(path, assume_ref=True).call("16", 48224287, "C")
    assert assumed.bases == ("C", "C") and assumed.assumed


@pytest.mark.parametrize("index", [False, True])
def test_reference_block_counts_and_gaps_stay_unknown(tmp_path, index):
    block = row(1000, "A", ".", "0/0", info="END=2000")
    sample = Sample(make_vcf(tmp_path, [block], index=index), assume_ref=True)
    assert sample.call("16", 1500, "C").bases == ("C", "C")
    assert sample.call("16", 3000, "C").bases is None


@pytest.mark.parametrize(
    "bad",
    [
        row(500, "C", "T", flt="FAIL"),
        row(500, "C", "T", depth=2),
        row(500, "C", "T", gt="./."),
        row(499, "AC", "A"),  # deletion covering the site
        row(500, "G", "T"),  # reference base disagrees
    ],
)
def test_unreliable_records_are_unknown(tmp_path, bad):
    path = make_vcf(tmp_path, [bad])
    assert Sample(path, assume_ref=True).call("16", 500, "C").bases is None


def test_split_multiallelic_records(tmp_path):
    path = make_vcf(tmp_path, [row(500, "C", "T"), row(500, "C", "G")])
    assert sorted(Sample(path).call("16", 500, "C").bases) == ["G", "T"]


def test_rejects_other_genome_build(tmp_path):
    path = make_vcf(tmp_path, [], length=90354753)  # GRCh37 chromosome 16
    with pytest.raises(VcfError, match="not GRCh38"):
        Sample(path)


@pytest.mark.parametrize(
    "a,b,expected",
    [(0, 0, (1, 0, 0)), (1, 1, (0.25, 0.5, 0.25)), (2, 0, (0, 1, 0)), (2, 1, (0, 0.5, 0.5))],
)
def test_offspring(a, b, expected):
    assert offspring(a, b) == expected


def test_examples_combine_variants_at_different_sites():
    a = Sample(EXAMPLES / "example_a.vcf", assume_ref=True)
    b = Sample(EXAMPLES / "example_b.vcf", assume_ref=True)
    assert genotype(TRAITS["red_hair"], a).copies == 1
    assert genotype(TRAITS["red_hair"], b).copies == 1


def test_cli(capsys):
    files = [str(EXAMPLES / f"example_{x}.vcf") for x in "ab"]
    assert main([*files, "--assume-ref"]) == 0
    assert "25% red hair likely" in capsys.readouterr().out


def test_cli_reports_missing_file(capsys):
    assert main(["nope.vcf"]) == 1
    assert "error:" in capsys.readouterr().err


def test_compressed_file_needs_index(tmp_path):
    path = tmp_path / "t.vcf.gz"
    pysam.tabix_compress(str(make_vcf(tmp_path, [row(500, "C", "T")])), str(path))
    with pytest.raises(VcfError, match="tabix"):
        Sample(path)
