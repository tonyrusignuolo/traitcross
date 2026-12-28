# traitcross

Look up a few simple inherited traits in whole-genome VCF files, and estimate them for two
people's children.

> For curiosity and learning only. This is not medical advice, a clinical test, or a
> carrier screen.

## Quick start

Needs Python 3.10+ on Linux or macOS. Try it on the two made-up genomes in `examples/`:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e .
traitcross examples/example_a.vcf examples/example_b.vcf --assume-ref
```

Part of the output:

```text
Earwax type (ABCC11)  [confidence: high]
  Parent A: wet (carries dry)
    rs17822931 C/T
  Parent B: wet (carries dry)
    rs17822931 C/T
  Children: 25% wet; 50% wet (carries dry); 25% dry
```

## Using your own files

```bash
tabix -p vcf me.vcf.gz          # once, if there is no .tbi file
traitcross me.vcf.gz            # one person
traitcross me.vcf.gz them.vcf.gz
```

- Files must be aligned to **GRCh38**. A header showing another build is rejected.
- Compressed files need a tabix index.
- `chr16` and `16` naming both work.
- Variants are looked up by position, so files without rsIDs work.
- Only run this on another person's genome with their permission. Everything runs locally
  and nothing is uploaded.

### `--assume-ref`

A gVCF records which regions matched the reference, so a gap means "not measured". A
variants-only VCF omits those regions, so a missing position could be either. By default
both are reported as `unknown`. Pass `--assume-ref` to treat gaps in variants-only files as
matching the reference; those genotypes are marked `*`. It has no effect on gVCFs.

## Traits

| Trait | Gene | Variants | Confidence |
|---|---|---|---|
| Red hair | MC1R | 6 strong variants | moderate |
| Earwax type | ABCC11 | rs17822931 | high |
| Lactase persistence | MCM6/LCT | rs4988235 | moderate |
| Bitter taste (PTC/PROP) | TAS2R38 | rs713598 | moderate |
| Eye color | HERC2/OCA2 | rs12913832 | rough estimate |

Positions, alleles and sources are in
[`src/traitcross/traits.json`](src/traitcross/traits.json). Copy it, edit it and pass
`--traits my-traits.json` to add your own.

## Limitations

- A few variants cannot capture traits shaped by many genes.
- Children's odds assume each parent passes on either copy of a gene with equal chance.
- For red hair, variants at two different sites are assumed to be on opposite copies of the
  gene. Phase is not checked.
- Rarer variants, insertions and deletions, and structural changes are not examined.
- Raw FASTQ/BAM files and consumer array exports are not supported.

## A lesson built into the design

An early script version of this searched by rsID. One of the input files had no rsIDs, so
every search came back empty and looked like a confident "you don't carry this". This
version matches by position, checks the reference base, and reports `unknown` when a file
cannot answer.

## Development

```bash
pip install -e '.[dev]'
ruff check . && pytest
```
