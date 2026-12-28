"""Command-line interface."""

import argparse
import sys

import pysam

from .traits import genotype, load_traits, phenotype_odds
from .vcf import Sample, VcfError

DISCLAIMER = "For curiosity and learning only. Not medical advice or a clinical test."


def _describe(trait: dict, result) -> str:
    parts = []
    for site in trait["sites"]:
        call = result.calls[site["rsid"]]
        if call.bases:
            text = "/".join(call.bases) + ("*" if call.assumed else "")
        else:
            text = f"unknown ({call.reason})"
        parts.append(f"{site['rsid']} {text}")
    return ", ".join(parts)


def report(traits: list[dict], people: list[Sample]) -> str:
    labels = ["Parent A", "Parent B"] if len(people) == 2 else ["Result"]
    lines = []
    assumed = False
    for trait in traits:
        lines.append(f"\n{trait['name']}  [confidence: {trait['confidence']}]")
        results = [genotype(trait, p) for p in people]
        for label, result in zip(labels, results, strict=True):
            summary = "unknown" if result.copies is None else trait["phenotypes"][result.copies]
            lines.append(f"  {label}: {summary}")
            lines.append(f"    {_describe(trait, result)}")
            if result.warning:
                lines.append(f"    note: {result.warning}")
            assumed = assumed or any(c.assumed for c in result.calls.values())
        if len(results) == 2:
            a, b = (r.copies for r in results)
            if a is None or b is None:
                lines.append("  Children: unknown (a parent's genotype is missing)")
            else:
                odds = phenotype_odds(trait, a, b)
                text = "; ".join(f"{p:.0%} {label}" for label, p in odds.items())
                lines.append(f"  Children: {text}")
        lines.append(f"  {trait['note']}")
    if assumed:
        lines.append("\n* no record in the file, so assumed to match the reference genome")
    lines.append(f"\n{DISCLAIMER}")
    return "\n".join(lines).lstrip("\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="traitcross", description=__doc__)
    parser.add_argument("vcf", help="GRCh38 VCF or gVCF for one person")
    parser.add_argument("partner", nargs="?", help="second VCF, to estimate traits for children")
    parser.add_argument("--sample", action="append", help="sample name (repeat once per file)")
    parser.add_argument(
        "--assume-ref",
        action="store_true",
        help="in variants-only files, treat a missing position as matching the reference",
    )
    parser.add_argument("--traits", help="use a custom trait definition file")
    args = parser.parse_args(argv)

    pysam.set_verbosity(1)  # errors only; vendor headers often trigger warnings
    paths = [p for p in (args.vcf, args.partner) if p]
    names = args.sample or []
    try:
        people = [
            Sample(path, names[i] if i < len(names) else None, args.assume_ref)
            for i, path in enumerate(paths)
        ]
        print(report(load_traits(args.traits), people))
    except (VcfError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    return 0
