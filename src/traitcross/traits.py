"""Trait definitions and the inheritance arithmetic."""

import json
from dataclasses import dataclass
from importlib import resources
from pathlib import Path

from .vcf import Call, Sample


@dataclass(frozen=True)
class Result:
    copies: int | None  # effect alleles carried (0, 1 or 2)
    calls: dict[str, Call]
    warning: str = ""


def load_traits(path: str | Path | None = None) -> list[dict]:
    source = Path(path) if path else resources.files("traitcross") / "traits.json"
    return json.loads(source.read_text())["traits"]


def genotype(trait: dict, sample: Sample) -> Result:
    calls = {s["rsid"]: sample.call(s["chrom"], s["pos"], s["ref"]) for s in trait["sites"]}
    counts = [
        calls[s["rsid"]].bases.count(s["effect"])
        for s in trait["sites"]
        if calls[s["rsid"]].bases
    ]
    total = sum(counts)
    # Two copies settle the result even if other sites are missing.
    if total < 2 and len(counts) < len(trait["sites"]):
        return Result(None, calls)
    warning = ""
    if sum(1 for c in counts if c) > 1:
        warning = "variants at different sites are assumed to be on opposite chromosome copies"
    return Result(min(total, 2), calls, warning)


def offspring(a: int, b: int) -> tuple[float, float, float]:
    """Probability that a child has 0, 1 or 2 effect alleles, given each parent's count."""
    pa, pb = a / 2, b / 2
    return ((1 - pa) * (1 - pb), pa * (1 - pb) + pb * (1 - pa), pa * pb)


def phenotype_odds(trait: dict, a: int, b: int) -> dict[str, float]:
    odds: dict[str, float] = {}
    for label, p in zip(trait["phenotypes"], offspring(a, b), strict=True):
        if p:
            odds[label] = odds.get(label, 0) + p
    return odds
