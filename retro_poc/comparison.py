"""An inspectable paired-analogue experiment on fixed, verified candidates."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from itertools import permutations
from math import prod
from typing import Any, Iterable

from rdkit import DataStructs

from core_retrosynthesis.chemistry import fingerprint

RULE = "same_template_geometric_mean.v1"
ARMS = ("original", "retained", "full", "product_only")


@dataclass(frozen=True)
class Analogue:
    """Structural proximity to a single indexed observation, irrespective of yield."""

    reaction_id: str
    product_similarity: float
    partner_similarities: tuple[float, ...]
    score: float


def _similarity(left: str, right: str) -> float:
    a, b = fingerprint(left), fingerprint(right)
    if a is None or b is None:
        raise ValueError("Invalid molecule in evidence comparison")
    return float(DataStructs.TanimotoSimilarity(a, b))


def compare_pair(
    target: str, precursors: str, reaction_id: str, product: str, inputs: str,
) -> Analogue | None:
    """Match every partner exactly once, keeping the product from that same row."""
    query = sorted(precursors.split("."))
    source = sorted(inputs.split("."))
    if len(query) != len(source) or len(query) > 3 or not all(query + source):
        return None
    matrix = [[_similarity(a, b) for b in source] for a in query]
    assignments = (tuple(matrix[i][j] for i, j in enumerate(order))
                   for order in permutations(range(len(source))))
    scores = max(assignments, key=lambda values: (prod(values), values))
    sim = _similarity(target, product)
    score = (sim * prod(scores)) ** (1 / (1 + len(scores)))
    return Analogue(reaction_id, sim, scores, score)


def eligible(candidate: dict[str, Any]) -> bool:
    """Move only fully verified candidates with no recorded compatibility flags."""
    return (
        candidate["round_trip"] == "verified_signature"
        and candidate["compatibility"] == "pass"
        and candidate.get("precursor_compatibility", "pass") == "pass"
    )


def index_support(evidence: dict[str, dict[str, Any]]) -> dict[str, list[str]]:
    """Invert only the selected evidence, never backfill from a larger library."""
    index: dict[str, list[str]] = defaultdict(list)
    for rid, row in sorted(evidence.items()):
        for tid in row["templates"]:
            index[tid].append(rid)
    return dict(index)


def _best(matches: Iterable[Analogue], *, product_only: bool = False) -> dict[str, Any] | None:
    best = min(matches, key=lambda m: (-(m.product_similarity if product_only else m.score),
                                      m.reaction_id), default=None)
    if best is None:
        return None
    result = asdict(best)
    if product_only:
        result["score"] = best.product_similarity
    return result


def evidence_for(
    target: str, candidate: dict[str, Any], index: dict[str, list[str]],
    evidence: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Expose the closest record for each comparison and account for exclusions."""
    ids = index.get(candidate["template_id"], [])
    retained = set(candidate["retained"])
    if not retained.issubset(ids):
        raise ValueError("Retained example missing from the training links")
    matches = []
    refs = set()
    sizes: Counter[int] = Counter()
    for rid in ids:
        row = evidence[rid]
        if row.get("source_transfer_blocked") or row.get("mode") == "all_inputs_fallback":
            continue
        sizes[len(row["precursors"].split("."))] += 1
        match = compare_pair(target, candidate["precursors"], rid, row["product"], row["precursors"])
        if match:
            matches.append(match)
            if row["reference"]:
                refs.add(row["reference"])
    size = len(candidate["precursors"].split("."))
    return {
        "eligible": eligible(candidate),
        "precursor_count": size,
        "observed_counts": dict(sorted(sizes.items())),
        "count_mismatch": bool(sizes) and size not in sizes,
        "linked": len(ids), "compared": len(matches), "known_references": len(refs),
        "retained": _best(m for m in matches if m.reaction_id in retained),
        "full": _best(matches), "product_only": _best(matches, product_only=True),
    }


def ordering(details: list[dict[str, Any]], arm: str) -> list[int]:
    """Keep the original slots for warnings and unavailable comparisons."""
    if arm not in ARMS:
        raise ValueError(f"Unknown comparison arm {arm}")
    order = list(range(len(details)))
    if arm != "original":
        slots = [i for i in order if details[i]["eligible"] and details[i][arm] is not None]
        ranked = sorted(slots, key=lambda i: -details[i][arm]["score"])
        for slot, i in zip(slots, ranked, strict=True):
            order[slot] = i
    return order
