"""Look up two actual substrate structures without assuming they are interchangeable."""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

from rdkit import Chem

from .graph import molecule
from .screens import SWING, read_cells


def _canonical(smiles: str) -> str:
    return Chem.MolToSmiles(molecule(smiles))


def _value(member: dict) -> float | None:
    return None if member.get("conflict") else member["y"]


def _contrast(a: dict, b: dict, **context: Any) -> dict:
    x, y = _value(a), _value(b)
    delta = y - x if x is not None and y is not None else None
    if a.get("conflict") or b.get("conflict"):
        state = "conflicting_repeats"
    elif delta is None:
        state = "outcome_unavailable"
    elif min(x, y) == 0:
        state = "includes_reported_zero"
    elif abs(delta) >= SWING:
        state = "large_yield_shift"
    else:
        state = "both_positive"
    return dict(**context, before=a, after=b, delta=delta, evidence=state)


def lookup(root: Path, original: str, changed: str, partner: str | None = None) -> list[dict]:
    """Retrieve actual co-tested pairs, keeping distinct protocols, sites and sources apart."""
    first, second = _canonical(original), _canonical(changed)
    if first == second:
        raise ValueError("Two different structures required")
    fixed = _canonical(partner) if partner else None
    rows = []
    for s in json.loads((root / "exact.json").read_text(encoding="utf-8")):
        members = {v["smiles"]: v for v in s["members"]}
        if first not in members or second not in members:
            continue
        if fixed and _canonical(s["fixed"]) != fixed:
            continue
        rows.append(
            _contrast(
                members[first], members[second], **{k: v for k, v in s.items() if k != "members"}
            )
        )
    groups = defaultdict(lambda: defaultdict(list))
    for c in read_cells(root / "cells.json"):
        for var, other in ((c.amine, c.aryl), (c.aryl, c.amine)):
            if var.smiles not in (first, second) or (fixed and fixed != other.smiles):
                continue
            key = c.source, other.marked, c.recipe
            groups[key][var.smiles].append(
                dict(marked=var.marked, y=c.y, conflict=c.conflict, readings=c.readings)
            )
    for (src, anchor, recipe), group in groups.items():
        if len(group[first]) == len(group[second]) == 1:
            rows.append(
                _contrast(
                    group[first][0], group[second][0], source=src, fixed=anchor, recipe=recipe
                )
            )
    return rows


def reversals(rows: list[dict]) -> dict[str, list[tuple[int, int]]]:
    """Only call a reversal when one of the two context axes is actually fixed."""
    results = {"partner": [], "recipe": []}
    by_key = defaultdict(list)
    for i, row in enumerate(rows):
        if row["delta"] is None or abs(row["delta"]) < SWING:
            continue
        key = (
            row["source"],
            row.get("ref"),
            row["before"]["marked"],
            row["after"]["marked"],
            tuple(row.get("edits", ())),
        )
        for j in by_key[key]:
            other = rows[j]
            if other["delta"] * row["delta"] >= 0:
                continue
            if (
                other["recipe"] == row["recipe"]
                and other.get("series") == row.get("series")
                and _canonical(other["fixed"]) != _canonical(row["fixed"])
            ):
                results["partner"].append((j, i))
            if other["fixed"] == row["fixed"] and other["recipe"] != row["recipe"]:
                results["recipe"].append((j, i))
        by_key[key].append(i)
    return results


def assess(rows: list[dict]) -> dict:
    """Summarize observations without turning absence into negative chemistry."""
    flips = reversals(rows)
    numeric = [r for r in rows if r["delta"] is not None]
    if not rows:
        status = "unknown"
    elif not numeric:
        status = "no_comparable_yields"
    elif any(flips.values()):
        status = "context_reversal"
    elif any(abs(r["delta"]) >= SWING for r in numeric):
        status = "sensitive_in_observed_context"
    else:
        status = "no_large_shift_observed"
    return dict(
        status=status,
        comparisons=len(rows),
        comparable=len(numeric),
        reversal_indices=flips,
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("original")
    parser.add_argument("changed")
    parser.add_argument("--partner")
    print(json.dumps(assess(lookup(**vars(parser.parse_args()))), indent=2))
