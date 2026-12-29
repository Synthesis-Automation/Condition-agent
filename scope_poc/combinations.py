"""Measure how often two individually supported partners work together."""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

from .screens import Cell, read_cells
from .transfer import context


def leave_one_out(cells: list[Cell], threshold: float = 20) -> list[dict]:
    """Hide the entire combination, then count evidence in its two remaining axes."""
    by_aryl, by_amine = defaultdict(list), defaultdict(list)
    clean = [c for c in cells if not c.conflict]
    for c in clean:
        by_aryl[c.source, c.recipe, c.aryl].append(c)
        by_amine[c.source, c.recipe, c.amine].append(c)
    rows = []
    for c in clean:
        x = [r for r in by_aryl[c.source, c.recipe, c.aryl] if r.amine.smiles != c.amine.smiles]
        y = [r for r in by_amine[c.source, c.recipe, c.amine] if r.aryl.smiles != c.aryl.smiles]
        if not x or not y:
            continue
        xs = [r for r in x if r.y >= threshold]
        ys = [r for r in y if r.y >= threshold]
        related = any(context(r.amine.marked) == context(c.amine.marked) for r in xs) and any(
            context(r.aryl.marked) == context(c.aryl.marked) for r in ys
        )
        rows.append(
            dict(
                source=c.source,
                line=c.readings[0][0],
                y=c.y,
                x=len(x),
                y_count=len(y),
                hits_x=len(xs),
                hits_y=len(ys),
                supported=bool(xs and ys),
                related=related,
                majority=(2 * len(xs) > len(x) and 2 * len(ys) > len(y)),
            )
        )
    return rows


def summary(rows: list[dict], threshold: float) -> dict:
    """Compare coverage and outcome frequencies on the same eligible combinations."""
    result = {}
    for src in sorted({r["source"] for r in rows}):
        batch = [r for r in rows if r["source"] == src]
        groups = {"eligible": batch}
        for key in ("supported", "related", "majority"):
            groups[key] = [r for r in batch if r[key]]
        groups["both_three"] = [r for r in batch if min(r["hits_x"], r["hits_y"]) >= 3]
        groups["majority_three"] = [r for r in groups["majority"] if min(r["x"], r["y_count"]) >= 3]
        result[src] = {
            k: dict(
                n=len(data),
                zero=sum(r["y"] == 0 for r in data),
                low=sum(0 < r["y"] < threshold for r in data),
                hit=sum(r["y"] >= threshold for r in data),
            )
            for k, data in groups.items()
        }
    return result


def run(root: Path) -> None:
    """Audit the cross-product assumption at three descriptive yield cutoffs."""
    cells = read_cells(root / "cells.json")
    report = {}
    for threshold in (10, 20, 30):
        rows = leave_one_out(cells, threshold)
        if threshold == 20:
            (root / "masked.json").write_text(json.dumps(rows), encoding="utf-8")
        report[threshold] = summary(rows, threshold)
    (root / "combinations.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(report[20])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
