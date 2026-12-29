"""Paired and crossed observations from the local coupling screen."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import median

from .graph import Site, reconstruct

SWING = 20
SOURCE = Path("knowledge_base/BH_HTE_Curated_Dataset_v20260219_cleaned.csv")


@dataclass(frozen=True)
class Cell:
    """One observed design point retaining every numeric reading and CSV line."""

    source: str
    aryl: Site
    amine: Site
    recipe: tuple[str, ...]
    readings: tuple[tuple[int, float], ...]

    @property
    def y(self) -> float:
        """Median across repeated records."""
        return median(y for _, y in self.readings)

    @property
    def conflict(self) -> bool:
        """Flag a large spread, even when the median looks ordinary."""
        ys = [y for _, y in self.readings]
        return max(ys) - min(ys) >= SWING

    def axis(self, key: str) -> str | tuple[str, ...]:
        """Get a site-specific substrate or listed recipe."""
        return self.recipe if key == "recipe" else getattr(self, key).marked


def read_cells(path: Path) -> list[Cell]:
    """Recover a locally saved set of cells."""
    return [
        Cell(
            d["source"],
            Site(**d["aryl"]),
            Site(**d["amine"]),
            tuple(d["recipe"]),
            tuple(map(tuple, d["readings"])),
        )
        for d in json.loads(path.read_text(encoding="utf-8"))
    ]


def prepare(path: Path) -> tuple[list[Cell], dict]:
    """Reject unresolved structures, unidentified additives and missing yields."""
    counts = defaultdict(Counter)
    rows = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for i, record in enumerate(csv.DictReader(stream), 2):
            s = record["Source"]
            c = counts[s]
            c["rows"] += 1
            if record["Additive_present"] != "0":
                c["unidentified_additive"] += 1
                continue
            recipe = tuple(
                record[f"{k} {v}"].strip()
                for k in ("Catalyst", "Base", "Solvent")
                for v in ("Name", "SMILES")
            )
            if any(v.lower() in ("", "empty", "na", "nan") for v in recipe):
                c["incomplete_recipe"] += 1
                continue
            try:
                y = float(record["Yield"])
                if not 0 <= y <= 100:
                    raise ValueError
            except ValueError:
                c["invalid_yield"] += 1
                continue
            try:
                pair = reconstruct(*(record[k + " SMILES"] for k in ("Aryl", "Amine", "Product")))
            except ValueError:
                pair = None
            if pair is None:
                c["unresolved_target"] += 1
                continue
            c["accepted"] += 1
            c["zero" if not y else "low_0_to_10" if y < 10 else "at_least_10"] += 1
            rows[s, *pair, recipe].append((i, y))
    cells = [Cell(*key, tuple(values)) for key, values in sorted(rows.items())]
    for cell in cells:
        c = counts[cell.source]
        c["cells"] += 1
        c["conflicts"] += int(cell.conflict)
    return cells, dict(counts)


def compare(cells: list[Cell], first: str, second: str, fixed: str) -> dict:
    """Contrast the same substrate swap across two observed settings, never impute."""
    strata = defaultdict(lambda: defaultdict(dict))
    for c in cells:
        if not c.conflict:
            strata[c.axis(fixed)][c.axis(second)][c.axis(first)] = c
    stats = Counter()
    best = None
    for groups in strata.values():
        swaps = defaultdict(list)
        for group in groups.values():
            if len(group) < 2:
                continue
            stats["series"] += 1
            stats["series_3plus"] += int(len(group) >= 3)
            for x, y in combinations(sorted(group), 2):
                a, b = group[x], group[y]
                if getattr(a, first).smiles == getattr(b, first).smiles:
                    continue
                stats["pairs"] += 1
                swaps[x, y].append((a, b))
        for matches in swaps.values():
            if len(matches) < 2:
                continue
            stats["repeated_swaps"] += 1
            reversal = False
            for (a, b), (c, d) in combinations(matches, 2):
                if second != "recipe" and getattr(a, second).smiles == getattr(c, second).smiles:
                    continue
                u, v = b.y - a.y, d.y - c.y
                stats["squares"] += 1
                if min(u, v) <= -SWING and max(u, v) >= SWING:
                    reversal = True
                    stats["reversals"] += 1
                    if best is None or abs(u - v) > best["swing"]:
                        best = dict(swing=abs(u - v), cells=[asdict(t) for t in (a, b, c, d)])
            stats["swaps_with_reversal"] += int(reversal)
    return dict(counts=stats, strongest=best)


def run(root: Path) -> None:
    """Store local observations and crossed comparisons."""
    cells, inventory = prepare(SOURCE)
    (root / "cells.json").write_text(json.dumps(list(map(asdict, cells))), encoding="utf-8")
    results = {}
    for src in inventory:
        batch = [c for c in cells if c.source == src]
        results[src] = {
            x + "_by_" + y: compare(batch, x, y, z)
            for x, y, z in (
                ("aryl", "amine", "recipe"),
                ("amine", "aryl", "recipe"),
                ("aryl", "recipe", "amine"),
                ("amine", "recipe", "aryl"),
            )
        }
    report = dict(
        version="scope.v1",
        sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        inventory=inventory,
        contrasts=results,
    )
    (root / "screens.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(inventory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
