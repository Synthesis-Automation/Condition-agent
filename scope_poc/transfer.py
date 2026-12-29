"""Cross-source stress test for transferable substrate ranking, with no recipe calibration."""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np
from rdkit import DataStructs
from sklearn.feature_extraction import DictVectorizer

from .benchmark import _forest, _fp, panels
from .graph import environment
from .screens import SWING, Cell, read_cells


def context(marked: str) -> tuple:
    """Coarse domain check for a reactive atom and its immediate neighbours."""
    return tuple(
        sorted(
            (k, v)
            for k, v in environment(marked).items()
            if k.startswith("adjacent_") or k in ("aromatic", "site_H")
        )
    )


def _scores(cells: list[Cell], side: str, targets: dict[str, str]) -> dict[str, dict]:
    panel = panels(cells, side)
    by_fixed = defaultdict(list)
    for _, _, partner, y, _ in panel:
        by_fixed[partner].append(y)
    by_site = defaultdict(list)
    for smi, mark, partner, y, _ in panel:
        by_site[mark, smi].append(y - mean(by_fixed[partner]))
    train, test = sorted(by_site), sorted(targets.items())
    response = np.asarray([mean(by_site[k]) for k in train])
    freq = Counter(context(m) for m, _ in train)
    fp = [_fp(s) for _, s in train]
    pred = {}
    for mode in ("environment", "fingerprint"):

        def features(pair: tuple[str, str]) -> dict:
            if mode == "environment":
                return environment(pair[0])
            return {str(k): 1 for k in _fp(pair[1]).GetOnBits()}

        vector = DictVectorizer(sparse=False)
        x = vector.fit_transform(list(map(features, train)))
        pred[mode] = _forest(x, response, vector.transform(list(map(features, test))))
    results = {}
    for i, (m, s) in enumerate(test):
        sim = np.asarray(DataStructs.BulkTanimotoSimilarity(_fp(s), fp))
        mask = sim >= np.partition(sim, -5)[-5]
        results[m] = dict(
            support=freq[context(m)],
            knn5=float(np.median(response[mask])),
            **{k: float(v[i]) for k, v in pred.items()},
        )
    return results


def _summary(rows: list[dict]) -> dict:
    by_swap = defaultdict(list)
    for r in rows:
        by_swap[r["a"], r["b"]].append(r)
    result = dict(comparisons=len(rows), unique_swaps=len(by_swap))
    for key in ("knn5", "environment", "fingerprint"):
        result[key] = mean(mean(r[key] for r in batch) for batch in by_swap.values())
    return result


def run(root: Path) -> None:
    """Test a shared effect on entirely different precursors at fixed external recipes."""
    cells = read_cells(root / "cells.json")
    seen = {s.smiles for c in cells if c.source == "Merck 2025" for s in (c.aryl, c.amine)}
    held = [
        c
        for c in cells
        if c.aryl.smiles not in seen and c.amine.smiles not in seen and not c.conflict
    ]
    report = {}
    for side, other in (("aryl", "amine"), ("amine", "aryl")):
        scores = _scores(cells, side, {c.axis(side): getattr(c, side).smiles for c in held})
        groups = defaultdict(list)
        for c in held:
            groups[c.source, c.axis(other), c.recipe].append(c)
        results = defaultdict(list)
        for (src, _, _), group in groups.items():
            for a, b in combinations(sorted(group, key=lambda c: c.axis(side)), 2):
                if abs(a.y - b.y) < SWING or getattr(a, side).smiles == getattr(b, side).smiles:
                    continue
                m, n = a.axis(side), b.axis(side)
                x, y = scores[m], scores[n]
                row = dict(a=m, b=n)
                for k in ("knn5", "environment", "fingerprint"):
                    row[k] = float((1 + np.sign((x[k] - y[k]) * (a.y - b.y))) / 2)
                level = "supported" if min(x["support"], y["support"]) >= 5 else "sparse"
                results[src].append(row)
                results[level].append(row)
                results["all"].append(row)
        report[side] = {key: _summary(rows) for key, rows in results.items()}
    (root / "transfer.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
