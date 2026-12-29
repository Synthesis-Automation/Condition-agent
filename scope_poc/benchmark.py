"""Grouped cross-validation on both dense arms of the Merck assay matrix."""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from rdkit import DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from sklearn.ensemble import RandomForestRegressor
from sklearn.feature_extraction import DictVectorizer
from sklearn.model_selection import GroupKFold

from .graph import environment, molecule, scaffold
from .screens import SWING, Cell, read_cells

SEED = 2912
METHODS = ("median", "nearest", "knn5", "fingerprint", "shared", "conditional")


@lru_cache(maxsize=5000)
def _fp(smiles: str) -> object:
    return GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(molecule(smiles))


def panels(cells: list[Cell], side: str) -> list[tuple[str, str, str, float, int]]:
    """One variable substrate and one fixed anchored partner, single recipe only."""
    data = [c for c in cells if c.source == "Merck 2025" and not c.conflict]
    if len({c.recipe for c in data}) != 1:
        raise ValueError("Expected one listed Merck recipe")
    other = "amine" if side == "aryl" else "aryl"
    counts = Counter(c.axis(other) for c in data)
    return [
        (getattr(c, side).smiles, c.axis(side), c.axis(other), c.y, c.readings[0][0])
        for c in data
        if counts[c.axis(other)] >= 100
    ]


def splits(groups: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    """Never split a variable molecule or scaffold across train and test."""
    return list(GroupKFold(n_splits=5).split(groups, groups=groups))


def _forest(x: np.ndarray, y: np.ndarray, test: np.ndarray) -> np.ndarray:
    return (
        RandomForestRegressor(
            n_estimators=100, random_state=SEED, n_jobs=2, min_samples_leaf=4, max_features=0.7
        )
        .fit(x, y)
        .predict(test)
    )


def predict(panel: list[tuple], group: str) -> list[dict]:
    """Estimate held-out yields with an additive or partner-dependent response."""
    molecules, marked, partners, outcomes, lines = zip(*panel)
    ids, fixed, y = np.array(molecules), np.array(partners), np.array(outcomes)
    scaf = {s: scaffold(s) for s in set(ids)}
    groups = ids if group == "molecule" else np.array([scaf[s] for s in ids])
    features = [environment(m) for m in marked]
    fingerprints = [{str(k): 1 for k in _fp(s).GetOnBits()} for s in ids]
    output = []
    for fold, (train, test) in enumerate(splits(groups)):
        assert set(ids[train]).isdisjoint(ids[test])
        result = {k: np.zeros(len(y)) for k in METHODS}
        offsets = np.zeros(len(y))
        for partner in sorted(set(fixed)):
            neighbors = train[fixed[train] == partner]
            offsets[fixed == partner] = np.mean(y[neighbors])
            queries = test[fixed[test] == partner]
            result["median"][queries] = np.median(y[neighbors])
            fps = [_fp(ids[i]) for i in neighbors]
            for i in queries:
                sim = np.asarray(DataStructs.BulkTanimotoSimilarity(_fp(ids[i]), fps))
                for k, method in ((1, "nearest"), (5, "knn5")):
                    threshold = np.partition(sim, -k)[-k]
                    result[method][i] = np.median(y[neighbors[sim >= threshold]])
        for method in ("fingerprint", "shared", "conditional"):
            vector = DictVectorizer(sparse=False)
            inputs = fingerprints if method == "fingerprint" else features
            if method != "shared":
                inputs = [dict(x, partner=p) for x, p in zip(inputs, fixed)]
            x = vector.fit_transform([inputs[i] for i in train])
            xt = vector.transform([inputs[i] for i in test])
            # Learn within-partner deviations. Only conditional models see partner identity.
            yhat = offsets[test] + _forest(x, (y - offsets)[train], xt)
            result[method][test] = np.clip(yhat, 0, 100)
        for i in test:
            output.append(
                dict(
                    line=lines[i],
                    substrate=ids[i],
                    partner=fixed[i],
                    fold=fold,
                    group=groups[i],
                    y=y[i],
                    **{k: pred[i] for k, pred in result.items()},
                )
            )
    return output


def metrics(rows: list[dict]) -> dict:
    """Summarize paired error, ranking within fold and uncertainty over held-out groups."""
    y = np.array([r["y"] for r in rows])
    pred = np.array([[r[k] for k in METHODS] for r in rows])
    errors = abs(pred - y[:, None])
    clusters = defaultdict(list)
    contexts = defaultdict(list)
    for i, row in enumerate(rows):
        clusters[row["group"]].append(i)
        contexts[row["fold"], row["partner"]].append(i)
    rng = np.random.default_rng(SEED)
    sums = np.array([errors[idx].sum(0) for idx in clusters.values()])
    sizes = np.array([len(idx) for idx in clusters.values()])
    draw = rng.integers(len(sizes), size=(1000, len(sizes)))
    boot = sums[draw].sum(1) / sizes[draw].sum(1)[:, None]
    wins = []
    for idx in contexts.values():
        u, v = np.where(y[idx, None] - y[idx] >= SWING)
        delta = pred[np.array(idx)[u]] - pred[np.array(idx)[v]]
        wins.append((delta > 0) + 0.5 * (delta == 0))
    pairs = np.concatenate(wins)
    results = dict(n=len(rows), groups=len(sizes), comparisons=len(pairs), methods={})
    for j, k in enumerate(METHODS):
        diff = boot[:, j] - boot[:, -1]
        results["methods"][k] = dict(
            mae=errors[:, j].mean(),
            large=int(sum(errors[:, j] >= SWING)),
            rank=pairs[:, j].mean(),
            ci_vs_conditional=np.quantile(diff, [0.025, 0.975]).tolist(),
        )
    return results


def run(root: Path) -> None:
    """Store predictions for every test observation."""
    cells = read_cells(root / "cells.json")
    report = {}
    for side in ("aryl", "amine"):
        panel = panels(cells, side)
        for group in ("molecule", "scaffold"):
            key = side + "_" + group
            rows = predict(panel, group)
            report[key] = metrics(rows)
            (root / f"{key}.json").write_text(json.dumps(rows), encoding="utf-8")
            print(
                key, {k: round(v["mae"], 2) for k, v in report[key]["methods"].items()}, flush=True
            )
    (root / "benchmark.json").write_text(json.dumps(report, indent=2), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
