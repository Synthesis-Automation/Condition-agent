"""Learn inspectable scope associations within measured partner strata."""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean, median

import numpy as np
from sklearn.model_selection import GroupKFold

from .benchmark import panels
from .graph import environment, scaffold
from .screens import Cell, read_cells

MIN_GROUP = 10
CUTOFF = 20


def flags(marked: str) -> frozenset[str]:
    """A fixed vocabulary of interpretable binary environment descriptors."""
    features = environment(marked)
    labels = {
        k
        for k, v in features.items()
        if v and not k.startswith("d1_") and k not in ("site_H", "ring_size", "size")
    }
    if features["site_H"] >= 2:
        labels.add("site_H_ge_2")
    if features["ring_size"] == 5:
        labels.add("five_member_ring")
    return frozenset(labels)


def _effect(data: list[tuple], feature: str) -> dict | None:
    present = [v for f, v in data if feature in f]
    absent = [v for f, v in data if feature not in f]
    if min(len(present), len(absent)) < MIN_GROUP:
        return None
    a = sum(v >= CUTOFF for v in present)
    b = sum(v >= CUTOFF for v in absent)
    return dict(
        present=[a, len(present)],
        absent=[b, len(absent)],
        difference=100 * (a / len(present) - b / len(absent)),
    )


def learn(panel: list[tuple]) -> dict:
    """Rank features on the discovery half only and check the same partners on unseen scaffolds."""
    groups = np.array([scaffold(row[0]) for row in panel])
    discover, validate = next(GroupKFold(n_splits=2).split(groups, groups=groups))
    train, test = defaultdict(list), defaultdict(list)
    for indices, batch in ((discover, train), (validate, test)):
        for i in indices:
            _, marked, partner, y, _ = panel[i]
            batch[partner].append((flags(marked), y))
    candidates = sorted({f for data in train.values() for feats, _ in data for f in feats})
    scored = []
    for feature in candidates:
        evidence = []
        for partner, data in train.items():
            first = _effect(data, feature)
            if first is not None:
                evidence.append(dict(partner=partner, discovery=first))
        if len(evidence) >= 2:
            effect = median(r["discovery"]["difference"] for r in evidence)
            scored.append(dict(feature=feature, discovery=effect, strata=evidence))
    scored.sort(key=lambda d: -abs(d["discovery"]))
    for item in scored:
        checks = []
        for row in item["strata"]:
            check = _effect(test[row["partner"]], item["feature"])
            row["validation"] = check
            if check:
                checks.append(check["difference"])
        item["validation"] = median(checks) if len(checks) >= 2 else None
        item["directions_agree"] = sum(d * item["discovery"] > 0 for d in checks)
        item["checked"] = len(checks)
    return dict(
        discovery_scaffolds=len(set(groups[discover])),
        validation_scaffolds=len(set(groups[validate])),
        ranked=scored,
    )


def check_external(cells: list[Cell]) -> dict:
    """Compare aryl bromide contrasts using fixed recipes and amines across panels."""
    seen = {s.smiles for c in cells if c.source == "Merck 2025" for s in (c.aryl, c.amine)}
    panel = panels(cells, "aryl")
    groups = [scaffold(row[0]) for row in panel]
    _, test = next(GroupKFold(n_splits=2).split(groups, groups=groups))
    validation = {panel[i][-1] for i in test}
    grouped = defaultdict(list)
    for cell in cells:
        if cell.conflict:
            continue
        if cell.source == "Merck 2025":
            if cell.readings[0][0] not in validation:
                continue
        elif cell.aryl.smiles in seen or cell.amine.smiles in seen:
            continue
        if "adjacent_Br" in flags(cell.aryl.marked):
            grouped[cell.source, cell.amine, cell.recipe].append(cell)
    swaps = defaultdict(lambda: defaultdict(list))
    for (src, _, _), batch in grouped.items():
        for a, b in combinations(batch, 2):
            if a.aryl.smiles == b.aryl.smiles:
                continue
            x, y = ("branched_neighbor" in flags(c.aryl.marked) for c in (a, b))
            if x == y:
                continue
            high, low = (a, b) if x else (b, a)
            swaps[src][high.aryl.marked, low.aryl.marked].append(
                int(high.y >= CUTOFF) - int(low.y >= CUTOFF)
            )
    return {
        src: dict(
            distinct=len(group),
            n=sum(map(len, group.values())),
            change=100 * mean(map(mean, group.values())),
        )
        for src, group in swaps.items()
    }


def run(root: Path) -> None:
    """Retain numerator, denominator and effect per partner, including reversals."""
    cells = read_cells(root / "cells.json")
    report = {side: learn(panels(cells, side)) for side in ("aryl", "amine")}
    external = check_external(cells)
    (root / "external.json").write_text(json.dumps(external, indent=2), encoding="utf-8")
    (root / "features.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    for side, data in report.items():
        print(
            side,
            len(data["ranked"]),
            [{k: v for k, v in item.items() if k != "strata"} for item in data["ranked"][:4]],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
