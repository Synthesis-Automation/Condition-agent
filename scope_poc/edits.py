"""Recognize exact, small substrate changes and measure conditional effects."""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import median

from rdkit import Chem

from .screens import SWING, read_cells


def _variant(mol: Chem.Mol, pos: int, element: int, hydrogen: int = 0) -> str:
    alt = Chem.RWMol(mol)
    atom = alt.GetAtomWithIdx(pos)
    if not element:
        alt.RemoveAtom(pos)
        # A marked bracket atom carries explicit hydrogens.
        parent = alt.GetAtomWithIdx(hydrogen - int(hydrogen > pos))
        if parent.GetNoImplicit():
            parent.SetNumExplicitHs(parent.GetNumExplicitHs() + 1)
    else:
        atom.SetAtomicNum(element)
        atom.SetNumExplicitHs(int(element == 6))
    if Chem.SanitizeMol(alt, catchErrors=True):
        return ""
    Chem.AssignStereochemistry(alt, cleanIt=True, force=True)
    return Chem.MolToSmiles(alt)


@lru_cache(maxsize=40000)
def parents(marked: str) -> tuple[tuple[str, str], ...]:
    """Generate an exact simpler graph and an oriented edit. Never generate an outcome."""
    mol = Chem.MolFromSmiles(marked)
    (idx,) = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()]
    dist = Chem.GetDistanceMatrix(mol)[idx]
    matches = set()
    for atom in mol.GetAtoms():
        pos = atom.GetIdx()
        if (
            pos == idx
            or atom.GetFormalCharge()
            or atom.GetIsotope()
            or atom.GetNumRadicalElectrons()
        ):
            continue
        if (
            atom.GetIsAromatic()
            and atom.GetSymbol() == "N"
            and atom.GetDegree() == 2
            and not atom.GetTotalNumHs()
        ):
            matches.add((_variant(mol, pos, 6), f"aromatic CH to N, distance {int(dist[pos])}"))
        if atom.GetDegree() != 1 or atom.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE:
            continue
        parent = atom.GetNeighbors()[0]
        if parent.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        element = atom.GetSymbol()
        if element == "I":
            matches.add((_variant(mol, pos, 35), f"Br to I, distance {int(dist[pos])}"))
        if element in ("Br", "I"):
            matches.add((_variant(mol, pos, 17), f"Cl to {element}, distance {int(dist[pos])}"))
        label = {"C": "Me", "N": "NH2", "O": "OH", "F": "F", "Cl": "Cl", "Br": "Br", "I": "I"}.get(
            element
        )
        if label and parent.GetSymbol() in ("C", "N", "O"):
            d = int(dist[parent.GetIdx()])
            name = parent.GetSymbol() + ("(ar)" if parent.GetIsAromatic() else "")
            matches.add(
                (_variant(mol, pos, 0, parent.GetIdx()), f"{name}-H to {label}, distance {d}")
            )
    return tuple(sorted((k, v) for k, v in matches if k))


def find_matches(members: dict[str, dict]) -> list[tuple[str, str, str]]:
    """Keep only observed endpoints with one unambiguous change type and direction."""
    result = defaultdict(set)
    for target in members:
        for original, label in parents(target):
            if original in members and original != target:
                result[original, target].add(label)
    return [(x, y, next(iter(labels))) for (x, y), labels in result.items() if len(labels) == 1]


def _process(batch: dict, meta: dict, out: list) -> None:
    for x, y, label in find_matches(batch):
        a, b = batch[x], batch[y]
        measured = all(t["y"] is not None and not t.get("conflict") for t in (a, b))
        out.append(
            dict(
                meta,
                original=x,
                changed=y,
                change=label,
                before=a,
                after=b,
                delta=b["y"] - a["y"] if measured else None,
            )
        )


def extract(root: Path) -> list:
    """Hold the observed partner and recipe constant, including the publication for catalog rows."""
    out = []
    cells = read_cells(root / "cells.json")
    for var, fixed in (("aryl", "amine"), ("amine", "aryl")):
        groups = defaultdict(dict)
        for c in cells:
            groups[c.source, c.axis(fixed), c.recipe][c.axis(var)] = dict(
                y=c.y, conflict=c.conflict, lines=[i for i, _ in c.readings]
            )
        for (src, partner, recipe), group in groups.items():
            if len(group) >= 2:
                _process(group, dict(source=src, side=var, partner=partner, recipe=recipe), out)
    for s in json.loads((root / "exact.json").read_text(encoding="utf-8")):
        members = {v["marked"]: v for v in s["members"]}
        meta = {k: v for k, v in s.items() if k != "members"}
        meta.update(partner=meta.pop("fixed"), side="catalog")
        _process(members, meta, out)
    return out


def describe(pairs: list[dict]) -> list[dict]:
    """Give each distinct structural swap equal weight regardless of screen density."""
    grouped = defaultdict(list)
    for p in pairs:
        grouped[p["source"], p["side"], tuple(p.get("edits", ())), p["change"]].append(p)
    results = []
    for (src, side, edits, change), values in grouped.items():
        by_pair = defaultdict(list)
        measured = [p for p in values if p["delta"] is not None]
        for p in measured:
            by_pair[p["original"], p["changed"]].append(p["delta"])
        deltas = [median(v) for v in by_pair.values()]
        repeated = [v for v in by_pair.values() if len(v) >= 2]
        results.append(
            dict(
                source=src,
                side=side,
                edits=edits,
                change=change,
                n=len(values),
                measured=len(measured),
                structures=len(deltas),
                partners=len({p["partner"] for p in measured}),
                references=len({p["ref"] for p in measured if "ref" in p}),
                median=median(deltas) if deltas else None,
                repeated=len(repeated),
                reversals=sum(min(v) <= -SWING and max(v) >= SWING for v in repeated),
                large_drop=sum(v <= -SWING for v in deltas),
                large_gain=sum(v >= SWING for v in deltas),
            )
        )
    return sorted(results, key=lambda x: -x["structures"])


def run(root: Path) -> None:
    """Write all traceable comparisons and a small summary by structural change."""
    pairs = extract(root)
    (root / "pairs.json").write_text(json.dumps(pairs), encoding="utf-8")
    (root / "edits.json").write_text(json.dumps(describe(pairs), indent=2), encoding="utf-8")
    print(Counter(p["source"] for p in pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
