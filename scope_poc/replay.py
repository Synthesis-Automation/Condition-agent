"""Independently replay catalog single joins with the exact listed bond losses."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path

import orjson
from rdkit import Chem

from .graph import molecule
from .series import summarize


@lru_cache(maxsize=30000)
def _options(marked: str, tokens: tuple[str, ...]) -> tuple:
    mol = Chem.MolFromSmiles(marked)
    (center,) = [a for a in mol.GetAtoms() if a.GetAtomMapNum()]
    i = center.GetIdx()
    mol.GetAtomWithIdx(i).SetAtomMapNum(0)
    if center.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
        return ()
    result = []
    hydrogen = f"hydrogen_change:{center.GetSymbol()}-H:SINGLE>NONE"
    if hydrogen in tokens and center.GetNumExplicitHs():
        h = Chem.RWMol(mol)
        h.GetAtomWithIdx(i).SetNumExplicitHs(center.GetNumExplicitHs() - 1)
        result.append((h, i, hydrogen))
    for bond in center.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        atom = bond.GetOtherAtom(center)
        labels = sorted((center.GetSymbol(), atom.GetSymbol()))
        token = f"broken:{'-'.join(labels)}:SINGLE>NONE"
        if token not in tokens:
            continue
        cut = Chem.RWMol(mol)
        cut.RemoveBond(i, atom.GetIdx())
        mapping = []
        fragments = Chem.GetMolFrags(
            cut, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=mapping
        )
        for frag, ids in zip(fragments, mapping):
            if i in ids:
                result.append((frag, ids.index(i), token))
    return tuple(result)


def replay(row: dict) -> str:
    """Require a single reconstruction from the anchored substrates, including stereo."""
    tokens = tuple(t for t in row["edits"] if not t.startswith("formed:"))
    if len(tokens) != 2 or not any(
        t.startswith("formed:") and t.endswith(">SINGLE") for t in row["edits"]
    ):
        return "outside_replay"
    a, b = [x[1]["marked"] for x in row["anchors"]]
    expected = molecule(row["rxn"].split(">")[-1])
    target = Chem.MolToSmiles(expected)
    if len(Chem.GetMolFrags(expected)) != 1:
        return "multiple_products"
    matches = 0
    for (x, i, u), (y, j, v) in product(_options(a, tokens), _options(b, tokens)):
        if (
            sorted([u, v]) != sorted(tokens)
            or x.GetNumAtoms() + y.GetNumAtoms() != expected.GetNumAtoms()
        ):
            continue
        joined = Chem.RWMol(Chem.CombineMols(x, y))
        joined.AddBond(i, x.GetNumAtoms() + j, Chem.BondType.SINGLE)
        if Chem.SanitizeMol(joined, catchErrors=True):
            continue
        Chem.AssignStereochemistry(joined, cleanIt=True, force=True)
        matches += int(Chem.MolToSmiles(joined) == target)
    return "ambiguous" if matches > 1 else "exact" if matches == 1 else "unresolved"


def _audit(path: Path) -> Counter:
    counts = Counter()
    with path.open("rb") as stream, path.with_suffix(".exact").open("wb") as dest:
        for line in stream:
            row = orjson.loads(line)
            status = replay(row)
            counts[status] += 1
            if status == "exact":
                dest.write(line)
    return counts


def run(root: Path) -> None:
    """Rebuild the series inventory using only exact product replays."""
    parts = [root / f"part{i}.jsonl" for i in range(3)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        stats = sum(pool.map(_audit, parts), Counter())
    records = []
    for part in parts:
        with part.with_suffix(".exact").open("rb") as stream:
            records.extend(orjson.loads(line) for line in stream)
    report = dict(replay=stats, sources={})
    out = []
    for src in sorted({r["src"] for r in records}):
        rr = sorted((r for r in records if r["src"] == src), key=lambda r: r["obs"])
        counts, examples = summarize(rr)
        counts["accepted"] = len(rr)
        report["sources"][src] = counts
        out.extend(dict(x, source=src) for x in examples)
    (root / "exact.json").write_bytes(orjson.dumps(out))
    (root / "replay.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
