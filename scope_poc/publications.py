"""Evaluate the transfer of a measured matched-pair effect across reference boundaries."""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import mean, median

from rdkit import Chem

from .screens import SWING


@lru_cache(maxsize=40000)
def _partner(marked: str) -> tuple:
    mol = Chem.MolFromSmiles(marked)
    (atom,) = [a for a in mol.GetAtoms() if a.GetAtomMapNum()]
    info = (
        atom.GetSymbol(),
        atom.GetTotalNumHs(),
        atom.GetFormalCharge(),
        atom.GetIsAromatic(),
        str(atom.GetHybridization()),
    )
    atom.SetAtomMapNum(0)
    return info, Chem.MolToSmiles(mol)


def hold_out(pairs: list[dict]) -> list[dict]:
    """Use one vote per external reference, excluding identical partner molecules."""
    buckets = defaultdict(list)
    for i, p in enumerate(pairs):
        if p["side"] == "catalog" and p["delta"] is not None:
            center, partner = _partner(p["partner"])
            key = p["original"], p["changed"], tuple(p["edits"]), center
            buckets[key].append((i, partner))
    rows = []
    for group in buckets.values():
        for i, partner in group:
            p = pairs[i]
            prior = defaultdict(list)
            same = defaultdict(list)
            for j, other in group:
                q = pairs[j]
                if q["ref"] == p["ref"] or partner == other:
                    continue
                prior[q["ref"]].append(q["delta"])
                if p["recipe"] == q["recipe"]:
                    same[q["ref"]].append(q["delta"])
            if prior:
                rows.append(
                    dict(
                        index=i,
                        ref=p["ref"],
                        y=p["delta"],
                        support=len(prior),
                        estimate=median(map(median, prior.values())),
                        same=median(map(median, same.values())) if same else None,
                    )
                )
    return rows


def summary(rows: list[dict], method: str = "estimate") -> dict:
    """Compare with the no-change baseline including a difficult subset."""
    if not rows:
        return {"n": 0}
    hard = [r for r in rows if abs(r["y"]) >= SWING]
    flagged = [r for r in rows if abs(r[method]) >= SWING]
    return dict(
        n=len(rows),
        references=len({r["ref"] for r in rows}),
        no_change_mae=mean(abs(r["y"]) for r in rows),
        transferred_mae=mean(abs(r["y"] - r[method]) for r in rows),
        hard=len(hard),
        flagged=len(flagged),
        hard_sign_wins=sum(
            1 if r["y"] * r[method] > 0 else 0.5 if r[method] == 0 else 0 for r in hard
        ),
        flagged_correct=sum(abs(r["y"]) >= SWING and r[method] * r["y"] > 0 for r in flagged),
    )


def run(root: Path) -> None:
    """Write all traceable contrasts and bounded cross-reference results."""
    pairs = json.loads((root / "pairs.json").read_text(encoding="utf-8"))
    rows = hold_out(pairs)
    report = dict(
        all=summary(rows),
        three=summary([r for r in rows if r["support"] >= 3]),
        same_recipe=summary([r for r in rows if r["same"] is not None], "same"),
    )
    (root / "effects.json").write_text(json.dumps(rows), encoding="utf-8")
    (root / "publications.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
