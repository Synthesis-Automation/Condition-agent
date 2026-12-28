"""Write a local interactive chemistry review with RDKit drawings for both panels."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .assays import add_assays
from .scope_rank import DEPTHS
from .scope_review import LABELS
from .scope_search import read


def draw(path: Path, smiles: str) -> str:
    """Write each structure once and load only the visible subset in the browser."""
    name = sha256(smiles.encode()).hexdigest()[:32]
    svg = path / (name + ".svg")
    if not svg.exists():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Unknown structure {smiles}")
        painter = rdMolDraw2D.MolDraw2DSVG(600, 240)
        painter.drawOptions().includeMetadata = False
        painter.DrawMolecule(mol)
        painter.FinishDrawing()
        svg.write_text(painter.GetDrawingText(), encoding="utf-8")
    return name


def dashboard(original: Path, root: Path) -> None:
    """Build the offline report after evaluation, separated from search."""
    directory = root / "structures"
    directory.mkdir(exist_ok=True)
    evidence = read(original / "evidence.json")
    add_assays(original, evidence)
    targets = read(original / "targets.json")
    split = len(targets)
    targets.extend(read(root / "replication.json")["cases"])
    arms = {arm: read(root / arm / "ranking.json")["rows"] for arm in ("baseline", "compact")}
    stats = read(root / "summary.json")
    if (root / "union/summary.json").exists():
        extra = read(root / "union/summary.json")
        arms["restored"] = read(root / "union/ranking.json")["rows"]
        for panel, report in extra.items():
            stats[panel]["metrics"].update({key: value for key, value in report["metrics"].items()
                                           if key.startswith("restored.")})
    drawings: dict[str, str] = {}
    sources: dict[str, Any] = {}
    profiles = read(root / "profiles.json")

    def diagram(smiles: str) -> str:
        if smiles not in drawings:
            drawings[smiles] = draw(directory, smiles)
        return drawings[smiles]

    def option(c: dict[str, Any], d: dict[str, Any]) -> dict[str, Any]:
        rid = next(iter(d["examples"]), None)
        if rid and rid not in sources:
            ref = evidence[rid]
            sources[rid] = dict(
                inputs=diagram(ref["precursors"]), product=diagram(ref["product"]),
                citation=ref["citation"] or ref["reference"], outcome=profiles[rid]["outcome"],
                features=profiles[rid]["profile"]["positions"],
            )
        return dict(image=diagram(c["precursors"]), tid=c["template_id"], smiles=c["precursors"],
                    level=c["level"], status=d["status"], counts=d["counts"], total=d["total"],
                    references=d.get("references", 0), positive=d.get("positive_yields", 0), rid=rid,
                    flags=[c["compatibility"], c["precursor_compatibility"], c["round_trip"]],
                    features=d["query"]["positions"] if d["query"] else [])

    cases = []
    for i, (case, result) in enumerate(zip(targets, read(root / "evaluation.json"), strict=True)):
        if case["id"] != result["id"]:
            raise ValueError("Mismatched report")
        item = dict(id=case["id"], target=diagram(case["target"]), smiles=case["target"],
                    expected=diagram(case["expected"]), source=case["source"],
                    primary_rank=result["metrics"]["compact.positions"]["rank"],
                    panel="development" if i < split else "replication")
        for arm, rows in arms.items():
            row = rows[i]
            if arm == "restored":
                hit = extra[item["panel"]]["hits"][i if i < split else i - split]
            else:
                hit = result["metrics"][arm + ".original"]["rank"]
            item[arm] = dict(hit=hit, local_order=row["orders"]["local"],
                             options=[option(c, d) for c, d in zip(row["candidates"], row["details"], strict=True)])
        cases.append(item)
        if (i + 1) % 80 == 0:
            print(i + 1, "targets", len(drawings), "drawings", flush=True)
    payload = dict(cases=cases, sources=sources, labels=LABELS, depths=DEPTHS,
                   stats=stats, merge=read(root / "merge.json"))
    page = Path(__file__).with_name("scope_dashboard.html").read_text(encoding="utf-8")
    safe = json.dumps(payload, separators=(",", ":")).replace("<", r"\u003c")
    (root / "index.html").write_text(page.replace("__STUDY__", safe), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    dashboard(args.original, args.root)
