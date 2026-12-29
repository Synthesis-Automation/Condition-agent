"""Create a standalone offline evidence viewer with anchored RDKit drawings."""

from __future__ import annotations

import argparse
import json
from base64 import b64encode
from functools import lru_cache
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from condition_recommender.processed_catalog import ProcessedCatalog

from .query import lookup

EXAMPLES = (
    (
        "Ring nitrogen",
        "CSc1ccc(Br)cn1",
        "CSc1ncc(Br)cn1",
        "Replacing one aromatic CH with N has opposite effects with different amines. "
        "All eight comparisons use the same listed recipe.",
    ),
    (
        "Leaving group",
        "Clc1cccnc1",
        "Brc1cccnc1",
        "The same two electrophiles and the same amine give different rankings across recipes. "
        "Several condition components vary together.",
    ),
    (
        "Benzyl vs ethyl",
        "CCBr",
        "BrCc1ccccc1",
        "The five comparisons span three bond types. The first two coumarins come from one paper. "
        "Both bromides gave reported products in these cases. No general interchangeability follows.",
    ),
    (
        "Aromatic N–H",
        "c1cc[nH]c1",
        "c1cn[nH]c1",
        "One extra ring nitrogen changes the relative yields in opposite directions across recipes. "
        "A zero denotes the value in the local table.",
    ),
)


@lru_cache(maxsize=200)
def drawing(marked: str) -> str:
    """Highlight the site of bond formation."""
    mol = Chem.MolFromSmiles(marked)
    selected = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()]
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    draw = rdMolDraw2D.MolDraw2DSVG(295, 148)
    draw.drawOptions().padding = 0.11
    draw.DrawMolecule(
        mol, highlightAtoms=selected, highlightAtomColors={i: (0.50, 0.89, 0.83) for i in selected}
    )
    draw.FinishDrawing()
    return "data:image/svg+xml;base64," + b64encode(draw.GetDrawingText().encode()).decode()


def _enrich(row: dict, db: ProcessedCatalog) -> dict:
    item = dict(
        a=row["before"]["y"],
        b=row["after"]["y"],
        delta=row["delta"],
        fixed=row["fixed"],
        picture=drawing(row["fixed"]),
        source=row["source"],
    )
    if "series" in row:
        ids = row["before"]["observations"] + row["after"]["observations"]
        records = [
            db.observation(
                i, fields=["reference_identity", "condition_resolution", "time_h", "temperature_c"]
            )
            for i in ids
        ]
        first = records[0]
        item["lines"] = " · ".join(r["reaction_id"] for r in records)
        item["recipe"] = " · ".join(
            c["canonical_name"] for c in first["condition_resolution"]["components"]
        )
        item["note"] = first["reference_identity"]["normalized_citation"] + " · " + row["series"]
        item["source"] = "Literature · graph replay"
        missing = [k for k in ("time_h", "temperature_c") if first[k] is None]
        if missing:
            item["note"] += " · Missing " + ", ".join(missing)
    else:
        item["lines"] = "CSV rows " + " · ".join(
            str(i) for t in ("before", "after") for i, _ in row[t]["readings"]
        )
        item["recipe"] = " · ".join(row["recipe"][::2])
        item["note"] = "BH_HTE_Curated_Dataset_v20260219_cleaned.csv · Header is row 1"
    return item


def run(path: Path, root: Path) -> None:
    """Embed the exact local example records and benchmark summaries."""
    db = ProcessedCatalog(path)
    examples = []
    for title, a, b, text in EXAMPLES:
        rows = lookup(root, a, b)
        data = [_enrich(row, db) for row in rows]
        if title != "Benzyl vs ethyl":
            data.sort(key=lambda r: r["delta"])
        examples.append(
            dict(
                title=title,
                a=a,
                b=b,
                text=text,
                left=drawing(rows[0]["before"]["marked"]),
                right=drawing(rows[0]["after"]["marked"]),
                rows=data,
            )
        )
    payload = {
        name: json.loads((root / (name + ".json")).read_text(encoding="utf-8"))
        for name in (
            "combinations",
            "benchmark",
            "transfer",
            "publications",
            "replay",
            "features",
            "external",
        )
    }
    payload["examples"] = examples
    template = Path(__file__).with_name("report.html").read_text(encoding="utf-8")
    page = template.replace("__DATA__", json.dumps(payload).replace("<", r"\u003c"))
    (root / "index.html").write_text(page, encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("root", type=Path)
    run(**vars(parser.parse_args()))
