"""Freeze the original library's proposed graphs for a blinded review pass."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path

from condition_recommender.corpus_io import file_sha256

from .step import analyze


def _case(row: dict) -> list[dict]:
    return [
        asdict(analyze(c["precursors"] + ">>" + row["target"], c["mapped"]))
        for c in row["candidates"]
    ]


def prepare(panel: Path, root: Path) -> None:
    """Save proposed graphs only. No expected precursors or training data here."""
    rows = json.loads(panel.read_text(encoding="utf-8"))["rows"]
    with ProcessPoolExecutor(max_workers=3) as pool:
        items = list(pool.map(_case, rows))
    counts = Counter(p["status"] for row in items for p in row)
    output = dict(panel_sha256=file_sha256(panel), counts=counts, proposals=items)
    (root / "proposals.json").write_text(json.dumps(output), encoding="utf-8")
    print(counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("root", type=Path)
    prepare(**vars(parser.parse_args()))
