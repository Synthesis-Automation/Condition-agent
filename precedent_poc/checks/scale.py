"""Build the separate 100k literature slice and assemble the frozen 30-case panel."""

from __future__ import annotations

import argparse
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path

from ..build import build
from ..database import components
from ..sample import SOURCES, build_sample
from .paired_reference import PANEL as PAIRED
from .site_check import DATA, PANEL as ORIGINAL, _questions
from .exhaustive import CN_PANEL

OUT = DATA / "scale"
PANEL = OUT / "panel.json"
PARTS = ("scale_cn.json", "scale_suzuki_amide.json", "scale_os.json")
BLOCKS = [
    ["C21", "C22", "C23", "C24"], ["C25", "C26", "C27", "C28"],
    ["C29", "C30", "C31", "C32"], ["S5", "S6", "S7", "S8"],
    ["S9", "S10", "S11", "S12"], ["A5", "A6", "A7"], ["A8", "A9", "A10"],
    ["O1", "O2", "T1", "T2"],
]


def _panel() -> dict:
    """Check target uniqueness and the original anchored tests in both input orders."""
    cases, anchors, hashes = {}, {}, {}
    for part in PARTS:
        raw = Path(__file__).with_name(part).read_bytes()
        panel = json.loads(raw)
        hashes[part] = sha256(raw).hexdigest()
        if cases.keys() & panel["cases"].keys():
            raise ValueError("Duplicate case")
        cases.update(panel["cases"])
        anchors.update(panel["alignment"]["product_anchors"])
    if sorted(cases) != sorted(k for block in BLOCKS for k in block):
        raise ValueError("Incomplete panel")
    previous = {components(case["reaction"].split(">>")[1]) for path in (ORIGINAL, CN_PANEL, PAIRED)
                for case in json.loads(path.read_bytes())["cases"].values()}
    reverse = {}
    for key, case in cases.items():
        lhs, rhs = case["reaction"].split(">>")
        identity = components(rhs)
        if not identity or identity in previous:
            raise ValueError(f"{key} repeated or invalid target")
        previous.add(identity)
        reverse[key] = dict(case, reaction=".".join(reversed(lhs.split("."))) + ">>" + rhs)
    result = {"schema_version": "condition_development_panel.v1", "inputs": hashes,
              "purpose": "Thirty hypothetical development questions without measured outcomes.",
              "assignment": {"blocks": BLOCKS}, "alignment": {"product_anchors": anchors},
              "motif_index": panel["motif_index"], "structural_checks": panel["structural_checks"],
              "cases": cases}
    bonds = {"C": "C-N", "S": "C-C", "A": "C-N", "O": "C-O", "T": "C-S"}
    for rows in (cases, reverse):
        for question in _questions(dict(result, cases=rows)):
            if question.bond != bonds[question.key[0]]:
                raise ValueError(f"Unexpected bond for {question.key}")
    return result


def freeze(path: Path = PANEL) -> None:
    """Write a reproducible question file without replacing a different baseline."""
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(_panel(), indent=2, ensure_ascii=False) + "\n").encode()
    if path.exists() and path.read_bytes() != data:
        raise FileExistsError(path)
    if not path.exists():
        path.write_bytes(data)
    print("Frozen questions", sha256(data).hexdigest())


def make_index(workers: int = 4) -> Path:
    """Use the original seed and literature stratum, preserving the mixed pilot."""
    build_sample(output=OUT, sources=(replace(SOURCES[0], count=100_000),))
    return build(OUT, workers=workers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("panel", "build"))
    parser.add_argument("--workers", type=int, default=4)
    cmd = parser.parse_args()
    if cmd.task == "panel":
        freeze()
    else:
        print(make_index(cmd.workers))
