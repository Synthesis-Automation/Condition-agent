"""Prospective pilot controls for step attribution and incoming N-carbonyl context."""

from __future__ import annotations

from dataclasses import dataclass, replace
from hashlib import sha256
import json
from pathlib import Path
from typing import Mapping

from rdkit import Chem

from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from reactive_taxonomy.reaction_graph import build_reaction_graph

from ..database import components
from ..sites import _SiteQuery
from .paired import _read
from .refine_controls import _expected
from .refine_trials import _slots
from .scale import _panel as _previous
from .scale_trials import _freeze
from .site_access import _smarts
from .site_check import DATA, _Question, _questions
from .paired_reference import PANEL as PAIRED
from .site_check import PANEL as FIRST
from .exhaustive import CN_PANEL

OUT = DATA / "retention"
PANEL = OUT / "panel.json"
BLOCKS = [
    ["C33", "C35", "C37"],
    ["C34", "C36", "C38"],
    ["S13", "S14", "S15"],
    ["A11", "A12", "A13"],
]
_N_BOUND = "[#7;$([#7]-[C]=O)]"
_N_FREE = "[#7;!$([#7]-[C]=O)]"


@dataclass(frozen=True)
class Revision:
    """Two active lists and pending edits, keyed to immutable evidence in the trial ledger."""

    submitted: tuple[str, ...]
    retained: tuple[str, ...]
    pending: tuple[tuple[int, str], ...]


def revise(
    start: list[str], edits: list[tuple[int, str]], stages: Mapping[str, int | None]
) -> Revision:
    """Keep one-stage leads visible while pooled or undeclared replacements await review."""
    submitted = _slots(start, edits)
    retained = submitted.copy()
    pending = []
    for rank, candidate in sorted(edits):
        if candidate not in stages:
            raise ValueError("Missing evidence for edit")
        if (
            rank <= len(start)
            and stages[start[rank - 1]] == 1
            and stages[candidate] != 1
        ):
            retained[rank - 1] = start[rank - 1]
            pending.append((rank, candidate))
    return Revision(tuple(submitted), tuple(retained), tuple(pending))


def site_query(q: _Question, target: str) -> tuple[str, bool | None]:
    """Add the target N context to the same input endpoint, preserving the original SMARTS."""
    graph = build_reaction_graph(target)
    if not _SiteQuery.parse(_smarts(q)).matches(graph):
        raise ValueError("Local query does not cover the target edit")
    if q.bond != "C-N":
        return _smarts(q), None
    expected = _expected(graph, q)
    restriction = compile_smarts(_N_BOUND if expected else _N_FREE, validate=True)
    rhs = Chem.Mol(compile_smarts(q.patterns[2], validate=True))
    rhs.GetAtomWithIdx(0).ExpandQuery(restriction.GetAtomWithIdx(0))
    patterns = list(q.patterns)
    patterns[2] = Chem.MolToSmarts(rhs)
    query = _smarts(replace(q, patterns=tuple(patterns)))
    if not _SiteQuery.parse(query).matches(graph):
        raise ValueError("Nitrogen check rejected its own target")
    return query, expected


def panel() -> dict:
    """Verify fresh products, bidirectional partner order and matched precursor controls."""
    cases, anchors, hashes = {}, {}, {}
    for name in ("retention_cn.json", "retention_other.json"):
        raw = Path(__file__).with_name(name).read_bytes()
        part = json.loads(raw)
        hashes[name] = sha256(raw).hexdigest()
        if cases.keys() & part["cases"].keys():
            raise ValueError("Duplicate case")
        cases.update(part["cases"])
        anchors.update(part["alignment"]["product_anchors"])
    if set(cases) != {key for block in BLOCKS for key in block}:
        raise ValueError("Incomplete panel")
    previous = {
        components(v["reaction"].split(">>")[1])
        for p in [_previous(), *(_read(f) for f in (FIRST, CN_PANEL, PAIRED))]
        for v in p["cases"].values()
    }
    reverse = {}
    for key, v in cases.items():
        lhs, rhs = v["reaction"].split(">>")
        if not components(rhs) or components(rhs) in previous:
            raise ValueError(f"{key} repeated or invalid product")
        previous.add(components(rhs))
        reverse[key] = dict(v, reaction=".".join(reversed(lhs.split("."))) + ">>" + rhs)
    data = dict(
        schema_version="retention_panel.v1",
        definitions=hashes,
        cases=cases,
        alignment={"product_anchors": anchors},
        blocks=BLOCKS,
    )
    queries = {}
    for rows in (cases, reverse):
        for q in _questions(dict(data, cases=rows)):
            reaction = rows[q.key]["reaction"]
            strict, adjacent = site_query(q, reaction)
            info = dict(broad=_smarts(q), controlled=strict, carbonyl=adjacent)
            if info != queries.setdefault(q.key, info):
                raise ValueError("Changed query after reversing partners")
    for a, b in zip(BLOCKS[0], BLOCKS[1], strict=True):
        if queries[a]["broad"] != queries[b]["broad"] or (
            queries[a]["carbonyl"],
            queries[b]["carbonyl"],
        ) != (False, True):
            raise ValueError("Invalid matched controls")
        for key, other in ((a, b), (b, a)):
            graph = build_reaction_graph(cases[other]["reaction"])
            if _SiteQuery.parse(queries[key]["controlled"]).matches(graph):
                raise ValueError("Matched control did not distinguish partners")
    return dict(data, queries=queries)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    _freeze(PANEL, panel())
    print(sha256(PANEL.read_bytes()).hexdigest())
