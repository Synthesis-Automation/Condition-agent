"""Replay the development panel against one sample. These are structural hits only.

Run python -m precedent_poc.checks.site_check after building the pilot. An optional
baseline supplies visits to the same observations before production ranking.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from typing import Iterable

from rdkit import Chem

from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from reactive_taxonomy.reaction_graph import ReactionGraph, ReactionPartner, build_reaction_graph

from .. import Database, Observation

DATA = Path(__file__).resolve().parents[1] / "data"
PANEL = DATA.parents[1] / "docs/AI-native/condition_task_panel.json"
LEVELS = ("local", "electrophile_detail", "partner_detail", "either_detail", "joint")


@dataclass(frozen=True)
class _Question:
    key: str
    bond: str
    left: ReactionPartner
    right: ReactionPartner
    version: str
    patterns: tuple[str, ...]
    product_anchors: dict[int, tuple[int, int]]


@dataclass(frozen=True)
class _Hit:
    levels: tuple[str, ...]
    source: str
    reaction_smiles: str
    reference: str
    has_ingredients: bool


def _anchored(mol: Chem.Mol, smarts: str, positions: dict[int, int]) -> bool:
    """Constrain the search before RDKit removes symmetric matches or caps results."""
    opts = Chem.SubstructMatchParameters()
    opts.useChirality = True
    opts.setExtraFinalCheck(lambda _, match: all(match[i] == j for i, j in positions.items()))
    return mol.HasSubstructMatch(compile_smarts(smarts, validate=True), opts)


@dataclass(frozen=True)
class _Site:
    """Retained endpoints of a single, oriented intercomponent edit."""

    left: Chem.Mol
    right: Chem.Mol
    product: Chem.Mol
    x: int
    y: int
    px: int
    py: int

    def levels(self, question: _Question) -> tuple[str, ...]:
        """Check each motif at the very same bond, including reversed Suzuki anchors."""
        patterns = question.patterns

        def product(i: int) -> bool:
            a, b = question.product_anchors[i]
            return _anchored(self.product, patterns[i], {a: self.px, b: self.py})

        if not (_anchored(self.left, patterns[0], {0: self.x})
                and _anchored(self.right, patterns[2], {0: self.y}) and product(1)):
            return ()
        left = _anchored(self.left, patterns[5], {0: self.x}) and product(6)
        right = _anchored(self.right, patterns[3], {0: self.y}) and product(4)
        checks = (True, left, right, left or right, left and right)
        return tuple(name for name, ok in zip(LEVELS, checks, strict=True) if ok)


def _align(graph: ReactionGraph, question: _Question) -> _Site | None:
    """Use only the taxonomy's exact unique partner anchors and retained product atoms."""
    a, b = graph.partner_for(question.left), graph.partner_for(question.right)
    if not a or not b or a == b or graph.definition_version != question.version:
        return None
    pairs = []
    for edit in graph.edits:
        x, y = edit.atom_1, edit.atom_2
        p, q = edit.product_atom_1, edit.product_atom_2
        if edit.edit_type != "formed" or not (y and p and q):
            continue
        if x.component_index == b.component_index:
            x, y, p, q = y, x, q, p
        if (x.side == y.side == "reactant" and p.side == q.side == "product"
                and x.component_index == a.component_index and y.component_index == b.component_index
                and x.atom_index in a.atom_indices and y.atom_index in b.atom_indices
                and p.component_index == q.component_index):
            pairs.append((x, y, p, q))
    if len(pairs) != 1:
        return None
    x, y, p, q = pairs[0]
    product = next((c for c in graph.products if c.component_index == p.component_index), None)
    if product is None:
        return None
    return _Site(a.mol(), b.mol(), product.mol(), x.atom_index, y.atom_index, p.atom_index, q.atom_index)


def _questions(panel: dict) -> list[_Question]:
    questions = []
    for key, case in panel["cases"].items():
        graph = build_reaction_graph(case["reaction"])
        patterns = tuple(case["patterns"])
        anchors = panel["alignment"]["product_anchors"][key[0]]
        for i, pair in anchors.items():
            pattern = compile_smarts(patterns[int(i)], validate=True)
            if pattern.GetBondBetweenAtoms(*pair) is None:
                raise ValueError(f"{key} product anchors in motif {i} do not form a bond")
        partners = []
        for i in (0, 2):
            partner, = (p for p in graph.partners if any(
                _anchored(p.mol(), patterns[i], {0: a}) for a in p.atom_indices))
            partners.append(partner)
        edit, = (e for e in graph.edits if e.edit_type == "formed" and e.atom_2)
        bond = "-".join(sorted((edit.atom_1.element, edit.atom_2.element)))
        question = _Question(key, bond, *partners, graph.definition_version, patterns,
                             {int(i): tuple(pos) for i, pos in anchors.items()})
        site = _align(graph, question)
        if not site or site.levels(question) != LEVELS:
            raise ValueError(f"{key} failed its seven anchored control checks")
        questions.append(question)
    return questions


def _scan(rows: Iterable[Observation], questions: list[_Question]) -> tuple[set[str], int, Counter, dict]:
    """Read each graph once, sharing aligned components across related questions."""
    groups = defaultdict(list)
    hits = {q.key: {} for q in questions}
    for q in questions:
        groups[q.left.anchor, q.right.anchor, q.version].append(q)
    seen, unresolved, aligned = set(), 0, Counter()
    for row in rows:
        oid, graph = row.observation_id, row.graph
        if oid in seen:
            raise ValueError("Repeated observation ID")
        seen.add(oid)
        if graph.status != "resolved":
            unresolved += 1
            continue
        for group in groups.values():
            site = _align(graph, group[0])
            if site:
                for q in group:
                    aligned[q.key] += 1
                    if levels := site.levels(q):
                        hits[q.key][oid] = _Hit(levels, row.source, row.reaction_smiles,
                                                row.reference, bool(row.ingredients))
    return seen, unresolved, aligned, hits


def _baseline(data: Path, summary: dict, ids: set[str]) -> tuple[set[str], dict]:
    """Check that the optional candidate simulation covers the identical sample and panel."""
    path = data / "baseline.sqlite"
    if not path.exists():
        return set(), {}
    metadata = json.loads((data / "baseline.json").read_bytes())
    if any(metadata[k] != summary[k] for k in ("panel_sha256", "sample_sha256", "visit_cap")):
        raise ValueError("Baseline inputs differ")
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        positions = dict(db.execute("SELECT observation_id, position FROM membership"))
        if positions.keys() != ids:
            raise ValueError("Baseline observation IDs differ")
        trusted = {oid for oid, position in positions.items() if position is not None}
        visits = {key: {} for key in metadata["cases"]}
        for key, oid, visit in db.execute("SELECT case_id, observation_id, visit FROM candidates"):
            visits[key][oid] = visit
    summary["baseline_release"] = metadata["release_id"]
    return trusted, visits


def _counts(hits: dict[str, _Hit], ids: set[str]) -> dict[str, int]:
    totals = Counter(k for oid in ids & hits.keys() for k in hits[oid].levels)
    return {"pool": len(ids), **{k: totals[k] for k in LEVELS}}


def _evidence(hits: dict[str, _Hit], level: str) -> dict:
    """Keep repeated screens visible without treating strings as independent papers."""
    rows = [hit for hit in hits.values() if level in hit.levels]
    return {
        "by_source": Counter(hit.source for hit in rows),
        "distinct_reaction_smiles": len({hit.reaction_smiles for hit in rows}),
        "distinct_reference_text": len({hit.reference for hit in rows if hit.reference}),
        "with_reference_and_ingredients": sum(
            bool(hit.reference) and hit.has_ingredients for hit in rows),
    }


def evaluate(db: Database, data: Path = DATA) -> dict:
    """Compare exhaustive and accelerated anchored hits by ID and detail, before ranking."""
    panel_bytes = PANEL.read_bytes()
    panel = json.loads(panel_bytes)
    questions = _questions(panel)
    cap = panel["assignment"]["reference_search_limit"]
    ids, unresolved, aligned, results = _scan(db.reactions(), questions)
    if len(ids) != int(db.metadata["rows"]):
        raise ValueError("Incomplete observation scan")
    summary = {
        "schema_version": "precedent_sites.v1", "panel_sha256": sha256(panel_bytes).hexdigest(),
        "sample_sha256": db.metadata["sample_sha256"], "chemistry": db.metadata["chemistry"],
        "scope": "Unranked structural evidence only. No condition or outcome qualification.",
        "observations": len(ids), "unresolved_graphs": unresolved, "visit_cap": cap, "cases": {},
    }
    trusted, visits = _baseline(data, summary, ids)
    review = []
    for q in questions:
        hits = results[q.key]
        pool = db.reactions(formed_bond=q.bond)
        for i in (0, 1, 2):
            pool = pool & db.substructure(q.patterns[i], side="product" if i == 1 else "reactant")
        selected, _, _, fast = _scan(pool, [q])
        if fast[q.key] != hits:
            delta = set(fast[q.key].items()) ^ set(hits.items())
            sample = sorted({oid for oid, _ in delta})[:3]
            raise ValueError(f"{q.key} accelerated hits differ from exhaustive scan for {sample}")
        case = {
            "aligned": aligned[q.key], "exhaustive": _counts(hits, ids),
            "accelerated": _counts(fast[q.key], selected), "identical_hits": True,
            "evidence": {k: _evidence(hits, k) for k in ("local", "either_detail")},
        }
        if visits:
            order = visits[q.key]
            case["trusted"] = _counts(hits, trusted)
            case["capped"] = _counts(hits, {oid for oid, visit in order.items() if visit <= cap})
            case["uncapped"] = _counts(hits, set(order))
        summary["cases"][q.key] = case
        for oid in sorted(hits):
            item = {"case_id": q.key, "observation_id": oid, "source": hits[oid].source,
                    "levels": hits[oid].levels}
            if visits:
                item.update(trusted=oid in trusted, visit=visits[q.key].get(oid))
            review.append(json.dumps(item) + "\n")
    (data / "sites_hits.jsonl").write_text("".join(review), encoding="utf-8")
    (data / "sites.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    with Database() as database:
        report = evaluate(database)
    print(f"{report['observations']} observations, {report['unresolved_graphs']} unresolved graphs")
    print("All indexed hits match the scan. Counts show local / either detail / joint.")
    arms = ["exhaustive"]
    if "baseline_release" in report:
        arms.extend(("trusted", "capped", "uncapped"))
    print("case  index pool", *(f"{name:>15}" for name in arms))
    for key, result in report["cases"].items():
        counts = ["/".join(str(result[name][k]) for k in ("local", "either_detail", "joint"))
                  for name in arms]
        print(f"{key:4}  {result['accelerated']['pool']:10}", *(f"{n:>15}" for n in counts))
