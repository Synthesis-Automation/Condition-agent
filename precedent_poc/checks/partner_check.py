"""Explore the effect of requiring identical partner anchors after the frozen comparison."""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json

from reactive_taxonomy.reaction_graph import ReactionGraph

from .. import Database
from .site_check import DATA, PANEL, _Question, _Site, _questions


def _direct(graph: ReactionGraph, question: _Question) -> set[str]:
    """Test both orientations of each retained intercomponent bond independently."""
    levels = set()
    if graph.status != "resolved":
        return levels
    reactants = {c.component_index: c for c in graph.reactants}
    products = {c.component_index: c for c in graph.products}
    for edit in graph.edits:
        if edit.edit_type != "formed":
            continue
        a, b = edit.atom_1, edit.atom_2
        p, q = edit.product_atom_1, edit.product_atom_2
        if not (b and p and q and a.side == b.side == "reactant" and p.side == q.side == "product"
                and a.component_index != b.component_index and p.component_index == q.component_index):
            continue
        if "-".join(sorted((a.element, b.element))) != question.bond:
            continue
        left = reactants[a.component_index].mol()
        right = reactants[b.component_index].mol()
        product = products[p.component_index].mol()
        for x, y, first, second, i, j in (
            (left, right, a, b, p, q), (right, left, b, a, q, p),
        ):
            site = _Site(x, y, product, first.atom_index, second.atom_index, i.atom_index, j.atom_index)
            levels.update(site.levels(question))
    return levels


def main() -> None:
    """Compare local evidence IDs in the indexed pool with and without exact partner identity."""
    raw = PANEL.read_bytes()
    panel = json.loads(raw)
    original = json.loads((DATA / "sites.json").read_bytes())
    if original["panel_sha256"] != sha256(raw).hexdigest():
        raise ValueError("Different question panel")
    frozen = [json.loads(line) for line in (DATA / "sites_hits.jsonl").read_text("utf-8").splitlines()]
    result = {"schema_version": "partner_probe.v1", "sample_sha256": original["sample_sha256"], "cases": {}}
    with Database() as db:
        if any(db.metadata[k] != original[k] for k in ("sample_sha256", "chemistry")):
            raise ValueError("Snapshot changed")
        for q in _questions(panel):
            pool = db.reactions(formed_bond=q.bond)
            for i in range(3):
                pool = pool & db.substructure(q.patterns[i], side="product" if i == 1 else "reactant")
            hits = {row.observation_id: levels for row in pool if (levels := _direct(row.graph, q))}
            strict = {r["observation_id"]: r["levels"] for r in frozen if r["case_id"] == q.key}
            if len(strict) != original["cases"][q.key]["exhaustive"]["local"]:
                raise ValueError("Incomplete frozen hit list")
            if any(not set(s) <= hits.get(oid, set()) for oid, s in strict.items()):
                raise ValueError("Lost a frozen site")
            extra = sorted(hits.keys() - strict.keys())
            counts = Counter(k for levels in hits.values() for k in levels)
            result["cases"][q.key] = {
                "pool": len(pool), "strict_local": len(strict), "direct_local": len(hits),
                "either_detail": counts["either_detail"], "joint": counts["joint"],
                "additional_by_source": Counter(db.get(oid).source for oid in extra),
                "additional_ids": extra,
            }
            print(q.key, len(pool), len(strict), len(hits), counts["either_detail"], counts["joint"])
    (DATA / "partner_check.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n",
                                             encoding="utf-8")


if __name__ == "__main__":
    main()
