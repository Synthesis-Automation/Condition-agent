"""Anchor integrity and reaction-independent query semantics."""

from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path

import pytest

from precedent_poc.checks.site_access import EXTRA, PANEL, _smarts, compare
from precedent_poc.checks.site_check import _questions
from precedent_poc.sites import _SiteQuery
from reactive_taxonomy.reaction_graph import build_reaction_graph

_ANILINE = "[c:1]Cl.[NH2:2]c>>[c:1]-[NH:2]c"


@pytest.mark.parametrize("bad", [
    "", "C.N>>CN", "[c:1]Cl.[N:1]>>[c:1][N:2]", "[c:1]Cl.[N:2]>>[c:1][N:3]",
    "[c:1]Cl.[N:2]>>[c:1]C[N:2]", "[c:1]Cl.[N:2]>>[c:1].[N:2]",
    "[C:1][Br:3].[N:2]>>[C:1][N:2]", "[c:1].[N:2]>O>[c:1][N:2]",
    "[C:1].[N:2]>>[C:1][N:2] title", "[C:1].[N:2].[O]>>[C:1][N:2]",
])
def test_query_requires_a_bond_with_unambiguous_endpoints(bad: str) -> None:
    with pytest.raises(ValueError):
        _SiteQuery.parse(bad)


def test_same_reaction_different_site_incomplete_or_conflicting_correspondence() -> None:
    query = _SiteQuery.parse(_ANILINE)
    good = build_reaction_graph("Nc1ccccc1.Clc1ccccc1>>c1ccc(Nc2ccccc2)cc1")
    assert query.matches(good)
    remote = build_reaction_graph("Brc1ccc(Cl)cc1.Nc1ccccc1>>Clc1ccc(Nc2ccccc2)cc1")
    assert not query.matches(remote)
    assert not query.matches(replace(good, status="unresolved", warnings=("SUPPLIED_MAP_CENTER_CONFLICT",)))
    e = next(e for e in good.edits if e.edit_type == "formed")
    for broken in (replace(e, product_atom_1=None), replace(e, product_atom_2=e.product_atom_1),
                   replace(e, atom_2=e.atom_1)):
        assert not query.matches(replace(good, edits=(broken,)))
    assert query.matches(replace(good, edits=(e, e)))


def test_maps_are_query_local_and_reactant_order_independent() -> None:
    query = _SiteQuery.parse("[C:1]Br.[N:2]>>[C:1][N:2]")
    for left in ["[CH3:5][Br:6].[NH3:7]", "[NH3:7].[CH3:5][Br:6]"]:
        graph = build_reaction_graph(left + ">>[CH3:5][NH2:7]")
        assert graph.status == "resolved"
        assert query.matches(graph)


def test_all_questions_self_match_without_mutating_the_shared_smarts_cache() -> None:
    for path in (PANEL, EXTRA):
        panel = json.loads(path.read_bytes())
        for q in _questions(panel):
            query = _SiteQuery.parse(_smarts(q))
            assert query.matches(build_reaction_graph(panel["cases"][q.key]["reaction"]))
        assert len(_questions(panel)) == len(panel["cases"])


def test_stale_reference_or_changed_ids_fail_comparison(tmp_path: Path) -> None:
    panels = {p.name: sha256(p.read_bytes()).hexdigest() for p in (PANEL, EXTRA)}
    raw = json.dumps({"case_id": "C7", "observation_id": "wanted", "direct": ["local"], "strict": []}).encode()
    (tmp_path / "reference_hits.jsonl").write_bytes(raw)
    db = {"chemistry": "version", "sample_sha256": "frozen", "rows": "1"}
    metadata = {**db, "hits_sha256": sha256(raw).hexdigest(), "observations": 1,
                "panel_sha256": panels[PANEL.name], "cn_panel_sha256": panels[EXTRA.name],
                "cases": {"C7": {"direct": {"local": 1}}}}
    (tmp_path / "reference.json").write_text(json.dumps(metadata))
    case = {"ids": ["wrong"], "literature": 0, "hits": 1, "single_stage_literature": 0}
    indexed = {"database": db, "panels": panels, "cases": {"C7": case}}
    (tmp_path / "indexed.json").write_text(json.dumps(indexed))
    with pytest.raises(ValueError, match="mismatch"):
        compare(tmp_path)
    case["ids"] = ["wanted"]
    (tmp_path / "indexed.json").write_text(json.dumps(indexed))
    assert compare(tmp_path)["ok"]
    (tmp_path / "reference_hits.jsonl").write_bytes(b"")
    with pytest.raises(ValueError, match="Reference inputs"):
        compare(tmp_path)
