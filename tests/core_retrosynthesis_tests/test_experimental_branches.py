"""Contract checks for exact upstream branches on small real SQLite indexes."""

from contextlib import closing
from collections import Counter
import sqlite3

import pytest

from core_retrosynthesis import experimental_branches as search
from tests.core_retrosynthesis_tests.test_route_step_search import _build


def _paths(folder, **flags):
    paths = _build(folder, **flags)
    paths["route_step_index"] = paths.pop("index_path")
    return paths


def _search(paths, intermediates, target="CCOCC", **kwargs):
    return search.find_intermediate_branches(
        target_smiles=target, intermediates=intermediates, **paths, **kwargs,
    )


def test_source_branch_includes_both_precursors_in_forward_order(tmp_path):
    paths = _paths(tmp_path)
    result = _search(paths, ["COCC", "CCOC", "C#N"])
    assert result == _search(paths, ["C#N", "CCOC"])
    assert result["search_status"] == "complete" and not result["partial"]
    missing, hit = result["coverage"]
    assert missing["occurrence_count"] == 0 and hit["qualified_count"] == 1
    card, = result["branches"]
    assert card["product_smiles"] == "CCOC" and card["route_id"] == "US_TEST_0"
    assert card["reaction_count"] == 3 and card["citation"]
    steps = card["steps"]
    assert [s["depends_on"] for s in steps] == [[], [], [1, 2]]
    assert [s["observation_id"] for s in steps] == ["obs-methanol", "obs-ethyl_bromide", "obs-root"]
    assert steps[2]["reaction_smiles"] == "CCBr.CO>>CCOC"
    assert all(s["citation"] and s["admission_tier"] == "review" for s in steps)
    assert all("_joined_observation" not in s for s in steps)
    assert steps[0]["yield_pct"] == 0.0 and steps[0]["admission_reasons"] == ["missing_time"]


def test_internal_hits_do_not_leak_following_or_sibling_reactions(tmp_path):
    paths = _paths(tmp_path)
    result = _search(paths, ["CCBr", "CO"])
    assert result["returned_count"] == 2
    assert {s["observation_id"] for c in result["branches"] for s in c["steps"]} == {
        "obs-ethyl_bromide", "obs-methanol",
    }
    for card in result["branches"]:
        step, = card["steps"]
        assert step["step"] == 1 and not step["depends_on"]
    capped = _search(paths, ["CCBr", "CO"], limit=1)
    assert capped["partial"] and capped["stop_reason"] == "branch_limit"
    assert capped["returned_count"] == 1


@pytest.mark.parametrize("target", ["COCC", "BrCC", "OCC"])
def test_target_in_downstream_sibling_or_terminal_input_excludes_source(tmp_path, target):
    result = _search(_paths(tmp_path), ["CO"], target)
    assert not result["branches"]
    assert result["exclusions"]["exact_target_occurrence"] == 1


def test_target_stereovariant_is_never_queried(tmp_path):
    result = _search(_paths(tmp_path), ["C[C@H](F)Cl"], "C[C@@H](F)Cl")
    assert not result["coverage"] and result["exclusions"] == {"target_as_intermediate": 1}


def test_duplicate_patents_and_contained_branches_are_not_alternatives(tmp_path):
    result = _search(_paths(tmp_path, duplicate=True), ["CO", "CCOC"])
    assert result["returned_count"] == 1 and result["branches"][0]["product_smiles"] == "CCOC"
    assert result["exclusions"] == {"duplicate_branch": 2, "contained_branch": 1}
    assert all(row["qualified_count"] == 2 for row in result["coverage"])


def test_conflicting_upstream_observation_blocks_dependents_only(tmp_path):
    result = _search(_paths(tmp_path, conflict=True), ["CCOC", "CO"])
    card, = result["branches"]
    assert card["product_smiles"] == "CO"
    assert result["exclusions"]["reaction_graph_mismatch"] == 1


@pytest.mark.parametrize(("updates", "reason"), [
    ({"admission_tier": "rejected"}, "rejected_observation"),
    ({"reference_identity": {"patent_number": "US_WRONG"}}, "source_patent_mismatch"),
    ({"reaction_smiles": "CBr.O>>CO"}, "unresolved_atom_origins"),
    ({"reaction_smiles": "[CH3:1][Br:2].[OH2:3]>CCOCC>[CH3:1][OH:3]"}, "exact_target_occurrence"),
])
def test_source_checks_propagate_to_entire_branch(tmp_path, monkeypatch, updates, reason):
    paths = _paths(tmp_path)
    original = search.ProcessedCatalog.observation

    def altered(catalog, oid, fields=None):
        row = original(catalog, oid, fields)
        if oid == "obs-methanol":
            row.update(updates)
        return row

    monkeypatch.setattr(search.ProcessedCatalog, "observation", altered)
    result = _search(paths, ["CCOC"])
    assert not result["branches"] and result["exclusions"] == {reason: 1}


def test_selection_favors_distinct_precursors_without_losing_an_alternative_to_shared_join():
    def card(rid, first, final):
        return {"route_id": rid, "product_smiles": "CCOC",
                "steps": [{"reaction_smiles": first}, {"reaction_smiles": final}]}

    left = card("A", "CBr.O>>CO", "CCBr.CO>>CCOC")
    shared = card("B", "CCl.O>>CO", "CCBr.CO>>CCOC")
    distinct = card("C", "CCBr.O>>CCO", "CBr.CCO>>CCOC")
    selected, capped = search._select([shared, distinct, left], 3, Counter())
    assert [s["route_id"] for s in selected] == ["A", "C", "B"]
    assert not capped


def test_stale_index_and_mismatched_pin_fail_closed(tmp_path):
    paths = _paths(tmp_path)
    with closing(sqlite3.connect(paths["route_step_index"])) as db:
        db.execute("UPDATE steps SET mapped='CC>>CO' WHERE product='CO'")
        db.commit()
    result = _search(paths, ["CO"])
    assert not result["branches"] and result["exclusions"] == {"indexed_step_mismatch": 1}
    paths["expected_route_catalog_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="different route catalog"):
        _search(paths, ["CCOC"])


def test_occurrence_budget_is_explicit(tmp_path, monkeypatch):
    monkeypatch.setattr(search, "_OCCURRENCES_PER_PRODUCT", 1)
    result = _search(_paths(tmp_path, duplicate=True), ["CO"])
    assert result["partial"] and result["stop_reason"] == "occurrence_limit"
    assert result["coverage"] == [{
        "product_smiles": "CO", "occurrence_count": 2, "examined_count": 1,
        "qualified_count": 1, "returned_count": 1, "truncated": True,
    }]


def test_validate_inputs_and_allow_empty_request(tmp_path):
    paths = _paths(tmp_path)
    assert _search(paths, [])["coverage"] == []
    for bad in (["CC"] * 13, "CC", ["CO.O"], ["*"], ["CC name"], ["[CH3:4]O"], [None]):
        with pytest.raises(ValueError):
            _search(paths, bad)
    for limit in (False, 0, 7):
        with pytest.raises(ValueError):
            _search(paths, [], limit=limit)
