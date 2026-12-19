"""Coverage, mapping and route qualification regressions for core construction search."""

from contextlib import closing
import json
import sqlite3

import pytest

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis import route_step_search as search
from core_retrosynthesis.route_step_index import build_route_step_index, verify_route_step_index
from examples.ai_native import prepare_route_steps as prepare
from tests.chem_coworker.test_workspace_route_examples import _artifacts


def _build(folder, **flags):
    paths = _artifacts(folder, **flags)
    index = folder / "steps.sqlite"
    metadata = build_route_step_index(paths["route_catalog"], paths.pop("route_similarity_index"), index)
    return dict(paths, index_path=index, expected_route_catalog_sha256=metadata["route_catalog_sha256"])


def _search(paths, target="BrCCC", core="CBr", **kwargs):
    return search.search_route_constructions(target_smiles=target, core_smiles=core, **paths, **kwargs)


def test_internal_product_uses_input_target_order_and_only_linked_neighbor(tmp_path):
    paths = _build(tmp_path)
    result = _search(paths)
    assert result == _search(paths)
    assert result["search_status"] == "complete" and result["stop_reason"] is None
    assert result["counts"]["scanned"] == 3
    card, = result["constructions"]
    assert card["observation_id"] == "obs-ethyl_bromide"
    assert card["product_smiles"] == "CCBr" and card["product_bonds"] == [[1, 2]]
    assert card["target_bond_options"] == [[[0, 1]]]
    assert card["admission_tier"] == "review" and card["reported_yield_pct"] == 0.0
    context = card["route_context"]
    assert context["route_id"] == "US_TEST_0" and context["step"] == 2 and context["reaction_count"] == 3
    assert context["neighbors"] == [{
        "relation": "following", "step": 3, "reaction_id": "root",
        "observation_id": "obs-root", "reaction_smiles": "CCBr.CO>>CCOC",
    }]


def test_intermediate_screen_excludes_final_target_in_a_neighbor_step(tmp_path):
    paths = _build(tmp_path)
    result = _search(paths, exclude_target_smiles="COCC")
    assert not result["constructions"]
    assert result["exclusions"]["exact_target_occurrence"] == 1
    assert _search(paths, exclude_target_smiles="CCCN")["returned_count"] == 1


def test_branched_route_preserves_ambiguity_and_collapses_duplicate_placements(tmp_path):
    paths = _build(tmp_path, duplicate=True)
    result = _search(paths, "CCOCC", "COC")
    assert result["counts"]["step_occurrences"] == 2
    card, = result["constructions"]
    assert card["reactants_smiles"] == "CCBr.CO" and card["product_bonds"] == [[1, 2]]
    assert card["target_bond_options"] == [[[1, 2]], [[2, 3]]]
    assert card["observation_count"] == 1
    assert {s["observation_id"] for s in card["route_context"]["neighbors"]} == {
        "obs-ethyl_bromide", "obs-methanol",
    }
    assert all(s["relation"] == "prior" for s in card["route_context"]["neighbors"])


def test_carried_core_and_order_changes_are_not_constructions(tmp_path):
    result = _search(_build(tmp_path), "CCC", "CC")
    assert result["counts"]["matched_products"] == 2
    assert result["constructions"] == []
    assert search._formed_bonds("[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]", "CC=O") == ()


@pytest.mark.parametrize("target", ["CCOC", "CO", "OCC"])
def test_query_excluded_as_terminal_product_intermediate_or_input(tmp_path, target):
    result = _search(_build(tmp_path), target, "CO")
    assert result["constructions"] == [] and result["exclusions"]["exact_target_occurrence"]


def test_mapped_target_cannot_bypass_exact_exclusion(tmp_path):
    with pytest.raises(ValueError, match="atom maps"):
        _search(_build(tmp_path), "CC[O:1]C", "CO")


def test_conflicting_neighbor_or_stale_shortlist_cannot_supply_a_card(tmp_path):
    paths = _build(tmp_path, conflict=True)
    result = _search(paths, "CCOCC", "COC")
    assert result["constructions"] == [] and result["exclusions"] == {"reaction_graph_mismatch": 1}


def test_revalidate_occurrence_and_complete_map_before_returning_card(tmp_path):
    paths = _build(tmp_path)
    for mapped, reason in [
        ("[CH3:1][CH3:2].[BrH:3]>>[CH3:1][CH2:2][Br:3]", "indexed_step_mismatch"),
        ("[CH3:1][CH3:2].[BrH:3]>>[CH3:1][CH2:2]Br", "incomplete_atom_mapping"),
        ("[CH3:1][CH3:2].[ClH:3]>>[CH3:1][CH2:2][Br:3]", "mapped_element_or_isotope_mismatch"),
    ]:
        with closing(sqlite3.connect(paths["index_path"])) as db, db:
            db.execute("UPDATE steps SET mapped=? WHERE product='CCBr'", (mapped,))
        result = _search(paths)
        assert result["constructions"] == [] and result["exclusions"] == {reason: 1}


def test_invalid_inputs_and_alignment_or_search_caps(tmp_path, monkeypatch):
    paths = _build(tmp_path)
    for limit in (True, 0, 81, 3.5):
        with pytest.raises(ValueError, match="limit"):
            _search(paths, limit=limit)
    for target, core in (("CCO", "CBr"), ("CCO", "C"), ("C.CCO", "CO"), ("C1CO1", "CO")):
        with pytest.raises(ValueError):
            _search(paths, target, core)
    policy = search.fragment_search_policy()
    monkeypatch.setattr(search, "fragment_search_policy", lambda: dict(policy, max_matched_products=1))
    result = _search(paths, "OCCC", "CO")
    assert result["search_status"] == "partial" and result["stop_reason"] == "matched_product_limit"
    assert result["warnings"] and result["counts"]["matched_products"] == 1
    monkeypatch.setattr(search, "fragment_search_policy", lambda: dict(policy, max_embeddings=1))
    result = _search(paths, "CCOCC", "COC")
    assert result["constructions"] == [] and result["stop_reason"] == "target_alignment_limit"


def test_reuse_requires_correct_catalog_versions_and_complete_occurrences(tmp_path):
    paths = _build(tmp_path)
    index = paths["index_path"]
    digest = file_sha256(paths["route_catalog"])
    report = verify_route_step_index(index, expected_route_catalog_sha256=digest)
    assert (report["route_count"], report["step_count"], report["product_count"]) == (1, 3, 3)
    with pytest.raises(FileExistsError):
        build_route_step_index(paths["route_catalog"], tmp_path / "route_similarity_index.sqlite", index)
    with pytest.raises(ValueError, match="different route catalog"):
        verify_route_step_index(index, expected_route_catalog_sha256="0" * 64)
    with closing(sqlite3.connect(index)) as db, db:
        db.execute("DELETE FROM steps WHERE reaction_id='root'")
    with pytest.raises(ValueError, match="Incomplete"):
        _search(paths)
    with closing(sqlite3.connect(index)) as db, db:
        report["rdkit_version"] = "incompatible"
        db.execute("UPDATE metadata SET payload=?", (json.dumps(report),))
    with pytest.raises(ValueError, match="Incompatible"):
        verify_route_step_index(index, expected_route_catalog_sha256=digest)


def test_prepare_can_pin_once_and_reuse_in_a_fresh_investigation(tmp_path, monkeypatch):
    paths = _artifacts(tmp_path)
    paths["fragment_index"] = tmp_path / "fragment.sqlite"
    paths["fragment_index"].touch()

    def snapshot(root, files, **kwargs):
        return {"artifacts": {k: {"sha256": file_sha256(v)} for k, v in files.items()}}

    class Release:
        root = tmp_path
        manifest = {"release_id": "test", **snapshot(root, paths)}
        artifact = staticmethod(paths.__getitem__)

    monkeypatch.setattr(prepare, "resolve_processed_release", Release)
    monkeypatch.setattr(prepare, "capture_baseline", snapshot)
    index = prepare.prepare_steps(tmp_path / "first", route_index=paths["route_similarity_index"])
    destination = tmp_path / "second"
    assert prepare.prepare_steps(destination, index=index) == index
    baseline = prepare.InvestigationStore(destination / "workspace").manifest["baseline"]
    assert baseline["artifacts"]["route_step_index"]["sha256"] == file_sha256(index)
    assert "route_similarity_index" not in baseline["artifacts"]
    assert json.loads((destination / "artifacts.json").read_text("utf-8"))["route_step_index"] == str(index)
    with pytest.raises(FileExistsError):
        prepare.prepare_steps(destination, index=index)
