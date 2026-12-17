"""Observed analogue routes must be complete, independently traceable and replayable."""

import json
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from condition_recommender.corpus_io import file_sha256
from condition_recommender.processed_catalog import build_processed_catalog
from condition_recommender.record_storage import write_object_records
from core_retrosynthesis.processed_routes import build_processed_route_catalog
from core_retrosynthesis.route_examples import find_similar_routes
from core_retrosynthesis.route_similarity import build_route_similarity_index
from tests.core_retrosynthesis_tests.test_processed_routes import _wrapper, _write


ROOT = Path(__file__).resolve().parents[2]


def _artifacts(tmp_path, *, conflict=False, duplicate=False):
    wrapper = _wrapper()
    rows = []
    for step in wrapper["raw_route"]["subtrees"][0]["reactions"]:
        rid = step["_id"].removeprefix("sub_")
        rows.append({
            "observation_id": "obs-" + rid, "reaction_id": rid, "source": {"source_record_id": rid},
            "reaction_smiles": step["reaction_smiles"], "source_dataset": "patent",
            "admission_tier": "review", "admission_reasons": ["missing_time"],
            "temperature_c": 0.0, "yield_pct": 0.0, "resolved_recipe": {"solvents": [{"raw_identifier": "O"}]},
        })
    routes, steps, records = (tmp_path / name for name in ("routes.gz", "steps.gz", "records.jsonl"))
    sources = [wrapper]
    if duplicate:
        repeated = _wrapper()
        repeated["raw_route"]["route_id"] = "US_OTHER_1"
        sources.append(repeated)
    _write(routes, sources)
    _write(steps, rows)
    if conflict:
        rows[0].update(reaction_smiles="CCO>>CC=O", yield_pct=71.0)
    with records.open("w", encoding="utf-8") as stream:
        write_object_records(stream, rows)
    paths = {name: tmp_path / (name + ".sqlite")
             for name in ("route_catalog", "evidence_catalog", "route_similarity_index")}
    build_processed_route_catalog(routes, steps, paths["route_catalog"])
    build_processed_catalog(records, paths["evidence_catalog"])
    build_route_similarity_index(paths["route_catalog"], paths["route_similarity_index"])
    return paths


def _workspace(tmp_path):
    paths = _artifacts(tmp_path)
    baseline = {"repository": str(ROOT), "code_files": code_manifest(ROOT),
                "environment": environment_versions(),
                "artifacts": {k: artifact_identity(v) for k, v in paths.items()}}
    InvestigationStore.create(tmp_path / "workspace", objective="Inspect a related synthesis", baseline=baseline)
    return ScientificWorkspace(tmp_path / "workspace")


def _search(paths, query, **kwargs):
    return find_similar_routes(
        query, index_path=paths["route_similarity_index"], route_catalog=paths["route_catalog"],
        evidence_catalog=paths["evidence_catalog"], expected_route_catalog_sha256=file_sha256(paths["route_catalog"]),
        **kwargs,
    )


def test_source_linked_convergent_route_with_review_flags(tmp_path):
    workspace = _workspace(tmp_path)
    event = workspace.run("find_similar_routes", {"target_smiles": "CCOCC"})
    payload = workspace.store.read_artifact(event.artifact_ref)
    assert payload["execution_status"] == "completed", payload
    result = payload["result"]
    assert result["returned_count"] == 1, result
    route, = result["routes"]
    assert route["target_smiles"] == "CCOC" and route["longest_linear_sequence"] == 2
    assert route["heavy_atom_delta_vs_query"] == -1
    steps = route["steps"]
    assert [s["depends_on"] for s in steps] == [[], [], [1, 2]]
    assert steps[-1]["observation_id"] == "obs-root"
    assert steps[-1]["reaction_smiles"] == "CCBr.CO>>CCOC"
    assert steps[-1]["conditions"] == {"temperature_c": 0.0, "reported_identifiers": ["O"]}
    assert steps[-1]["yield_pct"] == 0.0 and steps[-1]["admission_reasons"] == ["missing_time"]
    assert str(tmp_path) not in json.dumps(result)
    summary = workspace.call_summary(event)["result_summary"]
    assert summary["weak_similarity_below"] == result["weak_similarity_below"]
    assert "Tanimoto" in summary["ranking"]
    assert summary["routes"][0]["steps"][2]["observation_id"] == "obs-root"
    replay = workspace.replay(event.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True


@pytest.mark.parametrize("query", ("CCOC", "CO", "CCO"))
def test_no_direct_target_leak_in_products_intermediates_or_inputs(tmp_path, query):
    result = _search(_artifacts(tmp_path), query)
    assert result["routes"] == []
    assert result["excluded_exact_count"] + result["exclusions"].get("exact_target_occurrence", 0) == 1


def test_conflicting_observation_excludes_the_whole_route(tmp_path):
    result = _search(_artifacts(tmp_path, conflict=True), "CCOCC")
    assert result["routes"] == []
    assert result["exclusions"] == {"reaction_graph_mismatch": 1}


def test_repeated_sequence_counts_once_across_route_ids(tmp_path):
    result = _search(_artifacts(tmp_path, duplicate=True), "CCOCC")
    assert result["indexed_route_count"] == 2 and result["returned_count"] == 1
    assert result["exclusions"] == {"duplicate_sequence": 1}


def test_invalid_limit_is_an_error_not_an_empty_search(tmp_path):
    paths = _artifacts(tmp_path)
    for limit in (False, 0, 6, 3.5):
        with pytest.raises(ValueError, match="limit"):
            _search(paths, "CCOCC", limit=limit)
