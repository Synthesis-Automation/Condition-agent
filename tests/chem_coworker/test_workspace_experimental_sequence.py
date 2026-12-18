"""Verify publication tracing, replay, and evidence boundaries in the scientific workspace."""

from __future__ import annotations

from pathlib import Path

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from condition_recommender.processed_catalog import build_processed_catalog
from condition_recommender.record_storage import write_object_records

ROOT = Path(__file__).resolve().parents[2]
OPERATION = "trace_experimental_sequence"


def _workspace(tmp_path: Path, *, with_catalog: bool = False) -> ScientificWorkspace:
    artifacts = {}
    if with_catalog:
        rows = [{
            "observation_id": oid, "reaction_id": "rxn-" + oid,
            "reference_id": "ref-test", "reference_identity": {"patent_number": "US1234567B2"},
            "source_dataset": "patent", "source": {"source_record_id": oid},
            "reaction_smiles": rxn, "admission_tier": "review", "admission_reasons": ["missing_time"],
        } for oid, rxn in (("seed", "CCCCl.N>>CCCN"), ("earlier", "CCCO>>CCCCl"))]
        source, catalog = tmp_path / "records.jsonl", tmp_path / "catalog.sqlite"
        with source.open("w", encoding="utf-8") as stream:
            write_object_records(stream, rows)
        build_processed_catalog(source, catalog)
        artifacts["evidence_catalog"] = artifact_identity(catalog)
    baseline = {"repository": str(ROOT), "code_files": code_manifest(ROOT),
                "environment": environment_versions(), "artifacts": artifacts}
    root = tmp_path / "workspace"
    InvestigationStore.create(root, objective="Check upstream experiments", baseline=baseline)
    return ScientificWorkspace(root)


def test_workspace_traces_exact_precursor_with_only_evidence_catalog(tmp_path: Path) -> None:
    w = _workspace(tmp_path, with_catalog=True)
    entry = next(item for item in w.operations.catalog() if item["name"] == OPERATION)
    assert entry["required_artifacts"] == ["evidence_catalog"]
    assert "inferred" in entry["usage_policy"] and "gap" in entry["usage_policy"]
    args = {"observation_id": "seed", "precursor_smiles": "ClCCC", "target_smiles": "CCCCC",
            "max_depth": 2, "limit": 1}
    event = w.run(OPERATION, args)
    call = w.store.read_artifact(event.artifact_ref)
    assert call["execution_status"] == "completed", call
    assert call["arguments"] == args
    for detailed in (False, True):
        summary = w.call_summary(event, detailed=detailed)["result_summary"]
        assert summary["citation"] == "US1234567B2"
        assert summary["limits"]["max_depth"] == 2 and summary["limits"]["paths"] == 1
        assert summary["seed"]["observation_id"] == "seed"
        path, = summary["paths"]
        assert path["status"] == "inferred_links" and path["gap_count"] == 0
        step, = path["steps"]
        assert path["precursor_smiles"] == step["product_smiles"] == "CCCCl"
        assert step["observation_id"] == "earlier"
        assert step["reaction_smiles"] == "CCCO>>CCCCl"
        assert summary["limitations"] == call["result"]["limitations"]
    replay = w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)
    assert replay["matches"] is True
    invalid = w.run_summary(OPERATION, {**args, "max_depth": 0})
    assert invalid["execution_status"] == "error" and "max_depth" in invalid["error"]["message"]


def test_catalog_required_before_reporting_absence(tmp_path: Path) -> None:
    w = _workspace(tmp_path)
    missing = w.run_summary(OPERATION, {"observation_id": "seed"})
    assert missing["execution_status"] == "error"
    assert "evidence_catalog" in missing["error"]["message"]


def test_gaps_and_source_ids_survive_path_paging_and_summary_budget(tmp_path: Path) -> None:
    w = _workspace(tmp_path)
    steps = [
        {"observation_id": "ring", "role": "ring_construction", "formed_bonds": [[2, 6]],
         "procedure_excerpt": "Example 1."},
        {"observation_id": "gap", "role": "gap", "gap_reasons": ["missing_nitrogen"],
         "admission_tier": "rejected", "reaction_smiles": "CCCCl>>CCCN"},
        {"observation_id": "later", "role": "other", "reaction_smiles": "CCCN.CI>>CCCNC"},
    ]
    path = {"status": "contains_gap", "steps": steps, "step_count": 3, "gap_count": 1,
            "strategic_steps": [1]}
    result = {"search_status": "partial", "stop_reason": "path_limit", "returned_count": 3,
              "paths": [path] * 3, "seed": {"observation_id": "seed"},
              "coverage": {"examined_count": 12}, "warnings": ["Verify links in the source."]}
    payload = {"operation": OPERATION, "result": result, "execution_status": "completed"}
    event = w.store.append("call", payload)
    for detailed, omitted in ((False, 1), (True, 0)):
        summary = w.call_summary(event, detailed=detailed)["result_summary"]
        assert summary["returned_count"] == 3 and summary["paths_omitted"] == omitted
        assert summary["paths"][0]["strategic_steps"] == [1]
        ring, gap, later = summary["paths"][0]["steps"]
        assert ring["has_procedure_excerpt"] and ("procedure_excerpt" in ring) is detailed
        assert gap == steps[1] and later == steps[2]
    detail = w.inspect_artifact(event.artifact_ref, ["result", "paths", 0, "steps", 1, "reaction_smiles"])
    context = [entry["fields"] for entry in detail["context"]]
    assert any(row.get("status") == "contains_gap" for row in context)
    assert any(row.get("gap_reasons") == ["missing_nitrogen"] for row in context)

    steps[0]["reaction_smiles"] = "C" * 17000
    event = w.store.append("call", payload)
    for detailed in (False, True):
        call = w.call_summary(event, detailed=detailed)
        assert call["inspection"]["locators_only"]
        compact = call["result_summary"]
        assert compact["search_status"] == "partial" and compact["stop_reason"] == "path_limit"
        assert compact["seed"]["observation_id"] == "seed" and compact["coverage"] == result["coverage"]
        for item in compact["paths"]:
            assert item["status"] == "contains_gap" and item["gap_count"] == 1
            assert [step["observation_id"] for step in item["steps"]] == ["ring", "gap", "later"]
            assert item["steps"][1]["gap_reasons"] == ["missing_nitrogen"]
            assert all("reaction_smiles" not in step for step in item["steps"])
