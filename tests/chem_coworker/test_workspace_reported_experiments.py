"""Exact experiment lookup, evidence boundaries and saved observation locators."""

from __future__ import annotations

import json
import sqlite3
from contextlib import closing
from pathlib import Path

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from chem_coworker.scientific_workspace.core.store import canonical_bytes
from condition_recommender.fragment_index import build_fragment_index
from condition_recommender.reported_experiments import lookup_reported_experiments
from tests.condition_recommender.test_reported_experiments import (
    REACTION, assay, catalog, source_record,
)

ROOT = Path(__file__).resolve().parents[2]
OPERATION = "lookup_reported_experiments"


def _workspace(root: Path, **artifacts: Path) -> ScientificWorkspace:
    baseline = {"repository": str(ROOT), "code_files": code_manifest(ROOT),
                "environment": environment_versions(),
                "artifacts": {key: artifact_identity(path) for key, path in artifacts.items()}}
    InvestigationStore.create(root, objective="Check exact experiments", baseline=baseline)
    return ScientificWorkspace(root)


def test_pinned_catalog_matches_standalone_lookup_and_replays(tmp_path: Path) -> None:
    db = catalog(tmp_path, [source_record(f"obs-{i}", outcomes=[assay(i)]) for i in range(21)])
    w = _workspace(tmp_path / "workspace", evidence_catalog=db)
    entry = next(item for item in w.operations.catalog() if item["name"] == OPERATION)
    assert entry["required_artifacts"] == ["evidence_catalog"]
    assert "zero and trace" in entry["usage_policy"] and "neutral" in entry["usage_policy"]
    args = {"reaction_smiles": REACTION}
    event = w.run(OPERATION, args)
    call = w.store.read_artifact(event.artifact_ref)
    assert call["execution_status"] == "completed", call
    assert canonical_bytes(call["result"]) == canonical_bytes(lookup_reported_experiments(REACTION, db).to_dict())
    assert w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)["matches"]
    summary = w.call_summary(event)["result_summary"]
    assert summary["record_count"] == 20 and summary["truncated"] and not summary["lookup_complete"]
    assert "omit failures" in summary["hint"] and "512" in summary["hint"]
    assert summary["records"][0]["reference"]["raw_reference"] == "Original experiment"
    complete = w.run_summary(OPERATION, {**args, "limit": 512})["result_summary"]
    assert complete["record_count"] == 21 and complete["lookup_complete"]
    assert "omit failures" not in complete["hint"]
    assert "ranking" not in complete and "support" not in complete
    missing = w.run_summary(OPERATION, {"reaction_smiles": "CCBr>>CCO"})["result_summary"]
    assert missing["status"] == "not_found" and missing["lookup_complete"] and not missing["records"]
    assert "neutral" in missing["hint"]
    invalid = w.run_summary(OPERATION, {**args, "limit": 513})
    assert invalid["execution_status"] == "error" and "limit" in invalid["error"]["message"]


def test_catalog_required_and_legacy_lookup_needs_pinned_fragment_index(tmp_path: Path) -> None:
    args = {"reaction_smiles": REACTION}
    missing = _workspace(tmp_path / "empty").run_summary(OPERATION, args)
    assert missing["execution_status"] == "error" and "evidence_catalog" in missing["error"]["message"]
    db = catalog(tmp_path, [source_record("exact", outcomes=[assay(70)])])
    with closing(sqlite3.connect(db)) as connection:
        metadata = json.loads(connection.execute("SELECT payload FROM metadata").fetchone()[0])
        metadata["schema_version"] = "processed_evidence_catalog.v2"
        connection.execute("UPDATE metadata SET payload=?", (json.dumps(metadata),))
        connection.execute("DROP TABLE experiment_lookup")
        connection.commit()
    legacy = _workspace(tmp_path / "legacy", evidence_catalog=db)
    missing_index = legacy.run_summary(OPERATION, args)["result_summary"]
    assert missing_index["status"] == "unavailable" and not missing_index["lookup_complete"]
    fragment = tmp_path / "fragment.sqlite"
    build_fragment_index(tmp_path / "source.jsonl", fragment, evidence_catalog=db)
    indexed = _workspace(tmp_path / "indexed", evidence_catalog=db, fragment_index=fragment)
    result = indexed.run_summary(OPERATION, {**args, "limit": 1})["result_summary"]
    assert result["status"] == "found" and result["records"][0]["yield_pct"] == 70


def test_late_zero_trace_and_warnings_retain_original_indices_and_source_context(tmp_path: Path) -> None:
    w = _workspace(tmp_path / "workspace")
    records = [{
        "observation_id": f"obs-{i}", "reaction_id": "rxn", "reference_id": "ref",
        "source_url": f"https://example.org/{i}", "procedure_text": f"Example {i}.",
        "outcome_status": "measured", "yield_pct": 94, "measurement_bases": ["isolated"], "warnings": [],
    } for i in range(20)]
    records[17]["yield_pct"] = 0
    records[18].update(outcome_status="trace", yield_pct=None)
    records[19]["warnings"] = ["SOURCE_MAPPING_CONFLICT"]
    result = {"scope": "exact_graph", "status": "found", "lookup_complete": False, "truncated": True,
              "query_warnings": ["QUERY_MAPPING_CONFLICT"], "records": records, "candidates_examined": 20}
    payload = {"operation": OPERATION, "result": result, "execution_status": "completed"}
    event = w.store.append("call", payload)
    for detailed, omitted in ((False, 16), (True, 12)):
        summary = w.call_summary(event, detailed=detailed)["result_summary"]
        assert summary["records_omitted"] == omitted and summary["record_count"] == 20
        assert summary["query_warnings"] == result["query_warnings"]
        assert summary["zero_yield_indices"] == [17] and summary["trace_indices"] == [18]
        assert summary["warning_indices"] == [19]
        zero, trace, warned = summary["records"][:3]
        assert zero["yield_pct"] == 0 and zero["measurement_bases"] == ["isolated"]
        assert trace["outcome_status"] == "trace" and trace["yield_pct"] is None
        assert warned["warnings"] == records[19]["warnings"]
        assert warned["source_url"] == records[19]["source_url"]
        assert warned["record_path"] == ["result", "records", 19]
        detail = w.inspect_artifact(event.artifact_ref, warned["procedure_path"])
        assert detail["preview"] == "Example 19."
        context = [entry["fields"] for entry in detail["context"]]
        assert any(row.get("query_warnings") == result["query_warnings"] for row in context)
        assert any(row.get("warnings") == warned["warnings"] for row in context)
    records[18]["source_url"] += "x" * 17000
    event = w.store.append("call", payload)
    for detailed in (False, True):
        call = w.call_summary(event, detailed=detailed)
        assert len(canonical_bytes(call)) <= 16000 and call["inspection"]["locators_only"]
        compact = call["result_summary"]
        assert [row["observation_id"] for row in compact["records"][:3]] == ["obs-17", "obs-18", "obs-19"]
        assert compact["trace_indices"] == [18] and compact["zero_yield_indices"] == [17]
