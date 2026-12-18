"""Scientific workspace provenance, recovery, and canonical-operation regressions."""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import json
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.__main__ import main
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity,
    code_manifest,
    environment_versions,
    verify_baseline,
)
from chem_coworker.scientific_workspace.core.store import canonical_bytes
from reactive_taxonomy import featurize_reaction


ROOT = Path(__file__).resolve().parents[2]


def test_create_captures_real_code_versions_registry_and_missing_inputs(tmp_path: Path) -> None:
    workspace = ScientificWorkspace.create(
        tmp_path / "created", objective="Check preparation", repository=ROOT,
        artifacts={"condition_index": tmp_path / "missing.sqlite"},
    )
    baseline = workspace.store.manifest["baseline"]
    assert baseline["git_revision"]
    assert baseline["artifacts"]["condition_index"]["status"] == "missing"
    assert "registry_validation" in baseline
    assert baseline["taxonomy_versions"]
    assert baseline["registry_versions"]
    verify_baseline(baseline)


def test_combined_fragment_workspace_pins_and_finds_excluded_source_by_id(tmp_path: Path) -> None:
    from condition_recommender.fragment_index import build_fragment_index
    from condition_recommender.processed_catalog import build_processed_catalog
    from condition_recommender.screened_fragment_extension import extend_fragment_index

    indexes = []
    for dataset in ("older", "cbyd"):
        folder = tmp_path / dataset
        folder.mkdir()
        row = {"observation_id": dataset, "source_dataset": dataset, "reaction_id": dataset,
               "reaction_smiles": "CCBr>>CCO", "source": {}}
        source = folder / "rows.jsonl"
        source.write_text(json.dumps(row) + "\n", encoding="utf-8")
        evidence = folder / "catalogs.sqlite"
        build_processed_catalog(source, evidence)
        indexes.append(folder / "fragment.sqlite")
        build_fragment_index(source, indexes[-1], evidence_catalog=evidence)
    directory = tmp_path / "combined"
    extend_fragment_index(*indexes, directory)
    workspace = ScientificWorkspace.create(
        tmp_path / "workspace", objective="Verify exact occurrence provenance", repository=ROOT,
        artifacts={"fragment_index": directory / "fragment_index.sqlite",
                   "evidence_catalog": indexes[0].with_name("catalogs.sqlite")},
    )
    result = workspace.operations.get_observations(["cbyd", "older", "unknown"], ["source_dataset"])
    assert [r["observation_id"] for r in result["records"]] == ["cbyd", "older"]
    assert result["missing_observation_ids"] == ["unknown"]
    assert workspace.operations._path("fragment_source_catalog_1") == directory / "catalogs.sqlite"


@pytest.fixture
def workspace(tmp_path: Path) -> ScientificWorkspace:
    baseline = {
        "repository": str(ROOT), "code_files": code_manifest(ROOT),
        "environment": environment_versions(), "artifacts": {},
        "validation_status": "development_snapshot_not_release_validated",
    }
    InvestigationStore.create(tmp_path / "investigation", objective="Investigate chemistry",
                              baseline=baseline, constraints=("Preserve uncertainty",))
    return ScientificWorkspace(tmp_path / "investigation")


def test_reopen_preserves_evidence_decisions_and_lifecycle(workspace: ScientificWorkspace) -> None:
    event = workspace.run("analyze_reaction", {"reaction_smiles": "CCBr.N>>CCN"})
    result = workspace.store.read_artifact(event.artifact_ref)
    assert result["execution_status"] == "completed"
    workspace.store.note("hypothesis", "Transfer remains uncertain", evidence_refs=(event.artifact_ref,))
    workspace.store.set_status("insufficient_evidence", "Need a procedure")
    reopened = ScientificWorkspace(workspace.store.root)
    summary = reopened.store.summary()
    assert summary["status"] == "insufficient_evidence"
    assert summary["constraints"] == ["Preserve uncertainty"]
    assert summary["notes"][0]["origin"] == "agent_authored"
    assert summary["notes"][0]["review_status"] == "unreviewed"
    assert len(summary["events"]) == 3
    stopped = reopened.run("analyze_molecule", {"smiles": "CCO"})
    assert reopened.store.read_artifact(stopped.artifact_ref)["execution_status"] == "error"
    reopened.store.set_status("active", "Procedure now available")
    replay = reopened.replay(event.artifact_ref)
    assert reopened.store.read_artifact(replay.artifact_ref)["matches"] is True


@pytest.mark.parametrize("reaction", [
    "CCBr.N>>CCN", "N.CCBr>>CCN", "CC>>CC", "not_a_reaction",
    "[CH3:1][Br:2].[NH3:1]>>[CH3:1][NH2:1]",
])
def test_reaction_adapter_preserves_complete_domain_result(
    workspace: ScientificWorkspace, reaction: str,
) -> None:
    event = workspace.run("analyze_reaction", {"reaction_smiles": reaction})
    recorded = workspace.store.read_artifact(event.artifact_ref)
    assert recorded["execution_status"] == "completed"
    assert canonical_bytes(recorded["result"]) == canonical_bytes(featurize_reaction(reaction))


def test_failed_calls_are_recorded_and_do_not_destroy_previous_results(workspace: ScientificWorkspace) -> None:
    good = workspace.run("analyze_molecule", {"smiles": "CCO"})
    missing = workspace.run("recommend_conditions", {"reaction_smiles": "CCBr.N>>CCN"})
    unsupported = workspace.run("__import__", {"name": "os"})
    invalid_ref = workspace.run("inspect_route_step", {"source_ref": "../bad", "step_id": "missing"})
    assert workspace.store.read_artifact(good.artifact_ref)["execution_status"] == "completed"
    for event in (missing, unsupported, invalid_ref):
        assert workspace.store.read_artifact(event.artifact_ref)["execution_status"] == "error"
    assert "condition_index" in workspace.store.read_artifact(missing.artifact_ref)["error"]["message"]


@pytest.mark.parametrize("operation,arguments", [
    ("compare_molecules", {"left_smiles": "Cc1ccccc1", "right_smiles": "Clc1ccccc1"}),
    ("inspect_reactive_sites", {"smiles": "CCBr", "selected_atom_ids": [2], "radius": 1}),
])
def test_molecular_tools_record_domain_results_without_artifacts(
    workspace: ScientificWorkspace, operation: str, arguments: dict,
) -> None:
    import reactive_taxonomy

    assert operation in {item["name"] for item in workspace.operations.catalog()}
    assert not workspace.store.manifest["baseline"]["artifacts"]
    event = workspace.run(operation, arguments)
    recorded = workspace.store.read_artifact(event.artifact_ref)
    assert recorded["execution_status"] == "completed"
    expected = getattr(reactive_taxonomy, operation)(**arguments)
    assert canonical_bytes(recorded["result"]) == canonical_bytes(expected)
    assert workspace.call_summary(event)["inspection"]["detail_available"]
    replay = workspace.replay(event.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True
    assert workspace.capabilities()["molecular_inspection"]["requires_index"] is False


def test_molecular_tool_invalid_selection_remains_a_recorded_error(workspace: ScientificWorkspace) -> None:
    event = workspace.run("inspect_reactive_sites", {"smiles": "CCO", "selected_atom_ids": [99]})
    result = workspace.store.read_artifact(event.artifact_ref)
    assert result["execution_status"] == "error"
    assert "canonical atom IDs" in result["error"]["message"]


def test_route_consistency_is_optional_replayable_and_index_free(workspace: ScientificWorkspace) -> None:
    from reactive_taxonomy.route_consistency import check_route_consistency

    operation = "check_route_consistency"
    assert workspace.help([operation])[0]["required_artifacts"] == []
    assert workspace.capabilities()["operation_readiness"][operation]["missing_artifacts"] == []
    arguments = {"reactions": ["CCBr.N>>CCN", "CCN>>CCNC"], "target_smiles": "CCNC"}
    event = workspace.run(operation, arguments)
    recorded = workspace.store.read_artifact(event.artifact_ref)
    assert recorded["execution_status"] == "completed"
    assert canonical_bytes(recorded["result"]) == canonical_bytes(check_route_consistency(**arguments).to_dict())
    for detailed in (False, True):
        view = workspace.call_summary(event, detailed=detailed)["result_summary"]
        assert view["status"] == "review"
        assert view["step_count"] == 2 and view["target_match"] == "exact"
        assert view["ranking_impact"] == "none"
        gap = next(item for item in view["findings"] if item["code"] == "CARBON_SOURCE_GAP")
        assert gap["step"] == 2
        assert recorded["result"]["findings"][gap["finding_index"]]["message"] == gap["message"]
    replay = workspace.replay(event.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True


def test_draft_comparison_without_indexes_records_and_replays_domain_result(
    workspace: ScientificWorkspace,
) -> None:
    from condition_recommender.route_distinctions import compare_route_constructions

    operation = "compare_route_constructions"
    help_entry, = workspace.help([operation])
    assert help_entry["required_artifacts"] == []
    assert "advisory" in help_entry["usage_policy"]
    assert workspace.capabilities()["operation_readiness"][operation]["missing_artifacts"] == []
    target = "c1ccccc1-c1ccc(-c2ccncc2)cc1"
    args = {"target_smiles": target, "routes": [
        {"route_id": "A", "reactions": ["Brc1ccccc1.OB(O)c1ccc(-c2ccncc2)cc1>>" + target]},
        {"route_id": "B", "reactions": ["Brc1ccncc1.OB(O)c1ccc(-c2ccccc2)cc1>>" + target]},
    ]}
    event = workspace.run(operation, args)
    saved = workspace.store.read_artifact(event.artifact_ref)
    assert saved["execution_status"] == "completed", saved.get("error")
    assert saved["arguments"] == args
    result = saved["result"]
    assert canonical_bytes(result) == canonical_bytes(compare_route_constructions(**args))
    for detailed in (False, True):
        summary = workspace.call_summary(event, detailed=detailed)["result_summary"]
        assert summary["schema_version"] == "route_distinctions.v1"
        assert summary["target_smiles"] == result["target_smiles"]
        assert summary["promoted_route_ids"] == []
        assert summary["limitations"] == result["limitations"]
        assert summary["groups"] == result["groups"]
        assert [route["route_id"] for route in summary["routes"]] == ["A", "B"]
        assert summary["pairs"][0]["relation"] == "different_construction"
        assert summary["pairs"][0]["comparison_complete_in_model"] is True
        for route, original in zip(summary["routes"], result["routes"], strict=True):
            assert route["distinguishing_steps"] == [1]
            assert route["status"] == original["status"]
            check, = route["checks"]
            assert check["status"] == "unreviewed" and check["basis"] == "graph_hypothesis"
            assert check["product_bonds"] == original["checks"][0]["product_bonds"]
            assert check["searches"] and check["searches"] == original["checks"][0]["searches"]
    replay = workspace.replay(event.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True
    step = result["routes"][0]["checks"][0]
    review = {
        "step": 1, "reaction_smiles": step["reaction_smiles"], "product_bonds": step["product_bonds"],
        "url": "https://example.org/study", "locator": "Example 1", "observed": "Test review of A",
        "assessment": "support",
    }
    # The same reference on B cannot establish support for its different step.
    drafts = [{**route, "evidence": [review]} for route in args["routes"]]
    reviewed = workspace.run_summary(operation, {**args, "routes": drafts}, evidence_refs=(event.artifact_ref,))
    overview = reviewed["result_summary"]
    assert overview["promoted_route_ids"] == ["A"]
    assert overview["experimental_feasibility"] == "not_established"
    first, second = overview["routes"]
    assert first["checks"][0]["status"] == "supported_by_review"
    assert first["checks"][0]["review_count"] == 1
    assert second["checks"][0]["status"] == "unreviewed"
    assert second["unmatched_review_count"] == 1
    invalid = workspace.run_summary(operation, {**args, "routes": args["routes"][:1]})
    assert invalid["execution_status"] == "error"


def test_route_check_distinguishes_invalid_structures_from_invocation_errors(
    workspace: ScientificWorkspace,
) -> None:
    operation = "check_route_consistency"
    malformed = workspace.run_summary(operation, {"reactions": ["CC>>C1"]})
    assert malformed["execution_status"] == "completed"
    assert malformed["result_summary"]["status"] == "invalid"
    assert malformed["result_summary"]["findings"][0]["severity"] == "error"
    empty = workspace.run_summary(operation, {"reactions": []})
    assert empty["execution_status"] == "error"
    clean = workspace.run_summary(operation, {"reactions": ["CCBr.N>>CCN"]})
    assert clean["result_summary"]["status"] == "no_findings"
    assert clean["result_summary"]["target_match"] == "not_requested"
    assert clean["result_summary"]["finding_count"] == 0


def test_custom_files_are_snapshotted_without_execution(workspace: ScientificWorkspace, tmp_path: Path) -> None:
    script = tmp_path / "analysis.py"
    script.write_text("raise RuntimeError('must not execute')\n", "utf-8")
    event = workspace.store.attach_file(script, description="Unreviewed comparison")
    script.write_text("changed", "utf-8")
    result = workspace.store.read_artifact(event.artifact_ref)
    assert result["content"].startswith("raise RuntimeError")
    assert result["origin"] == "derived_analysis"


def test_recipe_operations_preserve_registry_and_compatibility_contracts(workspace: ScientificWorkspace) -> None:
    from condition_registry import ConditionComponentInput, build_resolved_recipe_from_inputs
    from condition_recommender import assess_reaction_recipe

    components = [{"raw_identifier": "ethanol", "identifier_type": "name", "source_field": "user"}]
    resolved = workspace.run("resolve_recipe", {"components": components})
    result = workspace.store.read_artifact(resolved.artifact_ref)["result"]
    assert canonical_bytes(result) == canonical_bytes(build_resolved_recipe_from_inputs(
        [ConditionComponentInput(**item) for item in components],
    ))
    for reaction in ("CCBr.N>>CCN", "CC>>CC"):
        event = workspace.run("assess_recipe", {"reaction_smiles": reaction, "recipe": result})
        assert canonical_bytes(workspace.store.read_artifact(event.artifact_ref)["result"]) == canonical_bytes(
            assess_reaction_recipe(reaction, result),
        )


def test_interrupt_records_cancelled_call_and_allows_explicit_resume(workspace: ScientificWorkspace, monkeypatch) -> None:
    def interrupted(operation, arguments):
        raise KeyboardInterrupt()

    monkeypatch.setattr(workspace.operations, "invoke", interrupted)
    event = workspace.run("analyze_molecule", {"smiles": "CCO"})
    assert workspace.store.read_artifact(event.artifact_ref)["execution_status"] == "cancelled"
    assert workspace.store.summary()["status"] == "cancelled"
    workspace.store.set_status("active", "Resume after interruption")
    assert workspace.store.summary()["status"] == "active"


def test_artifact_tampering_and_invalid_references_are_rejected(workspace: ScientificWorkspace) -> None:
    event = workspace.store.note("question", "What evidence is missing?")
    with pytest.raises(ValueError, match="Invalid artifact"):
        workspace.store.read_artifact("../../outside")
    with pytest.raises(ValueError, match="Invalid artifact"):
        workspace.store.note("decision", "Unsupported reference", evidence_refs=("bad",))
    path = workspace.store.root / "artifacts" / (event.artifact_ref.split(":")[1] + ".json")
    path.write_text("{}", "utf-8")
    with pytest.raises(ValueError, match="checksum"):
        workspace.store.summary()


def test_existing_investigation_is_never_overwritten(workspace: ScientificWorkspace) -> None:
    with pytest.raises(FileExistsError):
        InvestigationStore.create(workspace.store.root, objective="replacement", baseline={})
    assert workspace.store.summary()["objective"] == "Investigate chemistry"


def test_writer_lock_prevents_conflicting_event_appends(workspace: ScientificWorkspace) -> None:
    lock = workspace.store.root / ".writer.lock"
    lock.write_text("another writer", "utf-8")
    with pytest.raises(RuntimeError, match="writer active"):
        workspace.store.note("question", "Concurrent write")
    assert workspace.store.events() == ()


def test_replay_detects_content_drift_even_when_file_stat_is_unchanged(tmp_path: Path) -> None:
    artifact = tmp_path / "data.json"
    artifact.write_text('{"value":1}', "utf-8")
    identity = artifact_identity(artifact)
    baseline = {"repository": str(tmp_path), "code_files": {},
                "environment": environment_versions(), "artifacts": {"data": identity}}
    artifact.write_text('{"value":2}', "utf-8")
    os.utime(artifact, ns=(identity["mtime_ns"], identity["mtime_ns"]))
    verify_baseline(baseline)
    with pytest.raises(ValueError, match="content changed"):
        verify_baseline(baseline, full_hash=True)


def test_changed_scientific_code_blocks_further_calculations(workspace: ScientificWorkspace) -> None:
    workspace.store.manifest["baseline"]["code_files"] = {}
    event = workspace.run("analyze_molecule", {"smiles": "CCO"})
    result = workspace.store.read_artifact(event.artifact_ref)
    assert result["execution_status"] == "error"
    assert "code or definitions changed" in result["error"]["message"]


def test_procedure_access_preserves_multiple_observations_and_missingness(
    workspace: ScientificWorkspace, tmp_path: Path,
) -> None:
    catalog = tmp_path / "procedures.jsonl.gz"
    observations = [
        {"reaction_id": "r1", "observation_id": "o1", "procedure_text": "Reported procedure"},
        {"reaction_id": "r1", "observation_id": "o2", "procedure_text": None},
        {"reaction_id": "r2", "observation_id": "o3", "procedure_text": "Other reaction"},
    ]
    with gzip.open(catalog, "wt", encoding="utf-8") as handle:
        for item in observations:
            handle.write(json.dumps(item) + "\n")
    workspace.store.manifest["baseline"]["artifacts"]["procedure_catalog"] = artifact_identity(catalog)
    result = workspace.operations.get_procedures(["r1", "missing"])
    assert result["records"] == observations[:2]
    assert result["missing_reaction_ids"] == ["missing"]


def test_precedent_pagination_preserves_observation_identity(workspace: ScientificWorkspace) -> None:
    @dataclass(frozen=True)
    class Row:
        reaction_id: str
        observation_id: str
        condition_status: str

    rows = (Row("r1", "o1", "resolved"), Row("r1", "o2", "uncertain"))
    index = SimpleNamespace(reaction_ids={"r1": (0, 1)},
                            select=lambda positions: [rows[index] for index in positions],
                            precedent_scope=SimpleNamespace(value="trusted"))
    workspace.operations._recommender = SimpleNamespace(index=index)
    first = workspace.operations.get_precedents(["r1", "r1", "missing"], limit=1)
    second = workspace.operations.get_precedents(["r1"], offset=first["next_offset"], limit=1)
    assert first["total"] == 2
    assert second["records"][0]["observation_id"] == "o2"
    assert second["records"][0]["condition_status"] == "uncertain"
    assert first["missing_reaction_ids"] == ["missing"]
    assert second["next_offset"] is None


def test_cli_returns_nonzero_for_execution_error_and_can_resume(
    workspace: ScientificWorkspace, tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    request = tmp_path / "request.json"
    request.write_text('{"reaction_smiles":"CCBr.N>>CCN"}', "utf-8")
    root = str(workspace.store.root)
    assert main(["run", root, "recommend_conditions", "--input", str(request)]) == 1
    output = json.loads(capsys.readouterr().out)
    assert output["execution_status"] == "error"
    assert main(["summary", root]) == 0
    assert len(json.loads(capsys.readouterr().out)["events"]) == 1
