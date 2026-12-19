"""Recorded checks of route leaves, source evidence and explicit exclusions."""

from pathlib import Path

import pytest

from cas_tools.local_stock import build_local_stock
from chem_coworker.scientific_workspace import ScientificWorkspace
from core_retrosynthesis.generic_library import save_generic_library
from tests.chem_coworker import test_route_investigation_workspace
from tests.chem_coworker.test_workspace_reported_experiments import _workspace
from tests.core_retrosynthesis_tests.test_external_proposal_admission import _route_value


call = test_route_investigation_workspace.call
library = test_route_investigation_workspace.library


@pytest.fixture(scope="module")
def material_indexes(tmp_path_factory: pytest.TempPathFactory, library) -> dict[str, Path]:
    directory = tmp_path_factory.mktemp("material_indexes")
    operators = directory / "operators.json.gz"
    save_generic_library(library, operators)
    source, local = directory / "local.csv", directory / "local.sqlite"
    source.write_text("序号,名称,物料.规格型号,CAS,SMILES\n1,Acetaldehyde,,,CC=O\n", "utf-8")
    build_local_stock(source, local, directory / "cleaned.csv")
    return {
        "retro_library": operators, "local_stock_index": local,
        "stock_portfolio": directory / "no-supplier.sqlite",
        "literature_molecule_index": directory / "no-literature.sqlite",
    }


@pytest.fixture
def workspace(tmp_path: Path, material_indexes: dict[str, Path]) -> ScientificWorkspace:
    return _workspace(tmp_path / "workspace", **material_indexes)


def test_route_materials_keep_exclusions_search_gaps_and_receipts(workspace: ScientificWorkspace) -> None:
    """Known list membership remains visible even when the route excludes the material."""
    excluded = ["CC=O"]
    route, record = call(
        workspace, "assess_route_proposal", proposal=_route_value(), unavailable_starting_materials=excluded,
    )
    prior, _ = call(workspace, "assess_starting_material", smiles="O=CC", unavailable_starting_materials=excluded)
    other, _ = call(workspace, "assess_starting_material", smiles="CC=O")
    source = workspace.capture_source("Preparation of acetaldehyde.", url="https://example.org/source")
    report = workspace.materials().check_route(
        route.artifact_ref, leaf_queries=[{"smiles": "O=CC", "terms": ["acetaldehyde"]}],
        source_refs=[source.artifact_ref],
    )
    assert report.source_ref == route.artifact_ref and report.scope == "route_from_stated_inputs"
    assert [leaf.smiles for leaf in report] == record["assessment"]["leaf_smiles"]
    assert len(report) == len(report.leaves) == 3
    aldehyde = next(leaf for leaf in report if leaf.smiles == "CC=O")
    assert aldehyde.stock.local.status == "matched" and aldehyde.stock.suppliers.status == "missing"
    assert aldehyde.status == "excluded" and not aldehyde.stop_expansion
    assert aldehyde.stop_reason == "explicitly_unavailable"
    assert aldehyde.assessment_ref == prior.artifact_ref and other.artifact_ref not in report.evidence_refs
    assert aldehyde.assessment == workspace.store.read_artifact(prior.artifact_ref)["result"]
    assert aldehyde.source_search_status == "searched"
    assert aldehyde.captured_source_search["matches"][0]["source_ref"] == source.artifact_ref
    for leaf in report:
        if leaf is not aldehyde:
            assert leaf.assessment_ref is None and leaf.captured_source_search is None
            assert leaf.source_search_status == "terms_not_supplied"

    receipt = workspace.store.read_artifact(report.artifact_ref)
    assert receipt["operation"] == "inspect_route_inputs" and receipt["execution_status"] == "completed"
    assert report.limitations == tuple(receipt["result"]["limitations"])
    assert set(report.evidence_refs) == {route.artifact_ref, prior.artifact_ref, source.artifact_ref}
    assert set(workspace.store.events()[-1].evidence_refs) == set(report.evidence_refs)
    reopened = ScientificWorkspace(workspace.store.root)
    replay = reopened.replay(report.artifact_ref)
    assert reopened.store.read_artifact(replay.artifact_ref)["matches"]


def test_revised_route_receipt_can_be_used_for_comparison(workspace: ScientificWorkspace) -> None:
    route, _ = call(workspace, "assess_route_proposal", proposal=_route_value())
    revised, _ = call(
        workspace, "revise_route_branch", source_ref=route.artifact_ref, remove_step_ids=["step-1"],
        replacement_steps=[], reason="Start from ethylamine", risks=["Verify supply."],
    )
    original = workspace.materials().check_route(route.artifact_ref)
    changed = workspace.materials().check_route(revised.artifact_ref)
    assert any(leaf.smiles == "CC=O" and leaf.stop_reason == "local_stock_list" for leaf in original)
    assert {leaf.smiles for leaf in changed} == {"CCN", "O=C(O)c1ccccc1"}
    refs = [original.artifact_ref, changed.artifact_ref]
    _, comparison = call(
        workspace, "compare_route_proposals", source_refs=[route.artifact_ref, revised.artifact_ref],
        input_refs=refs,
    )
    assert [row["input_review"]["artifact_ref"] for row in comparison["alternatives"]] == refs


def test_failed_leaf_check_points_to_the_recorded_error(workspace: ScientificWorkspace) -> None:
    route, _ = call(workspace, "assess_route_proposal", proposal=_route_value())
    with pytest.raises(ValueError, match="actual route leaf") as error:
        workspace.materials().check_route(route.artifact_ref, leaf_queries=[{"smiles": "CCN"}])
    event = workspace.store.events()[-1]
    assert event.artifact_ref in str(error.value)
    saved = workspace.store.read_artifact(event.artifact_ref)
    assert saved["operation"] == "inspect_route_inputs" and saved["execution_status"] == "error"
