"""Use the recorded source components when checking a reported recipe against stock."""

from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from cas_tools.molecule_index import build_canonical_molecule_index
from cas_tools.stock_portfolio import StockSourceDefinition, build_stock_portfolio
from chem_coworker.scientific_workspace import ScientificWorkspace
from tests.chem_coworker.test_workspace_reported_experiments import _workspace
from tests.condition_recommender.test_reported_experiments import catalog, source_record


def _component(key: str, *identifiers: tuple[str, str], volume: float | None = None) -> dict[str, Any]:
    return {
        "component_key": key, "source_role_hint": "solvent" if volume else "reagent",
        "identifiers": [{"identifier_type": kind, "value": value} for kind, value in identifiers],
        "amount": {"value": volume, "unit": "mL"} if volume else None,
    }


@pytest.fixture(scope="module")
def indexes(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    directory = tmp_path_factory.mktemp("recipe")
    staged = source_record("staged", conditions={
        "declared_stage_count": 2,
        "components": [
            _component("first", ("smiles", "CO"), volume=4),
            _component("unknown", ("name", "Unidentified additive A")),
            _component("contradiction", ("name", "Water"), ("smiles", "CO")),
            _component("second", ("smiles", "CO"), volume=2),
            _component("ion", ("smiles", "[Na+]")),
        ],
        "stages": [
            {"stage_index": 1, "component_keys": ["first", "unknown", "contradiction"]},
            {"stage_index": 2, "component_keys": ["second", "ion"]},
        ],
    })
    staged["source"]["source_transfer_blocked"] = True
    unchecked = source_record("wrong-source")
    unchecked["source"]["raw_fields"]["source_observation"]["observation_id"] = "different"
    evidence = catalog(directory, [staged, unchecked, source_record("empty", conditions={"components": []})])

    local_csv, local = directory / "local.csv", directory / "local.sqlite"
    # A local name collides with the source SMILES. The stocked salt is not a bare ion.
    local_csv.write_text(
        "compound_smiles,material_id,source_kind,name,cas\n"
        "C#C,1,local,CO,\nCO,2,local,Methanol,67-56-1\nCO,,registry,Methanol,67-56-1\n"
        "O,3,local,Water,7732-18-5\n[Na+].[Cl-],4,local,Sodium chloride,7647-14-5\n", "utf-8",
    )
    build_canonical_molecule_index(
        local_csv, local, provenance_columns=("material_id", "source_kind", "name", "cas"),
    )
    lit_csv, literature = directory / "mentions.csv", directory / "mentions.sqlite"
    lit_csv.write_text("compound_smiles,citation\nCO,Paper A\n", "utf-8")
    build_canonical_molecule_index(lit_csv, literature, provenance_columns=("citation",))
    supplier_smi, supplier = directory / "offers.smi", directory / "offers.sqlite"
    supplier_smi.write_text("CO\tM-1\n", "utf-8")
    build_stock_portfolio((StockSourceDefinition(
        path=str(supplier_smi), supplier="Supplier", collection="Offers", snapshot_date="2026-08-02",
        availability_status="in_stock", evidence_level="supplier_in_stock", terminal_eligible=False,
        source_url="https://example.test", terms_url="https://example.test",
    ),), supplier)
    return {
        "evidence_catalog": evidence, "local_stock_index": local,
        "literature_molecule_index": literature, "stock_portfolio": supplier,
    }


@pytest.fixture
def workspace(tmp_path: Path, indexes: dict[str, Path]) -> ScientificWorkspace:
    return _workspace(tmp_path / "workspace", **indexes)


def test_recipe_checks_preserve_source_order_identifiers_and_stage_amounts(workspace: ScientificWorkspace) -> None:
    obs = workspace.precedents().get_observation("staged")
    batch = workspace.materials().check_recipe(obs)
    assert batch.status == "checked" and batch.observation_id == obs.observation_id
    assert batch.source_ref == obs.artifact_ref and batch.source_transfer_blocked
    assert "SOURCE_EVIDENCE_REQUIRES_REVIEW" in batch.warnings
    assert len(batch) == 5 and tuple(item.component for item in batch) == obs.report.components
    assert [item.component.stage_index for item in batch] == [1, 1, 1, 2, 2]
    assert [batch[i].component.amount for i in (0, 3)] == [4, 2]
    first, unknown, conflict, second, ion = batch
    assert first.component.identifier_type == "smiles" and first.component.amount_unit == "mL"
    assert first.identity == second.identity and first.identity.smiles == first.identity.query == "CO"
    assert first.identity.status == "resolved" and first.status == "readily_available"
    assert first.local.records[0]["material_id"] == "2"
    assert first.commercial.status == first.literature.status == first.suppliers.status == "matched"
    assert unknown.identity.status == "unresolved" and unknown.reason == "identity_unresolved"
    assert conflict.component.source_identifiers == (("name", "Water"), ("smiles", "CO"))
    assert conflict.identity.status == "ambiguous" and conflict.reason == "identity_ambiguous"
    assert "SOURCE_IDENTIFIERS_REQUIRE_REVIEW" in conflict.identity.warnings
    for item in (conflict, unknown):
        assert item.identity.smiles is None and item.status == "unknown"
        assert all(channel.status == "not_checked" for channel in (
            item.local, item.commercial, item.suppliers, item.literature,
        ))
    assert ion.identity.smiles == "[Na+]" and ion.local.status == "no_match"

    event = workspace.store.events()[-1]
    assert event.artifact_ref == batch.artifact_ref and event.evidence_refs == (obs.artifact_ref,)
    receipt = workspace.store.read_artifact(batch.artifact_ref)
    assert receipt["operation"] == "check_recipe_materials" and receipt["execution_status"] == "completed"
    assert receipt["arguments"] == {"source_ref": obs.artifact_ref, "observation_id": "staged"}
    replay = workspace.replay(batch.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"]


def test_recipe_check_uses_saved_report_and_rejects_unlinked_inputs(workspace: ScientificWorkspace) -> None:
    obs = workspace.precedents().get_observation("staged")
    modified = replace(obs, report=replace(obs.report, components=()), source_transfer_blocked=False)
    checked = workspace.materials().check_recipe(modified)
    assert checked.source_transfer_blocked and tuple(item.component for item in checked) == obs.report.components

    # A copied payload saved as an agent-authored file cannot substitute for a scientific call.
    original = workspace.store.read_artifact(obs.artifact_ref)
    copy = workspace.store.append("derived_file", {**original, "origin": "agent_authored"})
    for ref, oid in ((copy.artifact_ref, "staged"), (obs.artifact_ref, "empty")):
        event = workspace.run("check_recipe_materials", {"source_ref": ref, "observation_id": oid})
        assert workspace.store.read_artifact(event.artifact_ref)["execution_status"] == "error"


def test_no_report_and_empty_report_remain_distinct(workspace: ScientificWorkspace) -> None:
    observations = workspace.precedents().get_observations(["wrong-source", "empty"])
    materials = workspace.materials()
    unchecked, empty = (materials.check_recipe(obs) for obs in observations)
    assert unchecked.status == "no_report" and unchecked.source_transfer_blocked
    assert empty.status == "no_components"
    assert len(unchecked) == len(empty) == 0
    assert unchecked.artifact_ref != empty.artifact_ref
    assert unchecked.source_ref == empty.source_ref == observations.artifact_refs[0]
