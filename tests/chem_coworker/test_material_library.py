"""Cross-application material queries use one auditable offline evidence contract."""

from itertools import repeat
from pathlib import Path

import pytest
from rdkit import Chem

from cas_tools.stock_check import StockCheck
from chem_coworker.scientific_workspace import ScientificWorkspace
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from tests.chem_coworker import test_recipe_materials
from tests.chem_coworker.test_workspace_reported_experiments import _workspace


material_indexes = test_recipe_materials.indexes


@pytest.fixture
def workspace(tmp_path: Path, material_indexes: dict[str, Path]) -> ScientificWorkspace:
    return _workspace(tmp_path / "workspace", **material_indexes)


def _replay(workspace: ScientificWorkspace, ref: str) -> None:
    replay = workspace.replay(ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"]


def test_queries_are_discoverable_and_typed_and_snapshot_evidence_is_separate(workspace) -> None:
    material = workspace.materials()
    assert "check_many" in workspace.help("materials")[0]["example"]
    assert workspace.capabilities()["materials"]["unpinned_indexes"] == []
    resolved = material.resolve("67-56-1")
    assert resolved.smiles == "CO" and resolved.cas == "67-56-1" and resolved.mol.GetNumAtoms() == 2
    assert resolved.unpinned_indexes == ()
    assert workspace.call_summary(resolved.artifact_ref)["result_summary"]["status"] == "resolved"
    _replay(workspace, resolved.artifact_ref)
    batch = material.check_many([resolved, resolved.mol, "CO", "67-56-1", "unknown compound", "[Na+]", "O"])
    assert workspace.store.events()[-1].evidence_refs == (resolved.artifact_ref,)
    assert len(batch) == 7 and all(item.artifact_ref == batch.artifact_ref for item in batch)
    assert batch[0].local.status == batch[1].commercial.status == batch[3].literature.status == "matched"
    assert batch[0].suppliers.status == "matched" and batch[0].supplier_in_stock
    assert batch[2].identity.status == "ambiguous" and batch[4].identity.status == "unresolved"
    for item in (batch[2], batch[4]):
        assert item.status == "unknown" and all(source.status == "not_checked" for source in item.sources)
    assert batch[5].local.status == "no_match"
    assert batch[6].local.status == "matched" and batch[6].suppliers.status == "no_match"
    for detailed, omitted in ((True, 1), (False, 4)):
        summary = workspace.call_summary(batch.artifact_ref, detailed=detailed)["result_summary"]
        assert summary["checks_omitted"] == omitted and summary["availability_verified"] is False
        assert summary["checks"][2]["sources"]["local"] == "not_checked"
        assert summary["checks"][0]["sources"]["supplier"] == "matched"
    _replay(workspace, batch.artifact_ref)
    supplier = material.find_suppliers("CO", kind="smiles")
    assert supplier.records[0]["snapshot_date"] == "2026-08-02"
    assert supplier.supplier_in_stock and not supplier.truncated
    assert supplier.records == batch[0].suppliers.records


def test_exact_checks_dont_strip_stereochemistry_or_material_forms(workspace) -> None:
    material = workspace.materials()
    racemic = Chem.MolFromSmiles("C[C@H](O)Cl |&1:1|")
    batch = material.check_many([racemic, "CO followed by text", "CO", "[13CH3]O", "[Na+].[Cl-]"], kind="smiles")
    assert batch[0].status == "unknown" and batch[0].reason == "enhanced_stereo_not_indexed"
    assert batch[1].status == "invalid_structure"
    assert batch[2].local.status == batch[4].local.status == "matched"
    assert batch[3].local.status == "no_match"
    assert all(s.status == "not_checked" for check in batch.checks[:2] for s in check.sources)
    with pytest.raises(ValueError, match="search_substructure"):
        material.check_stock(compile_smarts("[#6]-[O]", validate=True))
    with pytest.raises(TypeError, match="collection"):
        material.check_many("CO")
    with pytest.raises(ValueError, match="500"):
        material.check_many(repeat("O"))
    assert workspace.store.read_artifact(workspace.store.events()[-1].artifact_ref)["execution_status"] == "error"
    with pytest.raises(ValueError, match="identifier kind"):
        material.check_stock("O", kind="unexpected")


def test_discovery_results_carry_evidence_without_becoming_stock_claims(workspace) -> None:
    material = workspace.materials()
    resolved = material.resolve("67-56-1")
    forms = material.find_forms(resolved)
    assert workspace.store.events()[-1].evidence_refs == (resolved.artifact_ref,)
    assert forms.status == "searched" and not forms.hits
    hits = material.search_substructure("[#6]-[O]", limit=1)
    assert hits.truncated and len(hits) == 1 and hits.matched_count == 2
    assert hits.hits[0].atom_indices == (0, 1)
    assert workspace.call_summary(hits.artifact_ref)["result_summary"]["matched_count"] == 2
    analogues = material.find_analogues(resolved.mol, min_similarity=0)
    assert analogues.hits and all(hit.canonical_smiles != "CO" for hit in analogues)
    assert all(hit.source_kind in {"local", "registry"} for hit in analogues)
    for result in (forms, hits, analogues):
        _replay(workspace, result.artifact_ref)


def test_defaults_and_missing_sources_are_visible(tmp_path, monkeypatch) -> None:
    for key in ("RETROSYNTHESIS_LOCAL_STOCK_INDEX", "RETROSYNTHESIS_STOCK_PORTFOLIO",
                "CORE_RETROSYNTHESIS_LITERATURE_INDEX"):
        monkeypatch.setenv(key, str(tmp_path / f"{key}.sqlite"))
    w = _workspace(tmp_path / "ws")
    result = w.materials().check_stock("O", kind="smiles")
    assert len(result.unpinned_indexes) == 3 and result.status == "unknown"
    assert all(s.status == "missing" for s in result.sources)
    payload = w.store.read_artifact(result.artifact_ref)["result"]
    assert set(payload["indexes"]) == set(result.unpinned_indexes)
    stock = payload["checks"][0]["stock"]
    assert StockCheck.from_dict(stock).local == result.local
    with pytest.raises(ValueError, match="each evidence"):
        StockCheck.from_dict({**stock, "sources": stock["sources"][:2]})
    with pytest.raises(ValueError, match="schema"):
        StockCheck.from_dict({**stock, "schema_version": "other"})
