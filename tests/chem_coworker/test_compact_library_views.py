"""Compact projections retain local row handles and the limits of saved evidence."""

from dataclasses import replace
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.material_routes import RouteMaterial, RouteMaterials
from chem_coworker.scientific_workspace.precedent_routes import Neighbor, NeighborPage
from tests.chem_coworker import test_precedent_library_search, test_recipe_materials
from tests.chem_coworker.test_workspace_reported_experiments import _workspace


library_root = test_precedent_library_search.library_root
material_indexes = test_recipe_materials.indexes


def test_search_and_observation_previews_use_saved_rows(library_root: Path) -> None:
    with ScientificWorkspace.session(library_root) as workspace:
        library = workspace.precedents()
        page = library.find_molecule("COCC", limit=1)
        records = library.get_observations(["ether", "missing", "alcohol"])
        count = len(workspace.store.events())
        assert workspace.preview(page.artifact_ref) == page.preview()
        assert workspace.preview(records.artifact_refs[0]) == records.preview()
        assert "truncated" in repr(page) and "next_offset=1" in repr(page)
        assert "product" in page.preview(columns=["matched_side"])
        assert page.get(1) is page.hits[0] and "observation" not in vars(page.get(1))
        assert "missing" in repr(records) and "ether" in records.preview()
        assert records.get(1).yield_pct == 0 and records.get(2).yield_pct is None
        assert "1 | 0" in records.preview(columns=["yield_pct"], limit=1)
        detail = records.preview(columns=["yield_pct"], offset=1)
        assert "2 | - |" in detail and "unreported" in detail
        blocked = replace(records.get(2), source_transfer_blocked=True)
        assert "transfer blocked" in replace(records, records=(blocked,)).preview(columns=["yield_pct"])
        assert "id" not in records.rows()[0] and "graph" not in vars(records.get(1))
        assert records.filter(lambda o: o.observation_id == "alcohol").get(1) is records.get(2)
        assert len(workspace.store.events()) == count
        for collection in (records, page):
            with pytest.raises(ValueError):
                collection.get(0)
            with pytest.raises(ValueError):
                collection.preview(columns=["invented"])


def test_material_views_keep_identity_and_stock_limits(tmp_path: Path, material_indexes: dict) -> None:
    workspace = _workspace(tmp_path / "workspace", **material_indexes)
    materials = workspace.materials()
    batch = materials.check_many(["67-56-1", "CO", "CO", "unknown"])
    matches = materials.search_substructure("[#6]-[O]", limit=1)
    supplier = materials.find_suppliers("CO", kind="smiles")
    count = len(workspace.store.events())
    assert workspace.preview(batch.artifact_ref) == batch.preview()
    assert workspace.preview(matches.artifact_ref) == matches.preview()
    assert "1-3 of 4" in repr(batch) and "ambiguous" in batch.preview(columns=["query"])
    assert "not_checked" in repr(batch[1]) and "Current stock is unverified" in repr(batch[0])
    assert batch.get(3) is batch[2] and batch.get(3) is not batch.get(2)
    assert "transfer blocked" in replace(batch, source_transfer_blocked=True).preview()
    assert "truncated" in repr(matches) and matches.get(1) is matches.hits[0]
    assert "2026-08-02" in repr(supplier) and supplier.get(1) is supplier.records[0]
    assert "Current stock is unverified" in supplier.preview(columns=["supplier"])
    leaf = RouteMaterial("CO", "excluded", False, "explicitly_unavailable", batch[0], {},
                         None, "terms_not_supplied", None)
    leaves = RouteMaterials("receipt", "route", (leaf,), ("offline",), "scope", ())
    assert "excluded" in repr(leaves) and leaves.get(1) is leaf
    assert len(workspace.store.events()) == count


def test_unlinked_routes_stay_inferred_with_custom_columns() -> None:
    link = Neighbor("CO>>C", "route", "reaction", "ambiguous", "route_only", "receipt", None)
    page = NeighborPage("upstream", "checked", 1, 1, 3, 2, links=(link,))
    text = page.preview(columns=["reaction_smiles"])
    assert "Inferred" in text and "unlinked" in text and "next_offset=2" in text
    assert page.get(1) is link
