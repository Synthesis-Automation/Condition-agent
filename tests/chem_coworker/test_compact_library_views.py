"""Compact projections retain local row handles and the limits of saved evidence."""

from dataclasses import replace
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.material_routes import RouteMaterial, RouteMaterials
from chem_coworker.scientific_workspace.precedent_routes import Neighbor, NeighborPage
from core_retrosynthesis.processed_routes import build_processed_route_catalog
from tests.chem_coworker import test_precedent_library_search, test_recipe_materials
from tests.chem_coworker.test_workspace_reported_experiments import _workspace
from tests.core_retrosynthesis_tests.test_processed_routes import _wrapper, _write


library_root = test_precedent_library_search.library_root
material_indexes = test_recipe_materials.indexes


def test_exact_transformation_preview_keeps_reported_assay_basis(library_root: Path) -> None:
    with ScientificWorkspace.session(library_root) as workspace:
        page = workspace.precedents().find_transformation("CO.CCBr>>CCOC")
        hit = page.get(1)
        assert hit.details["measurement_bases"] == ["isolated"] and hit.details["yield_pct"] == 0
        count = len(workspace.store.events())
        text = page.preview(columns=["yield_pct", "measurement_bases"])
        assert f"1 | {hit.details['yield_pct']} | isolated |" in text
        assert len(workspace.store.events()) == count and "observation" not in vars(hit)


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


def test_digest_ids_stay_accessible_without_repeating_them_in_previews(library_root: Path) -> None:
    workspace = ScientificWorkspace(library_root)
    library = workspace.precedents()
    page = library.find_molecule("COCC", limit=1)
    records = library.get_observations(["ether", "alcohol"])
    before = len(workspace.store.events())
    ids = ("SOBS1:" + "a" * 64, "OBS1:" + "b" * 64)
    ref = "REF1:" + "c" * 64
    hits = tuple(replace(page.get(1), observation_id=oid, reference_id=ref) for oid in ids)
    page = replace(page, hits=(*hits, hits[0]))
    records = replace(records, records=tuple(
        replace(row, observation_id=oid, reference_id=ref) for row, oid in zip(records, ids, strict=True)
    ))
    for collection in (page, records):
        text = collection.preview()
        assert all(oid not in text for oid in (*ids, ref))
        assert "S# local" in text and ".get(id)" in text
        assert "1 | S1 |" in text and "2 | S1 |" in text
        assert "2 | S1 |" in collection.preview(offset=1, limit=1)
        full = collection.preview(columns=["observation_id", "reference_id", "source"])
        assert all(oid in full for oid in (*ids, ref))
        assert collection.get(1).observation_id == ids[0] and collection.get(2).reference_id == ref
    assert "same observation as row 1" in page.preview(offset=2)
    assert "same observation" not in page.filter(lambda hit: hit is hits[1]).preview()
    assert "unreported" in records.preview() and "0" in records.preview()
    assert records.rows()[0]["observation_id"] == ids[0]
    assert all("observation" not in vars(hit) for hit in hits)
    assert len(workspace.store.events()) == before


def test_mixed_ids_keep_short_names_and_distinguish_routes(library_root: Path) -> None:
    page = ScientificWorkspace(library_root).precedents().find_molecule("COCC", limit=1)
    first = replace(page.get(1), observation_id="SOBS1:" + "a" * 64, reference_id="REF1:" + "b" * 64)
    short = replace(first, observation_id="short-id", reference_id="S1")
    mixed = replace(page, hits=(first, short, replace(first, observation_id=None, reference_id=None)))
    assert "1 | … | S2 |" in mixed.preview() and "2 | short-id | S1 |" in mixed.preview()
    assert "unlinked" in mixed.preview()
    routes = replace(page, operation="get_routes", hits=tuple(
        replace(first, details={"route_id": name, "link_scope": "catalog_membership_only_graph_unchecked"})
        for name in ("route-a", "route-b")
    ))
    text = routes.preview()
    assert "route-a" in text and "route-b" in text and "same observation as row 1" in text
    assert "catalog_membership_only_graph_unchecked" in text
    assert first.observation_id not in text and first.observation_id in routes.preview(columns=["observation_id"])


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


def test_route_preview_discloses_omitted_memberships_and_missing_routes(tmp_path: Path) -> None:
    routes, steps, index = (tmp_path / name for name in ("routes.gz", "steps.gz", "catalog.sqlite"))
    _write(routes, [_wrapper()])
    _write(steps, [
        {"observation_id": "obs-root", "source": {"source_record_id": "root"}},
        {"observation_id": "obs-a", "source": {"source_record_id": "methanol"}},
        {"observation_id": "obs-b", "source": {"source_record_id": "methanol"}},
    ])
    build_processed_route_catalog(routes, steps, index)
    workspace = _workspace(tmp_path / "workspace", route_catalog=index)
    ref = workspace.run("get_routes", {"route_ids": ["US_TEST_0", "US_ABSENT"]}).artifact_ref
    count = len(workspace.store.events())
    page = workspace.precedents().from_search(ref)
    assert [hit.observation_id for hit in page] == ["obs-root"]
    text = workspace.preview(ref)
    assert text == page.preview()
    assert "US_TEST_0 | unresolved | root | obs-root" in text
    for view in (text, workspace.preview(ref, columns=["observation_id"], offset=1)):
        for label in ("Omitted memberships", "missing=1", "ambiguous=1", "US_TEST_0", "US_ABSENT"):
            assert label in view
    assert len(workspace.store.events()) == count
