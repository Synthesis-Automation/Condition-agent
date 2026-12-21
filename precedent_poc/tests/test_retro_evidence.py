"""Verify bond-specific precursor access and real offline workspace receipts."""

from pathlib import Path

import pytest

from precedent_poc import Database
from precedent_poc.build import build
from precedent_poc.checks.retro_evidence import check_precursors, reported_sites
from precedent_poc.tests.test_database import _sample
from tests.chem_coworker import test_recipe_materials
from tests.chem_coworker.test_workspace_reported_experiments import _workspace

_SITE = "[C:1](=O)Cl.[OH:2]C>>[C:1](=O)[O:2]C"
_MAPPED = (
    "[CH3:1][OH:2].[CH3:3][C:4](=[O:5])[Cl:6]>>[ClH:6].[CH3:1][O:2][C:4](=[O:5])[CH3:3]"
)
_PLAIN = "CO.CC(=O)Cl>>CC(=O)OC"
material_indexes = test_recipe_materials.indexes


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    directory = tmp_path_factory.mktemp("retro")
    _sample(directory, [("a", _MAPPED), ("b", _PLAIN)])
    return build(directory, workers=1)


def test_target_is_the_product_with_the_observed_bond(snapshot: Path) -> None:
    with Database(snapshot) as db:
        assert len(db.reactions(product="Cl")) == 1
        assert not list(reported_sites(db, "Cl", _SITE))
        assert not list(reported_sites(db, "[13CH3]OC(C)=O", _SITE))
        sites = list(reported_sites(db, "COC(C)=O", _SITE))
        assert [s.observation.observation_id for s in sites] == ["a", "b"]
        site = sites[0]
        assert site.observation.reference == "ref 'three'"
        assert [p.component_index for p in site.product_atoms] == [1, 1]
        assert [a.component_index for a in site.reactant_atoms] == [1, 0]
        assert [a.atom_map_number for a in site.reactant_atoms] == [4, 2]
        assert [a.atom_map_number for a in site.product_atoms] == [4, 2]


def test_checks_bind_to_site_order_and_preserve_distinct_stock_sources(
    snapshot: Path, tmp_path: Path, material_indexes: dict[str, Path]
) -> None:
    w = _workspace(tmp_path / "workspace", **material_indexes)
    before = len(w.store.events())
    with Database(snapshot) as db:
        sites = list(reported_sites(db, "COC(C)=O", _SITE))
        assert len(w.store.events()) == before
        checks = check_precursors(sites[1], w.materials())
        assert [c.identity.query for c in checks] == ["CC(=O)Cl", "CO"]
        assert checks[0].status == "unknown"
        assert checks[1].identity.status == "resolved"
        assert checks[1].local.status == "matched"
        assert checks[1].suppliers.records[0]["snapshot_date"] == "2026-08-02"
        assert checks[1].supplier_in_stock
        summary = w.call_summary(checks.artifact_ref)["result_summary"]
        assert summary["availability_verified"] is False
        mapped = check_precursors(sites[0], w.materials())
        assert mapped[1].local.status == "matched"
        assert mapped[1].suppliers.records == checks[1].suppliers.records
        # The same text is ambiguous in this fixture when read as an identifier.
        conflict = w.materials().check_stock("CO")
        assert conflict.identity.status == "ambiguous"
        assert all(source.status == "not_checked" for source in conflict.sources)
