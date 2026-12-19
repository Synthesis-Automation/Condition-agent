"""Cross-check source identifiers before assigning exact stock evidence."""

from pathlib import Path

import pytest

from cas_tools.material_checks import MaterialRequest, check_materials
from cas_tools.molecule_index import build_canonical_molecule_index
from cas_tools.stock_check import StockSources, check_stock


@pytest.fixture
def sources(tmp_path: Path) -> StockSources:
    source, local = tmp_path / "source.csv", tmp_path / "local.sqlite"
    source.write_text("compound_smiles,material_id,source_kind,name,cas\nCCO,1,local,Ethanol,64-17-5\n", "utf-8")
    build_canonical_molecule_index(
        source, local, provenance_columns=("material_id", "source_kind", "name", "cas"),
    )
    return StockSources(local, tmp_path / "supplier.sqlite", tmp_path / "literature.sqlite")


def test_inconsistent_exact_identifiers_leave_all_sources_unchecked(sources: StockSources) -> None:
    primary = ("cas", "64-17-5")
    conflicting = (
        ("cas", "9999999-99-5"),  # Passes the checksum but has no graph in the test sources.
        ("cas", "77-77-7"),  # Invalid checksum.
        ("substance_id", "unindexed:99"),
        ("smiles", "O"),
        ("smiles", "invalid structure"),
    )
    requests = [MaterialRequest(primary[1], primary[0], (primary, extra)) for extra in conflicting]
    for result in check_materials(sources, requests):
        assert result.identity.status == "ambiguous"
        assert "SOURCE_IDENTIFIERS_REQUIRE_REVIEW" in result.identity.warnings
        assert result.stock.canonical_smiles is None
        assert all(item.status == "not_checked" for item in result.stock.sources)


def test_consistent_identifiers_preserve_graph_and_original_query(sources: StockSources) -> None:
    request = MaterialRequest("64-17-5", "cas", (
        ("cas", "64-17-5"), ("substance_id", "cas:64-17-5"), ("name", "EtOH"), ("smiles", "OCC"),
    ))
    result, = check_materials(sources, [request])
    assert result.identity.status == "resolved" and result.identity.query == "64-17-5"
    assert result.stock.local.status == "matched" and result.stock.canonical_smiles == "CCO"


def test_a_misplaced_stock_index_is_never_literature_evidence(sources: StockSources) -> None:
    wrong = StockSources(sources.literature, sources.supplier, sources.local)
    result = check_stock("CCO", sources=wrong)
    assert result.status == "unknown"
    assert result.literature.status == "error" and not result.literature.records
    assert "stock" in result.literature.error.lower()
