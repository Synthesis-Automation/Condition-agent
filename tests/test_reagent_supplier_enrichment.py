"""Use tiny, synthetic supplier snapshots for commercial evidence regressions."""

import json
from pathlib import Path
import shutil
import sqlite3
import sys

import pytest

from cas_tools.stock_portfolio import StockSourceDefinition, build_stock_portfolio
from reagent_poc.products import PRODUCTS_PATH
from reagent_poc.suppliers import enrich_suppliers, main, product_proposals


@pytest.fixture(scope="module")
def portfolio(tmp_path_factory: pytest.TempPathFactory) -> Path:
    directory = tmp_path_factory.mktemp("supplier-leads")
    sources = []
    for supplier, lines in (
        ("A", "OCC\tA-001\n[Ni+2].[Cl-].[Cl-]\tA-002\n[2H]OC\tA-003\n"),
        ("B", "CCO\tB-001\n"),
    ):
        path = directory / f"{supplier}.smi"
        path.write_text(lines, encoding="utf-8")
        sources.append(
            StockSourceDefinition(
                path=str(path),
                supplier=supplier,
                collection="Development",
                snapshot_date="2026-02-01",
                availability_status="catalog_listed",
                evidence_level="catalog_listed",
                terminal_eligible=False,
                source_url="https://example.test/data",
                terms_url="https://example.test/terms",
            )
        )
    output = directory / "portfolio.sqlite"
    build_stock_portfolio(sources, output)
    return output


def test_ordered_supplier_graph_matches_preserve_distinct_dates_and_codes(
    portfolio: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("RETROSYNTHESIS_STOCK_PORTFOLIO", str(portfolio))
    ids = [
        "cas:64-17-5",
        "cas:7718-54-9",
        "cas:64-17-5",
        "cas:7791-20-0",
        "cas:67-56-1",
    ]
    result = enrich_suppliers(ids)
    assert result == enrich_suppliers(iter(ids), portfolio=portfolio)
    assert result["schema_version"] == "supplier_enrichment.v1"
    assert result["portfolio"]["status"] == "available"
    assert result["summary"]["matched_ids"] == 2
    assert result["summary"]["distinct_ids"] == 4
    assert [r["rank"] for r in result["rows"]] == [1, 2, 3, 4, 5]
    assert [r["substance_id"] for r in result["rows"]] == ids
    ethanol, anhydrous, _, hydrate, methanol = result["rows"]
    assert ethanol["canonical_smiles"] == "CCO"
    assert ethanol["match_scope"] == "substance_graph_only"
    assert [r["supplier_record_id"] for r in ethanol["offers"]] == ["A-001", "B-001"]
    first = ethanol["offers"][0]
    assert first["snapshot_date"] == "2026-02-01"
    assert first["stock_evidence"] == "catalog_listed"
    assert first["terms_url"] == "https://example.test/terms"
    assert {"form", "terminal_eligible", "source_role", "source_path"}.isdisjoint(first)
    assert anhydrous["offers"][0]["supplier_record_id"] == "A-002"
    assert hydrate["status"] == methanol["status"] == "no_match"
    limited = enrich_suppliers(ids[:1], portfolio=portfolio, provenance_limit=1)[
        "rows"
    ][0]
    assert limited["offer_count"] == 2 and limited["truncated"]
    assert limited["offers"] == [first]


def test_unchecked_rows_are_distinct_from_absent_supplier_matches(
    tmp_path: Path,
    portfolio: Path,
) -> None:
    # Water content remains open for hydrated RuCl3. Me-DalPhos now has
    # a complete drawing, so the empty result for it is a checked miss.
    inputs = [
        "unknown", "cas:14898-67-0", "cas:98327-87-8", "registry-row:27035",
        "cas:1219080-77-9",
    ]
    report = enrich_suppliers(inputs, portfolio=portfolio)
    assert [e["status"] for e in report["rows"]] == [
        "unknown_id",
        "missing_graph",
        "ambiguous_graph",
        "incomplete_graph",
        "no_match",
    ]
    assert not any(e["offers"] for e in report["rows"])
    index = tmp_path / "missing.sqlite"
    assert (
        enrich_suppliers(["cas:64-17-5"], portfolio=index)["rows"][0]["status"]
        == "missing_index"
    )
    assert not index.exists()
    index.write_bytes(b"not sqlite")
    assert (
        enrich_suppliers(["cas:64-17-5"], portfolio=index)["rows"][0]["status"]
        == "index_error"
    )


def test_mixed_private_and_supplier_index_is_rejected(
    portfolio: Path, tmp_path: Path
) -> None:
    mixed = tmp_path / "mixed.sqlite"
    shutil.copyfile(portfolio, mixed)
    with sqlite3.connect(mixed) as con:
        con.execute(
            "UPDATE sources SET evidence_level='physically_available' WHERE supplier='B'"
        )
    con.close()
    report = enrich_suppliers(["cas:64-17-5"], portfolio=mixed)
    assert report["portfolio"] == {"status": "index_error"}
    assert report["rows"][0]["offers"] == []


def test_proposals_keep_conflicts_and_existing_keys_separate(tmp_path: Path) -> None:
    candidate = {
        "supplier": "TCI",
        "code": "D5038",
        "name": "XPhos",
        "form": "substance",
        "cas": "564483-18-7",
        "details": "Test record",
        "url": "https://example.test/p",
        "as_of": "2026-03-20",
    }
    conflict = dict(candidate, code="new", cas="64-17-5")
    path = tmp_path / "proposals.json"
    path.write_text(
        json.dumps({"version": "products.1", "products": [candidate, conflict]})
    )
    before = path.read_bytes()
    linked, held = product_proposals(path)
    assert linked["collision"] and linked["substance_id"] == "cas:564483-18-7"
    assert not held["collision"] and held["status"] == "conflict"
    assert held["substance_id"] is None and path.read_bytes() == before
    path.write_text(
        json.dumps({"version": "products.1", "products": [candidate, candidate]})
    )
    with pytest.raises(ValueError, match="Duplicate supplier"):
        product_proposals(path)


def test_seed_proposals_validate_independently_of_supplier_graph_index(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    output = tmp_path / "proposals.json"
    seed = PRODUCTS_PATH.with_name("proposals.v1.json")
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "suppliers",
            "--proposals",
            str(seed),
            "--output",
            str(output),
        ],
    )
    main()
    report = json.loads(output.read_text("utf-8"))
    assert "portfolio" not in report
    by_code = {row["product"]["code"]: row for row in report["proposals"]}
    assert by_code["359270"]["substance_id"] == "cas:865-48-5"
    assert by_code["526460"]["substance_id"] == "cas:161265-03-8"
    assert by_code["745979"]["product"]["ligand"] == "tBuBrettPhos"
    assert by_code["745979"]["substance_id"] == "cas:1536473-72-9"
    assert by_code["230235"]["product"]["name"] == "Diphenylphosphinic chloride"
    assert by_code["230235"]["substance_id"] == "cas:1499-21-4"
    for row in report["proposals"]:
        assert (
            row["status"] == "linked" and row["substance_id"] and not row["collision"]
        )


def test_cli_accepts_ranked_rows_and_does_not_replace_inputs(
    portfolio: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    ranked, output = tmp_path / "ranked.json", tmp_path / "out.json"
    ranked.write_text(json.dumps({"rows": [{"substance_id": "cas:64-17-5"}]}))
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "suppliers",
            str(ranked),
            "--output",
            str(output),
            "--portfolio",
            str(portfolio),
        ],
    )
    main()
    assert json.loads(output.read_text("utf-8"))["summary"]["matched_ids"] == 1
    before = output.read_bytes()
    with pytest.raises(SystemExit):
        main()
    assert output.read_bytes() == before


@pytest.mark.parametrize("bad", ["cas:64-17-5", {"cas:64-17-5"}, [None], [""]])
def test_ranked_ids_require_ordered_nonempty_strings(bad: object) -> None:
    with pytest.raises(ValueError):
        enrich_suppliers(bad)
