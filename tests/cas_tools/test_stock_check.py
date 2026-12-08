"""Exact starting-material evidence and conservative stock-list cleanup."""

import csv
import json

from cas_tools.commercial_stock import commercial_stock_rows
from cas_tools.local_stock import build_local_stock
from cas_tools.molecule_index import build_canonical_molecule_index
from cas_tools.stock_check import StockChecker, StockSources, check_stock
from cas_tools.stock_portfolio import StockSourceDefinition, build_stock_portfolio


def _write_rows(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        csv.writer(handle).writerows(rows)


def test_local_stock_audit_recovers_only_a_unique_exact_peer(tmp_path, monkeypatch):
    source = tmp_path / "stocking_list.csv"
    local = tmp_path / "local.sqlite"
    cleaned = tmp_path / "cleaned.csv"
    _write_rows(source, (
        ("序号", "名称", "物料.规格型号", "CAS", "SMILES"),
        ("1", "Ethanol", "grade A", "64-17-5", "CCO"),
        ("2", "materialName", "grade B", "64-17-5", "OCC"),
        ("3", "", "", "different", "OCC"),
        ("4", "Aldehyde", "", "", "CC=O"),
        ("5", "aldehyde", "", "", "CCC=O"),
        ("6", "Invalid", "", "", "bad"),
    ))
    original = source.read_bytes()
    def build_in_destination_directory(combined, staged, **kwargs):
        # Windows moves retain permissions from the original directory.
        assert staged.parent == local.parent
        assert combined.parent != local.parent
        return build_canonical_molecule_index(combined, staged, **kwargs)

    monkeypatch.setattr("cas_tools.local_stock.build_canonical_molecule_index", build_in_destination_directory)
    report = build_local_stock(source, local, cleaned)
    assert source.read_bytes() == original
    assert report.name_status_counts == {
        "as_listed": 2, "recovered_from_matching_record": 1, "needs_review": 3,
    }
    assert report.structure_issue_counts == {"invalid_structure": 1}
    sources = StockSources(local, tmp_path / "missing.sqlite", tmp_path / "missing-literature.sqlite")
    stock = check_stock("C(C)O", sources=sources)
    assert stock.level == 1
    assert stock.terminal_evidence() == "local_stock_list"
    records = {record["material_id"]: record for record in stock.sources[0].records}
    assert records["2"]["original_name"] == "materialName"
    assert records["2"]["name"] == "Ethanol"
    assert records["2"]["name_source_material_id"] == "1"
    assert records["2"]["specification"] == "grade B"
    assert records["3"]["name"] == "Material 3"
    assert stock.sources[1].status == "missing"
    registry = next(item for item in stock.sources if item.source == "registry")
    assert registry.records[0]["substance_id"] == "cas:64-17-5"
    assert json.loads(registry.records[0]["aliases_json"])
    thf = check_stock("C1CCOC1", sources=sources)
    assert thf.level == 1 and thf.sources[0].status == "no_match"
    assert thf.terminal_evidence() == "common_commercial_registry"
    assert thf.terminal_evidence(allow_common_commercial=False) is None
    assert check_stock("C1CCOC1.O", sources=sources).level is None
    assert report.overlapping_structures == 1
    assert report.index.unique_molecules == 3 + report.commercial_structures - 1
    assert len(cleaned.read_text(encoding="utf-8-sig").splitlines()) == 7


def test_commercial_policy_holds_conflicts_and_missing_forms(tmp_path):
    registry = tmp_path / "substances.jsonl"
    policy = tmp_path / "commercial.json"
    approved = {
        "cas:64-19-7": "CC(=O)O", "cas:116-09-6": "CC(=O)CO",
        "cas:7647-14-5": "[Na+].[Cl-]", "cas:64-17-5": "CCO",
    }
    policy.write_text(json.dumps({"schema_version": "common_commercial.v1",
                                  "expected_smiles_by_substance_id": approved}), "utf-8")
    rows = (
        ("64-19-7", "Acetic acid", "CC(O)=O"),
        ("116-09-6", "Hydroxyacetone", "CC(=O)O"),
        ("7647-14-5", "Sodium chloride", None),
        ("67-56-1", "Unlisted methanol", "CO"),
    )
    registry.write_text("\n".join(json.dumps(dict(id=f"cas:{cas}", cas=cas, name=name,
                                                 smiles=smiles)) for cas, name, smiles in rows), "utf-8")
    admitted, held = commercial_stock_rows(policy, registry)
    assert [record["substance_id"] for record in admitted] == ["cas:64-19-7"]
    assert held == {"cas:116-09-6": "structure_conflict", "cas:7647-14-5": "missing_structure",
                    "cas:64-17-5": "registry_id_missing"}


def test_supplier_and_literature_evidence_preserve_exact_forms_and_failures(tmp_path):
    source = tmp_path / "supplier.smi"
    source.write_text("CCO\ts-1\nCO\ts-2\n", encoding="utf-8")
    supplier = tmp_path / "supplier.sqlite"
    build_stock_portfolio((StockSourceDefinition(
        path=str(source), supplier="Supplier", collection="In stock", snapshot_date="2026-08-02",
        availability_status="in_stock", evidence_level="supplier_in_stock",
        terminal_eligible=False, source_url="https://example.test", terms_url="https://example.test",
    ),), supplier)
    literature = tmp_path / "literature.sqlite"
    lit_csv = tmp_path / "literature.csv"
    _write_rows(lit_csv, (
        ("compound_smiles", "reaction_id", "citation"),
        ("OCC", "rx-1", "First citation"),
        ("C[C@H](O)F", "rx-2", "Second citation"),
        ("Oc1ccccn1", "rx-3", "Third citation"),
        ("[Na+].CC(=O)[O-]", "rx-4", "Fourth citation"),
    ))
    build_canonical_molecule_index(lit_csv, literature, provenance_columns=("reaction_id", "citation"))
    local = tmp_path / "corrupt.sqlite"
    local.write_text("corrupt", encoding="utf-8")

    with StockChecker(StockSources(local, supplier, literature)) as checker:
        ethanol = checker.check("CCO")
        assert ethanol is checker.check("[CH3:1]CO")
        assert ethanol.status == "maybe_available"
        assert [source.status for source in ethanol.sources] == ["error", "matched", "matched", "error"]
        assert ethanol.terminal_evidence() is None
        assert ethanol.terminal_evidence(allow_supplier_purchase=True) == "supplier_purchase_required"
        assert ethanol.sources[1].records[0]["snapshot_date"] == "2026-08-02"
        assert ethanol.sources[2].records[0]["citation"] == "First citation"
        literature_only = checker.check("C[C@H](O)F")
        assert literature_only.level == 2
        assert literature_only.terminal_evidence(allow_supplier_purchase=True) is None
        for unmatched in ("C[C@@H](O)F", "CC(O)F", "O=c1cccc[nH]1", "CC(=O)[O-]"):
            assert checker.check(unmatched).status == "unknown"
        assert checker.check("CC(=O)[O-].[Na+]").level == 2
        assert checker.check("C[C@H](O)F |&1:1|").reason == "enhanced_stereo_not_indexed"
