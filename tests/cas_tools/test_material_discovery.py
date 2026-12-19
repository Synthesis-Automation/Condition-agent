"""Local discovery retains exact identity, source boundaries and search limits."""

import csv
import json
from pathlib import Path

import pytest

from cas_tools.material_discovery import MaterialSearch, discover_materials
from cas_tools.molecule_index import build_canonical_molecule_index


def _index(tmp_path: Path, smiles: list[str], *, legacy: bool = False) -> Path:
    columns = ["material_id", "name", "cas", "source_row"]
    if not legacy:
        columns.extend(("source_kind", "substance_id"))
    csv_path = tmp_path / "list.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["compound_smiles", *columns])
        for i, entry in enumerate(smiles, 1):
            source, _, form = entry.rpartition(":")
            source = source or "local"
            row = [form, str(i) if source == "local" else "", f"entry {i}", f"cas-{i}", str(i + 10)]
            if not legacy:
                row.extend((source, f"id-{i}" if source == "registry" else ""))
            writer.writerow(row)
    path = tmp_path / "list.sqlite"
    build_canonical_molecule_index(csv_path, path, provenance_columns=columns)
    return path


def test_forms_preserve_stereo_isotope_and_source_records(tmp_path: Path) -> None:
    path = _index(tmp_path, [
        "C[C@H](F)N", "C[C@H](F)[NH3+].[Cl-]", "registry:[Cl-].C[C@H](F)[NH3+]",
        "C[C@@H](F)[NH3+].[Cl-]", "C[C@H](F)[NH3+].[37Cl-]", "[13CH3][C@H](F)[NH3+]",
        "C[C@H](F)[NH3+]", "C[C@H](F)N.O", "C[C@H](F)N.[Na+].[Cl-]", "CC(F)[NH3+]",
    ])
    before = path.read_bytes()
    result = discover_materials(path, "[CH3:1][C@H](F)N", mode="forms")
    assert result.status == "searched" and result.matched_count == 3 and not result.truncated
    assert result.scanned_count == 10
    assert {hit.material_id for hit in result.hits} == {"2", "7", None}
    registry, = [hit for hit in result.hits if hit.source_kind == "registry"]
    assert registry.substance_id == "id-3" and registry.source_row == "13"
    assert registry.name == "entry 3" and registry.cas == "cas-3"
    assert all(hit.similarity is None and hit.canonical_smiles != result.canonical_smiles for hit in result.hits)
    assert MaterialSearch.from_dict(json.loads(json.dumps(result.to_dict()))) == result
    assert path.read_bytes() == before


def test_salt_query_excludes_exact_and_unsupported_mixtures(tmp_path: Path) -> None:
    path = _index(tmp_path, [
        "CC(=O)O", "[Na+].CC(=O)[O-]", "CC(=O)[O-].[K+]", "CC(=O)O.CC", "CC(=O)[O-].[Ca+2]",
    ])
    result = discover_materials(path, "CC([O-])=O.[Na+]", mode="forms")
    assert {h.material_id for h in result.hits} == {"1", "3"}
    for query in ("CC(=O)O.CC", "CCN.Cl", "CCN.[Cl-].[Na+]", "CC(=O)[O-].[Ca+2]"):
        page = discover_materials(path, query, mode="forms")
        assert page.status == "unsupported_query" and page.warnings and not page.hits
        assert page.scanned_count == 0


def test_analogues_rank_by_chiral_similarity_and_exclude_exact(tmp_path: Path) -> None:
    path = _index(tmp_path, ["C[C@H](F)N", "C[C@@H](F)N", "CCO", "CC", "CCC"])
    result = discover_materials(path, "[CH3:1][C@H](F)N", mode="analogues", min_similarity=0.0)
    assert result.matched_count == 4 and result.hits[0].material_id == "2"
    assert 0 < result.hits[0].similarity < 1
    scores = [h.similarity for h in result.hits]
    assert scores == sorted(scores, reverse=True)
    limited = discover_materials(path, "C[C@H](F)N", mode="analogues", min_similarity=0, limit=1)
    assert limited.hits == result.hits[:1] and limited.truncated
    assert not discover_materials(path, "C[C@H](F)N", mode="analogues", min_similarity=1).hits


def test_substructure_witness_and_unknown_source_handling(tmp_path: Path) -> None:
    path = _index(tmp_path, ["NCCO", "registry:NCCO", "supplier:NCCO", "CCO"])
    result = discover_materials(path, "[N]-[#6]", mode="substructure")
    assert result.warnings == ("unknown_source_skipped",)
    assert [h.source_kind for h in result.hits] == ["local", "registry"]
    assert all(h.atom_indices == (0, 1) and h.canonical_smiles == "NCCO" for h in result.hits)
    assert result.canonical_smiles is None
    assert MaterialSearch.from_dict(json.loads(json.dumps(result.to_dict()))) == result


def test_scan_cap_is_reported_even_when_prefix_has_no_match(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    path = _index(tmp_path, ["N", "C", "CC"])
    monkeypatch.setattr("cas_tools.material_discovery._SCAN_LIMIT", 2)
    page = discover_materials(path, "N", mode="substructure")
    assert page.truncated and not page.hits and page.scanned_count == page.scan_limit == 2
    assert page.warnings == ("scan_limit_reached",)
    monkeypatch.setattr("cas_tools.material_discovery._SCAN_LIMIT", 3)
    complete = discover_materials(path, "N", mode="substructure")
    assert not complete.truncated and complete.hits[0].material_id == "1"


def test_legacy_and_missing_indexes_are_explicit(tmp_path: Path) -> None:
    path = tmp_path / "absent.sqlite"
    missing = discover_materials(path, "C", mode="substructure")
    assert missing.status == "missing" and not path.exists()
    path.write_bytes(b"corrupt")
    assert discover_materials(path, "C", mode="substructure").status == "unavailable"
    legacy = _index(tmp_path, ["CCO", "CC"], legacy=True)
    result = discover_materials(legacy, "O", mode="substructure")
    assert result.status == "searched" and result.warnings == ("registry_not_indexed",)
    assert result.hits[0].source_kind == "local"
    wrong = tmp_path / "literature.sqlite"
    build_canonical_molecule_index(tmp_path / "list.csv", wrong, provenance_columns=("name",))
    assert discover_materials(wrong, "O", mode="substructure").status == "unavailable"


@pytest.mark.parametrize("query,mode,kwargs", [
    ("", "forms", {}), ("bad", "forms", {}), ("CC name", "analogues", {}),
    ("C[C@H](F)N |&1:1|", "forms", {}), ("[", "substructure", {}), ("C", "unknown", {}),
    ("C", "forms", {"limit": 0}), ("O", "forms", {"limit": 101}), ("O", "forms", {"limit": True}),
    ("C", "analogues", {"min_similarity": float("nan")}), ("C", "analogues", {"min_similarity": 2}),
])
def test_invalid_queries_raise_before_opening_index(
    tmp_path: Path, query: str, mode: str, kwargs: dict,
) -> None:
    with pytest.raises(ValueError):
        discover_materials(tmp_path / "missing.sqlite", query, mode=mode, **kwargs)
