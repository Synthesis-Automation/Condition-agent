"""Offline material lookup keeps exact forms, aliases and source conflicts distinct."""

import csv
from dataclasses import FrozenInstanceError
import json
from pathlib import Path

import pytest

from cas_tools.local_stock import build_local_stock
from cas_tools.material_resolution import MaterialIdentity, MaterialResolver
from cas_tools.molecule_index import build_canonical_molecule_index
from condition_registry import ConditionRegistry, Substance


@pytest.fixture(scope="module")
def resolver(tmp_path_factory: pytest.TempPathFactory) -> MaterialResolver:
    directory = tmp_path_factory.mktemp("materials")
    source, db = directory / "forms.csv", directory / "combined.sqlite"
    columns = ("material_id", "source_kind", "name", "cas", "substance_id", "aliases_json")
    with source.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream).writerows([
            ("compound_smiles", *columns),
            ("OCC", "1", "local", "Local ethanol", "64-17-5", "", ""),
            ("CCO", "", "registry", "Ethanol", "64-17-5", "cas:64-17-5", '["Test alcohol"]'),
            ("C[C@H](O)F", "2", "local", "Shared sample", "", "", ""),
            ("C[C@@H](O)F", "3", "local", "Shared sample", "", "", ""),
            ("[Na+].CC(=O)[O-]", "4", "local", "测试盐", "", "", ""),
            ("CC", "5", "local", "THF", "", "", ""),
            ("CCC", "6", "local", "Bad source", "not-a-cas", "", ""),
            ("C#C", "7", "local", "CO", "", "", ""),
        ])
    build_canonical_molecule_index(source, db, provenance_columns=columns)
    return MaterialResolver(db)


def test_alias_cas_recipe_id_and_alternate_graph_agree(resolver: MaterialResolver) -> None:
    for query, kind in (
        ("Test alcohol", "name"), ("Local ETHANOL", "name"), ("EtOH", "name"),
        ("64-17-5", "cas"), ("cas:64-17-5", "substance_id"), ("[CH3:8]CO", "smiles"),
    ):
        result = resolver.resolve(query)
        assert result == resolver.resolve(query, kind=kind)
        assert (result.query, result.kind, result.status) == (query, kind, "resolved")
        assert (result.smiles, result.cas, result.name) == ("CCO", "64-17-5", "Ethanol")
        assert result.substance_id == "cas:64-17-5"
        sources = {"local", "registry", "condition_registry"}
        if kind == "smiles":
            sources.add("query")
        assert {c.source for c in result.candidates} == sources
        assert MaterialIdentity.from_dict(json.loads(json.dumps(result.to_dict()))) == result
    result.mol.GetAtomWithIdx(0).SetAtomMapNum(99)
    assert result.mol.GetAtomWithIdx(0).GetAtomMapNum() == 0
    with pytest.raises(FrozenInstanceError):
        setattr(result, "smiles", "O")


def test_salts_stereo_isotopes_and_hydrates_are_exact(resolver: MaterialResolver) -> None:
    salt = resolver.resolve("测试盐")
    assert salt.smiles == "CC(=O)[O-].[Na+]"
    assert salt.smiles == resolver.resolve("[Na+].CC(=O)[O-]", kind="smiles").smiles
    for smiles in ("CC(=O)[O-]", "CC(=O)[O-].[Na+].O", "[13CH3]CO", "C[C@H](O)F"):
        result = resolver.resolve(smiles, kind="smiles")
        assert result.status == "resolved" and result.smiles != salt.smiles
        assert not any(c.material_id == "4" for c in result.candidates)
    assert resolver.resolve("[13CH3]CO").mol.GetAtomWithIdx(0).GetIsotope() == 13
    assert resolver.resolve("C[C@H](O)F").smiles != resolver.resolve("C[C@@H](O)F").smiles
    grouped = resolver.resolve("C[C@H](O)F |&1:1|")
    assert grouped.smiles is None and "ENHANCED_STEREO_NOT_INDEXED" in grouped.warnings


def test_competing_local_registry_and_graph_claims_abstain(resolver: MaterialResolver) -> None:
    for query in ("Shared sample", "THF", "CO"):
        ambiguous = resolver.resolve(query)
        assert ambiguous.status == "ambiguous"
        assert ambiguous.mol is ambiguous.smiles is ambiguous.cas is ambiguous.name is None
        assert len({c.smiles for c in ambiguous.candidates}) >= 2
        assert MaterialIdentity.from_dict(ambiguous.to_dict()) == ambiguous
    assert resolver.resolve("CO", kind="smiles").smiles == "CO"
    assert resolver.resolve("cas:109-99-9", kind="substance_id").smiles == "C1CCOC1"


def test_stock_audit_and_lookup_use_the_same_case_sensitive_formulas(tmp_path: Path) -> None:
    source, db = tmp_path / "forms.csv", tmp_path / "local.sqlite"
    with source.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream).writerows([
            ("序号", "名称", "物料.规格型号", "CAS", "SMILES"),
            ("1", "Co", "", "7440-48-4", "[Co]"),
            ("2", "CO", "", "630-08-0", "[C-]#[O+]"),
        ])
    report = build_local_stock(source, db, tmp_path / "cleaned.csv")
    assert report.name_status_counts == {"as_listed": 2}
    resolver = MaterialResolver(db)
    assert resolver.resolve("Co", kind="name").smiles == "[Co]"
    assert resolver.resolve("CO", kind="name").smiles == "[C-]#[O+]"
    assert resolver.resolve("CO", kind="smiles").smiles == "CO"
    assert resolver.resolve("CO").status == "ambiguous"
    assert resolver.resolve("N,N′-Dimethylethylenediamine", kind="name").cas == "110-70-3"


def test_invalid_or_partial_identifiers_never_resolve_from_a_prefix(
    resolver: MaterialResolver,
) -> None:
    for query in ("CCO sample", "CCO\ntitle", "CCO |$a;b;c$|", "C*", "CCO."):
        assert resolver.resolve(query).mol is None
        assert resolver.resolve(query, kind="smiles").status == "invalid"
    assert resolver.resolve("   ").status == "invalid"
    assert resolver.resolve("64-17-9").status == "invalid"
    assert resolver.resolve("CCO", kind="name").status == "unresolved"
    assert resolver.resolve("unknown:recipe-record", kind="substance_id").mol is None
    invalid_cas = resolver.resolve("Bad source")
    assert invalid_cas.cas is None and "INVALID_SOURCE_CAS" in invalid_cas.warnings
    with pytest.raises(ValueError, match="kind"):
        resolver.resolve("CCO", kind="guess")
    payload = resolver.resolve("EtOH").to_dict()
    with pytest.raises(ValueError, match="version"):
        MaterialIdentity.from_dict({**payload, "schema_version": "obsolete"})
    with pytest.raises(ValueError, match="Invalid"):
        MaterialIdentity.from_dict({**payload, "smiles": "CCO solvent"})


def test_missing_or_damaged_local_index_does_not_erase_registry_evidence(tmp_path: Path) -> None:
    path = tmp_path / "source.sqlite"
    missing = MaterialResolver(path)
    assert not path.exists()
    assert "LOCAL_INDEX_MISSING" in missing.resolve("EtOH").warnings
    path.write_bytes(b"not sqlite")
    damaged = MaterialResolver(path)
    for query in ("EtOH", "CCO", "64-17-5", "cas:64-17-5"):
        result = damaged.resolve(query)
        assert result.smiles == "CCO" and "LOCAL_INDEX_INVALID" in result.warnings
    unknown = damaged.resolve("unknown test material")
    assert unknown.status == "unresolved" and unknown.mol is None
    assert {"LOCAL_INDEX_INVALID", "IDENTIFIER_NOT_FOUND"} <= set(unknown.warnings)


def test_alias_without_a_structure_cannot_borrow_a_parseable_graph(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    registry = ConditionRegistry(substances=[
        Substance("gas", "Carbon monoxide", "630-08-0", None, aliases=("CO",)),
    ])
    monkeypatch.setattr("cas_tools.material_resolution.get_registry", lambda: registry)
    resolver = MaterialResolver(tmp_path / "missing.sqlite")
    named = resolver.resolve("CO", kind="name")
    assert named.status == "unresolved" and named.mol is None
    assert named.cas == "630-08-0" and "STRUCTURE_UNAVAILABLE" in named.warnings
    assert resolver.resolve("CO").status == "ambiguous"
    graph = resolver.resolve("CO", kind="smiles")
    assert graph.smiles == "CO" and graph.cas is graph.name is None
