"""Offline MDL identifier checks from raw HiTEA observations to the lookup API."""

from pathlib import Path

from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from condition_registry.identity import IdentityResolver
from precedent_poc.web.reagents import reagent_router
from reagent_poc import ReagentLibrary, demand
from reagent_poc.pipeline import ranked_materials, resolve_demand
from tests.test_reagent_demand import _component, _observation, _write_snapshot


_PD = "MFCD00012453"
_PD_ID = "cas:3375-31-3"
_PD_GRAPH = "C(O[Pd]OC(C)=O)(C)=O"
_BASE = "MFCD00064808"
_BASE_ID = "cas:41233-93-6"


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


def test_mfcd_is_a_typed_claim_with_original_spelling() -> None:
    raw = "  mfcd00012453 "
    identity = IdentityResolver().resolve(mfcd=raw, cas="3375-31-3")
    assert identity.status == "resolved"
    assert identity.substance_id == _PD_ID
    claims = {c.kind: c for c in identity.claims}
    assert set(claims) == {"cas", "mfcd"}
    assert claims["mfcd"].value == raw
    assert claims["mfcd"].matched_as == "database_id"
    assert claims["mfcd"].candidates == (_PD_ID,)


@pytest.mark.parametrize("value", ["00012453", "MFCD0001245", "MFCD00012453X"])
def test_malformed_mfcd_blocks_even_a_valid_cas(value: str) -> None:
    result = IdentityResolver().resolve(cas="3375-31-3", mfcd=value)
    assert result.status == "invalid_identifier"
    assert "INVALID_IDENTIFIER" in result.warnings
    assert result.substance_id is None


@pytest.mark.parametrize(
    "label,cas,code,smiles",
    [
        ("AmPhos", "932710-63-9", "MFCD09265102", "CN(C)c1ccc(P(C(C)(C)C)C(C)(C)C)cc1"),
        ("TrixiePhos", "255836-67-0", "MFCD03094576", "CC(C)(C)P(c1ccc2ccccc2c1-c1cccc2ccccc12)C(C)(C)C"),
        ("Isopropyl acetate", "108-21-4", "MFCD00008877", "CC(C)OC(C)=O"),
        ("Isopropenyl acetate", "108-22-5", "MFCD00008709", "CC(=C)OC(C)=O"),
        ("CH3CN", "75-05-8", "MFCD00001878", "CC#N"),
        ("NaOtBu", "865-48-5", "MFCD00040575", "[Na+].CC(C)(C)[O-]"),
    ],
)
def test_supplied_mdl_number_and_complete_graph_agree(
    library: ReagentLibrary, label: str, cas: str, code: str, smiles: str
) -> None:
    report = library.lookup(label, cas=cas, mfcd=code, smiles=smiles)
    assert report.status == "resolved" and report.substance.cas == cas
    assert library.lookup(mfcd=code).substance.cas == cas
    assert library.lookup(smiles=smiles).substance.cas == cas


def test_acetate_ester_bond_order_distinguishes_the_catalog_numbers(
    library: ReagentLibrary,
) -> None:
    assert library.lookup("Isopropenylacetate").substance.cas == "108-22-5"
    for cas, wrong in [("108-21-4", "CC(=C)OC(C)=O"), ("108-22-5", "CC(C)OC(C)=O")]:
        conflict = library.lookup(cas=cas, smiles=wrong)
        assert conflict.status == "conflict" and not conflict.substance


def test_library_accepts_literal_and_field_but_retains_disagreement(
    library: ReagentLibrary,
) -> None:
    report = library.lookup(_BASE.lower())
    assert report.identity.substance_id == _BASE_ID
    assert report.identity.claims[0].kind == "mfcd"
    assert report.stock is None
    assert library.lookup("KOtPn", mfcd=_BASE).identity.substance_id == _BASE_ID
    with pytest.raises(ValueError, match="one MFCD"):
        library.lookup(_PD, mfcd=_BASE)
    conflict = library.lookup("3375-31-3", mfcd=_BASE)
    assert conflict.status == "conflict"
    assert "CONTRADICTORY_IDENTIFIERS" in conflict.identity.warnings
    assert set(conflict.identity.candidates) == {_BASE_ID, _PD_ID}
    assert conflict.substance is None


@pytest.mark.parametrize("code", ["MFCD00010805", "MFCD00011184", "MFCD15071401"])
def test_unverified_codes_do_not_silently_confirm_a_material(
    library: ReagentLibrary, code: str
) -> None:
    assert library.lookup(code).substance is None
    paired = library.lookup(mfcd=code, cas="3375-31-3")
    assert paired.status == "review"
    assert paired.identity.substance_id is None
    assert "UNCORROBORATED_IDENTIFIER" in paired.identity.warnings


def test_unverified_mfcd_does_not_assign_binap_stereochemistry(
    library: ReagentLibrary,
) -> None:
    report = library.lookup(
        scope="expanded-conditions/hitea",
        mfcd="MFCD00010805",
        smiles="c1(c2c(P(c3ccccc3)c3ccccc3)ccc3c2cccc3)c(P(c2ccccc2)c2ccccc2)ccc2c1cccc2",
    )
    assert {c.kind for c in report.identity.claims} == {"mfcd", "smiles"}
    assert report.identity.substance_id is None
    assert report.substance is None


def test_lookup_api_accepts_mfcd_alone_and_checks_co_reported_graph(
    tmp_path: Path,
) -> None:
    app = FastAPI()
    app.include_router(reagent_router(review_home=tmp_path))
    with TestClient(app) as client:
        path = "/api/reagents/lookup"
        result = client.post(path, json={"mfcd": _PD})
        assert result.status_code == 200, result.text
        data = result.json()
        assert data["identity"]["substance_id"] == _PD_ID
        assert data["identity"]["claims"][0]["kind"] == "mfcd"
        assert data["stock"] is None
        result = client.post(path, json={"mfcd": _BASE, "smiles": _PD_GRAPH})
        assert result.status_code == 200, result.text
        data = result.json()
        assert data["status"] == "conflict"
        assert data["substance"] is None
        assert data["supplier_leads"] == data["pending_products"] == []


def test_hitea_groups_keep_mfcd_and_sibling_claims_together(
    tmp_path: Path, library: ReagentLibrary
) -> None:
    scope = "expanded-conditions"
    catalyst = _component("catalyst", ("smiles", _PD_GRAPH), ("mfcd", _PD))
    row = _observation(
        "well",
        "record",
        "notebook",
        catalyst,
        catalyst,
        _component("reagent", ("name", "KOtPn"), ("mfcd", _BASE)),
        _component("catalyst", ("mfcd", "MFCD00011184")),
        _component("catalyst", ("mfcd", _BASE), ("mfcd", _PD)),
    )
    row["source"]["corpus_id"] = "hitea"
    _write_snapshot(tmp_path, scope, [row])
    _, raw = demand._snapshot(
        tmp_path / scope / "precedents.sqlite", scope, 5, set(), None
    )
    rows = [resolve_demand(group, library) for group in raw]
    assert len(rows) == 4
    assert all(r["mapping_scope"] == "expanded-conditions/hitea" for r in rows)
    by_label = {r["label"]: r for r in rows}
    palladium = by_label[_PD_GRAPH]
    assert palladium["mentions"] == 2 and palladium["occurrences"] == 1
    assert palladium["params"] == {"smiles": _PD_GRAPH, "mfcd": _PD}
    assert palladium["substance_id"] == _PD_ID
    assert by_label["KOtPn"]["params"] == {"query": "KOtPn", "mfcd": _BASE}
    assert by_label["KOtPn"]["substance_id"] == _BASE_ID
    held = by_label["MFCD00011184"]
    assert held["kind"] == "identifier" and not held["substance_id"]
    assert held["params"] == {"mfcd": "MFCD00011184"}
    repeated = by_label[_PD]
    assert repeated["status"] == "review" and not repeated["substance_id"]
    assert "REPEATED_OR_UNSUPPORTED_IDENTIFIER" in repeated["warnings"]
    assert {r["substance_id"] for r in ranked_materials(rows)} == {_PD_ID, _BASE_ID}
