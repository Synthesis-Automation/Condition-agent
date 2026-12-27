"""Supplier corroboration stays separate from a human product decision."""

from __future__ import annotations

from copy import deepcopy
from datetime import date, timedelta
import json
from pathlib import Path

import pytest

from reagent_poc.enrich import CatalogStore, build
from reagent_poc.pipeline import PROPOSALS
from reagent_poc.suppliers import enrich_suppliers, product_proposals
from reagent_poc.verification import (
    EVIDENCE,
    SOURCE_VERSION,
    load_evidence,
    supplier_checks,
)
from tests.test_reagent_workbench import _decision, _demand, _listing, _row


def _source() -> dict:
    item = _listing()
    return dict(
        item,
        source_url=item["url"],
        smiles="OCC",
        issues=[],
        inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
    )


def _write(tmp_path: Path, *sources: dict) -> Path:
    path = tmp_path / "evidence.json"
    path.write_text(
        json.dumps(dict(version=SOURCE_VERSION, records=list(sources))), "utf8"
    )
    return path


def _setup(tmp_path: Path, source: dict) -> dict:
    ethanol, alias = _row("EtOH", n=5), _row("ethanol", n=2)
    data = _demand()
    data["rows"].extend(dict(item, scope="roche-v2.1") for item in [ethanol, alias])
    data["sources"]["roche-v2.1"] = {"occurrences": 7}
    (tmp_path / "demand.json").write_text(json.dumps(data), "utf8")
    path = tmp_path / "proposals.json"
    path.write_text(
        json.dumps(dict(version="products.1", products=[_listing()])), "utf8"
    )
    return dict(
        home=tmp_path,
        proposals=path,
        evidence=_write(tmp_path, source),
        portfolio=tmp_path / "absent",
    )


def test_evidence_is_searchable_and_counts_each_material_once(tmp_path: Path) -> None:
    params = _setup(tmp_path, _source())
    board = build(**params)
    (item,) = board.queue(kind="supplier_matches")["items"]
    assert item["supplier_check"]["status"] == "corroborated"
    assert item["roche_uses"] == 7
    assert board.coverage()["supplier_verification"]["panel_pending"][
        "corroborated"
    ] == dict(materials=1, roche_uses=7)
    assert not board.library.products(supplier="Fixture")
    assert board.pending_products(item["substance_id"])
    store = CatalogStore(tmp_path)
    store.decide(**_decision(board, item, product=_listing()))
    approved = store.current()
    assert approved.queue(kind="supplier_matches")["total"] == 0
    assert (
        approved.coverage()["totals"]["linked"]
        == board.coverage()["totals"]["linked"] + 1
    )
    assert approved.library.products(supplier="Fixture")
    # New contrary evidence invalidates the old decision only for this product.
    _write(tmp_path, dict(_source(), smiles="CO"))
    refreshed = build(**params)
    assert refreshed.coverage()["stale_decisions"] == 1
    assert not refreshed.library.products(supplier="Fixture")
    assert refreshed.queue(kind="supplier_holds")["total"] == 1


@pytest.mark.parametrize(
    "changes",
    [
        dict(form="solution"),
        dict(cas="67-56-1"),
        dict(name="Methanol"),
        dict(smiles="CCO.O"),
        dict(smiles="[13CH3]CO"),
        dict(smiles="CCO other"),
        dict(smiles="[CH2]CO"),
        dict(smiles="[O-]CC"),
        dict(smiles="C*"),
        dict(mfcd="MFCD00012453"),
        dict(inchikey="OKKJLVBELUTLKV-UHFFFAOYSA-N"),
        dict(source_url="https://elsewhere.test/test"),
        dict(inchi="InChI=1S/CH4O/c1-2/h2H,1H3"),
    ],
)
def test_conflicting_sku_cannot_be_approved(tmp_path: Path, changes: dict) -> None:
    board = build(**_setup(tmp_path, {**_source(), **changes}))
    (item,) = board.queue(kind="supplier_holds")["items"]
    assert item["supplier_check"]["findings"]
    store = CatalogStore(tmp_path)
    for code in ("TEST-1", "test-1"):
        with pytest.raises(ValueError, match="Supplier evidence"):
            store.decide(**_decision(board, item, product=dict(_listing(), code=code)))
    assert store.current().revision == board.revision
    store.decide(**_decision(board, item, verdict="reject"))


@pytest.mark.parametrize(
    "changes",
    [
        dict(form="unknown"),
        dict(cas=""),
        dict(name="No registry spelling"),
        dict(smiles=""),
        dict(as_of=(date.today() - timedelta(days=1)).isoformat()),
        dict(source_code="DIFFERENT"),
    ],
)
def test_incomplete_supplier_evidence_never_counts_as_corroboration(
    tmp_path: Path, changes: dict
) -> None:
    board = build(**_setup(tmp_path, {**_source(), **changes}))
    assert board.queue(kind="supplier_incomplete")["total"] == 1
    assert board.queue(kind="supplier_matches")["total"] == 0


def test_source_is_bound_to_sku_and_supplier(tmp_path: Path) -> None:
    source = _source()
    board = build(**_setup(tmp_path, dict(source, supplier="Other")))
    assert board.queue(kind="supplier_unchecked")["total"] == 1
    assert not board.supplier_checks("cas:64-17-5")[0]["source"]
    for change in (
        dict(url="file:///not-a-source"),
        dict(as_of="invalid"),
        dict(form="free"),
        dict(cas="64-17-6"),
        dict(issues="note"),
        dict(approved=True),
    ):
        with pytest.raises(ValueError):
            load_evidence(_write(tmp_path, {**source, **change}))
    with pytest.raises(ValueError, match="Duplicate"):
        load_evidence(_write(tmp_path, source, deepcopy(source)))


def test_published_supplier_evidence_preserves_real_chemical_discrepancies(
    tmp_path: Path,
) -> None:
    evidence = load_evidence(EVIDENCE)
    proposals = [
        e
        for e in product_proposals(PROPOSALS)
        if (e["product"]["supplier"].casefold(), e["product"]["code"]) in evidence
    ]
    assert len(proposals) == len(evidence)
    data = enrich_suppliers(
        (e["substance_id"] for e in proposals), portfolio=tmp_path / "absent"
    )
    checks = {c["code"]: c for c in supplier_checks(proposals, data["rows"], EVIDENCE)}
    for code in ("677264", "526460", "240486", "537462", "710342"):
        assert checks[code]["status"] == "corroborated"
        assert checks[code]["source_smiles"] == checks[code]["registry_smiles"]
    for code in ("88733", "695149", "701602", "177261"):
        assert checks[code]["status"] == "hold"
        assert "radical" in " ".join(checks[code]["findings"])
    assert checks["S2127"]["status"] == "hold"
    assert checks["E0121"]["status"] == "incomplete"
    assert checks["AMBH97F11212"]["source_smiles"]


def test_extra_observations_preserve_other_skus_and_reject_conflicting_dates(
    tmp_path: Path,
) -> None:
    record = next(
        row
        for row in json.loads(EVIDENCE.read_text("utf8"))["records"]
        if row["code"] == "677264"
    )
    proposals = [
        p
        for p in product_proposals(PROPOSALS)
        if p["product"]["code"] == record["code"]
    ]
    material = enrich_suppliers(["cas:932710-63-9"], portfolio=tmp_path / "absent")[
        "rows"
    ]
    (result,) = supplier_checks(proposals, material, _write(tmp_path, _source()))
    assert result["status"] == "corroborated"
    with pytest.raises(ValueError, match="older supplier"):
        supplier_checks(proposals, material, _write(tmp_path, dict(record, smiles="C")))
