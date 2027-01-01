"""Reproducible demand scoring, conservative chemistry and transactional review."""

from __future__ import annotations

from copy import deepcopy
from datetime import date
import json
from pathlib import Path

import pytest

from reagent_poc import ReagentLibrary
from reagent_poc.breadth import build_breadth
from reagent_poc.enrich import CatalogStore, StaleReview, build
from reagent_poc.graph_checks import graph_warning, identity_conflict
from reagent_poc.pipeline import BENCHMARK, benchmark_panel, compile_catalog, digest
from reagent_poc.workbench import ReviewBoard


def _row(label: str, *, kind: str = "name", role: str = "reported", n: int = 5) -> dict:
    return {
        "scope": "demo",
        "corpus": "demo",
        "role": role,
        "occurrences": n,
        "parents": n,
        "examples": ["ELN:1:A1"],
        "identifiers": [{"identifier_type": kind, "value": label}],
    }


def _demand(*additional: dict) -> dict:
    rows = [
        _row("review_label"),
        _row("review_label", role="other"),
        _row("XPhos"),
        _row("BINAP"),
        _row("Pd-161"),
        _row("EtOH"),
        _row("CCO", kind="smiles"),
        _row("[K+]", kind="smiles"),
        _row("O=C([O-])[O-]", kind="smiles"),
        _row("1234", kind="mfcd"),
        *additional,
    ]
    return {
        "schema_version": "reagent_demand.v1",
        "sources": {"demo": {"occurrences": 100}},
        "rows": rows,
    }


@pytest.fixture
def store(tmp_path: Path) -> CatalogStore:
    """A small isolated catalog with no dependency on local supplier data."""
    store = CatalogStore(tmp_path)
    store.publish(compile_catalog(_demand(), portfolio=tmp_path / "absent"))
    return store


def _choose(board: ReviewBoard, label: str, kind: str = "name") -> dict:
    return next(
        row
        for row in board.queue(kind=kind, state="")["items"]
        if row["label"] == label
    )


def _decision(
    board: ReviewBoard, item: dict, verdict: str = "accept", **kwargs: object
) -> dict:
    return dict(
        revision=board.revision,
        id=item["id"],
        verdict=verdict,
        reviewer="Local test",
        evidence="Test record 42",
        **kwargs,
    )


def _listing() -> dict:
    return {
        "supplier": "Fixture",
        "code": "TEST-1",
        "name": "Ethanol",
        "form": "substance",
        "details": "Synthetic test data",
        "as_of": date.today().isoformat(),
        "url": "https://example.org/test",
        "cas": "64-17-5",
    }


def test_grouped_demand_coverage_and_no_fragment_promotion(store: CatalogStore) -> None:
    board = store.current()
    assert board
    report = board.coverage()
    assert report["sources"][0]["included"] == 50
    detail = next(r for r in report["corpus_fields"] if r["role"] == "reported")
    assert (detail["labels"], detail["occurrences"]) == (9, 45)
    assert (detail["resolved_groups"], detail["resolved"]) == (3, 15)
    assert (detail["graph_groups"], detail["graph_uses"]) == (3, 15)
    assert report["totals"]["materials"] == 2  # EtOH and XPhos
    assert report["totals"]["linked"] == 1
    assert report["totals"]["matched"] == 0
    for field in report["fields"]:
        assert sum(field["status_counts"].values()) == field["occurrences"]
        assert sum(field["group_status_counts"].values()) == field["labels"]
    assert board.queue(kind="product")["total"] == 1  # name and SMILES deduplicated
    assert board.queue(kind="name", text="review_label")["total"] == 1
    assert board.queue(kind="name", role="other")["total"] == 1
    assert board.queue(kind="panel", state="")["total"] == 2
    assert board.queue(kind="conflict")["total"] == 1
    for smiles in ("[K+]", "O=C([O-])[O-]"):
        item = _choose(board, smiles, "identifier")
        assert "CHARGED_FRAGMENT_CHECK_WHOLE_FORM" in item["warnings"]
        assert not item["substance_id"]
    assert board.library.lookup(smiles="[Na+].[Cl-]").status != "invalid_identifier"
    assert board.library.lookup("EtOH", smiles="CO").status == "conflict"


def test_breadth_applies_scoped_review_to_every_reported_field(store: CatalogStore) -> None:
    board = store.current()
    before = build_breadth(board)
    tasks = [
        t["task_id"] for t in before["tasks"]
        if t["groups"][0]["label"] == "review_label"
    ]
    assert len(tasks) == 2
    store.decide(**_decision(
        board, _choose(board, "review_label"), "correct", substance_id="cas:64-17-5"
    ))
    current = store.current()
    replay = build_breadth(current, previous=before)
    assert replay["catalog_revision"] == current.revision
    assert sorted(tasks) == replay["changes"]["left_queue"]
    assert replay["all"]["complete"] == before["all"]["complete"] + 10
    assert replay["all"]["uses"] == before["all"]["uses"]


def test_replay_preserves_scoped_review_and_detects_concurrent_changes(
    store: CatalogStore,
) -> None:
    initial = store.current()
    other = CatalogStore(store.path.parent)
    decision = _decision(
        initial, _choose(initial, "review_label"), "correct", substance_id="cas:64-17-5"
    )
    assert store.decide(**decision)["state"] == "corrected"
    with pytest.raises(StaleReview):
        other.decide(**decision)
    updated = other.current()
    assert (
        updated.library.lookup("review_label", scope="demo").substance.name == "Ethanol"
    )
    assert not updated.library.lookup("review_label", scope="other").substance
    assert not ReagentLibrary().lookup("review_label", scope="demo").substance
    assert updated.queue(kind="name", state="corrected")["total"] == 1
    assert (
        updated.coverage()["totals"]["pending"]
        == initial.coverage()["totals"]["pending"] - 1
    )
    assert other.publish(initial.snapshot).revision == updated.revision
    changed = deepcopy(initial.snapshot)
    changed["rows"][0]["occurrences"] += 1
    assert other.publish(changed).coverage()["totals"]["corrected"] == 1
    changed["rows"][0]["candidate_ids"].append("cas:64-17-5")
    reopened = other.publish(changed)
    assert reopened.coverage()["stale_decisions"] == 1
    assert not reopened.library.lookup("review_label", scope="demo").substance


def test_reject_suppresses_task_without_claiming_an_identity(
    store: CatalogStore,
) -> None:
    board = store.current()
    item = _choose(board, "BINAP")
    with pytest.raises(ValueError):
        store.decide(**_decision(board, item, "correct", substance_id="cas:64-17-5"))
    assert store.decide(**_decision(board, item, "reject"))["state"] == "rejected"
    board = store.current()
    assert board.library.lookup("BINAP", scope="demo").status == "ambiguous"
    assert board.queue(kind="name", text="BINAP")["total"] == 0
    accepted = _decision(
        board, item, substance_id=item["candidates"][0]["substance_id"]
    )
    store.decide(**accepted)
    assert store.current().library.lookup("BINAP", scope="demo").status == "resolved"
    assert store.current().library.lookup("BINAP").status == "ambiguous"


def test_unsupported_claims_cannot_be_approved(store: CatalogStore) -> None:
    board = store.current()
    for item in (
        _choose(board, "Pd-161", "conflict"),
        _choose(board, "1234", "identifier"),
    ):
        with pytest.raises(ValueError):
            store.decide(**_decision(board, item, substance_id="cas:64-17-5"))
    assert store.current().revision == board.revision


def test_scoped_name_cannot_contradict_another_identifier(tmp_path: Path) -> None:
    sibling = _row("review_label")
    sibling["identifiers"].append({"identifier_type": "smiles", "value": "CCO"})
    store = CatalogStore(tmp_path)
    board = store.publish(
        compile_catalog(_demand(sibling), portfolio=tmp_path / "absent")
    )
    item = _choose(board, "review_label")
    with pytest.raises(ValueError, match="contradicts"):
        store.decide(
            **_decision(board, item, "correct", substance_id="cas:564483-18-7")
        )
    store.decide(**_decision(board, item, "correct", substance_id="cas:64-17-5"))
    link = store.current().library.lookup("review_label", scope="demo", smiles="CO")
    assert link.status == "conflict" and not link.substance


def test_supplier_proposals_require_review_and_exact_agreement(tmp_path: Path) -> None:
    store = CatalogStore(tmp_path)
    source = tmp_path / "demand.json"
    source.write_text(json.dumps(_demand()), encoding="utf-8")
    proposals = tmp_path / "new.json"
    product = _listing()
    proposals.write_text(json.dumps({"version": "products.1", "products": [product]}))
    board = build(tmp_path, proposals=proposals, portfolio=tmp_path / "absent")
    item = board.queue(kind="product")["items"][0]
    assert item["proposed_product"]["code"] == product["code"]
    assert not board.library.products(supplier="Fixture")
    for override in (
        {"form": "solution"},
        {"name": "XPhos"},
        {"cas": "564483-18-7"},
        {"url": "file:///test"},
        {"code": "D5038", "supplier": "TCI"},
    ):
        with pytest.raises(ValueError):
            store.decide(**_decision(board, item, product={**product, **override}))
    assert store.current().revision == board.revision
    store.decide(**_decision(board, item, product=product))
    second = store.current()
    assert (
        second.library.lookup("TEST-1", supplier="Fixture").substance.cas == "64-17-5"
    )
    assert second.coverage()["totals"]["linked"] == 2
    assert second.queue(kind="product", state="accepted")["total"] == 1
    assert digest(board.snapshot["panel"]) == digest(second.snapshot["panel"])
    updated = build(
        tmp_path, proposals=proposals, portfolio=tmp_path / "absent", size=1
    )
    assert updated.coverage() == second.coverage()
    refreshed = build(
        tmp_path,
        proposals=proposals,
        portfolio=tmp_path / "absent",
        size=1,
        refreeze=True,
    )
    assert refreshed.coverage()["totals"]["materials"] == 1
    assert (
        refreshed.library.lookup("TEST-1", supplier="Fixture").substance.cas
        == "64-17-5"
    )


def test_store_without_data_is_read_only_until_built(tmp_path: Path) -> None:
    store = CatalogStore(tmp_path)
    assert store.current() is None
    with pytest.raises(ValueError):
        store.decide(revision="x")
    assert not store.path.exists()


def test_catalog_retains_holds_on_the_exact_disputed_names_and_graphs() -> None:
    library = ReagentLibrary()
    definitions = json.loads(
        BENCHMARK.with_name("graph_checks.v1.json").read_text("utf-8")
    )
    for hold in definitions["identity_holds"]:
        assert identity_conflict(hold["sid"], hold["name"]) == hold
        corrected = library.lookup(hold["sid"])
        assert corrected.substance.name != hold["name"] and corrected.substance.sources
        assert (
            library.lookup(hold["name"], scope="roche-v2.1").identity.substance_id
            != hold["sid"]
        )
    for entry in definitions["checks"]:
        assert (
            graph_warning(entry["sid"], entry["held_smiles"])
            == "DISPUTED_REGISTRY_GRAPH"
        )
        cas = entry["sid"].removeprefix("cas:")
        report = library.lookup(cas, stock=True)
        assert report.substance.cas == cas
        if "DISPUTED_REGISTRY_GRAPH" in report.warnings:
            assert report.substance.caution == entry["reason"]
            assert entry["source"] in report.substance.sources
        if report.substance.smiles:
            assert report.substance.sources
            assert not graph_warning(entry["sid"], report.substance.smiles)
        else:
            assert report.stock is None
    hbtu = library.lookup("HBTU")
    assert "INCOMPLETE_REGISTRY_GRAPH" not in hbtu.warnings
    assert hbtu.substance.smiles and hbtu.substance.sources
    assert library.lookup("NaOtBu").substance.smiles
    assert (
        library.lookup("QPhos Pd(crotyl)Cl").bound_forms[0].ligand_id
        == "cas:312959-24-3"
    )


def test_frozen_panel_replays_only_for_registered_extractions() -> None:
    data = json.loads(BENCHMARK.read_text("utf-8"))
    panel = benchmark_panel(data["demand_sha256"], 300)
    assert panel and len(panel["members"]) == 300
    assert digest(panel) == data["panel_sha256"]
    assert benchmark_panel(data["complete_demand_sha256"], 300) == panel
    assert benchmark_panel("changed", 300) is None
    assert benchmark_panel(data["demand_sha256"], 10) is None


def test_source_wide_alias_cannot_collapse_distinct_bound_ligands(
    tmp_path: Path,
) -> None:
    scope = "roche-v2.1"
    row = dict(
        _row("BINAP", role="Ligand"),
        scope=scope,
        corpus=scope,
        co_reported_catalysts={"rac-BINAP Pd G3": 3, "[(R)-BINAP Pd(allyl)]Cl": 2},
    )
    data = {
        "schema_version": "reagent_demand.v1",
        "sources": {scope: {"occurrences": 5}},
        "rows": [row],
    }
    store = CatalogStore(tmp_path)
    board = store.publish(compile_catalog(data, portfolio=tmp_path / "absent"))
    item = _choose(board, "BINAP", "conflict")
    assert "DIFFERENT_BOUND_LIGANDS" in item["warnings"]
    assert {e["bound_ligand_id"] for e in item["bound_examples"]} == {
        "cas:98327-87-8",
        "cas:76189-55-4",
    }
    assert board.coverage()["fields"][0]["resolved"] == 0
    with pytest.raises(ValueError):
        store.decide(**_decision(board, item, "correct", substance_id="cas:98327-87-8"))


def test_supplier_only_proposal_is_visible_without_changing_demand(
    tmp_path: Path,
) -> None:
    path = tmp_path / "proposals.json"
    path.write_text(json.dumps({"version": "products.1", "products": [_listing()]}))
    data = _demand()
    data["rows"] = [_row("XPhos")]
    board = CatalogStore(tmp_path).publish(
        compile_catalog(data, portfolio=tmp_path / "absent", proposals=path)
    )
    (item,) = board.queue(kind="proposals")["items"]
    assert item["substance_id"] == "cas:64-17-5"
    assert item["occurrences"] == 0 and not item["in_panel"]
    assert board.coverage()["totals"]["materials"] == 1
    assert board.coverage()["sources"][0]["included"] == 5


def test_repeated_source_label_cannot_bleed_between_corpora(tmp_path: Path) -> None:
    source = "expanded-conditions"
    rows = [
        dict(_row("Private demo label"), scope=source, corpus=c)
        for c in ("hitea", "cbyd")
    ]
    data = {
        "schema_version": "reagent_demand.v1",
        "sources": {source: {"occurrences": 10}},
        "rows": rows,
    }
    local = CatalogStore(tmp_path)
    b = local.publish(compile_catalog(data, portfolio=tmp_path / "absent"))
    assert b.queue(kind="name")["total"] == 2
    item = b.queue(kind="name")["items"][0]
    local.decide(**_decision(b, item, "correct", substance_id="cas:64-17-5"))
    now = local.current()
    assert now.queue(kind="name")["total"] == 1
    assert now.queue(kind="product")["total"] == 1
    assert now.coverage()["fields"][0]["resolved"] == 5
    assert now.coverage()["fields"][0]["occurrences"] == 10
    assert now.library.lookup(item["label"], scope=item["mapping_scope"]).substance
    assert not now.library.lookup(item["label"], scope=source).substance


def test_component_coverage_tracks_reviewed_names_and_nested_conflicts(
    tmp_path: Path,
) -> None:
    scope = "roche-v2.1"
    labels = ["Demo-100", "Demo-100, TMEDA", "CuI, P(tBu)3 Pd(crotyl)Cl"]
    rows = [dict(_row(x), scope=scope) for x in labels]
    data = {
        "schema_version": "reagent_demand.v1",
        "sources": {scope: {"occurrences": 15}},
        "rows": rows,
    }
    local = CatalogStore(tmp_path)
    b = local.publish(compile_catalog(data, portfolio=tmp_path / "absent"))
    assert b.queue(kind="conflict")["items"][0]["conflicts"][0]["code"] == "Pd-162"
    item = _choose(b, "Demo-100")
    assert b.coverage()["fields"][0]["components"] == 5
    local.decide(**_decision(b, item, "correct", substance_id="cas:64-17-5"))
    field = local.current().coverage()["fields"][0]
    assert field["components"] == 10
    assert field["resolved"] == 5
    assert field["review"] == 5


def test_product_codes_cannot_mask_names_or_ids(store: CatalogStore) -> None:
    board = store.current()
    item = board.queue(kind="product")["items"][0]
    for code in ("XPhos", "564483-18-7", "cas:564483-18-7", "review_label"):
        with pytest.raises(ValueError, match="mask"):
            store.decide(**_decision(board, item, product=dict(_listing(), code=code)))
    with pytest.raises(ValueError, match="hydrate"):
        store.decide(**_decision(board, item, product=dict(_listing(), form="hydrate")))
    with pytest.raises(ValueError):
        store.decide(**_decision(board, item, "reject", substance_id="cas:564483-18-7"))
    assert store.current().revision == board.revision


def test_invalid_publication_rolls_back_even_on_first_build(tmp_path: Path) -> None:
    db = CatalogStore(tmp_path)
    snapshot = compile_catalog(_demand(), portfolio=tmp_path / "absent")
    bad = dict(snapshot, schema_version="invalid")
    with pytest.raises(ValueError):
        db.publish(bad)
    assert db.frozen_panel() is None
    original = db.publish(snapshot)
    with pytest.raises(ValueError):
        db.publish(bad)
    assert db.current().revision == original.revision
