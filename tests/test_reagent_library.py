"""Regression cases for commercial products and source-local material lookup."""

import json
import sys

import pytest

from reagent_poc import ReagentLibrary, product_changes
from reagent_poc.__main__ import main
from reagent_poc.audit import audit_roche, ligand_observation
from reagent_poc.library import ROCHE_SCOPE
from reagent_poc.products import PRODUCTS_PATH, load_products
from reagent_poc.source import DEFAULT_SOURCE


@pytest.fixture(scope="module")
def library():
    return ReagentLibrary()


def test_free_ligand_and_precatalyst_are_distinct(library):
    free = library.lookup("XPhos")
    assert free.substance.cas == "564483-18-7"
    assert {e.product.form for e in free.listings} == {"capsule", "substance"}
    assert {f.precursor for f in free.bound_forms} >= {"Pd(crotyl)Cl", "Pd G3"}
    assert not free.same_precursor
    capsule = library.lookup("R0302", supplier="TCI")
    assert capsule.substance == free.substance
    assert capsule.listings[0].status == "active_ingredient"
    assert library.lookup("Pd-170").status == "review"
    assert not library.lookup("Pd-170", supplier="TCI").substance
    complex_ = library.lookup("Pd-170", supplier="Johnson Matthey")
    assert complex_.substance.cas == "1798782-02-1"
    assert complex_.bound_forms[0].ligand_id == free.substance.substance_id
    assert "SPhos" in {x.ligand for x in complex_.same_precursor}
    assert all(f.precursor == "Pd(crotyl)Cl" for f in complex_.same_precursor)
    assert library.lookup("1798782-02-1").substance == complex_.substance
    assert library.lookup("cas:1798782-02-1").substance == complex_.substance
    assert (
        library.lookup(
            "Pd-170", supplier="Johnson Matthey", cas=free.substance.cas
        ).status
        == "conflict"
    )
    assert library.lookup("Pd(crotyl)Cl").substance is None


def test_search_can_find_aliases_without_selecting_an_identity(library):
    results = library.search("PhMe", role="solvent", limit=1, stock=True)
    assert results[0].substance.name == "Toluene"
    assert "PhMe" in results[0].substance.aliases
    assert results[0].stock and results[0].products
    ligands = library.search("Phos", role="ligand", limit=6)
    assert len(ligands) == 6 and all(
        "ligand" in x.substance.possible_roles for x in ligands
    )
    assert library.search("Phos", role="ligand", limit=3, offset=3) == ligands[3:]
    assert library.lookup("X-Phos").substance is None
    assert library.lookup("P(t-Bu)3").substance.sources
    with pytest.raises(ValueError):
        library.search("")


def test_listing_disagreement_never_becomes_a_verified_product(library):
    bad = library.lookup("Pd-161", supplier="Johnson Matthey")
    assert bad.status == "conflict" and bad.substance is None
    assert bad.listings[0].product.conflict_url
    bippy = library.lookup("BippyPhos Pd(allyl)OTf")
    assert "PRODUCT_CONFLICT" in bippy.warnings
    assert all(e.status == "conflict" and not e.substance_id for e in bippy.listings)
    assert all(e.status == "composition_only" for e in library.products(form="kit"))
    assert library.lookup("F1202", supplier="TCI").substance is None
    assert {e.product.code for e in library.products(role="base")} >= {
        "900501",
        "387649",
    }
    assert all(
        e.substance_id is None for e in library.listings if e.status == "conflict"
    )


def test_exact_name_precedes_source_specific_component_parsing(library):
    assert library.lookup("Octanoic acid, TMEDA").status == "unresolved"
    mixture = library.lookup("Octanoic acid, TMEDA", scope=ROCHE_SCOPE)
    assert mixture.status == "components" and not mixture.substance
    assert [c.substance.cas for c in mixture.components] == ["124-07-2", "110-18-9"]
    assert library.lookup(
        "N,N-Dimethylglycine hydrochloride", scope=ROCHE_SCOPE
    ).substance
    assert library.lookup("Missing, XPhos", scope=ROCHE_SCOPE).status == "partial"
    assert library.lookup("no ligand", scope=ROCHE_SCOPE).status == "control"
    assert library.lookup("Missing", scope=ROCHE_SCOPE).status == "missing"
    assert not library.lookup("XPhos, (invalid", scope=ROCHE_SCOPE).components


def test_binap_context_and_stock_boundaries(library):
    query = library.lookup("BINAP", stock=True)
    assert query.status == "ambiguous" and not query.stock
    assert len(query.alternatives) == 2
    for complex_, expected in [
        ("rac-BINAP Pd G3", "cas:98327-87-8"),
        ("(R)-BINAP Pd(allyl)Cl", "cas:76189-55-4"),
    ]:
        catalyst = library.lookup(complex_)
        obs = ligand_observation(catalyst, query)
        assert obs.status == "bound" and obs.bound_ligand_id == expected
        assert (
            ligand_observation(catalyst, library.lookup("XPhos")).status == "conflict"
        )
    assert library.lookup("BINAP").status == "ambiguous"
    assert library.lookup("rac-BINAP", stock=True).stock is None
    assert library.lookup("PhMe", stock=True).stock.scope == "substance_graph_only"


def test_product_snapshot_validation(tmp_path):
    payload = json.loads(PRODUCTS_PATH.read_text("utf-8"))
    entry = payload["products"][0]
    path = tmp_path / "products.json"
    for update in (
        {"version": "bad"},
        {"products": [entry, entry]},
        {"products": [{**entry, "url": "no-source"}]},
        {"products": [{**entry, "cas": "64-17-6"}]},
    ):
        path.write_text(json.dumps({**payload, **update}), "utf-8")
        with pytest.raises(ValueError):
            load_products(path)
    path.write_text(json.dumps({**payload, "products": [{**entry, "cas": "64-17-5"}]}))
    assert load_products(path)[0].status == "conflict"
    solution = next(p for p in payload["products"] if p["form"] == "solution")
    path.write_text(
        json.dumps({**payload, "products": [{**solution, "cas": "64-17-5"}]})
    )
    assert load_products(path)[0].status == "conflict"


def test_product_refresh_only_surfaces_material_changes(tmp_path):
    payload = json.loads(PRODUCTS_PATH.read_text("utf-8"))
    assert not product_changes(PRODUCTS_PATH)
    entries = payload["products"]
    entries[0]["as_of"] = "2026-12-25"
    entries[1]["details"] = "Revised supplier description"
    entries[-1]["code"] = "revised-code"
    entries.reverse()
    new = tmp_path / "new.json"
    new.write_text(json.dumps(payload), "utf-8")
    delta = product_changes(PRODUCTS_PATH, new)
    assert sorted(x.change for x in delta) == ["absent", "added", "changed"]
    assert next(x.fields for x in delta if x.change == "changed") == ("details",)


def test_source_controls_and_products_cannot_silently_select_an_id(library):
    for name in ("Palladium on carbon", "Pd/C"):
        report = library.lookup(name)
        assert report.status == "review"
        assert report.substance is None
        assert report.listings[0].product.code == "205699"
    for name in ("Missing", "no ligand"):
        report = library.lookup(name, scope=ROCHE_SCOPE, cas="64-17-5")
        assert report.status == "conflict" and not report.substance
    unknown = library.lookup("L999", supplier="TCI", cas="64-17-5")
    assert unknown.identity.claims[0].kind == "cas"
    assert unknown.status == "review" and not unknown.substance
    mixed = library.lookup("F1202", supplier="TCI", cas="64-17-5")
    assert mixed.status == "conflict" and not mixed.substance
    solution = library.lookup("186171", supplier="Sigma-Aldrich")
    assert solution.substance.cas == "109-72-8"
    assert solution.listings[0].status == "active_ingredient"


def test_cli_record_replay_and_jsonl(tmp_path, monkeypatch, capsys):
    path = str(tmp_path / "decisions.jsonl")
    args = [
        "reagent_poc",
        "record",
        "accept",
        "L1",
        "cas:564483-18-7",
        "--scope",
        "plate-v1",
        "--evidence",
        "example legend",
        "--reviewer",
        "reviewer",
        "--reviews",
        path,
    ]
    for _ in range(2):
        monkeypatch.setattr(sys, "argv", args)
        main()
        assert json.loads(capsys.readouterr().out)["verdict"] == "accept"
    requests = tmp_path / "questions.jsonl"
    requests.write_text('{"query":"L1","scope":"plate-v1"}\n{"query":"L1"}\n', "utf-8")
    monkeypatch.setattr(
        sys, "argv", ["reagent_poc", "batch", str(requests), "--reviews", path]
    )
    main()
    results = [json.loads(row) for row in capsys.readouterr().out.splitlines()]
    assert [r["status"] for r in results] == ["resolved", "unresolved"]

    marker = [
        x.replace("plate-v1", ROCHE_SCOPE) if x != "L1" else "Missing" for x in args
    ]
    monkeypatch.setattr(sys, "argv", marker)
    with pytest.raises(SystemExit):
        main()
    previous = requests.read_bytes()
    monkeypatch.setattr(
        sys, "argv", ["reagent_poc", "audit", "--output", str(requests)]
    )
    monkeypatch.setattr(
        "reagent_poc.__main__.audit_roche",
        lambda *_: {"schema_version": "reagent_audit.v1"},
    )
    with pytest.raises(SystemExit):
        main()
    assert requests.read_bytes() == previous


@pytest.mark.skipif(not DEFAULT_SOURCE.is_file(), reason="requires pinned Roche source")
def test_roche_coverage_and_bounds(library):
    report = audit_roche(library)
    assert report["wells"] == 72142
    assert len(report["rows"]) == 838
    assert sum(r["priority"] for r in report["rows"]) == 241
    assert report["fields"]["Catalyst"]["resolved_pct"] > 70
    pairs = [p for p in report["ligand_observations"] if p["ligand"] == "BINAP"]
    assert {p["bound_ligand_id"]: p["wells"] for p in pairs} == {
        "cas:98327-87-8": 756,
        "cas:76189-55-4": 533,
    }
    assert all(
        sum(field["status_counts"].values()) == field["occurrences"]
        for field in report["fields"].values()
    )
