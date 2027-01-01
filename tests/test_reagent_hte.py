"""Cross-layer checks for one-factor HTE proposals and review exports."""

import csv
from dataclasses import asdict, replace
from io import StringIO
import json
from pathlib import Path
import sys

import pytest

from reagent_poc import SimilarityEngine, design_panel, hte_options, panel_csv
from reagent_poc import __main__ as cli
from reagent_poc.source import DEFAULT_SOURCE, SOURCE_SHA256


@pytest.fixture(scope="module")
def offline():
    return SimilarityEngine(source=None)


def test_precursor_locked_and_supply_scoped_to_exact_complex(offline):
    name = "XPhos Pd(crotyl)Cl"
    options = hte_options(offline.library.lookup(name), offline.library)
    assert options.precursors == (options.locked_precursor,) == ("Pd(crotyl)Cl",)
    p = design_panel(name, engine=offline, budget=8, sourcing="linked")
    assert p.precursor == options.locked_precursor
    assert (
        p.wells
        == design_panel(
            "XPhos", engine=offline, precursor=p.precursor, sourcing="linked"
        ).wells
    )
    assert p.eligible == 3 and p.unfilled == 4
    assert [w.number for w in p.wells] == [1, 2, 3, 4]
    assert p.wells[0].strategy == "reference"
    assert p.wells[0].material.products[0].code == "Pd-170"
    assert {prod.code for w in p.wells for prod in w.material.products} == {
        "Pd-170",
        "Pd-171",
        "Pd-172",
        "Pd-152",
    }
    for w in p.wells:
        assert w.ligand and w.ligand.substance_id != w.material.substance_id
        assert w.form_source and all(
            link.form == "complex" and link.precursor == p.precursor
            for link in w.material.products
        )
        assert w.behavior is None and w.strategy != "matched"
    assert not p.source_sha256
    json.dumps(asdict(p), allow_nan=False)


def test_no_precursor_fallback_even_if_unfillable(offline):
    p = design_panel("XPhos Pd G2", engine=offline, sourcing="linked")
    assert len(p.wells) == 1 and p.unfilled == 7
    assert p.wells[0].material.products[0].code == "741825"
    free = design_panel("XPhos", engine=offline, sourcing="linked")
    assert free.unfilled == 7 and not free.wells[0].ligand
    assert [pr.code for pr in free.wells[0].material.products] == ["D5038"]


def test_free_panel_is_unique_deterministic_and_excludable(offline):
    p = design_panel("XPhos", engine=offline)
    assert (
        len(p.wells) == 8
        and p.wells == design_panel("cas:564483-18-7", engine=offline).wells
    )
    assert len({w.material.substance_id for w in p.wells}) == 8
    assert {w.strategy for w in p.wells} == {"reference", "close", "diverse"}
    assert p.wells[1].material.name == "EPhos"
    assert p.wells[1].material.substance_id == "cas:2118959-55-8"
    assert all(w.behavior is None and w.ligand is None for w in p.wells)
    revised = design_panel("XPhos", engine=offline, exclude=("EPhos",))
    assert revised.wells[1].material.name == "RuPhos"
    assert revised.exclude == (p.wells[1].material.substance_id,)
    assert revised.exclusions["excluded"] == 1
    assert len(revised.wells) == 8
    assert not set(revised.exclude).intersection(
        w.material.substance_id for w in revised.wells
    )
    assert design_panel("XPhos", engine=offline, budget=1).unfilled == 0


def test_exclude_complex_or_bound_ligand_by_resolved_identity(offline):
    opts = dict(engine=offline, precursor="Pd(crotyl)Cl")
    a = design_panel("XPhos", **opts, exclude=("SPhos",))
    b = design_panel("XPhos", **opts, exclude=("SPhos Pd(crotyl)Cl",))
    assert a.wells == b.wells and a.exclusions["excluded"] == 1
    assert all(w.ligand.name != "SPhos" for w in a.wells)


@pytest.mark.parametrize(
    "query, kwargs",
    [
        ("XPhos Pd G2", dict(precursor="Pd G3")),
        ("XPhos", dict(precursor="Pd(allyl)Cl")),
        ("THF", dict(precursor="Pd G2")),
        ("THF", dict(role="base")),
        ("TMEDA", {}),
        ("BINAP", {}),
        ("cas:229184-98-9", {}),
        ("S-BINAP", {}),
        ("AmPhos Pd(crotyl)Cl", {}),
        ("cas:528814-26-8", {}),
        ("K2CO3", dict(exclude=("BINAP",))),
        ("THF", dict(exclude=("THF",))),
        ("XPhos Pd G2", dict(exclude=("XPhos",))),
        ("THF", dict(sourcing="in_stock")),
        ("THF", dict(objective="yield")),
        ("THF", dict(objective=None)),
        ("THF", dict(budget=0)),
        ("THF", dict(budget=97)),
        ("THF", dict(budget=True)),
        ("THF", dict(minimum_experiments=0)),
    ],
)
def test_bad_request_never_relaxes_constraints(query, kwargs, offline):
    with pytest.raises(ValueError):
        design_panel(query, engine=offline, **kwargs)


@pytest.mark.parametrize(
    "label, cas",
    [("(R)-MeO-BIPHEP", "133545-16-1"), ("(S)-MeO-BIPHEP", "133545-17-2")],
)
def test_unspecified_axial_structures_are_withheld_by_name_and_id(label, cas, offline):
    for query in (label, cas, "cas:" + cas):
        report = offline.library.lookup(query)
        assert "INCOMPLETE_REGISTRY_GRAPH" in report.warnings
        assert report.substance.caution and report.substance.sources
        assert not report.substance.smiles
        assert hte_options(report, offline.library) is None
        with pytest.raises(ValueError, match="undisputed"):
            design_panel(query, engine=offline)


def test_repaired_base_and_removed_phosphine_identity(offline):
    from reagent_poc.graph_checks import graph_warning

    assert graph_warning("cas:109-05-7", "OC(=O)CCCC(=O)O") == "DISPUTED_REGISTRY_GRAPH"
    assert graph_warning("cas:594-09-2", "C#CC(CCC(=O)O)N") == "DISPUTED_REGISTRY_GRAPH"
    phosphine = offline.library.lookup("cas:594-09-2")
    assert phosphine.substance.smiles == "CP(C)C"
    assert "ligand" in hte_options(phosphine, offline.library).roles
    for query in ("2-Methylpiperidine", "109-05-7", "cas:109-05-7"):
        report = offline.library.lookup(query)
        assert report.substance.smiles == "CC1CCCCN1"
        assert "base" in report.substance.possible_roles
        assert "DISPUTED_REGISTRY_GRAPH" not in report.warnings
    nitrile = offline.library.lookup("52364-71-3")
    assert "ligand" not in nitrile.substance.possible_roles
    assert hte_options(nitrile, offline.library) is None
    assert offline.library.lookup("MeO-BIPHEP", cas="52364-71-3").status == "conflict"


def test_base_and_solvent_compatibility_before_diversity(offline):
    bases = design_panel("K2CO3", engine=offline, budget=96)
    assert bases.unfilled == 92
    assert {w.material.name for w in bases.wells} == {
        "Potassium carbonate",
        "Cesium carbonate",
        "Sodium carbonate",
        "Li2CO3",
    }
    assert bases.exclusions["ionic_base_mismatch"] > 0
    solvents = design_panel("THF", engine=offline, budget=96)
    assert not {
        "TFA",
        "Trifluoroacetic acid",
        "Acetic acid",
        "Pyridine",
        "Benzene-d6",
        "Ethanol",
    }.intersection(w.material.name for w in solvents.wells)
    assert solvents.exclusions["isotope_label"] > 0
    assert solvents.exclusions["hydrogen_donor_mismatch"] > 0
    linked = design_panel("THF", engine=offline, sourcing="linked")
    assert len(linked.wells) == 3 and not linked.wells[0].material.products
    assert any("reference lacks" in t for t in linked.warnings)
    assert all(w.material.products for w in linked.wells[1:])


def test_supplier_proposals_are_pending_and_strictly_separate(offline):
    class Board:
        library = offline.library
        revision = "test.1"

        def pending_products(self, sid):
            return [{}] if sid == "cas:657408-07-6" else []

        def offers(self, sid):
            return []

        def supplier_checks(self, sid):
            return [
                dict(
                    supplier="example",
                    code=code,
                    status=status,
                    source=dict(
                        form=form, source_url="https://example.test", as_of="2026-01-01"
                    ),
                )
                for code, status, form in [
                    ("test", "corroborated", "substance"),
                    ("bad", "hold", "substance"),
                    ("form", "corroborated", "solution"),
                ]
            ]

    engine = SimilarityEngine(board=Board(), source=None)
    p = design_panel("XPhos", engine=engine, sourcing="supported")
    assert p.catalog_revision == "test.1" and p.unfilled == 6
    m = p.wells[1].material
    assert m.name == "SPhos" and not m.products
    assert [item.code for item in m.corroborated] == ["test"]
    assert design_panel("XPhos", engine=engine, sourcing="linked").unfilled == 7


def test_csv_preserves_ids_and_escapes_spreadsheet_formulas(offline):
    p = design_panel("XPhos Pd G2", engine=offline)
    first = p.wells[0]
    hostile = replace(first, material=replace(first.material, name=" =1+1"))
    rows = list(
        csv.DictReader(StringIO(panel_csv(replace(p, wells=(hostile, *p.wells[1:])))))
    )
    assert rows[0]["Material"] == "' =1+1"
    assert rows[0]["Substance ID"] == first.material.substance_id
    assert rows[0]["Bound ligand ID"] == first.ligand.substance_id
    assert len(rows) == len(p.wells) and all(
        r["Fixed precursor"] == "Pd G2" for r in rows
    )


def test_cli_review_export_cannot_overwrite(tmp_path: Path, monkeypatch, capsys):
    path = tmp_path / "panel.csv"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "reagent_poc",
            "hte",
            "THF",
            "--budget",
            "4",
            "--objective",
            "exploration",
            "--no-screen",
            "--csv",
            str(path),
        ],
    )
    cli.main()
    report = json.loads(capsys.readouterr().out)
    assert report["role"] == "solvent" and len(report["wells"]) == 4
    assert report["schema_version"] == "reagent_hte.v1"
    rows = list(csv.DictReader(StringIO(path.read_text(encoding="utf-8-sig"))))
    assert report["objective"] == "exploration"
    assert {row["Objective"] for row in rows} == {"exploration"}
    assert {row["Strategy"] for row in rows[1:]} == {"diverse"}
    assert [r["Substance ID"] for r in rows] == [
        w["material"]["substance_id"] for w in report["wells"]
    ]
    path.write_text("existing work", encoding="utf8")
    with pytest.raises(SystemExit):
        cli.main()
    assert path.read_text("utf8") == "existing work"


@pytest.mark.parametrize("query", ["XPhos", "XPhos Pd(crotyl)Cl", "THF"])
def test_performance_without_observations_is_explicitly_structural(offline, query):
    p = design_panel(query, engine=offline, objective="performance", budget=4)
    alternatives = p.wells[1:]
    assert p.objective == "performance" and p.source_sha256 is None
    assert alternatives and all(w.strategy == "nearest" for w in alternatives)
    assert all(w.behavior is None for w in alternatives)
    assert all("fallback" in w.reason.lower() for w in alternatives)
    assert any("Fallback" in warning for warning in p.warnings)
    scores = [w.structure for w in alternatives]
    assert scores == sorted(scores, reverse=True)


@pytest.mark.parametrize("objective", ["balanced", "exploration", "performance"])
def test_objective_never_relaxes_precursor_sourcing_or_exclusions(offline, objective):
    p = design_panel(
        "XPhos",
        engine=offline,
        budget=8,
        precursor="Pd(crotyl)Cl",
        objective=objective,
        sourcing="linked",
        exclude=("SPhos",),
    )
    assert p.objective == objective and p.unfilled == 5
    assert {w.material.products[0].code for w in p.wells} == {
        "Pd-170",
        "Pd-171",
        "Pd-152",
    }
    assert all(w.ligand and w.ligand.name != "SPhos" for w in p.wells)


@pytest.mark.skipif(not DEFAULT_SOURCE.is_file(), reason="Local Roche snapshot absent")
def test_matched_picks_are_form_specific_and_support_threshold_is_strict():
    engine = SimilarityEngine()
    p = design_panel("XPhos Pd(crotyl)Cl", engine=engine, budget=4, sourcing="linked")
    assert p.source_sha256 == SOURCE_SHA256 and not p.unfilled
    assert p.objective == "balanced"
    assert p == design_panel(
        p.query, engine=engine, budget=4, sourcing="linked", objective="balanced"
    )
    assert [w.strategy for w in p.wells] == ["reference", "close", "matched", "diverse"]
    assert p.wells[2].ligand.name == "SPhos"
    assert p.wells[2].behavior.experiments == 46
    assert p.wells[2].behavior.matched_groups == 307
    for well in p.wells[1:]:
        assert well.behavior.forms == (p.precursor,)
        assert all(example.form == p.precursor for example in well.behavior.examples)
    strict = design_panel(p.query, engine=engine, budget=4, minimum_experiments=1000)
    assert all(w.strategy != "matched" for w in strict.wells)
    free = design_panel("XPhos", engine=engine)
    assert all(w.behavior is None for w in free.wells)
    perf = design_panel(
        p.query, engine=engine, objective="performance", minimum_experiments=1000
    )
    assert {w.strategy for w in perf.wells[1:]} == {"frequent"}
    counts = [w.behavior.candidate_wells for w in perf.wells[1:]]
    assert counts == sorted(counts, reverse=True)
    assert all(w.behavior.forms == (p.precursor,) for w in perf.wells[1:])
    solvent = design_panel("THF", engine=engine, objective="performance", budget=96)
    higher = [w for w in solvent.wells if w.strategy == "higher_area"]
    assert higher and higher == list(solvent.wells[1 : len(higher) + 1])
    assert all(
        w.behavior.plate_median_delta > 0 and w.behavior.experiments >= 3
        for w in higher
    )
    deltas = [w.behavior.plate_median_delta for w in higher]
    assert deltas == sorted(deltas, reverse=True)
    rows = list(csv.DictReader(StringIO(panel_csv(solvent))))
    for well, row in zip(solvent.wells[1:], rows[1:], strict=True):
        assert row["Objective"] == "performance"
        assert int(row["Roche wells for candidate"]) == well.behavior.candidate_wells
        assert int(row["Matched plates"]) == well.behavior.plates
