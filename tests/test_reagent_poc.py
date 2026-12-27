"""Regression tests for the isolated Pd ligand pilot."""

import json
import sys
from dataclasses import replace

import pytest

from reagent_poc import compare_ligands, load_catalog, structural_neighbors
from reagent_poc.screens import Context, _compare_rows
from reagent_poc.source import DEFAULT_SOURCE, read_source


CONTEXT = Context.of("Suzuki-Miyaura", "ArBr", "ArB(OH)2")


def _well(name="XPhos", coordinate="A1", area=0.0, **overrides):
    return {
        "ELN_ID": "experiment",
        "PLATENUMBER": 1,
        "Coordinate": coordinate,
        "Reaction Type": "Suzuki-Miyaura",
        "FG A": "ArBr",
        "FG B": "ArB(OH)2",
        "Base": "K2CO3",
        "Solvent": "THF",
        "Secondary Solvent": "water",
        "Tertiary Solvent": None,
        "Additive": None,
        "Coupling Reagent": None,
        "output_column": "16 h at 60 C",
        "AREA_TOTAL_REDUCED": area,
        "Catalyst": name + " Pd(crotyl)Cl",
        "Ligand": name,
        **overrides,
    }


def test_structural_neighbors_use_registry_and_preserve_unknowns():
    catalog = load_catalog()
    assert catalog.get("cas:564483-18-7") == catalog.get("xphos")
    assert catalog.product_for("XPhos Pd(crotyl)Cl").code == "Pd-170"
    assert catalog.product_for("XPhos Pd G2").code == "741825"
    assert catalog.product_for("XPhos Pd G3") is None
    neighbors = {r.name: r.tanimoto for r in structural_neighbors("XPhos")}
    assert 0 < neighbors["SPhos"] < 1
    assert neighbors["SPhos"] > neighbors["XantPhos"]
    assert catalog.get("QPhos").substance_id == "cas:312959-24-3"
    assert 0 < neighbors["QPhos"] < 1
    assert 0 < neighbors["AmPhos"] < neighbors["SPhos"]
    with pytest.raises(ValueError, match="Unknown panel ligand"):
        catalog.get("cas:384347-21-1")
    assert "XPhos" not in neighbors
    with pytest.raises(ValueError, match="Unknown panel ligand"):
        catalog.get("XPhos Pd G2")


def test_matched_wells_replicates_signed_and_absolute_response():
    rows = [
        _well(),
        _well(coordinate="A2", area=2),
        _well("SPhos", "A3", 6),
        _well(area=7, PLATENUMBER=2),
        _well("SPhos", "A3", 0, PLATENUMBER=2),
    ]
    report = _compare_rows(rows, "XPhos", CONTEXT, None)
    (other,) = report.comparisons
    assert (other.plates, other.experiments, other.matched_groups) == (2, 1, 2)
    assert (other.candidate_higher, other.candidate_lower, other.ties) == (1, 1, 0)
    assert other.plate_median_delta == -1
    assert other.plate_median_absolute_delta == 6
    assert [w.coordinate for w in other.evidence[0].anchor] == ["A1", "A2"]
    assert other.evidence[0].anchor[0].area == 0
    assert report == _compare_rows(reversed(rows), "XPhos", CONTEXT, None)


@pytest.mark.parametrize(
    "change",
    [
        {"PLATENUMBER": 2},
        {"ELN_ID": "different"},
        {"Base": "Cs2CO3"},
        {"Solvent": "EtOAc"},
        {"Secondary Solvent": None},
        {"output_column": None},
        {"Additive": "KOPiv"},
        {"Coupling Reagent": "unknown"},
        {"Tertiary Solvent": "DMF"},
        {"Catalyst": "SPhos Pd G2"},
        {"Catalyst": "XPhos Pd(crotyl)Cl"},
        {"Catalyst": "CuI, SPhos Pd(crotyl)Cl"},
        {"Ligand": "SPhos, XPhos"},
        {"FG B": "RNH2"},
        {"Reaction Type": "Buchwald-Hartwig"},
        {"AREA_TOTAL_REDUCED": None},
        {"AREA_TOTAL_REDUCED": float("nan")},
    ],
)
def test_unmatched_conflicting_and_incomplete_rows_do_not_create_evidence(change):
    report = _compare_rows(
        [_well(), _well("SPhos", "A2", 4, **change)], "XPhos", CONTEXT, None
    )
    assert not report.comparisons


def test_duplicate_wells_invalid_form_and_empty_context():
    with pytest.raises(ValueError, match="Duplicate source well"):
        _compare_rows([_well(), _well()], "XPhos", CONTEXT, None)
    with pytest.raises(ValueError, match="Unknown form"):
        _compare_rows([], "XPhos", CONTEXT, "free ligand")
    assert not _compare_rows(
        [_well()], "XPhos", replace(CONTEXT, reaction="SNAr"), None
    ).anchor_wells


def test_reject_wrong_source(tmp_path):
    p = tmp_path / "roche.parquet"
    p.write_bytes(b"not the pinned snapshot")
    with pytest.raises(ValueError, match="checksum"):
        read_source(p)


def test_cli_discovers_contexts_without_pooling_reactions(monkeypatch, capsys):
    from reagent_poc import __main__ as cli

    second = replace(CONTEXT, reaction="another source label")
    contexts = (CONTEXT, second, Context.of("Buchwald-Hartwig", "ArCl", "ArNH2"))
    monkeypatch.setattr(cli, "available_contexts", lambda ligand, path: contexts)
    rows = [_well(), _well("SPhos", "A2", 5)]

    def compare(ligand, *, reaction, partners, form, path):
        return _compare_rows(rows, ligand, Context.of(reaction, *partners), form)

    monkeypatch.setattr(cli, "compare_ligands", compare)
    monkeypatch.setattr(
        sys,
        "argv",
        ["reagent_poc", "compare", "XPhos", "--partners", "ArBr", "ArB(OH)2"],
    )
    cli.main()
    reports = json.loads(capsys.readouterr().out)
    assert [r["context"]["reaction"] for r in reports] == [
        CONTEXT.reaction,
        second.reaction,
    ]
    (first,) = reports[0]["comparisons"]
    assert first["example"]["candidate_coordinates"] == ["A2"]
    assert reports[1]["comparisons"] == []


@pytest.mark.skipif(
    not DEFAULT_SOURCE.is_file(), reason="fetch the Roche v2.1 snapshot for replay"
)
def test_pinned_roche_xphos_replays_paired_support():
    report = compare_ligands(
        "XPhos",
        reaction="Suzuki-Miyaura",
        partners=("ArB(OH)2", "ArBr"),
        form="Pd(crotyl)Cl",
    )
    row = next(r for r in report.comparisons if r.candidate == "SPhos")
    assert report.context_rows == 2048
    assert (row.matched_groups, row.plates, row.experiments) == (74, 11, 11)
    assert (row.candidate_higher, row.candidate_lower, row.ties) == (37, 33, 4)
