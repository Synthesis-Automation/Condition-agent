"""Co-use and observed LC responses must remain separate, auditable signals."""

from dataclasses import asdict
from pathlib import Path

import pytest

from reagent_poc.behavior import BehaviorSourceError, _index_rows, load_behavior
from reagent_poc.library import ReagentLibrary

_BASE = ("base", "cas:584-08-7", "cas:534-17-8")
_SOLVENT = ("solvent", "cas:109-99-9", "cas:75-05-8")
_LIGAND = ("ligand", "cas:564483-18-7", "cas:657408-07-6")


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


def _well(coord: str, area: float = 10, **changes) -> dict:
    return {
        "ELN_ID": "experiment",
        "PLATENUMBER": 1,
        "Coordinate": coord,
        "AREA_TOTAL_REDUCED": area,
        "Reaction Type": "source label",
        "FG A": "ArCl",
        "FG B": "ArNH2",
        "Base": "K2CO3",
        "Solvent": "THF",
        "Secondary Solvent": None,
        "Tertiary Solvent": None,
        "Catalyst": "XPhos Pd G2",
        "Ligand": "XPhos",
        "Additive": None,
        "Coupling Reagent": None,
        "output_column": "2 h at 60 C",
        **changes,
    }


def test_plate_medians_replicates_aliases_and_provenance(library):
    rows = [
        _well("A2", 12),
        _well("A1", 8, Base="Potassium carbonate"),
        _well("A3", 40, Base="Cs2CO3"),
        _well("B1", 25, Solvent="MeCN"),
        _well("B2", 5, Base="Cs2CO3", Solvent="MeCN"),
        _well("A1", 0, PLATENUMBER=2),
        _well("A2", 0, PLATENUMBER=2, Base="Cs2CO3"),
    ]
    index = _index_rows(library, rows)
    evidence = index.compare(*_BASE)
    assert evidence == _index_rows(library, reversed(rows)).compare(*_BASE)
    assert evidence.anchor_wells == 4 and evidence.candidate_wells == 3
    assert evidence.shared_contexts == 2 and evidence.context_similarity == 1
    assert evidence.matched_groups == 3 and evidence.both_zero_groups == 1
    assert (evidence.experiments, evidence.plates) == (1, 2)
    # Plate 1 has +30 and -20. Plate 2 has 0. Both plates get equal weight.
    assert evidence.plate_median_delta == 2.5
    assert evidence.plate_median_absolute_delta == 12.5
    assert evidence.behavior_similarity == 0.875
    (example,) = evidence.examples
    assert example.delta_area == 30 and example.form is None
    assert [w.coordinate for w in example.anchor] == ["A1", "A2"]
    assert example.anchor[0].label == "Potassium carbonate"
    assert "Base" not in dict(example.background)
    assert dict(example.background)["output_column"] == "2 h at 60 C"
    reverse = index.compare(_BASE[0], _BASE[2], _BASE[1])
    assert reverse.plate_median_delta == -2.5
    assert reverse.behavior_similarity == evidence.behavior_similarity
    assert reverse.examples[0].anchor == example.candidate


def test_missing_or_different_readouts_preserve_usage_without_matched_area(library):
    rows = []
    for plate, label in enumerate([None, " ", "2 h at 60 C [UNKNOWN time/temp]"], 1):
        rows.extend(
            [
                _well("A1", 0, PLATENUMBER=plate, output_column=label),
                _well("A2", 0, PLATENUMBER=plate, output_column=label, Base="Cs2CO3"),
            ]
        )
    rows.extend(
        [
            _well("A1", 0, PLATENUMBER=4),
            _well("A2", 7, PLATENUMBER=4, Base="Cs2CO3", output_column="4 h at 60 C"),
        ]
    )
    e = _index_rows(library, rows).compare(*_BASE)
    assert e.anchor_missing_readout_wells == e.candidate_missing_readout_wells == 3
    assert e.anchor_wells == e.candidate_wells == 4
    assert e.context_similarity == 1 and e.shared_contexts == 1
    assert e.matched_groups == e.both_zero_groups == 0 and not e.examples
    assert e.behavior_similarity is e.plate_median_absolute_delta is None


@pytest.mark.parametrize(
    "area", [None, float("nan"), float("inf"), -1, 101, True, "20"]
)
def test_invalid_area_does_not_contribute_to_outcomes(library, area):
    rows = [_well("A1", area), _well("A2", 100, Solvent="MeCN")]
    e = _index_rows(library, rows).compare(*_SOLVENT)
    assert e.context_similarity == 1 and e.behavior_similarity is None
    assert e.anchor_missing_readout_wells == 0


@pytest.mark.parametrize("change", [{"PLATENUMBER": 2}, {"ELN_ID": "elsewhere"}])
def test_context_can_be_shared_across_plates_but_lc_areas_cannot(library, change):
    rows = [_well("A1"), _well("A1", Solvent="MeCN", **change)]
    e = _index_rows(library, rows).compare(*_SOLVENT)
    assert e.context_similarity == 1 and not e.matched_groups


@pytest.mark.parametrize(
    "change",
    [
        {"Base": "Cs2CO3"},
        {"Secondary Solvent": "Water"},
        {"Tertiary Solvent": "EtOH"},
        {"Catalyst": "XPhos Pd G3"},
        {"Additive": "unresolved observation"},
        {"Ligand": None},
        {"Coupling Reagent": "HATU"},
        {"Reaction Type": "different"},
        {"FG A": "ArNH2", "FG B": "ArCl"},
    ],
)
def test_solvent_substitution_keeps_other_reported_labels_fixed(library, change):
    rows = [_well("A1"), _well("A2", Solvent="MeCN", **change)]
    e = _index_rows(library, rows).compare(*_SOLVENT)
    assert e.context_similarity == 0 and not e.matched_groups
    assert e.behavior_similarity is None


def test_context_jaccard_and_ineligible_observations(library):
    rows = [
        _well("A1"),
        _well("A2", Solvent="MeCN"),
        _well("A3", Base="Cs2CO3"),
        _well("A4", Solvent="MeCN", Additive="unresolved observation"),
        _well("A5", **{"Secondary Solvent": "Tetrahydrofuran"}),
        _well("A6", Additive="K2CO3, THF"),
        _well("A7", Solvent="THF, MeCN"),
        _well("A8", Solvent="K2CO3"),
        _well("A9", **{"FG B": " "}),
        _well("A10", ELN_ID=None),
        _well(" ", Solvent="MeCN"),
    ]
    index = _index_rows(library, rows)
    e = index.compare(*_SOLVENT)
    assert e.anchor_wells == e.candidate_wells == 2
    assert e.context_similarity == pytest.approx(1 / 3)
    assert e.matched_groups == 1
    absent = index.compare("solvent", _SOLVENT[1], _BASE[1])
    assert absent.candidate_wells == 0 and absent.context_similarity is None


def test_ligand_needs_agreement_with_exact_precatalyst_and_same_form(library):
    rows = [
        _well("A1"),
        _well("A2", 15, Catalyst="SPhos Pd G2", Ligand="SPhos"),
        _well("A3", Catalyst="SPhos Pd(crotyl)Cl", Ligand="SPhos"),
        _well("A4", Catalyst="XPhos Pd G2", Ligand="SPhos"),
        _well("A5", Catalyst=None),
        _well("A6", Ligand="no ligand"),
        _well("A7", Catalyst="AmPhos Pd(crotyl)Cl", Ligand="AmPhos"),
        _well("A8", Catalyst="rac-BINAP Pd G3", Ligand="BINAP"),
    ]
    index = _index_rows(library, rows)
    e = index.compare(*_LIGAND)
    assert (e.anchor_wells, e.candidate_wells) == (1, 2)
    assert e.forms == ("Pd G2",) and e.matched_groups == 1
    assert e.context_similarity == 0.5 and e.plate_median_delta == 5
    example = e.examples[0]
    assert example.candidate[0].catalyst == "SPhos Pd G2"
    assert {"Ligand", "Catalyst"}.isdisjoint(dict(example.background))
    # A disputed complex is held. An ambiguous ligand label may be narrowed
    # within the well by a uniquely resolved racemic complex.
    other = index.compare("ligand", "cas:932710-63-9", "cas:98327-87-8")
    assert (other.anchor_wells, other.candidate_wells) == (0, 1)


def test_examples_are_bounded_by_experiment_and_support_is_not_truncated(library):
    rows = [
        _well(coord, ELN_ID=eln, Base=base)
        for eln in ("D", "C", "B", "A")
        for coord, base in (("A1", "K2CO3"), ("A2", "Cs2CO3"))
    ]
    e = _index_rows(library, rows).compare(*_BASE)
    assert e.experiments == e.plates == e.matched_groups == 4
    assert [ex["experiment"] for ex in asdict(e)["examples"]] == ["A", "B", "C"]


def test_precursor_filters_both_context_and_outcome_support(library):
    g2 = [
        _well("A1", 10),
        _well("A2", 30, Catalyst="SPhos Pd G2", Ligand="SPhos"),
        _well("A3", 0, Solvent="MeCN", output_column=None),
    ]
    crotyl = [
        _well("B1", 10, Catalyst="XPhos Pd(crotyl)Cl"),
        _well("B2", 5, Catalyst="SPhos Pd(crotyl)Cl", Ligand="SPhos"),
        _well(
            "B3",
            0,
            Catalyst="SPhos Pd(crotyl)Cl",
            Ligand="SPhos",
            output_column="unknown",
        ),
    ]
    index = _index_rows(library, [*g2, *crotyl])
    pooled = index.compare(*_LIGAND)
    assert pooled.forms == ("Pd G2", "Pd(crotyl)Cl")
    assert pooled.matched_groups == 2 and pooled.plates == 1
    assert pooled.plate_median_delta == 7.5
    assert pooled.plate_median_absolute_delta == 12.5
    assert pooled.shared_contexts == 2 and pooled.context_similarity == pytest.approx(
        2 / 3
    )
    for form, rows in [("Pd G2", g2), ("Pd(crotyl)Cl", crotyl)]:
        e = index.compare(*_LIGAND, precursor=form)
        assert e == _index_rows(library, rows).compare(*_LIGAND)
        assert e.forms == (form,) and e.examples[0].form == form
        assert e.matched_groups == 1
    assert index.compare(*_LIGAND, precursor=None) == pooled


def test_precursor_does_not_fall_back_to_other_complexes_or_free_ligand(library):
    rows = [
        _well("A1", 0, output_column=None),
        _well("A2", Catalyst="SPhos Pd(crotyl)Cl", Ligand="SPhos"),
        _well("A3", Catalyst=None),
        _well("A4", Catalyst=None, Ligand="SPhos"),
    ]
    index = _index_rows(library, rows)
    e = index.compare(*_LIGAND, precursor="Pd G2")
    assert e.anchor_wells == e.anchor_missing_readout_wells == e.anchor_contexts == 1
    assert e.candidate_wells == e.candidate_contexts == e.matched_groups == 0
    assert not e.forms and not e.examples
    assert e.context_similarity is e.behavior_similarity is None
    missing = index.compare(*_LIGAND, precursor="Pd G3")
    assert missing == _index_rows(library, []).compare(*_LIGAND)
    assert index.compare(*_LIGAND, precursor="pd g2") == missing
    for pair, form in [(_LIGAND, " "), (_BASE, "Pd G2"), (_SOLVENT, "Pd G2")]:
        with pytest.raises(ValueError, match="precursor"):
            index.compare(*pair, precursor=form)


def test_invalid_source_ids_and_duplicates_are_rejected(library, tmp_path: Path):
    path = tmp_path / "roche.parquet"
    with pytest.raises(BehaviorSourceError, match="Missing"):
        load_behavior(library, path)
    path.write_bytes(b"bad snapshot")
    with pytest.raises(BehaviorSourceError, match="checksum"):
        load_behavior(library, path)
    with pytest.raises(ValueError, match="Duplicate source well"):
        _index_rows(library, [_well("A1"), _well("A1", Base="Cs2CO3")])
    empty = _index_rows(library, [])
    for params in [("acid", "x", "y"), ("base", "", "y"), ("base", "y", "y")]:
        with pytest.raises(ValueError):
            empty.compare(*params)
