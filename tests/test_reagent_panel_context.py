"""Verify that reaction-scoped panels cannot borrow support from other chemistry."""

import csv
from dataclasses import asdict
from io import StringIO
import json
import sys

import pytest

from reagent_poc import SimilarityEngine, design_panel, panel_contexts, panel_csv
from reagent_poc import __main__ as cli
from reagent_poc.behavior import _index_rows
from reagent_poc.source import DEFAULT_SOURCE, SOURCE_SHA256

_SUZUKI = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
_AMINE = "Brc1ccccc1.CCN>>CCNc1ccccc1"
_PAIR = dict(reaction="Suzuki-Miyaura", partners=("ArBr", "ArB(OH)2"))
_SYSTEM = dict(catalyst="XPhos Pd G2", ligand="XPhos")


def _row(exp, slot, solvent, area, **changes):
    return {
        "ELN_ID": exp,
        "PLATENUMBER": 1,
        "Coordinate": slot,
        "Reaction Type": "Suzuki-Miyaura",
        "FG A": "ArBr",
        "FG B": "ArB(OH)2",
        "Catalyst": "XPhos Pd G2",
        "Ligand": "XPhos",
        "Base": "K2CO3",
        "Solvent": solvent,
        "Secondary Solvent": None,
        "Tertiary Solvent": None,
        "Additive": None,
        "Coupling Reagent": None,
        "AREA_TOTAL_REDUCED": area,
        "output_column": "2 h at 60 C",
        **changes,
    }


@pytest.fixture(scope="module")
def screens():
    rows = []
    for i in range(3):
        labels = {"FG A": "ArB(OH)2", "FG B": "ArBr"} if i == 1 else {}
        rows.extend(
            [
                _row(f"positive{i}", "A1", "THF", 10, **labels),
                _row(f"positive{i}", "A2", "MeCN", 27, **labels),
                _row(f"positive{i}", "A3", "MeCN", 0, output_column=None, **labels),
                _row(f"positive{i}", "A4", "Toluene", 4, **labels),
            ]
        )
    for i in range(5):
        labels = dict(Catalyst="SPhos Pd G2", Ligand="SPhos")
        rows.extend(
            [
                _row(f"other{i}", "A1", "THF", 33, **labels),
                _row(f"other{i}", "A2", "MeCN", 3, **labels),
                _row(f"other{i}", "A3", "Toluene", 80, **labels),
            ]
        )
    rows.extend(
        [
            _row("reversed", "B1", "THF", 3),
            _row("reversed", "B2", "MeCN", 97, **{"FG A": "ArB(OH)2", "FG B": "ArBr"}),
            _row("alias", "C1", "THF", 20, **{"Reaction Type": "source alias"}),
            _row("alias", "C2", "MeCN", 21, **{"Reaction Type": "source alias"}),
            _row("incompatible", "D1", "THF", 20, **{"FG A": "ArCl"}),
            _row("incompatible", "D2", "MeCN", 93, **{"FG A": "ArCl"}),
            _row(
                "no anchor", "E1", "MeCN", 0, **{"FG A": "ArI", "output_column": None}
            ),
        ]
    )
    engine = SimilarityEngine(source=None)
    index = _index_rows(engine.library, reversed(rows), source_sha256="test")
    engine.behavior_index = lambda: index
    return engine


def test_menu_uses_graph_sites_and_independent_source_filters(screens):
    menu = panel_contexts("THF", engine=screens, reaction_smiles=_SUZUKI)
    assert menu.available and menu.source_sha256 == "test"
    assert [c.reaction for c in menu.choices] == ["Suzuki-Miyaura", "source alias"]
    first, alias = menu.choices
    assert first.partners == ("ArB(OH)2", "ArBr")
    assert (first.wells, first.reference_wells) == (29, 9)
    assert (alias.wells, alias.reference_wells) == (2, 1)
    assert {(s.ligand, s.wells, s.reference_wells) for s in first.systems} == {
        ("XPhos", 14, 4),
        ("SPhos", 15, 5),
    }
    panel = design_panel("THF", engine=screens, reaction_smiles=_SUZUKI)
    assert panel.context.handles == menu.handles
    assert panel.context.matched_contexts == 2 and panel.context.wells == 31
    assert {m.reaction for m in panel.context.matches} == {
        "Suzuki-Miyaura",
        "source alias",
    }
    json.dumps(asdict(panel), allow_nan=False)


def test_fixed_system_reverses_ranking_and_preserves_every_evidence_boundary(screens):
    opts = dict(
        engine=screens,
        objective="performance",
        budget=3,
        reaction_smiles=_SUZUKI,
        **_PAIR,
    )
    broad = design_panel("THF", **opts)
    narrow = design_panel("THF", **opts, **_SYSTEM)
    assert broad.wells[1].material.name == "Toluene"
    assert broad.wells[1].behavior.plate_median_delta == 47
    assert narrow.wells[1].material.name == "Acetonitrile"
    assert narrow.wells[1].strategy == "higher_area"
    e = narrow.wells[1].behavior
    assert e.anchor_wells == 4 and e.candidate_wells == 7
    assert e.candidate_missing_readout_wells == 3
    assert e.plate_median_delta == 17 and e.experiments == e.matched_groups == 3
    assert {x.experiment for x in e.examples} == {"positive0", "positive1", "positive2"}
    for example in e.examples:
        assert dict(example.background)["Catalyst"] == _SYSTEM["catalyst"]
    assert narrow.wells[2].strategy == "frequent"
    assert narrow.wells[2].behavior.candidate_wells == 3
    assert narrow == design_panel(
        "THF", **{**opts, "partners": _PAIR["partners"][::-1]}, **_SYSTEM
    )
    assert broad == design_panel("THF", **opts)
    strict = design_panel("THF", **opts, **_SYSTEM, minimum_experiments=4)
    assert strict.wells[1].strategy == "frequent"
    row = list(csv.DictReader(StringIO(panel_csv(narrow))))[1]
    assert (
        row["Reaction SMILES"] == _SUZUKI and row["Source reaction"] == "Suzuki-Miyaura"
    )
    assert (row["Partner A"], row["Partner B"]) == narrow.context.partners
    assert row["Context catalyst"] == "XPhos Pd G2" and row["Context ligand"] == "XPhos"
    assert row["Reaction signature"] == narrow.context.handles.signature_id
    assert row["Context reference wells"] == "4" and row["Matched ELNs"] == "3"


def test_no_matching_graph_or_reference_never_uses_pooled_support(screens):
    menu = panel_contexts("THF", engine=screens, reaction_smiles=_AMINE)
    assert menu.available and not menu.choices and menu.reason
    empty = design_panel(
        "THF", engine=screens, objective="performance", reaction_smiles=_AMINE
    )
    assert empty.context.wells == 0 and not empty.context.matches
    assert all(
        w.strategy == "nearest" and not w.behavior.candidate_wells
        for w in empty.wells[1:]
    )
    assert any("structure only" in w for w in empty.warnings)
    no_anchor = design_panel(
        "THF",
        engine=screens,
        objective="performance",
        reaction="Suzuki-Miyaura",
        partners=("ArI", "ArB(OH)2"),
    )
    assert no_anchor.context.reference_wells == 0
    assert no_anchor.wells[1].strategy == "frequent"
    assert no_anchor.wells[1].behavior.candidate_missing_readout_wells == 1
    assert all(not w.behavior.matched_groups for w in no_anchor.wells[1:])


@pytest.mark.parametrize(
    "bad",
    [
        dict(reaction="Suzuki-Miyaura"),
        dict(partners=("ArBr", "ArB(OH)2")),
        dict(reaction="missing", partners=("ArBr", "ArB(OH)2")),
        dict(partners="Br"),
        dict(reaction_smiles=_AMINE, **_PAIR),
        dict(reaction_smiles="bad"),
        dict(reaction_smiles=None),
        dict(reaction_smiles=" "),
        dict(reaction_smiles="x" * 4097),
        dict(catalyst="XPhos Pd G2"),
        dict(ligand="XPhos", **_PAIR),
        dict(catalyst="XPhos Pd G2", ligand="SPhos", **_PAIR),
        dict(catalyst="XPhos Pd G2", **_PAIR),
    ],
)
def test_invalid_or_inconsistent_requests_abstain(screens, bad):
    with pytest.raises(ValueError):
        design_panel("THF", engine=screens, **bad)


def test_ligand_context_scopes_the_precursor_and_never_uses_free_ligand_data(screens):
    menu = panel_contexts("XPhos Pd G2", engine=screens)
    assert menu.available and all(not c.systems for c in menu.choices)
    assert not panel_contexts("XPhos", engine=screens).available
    assert not panel_contexts("THF", engine=SimilarityEngine(source=None)).available
    free = design_panel("XPhos", engine=screens, reaction_smiles=_SUZUKI)
    assert not free.context.wells and all(w.behavior is None for w in free.wells)
    for query in ("XPhos", "XPhos Pd(crotyl)Cl"):
        with pytest.raises(ValueError):
            design_panel(query, engine=screens, **_PAIR)
    with pytest.raises(ValueError):
        design_panel("XPhos Pd G2", engine=screens, **_PAIR, **_SYSTEM)


@pytest.mark.skipif(not DEFAULT_SOURCE.is_file(), reason="Local Roche snapshot absent")
def test_context_cli_and_precursor_specific_roche_evidence(monkeypatch, capsys):
    query = "XPhos Pd(crotyl)Cl"
    common = [query, "--reaction-smiles", _SUZUKI]
    monkeypatch.setattr(sys, "argv", ["reagent_poc", "hte-contexts", *common])
    cli.main()
    result = json.loads(capsys.readouterr().out)
    assert result["available"] and result["source_sha256"] == SOURCE_SHA256
    assert any(c["reaction"] == "Suzuki-Miyaura" for c in result["choices"])
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "reagent_poc",
            "hte",
            *common,
            "--reaction",
            "Suzuki-Miyaura",
            "--partners",
            "ArBr",
            "ArB(OH)2",
            "--sourcing",
            "linked",
        ],
    )
    cli.main()
    panel = json.loads(capsys.readouterr().out)
    assert (
        panel["context"]["matched_contexts"] == 1
        and panel["context"]["reference_wells"]
    )
    assert panel["precursor"] == "Pd(crotyl)Cl"
    assert any(w["behavior"]["examples"] for w in panel["wells"][1:])
    for w in panel["wells"][1:]:
        for example in w["behavior"]["examples"]:
            bg = dict(example["background"])
            assert bg["Reaction Type"] == "Suzuki-Miyaura"
            assert {bg["FG A"], bg["FG B"]} == {"ArBr", "ArB(OH)2"}
            assert example["form"] == panel["precursor"]
