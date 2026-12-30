"""Direct precursor ranking should hold out whole target graphs and refuse sparse calls."""

from dataclasses import replace

import pytest

from scope_poc.alternative_test import evaluate
from scope_poc.graph import molecule, site
from scope_poc.screens import Cell


def _cell(halide: str, ring: str, y: float, line: int = 2, amine: str = "NC") -> Cell:
    return Cell(
        "screen",
        site(molecule(halide + ring), 1),
        site(molecule(amine), 0),
        ("Pd", "solvent"),
        ((line, y),),
    )


def test_whole_product_held_out_and_correct_analogue_stratum() -> None:
    a = _cell("I", "c1ccccc1", 0)
    b = _cell("Br", "c1ccccc1", 80, 3)
    helper = _cell("Br", "c1cccnc1", 70, 4)
    other = _cell("I", "c1cccnc1", 6, 5)
    cells = [
        a,
        b,
        helper,
        other,
        _cell("Br", "c1cc[13cH]cc1", 0, 6),
        replace(_cell("I", "c1ccncc1", 99, 7), source="other"),
        replace(_cell("I", "c1ccncc1", 99, 8), recipe=("other",)),
        _cell("I", "c1ccncc1", 99, 9, "NCC"),
        replace(_cell("Br", "c1ccncc1", 0), readings=((10, 0), (11, 80))),
    ]
    summary, rows = evaluate(cells)
    assert summary["excluded_conflicts"] == 1
    row = next(r for r in rows if r["target"] == "CNc1ccccc1")
    options = row["alternatives"]
    assert options[row["choices"]["median_selective"]]["halide"] == "Br"
    assert options[row["choices"]["iodide_first"]]["yield_pct"] == 0
    assert {x["readings"][0][0] for o in options for x in o["analogues"]} == {4, 5}
    # Changing held-out yields must not change this target's choice.
    changed = [replace(a, readings=((2, 100),)), replace(b, readings=((3, 0),)), *cells[2:]]
    regraded = next(r for r in evaluate(changed)[1] if r["target"] == row["target"])
    assert regraded["choices"] == row["choices"]


def test_missing_support_keeps_zero_and_abstains() -> None:
    cells = [
        _cell("I", "c1ccccc1", 0),
        _cell("Br", "c1ccccc1", 50, 3),
        _cell("Br", "c1cccnc1", 60, 4),
    ]
    summary, rows = evaluate(cells)
    assert rows[0]["abstain"] == "missing_analogue"
    assert rows[0]["choices"]["median_selective"] is None
    assert summary["methods"]["median_selective"]["macro_regret"] is None
    assert summary["methods"]["median_with_fallback"]["missed_hit"] == 1
    assert summary["zero_and_hit"] == 1


def test_tied_analogues_and_product_weighting() -> None:
    a = _cell("I", "c1ccccc1", 10)
    b = _cell("Br", "c1ccccc1", 50, 3)
    cells = [
        a,
        b,
        replace(a, recipe=("b",)),
        replace(b, recipe=("b",)),
        _cell("I", "c1cccnc1", 55, 4),
        _cell("Br", "c1cccnc1", 55, 5),
    ]
    summary, rows = evaluate(cells)
    assert len(rows) == 3
    assert summary["methods"]["iodide_first"]["macro_regret"] == 20
    assert summary["abstentions"] == {"top_tie": 1, "missing_analogue": 1}


def test_different_amine_assignments_are_identified() -> None:
    a = _cell("Cl", "c1ccccc1", 50, amine="Nc1cccnc1")
    b = _cell("I", "c1cccnc1", 15, 3, "Nc1ccccc1")
    summary, rows = evaluate([a, b])
    assert summary["different_amine"] == 1
    assert rows[0]["abstain"] == "missing_analogue"
    assert evaluate([a, replace(b, source="other")])[1] == []


def test_duplicate_held_out_option_rejected() -> None:
    a = _cell("Cl", "c1ccccc1", 10)
    with pytest.raises(ValueError, match="multiple assignments"):
        evaluate([a, a])
