"""Synthetic fixtures for the development scope pilot. No local corpus required."""

import json
from pathlib import Path

import numpy as np
import pytest

from scope_poc.benchmark import splits
from scope_poc.combinations import leave_one_out
from scope_poc.edits import describe, find_matches
from scope_poc.features import _effect, flags
from scope_poc.graph import Site, molecule, reconstruct, site
from scope_poc.publications import hold_out
from scope_poc.query import _contrast, assess, lookup
from scope_poc.replay import replay
from scope_poc.screens import Cell, compare
from scope_poc.series import endpoints, summarize

ETHYL = Site("CCBr", "C[CH2:1]Br")
BENZYL = Site("BrCc1ccccc1", "Br[CH2:1]c1ccccc1")
PHENOL = site(molecule("Oc1ccccc1"), 0)
TOKENS = ["broken:Br-C:SINGLE>NONE", "formed:C-O:NONE>SINGLE", "hydrogen_change:O-H:SINGLE>NONE"]


def _anchor(s: Site) -> list:
    return [[], dict(smiles=s.smiles, marked=s.marked)]


def _record(variable: Site, obs: str, y: float | None = 80) -> dict:
    return dict(
        anchors=[_anchor(variable), _anchor(PHENOL)],
        edits=TOKENS,
        src="example",
        series="s1",
        ref="r1",
        recipe="r",
        obs=obs,
        y=y,
        timed=False,
        quality="review",
        rxn="CCBr.Oc1ccccc1>>CCOc1ccccc1",
    )


def _cell(aryl: str, amine: str, y: float, recipe: str = "r") -> Cell:
    return Cell("test", Site(aryl, aryl), Site(amine, amine), (recipe,), ((1, y),))


def test_unique_target_and_unresolved_structure() -> None:
    a, n = reconstruct("Brc1ccc(Br)cc1", "CN", "CNc1ccc(Br)cc1")
    assert a.smiles == "Brc1ccc(Br)cc1"
    assert n.smiles == "CN"
    assert reconstruct("Brc1ccccc1", "CN", "COc1ccccc1") is None
    assert reconstruct("Brc1ccccc1", "CN.Cl", "CNc1ccccc1") is None


def test_anchor_collapses_symmetry_but_distinguishes_sites() -> None:
    assert site(molecule("NCCN"), 0) == site(molecule("NCCN"), 3)
    assert site(molecule("NCC(C)N"), 0) != site(molecule("NCC(C)N"), 4)


def test_replay_needs_exact_stereo_and_leaving_group() -> None:
    row = _record(ETHYL, "a")
    assert replay(row) == "exact"
    assert replay(dict(row, edits=TOKENS[1:])) == "outside_replay"
    assert replay(dict(row, rxn="CCBr.Oc1ccccc1>>CCc1ccccc1O")) == "unresolved"
    assert replay(dict(row, anchors=row["anchors"][::-1])) == "exact"
    chiral = Site("C[C@@H](F)CBr", "C[C@@H](F)[CH2:1]Br")
    assert (
        replay(dict(_record(chiral, "b"), rxn="C[C@@H](F)CBr.Oc1ccccc1>>C[C@H](F)COc1ccccc1"))
        == "unresolved"
    )


def test_replay_ambiguous_leaving_branches() -> None:
    row = _record(Site("BrCBr", "Br[CH2:1]Br"), "x")
    assert replay(dict(row, rxn="BrCBr.Oc1ccccc1>>BrCOc1ccccc1")) == "ambiguous"


def test_core_endpoints_check_atom_and_product_bond() -> None:
    def state(element: str, idx: int, component: int, h: int, d: int) -> dict:
        return dict(
            element=element,
            atom_index=idx,
            component_index=component,
            total_hydrogens=h,
            heavy_atom_degree=d,
            formal_charge=0,
            isotope=0,
            aromatic=False,
            hybridization="SP3",
        )

    items = [
        dict(before_state=state("C", 1, 0, 2, 2), after_state=state("C", 1, 0, 2, 2)),
        dict(before_state=state("O", 0, 1, 1, 1), after_state=state("O", 2, 0, 0, 2)),
    ]
    rxn = "CCBr.Oc1ccccc1>>CCOc1ccccc1"
    assert [s for _, s in endpoints(rxn, TOKENS, items)] == [ETHYL, PHENOL]
    with pytest.raises(ValueError, match="Bond"):
        endpoints(rxn, ["formed:C-O:NONE>DOUBLE"], items)
    items[1]["before_state"]["element"] = "N"
    with pytest.raises(ValueError, match="Element"):
        endpoints(rxn, TOKENS, items)


def test_different_recipe_or_reference_is_not_a_series() -> None:
    a, b = _record(ETHYL, "a"), _record(BENZYL, "b")
    for change in (dict(ref="r2"), dict(recipe="r2"), dict(series="s2"), dict(edits=["other"])):
        assert summarize([a, dict(b, **change)])[1] == []


def test_conflict_and_missing_never_become_zero() -> None:
    rows = [_record(ETHYL, "a", 0), _record(ETHYL, "b", 50), _record(BENZYL, "c", None)]
    counts, examples = summarize(rows)
    assert counts["pairs"] == 1 and not counts["pairs_measured"]
    x, y = examples[0]["members"]
    assert _contrast(x, y)["evidence"] == "conflicting_repeats"
    assert _contrast({"y": 0}, {"y": 5})["evidence"] == "includes_reported_zero"
    assert _contrast({"y": None}, {"y": 5})["delta"] is None


def test_observed_square_only() -> None:
    rows = [_cell("a", "m", 80), _cell("b", "m", 5), _cell("a", "n", 0), _cell("b", "n", 40)]
    assert compare(rows, "aryl", "amine", "recipe")["counts"]["reversals"] == 1
    assert not compare(rows[:3], "aryl", "amine", "recipe")["counts"]["squares"]
    rows[-1] = _cell("b", "n", 40, "other")
    assert not compare(rows, "aryl", "amine", "recipe")["counts"]["squares"]


def test_mask_removes_self_and_ignores_holes() -> None:
    x, y, a, b = "Br[c:1]1ccccc1", "Br[c:1]1cccnc1", "C[NH2:1]", "CC[NH2:1]"
    rows = [_cell(x, a, 80), _cell(x, b, 0), _cell(y, a, 10)]
    (result,) = leave_one_out(rows)
    assert not result["supported"] and result["y"] == 80
    assert leave_one_out([_cell(x, a, 0), _cell(x, b, 80), _cell(y, a, 70)])[0]["supported"]


def test_graph_change_has_orientation_and_preserves_site() -> None:
    before, after = "CSc1cc[c:1](Br)cn1", "CSc1nc[c:1](Br)cn1"
    assert find_matches({before: {}, after: {}}) == [
        (before, after, "aromatic CH to N, distance 2")
    ]
    assert not find_matches({"C[CH2:1]Br": {}, "Br[CH2:1]c1ccccc1": {}})


def test_no_publication_or_partner_leakage() -> None:
    base = dict(
        original="a",
        changed="b",
        side="catalog",
        delta=10,
        ref="r",
        partner="CCC[OH:1]",
        recipe="k",
        edits=TOKENS,
    )
    data = [
        base,
        dict(base, ref="r2"),
        dict(base, partner="C[OH:1]"),
        dict(base, ref="r3", partner="CC[OH:1]", delta=-22),
    ]
    assert next(r for r in hold_out(data) if r["index"] == 0)["estimate"] == -22


def test_folds_do_not_leak() -> None:
    groups = np.array(list("aabbccddeeffgg"))
    for train, test in splits(groups):
        assert not set(groups[train]).intersection(groups[test])


def test_lookup_unknown_and_fixed_counterexample(tmp_path: Path) -> None:
    _, series = summarize([_record(ETHYL, "a", 80), _record(BENZYL, "b", 20)])
    (tmp_path / "exact.json").write_text(json.dumps([dict(s, source="t") for s in series]))
    (tmp_path / "cells.json").write_text("[]")
    assert assess(lookup(tmp_path, "BrCC", BENZYL.smiles))["rows"][0]["delta"] == -60
    assert assess(lookup(tmp_path, "CCBr", BENZYL.smiles, "CO"))["status"] == "unknown"


def test_reversal_requires_one_context_axis_fixed() -> None:
    a = dict(
        source="x",
        recipe="r1",
        fixed="C[OH:1]",
        delta=34,
        before=dict(marked="x"),
        after=dict(marked="y"),
    )
    b = dict(a, fixed="CC[OH:1]", delta=-26)
    assert assess([a, b])["status"] == "context_reversal"
    c = dict(b, recipe="r2")
    assert assess([a, c])["status"] != "context_reversal"
    assert assess([a, dict(c, fixed=a["fixed"])])["reversal_indices"]["recipe"] == [(0, 1)]


def test_effect_needs_both_environment_groups() -> None:
    crowded = flags("Br[c:1]1c(C)cccc1")
    open_site = flags("Br[c:1]1ccc(C)cc1")
    assert "branched_neighbor" in crowded - open_site
    data = [(crowded, 0)] * 10 + [(open_site, 30)] * 10
    assert _effect(data, "branched_neighbor")["difference"] == -100
    assert _effect(data[:-1], "branched_neighbor") is None


def test_different_transformations_do_not_vote_together() -> None:
    p = dict(
        source="literature",
        side="catalog",
        change="H to F",
        edits=TOKENS,
        original="A",
        changed="B",
        delta=-20,
        partner="P",
        ref="R",
    )
    records = [p, dict(p, edits=["formed:C-N:NONE>SINGLE"], delta=30)]
    assert len(describe(records)) == 2
    assert all(r["reversals"] == 0 for r in describe(records))
