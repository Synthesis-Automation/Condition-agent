"""Reproducible selection on an already admissible single-axis pool."""

import json

import pytest

from condition_recommender import hte_selection as hte
from condition_recommender.hte_selection import (
    PanelCandidate,
    select_alternatives,
    validate_budget,
)
from condition_registry.similarity import morgan_tanimoto


def test_cycle_tracks_distance_to_all_prior_picks_including_reference():
    pool = (
        PanelCandidate("near", "CCCO"),
        PanelCandidate("supported", "c1ccccc1", 7, 12),
        PanelCandidate("related", "c1ccncc1", 6, 40, 100),
        PanelCandidate("diverse", "O"),
        PanelCandidate("second", "CCCC"),
    )
    picks = select_alternatives("CCO", pool, budget=6)
    assert [(p.substance_id, p.strategy) for p in picks] == [
        ("near", "close"),
        ("supported", "matched"),
        ("diverse", "diverse"),
        ("second", "close"),
        ("related", "matched"),
    ]
    graphs = {c.substance_id: c.smiles for c in pool}
    previous = ["CCO"]
    for pick in picks:
        graph = graphs[pick.substance_id]
        assert pick.structure == morgan_tanimoto(previous[0], graph)
        assert pick.min_distance == min(1 - morgan_tanimoto(s, graph) for s in previous)
        previous.append(graph)
    assert select_alternatives("CCO", tuple(reversed(pool)), budget=4) == picks[:3]
    assert select_alternatives("CCO", pool, budget=1) == ()


def test_close_threshold_support_floor_and_strategy_skipping():
    pool = (PanelCandidate("weak", "CC(=O)O", 2, 10), PanelCandidate("other", "O"))
    assert 0 < morgan_tanimoto("CCO", pool[0].smiles) < 0.2
    a, b = select_alternatives("CCO", pool, budget=96)
    assert (a.substance_id, a.strategy, b.strategy) == ("other", "diverse", "diverse")
    (pick,) = select_alternatives("CCO", pool, budget=2, minimum_experiments=2)
    assert (pick.substance_id, pick.strategy) == ("weak", "matched")


def test_matched_support_precedes_supply_then_stable_id():
    pool = (
        PanelCandidate("a", "O", 3, 5),
        PanelCandidate("b", "O=C=O", 3, 5),
        PanelCandidate("c", "c1ccccc1", 3, 4, 99),
        PanelCandidate("d", "c1ccncc1", 2, 20, 99),
    )
    (pick,) = select_alternatives("CCO", tuple(reversed(pool)), budget=2)
    assert (pick.substance_id, pick.strategy) == ("a", "matched")
    (pick,) = select_alternatives(
        "CCO", (*pool, PanelCandidate("z", "F", 3, 5, 1)), budget=2
    )
    assert pick.substance_id == "z"


def test_performance_exhausts_supported_gains_then_usage_then_nearest():
    pool = (
        PanelCandidate("weak", "CCCO", 2, 20, 2, 99, 55),
        PanelCandidate("higher", "C", 3, 5, 0, 5, 8),
        PanelCandidate("more_support", "O", 4, 5, 0, 5, 4),
        PanelCandidate("less_support", "CCl", 3, 5, 2, 7, 4),
        PanelCandidate("negative", "Cl", 7, 12, 1, 21, -19),
        PanelCandidate("zero", "CC(C)O", 3, 10, 0, 18, 0),
        PanelCandidate("unpaired", "N", candidate_wells=23),
        PanelCandidate("near", "CCCCO"),
        PanelCandidate("far", "c1ccccc1"),
    )
    picks = select_alternatives("CCO", pool, budget=96, objective="performance")
    assert [(p.substance_id, p.strategy) for p in picks] == [
        ("higher", "higher_area"),
        ("more_support", "higher_area"),
        ("less_support", "higher_area"),
        ("weak", "frequent"),
        ("unpaired", "frequent"),
        ("negative", "frequent"),
        ("zero", "frequent"),
        ("near", "nearest"),
        ("far", "nearest"),
    ]
    assert (
        select_alternatives("CCO", pool[::-1], budget=3, objective="performance")
        == picks[:2]
    )
    assert (
        select_alternatives(
            "CCO", pool, budget=2, objective="performance", minimum_experiments=2
        )[0].substance_id
        == "weak"
    )


def test_exploration_maximizes_distance_even_when_support_favors_neighbors():
    pool = (
        PanelCandidate("near", "CCCO", 10, 31, 2, 90, 50),
        PanelCandidate("aromatic", "c1ccccc1", supply_rank=1),
        PanelCandidate("similar", "c1ccncc1"),
        PanelCandidate("ionic", "[K+].[Cl-]"),
    )
    picks = select_alternatives("CCO", pool, budget=4, objective="exploration")
    assert all(p.strategy == "diverse" for p in picks)
    assert [p.substance_id for p in picks[:2]] == ["aromatic", "ionic"]
    remaining = {c.substance_id: c.smiles for c in pool}
    previous = ["CCO"]
    for pick in picks:
        assert pick.min_distance == max(
            min(1 - morgan_tanimoto(s, g) for s in previous) for g in remaining.values()
        )
        previous.append(remaining.pop(pick.substance_id))
    assert select_alternatives("CCO", pool, budget=4) == select_alternatives(
        "CCO", pool, budget=4, objective="balanced"
    )


@pytest.mark.parametrize("objective", ["", "close", "Performance", False, None, []])
def test_invalid_objective_fails_even_for_an_empty_pool(objective):
    with pytest.raises(ValueError, match="objective"):
        select_alternatives("CCO", (), budget=1, objective=objective)


@pytest.mark.parametrize("delta", [float("nan"), -101, float("inf"), True, "4"])
def test_invalid_historical_delta_rejected(delta):
    with pytest.raises(ValueError, match="LC area"):
        PanelCandidate("candidate", "CCO", 3, 3, 0, 3, delta)


def test_unsubstantiated_or_invalid_evidence_rejected():
    with pytest.raises(ValueError, match="LC area"):
        PanelCandidate("candidate", "CCO", plate_median_delta=10)
    with pytest.raises(ValueError, match="LC area"):
        PanelCandidate("candidate", "CCO", 3, 5, 0, 4, 10)
    with pytest.raises(ValueError, match="support"):
        PanelCandidate("candidate", "CCO", candidate_wells=True)


@pytest.mark.parametrize(
    "left,right",
    [
        ("CCCCCCC", "CCCCCCCC"),
        ("O.[K+].[Cl-]", "O.O.[K+].[Cl-]"),
        ("CCN", "NCC"),
    ],
)
@pytest.mark.parametrize("objective", hte.OBJECTIVES)
def test_fingerprint_collisions_and_unknowns_never_fill_spare_slots(
    left, right, objective
):
    assert morgan_tanimoto(left, right) == 1
    pool = (
        PanelCandidate("first", left),
        PanelCandidate("preferred", right, supply_rank=1),
        PanelCandidate("invalid", "bad smiles", 20, 100),
        PanelCandidate("reference", "OCC"),
        PanelCandidate("ion", "[K+]"),
    )
    (pick,) = select_alternatives("CCO", pool, budget=96, objective=objective)
    assert pick.substance_id == "preferred"
    assert select_alternatives(left, pool[:2], budget=3, objective=objective) == ()


def test_selected_graph_uses_chirality():
    (pick,) = select_alternatives(
        "N[C@](C)(F)Cl", (PanelCandidate("mirror", "N[C@@](C)(F)Cl"),), budget=2
    )
    assert 0 < pick.structure < 1 and pick.strategy == "close"


def test_bad_identity_or_unscorable_reference_fails_closed():
    with pytest.raises(ValueError, match="distinct"):
        select_alternatives(
            "CCO", (PanelCandidate("a", "CCN"), PanelCandidate("a", "O")), budget=2
        )
    with pytest.raises(ValueError, match="reference"):
        select_alternatives("invalid", (), budget=2)
    with pytest.raises(ValueError, match="support"):
        PanelCandidate("a", "CCO", experiments=-1)


@pytest.mark.parametrize(
    "budget,minimum", [(0, 3), (97, 3), (True, 3), (3.0, 3), (2, 0), (2, True)]
)
def test_invalid_budgets_and_support_counts(budget, minimum):
    with pytest.raises(ValueError):
        validate_budget(budget, minimum)


def test_invalid_definition_fails_closed(tmp_path):
    data = json.loads(hte._PATH.read_text("utf-8"))
    modes = data["objectives"]
    path = tmp_path / "panel.json"
    for invalid in (
        {"objectives": {**modes, "balanced": ["close", "close", "matched"]}},
        {
            "objectives": {
                **modes,
                "performance": ["frequent", "higher_area", "nearest"],
            }
        },
        {"objectives": {**modes, "exploration": []}},
        {"objectives": {**modes, "invalid": ["close"]}},
        {"objectives": None},
        {"minimum_close": -0.5},
        {"maximum_budget": 0},
        {"minimum_experiments": True},
        {"schema_version": "other"},
        {"definition_version": "other"},
        {"extra": "ignored"},
    ):
        path.write_text(json.dumps({**data, **invalid}), "utf-8")
        with pytest.raises(ValueError, match="definition"):
            hte._load_rules(path)
