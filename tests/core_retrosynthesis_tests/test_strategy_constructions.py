"""Scaffold exploration retains the baseline and groups verified target cuts."""

from dataclasses import replace

import pytest

from core_retrosynthesis import strategy_search
from core_retrosynthesis.chemistry import canonical_smiles
from core_retrosynthesis.generic_models import GenericSearchDiagnostics
from core_retrosynthesis.strategy_constructions import ConstructionSelector
from reactive_taxonomy.strategic_complexity import assess_retrosynthetic_complexity_reduction
from tests.core_retrosynthesis_tests.test_strategy_search import _candidate


PRODUCT = "[CH3:1][CH2:2][CH2:3][NH:4][CH2:5][CH2:6][CH2:7][CH3:8]"
FIRST = "[CH3:1][CH2:2][CH2:3]Br.[NH2:4][CH2:5][CH2:6][CH2:7][CH3:8]"
SECOND = "[CH3:1][CH2:2][CH2:3][NH2:4].Br[CH2:5][CH2:6][CH2:7][CH3:8]"


def _mapped(left, product=PRODUCT, operator="A"):
    reaction = f"{left}>>{product}"
    trace = assess_retrosynthetic_complexity_reduction(reaction)
    return replace(
        _candidate(canonical_smiles(left), 0.9, operator=operator),
        target_smiles=canonical_smiles(product),
        condition_query_reaction_smiles=reaction,
        strategic_class=trace.strategic_class,
        strategic_complexity=trace,
        strategic_candidate=trace.is_strategic,
    )


def _search(monkeypatch, levels, k=2, **options):
    def search(*args, **kwargs):
        values = levels.get(kwargs["levels"][0], ())
        return values, GenericSearchDiagnostics(validation_attempt_count=len(values))

    monkeypatch.setattr(strategy_search, "disconnect_generic_target_detailed", search)
    return strategy_search.disconnect_strategies_detailed(
        levels["L2"][0].target_smiles, object(), top_k_strategies=k,
        diversify=False, **options,
    )


def test_filled_top_k_with_one_construction_widens_before_repeating(monkeypatch):
    first = _mapped(FIRST)
    variant = _mapped(FIRST.replace("Br", "Cl"), operator="B")
    other = _mapped(SECOND, operator="C")
    levels = {"L2": (first, variant), "L1": (other,)}
    baseline = _search(monkeypatch, levels)
    assert baseline.diagnostics.levels_attempted == ("L2",)
    assert "construction_diversity" not in baseline.search_diagnostics()
    result = _search(monkeypatch, levels, diverse_constructions=True)
    assert result.diagnostics.levels_attempted == ("L2", "L1")
    assert result.strategies[0] == baseline.strategies[0]
    assert result.strategies[1].representative == other
    assert result.displaced_baseline == (baseline.strategies[1],)
    assert result.to_dict()["displaced_baseline"][0]["strategy_rank"] == 2
    assert "displaced_baseline" not in baseline.to_dict()
    diversity = result.search_diagnostics()["construction_diversity"]
    assert diversity["distinct_construction_count"] == diversity["construction_goal"] == 2
    first, second = diversity["selections"]
    assert first["same_construction_strategy_count"] == 2
    assert first["bond_ids"] != second["bond_ids"]
    assert first["target_atom_pairs"] != second["target_atom_pairs"]
    assert first["bond_ids"][0].startswith("TARGETBOND1:")
    assert diversity["stop_reason"] == "slots_filled"


def test_symmetric_cuts_and_cross_tier_duplicates_share_one_group(monkeypatch):
    product = PRODUCT.replace("[CH2:7]", "")
    first = _mapped(FIRST.replace("[CH2:7]", ""), product)
    equivalent = _mapped(SECOND.replace("[CH2:7]", ""), product, operator="B")
    result = _search(monkeypatch, {"L2": (first, equivalent), "L1": (first,)},
                     diverse_constructions=True, include_l0=False)
    assert result.diagnostics.levels_attempted == ("L2", "L1")
    diversity = result.search_diagnostics()["construction_diversity"]
    assert diversity["distinct_construction_count"] == 1
    assert diversity["stop_reason"] == "bounded_search_exhausted"
    assert all(r["same_construction_strategy_count"] == 2 for r in diversity["selections"])


def test_widening_cannot_replace_the_baseline_representative(monkeypatch):
    first = _mapped(FIRST)
    variant = replace(_mapped(FIRST.replace("Br", "Cl")), score=1.0, abstraction_level="L1")
    levels = {
        "L2": (first, _mapped(FIRST.replace("Br", "I"), operator="B")),
        "L1": (variant, _mapped(SECOND, operator="C")),
    }
    original = _search(monkeypatch, levels)
    widened = _search(monkeypatch, levels, diverse_constructions=True)
    assert widened.strategies[0].representative == original.strategies[0].representative
    assert widened.strategies[0].alternate_realizations == (variant,)
    assert widened.strategies[1].operator_id == "C"


def test_changed_representative_cannot_inherit_prior_mapped_support():
    selector = ConstructionSelector()
    original = _mapped(FIRST)
    for candidate, expected in ((original, 1), (replace(original, condition_query_reaction_smiles=""), 0)):
        grouped = strategy_search.group_strategy_candidates((candidate,))
        _, review = selector.select(grouped, grouped, 2)
        assert review.distinct_count == expected


def test_ring_closure_counts_and_carbonyl_reduction_does_not(monkeypatch):
    closure = _mapped("Br[CH2:1][CH2:2][CH2:3][CH2:4][CH2:5][NH2:6]",
                      "[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][NH:6]1")
    reduction = _mapped("[CH3:1][CH:2]=[O:3]", "[CH3:1][CH2:2][OH:3]")
    for candidate, status, count in ((closure, "verified", 1), (reduction, "non_core", 0)):
        result = _search(monkeypatch, {"L2": (candidate,)}, diverse_constructions=True)
        diversity = result.search_diagnostics()["construction_diversity"]
        assert diversity["distinct_construction_count"] == count
        assert diversity["selections"][0]["status"] == status
        assert diversity["construction_goal"] == count + 1


@pytest.mark.parametrize("failure", ["side_conflict", "ambiguous_mapping", "rejected"])
def test_uncertain_or_incompatible_mapping_cannot_claim_a_construction(monkeypatch, failure):
    candidate = _mapped(FIRST)
    if failure == "side_conflict":
        candidate = replace(candidate, precursor_smiles="CC")
    elif failure == "ambiguous_mapping":
        candidate = replace(candidate, condition_query_reaction_smiles=
                            candidate.condition_query_reaction_smiles.replace("[CH2:3]Br", "[CH2:2]Br"))
    else:
        candidate = replace(candidate, reaction_compatibility_disposition="reject")
    result = _search(monkeypatch, {"L2": (candidate,)}, diverse_constructions=True)
    diversity = result.search_diagnostics()["construction_diversity"]
    assert diversity["distinct_construction_count"] == 0
    assert diversity["selections"][0]["status"] in {"unresolved", "compatibility_rejected"}
