"""Alternative-site filters and source/target separation for the post-draft finder."""

import pytest

from core_retrosynthesis import alternative_branches as search
from core_retrosynthesis.alternative_constructions import _region


def _card(*, options=None, **extra):
    result = {
        "observation_id": "reaction-1", "citation": "paper A", "reactants_smiles": "NCCBr",
        "product_smiles": "C1CN1", "product_bonds": [[0, 2]],
        "target_bond_options": options or [[[0, 1]], [[0, 2]]],
        "origin_review": {
            "comparison": "different_joins", "all_core_atoms_traced": True, "scope": "single_step",
            "competing_origins": [], "ring_carbonyl_context": "same", "warnings": [],
        },
    }
    result.update(extra)
    return result


def test_any_known_placement_vetoes_even_with_other_new_placements() -> None:
    for old in (1, 2):
        region = _region("N1CC1C", "C1CN1", None, [[[0, old]]])
        assert search._select(region, [_card()], 3) == ([], {"possible_reuse_of_supplied_sites": 1})


def test_regrouping_known_joins_from_different_routes_is_not_a_new_site() -> None:
    region = _region("N1CC1C", "C1CN1", None, [[[1, 0]], [[0, 2]]])
    card = _card(options=[[[0, 1], [0, 2]]], product_bonds=[[0, 2], [1, 2]])
    assert search._select(region, [card], 3)[0] == []


def test_fragment_differences_include_all_placements_and_keep_sources_separate() -> None:
    region = _region("N1CC1C", "C1CN1", None, [[[1, 2]]])
    a, b = _card(), _card(observation_id="2", citation="other paper")
    choices, skipped = search._select(region, [a, b], 2)
    assert skipped == {"overlapping_new_pattern": 1}
    chosen, = choices
    assert chosen["citation"] == "paper A" and "other paper" not in str(chosen)
    assert chosen["new_bond_options"] == [[[0, 1]], [[0, 2]]]
    context = chosen["transfer_context"]
    assert context["changes_at_join"] and context["max_different_sites"] == 1
    assert {r["differences"][0]["target_atom"] for r in context["alignments"]} == {2}
    assert {r["differences"][0]["at_join"] for r in context["alignments"]} == {True, False}
    assert "transfer_context" not in a


def test_novel_subset_and_full_observed_set_are_both_available() -> None:
    region = _region("N1CC1C", "C1CN1", None, [[[1, 0]]])
    card = _card(options=[[[0, 1], [0, 2]]], product_bonds=[[0, 2], [1, 2]])
    result, = search._select(region, [card], 3)[0]
    assert result["new_bond_options"] == [[[0, 2]]]
    assert result["target_bond_options"] == card["target_bond_options"]


@pytest.mark.parametrize("problem", [
    {"comparison": "unresolved"}, {"comparison": "same_route_joins"},
    {"all_core_atoms_traced": False}, {"competing_origins": [{"product_atom": 2}]},
])
def test_unresolved_origins_are_not_promoted(problem) -> None:
    region = _region("N1CC1C", "C1CN1", None, [[[1, 2]]])
    card = _card()
    card["origin_review"].update(problem)
    assert search._select(region, [card], 3) == ([], {"unresolved_or_overlapping_origins": 1})


def test_rejected_missing_citation_and_incomplete_context() -> None:
    region = _region("N1CC1C", "C1CN1", None, [[[1, 2]]])
    cards = [_card(citation=None), _card(admission_tier="rejected"), _card(product_smiles="C1CC1")]
    assert search._select(region, cards, 2) == (
        [], {"rejected_or_uncited": 2, "incomplete_alignment": 1},
    )


def test_stereo_reorders_and_alignment_limits(monkeypatch) -> None:
    region = _region("N1[C@H](C)C1", "C1CN1", None, [[[1, 3]]])
    card = _card(options=[[[0, 1]], [[0, 3]]])
    rows = search._select(region, [card], 2)[0]
    assert rows[0]["transfer_context"]["stereo_review"] is True
    monkeypatch.setattr(search, "_MAX_COMPARISONS", 1)
    assert not search._select(region, [card], 2)[0]


def test_empty_history_and_invalid_controls_fail_before_loading() -> None:
    kwargs = dict(target_smiles="N1CC1C", core_smiles="C1CN1", known_route_joins=[],
                  index_path="", route_step_index="", evidence_catalog="", route_catalog="",
                  expected_route_catalog_sha256="")
    for values in ({}, {"limit": False}, {"timeout_seconds": 200}, {"known_route_joins": [[[1, 3]]]}):
        with pytest.raises(ValueError):
            search.find_alternative_branches(**(kwargs | values))


def test_acyclic_core_split_requires_two_substantial_fragments() -> None:
    region = _region("NCCCCCCO", "CCCCCC", None, [[[1, 2]]])
    major = _card(options=[[[3, 4]]], product_smiles="ClCCCCCCF", product_bonds=[[3, 4]])
    minor = _card(options=[[[2, 3]], [[4, 5]]], product_smiles="ClCCCCCCF", product_bonds=[[2, 3]])
    cards, excluded = search._select(region, [minor, major], 3)
    assert excluded == {"peripheral_only": 1}
    assert cards[0]["new_bond_options"] == [[[3, 4]]]


def test_equivalent_known_site_vetoes_even_a_single_reported_alignment() -> None:
    region = _region("CC1CC1", "C1CC1", None, [[[1, 2]]])
    assert search._select(region, [_card(options=[[[1, 3]]])], 1) == (
        [], {"possible_reuse_of_supplied_sites": 1},
    )


def test_appended_methyl_group_cannot_make_a_known_ring_closure_new() -> None:
    region = _region("CN1CCC1", "CN1CCC1", None, [[[1, 2]]])
    card = _card(options=[[[0, 1], [1, 2]]])
    assert search._select(region, [card], 1) == ([], {"peripheral_only": 1})


def test_peripheral_paper_is_a_locator_even_if_the_join_was_already_known() -> None:
    region = _region("CN1CCC1", "CN1CCC1", None, [[[0, 1]]])
    hit = _card(options=[[[0, 1]]], reactants_smiles="CI.N1CCC1",
                product_smiles="CN1CCC1", product_bonds=[[0, 1]])
    cards = [hit, dict(hit, observation_id="copy"), dict(hit, citation=""),
             dict(hit, citation="excluded", admission_tier="rejected"),
             _card(options=[[[1, 2]]], citation="ring")]
    data = search._document_leads(region, cards, [], 3)
    assert len(data) == 1 and data[0]["observation_id"] == hit["observation_id"]
    assert data[0]["scope"] == "peripheral_step_only" and "new_bond_options" not in data[0]
    assert not search._document_leads(region, cards, [hit], 3)


def test_deadline_preserves_exact_partial_branch_without_diversity_credit(monkeypatch) -> None:
    clock = iter([1.0, 3.0, 3.0])
    monkeypatch.setattr(search, "monotonic", lambda: next(clock))
    branch = {"product_smiles": "CO", "route_id": "route1"}
    monkeypatch.setattr(search, "find_intermediate_branches", lambda **kw: {
        "branches": [branch], "search_status": "partial", "warnings": ["coverage limited"],
    })
    result = search.find_alternative_branches(
        target_smiles="N1CC1C", core_smiles="C1CN1", known_route_joins=[[[1, 2]]],
        index_path="", route_step_index="", evidence_catalog="", route_catalog="",
        expected_route_catalog_sha256="", intermediates=["CO"], timeout_seconds=1,
    )
    assert result["branches"] == [branch] and not result["alternatives"]
    assert result["search_status"] == "partial" and "deadline" in result["stop_reason"]
    assert "coverage limited" in result["warnings"]
