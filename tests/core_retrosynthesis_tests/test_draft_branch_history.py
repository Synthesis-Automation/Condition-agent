"""Derive post-draft branch exclusions from complete proposed forward sequences."""

from copy import deepcopy

import pytest

from condition_recommender.route_distinctions import compare_route_constructions
from core_retrosynthesis import alternative_branches as search
from core_retrosynthesis.alternative_constructions import _pool
from core_retrosynthesis.draft_history import project_draft_history


_SEARCH = dict(
    target_smiles="N1CC1C", core_smiles="C1CN1", index_path="", route_step_index="",
    route_catalog="", evidence_catalog="", expected_route_catalog_sha256="",
)
_CC = {"route_id": "close-cc", "reactions": ["BrCNCC>>N1CC1C"]}
_NC = {"route_id": "close-nc", "reactions": ["NCC(C)Br>>N1CC1C"]}


@pytest.fixture
def route_index(monkeypatch):
    """Provide one mapped source step. Exercise the real alignment and evidence filters."""
    source = {
        "observation_id": "obs-a", "citation": "paper-a", "product_smiles": "C1CN1",
        "reactants_smiles": "NCCBr", "product_bonds": [[0, 2]],
        "target_bond_options": [[[0, 1]], [[0, 2]]],
        "_mapped_reaction": "[NH2:3][CH2:2][CH2:1][Br:4]>>[CH2:1]1[CH2:2][NH:3]1",
        "route_context": {"route_id": "source-route"},
    }

    def retrieve(region, *, limit, **kwargs):
        cards, exclusions = _pool(region, {"routes": {"constructions": [source]}}, limit)
        return {
            "search_status": "complete", "warnings": [], "constructions": cards,
            "sources": {"routes": {"returned_count": 1}}, "excluded": exclusions,
        }

    monkeypatch.setattr(search, "_search_region", retrieve)
    monkeypatch.setattr(search, "find_intermediate_branches", lambda **kwargs: {
        "search_status": "complete", "warnings": [], "branches": [],
    })


def _history(target, core, reactions):
    region = search._region(target, core, None)
    projected, history = project_draft_history(
        region, [{"route_id": "a", "reactions": reactions}], search._peripheral_edges(region),
    )
    return projected, history["routes"][0]


def test_repeated_drafts_retain_coverage_but_only_one_site_exclusion(route_index):
    routes = [dict(_CC, route_id=f"R{i}", evidence=[{"source_only": True}]) for i in range(5)]
    before = deepcopy(routes)
    result = search.find_alternative_branches(**_SEARCH, routes=routes)
    assert routes == before
    assert result["known_route_joins"] == [[[1, 2]]]
    history = result["draft_history"]
    assert history["comparison_complete_in_model"]
    assert [r["route_id"] for r in history["routes"]] == [r["route_id"] for r in routes]
    step = history["routes"][0]["steps"][0]
    assert step["joins"][0]["basis"] == "graph_hypothesis"
    assert step["joins"][0]["target_bonds"] == [[1, 2]]
    assert "SKELETON_HYPOTHESIS_ONLY" in step["warnings"]
    assert not result["review_only"] and result["returned_count"] == 1
    lead, = result["alternatives"]
    assert lead["citation"] == "paper-a" and lead["observation_id"] == "obs-a"
    assert lead["route_context"] == {"route_id": "source-route"}
    assert lead["new_bond_options"] == [[[0, 1]], [[0, 2]]]
    manual = search.find_alternative_branches(**_SEARCH, known_route_joins=[[[1, 2]]])
    assert manual["alternatives"] == [lead]


def test_any_draft_can_veto_one_of_multiple_placements(route_index):
    for routes in ([_CC, _NC], [_NC, _CC]):
        result = search.find_alternative_branches(**_SEARCH, routes=routes)
        assert not result["alternatives"] and not result["review_only"]
        assert result["excluded"] == {"possible_reuse_of_supplied_sites": 1}
        assert result["known_route_joins"] == [[[0, 2]], [[1, 2]]]


@pytest.mark.parametrize("route,warning", [
    ({"route_id": "unlinked", "reactions": ["CCBr.N>>CCN", *_CC["reactions"]]}, "INVALID_DRAFT"),
    ({"route_id": "wrong target", "reactions": ["CCBr.N>>CCN"]}, "TARGET_MISMATCH"),
    ({"route_id": "prebuilt", "reactions": ["N1CC1.CI>>N1CC1C"]}, "NO_STRATEGIC_CORE_JOIN"),
    ({"route_id": "missing", "reactions": ["CC>>BrCNCC", *_CC["reactions"]]}, "CARBON_SOURCE_GAP"),
])
def test_one_missing_history_blocks_novelty_but_keeps_leads(route_index, route, warning):
    result = search.find_alternative_branches(**_SEARCH, routes=[_CC, route])
    assert not result["alternatives"] and result["returned_count"] == 0
    assert not result["draft_history"]["comparison_complete_in_model"]
    assert warning in result["draft_history"]["routes"][1]["warnings"]
    assert result["review_only_count"] == 1
    candidate, = result["review_only"]
    assert candidate["comparison"] == "indeterminate"
    assert "new_bond_options" not in candidate
    assert candidate["possible_new_bond_options"] == [[[0, 1]], [[0, 2]]]
    assert candidate["observation_id"] == "obs-a"


def test_no_resolved_join_in_any_route_can_only_supply_review_leads(route_index):
    result = search.find_alternative_branches(**_SEARCH, routes=[
        {"route_id": "prebuilt", "reactions": ["N1CC1.CI>>N1CC1C"]},
    ])
    assert not result["known_route_joins"] and not result["alternatives"]
    assert result["review_only"][0]["origin_review"]["comparison"] == "no_history"


def test_supplied_maps_restore_input_atom_order_without_losing_source_indices():
    reactions = ["[Br:1][CH2:2][NH:3][CH2:4][CH3:5]>>[NH:3]1[CH2:2][CH:4]1[CH3:5]"]
    _, a = _history("N1CC1C", "C1CN1", reactions)
    _, b = _history("CC1CN1", "C1CN1", reactions)
    _, c = _history("C1NC1C", "C1CN1", reactions)
    assert a["status"] == "complete" and a["comparison_complete_in_model"]
    assert c["core_joins"] == [[[0, 2]]]
    join = c["steps"][0]["joins"][0]
    assert join["basis"] == "supplied_mapping" and join["target_bonds"] == [[0, 2]]
    canonical = compare_route_constructions("C1NC1C", [dict(_CC, reactions=reactions), _NC])
    check = canonical["routes"][0]["checks"][0]
    assert b["core_joins"] == [check["target_bonds"]]
    assert join["product_bonds"] == check["product_bonds"]


def test_upstream_bond_is_retained_and_peripheral_only_coverage_is_unknown():
    region, draft = _history("OCCCCCCN", "NCCCCCCO", [
        "NCCBr.CCBr>>NCCCCBr", "NCCCCBr.CCO>>NCCCCCCO",
    ])
    assert draft["comparison_complete_in_model"]
    assert region.known_routes == (((2, 3), (4, 5)),)
    assert draft["steps"][0]["joins"][0]["target_bonds"] == [[4, 5]]
    _, peripheral = _history("COCCC", "CCOC", ["CO.CCCBr>>COCCC"])
    assert peripheral["core_joins"] == [[[1, 2]]] and not peripheral["comparison_complete_in_model"]


def test_repeat_occurrences_are_kept_separate():
    region, draft = _history("OCCCCCCCCCCN", "CCCCCC", [
        "NCCBr.CCCCCCBr>>NCCCCCCCCBr", "NCCCCCCCCBr.CCO>>NCCCCCCCCCCO",
    ])
    assert region.known_routes == (((2, 3),), ((8, 9),))
    assert "NO_STRATEGIC_CORE_JOIN" in draft["warnings"]


def test_ambiguous_origins_cannot_be_chosen_for_a_new_cut():
    region, draft = _history("OCCCCCCN", "NCCCCCCO", [
        "NCCCBr.CC(O)Br>>NCCCCC(O)Br", "NCCCCC(O)Br.CI>>NCCCCCCO",
    ])
    assert not region.known_routes and not draft["comparison_complete_in_model"]
    assert draft["unresolved_steps"] == [1, 2]
    assert "AMBIGUOUS_FORMATION_SITES" in draft["steps"][1]["warnings"]


@pytest.mark.parametrize("args", [
    {"routes": []}, {"routes": [_NC] * 6}, {"routes": [_NC, _NC]},
    {"routes": [dict(_CC, reactions=[])]}, {"routes": [dict(_CC, reactions=["a"] * 21)]},
    {"routes": [dict(_NC, id="a")]}, {"routes": [_NC], "known_route_joins": [[[1, 2]]]},
    {"routes": [_CC], "target_smiles": "N1CC1C|&1:2|"},
])
def test_mixed_or_malformed_history_rejected_before_loading(args):
    with pytest.raises(ValueError):
        search.find_alternative_branches(**(_SEARCH | args))
