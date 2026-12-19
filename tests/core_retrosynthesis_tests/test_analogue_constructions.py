"""Bounded local analogue retrieval, symmetry and evidence guardrails."""

from collections import Counter
from types import SimpleNamespace

import pytest
from rdkit import Chem

from core_retrosynthesis import analogue_constructions as search
from core_retrosynthesis.alternative_constructions import _pool, _region
from core_retrosynthesis.intermediate_reviews import inspect_preparation_step
from tests.core_retrosynthesis_tests.test_alternative_branches import _card
from tests.core_retrosynthesis_tests.test_alternative_constructions import _example


def _candidate(**updates):
    return {
        **_card(), "reference_id": "ref", "product_similarity": 0.8,
        "new_bond_options": [[[0, 1]]], "transfer_cautions": [],
        "comparison": "different_joins",
        "transfer_context": {
            "alignments": [], "join_environment_match": True, "changes_at_join": False,
            "changes_adjacent_to_join": False, "ring_review": False, "stereo_review": False,
            "max_different_sites": 1,
        }, **updates,
    }


def test_all_placements_including_less_favorable_alignment_are_retained():
    region = _region("N1CC1C", "C1CN1", None, [[[1, 2]]])
    ctx = search._context(region, _card(), focus="N1CC1C", core="C1CN1")
    # The query has two orientations on each molecule, giving four joint alignments.
    assert len(ctx["alignments"]) == 4
    assert {tuple(row["target_bonds"][0]) for row in ctx["alignments"]} == {(0, 1), (0, 2)}
    assert {r["join_environment_match"] for r in ctx["alignments"]} == {True, False}
    assert ctx["changes_at_join"] and ctx["changes_adjacent_to_join"]
    assert not ctx["join_environment_match"]
    assert search._context(region, _card(product_smiles="C1CC1"), focus="N1CC1C", core="C1CN1") is None


def test_keep_other_examples_of_the_same_pattern_until_after_chemistry_filters():
    sources = {"fragments": {"constructions": [
        _example(), _example(observation_id="alt", reactants_smiles="NCCCl"),
    ]}}
    region = _region("N1CC1C", "C1CN1", None)
    assert len(_pool(region, sources, 3)[0]) == 1
    assert len(_pool(region, sources, 3, keep_examples=True)[0]) == 2


@pytest.mark.parametrize("reason", [
    "incomplete_draft_history", "join_environment_differs", "ring_context_differs",
])
def test_review_only_is_never_an_alternative_and_cannot_displace_a_better_example(reason):
    raw = _candidate()
    ctx = raw["transfer_context"]
    ctx["join_environment_match"] = reason != "join_environment_differs"
    ctx["ring_review"] = reason == "ring_context_differs"
    lead = search._assess(raw, "C1CN1", reason != "incomplete_draft_history")
    assert lead["review_reasons"] == [reason]
    assert "new_bond_options" not in lead and "new_bond_options" in raw
    assert lead["evidence_scope"] == "unverified_analogue"
    assert search._display([lead], "N1CC1C", 1, Counter()) == ([], [lead])
    other = search._assess(_candidate(observation_id="alternative"), "C1CN1", True)
    assert search._display([lead, other], "N1CC1C", 1, Counter()) == ([other], [])


def test_draft_intermediate_uses_only_upstream_steps_and_original_route_identity():
    target = "CCNCC"
    routes = [
        {"route_id": "a", "reactions": ["CCBr.N>>CCN", "CCN.CCCl>>CCNCC"]},
        {"route_id": "b", "reactions": ["CCN.CCBr>>CCNCC"]},
    ]
    focus, drafts, _ = search._focus(target, routes, "NCC")
    assert focus == "CCN" and drafts == [{"route_id": "a", "reactions": ["CCBr.N>>CCN"]}]
    assert search._draft_joins("NCC", drafts) == [{(0, 1)}]
    with pytest.raises(ValueError):
        search._focus(target, routes, "CCO")
    with pytest.raises(ValueError):
        search._focus(target, routes, target)


def test_source_reference_conflict_and_unavailable_publications_are_withheld(monkeypatch):
    from core_retrosynthesis import intermediate_reviews as reviews

    db = SimpleNamespace(observation=lambda oid: {"reference_id": "different", "admission_tier": "review"})
    monkeypatch.setattr(reviews, "structural_search_exclusions", lambda row: ())
    monkeypatch.setattr(reviews, "inspect_reported_observation", lambda *a, **k: SimpleNamespace(
        source_transfer_blocked=False, outcome_status="unreported", yield_pct=None,
        source_url=None, source_locator={}, procedure_text=None, reaction_smiles="NCCBr>>C1CN1",
        measurement_bases=[], warnings=[],
    ))
    gaps = inspect_preparation_step({**_candidate(), "reaction_smiles": "NCCBr>>C1CN1"}, db, {})
    assert set(gaps["gap_reasons"]) == {"source_reference_conflict", "unresolved_publication"}


def test_pivotal_target_reuse_or_record_conflicts_cannot_supply_a_lead(monkeypatch):
    db = SimpleNamespace(references=lambda refs: {})
    monkeypatch.setattr(search, "inspect_preparation_step", lambda *a: {"gap_reasons": ["source_material_conflict"]})
    excluded = Counter()
    same = _candidate(product_smiles="NC(C)C")
    assert not search._attach_sources([_candidate(), same], db, Chem.MolFromSmiles("CC(N)C"), excluded)
    assert excluded == {"source_material_conflict": 1, "target_connectivity": 1}


def test_small_focus_without_strategic_edges_does_not_open_an_index():
    args = dict(
        target_smiles="CCN", routes=[{"route_id": "a", "reactions": ["CCBr.N>>CCN"]}],
        index_path="", route_catalog="", evidence_catalog="", expected_route_catalog_sha256="", route_step_index="",
    )
    result = search.find_analogue_constructions(**args)
    assert result["queries"] == result["leads"] == result["review_only"] == []
    assert result["ranking"] == "not_performed"
    assert result["experimental_feasibility"] == "not_established"
    for extra in ({"limit": 7}, {"timeout_seconds": 0}, {"limit": False}):
        with pytest.raises(ValueError):
            search.find_analogue_constructions(**args, **extra)
