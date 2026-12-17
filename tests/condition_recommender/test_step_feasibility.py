"""Positive-only promotion, stereo-aware analogue transfer and bounded retrieval."""

import json

import pytest

from condition_recommender import step_feasibility
from tests.condition_recommender.test_step_plausibility import Source, evaluate

REMOTE = "C[C@H](O)CCc1ccc(I)cc1.N#C[Cu]>>C[C@H](O)CCc1ccc(C#N)cc1"
HOMOLOGUE = REMOTE.replace("C[C@H]", "CC[C@H]")


@pytest.mark.parametrize(("value", "status", "outcome", "promote"), [
    (None, "missing", "unreported", False),
    (40, "invalid", "unusable", False),
    (None, "reported_trace", "adverse_only", False),
    (0, "usable", "adverse_only", False),
    (1, "usable", "positive", True),
    (90, "usable", "positive", True),
])
def test_outcome_is_independent_of_structural_rank(tmp_path, value, status, outcome, promote):
    result = evaluate(tmp_path, [Source("A", value, status=status)]).enhanced
    assert result.evidence_rank == 3 and result.transferability == "exact"
    assert result.experimental_outcome == outcome
    assert result.promotion == ("recommended" if promote else "neutral")
    assert result.low_positive_count == int(value == 1)


@pytest.mark.parametrize("blank", ["", "  "])
def test_anonymous_measurement_and_unmeasured_citation_cannot_combine(tmp_path, blank):
    result = evaluate(tmp_path, [Source(blank, 75), Source("A", None, status="missing")])
    assert result.evidence_rank == 3
    view = result.enhanced
    assert view.experimental_outcome == "unattributed"
    assert view.positive_source_group_count == view.positive_observation_count == 0
    assert view.positive_match is None and view.promotion == "neutral"


@pytest.mark.parametrize("source", [REMOTE + " |&1:1|", REMOTE.replace(">>", " |&1:1|>>")])
def test_whole_reaction_key_does_not_override_unresolved_source_stereo(tmp_path, source):
    view = evaluate(tmp_path, [Source("A", 70, reaction=source)], query=REMOTE).enhanced
    assert view.matches[0].precedent.level == "whole_reaction"
    assert view.matches[0].transfer_reason == "source_stereo_unverified"
    assert view.promotion == "neutral" and view.positive_match is None


def test_relative_query_stereo_survives_multiple_reactants(tmp_path):
    query = REMOTE.replace(">>", " |&1:1|>>")
    view = evaluate(tmp_path, [Source("A", 70, reaction=REMOTE)], query=query).enhanced
    assert view.stereo.status == "unresolved"
    assert view.promotion == "neutral" and view.positive_match is None


def test_spectator_does_not_hide_opposite_product_stereo(tmp_path):
    source = REMOTE.replace("[C@H]", "[C@@H]").replace(">>", ".O>>")
    view = evaluate(tmp_path, [Source("A", 70, reaction=source)], query=REMOTE).enhanced
    assert view.matches[0].transfer_reason == "different_stereoisomer"
    assert view.promotion == "neutral"


def test_recovery_after_expansion_retains_mapping_provenance(tmp_path):
    from tests.condition_recommender.test_exact_reaction_mapping import MAPPED, QUERY

    sources = [Source(ref, 70, reaction=MAPPED) for ref in ("A", "B")]
    step = evaluate(tmp_path, sources, query=QUERY, candidate_limit=1, expansion_limit=2, match_limit=1)
    assert step.mapping_recovery.status == "truncated"
    assert step.enhanced.mapping_recovery.status == "recovered"
    assert {s.reference_id for s in step.enhanced.mapping_recovery.sources} == {"A", "B"}
    assert "QUERY_ATOM_MAPPING_FROM_EXACT_SOURCE_REACTION" in step.enhanced.reasons


def test_repeated_sources_cannot_mask_counterexample_outside_display(tmp_path):
    sources = [
        Source("A", 70, observation="one"), Source("copy", 70, observation="one"),
        Source("B", 75, recipe="B"), Source("C", 85, recipe="C"), Source("D", 0, recipe="D"),
    ]
    view = evaluate(tmp_path, sources, match_limit=1).enhanced
    assert view.evidence_rank == 4 and view.positive_source_group_count == 3
    assert view.distinct_positive_reaction_count == 1
    assert view.experimental_outcome == "mixed" and view.promotion == "neutral"
    assert len(view.matches) == 1 and view.positive_match == view.matches[0]
    assert view.adverse_match.precedent.reference_id == "D"


def test_remote_retained_homologue_can_support_a_measured_product(tmp_path):
    result = evaluate(tmp_path, [Source("A", 67, reaction=HOMOLOGUE)], query=REMOTE)
    assert result.evidence_rank == 2  # v2.2 stays frozen
    view = result.enhanced
    assert view.stereo.status == "remote_retained"
    assert view.positive_match.source_stereo == "remote_retained"
    assert view.transferability == "analogue"
    assert view.evidence_rank == 3 and view.promotion == "recommended"


@pytest.mark.parametrize("change", ["opposite", "inverted_source", "inverted_query"])
def test_stereo_disagreements_never_promote_analogues(tmp_path, change):
    query = REMOTE
    source = HOMOLOGUE
    if change == "opposite":
        source = REMOTE.replace("[C@H]", "[C@@H]")
    elif change == "inverted_source":
        source = source.replace("[C@H]", "[C@@H]", 1)
    else:
        query = query.replace("[C@H]", "[C@@H]", 1)
    view = evaluate(tmp_path, [Source("A", 90, reaction=source)], query=query).enhanced
    assert view.positive_match is None and view.promotion == "neutral"
    assert view.matches[0].transfer_reason == {
        "opposite": "different_stereoisomer",
        "inverted_source": "source_stereo_unverified",
        "inverted_query": "query_stereo_unverified",
    }[change]


def test_bounded_retry_uses_wider_pool_only_for_enhanced_report(tmp_path):
    result = evaluate(tmp_path, [Source("A", None, status="missing"), Source("B", 32)],
                      candidate_limit=1, expansion_limit=2, match_limit=1)
    assert result.candidate_truncated and result.candidate_count == 1
    assert result.closest_supporting_match.outcome == "unreported"
    view = result.enhanced
    assert not view.candidate_truncated and view.search_limits == (1, 2)
    assert view.positive_match.precedent.reference_id == "B"
    assert view.positive_observation_count == 1 and view.promotion == "recommended"


def test_display_prefers_new_references_and_substrates(tmp_path):
    query = "CCCc1ccc(I)cc1.N#C[Cu]>>CCCc1ccc(C#N)cc1"
    one = query.replace("CCCc", "CCCCc")
    two = query.replace("CCCc", "CCCCCc")
    result = evaluate(tmp_path, [
        Source("A", 51, reaction=one), Source("A", 41, reaction=one, recipe="C"),
        Source("B", 42, reaction=two, recipe="B"),
    ], query=query, match_limit=2).enhanced
    assert result.distinct_positive_reaction_count == 2
    assert {m.precedent.reference_id for m in result.matches} == {"A", "B"}


def test_missing_graph_and_empty_search_are_both_neutral(tmp_path):
    for n, (query, expected) in enumerate((("CC>>CC", None), ("NC(=O)c1ccccc1>>N#Cc1ccccc1", 0))):
        folder = tmp_path / str(n)
        folder.mkdir()
        view = evaluate(folder, [Source("A", 55)], query=query).enhanced
        assert view.evidence_rank == expected and view.promotion == "neutral"
        assert view.reasons and view.positive_match is None


@pytest.mark.parametrize("options", [
    {"expansion_limit": 0}, {"expansion_limit": 513}, {"expansion_limit": True},
    {"candidate_limit": 3, "expansion_limit": 2},
    {"include_enhanced": False, "expansion_limit": 256},
])
def test_invalid_budgets_are_rejected(tmp_path, options):
    with pytest.raises(ValueError):
        evaluate(tmp_path, [Source("A", 76)], **options)


@pytest.mark.parametrize(("field", "value"), [
    ("positive_outcomes", ["unreported"]), ("expansion_limit", 2048),
    ("initial_limit", True), ("baseline_policy", "unknown"), ("ranks", {}),
])
def test_invalid_enhanced_policy_is_rejected(tmp_path, monkeypatch, field, value):
    data = json.loads(step_feasibility._DEFINITION.read_bytes())
    data[field] = value
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(step_feasibility, "_DEFINITION", path)
    with pytest.raises(ValueError, match="policy"):
        step_feasibility.load_step_feasibility_policy()
