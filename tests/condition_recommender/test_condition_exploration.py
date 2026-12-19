"""Verify query-bound context selection over a bounded structural evidence pool."""

from dataclasses import replace
from pathlib import Path

import pytest

from condition_recommender.condition_exploration import (
    compare_condition_context,
    find_condition_precedents,
    required_keys,
)
from reactive_taxonomy.step_precedent_context import StepContextRequirement, step_context_requirements
from tests.condition_recommender.test_shared_core_retrieval import engine, record


def _coupling(amine: str, aryl: str = "N#Cc1cc(Cl)ccc1") -> str:
    return f"{aryl}Br.{amine}>>{aryl}{amine}"


QUERY = _coupling("Nc1ccccn1")


def _nearby_nitrogen(reaction: str) -> StepContextRequirement:
    feature, = (
        row for row in step_context_requirements(reaction)
        if row.kind == "heteroaryl_nitrogen" and row.distance_to_edit == 2
    )
    return feature


def test_search_rejects_foreign_stale_or_altered_features(tmp_path: Path) -> None:
    """A matching requirement label does not establish identity across material graphs."""
    data = engine(tmp_path, [record(1, QUERY)], sqlite=True)
    feature = _nearby_nitrogen(QUERY)
    foreign = _nearby_nitrogen(_coupling("Nc1ccccn1", "N#Cc1cc(F)ccc1"))
    assert foreign.key == feature.key and foreign.query_id != feature.query_id
    for selected in (
        foreign,
        replace(feature, definition_version="obsolete"),
        replace(feature, occurrence=feature.occurrence + 1),
        replace(feature, distance_to_edit=3),
        replace(feature, confirmed=1),
    ):
        with pytest.raises(ValueError, match="this query"):
            find_condition_precedents(
                QUERY, data.index, data.shared_core_index, required_features=[selected],
            )


def test_uncertain_requirement_cannot_be_made_mandatory() -> None:
    """Even a feature that exactly matches the current inventory needs confirmed retention."""
    uncertain = replace(_nearby_nitrogen(QUERY), confirmed=False)
    with pytest.raises(ValueError, match="uncertain"):
        required_keys((uncertain,), (uncertain,))


def test_invalid_or_ambiguous_evidence_preserves_unresolved_requirements() -> None:
    """Conflicting atom maps and duplicate anchor assignments cannot support a comparison."""
    biphenyl = (
        "[Br:1][c:2]1[cH:3][cH:4][cH:5][cH:6][c:7]1[OH:8]."
        "[Br:9][c:10]1[cH:11][cH:12][cH:13][cH:14][cH:15]1>>"
        "[OH:8][c:7]1[cH:6][cH:5][cH:4][cH:3][c:2]1-[c:10]1[cH:11][cH:12][cH:13][cH:14][cH:15]1"
    )
    for query, source, warning in (
        (QUERY, "[CH3:1][Br:2].[NH3:1]>>[CH3:1][NH2:1]", "CONTEXT_COMPARISON_UNAVAILABLE"),
        (biphenyl, biphenyl.replace("[OH:8]", "[F:8]"), "AMBIGUOUS_PARTNER_ALIGNMENT"),
    ):
        pair = compare_condition_context(query, source)
        assert pair["status"] == "unresolved" and warning in pair["warnings"]
        keys = tuple(row["key"] for row in pair["requirements"])
        assert keys and pair["context"]["unresolved"] == keys
        assert not pair["context"]["covered"] and not pair["context"]["missing"]


def test_search_filters_full_visited_pool_before_preview(tmp_path: Path) -> None:
    """A weaker aryl match still carries the right nitrogen on the amine partner."""
    reactions = [
        _coupling(amine) for amine in (
            "Nc1ccccc1", "Nc1cccnc1", "Nc1ccncc1", "Nc1ccc(C)cc1", "Nc1ccc(F)cc1",
        )
    ]
    reactions.append(_coupling("Nc1ccccn1", "c1ccccc1"))
    data = engine(tmp_path, [record(i, rxn) for i, rxn in enumerate(reactions, 1)], sqlite=True)
    indexes = (data.index, data.shared_core_index)
    feature = _nearby_nitrogen(QUERY)
    short = find_condition_precedents(QUERY, *indexes, required_features=[feature], candidate_limit=1)
    assert short["candidate_truncated"] and short["candidate_count"] == 1
    assert short["returned_count"] == 0

    broad = find_condition_precedents(QUERY, *indexes, candidate_limit=32)
    assert not broad["candidate_truncated"]
    assert broad["returned_count"] == len(reactions)
    focused = find_condition_precedents(
        QUERY, *indexes, required_features=[feature, feature], candidate_limit=32,
    )
    assert focused["required_keys"] == (feature.key,)
    assert focused["qualified_count"] == broad["qualified_count"]
    assert focused["returned_count"] == 1
    hit, = focused["hits"]
    assert hit in broad["hits"][3:]
    assert hit["reaction_smiles"] == reactions[-1]
    assert feature.key in hit["context"]["covered"] and hit["context"]["missing"]
    assert focused["compatibility"] == "not_assessed"
    assert focused["experimental_feasibility"] == "not_established"
