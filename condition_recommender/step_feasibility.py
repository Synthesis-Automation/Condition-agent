"""Positive-only, observation-linked advice alongside the frozen structural baseline."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
import json
from pathlib import Path
from typing import Any, Callable

from reactive_taxonomy import featurize_reaction
from reactive_taxonomy.step_precedent_context import (
    StepContextComparison,
    StepPrecedentContext,
    context_from_reaction_analysis,
)
from reactive_taxonomy.step_stereo import (
    StepStereoAssessment,
    differs_only_in_stereo,
    has_unverified_stereo_groups,
    stereo_from_reaction_analysis,
)

from .exact_reaction_mapping import ExactReactionMapping
from .generic_indexing import GenericReactionIndex
from .reaction_precedent_support import ReactionPrecedentEvidence
from .shared_core_index import SharedCoreIndex
from .step_plausibility import (
    StepPlausibilityAssessment,
    StepPlausibilityMatch,
    StepPlausibilityPolicy,
    _baseline_step_and_pool,
    _normalized_reaction,
    _source_groups,
    _structural_priority,
)

_DEFINITION = Path(__file__).with_name("definitions") / "step_feasibility.v1.json"


@dataclass(frozen=True)
class StepFeasibilityPolicy:
    """Versioned limits and meaning of the advisory grade."""

    definition_id: str
    definition_version: str
    initial_limit: int
    expansion_limit: int
    minimum_distinct_analogue_reactions: int
    positive_outcomes: tuple[str, ...]
    adverse_outcomes: tuple[str, ...]
    ranks: tuple[tuple[str, int | None], ...]
    baseline_policy: str
    status: str


def load_step_feasibility_policy() -> StepFeasibilityPolicy:
    """Reject changes to the evidence semantics without a corresponding implementation."""
    data = json.loads(_DEFINITION.read_bytes())
    grades = (
        "no_qualified_precedent", "structural_analogue", "context_supported",
        "comparable_source", "repeated_comparable_sources",
    )
    ranks = {"unresolved": None, **{grade: n for n, grade in enumerate(grades)}}
    limits = ("initial_limit", "expansion_limit", "minimum_distinct_analogue_reactions")
    if (
        data.get("schema_version") != "1.0"
        or data.get("definition_id") != "step_feasibility.v1"
        or data.get("definition_version") != "1.0"
        or data.get("status") != "development_pending_independent_review"
        or data.get("baseline_policy") != "step_plausibility.v2@2.2"
        or data.get("analogue_stereo") != "both_unspecified_or_remote_retained"
        or data.get("promotion") != "attributed_positive_without_comparable_adverse"
        or data.get("positive_outcomes") != ["at_or_above_threshold", "low_yield"]
        or data.get("adverse_outcomes") != ["zero_yield", "trace"]
        or data.get("ranks") != ranks
        or any(type(data["ranks"][grade]) is not int for grade in grades)
        or any(type(data.get(k)) is not int for k in limits)
        or not 1 <= data["initial_limit"] <= data["expansion_limit"] <= 512
        or not 1 <= data["minimum_distinct_analogue_reactions"] <= data["expansion_limit"]
    ):
        raise ValueError("Invalid step feasibility policy")
    return StepFeasibilityPolicy(
        data["definition_id"], data["definition_version"], data["initial_limit"],
        data["expansion_limit"], data["minimum_distinct_analogue_reactions"],
        tuple(data["positive_outcomes"]), tuple(data["adverse_outcomes"]),
        tuple(ranks.items()), data["baseline_policy"], data["status"],
    )


@dataclass(frozen=True)
class EnhancedStepMatch:
    """Outcome and attribution refer to this observation under the recorded conditions."""

    precedent: ReactionPrecedentEvidence
    context: StepContextComparison
    outcome: str
    source_group_id: str | None
    structurally_comparable: bool
    transfer_reason: str
    source_stereo: str
    positive: bool
    adverse: bool
    missing_source_fields: tuple[str, ...]


@dataclass(frozen=True)
class EnhancedStepAssessment:
    """Structural rank, measured outcomes and promotion are independent fields."""

    grade: str
    evidence_rank: int | None
    experimental_outcome: str
    transferability: str
    stereo: StepStereoAssessment
    promotion: str
    reasons: tuple[str, ...]
    comparable_source_group_count: int
    positive_observation_count: int
    positive_source_group_count: int
    distinct_positive_reaction_count: int
    adverse_observation_count: int
    low_positive_count: int
    outcome_counts: tuple[tuple[str, int], ...]
    transfer_counts: tuple[tuple[str, int], ...]
    positive_match: EnhancedStepMatch | None
    adverse_match: EnhancedStepMatch | None
    matches: tuple[EnhancedStepMatch, ...]
    candidate_limit: int
    candidate_count: int
    qualified_count: int
    candidate_truncated: bool
    matches_truncated: bool
    search_limits: tuple[int, ...]
    expansion_reason: str | None
    mapping_recovery: ExactReactionMapping | None
    policy: StepFeasibilityPolicy
    schema_version: str = "enhanced_step_assessment.v1"

    def to_dict(self) -> dict[str, Any]:
        """Serialize advisory evidence without assigning a probability of success."""
        return asdict(self)


def _transfer_reason(
    match: StepPlausibilityMatch, policy: StepPlausibilityPolicy,
    query_stereo: StepStereoAssessment, source_stereo: StepStereoAssessment | None,
    reaction: str,
) -> str:
    """Apply the same bidirectional chemistry checks, with explicit stereo scope."""
    # A canonical reaction key alone cannot attest to enhanced stereo groups.
    exact = match.precedent.level == "whole_reaction"
    if query_stereo.status == "unresolved" or (not exact and not query_stereo.allows_analogue_transfer):
        return "query_stereo_unverified"
    if source_stereo is not None and (
        source_stereo.status == "unresolved" or (not exact and not source_stereo.allows_analogue_transfer)
    ):
        return "source_stereo_unverified"
    if not match.context_covered_close:
        return "context_unresolved" if match.context.status == "unresolved" else "outside_close_context"
    if exact:
        return "exact"
    if match.precedent.level not in policy.transferable_levels:
        return "core_too_broad"
    similarity = match.context.minimum_partner_similarity
    if similarity is None or similarity < policy.minimum_partner_similarity:
        return "dissimilar_partners"
    if match.context.reverse_status != "covered":
        return "source_context_differs"
    if (source_stereo is not None or query_stereo.status != "unspecified") and differs_only_in_stereo(
        reaction, match.precedent.reaction_smiles, compare_product=True,
    ):
        return "different_stereoisomer"
    return "analogue"


def _sample(
    ordered: list[EnhancedStepMatch], positive: EnhancedStepMatch | None,
    adverse: EnhancedStepMatch | None, limit: int,
    graph: Callable[[str], tuple[str, str]],
) -> tuple[EnhancedStepMatch, ...]:
    """Keep both outcomes visible, then diversify within chemical relevance tiers."""
    chosen = [m for m in (positive, adverse) if m is not None][:limit]
    if len(chosen) == limit:
        return tuple(chosen)
    remaining = [m for m in ordered if m is not positive and m is not adverse]
    seen_groups = {m.source_group_id for m in chosen}
    seen_graphs = {graph(m.precedent.reaction_smiles) for m in chosen}

    def priority(m: EnhancedStepMatch) -> tuple:
        return (
            not m.structurally_comparable, m.transfer_reason != "exact",
            not (m.positive or m.adverse),
            not m.source_group_id or m.source_group_id in seen_groups,
            graph(m.precedent.reaction_smiles) in seen_graphs,
        )

    while remaining and len(chosen) < limit:
        # Stable tie breaking inherits core level, partner similarity and source IDs.
        i = min(range(len(remaining)), key=lambda j: priority(remaining[j]))
        m = remaining.pop(i)
        seen_graphs.add(graph(m.precedent.reaction_smiles))
        seen_groups.add(m.source_group_id)
        chosen.append(m)
    return tuple(chosen)


def _summarize(
    step: StepPlausibilityAssessment, matches: list[StepPlausibilityMatch],
    policy: StepFeasibilityPolicy, stereo: StepStereoAssessment,
    source_stereo: dict[str, StepStereoAssessment], search_limits: tuple[int, ...],
    expansion_reason: str | None,
) -> EnhancedStepAssessment:
    """Compute each count over the complete visited pool before display sampling."""
    recovery = step.mapping_recovery
    reaction = (recovery.mapped_reaction_smiles if recovery else None) or step.query_reaction_smiles
    graph = lru_cache(maxsize=None)(_normalized_reaction)
    # A blank or padded citation must not supply attribution or split one paper
    # into multiple groups. Keep the original raw IDs in displayed observations.
    references = [
        replace(m, precedent=replace(m.precedent, reference_id=(m.precedent.reference_id or "").strip()))
        for m in matches
    ]
    source_groups = _source_groups(references, graph)
    rows = []
    for m in sorted(matches, key=_structural_priority):
        other = source_stereo.get(m.precedent.reaction_smiles)
        why = _transfer_reason(m, step.policy, stereo, other, reaction)
        comparable = why in ("exact", "analogue")
        group = source_groups.get((m.precedent.reference_id or "").strip())
        rows.append(EnhancedStepMatch(
            m.precedent, m.context, m.outcome, group, comparable, why,
            other.status if other else "unspecified",
            comparable and bool(group) and m.outcome in policy.positive_outcomes,
            comparable and m.outcome in policy.adverse_outcomes,
            m.missing_source_fields,
        ))
    comparable = [m for m in rows if m.structurally_comparable]
    groups = {m.source_group_id for m in comparable if m.source_group_id}
    positive = [m for m in comparable if m.positive]
    adverse = [m for m in comparable if m.adverse]
    best = next(iter(positive), None)
    counterexample = next(iter(adverse), None)
    outcome_counts = Counter(m.outcome for m in comparable)
    why_counts = Counter(m.transfer_reason for m in rows)
    unresolved = step.grade == "unresolved"
    if unresolved:
        grade = "unresolved"
    elif len(groups) >= step.policy.repeated_support_minimum_source_groups:
        grade = "repeated_comparable_sources"
    elif groups:
        grade = "comparable_source"
    elif any(m.context_covered_close for m in matches):
        grade = "context_supported"
    else:
        grade = "structural_analogue" if matches else "no_qualified_precedent"

    if unresolved:
        outcome = transfer = "unresolved"
    else:
        if positive:
            outcome = "mixed" if adverse else "positive"
        elif adverse:
            outcome = "adverse_only"
        elif any(m.outcome in policy.positive_outcomes for m in comparable):
            outcome = "unattributed"
        elif outcome_counts["unusable"]:
            outcome = "unusable"
        else:
            outcome = "unreported" if comparable else "no_comparable_evidence"
        if comparable:
            transfer = (best or comparable[0]).transfer_reason
        else:
            transfer = "context_only" if grade == "context_supported" else "unverified"

    reasons = set(stereo.warnings)
    if recovery and recovery.mapped_reaction_smiles:
        reasons.add("QUERY_ATOM_MAPPING_FROM_EXACT_SOURCE_REACTION")
    if unresolved:
        reasons.add("QUERY_GRAPH_UNRESOLVED")
        if recovery:
            reasons.add(f"EXACT_MAPPING_{recovery.status.upper()}")
    elif not rows:
        reasons.add("NO_QUALIFIED_PRECEDENT_IN_SEARCH")
    elif not comparable:
        reasons.add("NO_TRANSFERABLE_CONTEXT")
    if any(not m.source_group_id and m.outcome in policy.positive_outcomes for m in comparable):
        reasons.add("MEASUREMENT_WITHOUT_SOURCE_ATTRIBUTION")
    if not positive:
        reasons.add("NO_ATTRIBUTED_POSITIVE_OBSERVATION")
    if outcome_counts["unusable"]:
        reasons.add("UNUSABLE_TARGET_MEASUREMENT")
    if any(m.outcome == "low_yield" for m in positive):
        reasons.add("LOW_NONZERO_YIELD_RECORDED")
    if adverse:
        reasons.add("REVIEW_ZERO_OR_TRACE_UNDER_SOURCE_CONDITIONS")
    if stereo.status != "unspecified":
        reasons.add("SELECTIVITY_NOT_ESTABLISHED_BY_PRODUCT_IDENTITY")
    if step.candidate_truncated:
        reasons.add("CANDIDATE_SEARCH_TRUNCATED")
    if step.mapping_agreement and step.mapping_agreement.status == "conflicting":
        reasons.add("CONFLICTING_MAPPING")
    if step.exclusions:
        reasons.update(k for k, count in step.exclusions if count)
    eligible = (
        outcome == "positive" and stereo.status != "unresolved"
        and "CONFLICTING_MAPPING" not in reasons and step.query_context.status == "resolved"
    )
    return EnhancedStepAssessment(
        grade=grade, evidence_rank=dict(policy.ranks)[grade], experimental_outcome=outcome,
        transferability=transfer, stereo=stereo, promotion="recommended" if eligible else "neutral",
        reasons=tuple(sorted(reasons)), comparable_source_group_count=len(groups),
        positive_observation_count=len(positive),
        positive_source_group_count=len({m.source_group_id for m in positive}),
        distinct_positive_reaction_count=len({graph(m.precedent.reaction_smiles) for m in positive}),
        adverse_observation_count=len(adverse),
        low_positive_count=sum(m.outcome == "low_yield" for m in positive),
        outcome_counts=tuple(sorted(outcome_counts.items())), transfer_counts=tuple(sorted(why_counts.items())),
        positive_match=best, adverse_match=counterexample,
        matches=_sample(rows, best, counterexample, step.match_limit, graph),
        candidate_limit=step.candidate_limit, candidate_count=step.candidate_count,
        qualified_count=step.qualified_count, candidate_truncated=step.candidate_truncated,
        matches_truncated=step.matches_truncated, search_limits=search_limits,
        expansion_reason=expansion_reason, mapping_recovery=recovery, policy=policy,
    )


def _next_search(step: StepPlausibilityAssessment, result: EnhancedStepAssessment) -> str | None:
    if step.mapping_recovery and step.mapping_recovery.status == "truncated":
        return "EXACT_MAPPING_LOOKUP_TRUNCATED"
    if not result.candidate_truncated:
        return None
    if not result.positive_source_group_count:
        return "NO_ATTRIBUTED_POSITIVE_OBSERVATION"
    if result.positive_source_group_count < step.policy.repeated_support_minimum_source_groups:
        return "LIMITED_SOURCE_DIVERSITY"
    if (result.transferability == "analogue"
            and result.distinct_positive_reaction_count < result.policy.minimum_distinct_analogue_reactions):
        return "LIMITED_SUBSTRATE_DIVERSITY"
    return None


def assess_with_baseline(
    reaction_smiles: str, index: GenericReactionIndex, shared_index: SharedCoreIndex, *,
    candidate_limit: int | None, match_limit: int, expansion_limit: int | None,
) -> tuple[StepPlausibilityAssessment, list[StepPlausibilityMatch]]:
    """Assess one bounded pool, optionally widening only the advisory search once."""
    policy = load_step_feasibility_policy()
    initial = policy.initial_limit if candidate_limit is None else candidate_limit
    ceiling = expansion_limit
    if ceiling is None:
        ceiling = policy.expansion_limit if candidate_limit is None else initial
    if type(initial) is not int or type(ceiling) is not int or not 1 <= initial <= ceiling <= 512:
        raise ValueError("Require 1 <= candidate_limit <= expansion_limit <= 512 (integers)")
    source_stereo: dict[str, StepStereoAssessment] = {}

    @lru_cache(maxsize=None)
    def context_for(smiles: str) -> StepPrecedentContext:
        analysis = featurize_reaction(smiles)
        context = context_from_reaction_analysis(analysis)
        if (smiles == reaction_smiles or context.has_specified_stereo
                or context.status != "resolved" or "|" in smiles):
            source_stereo[smiles] = stereo_from_reaction_analysis(analysis)
        return context

    def assess(limit: int, reason: str | None) -> tuple[
        StepPlausibilityAssessment, list[StepPlausibilityMatch], EnhancedStepAssessment
    ]:
        step, pool = _baseline_step_and_pool(
            reaction_smiles, index, shared_index, candidate_limit=limit,
            match_limit=match_limit, context_for=context_for,
        )
        if f"{step.policy.definition_id}@{step.policy.definition_version}" != policy.baseline_policy:
            raise ValueError("Incompatible step plausibility baseline")
        recovery = step.mapping_recovery
        query = (recovery.mapped_reaction_smiles if recovery else None) or reaction_smiles
        if recovery and has_unverified_stereo_groups(reaction_smiles):
            query = reaction_smiles
        context_for(query)
        stereo = source_stereo.get(query)
        if stereo is None:
            stereo = stereo_from_reaction_analysis(featurize_reaction(query))
        view = _summarize(
            step, pool, policy, stereo, source_stereo,
            (initial, limit) if reason else (initial,), reason,
        )
        return step, pool, view

    baseline, matches, enhanced = assess(initial, None)
    reason = _next_search(baseline, enhanced)
    if reason and initial < ceiling:
        _, _, enhanced = assess(ceiling, reason)
    return replace(baseline, enhanced=enhanced, schema_version="step_plausibility.v5"), matches
