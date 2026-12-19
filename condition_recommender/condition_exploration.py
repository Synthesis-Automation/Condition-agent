"""Explore partner requirements across graph-qualified observations, without ranking recipes."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import fields
from functools import lru_cache
from typing import Any

from reactive_taxonomy.reaction_api import featurize_reaction
from reactive_taxonomy.reaction_graph import reaction_graph_from_analysis
from reactive_taxonomy.step_precedent_context import (
    StepContextRequirement,
    StepPrecedentContext,
    build_step_context,
    build_step_context_with_requirements,
    compare_step_contexts,
    context_from_reaction_analysis,
    step_context_requirements,
)

from .generic_indexing import GenericReactionIndex
from .shared_core_index import SharedCoreIndex
from .step_plausibility import _baseline_step_and_pool, _display_sample


def compare_condition_context(reaction_smiles: str, source_smiles: str) -> dict[str, Any]:
    """Compare two submitted reactions without asserting that the source was reported."""
    query, requirements = build_step_context_with_requirements(reaction_smiles)
    comparison = compare_step_contexts(query, build_step_context(source_smiles))
    return {
        "schema_version": "condition_context_pair.v1",
        "reaction_smiles": reaction_smiles,
        "source_smiles": source_smiles,
        "requirements": [r.to_dict() for r in requirements],
        "definition_version": comparison.definition_version,
        "context": comparison.to_dict(),
        "status": comparison.status,
        "warnings": comparison.warnings,
        "scope": "submitted_structures_only",
    }


def required_keys(
    requirements: Sequence[StepContextRequirement], selected: Sequence[StepContextRequirement],
) -> tuple[str, ...]:
    """Rebind complete query features, including version, partner and occurrence."""
    available = {r.key: r for r in requirements}
    for r in selected:
        if not isinstance(r, StepContextRequirement) or not isinstance(r.key, str):
            raise ValueError("Select complete features returned by compare or search")
        # JSON true, 1 and 1.0 are distinct even though Python compares them equal.
        original = available.get(r.key)
        if original != r or any(
            type(getattr(original, f.name)) is not type(getattr(r, f.name)) for f in fields(r)
        ):
            raise ValueError("Select features from this query and current context definition")
        if not r.confirmed:
            raise ValueError("An uncertain query feature cannot be required")
    return tuple(dict.fromkeys(r.key for r in selected))


def find_condition_precedents(
    reaction_smiles: str, index: GenericReactionIndex, shared_index: SharedCoreIndex,
    *, required_features: Sequence[StepContextRequirement] = (), candidate_limit: int = 128,
) -> dict[str, Any]:
    """Filter the entire visited step pool by confirmed coverage on corresponding partners.

    The existing step assessment owns mapping recovery, exclusions, evidence order
    and outcome classification. These are inspection leads, including adverse
    outcomes. There is no compatibility assessment or recommendation here.
    """
    graphs: dict[str, dict[str, Any]] = {}

    @lru_cache(maxsize=None)
    def context_for(smiles: str) -> StepPrecedentContext:
        # Capture atom coordinates while the normal step assessment has the
        # analysis in memory. Agents can then filter repeatedly without remapping.
        analysis = featurize_reaction(smiles)
        graphs[smiles] = reaction_graph_from_analysis(analysis).to_dict()
        return context_from_reaction_analysis(analysis)

    step, matches = _baseline_step_and_pool(
        reaction_smiles, index, shared_index, candidate_limit=candidate_limit,
        match_limit=1, context_for=context_for,
    )
    recovered = step.mapping_recovery and step.mapping_recovery.mapped_reaction_smiles
    requirements = step_context_requirements(recovered or reaction_smiles)
    if tuple(r.key for r in requirements) != step.query_context.requirements:
        raise ValueError("Query context changed during structural assessment")
    keys = required_keys(requirements, required_features)
    hits = []
    # Preserve the same order when refining a previously returned pool in Python.
    for match in _display_sample(matches, len(matches)):
        if not all(key in match.context.covered for key in keys):
            continue
        row = match.precedent
        hits.append({
            "reaction_id": row.reaction_id, "observation_id": row.observation_id,
            "reference_id": row.reference_id, "reaction_smiles": row.reaction_smiles,
            "graph": graphs[row.reaction_smiles],
            "recipe_id": (row.resolved_recipe or {}).get("recipe_id"),
            "structurally_comparable": match.structurally_comparable,
            "differences": row.differences,
            "level": row.level, "outcome": match.outcome, "yield_pct": row.yield_pct,
            "yield_measurement_bases": row.yield_measurement_bases,
            "yield_attribution": row.yield_attribution,
            "excluded_by_low_yield": match.excluded_by_low_yield,
            "missing_source_fields": match.missing_source_fields,
            "warnings": row.warnings, "context": match.context.to_dict(),
        })
    return {
        "schema_version": "condition_precedents.v2",
        "scope": "bounded_structural_leads_only",
        "reaction_smiles": reaction_smiles,
        "status": step.query_context.status,
        "definition_version": step.query_context.definition_version,
        "requirements": [r.to_dict() for r in requirements],
        "required_keys": keys,
        "candidate_limit": step.candidate_limit, "candidate_count": step.candidate_count,
        "candidate_truncated": step.candidate_truncated, "qualified_count": step.qualified_count,
        "returned_count": len(hits), "hits": hits,
        "exclusions": step.exclusions, "warnings": step.warnings,
        "mapping_recovery": step.mapping_recovery.to_dict() if step.mapping_recovery else None,
        "index_source_identity": step.index_source_identity,
        "shared_core_definition_hash": step.shared_core_definition_hash,
        "policy_version": step.policy.definition_version,
        "compatibility": "not_assessed",
        "experimental_feasibility": "not_established",
    }
