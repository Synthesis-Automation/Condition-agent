"""Typed Python views over recorded partner comparisons and precedent searches."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property
from typing import TYPE_CHECKING, Any

from condition_recommender.condition_exploration import required_keys
from reactive_taxonomy.reaction_graph import ReactionGraph, build_reaction_graph
from reactive_taxonomy.step_precedent_context import StepContextRequirement

if TYPE_CHECKING:
    from .workspace import ScientificWorkspace


@dataclass(frozen=True)
class ConditionComparison:
    """Queryable differences. Missing and unresolved evidence stay distinct."""

    artifact_ref: str = field(compare=False, repr=False)
    status: str
    reverse_status: str
    minimum_partner_similarity: float | None
    covered: tuple[StepContextRequirement, ...] = field(repr=False)
    missing: tuple[StepContextRequirement, ...] = field(repr=False)
    unresolved: tuple[StepContextRequirement, ...] = field(repr=False)
    source_only: tuple[str, ...]
    source_unresolved: tuple[str, ...]
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class ConditionLead(ConditionComparison):
    """One indexed source observation. The outcome refers to the source substrate."""

    reaction_id: str
    observation_id: str | None
    reference_id: str
    reaction_smiles: str
    graph: ReactionGraph = field(repr=False)
    recipe_id: str | None
    level: str
    structurally_comparable: bool
    differences: tuple[str, ...]
    outcome: str
    yield_pct: float | None
    yield_measurement_bases: tuple[str, ...]
    yield_attribution: str
    excluded_by_low_yield: bool
    missing_source_fields: tuple[str, ...]


@dataclass(frozen=True)
class PrecedentCollection:
    """A bounded set of structural leads. Status refers to the query context only."""

    artifact_ref: str
    status: str
    compatibility: str
    experimental_feasibility: str
    candidate_count: int
    candidate_limit: int
    candidate_truncated: bool
    qualified_count: int
    requirements: tuple[StepContextRequirement, ...] = field(repr=False)
    required_features: tuple[StepContextRequirement, ...] = field(repr=False)
    hits: tuple[ConditionLead, ...] = field(repr=False)
    warnings: tuple[str, ...]

    def __iter__(self) -> Iterator[ConditionLead]:
        return iter(self.hits)

    def __len__(self) -> int:
        return len(self.hits)

    def filter(self, predicate: Callable[[ConditionLead], bool]) -> PrecedentCollection:
        """Select observations locally with a Python predicate, preserving the parent receipt."""
        return replace(self, hits=tuple(hit for hit in self if predicate(hit)))

    def where(self, *features: StepContextRequirement) -> PrecedentCollection:
        """Require all selected features in one observation, with no new index or model call."""
        required_keys(self.requirements, features)
        selected = tuple(dict.fromkeys((*self.required_features, *features)))
        return replace(self, required_features=selected, hits=tuple(
            hit for hit in self if all(feature in hit.covered for feature in selected)
        ))


def _comparison(
    ref: str, features: dict[str, StepContextRequirement], context: dict[str, Any],
    warnings: Sequence[str] = (),
) -> dict[str, Any]:
    return {
        "artifact_ref": ref, "status": context["status"],
        "reverse_status": context["reverse_status"],
        "minimum_partner_similarity": context["minimum_partner_similarity"],
        **{name: tuple(features[key] for key in context[name])
           for name in ("covered", "missing", "unresolved")},
        "source_only": tuple(context["source_only"]),
        "source_unresolved": tuple(context["source_unresolved"]),
        "warnings": tuple(dict.fromkeys((*context["warnings"], *warnings))),
    }


@dataclass(frozen=True)
class ConditionQuery:
    """One proposed forward reaction. Only compare and search invoke recorded operations."""

    workspace: ScientificWorkspace = field(repr=False)
    reaction_smiles: str

    @cached_property
    def graph(self) -> ReactionGraph:
        """Inspect the input graph before any search or catalog-assisted mapping recovery."""
        return build_reaction_graph(self.reaction_smiles)

    def _run(
        self, name: str, **kwargs: Any,
    ) -> tuple[str, dict[str, Any], dict[str, StepContextRequirement]]:
        event = self.workspace.run(name, {"reaction_smiles": self.reaction_smiles, **kwargs})
        saved = self.workspace.store.read_artifact(event.artifact_ref)
        if saved["execution_status"] != "completed":
            error = saved.get("error", {}).get("message", saved["execution_status"])
            raise RuntimeError(f"{name} failed ({event.artifact_ref}): {error}")
        result = saved["result"]
        features = {r["key"]: StepContextRequirement(**r) for r in result["requirements"]}
        return event.artifact_ref, result, features

    def compare(self, source_smiles: str) -> ConditionComparison:
        """Compare an explicit analogue without an index. Pass missing features to search."""
        ref, result, features = self._run("compare_condition_context", source_smiles=source_smiles)
        return ConditionComparison(**_comparison(ref, features, result["context"]))

    def search(
        self, *, required_features: Sequence[StepContextRequirement] = (), candidate_limit: int = 128,
    ) -> PrecedentCollection:
        """Find leads among 1..512 candidates. Inspect candidate_truncated and source outcomes."""
        ref, result, features = self._run(
            "find_condition_precedents", required_features=list(required_features),
            candidate_limit=candidate_limit,
        )
        hits = []
        for row in result["hits"]:
            fields = _comparison(ref, features, row["context"], row["warnings"])
            hits.append(ConditionLead(
                **fields, reaction_id=row["reaction_id"], observation_id=row["observation_id"],
                reference_id=row["reference_id"], reaction_smiles=row["reaction_smiles"],
                graph=ReactionGraph.from_dict(row["graph"]),
                recipe_id=row["recipe_id"], level=row["level"], outcome=row["outcome"],
                structurally_comparable=row["structurally_comparable"],
                differences=tuple(row["differences"]),
                yield_pct=row["yield_pct"], yield_measurement_bases=tuple(row["yield_measurement_bases"]),
                yield_attribution=row["yield_attribution"], excluded_by_low_yield=row["excluded_by_low_yield"],
                missing_source_fields=tuple(row["missing_source_fields"]),
            ))
        return PrecedentCollection(
            artifact_ref=ref, status=result["status"], candidate_count=result["candidate_count"],
            compatibility=result["compatibility"],
            experimental_feasibility=result["experimental_feasibility"],
            candidate_limit=result["candidate_limit"], candidate_truncated=result["candidate_truncated"],
            qualified_count=result["qualified_count"], requirements=tuple(features.values()),
            required_features=tuple(features[k] for k in result["required_keys"]),
            hits=tuple(hits), warnings=tuple(result["warnings"]),
        )
