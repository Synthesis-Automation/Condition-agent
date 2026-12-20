"""Typed Python views over recorded partner comparisons and precedent searches."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property
from typing import TYPE_CHECKING, Any, Literal

from condition_recommender.condition_exploration import required_keys
from condition_recommender.exact_reaction_mapping import ExactReactionMapping, MappingSource
from reactive_taxonomy.reaction_graph import ReactionGraph, ReactionPartner, build_reaction_graph
from reactive_taxonomy.site_matching import match_partner_sites
from reactive_taxonomy.step_precedent_context import StepContextRequirement

from .views.condition_tables import preview_leads
from .views.tables import get_row

if TYPE_CHECKING:
    from .condition_reviews import ConditionReview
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

    def __repr__(self) -> str:
        return (f"ConditionLead(observation_id={self.observation_id!r}, context={self.status!r}, "
                f"outcome={self.outcome!r}, warnings={len(self.warnings)})")


@dataclass(frozen=True)
class _RecordedPool:
    """Fields restored directly from the saved search without analyzing the query."""

    artifact_ref: str
    query_graph_origin: Literal["submitted", "recovered"]
    mapping_recovery: ExactReactionMapping | None = field(repr=False)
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

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Page indexed structural leads. Use query.review for the source conditions."""
        return preview_leads(self, columns, limit, offset)


@dataclass(frozen=True)
class PrecedentCollection(_RecordedPool):
    """Bounded structural leads, with the query graph for local chemistry.

    Choose a partner from pool.query_graph.partners for pool.at_site().
    Filtering renumbers search positions. Use review.for_leads(subset)
    to get the corresponding IDs in an existing review.
    Recovered query graphs use the mapped source's component and atom order.
    The submitted reaction remains unchanged on the original ConditionQuery.
    """

    query_graph: ReactionGraph = field(repr=False)

    def __repr__(self) -> str:
        return (f"PrecedentCollection(hits={len(self)}, candidate_truncated={self.candidate_truncated}, "
                f"query_graph_origin={self.query_graph_origin!r})")

    def get(self, row_id: int) -> ConditionLead:
        """Return the one-based lead in this particular search selection."""
        return get_row(self.hits, row_id)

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

    def at_site(self, partner: ReactionPartner, smarts: str, *, atom: int = 0) -> SitePartition:
        """Split into .matched, .absent and .unresolved without another search.

        Pick a partner from pool.query_graph.partners. The zero-based SMARTS
        atom must coincide with the corresponding edit on the source reactant.
        For an existing review use review.for_leads(split.matched).
        """
        statuses = match_partner_sites(
            self.query_graph, partner, smarts, (hit.graph for hit in self), atom=atom,
        )

        def subset(status: str) -> PrecedentCollection:
            return replace(self, hits=tuple(
                hit for hit, state in zip(self, statuses, strict=True) if state == status
            ))

        return SitePartition(partner, smarts, atom, subset("matched"), subset("absent"), subset("unresolved"))


@dataclass(frozen=True)
class SitePartition:
    """Disjoint views retaining the parent search receipt and candidate limits."""

    partner: ReactionPartner
    smarts: str
    atom: int
    matched: PrecedentCollection
    absent: PrecedentCollection
    unresolved: PrecedentCollection


def _features(result: dict[str, Any]) -> dict[str, StepContextRequirement]:
    return {r["key"]: StepContextRequirement(**r) for r in result["requirements"]}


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
    """Search once with pool = q.search(), then open reports with review = q.review(pool).

    Save pool.artifact_ref and review.artifact_ref for resume() and resume_review().
    Compare an explicit analogue without an index using q.compare(source_smiles).
    """

    workspace: ScientificWorkspace = field(repr=False)
    reaction_smiles: str

    @cached_property
    def graph(self) -> ReactionGraph:
        """Inspect the input graph before any search or catalog-assisted mapping recovery."""
        return build_reaction_graph(self.reaction_smiles)

    def _run(
        self, name: str, **kwargs: Any,
    ) -> tuple[str, dict[str, Any]]:
        event = self.workspace.run(name, {"reaction_smiles": self.reaction_smiles, **kwargs})
        saved = self.workspace.store.read_artifact(event.artifact_ref)
        if saved["execution_status"] != "completed":
            error = saved.get("error", {}).get("message", saved["execution_status"])
            raise RuntimeError(f"{name} failed ({event.artifact_ref}): {error}")
        return event.artifact_ref, saved["result"]

    def compare(self, source_smiles: str) -> ConditionComparison:
        """Compare an explicit analogue without an index. Pass missing features to search."""
        ref, result = self._run("compare_condition_context", source_smiles=source_smiles)
        return ConditionComparison(**_comparison(ref, _features(result), result["context"]))

    def search(
        self, *, required_features: Sequence[StepContextRequirement] = (), candidate_limit: int = 128,
    ) -> PrecedentCollection:
        """Search the pinned condition and shared-core indexes with a cap of 1..512 candidates.

        Use pool.preview(), pool.at_site() or pool.filter(predicate). Inspect
        pool.candidate_truncated and pool.warnings, especially for empty results.
        """
        ref, result = self._run(
            "find_condition_precedents", required_features=list(required_features),
            candidate_limit=candidate_limit,
        )
        return self._collection(ref, result)

    def resume(self, ref: str) -> PrecedentCollection:
        """Restore the saved search before local filters, with no index lookup or new call."""
        from .adapters.step_selection import _call

        saved = _call(self.workspace.store, ref, {"find_condition_precedents"})
        if saved["arguments"].get("reaction_smiles") != self.reaction_smiles:
            raise ValueError("The recorded search belongs to a different reaction SMILES")
        return self._collection(ref, saved["result"])

    def review(
        self, selection: PrecedentCollection | ConditionLead | Sequence[ConditionLead],
    ) -> ConditionReview:
        """Check exact source reports and intact recipes for selected leads from one search.

        For example, inspect a local subset with review(pool.where(feature)).
        Start with review.preview(), then review.get(id).brief() and row.observation.
        No ranking or transfer decision is made here.
        """
        from .condition_reviews import review_selection

        return review_selection(self, selection)

    def resume_review(self, ref: str) -> ConditionReview:
        """Restore a saved review for the same query without another catalog lookup."""
        from .condition_reviews import resume_review

        return resume_review(self, ref)

    def evidence(self, review_ref: str, row_ids: Sequence[int]) -> dict[str, Any]:
        """Expand 1–10 selected review IDs from verified receipts for citation or export.

        Use IDs from review.preview(), including after local filtering. The supplied
        IDs select original report rows. No caller-supplied ingredient or citation
        text is accepted, and this read makes no new scientific call.
        """
        from .condition_evidence import evidence_packet

        if (not isinstance(row_ids, Sequence) or isinstance(row_ids, (str, bytes))
                or not 1 <= len(row_ids) <= 10):
            raise ValueError("Supply 1–10 distinct review row IDs for evidence")
        return evidence_packet(self.resume_review(review_ref).select(row_ids))

    def _collection(self, ref: str, result: dict[str, Any]) -> PrecedentCollection:
        pool = self._recorded_pool(ref, result)
        recovery = pool.mapping_recovery
        mapped = recovery.mapped_reaction_smiles if recovery and pool.query_graph_origin == "recovered" else None
        return PrecedentCollection(**vars(pool), query_graph=build_reaction_graph(mapped) if mapped else self.graph)

    def _recorded_pool(self, ref: str, result: dict[str, Any]) -> _RecordedPool:
        if result.get("reaction_smiles") != self.reaction_smiles:
            raise ValueError("The recorded search belongs to a different reaction SMILES")
        features = _features(result)
        raw = result.get("mapping_recovery")
        recovery = None
        if raw:
            recovery = ExactReactionMapping(**{
                **raw, "sources": tuple(MappingSource(**s) for s in raw["sources"]),
            })
        mapped = recovery.mapped_reaction_smiles if recovery and recovery.status == "recovered" else None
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
        return _RecordedPool(
            artifact_ref=ref, status=result["status"], candidate_count=result["candidate_count"],
            query_graph_origin="recovered" if mapped else "submitted", mapping_recovery=recovery,
            compatibility=result["compatibility"],
            experimental_feasibility=result["experimental_feasibility"],
            candidate_limit=result["candidate_limit"], candidate_truncated=result["candidate_truncated"],
            qualified_count=result["qualified_count"], requirements=tuple(features.values()),
            required_features=tuple(features[k] for k in result["required_keys"]),
            hits=tuple(hits), warnings=tuple(result["warnings"]),
        )
