"""RDKit views over recorded observations and their source, outcome and route evidence."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Hashable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property
from typing import TYPE_CHECKING, Any, TypeVar

from rdkit import Chem

from condition_recommender.reported_experiments import ReportedComponent, ReportedExperiment
from reactive_taxonomy.reaction_graph import ReactionGraph, ReactionPartner, build_reaction_graph

from .views.precedent_ids import compact_ids
from .views.tables import get_row, render_table

if TYPE_CHECKING:
    from .precedent_library import PrecedentLibrary, SearchPage
    from .precedent_routes import NeighborPage

_Key = TypeVar("_Key", bound=Hashable)

_OBSERVATION_FIELDS = (
    "catalog_id", "observation_id", "reaction_id", "reference_id", "source_dataset",
    "reaction_smiles", "recipe_id", "condition_status", "admission_tier", "outcome_status",
    "yield_pct", "measurement_bases", "source_transfer_blocked", "warnings", "artifact_ref",
)


def _source_flags(blocked: bool | None, warnings: Sequence[str]) -> list[str]:
    flags = ["transfer blocked"] if blocked else []
    if warnings:
        flags.append(f"{len(warnings)} warning(s)")
    return flags


def _report(data: dict[str, Any] | None) -> ReportedExperiment | None:
    if data is None:
        return None
    values = dict(data)
    for name in ("declared_absences", "stages", "measurement_bases", "reported_outcomes",
                 "missing_fields", "warnings", "admission_reasons"):
        values[name] = tuple(values[name])
    values["components"] = tuple(ReportedComponent.from_dict(c) for c in data["components"])
    return ReportedExperiment(**values)


@dataclass(frozen=True)
class Observation:
    """One source record. A listed product may be an intended assay target.

    Read .outcome_status with .yield_pct and .measurement_bases. Check .report,
    .procedure and .source for original evidence, and .source_transfer_blocked
    before considering the recipe. Use .graph for local analysis of bond edits.
    """

    library: PrecedentLibrary = field(compare=False, repr=False)
    artifact_ref: str = field(compare=False, repr=False)
    catalog_id: str
    primary_catalog: bool
    observation_id: str
    reaction_id: str | None
    reference_id: str | None
    reaction_smiles: str
    source_dataset: str | None
    admission_tier: str | None
    chemistry_status: str | None
    condition_status: str | None
    condition_stage_status: str | None
    recipe_id: str | None
    recipe: dict[str, Any] | None = field(repr=False)
    report: ReportedExperiment | None = field(repr=False)
    source_transfer_blocked: bool
    warnings: tuple[str, ...]

    def __repr__(self) -> str:
        return (f"Observation(id={self.observation_id!r}, outcome={self.outcome_status!r}, "
                f"blocked={self.source_transfer_blocked}, warnings={len(self.warnings)})")

    @classmethod
    def from_record(
        cls, library: PrecedentLibrary, artifact_ref: str, record: dict[str, Any],
    ) -> Observation:
        """Restore an exact catalog row with its original report and admission flags."""
        row = dict(record)
        row["report"] = _report(row.pop("reported"))
        row["recipe"] = row.pop("resolved_recipe")
        row["warnings"] = tuple(row["warnings"])
        return cls(library, artifact_ref, **row)

    @cached_property
    def graph(self) -> ReactionGraph:
        """Analyze on first access, preserving ambiguous component and edit evidence."""
        return build_reaction_graph(self.reaction_smiles)

    @property
    def reactants(self) -> tuple[Chem.Mol, ...]:
        """Fresh reactant molecules in the same component order used by graph edits."""
        return tuple(c.mol() for c in self.graph.reactants)

    @property
    def products(self) -> tuple[Chem.Mol, ...]:
        """Fresh product molecules. Multi-product records retain every component."""
        return tuple(c.mol() for c in self.graph.products)

    def partner_for(self, partner: ReactionPartner) -> ReactionPartner | None:
        """Return the corresponding reactant only for a unique shared edit anchor."""
        return self.graph.partner_for(partner)

    @property
    def outcomes(self) -> tuple[dict[str, Any], ...]:
        """Original measurements, potentially multiple per observation."""
        return self.report.reported_outcomes if self.report else ()

    @property
    def yield_pct(self) -> float | None:
        """Target yield, including measured zero. If None, check .outcome_status for the reason."""
        return self.report.yield_pct if self.report else None

    @property
    def outcome_status(self) -> str:
        """Source assay status, or unverified when the material check failed."""
        return self.report.outcome_status if self.report else "unverified"

    @property
    def measurement_bases(self) -> tuple[str, ...]:
        """Measurement methods associated with this target."""
        return self.report.measurement_bases if self.report else ()

    @property
    def procedure(self) -> str | None:
        """Only procedure text belonging to this exact report."""
        return self.report.procedure_text if self.report else None

    @property
    def source(self) -> dict[str, Any] | None:
        """Return the publication record, source locator and direct link if available."""
        if self.report is None:
            return None
        return {"reference": self.report.reference, "locator": self.report.source_locator,
                "url": self.report.source_url}

    def bond_fate(self, side: str, component_index: int, bond: tuple[int, int]) -> dict[str, Any]:
        """Record a specific bond check in original component-local atom indices."""
        return self.library.bond_fate(self.reaction_smiles, side, component_index, bond,
                                      evidence_refs=(self.artifact_ref,))

    def related(self, limit: int = 20) -> SearchPage:
        """Other reports sharing this reference, without implying independence."""
        return self.library.find_related_experiments(self.observation_id, limit=limit,
                                                      evidence_refs=(self.artifact_ref,))

    def upstream(self, *, offset: int = 0, limit: int = 10) -> NeighborPage:
        """Inspect immediate precursor preparations on a page of inferred source routes."""
        from .precedent_routes import neighbors

        return neighbors(self.library.workspace, self, "upstream", offset=offset, limit=limit)

    def downstream(self, *, offset: int = 0, limit: int = 10) -> NeighborPage:
        """Inspect immediate subsequent uses on a page of inferred source routes."""
        from .precedent_routes import neighbors

        return neighbors(self.library.workspace, self, "downstream", offset=offset, limit=limit)


@dataclass(frozen=True)
class ObservationSet:
    """Distinct source records in request order. Check .missing_ids for gaps.

    Use .preview() and .get(1) to inspect the first record. Filtering and grouping
    renumber rows from 1. Use .observation_id to track a record across selections.
    """

    records: tuple[Observation, ...] = field(repr=False)
    artifact_refs: tuple[str, ...]
    missing_ids: tuple[str, ...]
    search_ref: str | None = None
    truncated: bool = False

    def __iter__(self) -> Iterator[Observation]:
        return iter(self.records)

    def __len__(self) -> int:
        return len(self.records)

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> Observation:
        """Return the saved observation at a one-based row ID in this selection."""
        return get_row(self.records, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Show reported measurements. Request observation_id and reference_id for full IDs."""
        rows = self.rows()
        for i, row in enumerate(rows, 1):
            flags = _source_flags(row["source_transfer_blocked"], row["warnings"])
            if row["yield_pct"] is None:
                flags.append(row["outcome_status"])
            row.update(id=i, flags=", ".join(flags))
        notes = ["Reported observations may share a source. Product presence alone does not establish yield."]
        if self.truncated:
            notes.append("Source search truncated.")
        if self.missing_ids:
            notes.append(f"{len(self.missing_ids)} missing observation ID(s). See .missing_ids")
        default = ["observation_id", "reference_id", "outcome_status", "yield_pct", "measurement_bases"]
        compact_ids(rows, default, notes, columns)
        return render_table(
            rows, title="Observations", columns=columns, limit=limit, offset=offset,
            default=default, available=("id", *_OBSERVATION_FIELDS, "flags", "source"), notes=notes,
        )

    def filter(self, predicate: Callable[[Observation], bool]) -> ObservationSet:
        """Run an arbitrary local Python or RDKit predicate with no additional search."""
        return replace(self, records=tuple(o for o in self if predicate(o)))

    def group_by(self, key: Callable[[Observation], _Key]) -> dict[_Key, ObservationSet]:
        """Keep individual outcomes when grouping by publication, graph or recipe."""
        groups: dict[_Key, list[Observation]] = {}
        for record in self:
            groups.setdefault(key(record), []).append(record)
        return {k: replace(self, records=tuple(group)) for k, group in groups.items()}

    def counts(self, key: Callable[[Observation], _Key]) -> Counter[_Key]:
        """Count observations, without claiming independent experiments."""
        return Counter(key(o) for o in self)

    def rows(self) -> list[dict[str, Any]]:
        """Return compact DataFrame-ready rows with measurement basis and source identity."""
        return [{name: getattr(o, name) for name in _OBSERVATION_FIELDS} for o in self]
