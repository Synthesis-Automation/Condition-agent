"""Index literal reported ingredient occurrences within one local review selection."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from condition_recommender.reported_experiments import ReportedComponent

from .views.tables import get_row, render_table, select_columns

if TYPE_CHECKING:
    from .condition_groups import ConditionGroups
    from .condition_reviews import ConditionReview


@dataclass(frozen=True)
class IngredientOccurrence:
    """One exact component position in a report, including repetitions and stage evidence."""

    row_id: int
    component_index: int
    component: ReportedComponent = field(repr=False)


@dataclass(frozen=True)
class IngredientTerm:
    """Same name, name basis and typed raw identifier. No substance equivalence is inferred."""

    term_id: int
    name: str
    name_basis: str
    identifier_type: str
    raw_identifier: str = field(repr=False)
    occurrences: tuple[IngredientOccurrence, ...] = field(repr=False)
    members: ConditionReview = field(repr=False)


@dataclass(frozen=True)
class IngredientInventory:
    """Distinct literal terms in first-seen order, with links back to reviewed reports."""

    terms: tuple[IngredientTerm, ...] = field(repr=False)
    review: ConditionReview = field(repr=False)
    without_components: int

    def __iter__(self) -> Iterator[IngredientTerm]:
        return iter(self.terms)

    def __len__(self) -> int:
        return len(self.terms)

    def __repr__(self) -> str:
        return (f"IngredientInventory(terms={len(self)}, rows={len(self.review)}, "
                f"without_components={self.without_components})")

    def get(self, term_id: int) -> IngredientTerm:
        """Expand a displayed one-based term ID, local to this inventory."""
        return get_row(self.terms, term_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
        raw_only: bool = False, named_only: bool = False,
    ) -> str:
        """Page literal terms while keeping their IDs and source reference counts.

        named_only shows source or registry names. raw_only shows the remaining
        identifiers. Neither view changes the inventory or establishes identity.
        """
        if type(raw_only) is not bool or type(named_only) is not bool or (raw_only and named_only):
            raise ValueError("Use boolean filters and choose at most one of raw_only and named_only")
        rows = []
        shown_ids: set[int] = set()
        for term in self:
            raw = term.name_basis == "raw_identifier"
            if (raw_only and not raw) or (named_only and raw):
                continue
            shown_ids.update(row.row_id for row in term.members)
            flags = []
            if raw:
                flags.append("raw")
            if any(row.source_transfer_blocked for row in term.members):
                flags.append("includes blocked")
            if any(row.screen == "conflict" or (row.compatibility or {}).get("hard_conflicts")
                   for row in term.members):
                flags.append("includes conflict")
            rows.append({
                "term_id": term.term_id, "name": term.name, "name_basis": term.name_basis,
                "type": term.identifier_type, "raw_identifier": term.raw_identifier,
                "rows": len(term.members), "occurrences": len(term.occurrences),
                "refs": len({r.lead.reference_id for r in term.members if r.lead.reference_id}),
                "review_ids": tuple(r.row_id for r in term.members), "flags": flags,
            })
        notes = [
            f"{len(self.review)} review rows, {self.without_components} without attached components",
            "literal terms only", "refs count distinct recorded references",
            "search capped" if self.review.candidate_truncated else "",
        ]
        if raw_only or named_only:
            hidden = "raw" if named_only else "named"
            notes.append(f"hidden {hidden} terms={len(self) - len(rows)}")
            notes.append(f"rows without matching terms={len(self.review) - len(shown_ids)}")
        available = ("term_id", "name", "name_basis", "type", "raw_identifier", "rows",
                     "occurrences", "refs", "review_ids", "flags")
        default = ("name", "type", "rows", "occurrences", "refs")
        selected = select_columns(columns, default, available)
        title = "Raw terms" if raw_only else "Named terms" if named_only else "Ingredients"
        return render_table(
            rows, title=title,
            columns=tuple(dict.fromkeys(("term_id", *selected))),
            default=default, available=available, limit=limit, offset=offset, notes=notes,
        )

    def groups(self, labels: Mapping[int, str]) -> ConditionGroups:
        """Group reports by caller-labelled terms present. Other terms remain in each report.

        Multiple terms can share a tentative label. Each row lacking all selected
        terms stays separate. Repeated occurrences never multiply the row count.
        """
        if not isinstance(labels, Mapping) or not labels:
            raise ValueError("Provide term IDs mapped to nonempty labels")
        tags: dict[int, set[str]] = defaultdict(set)
        for term_id, label in labels.items():
            term = self.get(term_id)
            if not isinstance(label, str) or not label.strip():
                raise ValueError("Use a nonempty string for each term label")
            for row in term.members:
                tags[row.row_id].add(label)
        return self.review.groups(lambda r: tuple(sorted(tags[r.row_id])) or None)


def ingredient_inventory(review: ConditionReview) -> IngredientInventory:
    """Index source occurrences, preserving the original identifier spelling and type."""
    entries: dict[tuple[str, str, str, str], list[IngredientOccurrence]] = defaultdict(list)
    missing = 0
    for row in review:
        report = row.observation.report if row.observation else None
        if not report or not report.components:
            missing += 1
            continue
        for index, c in enumerate(report.components):
            key = (c.name, c.name_basis, c.identifier_type, c.raw_identifier)
            entries[key].append(IngredientOccurrence(row.row_id, index, c))
    terms = tuple(
        IngredientTerm(i, *key, tuple(occurrences),
                       review.select(tuple(dict.fromkeys(o.row_id for o in occurrences))))
        for i, (key, occurrences) in enumerate(entries.items(), 1)
    )
    return IngredientInventory(terms, review, missing)
