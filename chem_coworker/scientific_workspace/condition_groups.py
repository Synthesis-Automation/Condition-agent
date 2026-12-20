"""Reversible, first-seen groups of already reviewed condition leads."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Hashable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any

from .views.tables import get_row, render_table, select_columns

if TYPE_CHECKING:
    from .condition_reviews import ConditionReview, ReviewedLead


_COUNTS = (
    "measured", "zero", "unreported", "trace", "unusable", "unverified", "adverse",
    "blocked", "link_conflict", "conflict", "uncertain", "warnings",
)
_ID_COLUMNS = ("review_ids", "measured_ids", "unreported_ids", "adverse_ids")
_COLUMNS = ("group_id", "key", "n", "refs", *_ID_COLUMNS, *_COUNTS, "flags")
_DEFAULT = ("key", "n", "refs", "review_ids")


@dataclass(frozen=True)
class ConditionGroup:
    """One caller-defined key and every occurrence in its original review order."""

    group_id: int
    key: Hashable | None = field(repr=False)
    members: ConditionReview

    def fields(self) -> dict[str, Any]:
        """Return full review IDs for attached outcomes and indexed low-yield exclusions."""
        counts: Counter[str] = Counter()
        ids: dict[str, list[int]] = {column: [] for column in _ID_COLUMNS}
        refs: set[str] = set()
        for row in self.members:
            ids["review_ids"].append(row.row_id)
            obs = row.observation
            if obs and obs.report and obs.reference_id:
                refs.add(obs.reference_id)
            outcome = obs.outcome_status if obs else "unverified"
            if outcome in {"measured", "unreported"}:
                ids[f"{outcome}_ids"].append(row.row_id)
            else:
                counts[outcome] += 1
            if obs and outcome == "measured" and obs.yield_pct == 0:
                counts["zero"] += 1
            if row.lead.excluded_by_low_yield:
                ids["adverse_ids"].append(row.row_id)
            counts["blocked"] += row.source_transfer_blocked or row.link_status != "linked"
            counts["link_conflict"] += row.link_status in {"identity_conflict", "outcome_conflict"}
            check = row.compatibility or {}
            capability = (check.get("coverage") or {}).get("capability_status")
            if row.screen == "conflict" or check.get("hard_conflicts"):
                counts["conflict"] += 1
            elif (row.screen != "no_known_conflict" or capability != "supported"
                  or check.get("unresolved_requirements")):
                counts["uncertain"] += 1
            counts["warnings"] += bool(row.warnings or row.lead.warnings or row.missing_operating_fields)
        for name in ("measured", "unreported", "adverse"):
            counts[name] = len(ids[f"{name}_ids"])
        return {
            "group_id": self.group_id, "key": self.key, "n": len(self.members), "refs": len(refs),
            **{name: tuple(values) for name, values in ids.items()},
            **{name: counts[name] for name in _COUNTS},
        }


@dataclass(frozen=True)
class ConditionGroups:
    """Local groups with one-based group IDs, distinct from the original review row IDs."""

    groups: tuple[ConditionGroup, ...] = field(repr=False)
    _review: ConditionReview = field(repr=False)

    def __iter__(self) -> Iterator[ConditionGroup]:
        return iter(self.groups)

    def __len__(self) -> int:
        return len(self.groups)

    @property
    def candidate_truncated(self) -> bool:
        """Retain the search limit warning even for an empty selection."""
        return self._review.candidate_truncated

    @property
    def ungrouped_count(self) -> int:
        """Count individual rows whose key was None."""
        return sum(group.key is None for group in self)

    def ungrouped(self) -> ConditionReview:
        """Return the None-key rows in input order without rerunning the grouping function."""
        rows = tuple(row for group in self if group.key is None for row in group.members)
        return replace(self._review, rows=rows)

    def __repr__(self) -> str:
        return (f"ConditionGroups(groups={len(self)}, ungrouped={self.ungrouped_count}, "
                f"candidate_truncated={self.candidate_truncated})")

    def get(self, group_id: int) -> ConditionReview:
        """Expand a group into its complete review selection with unchanged review IDs."""
        return get_row(self.groups, group_id).members

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
        grouped_only: bool = False,
    ) -> str:
        """Show up to three original review IDs per ID column and keep all cautions."""
        if type(grouped_only) is not bool:
            raise ValueError("grouped_only must be a boolean")
        selected = select_columns(columns, _DEFAULT, _COLUMNS)
        selected = tuple(dict.fromkeys(("group_id", *selected, "refs", "review_ids")))
        records = []
        for group in self:
            if grouped_only and group.key is None:
                continue
            values = group.fields()
            for name in _ID_COLUMNS:
                if name in selected:
                    ids = values[name]
                    values[name] = ", ".join(map(str, ids[:3]))
                    if len(ids) > 3:
                        values[name] += f" +{len(ids) - 3}"
            values["key"] = repr(group.key)
            flags = ["ungrouped"] if group.key is None else []
            flags.extend(f"{k}={values[k]}" for k in _COUNTS if k not in selected and values[k])
            records.append({**values, "flags": " ".join(flags)})
        notes = [
            f"ungrouped={self.ungrouped_count}", "refs count distinct report references, independence unverified",
            "measured includes zero", "adverse counts indexed low/trace exclusions", "transfer unproven",
        ]
        if self.candidate_truncated:
            notes.append("search capped")
        if grouped_only:
            notes.append("ungrouped rows hidden")
        return render_table(
            records, title="Condition groups", columns=selected, default=_DEFAULT,
            available=_COLUMNS, limit=limit, offset=offset, notes=notes,
        )


def group_review(
    review: ConditionReview, key: Callable[[ReviewedLead], Hashable | None],
) -> ConditionGroups:
    """Partition the current selection by exact key. Each None occupies its own slot."""
    positions: dict[Hashable, int] = {}
    buckets: list[tuple[Hashable | None, list[ReviewedLead]]] = []
    for row in review:
        value = key(row)
        index = len(buckets) if value is None else positions.setdefault(value, len(buckets))
        if index == len(buckets):
            buckets.append((value, []))
        buckets[index][1].append(row)
    groups = tuple(
        ConditionGroup(i, value, replace(review, rows=tuple(members)))
        for i, (value, members) in enumerate(buckets, 1)
    )
    return ConditionGroups(groups, review)
