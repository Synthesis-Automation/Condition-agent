"""Receipt-backed, occurrence-level review of condition candidates and original reports."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Hashable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any, TypeVar

from .adapters.step_selection import _call
from .conditions import ConditionLead, ConditionQuery, PrecedentCollection, _RecordedPool
from .precedents import Observation
from .views.condition_tables import REVIEW_COLUMNS, preview_reviews, review_fields, source_labels
from .views.tables import select_columns

if TYPE_CHECKING:
    from pandas import DataFrame

    from .condition_groups import ConditionGroups
    from .condition_ingredients import IngredientInventory

_Key = TypeVar("_Key", bound=Hashable)


@dataclass(frozen=True)
class ReviewedLead:
    """One indexed lead and its source check. A linked report can be adverse or incomplete."""

    lead: ConditionLead
    observation: Observation | None
    link_status: str
    source_transfer_blocked: bool
    compatibility: dict[str, Any] | None = field(repr=False)
    warnings: tuple[str, ...]
    missing_operating_fields: tuple[str, ...]
    row_id: int
    source: str

    def __repr__(self) -> str:
        return (f"ReviewedLead(id={self.row_id}, source={self.source!r}, link={self.link_status!r}, "
                f"blocked={self.source_transfer_blocked}, screen={self.screen!r})")

    @property
    def screen(self) -> str:
        """Return the target compatibility status separately from the reported outcome."""
        return (self.compatibility or {}).get("status", "not_checked")

    def fields(self) -> dict[str, Any]:
        """Read full local columns, including raw_identifiers, for filtering and export."""
        return review_fields(self)

    def brief(self, *, detailed: bool = False) -> dict[str, Any]:
        """Return source ingredients, outcome and screen. Use detailed=True for full context.

        For exact reactants and products use row.lead.reaction_smiles or row.lead.graph.
        Ingredient pairs retain the reported stage index. The yield belongs to the source.
        """
        lead = self.lead
        obs = self.observation
        report = obs.report if obs else None
        check = self.compatibility or {}
        coverage = check.get("coverage") or {}
        summary = {
            "observation_id": lead.observation_id, "reference_id": lead.reference_id,
            "link_status": self.link_status, "source_transfer_blocked": self.source_transfer_blocked,
            "condition_status": obs.condition_status if obs else None,
            "outcome_status": report.outcome_status if report else "unverified",
            "yield_pct": report.yield_pct if report else None,
            "measurement_bases": report.measurement_bases if report else (),
            "excluded_by_low_yield": lead.excluded_by_low_yield,
            "ingredients": [(c.name, c.stage_index) for c in report.components] if report else [],
            "compatibility": check.get("status", "not_checked"),
            "capability_coverage": coverage.get("capability_status"),
            "hard_conflicts": check.get("hard_conflicts", ()),
            "unresolved_requirements": check.get("unresolved_requirements", ()),
        }
        if not detailed:
            return {"id": self.row_id, "source": self.source, **summary,
                    "flags": review_fields(self)["flags"]}
        return {
            **summary,
            "source_url": report.source_url if report else None,
            "reaction_smiles": lead.reaction_smiles, "recipe_id": lead.recipe_id,
            "covered": [r.key for r in lead.covered], "missing": [r.key for r in lead.missing],
            "unresolved": [r.key for r in lead.unresolved], "source_only": lead.source_only,
            "unassigned_conditions": report.unassigned_conditions if report else {},
            "stages": report.stages if report else (), "procedure_available": bool(report and report.procedure_text),
            "missing_operating_fields": self.missing_operating_fields,
            "warnings": self.warnings,
        }


@dataclass(frozen=True)
class ConditionReview:
    """Inspect review.preview() and expand a displayed row with review.get(id).brief().

    Rows include adverse and unresolved reports. Filter with a predicate or
    pass a subset of the original search to for_leads(). Both preserve
    review row IDs for q.evidence(review.artifact_ref, row_ids).
    """

    artifact_ref: str
    search_ref: str
    candidate_truncated: bool
    rows: tuple[ReviewedLead, ...] = field(repr=False)
    _summary: dict[str, Any] = field(repr=False)

    def __iter__(self) -> Iterator[ReviewedLead]:
        return iter(self.rows)

    def __len__(self) -> int:
        return len(self.rows)

    def __repr__(self) -> str:
        return f"ConditionReview(rows={len(self)}, candidate_truncated={self.candidate_truncated})"

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Page original review IDs. Extra columns include reaction_smiles and raw_identifiers."""
        return preview_reviews(self.rows, self.candidate_truncated, columns, limit, offset)

    def get(self, row_id: int) -> ReviewedLead:
        """Expand a displayed one-based ID if it is in this selection."""
        if type(row_id) is int:
            for row in self:
                if row.row_id == row_id:
                    return row
        raise ValueError(f"No review row with id {row_id!r} in this selection")

    def filter(self, predicate: Callable[[ReviewedLead], bool]) -> ConditionReview:
        """Select locally without changing order, evidence or row IDs."""
        return replace(self, rows=tuple(row for row in self if predicate(row)))

    def select(self, row_ids: Sequence[int]) -> ConditionReview:
        """Select distinct original review IDs in requested order, including an empty selection."""
        if (not isinstance(row_ids, Sequence) or isinstance(row_ids, (str, bytes))
                or any(type(i) is not int for i in row_ids) or len(set(row_ids)) != len(row_ids)):
            raise ValueError("Select distinct one-based review row IDs")
        by_id = {row.row_id: row for row in self}
        try:
            return replace(self, rows=tuple(by_id[i] for i in row_ids))
        except KeyError as exc:
            raise ValueError(f"No review row with id {exc.args[0]} in this selection") from None

    def for_leads(self, selection: PrecedentCollection) -> ConditionReview:
        """Project a site or feature subset from the same search onto already reviewed occurrences."""
        if not isinstance(selection, PrecedentCollection) or selection.artifact_ref != self.search_ref:
            raise ValueError("Select a pool from this review's original search")
        positions = _positions(self.search_ref, tuple(r.lead for r in self), selection.hits)
        return replace(self, rows=tuple(self.rows[i] for i in positions))

    def groups(self, key: Callable[[ReviewedLead], Hashable | None]) -> ConditionGroups:
        """Preview groups and reopen their members. Each None key keeps a separate row."""
        from .condition_groups import group_review

        return group_review(self, key)

    def ingredients(self) -> IngredientInventory:
        """Inspect literal names and raw identifiers after filtering for site relevance.

        Use terms.preview(named_only=True) and terms.preview(raw_only=True). Assign
        your own tentative labels with terms.groups({term_id: label, ...}) to
        compare intact reports by the combinations of selected terms they contain.
        """
        from .condition_ingredients import ingredient_inventory

        return ingredient_inventory(self)

    def counts(self, key: Callable[[ReviewedLead], _Key]) -> Counter[_Key]:
        """Count occurrences by a caller-defined key within this selection."""
        return Counter(key(row) for row in self)

    def group_by(self, key: Callable[[ReviewedLead], _Key]) -> dict[_Key, ConditionReview]:
        """Return a Python dictionary of selections. All None keys share one entry."""
        groups: dict[_Key, list[ReviewedLead]] = {}
        for row in self:
            groups.setdefault(key(row), []).append(row)
        return {k: replace(self, rows=tuple(group)) for k, group in groups.items()}

    def representatives(self, key: Callable[[ReviewedLead], Hashable | None]) -> ConditionReview:
        """Sample the first row per key in input order. Keep every None. No quality ranking."""
        return replace(self, rows=tuple(g.members.rows[0] for g in self.groups(key)))

    def to_dataframe(self, columns: Sequence[str] | None = None) -> DataFrame:
        """Build a local pandas table with unabridged fields and original review IDs."""
        import pandas as pd

        selected = select_columns(columns, REVIEW_COLUMNS, REVIEW_COLUMNS)
        return pd.DataFrame.from_records([row.fields() for row in self], columns=selected)

    def summary(self) -> dict[str, Any]:
        """Count selected rows by attribution, reported outcome and compatibility status."""
        summary = {**self._summary, "artifact_ref": self.artifact_ref}
        ids = {row.lead.observation_id for row in self}
        # A conflicting catalog measurement may exist in the receipt but cannot be
        # attributed to the indexed lead. Count only outcomes attached to this view.
        summary.update(
            reviewed_count=len(self), link_counts=dict(self.counts(lambda row: row.link_status)),
            outcome_counts=dict(self.counts(
                lambda row: row.observation.outcome_status if row.observation else "unverified"
            )),
            compatibility_counts=dict(self.counts(lambda row: row.screen)),
            missing_observation_ids=[i for i in summary["missing_observation_ids"] if i in ids],
        )
        return summary


def _restore(
    query: ConditionQuery, pool: _RecordedPool, ref: str, data: dict[str, Any],
) -> ConditionReview:
    if data["source_ref"] != pool.artifact_ref or data["reaction_smiles"] != query.reaction_smiles:
        raise ValueError("The review does not belong to this search")
    positions = [item["position"] for item in data["reviews"]]
    if (len(positions) != data["reviewed_count"] or any(
            type(i) is not int or not 0 <= i < len(pool) for i in positions)
            or len(set(positions)) != len(positions)):
        raise ValueError("The saved review has invalid search positions")
    library = query.workspace.precedents()
    records = {r["observation_id"]: r for r in data["records"]}
    rows = []
    leads = [pool.hits[i] for i in positions]
    for row, lead, source in zip(data["reviews"], leads, source_labels(leads), strict=True):
        if any(row.get(k) != getattr(lead, k) for k in (
            "observation_id", "reaction_id", "reference_id", "recipe_id",
        )):
            raise ValueError("The saved review row does not match the recorded search lead")
        record = records.get(lead.observation_id)
        # Preserve incompatible versions in the receipt without attaching their conditions to a hit.
        if row["link_status"] in {"identity_conflict", "ambiguous_observation", "missing_identity",
                                  "outcome_conflict", "unverified_report"}:
            record = None
        rows.append(ReviewedLead(
            lead, Observation.from_record(library, ref, record) if record is not None else None,
            row["link_status"], row["source_transfer_blocked"], row["compatibility"],
            tuple(row["warnings"]), tuple(row["missing_operating_fields"]),
            len(rows) + 1, source,
        ))
    summary = {k: v for k, v in data.items() if k not in {"records", "reviews"}}
    return ConditionReview(ref, pool.artifact_ref, pool.candidate_truncated, tuple(rows), summary)


def _positions(
    ref: str, pool: Sequence[ConditionLead], chosen: Sequence[ConditionLead],
) -> list[int]:
    """Verify occurrence identity even when observation IDs repeat or are unavailable."""
    by_id: dict[tuple[str | None, str], list[int]] = {}
    for i, hit in enumerate(pool):
        by_id.setdefault((hit.observation_id, hit.reaction_id), []).append(i)
    positions = []
    used: set[int] = set()
    for lead in chosen:
        candidates = by_id.get((lead.observation_id, lead.reaction_id), ())
        position = next((i for i in candidates if i not in used and pool[i] == lead), None)
        if lead.artifact_ref != ref or position is None:
            raise ValueError("Each selected lead must match a distinct available row from this search")
        positions.append(position)
        used.add(position)
    return positions


def review_selection(
    query: ConditionQuery, selection: PrecedentCollection | ConditionLead | Sequence[ConditionLead],
) -> ConditionReview:
    """Bind all selections to a single saved search, preserving local filter and sort order."""
    if isinstance(selection, PrecedentCollection):
        ref, chosen = selection.artifact_ref, selection.hits
    else:
        chosen = (selection,) if isinstance(selection, ConditionLead) else tuple(selection)
        if not chosen or not all(isinstance(item, ConditionLead) for item in chosen):
            raise ValueError("Select one or more leads from a recorded condition search")
        ref = chosen[0].artifact_ref
    pool = query.resume(ref)
    positions = _positions(ref, pool.hits, chosen)
    workspace = query.workspace
    event = workspace.run("review_condition_leads", {"source_ref": ref, "positions": positions})
    payload = workspace.store.read_artifact(event.artifact_ref)
    if payload["execution_status"] != "completed":
        raise RuntimeError(f"Condition review failed ({event.artifact_ref}): {payload.get('error')}")
    return _restore(query, pool, event.artifact_ref, payload["result"])


def resume_review(query: ConditionQuery, ref: str) -> ConditionReview:
    """Reopen recorded reviews using the exact original search without recomputing chemistry."""
    payload = _call(query.workspace.store, ref, {"review_condition_leads"})
    return restore_review_payload(query, ref, payload)


def restore_review_payload(query: ConditionQuery, ref: str, payload: dict[str, Any]) -> ConditionReview:
    """Join a verified review to its saved search without computing a new query graph."""
    source = payload["arguments"]["source_ref"]
    store = query.workspace.store
    if not any(e.kind == "call" and e.artifact_ref == source for e in store.events(verify_artifacts=False)):
        raise ValueError("A review must link to a recorded search")
    saved = store.read_artifact(source)
    if (saved.get("operation") != "find_condition_precedents" or saved.get("execution_status") != "completed"
            or saved["arguments"].get("reaction_smiles") != query.reaction_smiles):
        raise ValueError("Expected a completed search for this reaction SMILES")
    pool = query._recorded_pool(source, saved["result"])
    positions = payload["arguments"].get("positions")
    expected = list(range(len(pool))) if positions is None else positions
    if expected != [r["position"] for r in payload["result"]["reviews"]]:
        raise ValueError("Saved review order differs from its requested search positions")
    return _restore(query, pool, ref, payload["result"])
