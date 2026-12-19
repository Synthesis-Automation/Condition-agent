"""Receipt-backed, occurrence-level review of condition candidates and original reports."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from typing import Any

from .adapters.step_selection import _call
from .conditions import ConditionLead, ConditionQuery, PrecedentCollection
from .precedents import Observation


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

    def brief(self) -> dict[str, Any]:
        """Display this report's ingredients and outcome alongside the separate target screen."""
        lead = self.lead
        obs = self.observation
        report = obs.report if obs else None
        check = self.compatibility or {}
        coverage = check.get("coverage") or {}
        return {
            "observation_id": lead.observation_id, "reference_id": lead.reference_id,
            "source_url": report.source_url if report else None,
            "reaction_smiles": lead.reaction_smiles, "recipe_id": lead.recipe_id,
            "link_status": self.link_status, "source_transfer_blocked": self.source_transfer_blocked,
            "condition_status": obs.condition_status if obs else None,
            "covered": [r.key for r in lead.covered], "missing": [r.key for r in lead.missing],
            "unresolved": [r.key for r in lead.unresolved], "source_only": lead.source_only,
            "outcome_status": report.outcome_status if report else "unverified",
            "yield_pct": report.yield_pct if report else None,
            "measurement_bases": report.measurement_bases if report else (),
            "excluded_by_low_yield": lead.excluded_by_low_yield,
            "ingredients": [(c.name, c.stage_index) for c in report.components] if report else [],
            "unassigned_conditions": report.unassigned_conditions if report else {},
            "stages": report.stages if report else (), "procedure_available": bool(report and report.procedure_text),
            "missing_operating_fields": self.missing_operating_fields,
            "compatibility": check.get("status", "not_checked"),
            "capability_coverage": coverage.get("capability_status"),
            "hard_conflicts": check.get("hard_conflicts", ()),
            "unresolved_requirements": check.get("unresolved_requirements", ()),
            "warnings": self.warnings,
        }


@dataclass(frozen=True)
class ConditionReview:
    """Rows stay in selected order. No aggregation, ranking or positive-only filtering."""

    artifact_ref: str
    search_ref: str
    candidate_truncated: bool
    rows: tuple[ReviewedLead, ...] = field(repr=False)
    _summary: dict[str, Any] = field(repr=False)

    def __iter__(self) -> Iterator[ReviewedLead]:
        return iter(self.rows)

    def __len__(self) -> int:
        return len(self.rows)

    def summary(self) -> dict[str, Any]:
        """Count selected rows by attribution, reported outcome and compatibility status."""
        return {**self._summary, "artifact_ref": self.artifact_ref}


def _restore(
    query: ConditionQuery, pool: PrecedentCollection, ref: str, data: dict[str, Any],
) -> ConditionReview:
    if data["source_ref"] != pool.artifact_ref or data["reaction_smiles"] != query.reaction_smiles:
        raise ValueError("The review does not belong to this search")
    library = query.workspace.precedents()
    records = {r["observation_id"]: r for r in data["records"]}
    rows = []
    for row in data["reviews"]:
        lead = pool.hits[row["position"]]
        record = records.get(lead.observation_id)
        # Preserve incompatible versions in the receipt without attaching their conditions to a hit.
        if row["link_status"] in {"identity_conflict", "ambiguous_observation", "missing_identity",
                                  "outcome_conflict", "unverified_report"}:
            record = None
        rows.append(ReviewedLead(
            lead, Observation.from_record(library, ref, record) if record is not None else None,
            row["link_status"], row["source_transfer_blocked"], row["compatibility"],
            tuple(row["warnings"]), tuple(row["missing_operating_fields"]),
        ))
    summary = {k: v for k, v in data.items() if k not in {"records", "reviews"}}
    return ConditionReview(ref, pool.artifact_ref, pool.candidate_truncated, tuple(rows), summary)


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
    positions = []
    by_id: dict[tuple[str | None, str], list[int]] = {}
    for i, hit in enumerate(pool):
        by_id.setdefault((hit.observation_id, hit.reaction_id), []).append(i)
    for lead in chosen:
        candidates = by_id.get((lead.observation_id, lead.reaction_id), ())
        position = next((i for i in candidates if i not in positions and pool.hits[i] == lead), None)
        if lead.artifact_ref != ref or position is None:
            raise ValueError("Every selected lead must match a distinct row in the same recorded search")
        positions.append(position)
    workspace = query.workspace
    event = workspace.run("review_condition_leads", {"source_ref": ref, "positions": positions})
    payload = workspace.store.read_artifact(event.artifact_ref)
    if payload["execution_status"] != "completed":
        raise RuntimeError(f"Condition review failed ({event.artifact_ref}): {payload.get('error')}")
    return _restore(query, pool, event.artifact_ref, payload["result"])


def resume_review(query: ConditionQuery, ref: str) -> ConditionReview:
    """Reopen recorded reviews using the exact original search without recomputing chemistry."""
    payload = _call(query.workspace.store, ref, {"review_condition_leads"})
    pool = query.resume(payload["arguments"]["source_ref"])
    return _restore(query, pool, ref, payload["result"])
