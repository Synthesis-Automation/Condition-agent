"""Lossless local condition columns and short projections of saved source evidence."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

from condition_registry import CONDITION_RECIPE_COMPONENT_BUCKETS as BUCKETS

from .tables import render_table, table_page

if TYPE_CHECKING:
    from ..condition_reviews import ReviewedLead
    from ..conditions import ConditionLead, _RecordedPool


LEAD_COLUMNS = (
    "id", "source", "level", "context", "similarity", "yield", "flags", "covered", "missing",
    "unresolved", "source_only", "differences", "reaction_smiles", "reference_id", "observation_id",
    "recipe_id", "warnings", "yield_pct", "outcome_status", "measurement_bases",
)
REVIEW_COLUMNS = (
    *LEAD_COLUMNS, "ingredients", "raw_identifiers", "substance_ids", "roles", *BUCKETS,
    "compatibility", "capability", "link_status", "source_transfer_blocked", "condition_status",
    "missing_operating_fields", "temperature_c", "time_h", "source_url",
)


def source_labels(hits: Sequence[ConditionLead]) -> list[str]:
    """Assign short reference handles in first-seen order. Missing references stay unknown."""
    labels: dict[str, str] = {}
    return [labels.setdefault(hit.reference_id, f"S{len(labels) + 1}") if hit.reference_id else "?"
            for hit in hits]


def _outcome(status: str, value: float | None) -> str:
    if status in {"measured", "zero_yield", "low_yield", "at_or_above_threshold"} and value is not None:
        return f"{value:g}%"
    return status


def _lead_fields(lead: ConditionLead, row_id: int, source: str) -> dict[str, Any]:
    flags = []
    if lead.outcome == "unusable":
        flags.append("unusable outcome")
    if lead.excluded_by_low_yield:
        flags.append("low yield excluded")
    if lead.missing:
        flags.append("context missing")
    if lead.unresolved or lead.source_unresolved:
        flags.append("context unresolved")
    if lead.source_only:
        flags.append("extra context")
    if not lead.structurally_comparable and not lead.missing and not lead.unresolved:
        flags.append("not comparable")
    if lead.warnings:
        flags.append("warnings")
    return {
        "id": row_id, "source": source, "level": lead.level, "context": lead.status,
        "similarity": lead.minimum_partner_similarity, "flags": tuple(flags),
        "yield": _outcome(lead.outcome, lead.yield_pct), "yield_pct": lead.yield_pct,
        "measurement_bases": lead.yield_measurement_bases, "outcome_status": lead.outcome,
        "covered": tuple(r.key for r in lead.covered), "missing": tuple(r.key for r in lead.missing),
        "unresolved": tuple(r.key for r in lead.unresolved), "source_only": lead.source_only,
        "differences": lead.differences, "reaction_smiles": lead.reaction_smiles,
        "reference_id": lead.reference_id, "observation_id": lead.observation_id,
        "recipe_id": lead.recipe_id, "warnings": lead.warnings,
    }


def recipe_fields(recipe: Mapping[str, Any]) -> dict[str, Any]:
    """Keep registry buckets separate from reported occurrences. Never align them by position."""
    groups = {key: tuple(c for c in (recipe.get(key) or ()) if isinstance(c, dict))
              for key in BUCKETS if isinstance(recipe.get(key, ()), (list, tuple))}
    components = tuple(c for entries in groups.values() for c in entries)
    return {
        **{key: tuple(c.get("canonical_name") or c.get("raw_identifier") or "?"
                      for c in groups.get(key, ())) for key in BUCKETS},
        "substance_ids": tuple(c.get("substance_id") for c in components),
        "roles": tuple((c.get("primary_role"), c.get("primary_role_confidence"),
                        c.get("role_status")) for c in components),
        "temperature_c": recipe.get("temperature_c"), "time_h": recipe.get("time_h"),
    }


def review_fields(row: ReviewedLead, *, compact: bool = False) -> dict[str, Any]:
    """Project one attributed report without borrowing any unverified indexed outcome."""
    fields = _lead_fields(row.lead, row.row_id, row.source)
    obs = row.observation
    report = obs.report if obs else None
    recipe = obs.recipe if obs and isinstance(obs.recipe, dict) and row.link_status != "invalid_recipe" else {}
    components = report.components if report else ()
    check = row.compatibility or {}
    coverage = (check.get("coverage") or {}).get("capability_status")
    status = check.get("status", "not_checked")
    outcome = report.outcome_status if report else "unverified"
    measured = report.yield_pct if report else None
    flags = []
    if row.source_transfer_blocked or row.link_status != "linked":
        flags.extend(("BLOCKED", row.link_status))
    if status == "conflict" or check.get("hard_conflicts"):
        flags.append("CONFLICT")
    elif status != "no_known_conflict":
        flags.append(f"screen {status}")
    if coverage and coverage != "supported":
        flags.append(f"capability {coverage}")
    if obs and obs.condition_status != "resolved_complete":
        flags.append(obs.condition_status or "identity unknown")
    if report and report.unassigned_conditions:
        flags.append("unassigned fields")
    if (report and report.stages) or "STAGES_RECORDED_NOT_EVALUATED" in row.warnings:
        flags.append("stages unchecked")
    if row.missing_operating_fields:
        flags.append("operating gaps")
    if not components:
        flags.append("no ingredients")
    labels = []
    hidden = 0
    for component in components:
        if compact and component.name_basis == "raw_identifier" and component.identifier_type in {"smiles", "cas"}:
            hidden += 1
        else:
            labels.append(component.name or component.raw_identifier or "?")
    if hidden:
        flags.append(f"+{hidden} raw")
        if not labels:
            labels.append("raw only")
    flags.extend(fields["flags"])
    if row.warnings and "warnings" not in flags:
        flags.append("warnings")
    return {
        **fields, **recipe_fields(recipe), "ingredients": tuple(labels),
        "raw_identifiers": tuple(c.raw_identifier for c in components),
        "yield": _outcome(outcome, measured), "outcome_status": outcome, "yield_pct": measured,
        "measurement_bases": report.measurement_bases if report else (),
        "source_url": report.source_url if report else None, "compatibility": status,
        "capability": coverage, "link_status": row.link_status,
        "source_transfer_blocked": row.source_transfer_blocked,
        "condition_status": obs.condition_status if obs else None,
        "missing_operating_fields": row.missing_operating_fields,
        "warnings": tuple(dict.fromkeys((*row.warnings, *row.lead.warnings))),
        "flags": tuple(flags),
    }


def _display(
    records: list[dict[str, Any]], title: str, default: Sequence[str], available: Sequence[str],
    columns: Sequence[str] | None, limit: int, offset: int, notes: list[str],
) -> str:
    # Aggregate only the displayed rows. Counts for the entire selection stay in notes.
    page = table_page(records, limit, offset)
    if page:
        if columns is None and len(page) > 1:
            for key in ("level", "context"):
                if key in default and all(r[key] == page[0][key] for r in page):
                    notes.append(f"page {key}: {page[0][key]}")
                    default = tuple(c for c in default if c != key)
        if isinstance(columns, Sequence) and "yield" not in columns:
            for record in page:
                status = record["outcome_status"]
                if status not in {"measured", "at_or_above_threshold", "unusable"}:
                    record["flags"] += (status,)
        bases = {r["measurement_bases"] for r in page
                 if r["yield_pct"] is not None and r["outcome_status"] != "unusable"}
        if len(bases) == 1:
            notes.append("yield basis: " + (", ".join(next(iter(bases))) or "unspecified"))
        elif bases and (not isinstance(columns, Sequence) or "measurement_bases" not in columns):
            for record in page:
                if record["yield_pct"] is not None and record["outcome_status"] != "unusable":
                    record["flags"] += ("basis " + (", ".join(record["measurement_bases"]) or "unspecified"),)
        shared = set(page[0]["flags"]).intersection(*(r["flags"] for r in page))
        common = [f for f in page[0]["flags"] if f in shared and not f.startswith("+")]
        if common:
            notes.append("on this page: " + ", ".join(common))
            for record in page:
                record["flags"] = tuple(f for f in record["flags"] if f not in common)
    return render_table(records, title=title, columns=columns, default=default, available=available,
                        limit=limit, offset=offset, notes=notes)


def preview_leads(
    pool: _RecordedPool, columns: Sequence[str] | None, limit: int, offset: int,
) -> str:
    """Preview indexed leads before opening source reports."""
    records = [_lead_fields(hit, i, label)
               for i, (hit, label) in enumerate(zip(pool, source_labels(pool.hits), strict=True), 1)]
    for record in records:
        if record["similarity"] is not None:
            record["similarity"] = round(record["similarity"], 3)
    notes = ["indexed only", "id and S# local to this selection", f"query {pool.query_graph_origin} ({pool.status})"]
    if pool.mapping_recovery:
        notes.append(f"mapping recovery {pool.mapping_recovery.status}")
    if pool.warnings:
        notes.append(f"{len(pool.warnings)} search warnings")
    if pool.candidate_truncated:
        notes.append("search capped")
    return _display(records, "Leads", ("source", "level", "context", "similarity", "yield"),
                    LEAD_COLUMNS, columns, limit, offset, notes)


def preview_reviews(
    rows: Sequence[ReviewedLead], truncated: bool, columns: Sequence[str] | None,
    limit: int, offset: int,
) -> str:
    """Display reports and target-screen limits, keeping omitted raw identifiers discoverable."""
    records = [review_fields(row, compact=True) for row in rows]
    notes = ["review IDs", "source yields", "transfer unproven"]
    if truncated:
        notes.append("search capped")
    for flag in ("BLOCKED", "CONFLICT"):
        count = sum(flag in r["flags"] for r in records)
        if count:
            notes.append(f"{count} {flag}")
    if any(f.startswith("+") for r in table_page(records, limit, offset) for f in r["flags"]):
        notes.append("+raw: see raw_identifiers")
    return _display(records, "Conditions", ("source", "ingredients", "yield"),
                    REVIEW_COLUMNS, columns, limit, offset, notes)
