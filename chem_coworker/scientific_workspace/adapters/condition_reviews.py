"""Join a selection from a saved condition search to exact source observations."""

from __future__ import annotations

from collections import Counter
from typing import TYPE_CHECKING, Any

from .step_selection import _call

if TYPE_CHECKING:
    from .operations import ScientificOperations


def review_saved_leads(
    operations: ScientificOperations, source_ref: str, positions: list[int] | None,
) -> dict[str, Any]:
    """Resolve positions against the saved search. No caller-supplied recipe or graph is used."""
    from condition_recommender.condition_lead_review import review_condition_leads

    payload = _call(operations.store, source_ref, {"find_condition_precedents"})
    search = payload["result"]
    reaction = payload["arguments"]["reaction_smiles"]
    if reaction != search.get("reaction_smiles"):
        raise ValueError("The recorded query and search result disagree")
    pool = search["hits"]
    if positions is None:
        positions = list(range(len(pool)))
    if (not isinstance(positions, list) or len(positions) > len(pool)
            or any(type(i) is not int or not 0 <= i < len(pool) for i in positions)
            or len(set(positions)) != len(positions)):
        raise ValueError("Use unique zero-based positions from the recorded search")
    leads = [pool[i] for i in positions]
    identities = list(dict.fromkeys(hit["observation_id"] for hit in leads if hit.get("observation_id")))
    records, missing = [], []
    for offset in range(0, len(identities), 100):
        page = operations.read_precedent_observations(identities[offset:offset + 100])
        records.extend(page["records"])
        missing.extend(page["missing_observation_ids"])
    rows = review_condition_leads(reaction, leads, records)
    for position, row in zip(positions, rows, strict=True):
        row["position"] = position
    return {
        "schema_version": "condition_lead_review.v1", "source_ref": source_ref,
        "reaction_smiles": reaction, "scope": "selected_observations_in_saved_search",
        "pool_count": len(pool), "candidate_count": search["candidate_count"],
        "candidate_truncated": search["candidate_truncated"], "reviewed_count": len(rows),
        "link_counts": dict(Counter(row["link_status"] for row in rows)),
        "outcome_counts": dict(Counter(row["reported_outcome_status"] or "unverified" for row in rows)),
        "compatibility_counts": dict(Counter(
            (row["compatibility"] or {}).get("status", "not_checked") for row in rows
        )),
        "missing_observation_ids": missing, "records": records, "reviews": rows,
        "warnings": search["warnings"], "experimental_feasibility": "not_established",
    }
