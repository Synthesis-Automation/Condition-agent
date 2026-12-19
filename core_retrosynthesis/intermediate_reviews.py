"""Bind original-product reviews to individual observations in an indexed preparation."""

from __future__ import annotations

from collections import defaultdict
from typing import Any
from urllib.parse import urlsplit

from condition_recommender.conversion.source_evidence import structural_search_exclusions
from condition_recommender.processed_catalog import ProcessedCatalog
from condition_recommender.reported_experiments import inspect_reported_observation


_Record = dict[str, Any]
_FIELDS = frozenset({"observation_id", "reaction_smiles", "url", "locator", "observed", "verdict"})
_MAX_REVIEWS = 240


def _document(url: str) -> tuple[str, str, str]:
    """Permit a page fragment while keeping the publication, path and query bound."""
    parsed = urlsplit(url)
    if (parsed.scheme not in ("http", "https") or not parsed.hostname or parsed.username is not None
            or "\\" in url or any(c.isspace() or not c.isprintable() for c in url)):
        raise ValueError("Provide an HTTP(S) publication URL without credentials")
    return parsed.netloc.lower(), parsed.path.rstrip("/"), parsed.query


def index_reviews(reviews: list[_Record] | None) -> dict[str, list[_Record]]:
    """Validate reviewer input without treating a free-text assertion as a graph observation."""
    if reviews is None:
        return {}
    if not isinstance(reviews, list) or len(reviews) > _MAX_REVIEWS:
        raise ValueError(f"Supply a list of up to {_MAX_REVIEWS} source reviews")
    by_id: dict[str, list[_Record]] = defaultdict(list)
    for review in reviews:
        if not isinstance(review, dict) or set(review) != _FIELDS:
            raise ValueError("Each review needs observation_id, reaction_smiles, url, locator, observed and verdict")
        for field in sorted(_FIELDS):
            value = review[field]
            if not isinstance(value, str) or not value.strip() or len(value) > 12000:
                raise ValueError(f"Supply a nonempty {field} up to 12000 characters")
        _document(review["url"])
        if review["verdict"] not in ("confirmed", "contradicted", "uncertain"):
            raise ValueError("Use confirmed, contradicted or uncertain for verdict")
        group = by_id[review["observation_id"]]
        if review not in group:
            group.append(dict(review))
    return dict(by_id)


def inspect_preparation_step(
    step: _Record, catalog: ProcessedCatalog, references: dict[str, _Record],
) -> _Record:
    """Keep the original map and check the whole deposited reaction and target assay."""
    oid = step["observation_id"]
    row = catalog.observation(oid)
    problems = list(structural_search_exclusions(row))
    if row.get("reference_id") != step["reference_id"]:
        problems.append("source_reference_conflict")
    if row.get("admission_tier") not in {"verified", "review"}:
        problems.append("unqualified_admission")
    try:
        observation = inspect_reported_observation(
            row, references.get(step["reference_id"], {}), reaction_smiles=step["reaction_smiles"],
        )
    except ValueError:
        # Keep the deposited lead visible. It cannot provide graph or source support.
        return {"source_url": None, "source_reaction_smiles": None, "source_locator": {},
                "gap_reasons": sorted(set(problems + ["source_material_conflict"]))}
    if observation.source_transfer_blocked:
        problems.append("source_transfer_blocked")
    if (observation.outcome_status in {"trace", "unusable"} or observation.yield_pct == 0
            or row.get("yield_pct") == 0 or row.get("outcome_status") in {"reported_trace", "invalid"}):
        problems.append("adverse_or_unresolved_outcome")
    if not observation.source_url:
        problems.append("unresolved_publication")
    procedure = observation.procedure_text or ""
    return {
        "source_url": observation.source_url, "source_locator": observation.source_locator,
        "source_reaction_smiles": observation.reaction_smiles, "outcome_status": observation.outcome_status,
        "yield_pct": observation.yield_pct, "measurement_bases": list(observation.measurement_bases),
        "source_warnings": list(observation.warnings), "procedure_excerpt": procedure[:600] or None,
        "procedure_truncated": len(procedure) > 600, "gap_reasons": sorted(set(problems)),
    }


def review_preparations(
    cards: list[_Record], evidence_catalog: ProcessedCatalog, reviews: dict[str, list[_Record]],
) -> list[_Record]:
    """Annotate fresh search cards. Return stale or misattributed claims without reassigning them."""
    steps = [step for card in cards for step in card["steps"]]
    references = evidence_catalog.references(s["reference_id"] for s in steps if s["reference_id"])
    details: dict[str, _Record] = {}
    unmatched = {oid: list(entries) for oid, entries in reviews.items()}
    for step in steps:
        oid = step["observation_id"]
        if oid not in details:
            details[oid] = inspect_preparation_step(step, evidence_catalog, references)
        step.update(details[oid])
        accepted = []
        for review in reviews.get(oid, ()):
            if review["reaction_smiles"] != step["reaction_smiles"]:
                continue
            if step["source_url"] and _document(review["url"]) != _document(step["source_url"]):
                continue
            if not step["source_url"] and review["verdict"] == "confirmed":
                continue
            accepted.append(review)
            if review in unmatched[oid]:
                unmatched[oid].remove(review)
        verdicts = {v["verdict"] for v in accepted}
        step["reviews"] = accepted
        step["review_status"] = ("conflicting" if len(verdicts) > 1 else
                                 next(iter(verdicts)) if verdicts else "unreviewed")
    return [v for entries in unmatched.values() for v in entries]
