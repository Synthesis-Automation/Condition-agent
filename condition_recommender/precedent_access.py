"""Read individual reports without conflating observations, recipes or reaction IDs."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict
from typing import Any

from .processed_catalog import EXPERIMENT_FIELDS, ProcessedCatalog
from .reported_experiments import inspect_reported_observation


def _locate(
    catalogs: Sequence[ProcessedCatalog], identity: str, fields: tuple[str, ...],
) -> tuple[ProcessedCatalog, dict[str, Any]] | None:
    found = []
    for catalog in catalogs:
        try:
            row = catalog.observation(identity, fields)
        except KeyError as exc:
            if exc.args != (identity,):
                raise
            continue
        found.append((catalog, row))
    if len(found) > 1:
        raise ValueError(f"Observation {identity} is ambiguous across the pinned catalogs")
    return found[0] if found else None


def read_precedent_observations(
    catalogs: Sequence[ProcessedCatalog], observation_ids: list[str],
) -> dict[str, Any]:
    """Hydrate a bounded batch by exact ID. Preserve blocked or unverified reports for review."""
    if (not isinstance(observation_ids, list) or not 1 <= len(observation_ids) <= 100
            or any(not isinstance(i, str) or not i.strip() for i in observation_ids)):
        raise ValueError("Supply 1..100 nonempty observation IDs")
    records, missing = [], []
    fields = (*EXPERIMENT_FIELDS, "condition_status", "condition_stage_status", "warnings")
    for identity in dict.fromkeys(observation_ids):
        found = _locate(catalogs, identity, fields)
        if found is None:
            missing.append(identity)
            continue
        catalog, row = found
        reference_id = row.get("reference_id")
        reference = catalog.references([reference_id]).get(reference_id, {}) if reference_id else {}
        reaction = row.get("reaction_smiles") or ""
        report = None
        warnings = list(row.get("warnings") or ())
        try:
            report = inspect_reported_observation(row, reference, reaction_smiles=reaction)
        except ValueError as exc:
            # Keep the indexed structure and raw linkage. Never assign its measurement to
            # a conflicting representation of the substrate or product.
            warnings.extend(("EXACT_SOURCE_MATERIALS_UNVERIFIED", str(exc)))
        if report:
            warnings.extend(report.warnings)
        records.append({
            "catalog_id": catalog.catalog_id, "primary_catalog": catalog is catalogs[0],
            "observation_id": identity, "reaction_id": row.get("reaction_id"),
            "reaction_smiles": reaction, "reference_id": reference_id,
            "source_dataset": row.get("source_dataset"), "admission_tier": row.get("admission_tier"),
            "chemistry_status": row.get("chemistry_status"), "condition_status": row.get("condition_status"),
            "condition_stage_status": row.get("condition_stage_status"),
            "recipe_id": row.get("resolved_recipe_id") or (row.get("resolved_recipe") or {}).get("recipe_id"),
            "resolved_recipe": row.get("resolved_recipe"),
            "reported": asdict(report) if report else None,
            "source_transfer_blocked": report is None or report.source_transfer_blocked,
            "warnings": tuple(dict.fromkeys(warnings)),
        })
    return {
        "schema_version": "precedent_observations.v1", "scope": "exact_observation_ids",
        "records": records, "missing_observation_ids": missing, "returned_count": len(records),
        "experimental_feasibility": "not_established",
    }


def related_experiments(
    catalogs: Sequence[ProcessedCatalog], observation_id: str, limit: int,
) -> dict[str, Any]:
    """Find other observations sharing a source reference, including rejected records."""
    if not isinstance(observation_id, str) or not observation_id.strip():
        raise ValueError("Supply a nonempty observation ID")
    if type(limit) is not int or not 1 <= limit <= 100:
        raise ValueError("limit must be an integer between 1 and 100")
    found = _locate(catalogs, observation_id, ("reference_id",))
    if found is None:
        raise KeyError(observation_id)
    catalog, row = found
    reference = row.get("reference_id")
    hits, truncated = [], False
    if reference:
        siblings, truncated = catalog.reference_reactions(reference, limit=limit + 1)
        hits = [{"observation_id": oid, "reaction_smiles": smiles, "reference_id": reference}
                for oid, smiles in siblings if oid != observation_id]
        truncated |= len(hits) > limit
    return {
        "schema_version": "reference_observations.v1", "catalog_id": catalog.catalog_id,
        "scope": "shared_reference_only", "status": "searched" if reference else "missing_reference",
        "reference_id": reference, "hits": hits[:limit], "truncated": truncated,
        "returned_count": min(limit, len(hits)),
    }
