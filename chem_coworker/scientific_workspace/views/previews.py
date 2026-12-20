"""Dispatch recorded artifacts to the same projections used for interactive results."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING

from .compact_calls import render_call

if TYPE_CHECKING:
    from ..workspace import ScientificWorkspace


def preview_artifact(
    workspace: ScientificWorkspace, ref: str, *, columns: Sequence[str] | None, limit: int, offset: int,
) -> str:
    """Load verified evidence only, without retrieving new observations or rerunning a check."""
    events = workspace.store.events(verify_artifacts=False)
    event = next((e for e in events if e.artifact_ref == ref), None)
    if event is None:
        raise ValueError("Preview requires a recorded artifact reference")
    payload = workspace.store.read_artifact(ref)
    if not isinstance(payload, dict):
        raise ValueError("Preview requires a structured artifact")
    op = payload.get("operation")
    result = payload.get("result")
    if event.kind == "call" and payload.get("execution_status") == "completed" and isinstance(result, dict):
        if op in {"review_condition_leads", "find_condition_precedents"}:
            from ..condition_reviews import restore_review_payload

            if op == "review_condition_leads":
                query = workspace.conditions(result["reaction_smiles"])
                collection = restore_review_payload(query, ref, payload)
            else:
                query = workspace.conditions(payload["arguments"]["reaction_smiles"])
                collection = query._recorded_pool(ref, result)
            return collection.preview(columns=columns, limit=limit, offset=offset)
        if op in {"check_materials", "check_recipe_materials", "search_materials"}:
            from ..materials import MaterialBatch, MaterialMatches

            data = {**result, "artifact_ref": ref, "unpinned_indexes": tuple(result["unpinned_indexes"])}
            matches = MaterialMatches.from_dict(data) if op == "search_materials" else MaterialBatch.from_result(data)
            return matches.preview(columns=columns, limit=limit, offset=offset)
        if op == "inspect_route_inputs":
            from ..material_routes import RouteMaterials

            return RouteMaterials.from_result(ref, result).preview(columns=columns, limit=limit, offset=offset)
        if op == "read_precedent_observations":
            from ..precedents import Observation, ObservationSet

            library = workspace.precedents()
            rows = tuple(Observation.from_record(library, ref, r) for r in result["records"])
            observations = ObservationSet(rows, (ref,), tuple(result["missing_observation_ids"]))
            return observations.preview(columns=columns, limit=limit, offset=offset)
        if op in {"find_related_experiments", "find_molecule_occurrences", "search_fragment_precedents",
                  "find_synthesis_precedents", "lookup_reported_experiments", "get_observations",
                  "get_precedents", "inspect_condition_precedents", "inspect_step_precedents", "get_routes"}:
            return workspace.precedents().from_search(ref).preview(columns=columns, limit=limit, offset=offset)
    return render_call(payload, columns=columns, limit=limit, offset=offset)
