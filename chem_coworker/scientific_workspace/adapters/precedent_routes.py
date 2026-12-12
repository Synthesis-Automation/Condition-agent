"""Bounded observation joins to saved route trees for literature discovery."""

from __future__ import annotations

from pathlib import Path
import sqlite3
from typing import Any
import zlib

from core_retrosynthesis.processed_routes import ProcessedRouteCatalog
from core_retrosynthesis.route_contract import (
    ReactionRouteTree,
    RouteReactionNode,
    iter_molecule_occurrences,
)

_ROUTES_PER_OBSERVATION = 2


def _membership(record: dict[str, Any], observation_id: str) -> dict[str, Any]:
    matches = [
        member for member in record["memberships"]
        if observation_id in member["observation_ids"]
    ]
    if len(matches) != 1:
        return {"join_status": "ambiguous" if matches else "missing"}
    return matches[0]


def observation_context(record: dict[str, Any], observation_id: str) -> dict[str, Any]:
    """Expose immediate dependencies only when the catalog resolves the tree and step."""
    member = _membership(record, observation_id)
    result = {"join_status": member["join_status"], "status": "unresolved"}
    if member["join_status"] != "resolved" or record["status"] != "validated_tree" or not record.get("tree"):
        return result
    tree = ReactionRouteTree.from_dict(record["tree"])
    reactions = [node.reaction for node in iter_molecule_occurrences(tree) if node.reaction]
    matches = [r for r in reactions if r.evidence.source_reaction_id == member["reaction_id"]]
    if len(matches) != 1:
        return {**result, "reason": "nonunique_or_missing_tree_occurrence"}
    current = matches[0]

    def step(reaction: RouteReactionNode) -> dict[str, Any]:
        return {
            "source_reaction_id": reaction.evidence.source_reaction_id,
            "reaction_smiles": reaction.reaction_smiles,
        }

    return {
        **result, "status": "inferred_connectivity", **step(current),
        "position": "route_target" if current is tree.root.reaction else "intermediate",
        "upstream": [step(child.reaction) for child in current.children if child.reaction],
        "downstream": [step(r) for r in reactions if any(c.reaction is current for c in r.children)],
    }


def discover_route_connections(
    search: dict[str, Any], catalog_path: Path | None,
) -> dict[str, Any]:
    """Look up only returned product occurrences and witnessed core constructions."""
    observations = {
        row["observation_id"]: "exact_product_component"
        for row in search["exact_target"]["precedents"]
    }
    for hit in search["hits"]:
        if hit["discovery"]["core_relationship"] == "constructed":
            observations.setdefault(hit["observation_id"], "constructed_core")

    leads: list[dict[str, Any]] = []
    checked: list[str] = []
    truncated: list[str] = []
    summary = {
        "schema_version": "precedent_route_connections.v1",
        "observation_count": len(observations),
        "checked_observation_ids": checked,
        "route_limit_per_observation": _ROUTES_PER_OBSERVATION,
        "truncated_observation_ids": truncated,
        "leads": leads,
        "scope": "Returned exact product components and constructed cores only. "
                 "Inferred source connectivity does not establish a preparation for the requested target.",
    }
    if catalog_path is None:
        return {**summary, "status": "catalog_unavailable"}
    if not observations:
        return {**summary, "status": "no_eligible_observations"}

    catalog = ProcessedRouteCatalog(catalog_path)
    try:
        for observation_id, basis in observations.items():
            route_ids = catalog.routes_for_observation(observation_id)
            if len(route_ids) > _ROUTES_PER_OBSERVATION:
                truncated.append(observation_id)
            for identity in route_ids[:_ROUTES_PER_OBSERVATION]:
                record = catalog.route(identity, include_tree=True)
                member = _membership(record, observation_id)
                lead = {
                    "observation_id": observation_id, "match_basis": basis,
                    "join_status": member["join_status"],
                    "get_routes_args": {"observation_id": observation_id, "include_tree": True,
                                        "limit": _ROUTES_PER_OBSERVATION},
                    **{k: record[k] for k in ("route_id", "status", "unresolved_reason", "connectivity_scope")},
                }
                if record["status"] == "validated_tree" and member["join_status"] == "resolved":
                    tree = record["tree"]
                    lead["route_target_smiles"] = tree["target_smiles"]
                    lead.update({k: tree[k] for k in ("reaction_count", "maximum_depth", "warnings")})
                leads.append(lead)
            checked.append(observation_id)
    except (OSError, sqlite3.Error, ValueError, KeyError, zlib.error) as error:
        # Optional catalog failure must not invalidate the original fragment evidence.
        return {**summary, "status": "catalog_error", "error_type": type(error).__name__}

    # Keep a usable multistep lead visible even when earlier IDs are unresolved.
    leads.sort(key=lambda item: (item.get("reaction_count", 0) <= 1, "reaction_count" not in item))
    return {**summary, "status": "checked"}
