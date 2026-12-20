"""Navigate immediate source-route neighbors without turning inferred links into observations."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from condition_recommender.reported_experiments import experiment_query

from .views.tables import get_row, render_table

if TYPE_CHECKING:
    from .precedents import Observation
    from .workspace import ScientificWorkspace


@dataclass(frozen=True)
class Neighbor:
    """A route step and, only for a unique graph-checked join, its observation."""

    reaction_smiles: str
    route_id: str
    source_reaction_id: str
    status: str
    connectivity_scope: str
    artifact_ref: str
    observation: Observation | None = field(repr=False)
    inferred: bool = True

    @property
    def observation_id(self) -> str | None:
        """Only verified source steps have an assigned observation."""
        return self.observation.observation_id if self.observation else None

    @property
    def observation_ref(self) -> str | None:
        """Receipt for the graph-checked observation, distinct from the route receipt."""
        return self.observation.artifact_ref if self.observation else None

    @property
    def source_transfer_blocked(self) -> bool | None:
        """Preserve the originating observation's condition-transfer restrictions."""
        return self.observation.source_transfer_blocked if self.observation else None


@dataclass(frozen=True)
class NeighborPage:
    """Inferred route links. Inspect .preview() and .get(1).observation, which can be None.

    Pass .next_offset to upstream() or downstream() to fetch more routes when available.
    Each route can contribute several links. Preview offsets count links within this page.
    """

    direction: str
    status: str
    offset: int
    limit: int
    total: int | None = None
    next_offset: int | None = None
    artifact_ref: str | None = None
    links: tuple[Neighbor, ...] = ()
    warnings: tuple[str, ...] = ()
    observation_refs: tuple[str, ...] = ()

    def __iter__(self) -> Iterator[Neighbor]:
        return iter(self.links)

    def __len__(self) -> int:
        return len(self.links)

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> Neighbor:
        """Return the saved link by its one-based ID within this page."""
        return get_row(self.links, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Page over saved links. Route pagination is separate from row selection."""
        rows = [{
            "id": i, "route_id": link.route_id, "source_reaction_id": link.source_reaction_id,
            "observation_id": link.observation_id, "reaction_smiles": link.reaction_smiles,
            "status": link.status, "connectivity_scope": link.connectivity_scope,
            "flags": ("unlinked" if not link.observation else
                      "transfer blocked" if link.source_transfer_blocked else ""),
        } for i, link in enumerate(self, 1)]
        notes = ["Inferred connectivity only.", f"Route offset={self.offset}, next_offset={self.next_offset}"]
        if self.warnings:
            notes.append(f"{len(self.warnings)} warning(s)")
        return render_table(
            rows, title=f"{self.direction} ({self.status})", columns=columns, limit=limit, offset=offset,
            default=("route_id", "source_reaction_id", "observation_id", "status"),
            available=("id", "route_id", "source_reaction_id", "observation_id", "reaction_smiles",
                       "status", "connectivity_scope", "flags"), notes=notes,
        )


def _materials_match(first: str, second: str) -> bool:
    """Compare both directed material multisets, including enhanced stereo."""
    try:
        left, right = experiment_query(first), experiment_query(second)
    except ValueError:
        return False
    return (
        left.materials == right.materials
        and "SUPPLIED_MAPPING_CONFLICT" not in left.warnings + right.warnings
    )


def _membership(route: dict[str, Any], step: dict[str, Any]) -> tuple[str | None, str]:
    """A source alias must resolve in both directions within this particular route."""
    members = route["memberships"]
    matches = [m for m in members if m["reaction_id"] == step["source_reaction_id"]]
    if len(matches) != 1:
        return None, "ambiguous_membership" if matches else "missing_membership"
    member = matches[0]
    if member["join_status"] != "resolved":
        return None, member["join_status"]
    ids = member["observation_ids"]
    if len(ids) != 1 or sum(ids[0] in m["observation_ids"] for m in members) != 1:
        return None, "ambiguous_membership"
    if member.get("structural_disposition", "structural_precedent") != "structural_precedent":
        return None, "excluded_structure"
    return ids[0], "resolved"


def _verified_status(step: dict[str, Any], row: Observation | None) -> str:
    """A route graph must agree with the exact source observation and its report."""
    if row is None:
        return "missing_observation"
    if not row.primary_catalog:
        return "supplemental_observation"
    if row.reaction_id != step["source_reaction_id"]:
        return "reaction_id_mismatch"
    if not _materials_match(step["reaction_smiles"], row.reaction_smiles):
        return "reaction_graph_mismatch"
    if row.report is None:
        return "unverified_source_materials"
    return "inferred_connectivity"


def _call(
    workspace: ScientificWorkspace, name: str, arguments: dict[str, Any], source_ref: str,
) -> tuple[str, dict[str, Any]]:
    event = workspace.run(name, arguments, evidence_refs=(source_ref,))
    saved = workspace.store.read_artifact(event.artifact_ref)
    if saved["execution_status"] != "completed":
        message = saved.get("error", {}).get("message", saved["execution_status"])
        raise RuntimeError(f"{name} failed ({event.artifact_ref}): {message}")
    return event.artifact_ref, saved["result"]


def neighbors(
    workspace: ScientificWorkspace, observation: Observation, direction: str, *,
    offset: int = 0, limit: int = 10,
) -> NeighborPage:
    """Inspect one page of upstream or downstream links from recorded route trees.

    A source observation may occur in multiple routes. Identities are checked per
    route, never inferred from shared reaction IDs or a similar product alone.
    """
    if direction not in ("upstream", "downstream"):
        raise ValueError("direction must be upstream or downstream")
    if type(offset) is not int or offset < 0 or type(limit) is not int or not 1 <= limit <= 20:
        raise ValueError("Supply a nonnegative route offset and limit between 1 and 20")
    if not observation.primary_catalog:
        return NeighborPage(direction, "catalog_unavailable", offset, limit,
                            warnings=("supplemental_observation",))
    if observation.report is None:
        return NeighborPage(direction, "unresolved", offset, limit,
                            warnings=("unverified_source_materials",))
    artifacts = workspace.store.manifest["baseline"]["artifacts"]
    missing = tuple(k for k in ("route_catalog", "evidence_catalog")
                    if artifacts.get(k, {}).get("status") != "present")
    if missing:
        return NeighborPage(direction, "catalog_unavailable", offset, limit, warnings=missing)

    seed = observation.observation_id
    ref, page = _call(workspace, "get_routes", {
        "observation_id": seed, "include_tree": True, "offset": offset, "limit": limit,
    }, observation.artifact_ref)
    warnings = [f"{rid}:missing_route" for rid in page["missing_route_ids"]]
    pending = []
    for route in page["records"]:
        context = route["observation_context"]
        if context["status"] != "inferred_connectivity":
            join = context["join_status"]
            reason = context.get("reason") or route.get("unresolved_reason") or (
                join if join != "resolved" else "unresolved_connectivity"
            )
            warnings.append(f"{route['route_id']}:{reason}")
            continue
        source_id, join = _membership(route, context)
        if source_id != seed:
            reason = join if source_id is None else "mismatch"
            warnings.append(f"{route['route_id']}:seed_{reason}")
            continue
        if observation.reaction_id != context["source_reaction_id"]:
            warnings.append(f"{route['route_id']}:seed_reaction_id_mismatch")
            continue
        if not _materials_match(observation.reaction_smiles, context["reaction_smiles"]):
            warnings.append(f"{route['route_id']}:seed_graph_mismatch")
            continue
        for step in context[direction]:
            identity, status = _membership(route, step)
            pending.append((route, step, identity, status))

    ids = [oid for _, _, oid, _ in pending if oid is not None]
    observations = workspace.precedents().get_observations(ids, evidence_refs=(ref,))
    rows = {row.observation_id: row for row in observations}

    links = []
    for route, step, identity, status in pending:
        row = rows.get(identity) if identity is not None else None
        if identity is not None:
            status = _verified_status(step, row)
        verified = row if status == "inferred_connectivity" else None
        links.append(Neighbor(
            observation=verified,
            reaction_smiles=verified.reaction_smiles if verified else step["reaction_smiles"],
            route_id=route["route_id"], source_reaction_id=step["source_reaction_id"],
            status=status, connectivity_scope=route["connectivity_scope"], artifact_ref=ref,
        ))
    status = "checked" if page["total"] else "no_routes"
    if warnings or any(link.observation_id is None for link in links):
        status = "partial" if any(link.observation_id is not None for link in links) else "unresolved"
    return NeighborPage(
        direction, status, offset, limit, page["total"], page["next_offset"],
        ref, tuple(links), tuple(warnings), observations.artifact_refs,
    )
