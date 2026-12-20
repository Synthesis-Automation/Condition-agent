"""Composable, recorded precedent searches shared by synthesis and condition workflows."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property
from typing import TYPE_CHECKING, Any

from reactive_taxonomy.reaction_graph import ReactionGraph, build_reaction_graph

from .precedents import Observation, ObservationSet, _source_flags
from .views.precedent_ids import compact_ids
from .views.tables import get_row, render_table

if TYPE_CHECKING:
    from .conditions import ConditionLead, PrecedentCollection
    from .workspace import ScientificWorkspace

_MATCH_FIELDS = (
    "id", "observation_id", "reaction_id", "reference_id", "reaction_smiles", "recipe_id",
    "matched_side", "component_index", "matched_molecule_smiles", "bond_evidence", "level",
    "outcome_status", "yield_pct", "measurement_bases", "link_scope", "warnings", "flags",
    "route_id", "route_status", "join_status", "unresolved_reason",
)


@dataclass(frozen=True)
class PrecedentMatch:
    """Inspect .details locally. Accessing .observation requests a linked source record."""

    library: PrecedentLibrary = field(repr=False, compare=False)
    artifact_ref: str
    observation_id: str | None
    reaction_id: str | None
    reference_id: str | None
    bond_evidence: str | None
    details: dict[str, Any] = field(repr=False)
    condition_lead: bool = field(default=False, kw_only=True)

    def _check_link(self, observation: Observation) -> None:
        if (self.observation_id != observation.observation_id
                or (self.reaction_id and self.reaction_id != observation.reaction_id)
                or (self.reference_id and self.reference_id != observation.reference_id)
                or (self.details.get("catalog_id") and self.details["catalog_id"] != observation.catalog_id)):
            raise ValueError(f"Conflicting source identities for {self.observation_id}")
        if self.condition_lead:
            from condition_recommender.reported_experiments import experiment_query

            expected = experiment_query(self.details["reaction_smiles"]).materials
            actual = experiment_query(observation.reaction_smiles).materials
            if expected != actual or self.details.get("recipe_id") != observation.recipe_id:
                raise ValueError(f"Conflicting materials or recipe for {self.observation_id}")

    @cached_property
    def observation(self) -> Observation:
        """Read a single observation on demand. Prefer page.observations() for multiple hits."""
        if not self.observation_id:
            raise ValueError("This match has no observation ID")
        record = self.library.get_observation(self.observation_id, evidence_refs=(self.artifact_ref,))
        self._check_link(record)
        return record


@dataclass(frozen=True)
class SearchPage:
    """Inspect matches with .preview() and .get(1). Row IDs start at 1 in each selection.

    Multiple matches can point to one observation. Use .observations() to fetch
    distinct source records. Check .truncated for limits on the original search.
    """

    library: PrecedentLibrary = field(repr=False, compare=False)
    artifact_ref: str
    operation: str
    status: str
    truncated: bool
    next_offset: int | None
    hits: tuple[PrecedentMatch, ...] = field(repr=False)
    metadata: dict[str, Any] = field(repr=False)

    def __iter__(self) -> Iterator[PrecedentMatch]:
        return iter(self.hits)

    def __len__(self) -> int:
        return len(self.hits)

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> PrecedentMatch:
        """Return a one-based match without reading its observation."""
        return get_row(self.hits, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Page over saved matches. Request observation_id and reference_id for full IDs."""
        rows = []
        for i, hit in enumerate(self, 1):
            data = hit.details
            report = data.get("reported") or {}
            record = data.get("record") or {}
            flags = _source_flags(data.get("source_transfer_blocked", report.get("source_transfer_blocked")),
                                  data.get("warnings") or report.get("warnings") or ())
            if not hit.observation_id:
                flags.append("unlinked")
            if data.get("structurally_comparable") is False:
                flags.append("not comparable")
            if data.get("excluded_by_low_yield"):
                flags.append("low yield excluded")
            if data.get("link_scope"):
                flags.append(data["link_scope"])
            rows.append({
                **{name: data.get(name) for name in _MATCH_FIELDS},
                "id": i, "observation_id": hit.observation_id, "reaction_id": hit.reaction_id,
                "reference_id": hit.reference_id, "bond_evidence": hit.bond_evidence,
                "matched_side": data.get("matched_side") or data.get("matched_sides") or data.get("side"),
                "reaction_smiles": data.get("reaction_smiles") or record.get("reaction_smiles"),
                "outcome_status": data.get("outcome_status") or data.get("outcome") or report.get("outcome_status"),
                "yield_pct": data.get("yield_pct", report.get("yield_pct")),
                "measurement_bases": data.get(
                    "measurement_bases", data.get("yield_measurement_bases") or report.get("measurement_bases"),
                ),
                "flags": ", ".join(flags),
            })
        notes = ["Matches may repeat observations. Condition transfer is unverified."]
        if self.truncated:
            notes.append(f"Search truncated. next_offset={self.next_offset}")
        if self.metadata.get("scope"):
            notes.append(str(self.metadata["scope"]))
        for key in ("warnings", "missing_observation_ids"):
            if self.metadata.get(key):
                notes.append(f"{key}={len(self.metadata[key])}")
        default = ["observation_id", "reference_id"]
        default.extend(key for key in ("matched_side", "bond_evidence", "level", "outcome_status", "yield_pct")
                       if any(row[key] is not None for row in rows))
        if len(default) == 2:
            default.append("reaction_smiles")
        if self.operation == "get_routes":
            default = ["route_id", "route_status", "reaction_id", "observation_id"]
            notes.extend(self.metadata.get("route_notes", ()))
        compact_ids(rows, default, notes, columns)
        return render_table(
            rows, title=f"{self.operation} ({self.status})", columns=columns, limit=limit, offset=offset,
            default=default, available=(*_MATCH_FIELDS, "source"), notes=notes,
        )

    def filter(self, predicate: Callable[[PrecedentMatch], bool]) -> SearchPage:
        """Select matches locally and renumber rows. The original search scope stays attached."""
        return replace(self, hits=tuple(hit for hit in self if predicate(hit)))

    def observations(self) -> ObservationSet:
        """Fetch distinct observations in first-match order. All matches need an observation_id.

        For a mixed page, use page.filter(lambda hit: bool(hit.observation_id)).observations().
        Check the result's .missing_ids for IDs absent from the source catalog.
        """
        if any(not hit.observation_id for hit in self):
            raise ValueError("Some matches lack observation IDs. Select linked matches explicitly.")
        selected = self.library.get_observations(
            [hit.observation_id for hit in self if hit.observation_id],
            evidence_refs=(self.artifact_ref,),
        )
        by_id = {obs.observation_id: obs for obs in selected}
        for hit in self:
            if hit.observation_id in by_id:
                hit._check_link(by_id[hit.observation_id])
        return replace(selected, search_ref=self.artifact_ref, truncated=self.truncated)


def _resolved_member(member: dict[str, Any]) -> bool:
    return member["join_status"] == "resolved" and len(member["observation_ids"]) == 1


def _route_notes(data: dict[str, Any]) -> list[str]:
    """Keep route-level gaps visible even if no membership can link to an observation."""
    routes = data["records"]
    notes = ["Resolved memberships only. Route connectivity is inferred."]
    omitted = Counter(
        m["join_status"] if m["join_status"] != "resolved" else "nonunique"
        for route in routes for m in route["memberships"] if not _resolved_member(m)
    )
    if omitted:
        notes.append("Omitted memberships " + ", ".join(f"{key}={n}" for key, n in omitted.items()))
    unresolved = [r["route_id"] for r in routes if r.get("status") == "unresolved"
                  or (r.get("observation_context") or {}).get("status") == "unresolved"]
    for label, ids in (("Unresolved routes or links", unresolved), ("Missing routes", data.get("missing_route_ids"))):
        if ids:
            notes.append(f"{label} ({len(ids)}) " + ", ".join(ids))
    return notes


def _search_rows(operation: str, data: dict[str, Any]) -> list[dict[str, Any]]:
    if operation in {"find_condition_precedents", "find_related_experiments",
                     "find_molecule_occurrences", "search_fragment_precedents"}:
        return data.get("hits", [])
    if operation == "find_synthesis_precedents":
        return [*data.get("exact_target", {}).get("precedents", []), *data.get("hits", [])]
    if operation in {"lookup_reported_experiments", "get_observations",
                     "read_precedent_observations", "get_precedents"}:
        return data["records"]
    if operation == "inspect_condition_precedents":
        return [row["observation"] for row in data["precedents"]]
    if operation == "inspect_step_precedents":
        return [
            {**row, "link_scope": match["experimental_link_scope"]}
            for match in data["precedents"] for row in match["observations"]
        ]
    if operation == "get_routes":
        return [
            {"observation_id": m["observation_ids"][0], "reaction_id": m["reaction_id"],
             "route_id": route["route_id"], "join_status": m["join_status"],
             "route_status": route.get("status"), "unresolved_reason": route.get("unresolved_reason"),
             "link_scope": "catalog_membership_only_graph_unchecked"}
            for route in data["records"] for m in route["memberships"]
            if _resolved_member(m)
        ]
    raise ValueError(f"{operation} is not a supported observation search")


@dataclass(frozen=True)
class PrecedentLibrary:
    """Search the workspace's indexed reactions and read original source observations.

    Start with page = w.precedents().find_transformation(reaction_smiles).
    Print page.preview() and inspect page.get(1).details when there are matches.
    Use find_molecule() for one component or get_observation() for a known source ID.
    """

    workspace: ScientificWorkspace = field(repr=False)

    def prepare(self, timeout_seconds: int = 120) -> dict[str, Any]:
        """Load the existing fragment index once in this persistent workspace session."""
        ref = self._run("prepare_precedent_search", {"timeout_seconds": timeout_seconds})
        return {**self._read(ref)[1], "artifact_ref": ref}

    @staticmethod
    def reaction(reaction_smiles: str) -> ReactionGraph:
        """Inspect a supplied reaction locally without a corpus lookup."""
        return build_reaction_graph(reaction_smiles)

    def _read(self, ref: str) -> tuple[str, dict[str, Any]]:
        call = self.workspace.store.read_artifact(ref)
        status = call.get("execution_status")
        operation = call.get("operation")
        result = call.get("result") or {}
        if status == "timed_out" and operation in {"search_fragment_precedents", "find_synthesis_precedents"}:
            return operation, {**result, "search_status": "timed_out", "truncated": True}
        if status != "completed" or not operation:
            message = call.get("error", {}).get("message", status)
            raise RuntimeError(f"Cannot use {operation} ({ref}): {message}")
        return operation, result

    def _run(
        self, name: str, arguments: dict[str, Any], evidence_refs: tuple[str, ...] = (),
    ) -> str:
        return self.workspace.run(name, arguments, evidence_refs=evidence_refs).artifact_ref

    def get_observations(
        self, observation_ids: Sequence[str], *, evidence_refs: tuple[str, ...] = (),
    ) -> ObservationSet:
        """Read ordered unique IDs in batches of 100. Missing IDs stay explicit."""
        if not isinstance(observation_ids, Sequence) or isinstance(observation_ids, str) or any(
            not isinstance(i, str) or not i.strip() for i in observation_ids
        ):
            raise ValueError("Pass a sequence of nonempty observation IDs")
        ids = list(dict.fromkeys(observation_ids))
        records, refs, missing = [], [], []
        for start in range(0, len(ids), 100):
            ref = self._run("read_precedent_observations", {
                "observation_ids": ids[start:start + 100],
            }, evidence_refs)
            _, result = self._read(ref)
            refs.append(ref)
            missing.extend(result["missing_observation_ids"])
            records.extend(Observation.from_record(self, ref, row) for row in result["records"])
        return ObservationSet(tuple(records), tuple(refs), tuple(missing))

    def get_observation(self, observation_id: str, *, evidence_refs: tuple[str, ...] = ()) -> Observation:
        """Look up a source observation_id string. Missing IDs raise KeyError."""
        records = self.get_observations([observation_id], evidence_refs=evidence_refs)
        if not records:
            raise KeyError(observation_id)
        return records.records[0]

    def from_search(self, search: str | PrecedentCollection | ConditionLead) -> SearchPage:
        """Reopen a saved search by artifact_ref or inspect selected condition leads in search order."""
        from .conditions import ConditionLead, PrecedentCollection

        ref = search if isinstance(search, str) else search.artifact_ref
        operation, data = self._read(ref)
        rows = _search_rows(operation, data)
        if isinstance(search, (ConditionLead, PrecedentCollection)):
            selected = (search,) if isinstance(search, ConditionLead) else search.hits
            fields = ("observation_id", "reaction_id", "reference_id", "reaction_smiles", "recipe_id")
            required = {tuple(getattr(hit, key) for key in fields) for hit in selected}
            rows = [row for row in rows if tuple(row.get(key) for key in fields) in required]
            if operation != "find_condition_precedents" or len(rows) != len(selected):
                raise ValueError("Condition selection differs from the recorded search")
        matches = tuple(PrecedentMatch(
            self, ref, row.get("observation_id"), row.get("reaction_id"), row.get("reference_id"),
            row.get("bond_evidence"), row, condition_lead=operation == "find_condition_precedents",
        ) for row in rows)
        metadata = {k: v for k, v in data.items() if k not in ("hits", "records", "precedents")}
        if operation == "get_routes":
            metadata["route_notes"] = _route_notes(data)
        total = data.get("counts", {}).get("observations", {}).get("value") or 0
        truncated = bool(
            data.get("truncated") or data.get("candidate_truncated") or data.get("has_more")
            or data.get("lookup_complete") is False
            or (data.get("observation_page") or {}).get("next_offset") is not None
            or (data.get("page") or {}).get("next_offset") is not None
            or data.get("next_offset") is not None or data.get("output_truncated")
            or data.get("offset", 0) > 0
            or data.get("exact_target", {}).get("has_more") or total > len(rows)
            or data.get("search_status") in ("partial", "too_broad", "timed_out")
        )
        return SearchPage(self, ref, operation, data.get("search_status") or data.get("status", "completed"),
                          truncated, data.get("next_offset"), matches, metadata)

    def find_molecule(
        self, smiles: str, *, side: str = "either", offset: int = 0, limit: int = 20,
    ) -> SearchPage:
        """Find exact components on either side. Use page.next_offset to request another page."""
        return self.from_search(self._run("find_molecule_occurrences", {
            "smiles": smiles, "side": side, "offset": offset, "limit": limit,
        }))

    def find_transformation(
        self, reaction_smiles: str, *, analogues: bool = False, limit: int = 20,
    ) -> SearchPage:
        """Find exact reported material graphs. Set analogues=True for a bounded shared-core search."""
        if analogues:
            return self.from_search(self.workspace.conditions(reaction_smiles).search(candidate_limit=limit))
        return self.from_search(self._run("lookup_reported_experiments", {
            "reaction_smiles": reaction_smiles, "limit": limit,
        }))

    def find_related_experiments(
        self, observation_id: str, *, limit: int = 20, evidence_refs: tuple[str, ...] = (),
    ) -> SearchPage:
        """Find other observations within the same reference. A reference can cover many preparations."""
        return self.from_search(self._run("find_related_experiments", {
            "observation_id": observation_id, "limit": limit,
        }, evidence_refs))

    def bond_fate(
        self, reaction_smiles: str, side: str, component_index: int, bond: tuple[int, int],
        *, evidence_refs: tuple[str, ...] = (),
    ) -> dict[str, Any]:
        """Check a bond using zero-based component and atom indices in the original input order."""
        ref = self._run("analyze_bond_fate", {
            "reaction_smiles": reaction_smiles, "side": side, "component_index": component_index,
            "atom_indices": list(bond),
        }, evidence_refs)
        return {**self._read(ref)[1], "artifact_ref": ref}

    def find_substructure(
        self, query: str, *, side: str = "product", query_format: str = "smiles",
        topology: str = "preserve_rings", target_smiles: str | None = None,
        limit: int = 5, timeout_seconds: int = 30,
    ) -> SearchPage:
        """Find indexed embeddings. A substructure alone does not establish a bond change."""
        return self.from_search(self._run("search_fragment_precedents", {
            "query": query, "search_side": side, "query_format": query_format,
            "topology": topology, "target_smiles": target_smiles,
            "limit": limit, "timeout_seconds": timeout_seconds,
        }))

    def _bond_search(
        self, query: str, bond: tuple[int, int], field_name: str, side: str,
        target_smiles: str | None, limit: int, timeout_seconds: int,
    ) -> SearchPage:
        return self.from_search(self._run("search_fragment_precedents", {
            "query": query, "target_smiles": query if target_smiles is None else target_smiles,
            "search_side": side, field_name: list(bond), "limit": limit,
            "timeout_seconds": timeout_seconds,
        }))

    def find_bond_formation(
        self, product: str, bond: tuple[int, int], *, target_smiles: str | None = None,
        limit: int = 5, timeout_seconds: int = 30,
    ) -> SearchPage:
        """Search formation by zero-based product atom indices. Verify each match's .bond_evidence."""
        return self._bond_search(product, bond, "required_formed_bond", "product",
                                 target_smiles, limit, timeout_seconds)

    def find_bond_cleavage(
        self, reactant: str, bond: tuple[int, int], *, target_smiles: str | None = None,
        limit: int = 5, timeout_seconds: int = 30,
    ) -> SearchPage:
        """Search cleavage by zero-based reactant atom indices. Check .bond_evidence for uncertainty."""
        return self._bond_search(reactant, bond, "required_broken_bond", "reactant",
                                 target_smiles, limit, timeout_seconds)

    def find_preserved_site(
        self, query: str, bond: tuple[int, int], *, side: str = "reactant",
        target_smiles: str | None = None, limit: int = 5, timeout_seconds: int = 30,
    ) -> SearchPage:
        """Check for a specific preserved bond and order. Stereo and nearby sites need review."""
        return self._bond_search(query, bond, "required_preserved_bond", side,
                                 target_smiles, limit, timeout_seconds)
