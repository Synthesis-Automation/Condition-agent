"""Source-bound hypotheses for salts split by the patent route adapter.

The original claim list is immutable. A binary ion graph can be consistent
with a salt without establishing how it was formulated or added.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import hashlib
import json

from condition_registry import get_registry
from condition_registry.ionic_groups import (
    ION_GROUP_VERSION,
    IonGroup,
    binary_salt_candidate,
    fragment_graph,
    intact_ionic_candidate,
)
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields

from .graph_checks import (
    SourceGraphReview,
    graph_warning,
    identity_conflict,
    source_graph_review,
)
from .salt_witness import canonical_ions

CORPUS = "higher_level_original_route_steps"
SCOPE = "patent-routes"
_FIELD = "reaction_middle_field"
PARTITION_VERSION = "source_partitions.v1"


def partition_key(row: dict) -> str:
    """Bind the witness lookup to the original patent and full reaction string."""
    data = (
        row["observation_id"],
        (row["source"].get("source_groups") or {}).get("patent_id"),
        row["raw_fields"]["reaction_smiles"],
    )
    return hashlib.sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


@dataclass(frozen=True)
class SaltContext:
    """Evidence about the charged portion of one original field, never an assignment."""

    status: str
    reason: str
    ions: tuple[str, ...]
    positions: tuple[int, ...]
    substance_id: str | None = None
    name: str = ""
    smiles: str = ""
    witness_id: str = ""
    schema_version: str = "salt_context.v2"
    definition_version: str = ION_GROUP_VERSION
    source_review: SourceGraphReview | None = None
    slots: tuple[IonGroup, ...] = ()
    partition_version: str = PARTITION_VERSION


def _check_field(row: dict, agents: list[str]) -> str:
    if row.get("warnings") or row.get("ingestion_status") != "accepted":
        return "source_review"
    original = (row.get("raw_fields") or {}).get("reaction_smiles")
    reaction = row.get("reaction") or {}
    labels = reaction.get("source_labels") or {}
    if not original or original != labels.get("source_reaction_smiles"):
        return "source_mismatch"
    fields = split_reaction_fields(original)
    if (
        len(fields) != 3
        or not all(fields)
        or fields[1].split(".") != agents
        or reaction.get("reaction_smiles") != fields[0] + ">>" + fields[2]
    ):
        return "source_mismatch"
    conditions = row["conditions"]
    stages = conditions.get("stages") or ()
    keys = [component.get("component_key") for component in conditions["components"]]
    if (
        len(stages) != 1
        or stages[0].get("stage_index") != 1
        or (stages[0].get("provenance") or {}).get("source") != _FIELD
        or tuple(stages[0].get("component_keys", ())) != tuple(keys)
        or not all(keys)
        or len(set(keys)) != len(keys)
        or conditions.get("component_groups")
        or conditions.get("declared_stage_count") not in (None, 1)
    ):
        return "stage_mismatch"
    for index, component in enumerate(conditions["components"], 1):
        ids = component.get("identifiers") or ()
        if (
            component.get("source_slot") != _FIELD
            or component.get("introduced_in_stage") != 1
            or (component.get("provenance") or {}).get("source_position") != index
            or (component.get("provenance") or {}).get("source_declared_role")
            != "unresolved"
            or component.get("group_key")
            or component.get("source_role_hint")
            or len(ids) != 1
            or ids[0].get("identifier_type") != "smiles"
            or ids[0].get("source_field") != _FIELD
        ):
            return "component_mismatch"
    return ""


def source_ions(row: dict) -> tuple[tuple[str, ...], tuple[int, ...], str] | None:
    """Retain the entire reported ionic population before any demand truncation."""
    source = row["source"]
    if (
        source.get("corpus_id") != CORPUS
        or source.get("adapter_id") != "higher_level_route_source.v1"
    ):
        return None
    agents = []
    ions = []
    positions = []
    invalid = False
    for index, component in enumerate(row["conditions"]["components"], 1):
        ids = component.get("identifiers") or ()
        value = ids[0].get("value", "") if ids else ""
        agents.append(value)
        graph = fragment_graph(value)
        if graph is None:
            invalid = True
        elif graph[1]:
            ions.append(value)
            positions.append(index)
    if not ions:
        return None
    issue = _check_field(row, agents) or ("invalid_fragment" if invalid else "")
    return tuple(ions), tuple(positions), issue


@lru_cache(maxsize=16384)
def salt_match(ions: tuple[str, ...], *, intact: bool = False) -> IonGroup:
    """Apply the same identity and structure holds as the reagent library."""
    group = intact_ionic_candidate(ions) if intact else binary_salt_candidate(ions)
    if group.smiles and source_graph_review(group.smiles):
        return IonGroup("source_graph_review", group.smiles)
    if group.substance_id:
        sid = group.substance_id
        item = get_registry().resolve_id(sid).substance
        if (
            not item
            or not item.smiles
            or graph_warning(sid, item.smiles)
            or identity_conflict(sid, item.canonical_name)
        ):
            return IonGroup("registry_hold", group.smiles)
    return group


def checked_slots(
    ions: tuple[str, ...], partition: dict
) -> tuple[tuple[str, ...], ...]:
    """Validate a saved partition against every original ion, including duplicates."""
    state = partition.get("status")
    slots = partition.get("slots")
    if not partition.get("witness_id") or not isinstance(slots, list):
        raise ValueError("Invalid source partition evidence")
    if state == "conflict" and not slots:
        return ()
    if state != "matched" or not slots:
        raise ValueError("Invalid source partition status")
    charged = []
    for slot in slots:
        if not isinstance(slot, list) or not all(isinstance(s, str) for s in slot):
            raise ValueError("Invalid source slot")
        parts = canonical_ions(tuple(slot))
        if not parts:
            raise ValueError("Missing source slot ions")
        charged.extend(parts)
    if tuple(sorted(charged)) != canonical_ions(ions):
        raise ValueError("Partition does not preserve the full ion inventory")
    return tuple(sorted(tuple(sorted(slot)) for slot in slots))


@lru_cache(maxsize=8192)
def resolve_slots(slots: tuple[tuple[str, ...], ...]) -> tuple[IonGroup, ...]:
    """Accept a complete partition only. Never take a supported subset of a slot."""
    groups = tuple(salt_match(slot, intact=True) for slot in slots)
    return groups if all(item.substance_id for item in groups) else ()


def _mixed_context(
    row: dict,
    ions: tuple[str, ...],
    positions: tuple[int, ...],
    partition: dict | None,
    whole_graphs: dict[str, str] | None,
) -> SaltContext:
    ref = ""
    if partition is not None:
        if partition.get("route_key") != partition_key(row):
            return SaltContext("held", "source_mismatch", ions, positions)
        slots = checked_slots(ions, partition)
        ref = partition["witness_id"]
        if not slots:
            return SaltContext(
                "held", "conflicting_partition", ions, positions, witness_id=ref
            )
        groups = resolve_slots(slots)
        if not groups:
            return SaltContext(
                "held", "unsupported_source_slots", ions, positions, witness_id=ref
            )
        if len(groups) > 1:
            return SaltContext(
                "partitioned",
                "matching_source_slots",
                ions,
                positions,
                witness_id=ref,
                slots=groups,
            )
        item = groups[0]
    else:
        graph = ".".join(canonical_ions(ions))
        sid = (whole_graphs or {}).get(graph)
        if not sid:
            return SaltContext("held", "multiple_ion_species", ions, positions)
        item = salt_match(tuple(graph.split(".")), intact=True)
        if sid != item.substance_id:
            return SaltContext("held", "registry_hold", ions, positions)
    return SaltContext(
        "candidate",
        "matching_whole_slot" if ref else "intact_graph_only",
        ions,
        positions,
        item.substance_id,
        item.name,
        item.smiles,
        ref,
    )


def assess_observation(
    row: dict,
    *,
    witnesses: dict[str, list[str]] | None = None,
    partitions: dict[str, dict] | None = None,
    whole_graphs: dict[str, str] | None = None,
) -> SaltContext | None:
    """Check one original observation, optionally with an exact parallel-source match."""
    evidence = source_ions(row)
    if not evidence:
        return None
    ions, positions, issue = evidence
    if issue:
        return SaltContext("held", issue, ions, positions)
    match = salt_match(tuple(sorted(ions)))
    if match.reason == "multiple_ion_species":
        return _mixed_context(
            row,
            ions,
            positions,
            (partitions or {}).get(row["observation_id"]),
            whole_graphs,
        )
    status, ref = (witnesses or {}).get(row["observation_id"], ("none", ""))
    if status == "conflict":
        return SaltContext(
            "held", "conflicting_partition", ions, positions, witness_id=ref
        )
    if not match.substance_id:
        return SaltContext(
            "held",
            match.reason,
            ions,
            positions,
            smiles=match.smiles,
            witness_id=ref,
            source_review=source_graph_review(match.smiles),
        )
    return SaltContext(
        "candidate",
        "matching_whole_slot" if status == "corroborated" else match.reason,
        ions,
        positions,
        match.substance_id,
        match.name,
        match.smiles,
        ref,
    )
