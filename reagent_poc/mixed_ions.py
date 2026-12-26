"""Audit mixed ion populations without guessing counterion assignments."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict

from condition_registry.ionic_groups import binary_composition
from .salt_witness import canonical_ions
from .salts import PARTITION_VERSION, checked_slots, resolve_slots, salt_match


_UNMATCHED_PREVIEW_LIMIT = 20


def validate_partitions(contexts: dict) -> None:
    """Check links, membership, stoichiometry and disjointness from binary evidence."""
    partitions = contexts.get("partitions")
    if contexts.get("partition_version") != PARTITION_VERSION or not isinstance(
        partitions, dict
    ):
        raise ValueError("Missing or stale partition evidence. Rebuild reagent demand.")
    seen = set()
    for group in contexts["groups"]:
        refs = group["partitions"]
        if not refs:
            continue
        ions = tuple(group["ions"])
        if (
            group["issue"]
            or group["witnesses"]
            or len(refs) > group["observations"]
            or binary_composition(ions).reason != "multiple_ion_species"
        ):
            raise ValueError("Invalid source partition counts or ion group")
        for ref in refs:
            record = partitions.get(ref)
            if (
                not ref
                or ref in seen
                or ref in contexts["matches"]
                or not record
                or len(record.get("route_key", "")) != 64
            ):
                raise ValueError("Inconsistent source partition reference")
            checked_slots(ions, record)
            seen.add(ref)
    if set(partitions) != seen:
        raise ValueError("Unattached source partition")


def _intact_graphs(rows: list[dict]) -> Counter:
    """Independent intact field support is usable only for a single complete graph."""
    support = Counter()
    for row in rows:
        value = row["params"].get("smiles")
        if (
            row["scope"] != "expanded-conditions"
            or row["corpus"] != "uspto_condition_reactions_cleaned"
            or row["status"] != "resolved"
            or not row["substance_id"]
            or not value
            or value.count(".") < 2
        ):
            continue
        parts = tuple(value.split("."))
        if binary_composition(parts).reason != "multiple_ion_species":
            continue
        ions = canonical_ions(parts)
        if salt_match(ions, intact=True).substance_id == row["substance_id"]:
            support[ions] += row["occurrences"]
    return support


def mixed_ion_report(contexts: dict, rows: list[dict], retained: Counter) -> dict:
    """Count once per observation and distinct retained raw identifier.

    Whole-field matches and exact linked observations are disjoint. A partition
    with any unassigned slot is held in its entirety, including shared ions.
    """
    partitions = contexts["partitions"]
    support = _intact_graphs(rows)
    groups = []
    for group in contexts["groups"]:
        ions = tuple(group["ions"])
        if group["issue"] or binary_composition(ions).reason != "multiple_ion_species":
            continue
        inventory = canonical_ions(ions)
        groups.append((inventory, group))
        # Never generalize a whole-graph hypothesis across contrary partitions.
        if inventory in support and any(
            checked_slots(ions, partitions[ref]) != (inventory,)
            for ref in group["partitions"]
        ):
            del support[inventory]

    patterns = {}
    unlinked = []
    counts = Counter()
    held = Counter()
    for inventory, group in groups:
        size = len(set(group["ions"]).intersection(retained))
        if not size:
            continue
        n = group["observations"]
        counts["observations"] += n
        counts["fragment_uses"] += n * size
        for ref in group["partitions"]:
            record = partitions[ref]
            slots = tuple(tuple(slot) for slot in record["slots"])
            resolved = resolve_slots(slots)
            if not resolved:
                reason = (
                    "unsupported_source_slots" if slots else "conflicting_partition"
                )
                held[reason] += size
            else:
                reason = "matching_source_slots"
                counts["corroborated_observations"] += 1
                counts["corroborated_uses"] += size
            key = reason, inventory, slots
            item = patterns.setdefault(
                key,
                dict(
                    reason=reason,
                    ions=list(inventory),
                    source_slots=record["slots"],
                    materials=[asdict(m) for m in resolved],
                    observations=0,
                    fragment_uses=0,
                    examples=[],
                    witness_examples=[],
                ),
            )
            item["observations"] += 1
            item["fragment_uses"] += size
            if len(item["witness_examples"]) < 2:
                item["witness_examples"].append(
                    dict(route_id=ref, witness_id=record["witness_id"])
                )

        unmatched = n - len(group["partitions"])
        if not unmatched:
            continue
        examples = [ref for ref in group["examples"] if ref not in partitions]
        if inventory not in support:
            held["multiple_ion_species"] += unmatched * size
            # Keep raw multiplicity and only unlinked examples. The same list
            # can have an evidence-backed split in a different observation.
            unlinked.append(
                dict(
                    ions=group["ions"],
                    observations=unmatched,
                    fragment_uses=unmatched * size,
                    examples=examples,
                )
            )
            continue
        # The entire inventory already appears as one resolved source structure.
        # No transfer of partitions from another patent or reaction is allowed.
        match = salt_match(inventory, intact=True)
        counts["whole_graph_observations"] += unmatched
        counts["whole_graph_uses"] += unmatched * size
        key = "intact_graph_only", inventory, ()
        item = patterns.setdefault(
            key,
            dict(
                reason="intact_graph_only",
                ions=list(inventory),
                source_slots=[],
                materials=[asdict(match)],
                intact_uses=support[inventory],
                observations=0,
                fragment_uses=0,
                examples=[],
                witness_examples=[],
            ),
        )
        item["observations"] += unmatched
        item["fragment_uses"] += unmatched * size
        item["examples"] = (item["examples"] + examples)[:2]

    unlinked.sort(key=lambda e: (-e["fragment_uses"], e["ions"]))
    return {
        "definition_version": PARTITION_VERSION,
        **{
            key: counts[key]
            for key in (
                "observations",
                "fragment_uses",
                "corroborated_observations",
                "corroborated_uses",
                "whole_graph_observations",
                "whole_graph_uses",
            )
        },
        "held_uses": dict(sorted(held.items())),
        "unmatched_count": len(unlinked),
        "unmatched_preview": unlinked[:_UNMATCHED_PREVIEW_LIMIT],
        "groups": sorted(
            patterns.values(),
            key=lambda e: (
                not e["materials"],
                -e["observations"],
                e["ions"],
                e["source_slots"],
            ),
        ),
    }
