"""Preserve original ion multiplicity separately from the reported demand groups."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, field

from condition_registry.ionic_groups import ION_GROUP_VERSION, binary_composition
from condition_registry.normalization import normalize_smiles
from .graph_checks import source_graph_review
from .mixed_ions import mixed_ion_report, validate_partitions
from .salt_witness import SaltWitnesses
from .salts import (
    CORPUS,
    SCOPE,
    PARTITION_VERSION,
    partition_key,
    salt_match,
    source_ions,
)

SCHEMA = "source_ion_contexts.v2"


@dataclass
class _Population:
    observations: int = 0
    examples: list[str] = field(default_factory=list)
    witnesses: list[str] = field(default_factory=list)
    partitions: list[str] = field(default_factory=list)


class IonContexts:
    """Capture entire single-observation fields before truncation and deduplication."""

    def __init__(self) -> None:
        self.index = SaltWitnesses()
        self.matches: dict[str, tuple[str, str]] = {}
        self.partitions: dict[str, dict] = {}
        self.groups: dict[tuple[str, tuple[str, ...]], _Population] = {}

    def observe(self, scope: str, row: dict) -> None:
        """Observe each admitted source row once in the normal extraction pass."""
        if scope == "expanded-conditions":
            self.index.observe(row)
            return
        if scope != SCOPE:
            return
        evidence = source_ions(row)
        if not evidence:
            return
        ions, _, issue = evidence
        ions = tuple(sorted(ions))
        ref = row["observation_id"]
        status = "none"
        composition = binary_composition(ions)
        if not issue and composition.smiles:
            status, witness = self.index.match(row, ions)
            if status != "none":
                self.matches[ref] = (status, witness)
                if status == "conflict":
                    issue = "conflicting_partition"
        population = self.groups.setdefault((issue, ions), _Population())
        if not issue and composition.reason == "multiple_ion_species":
            state, witness, slots = self.index.partition(row, ions)
            if state != "none":
                population.partitions.append(ref)
                self.partitions[ref] = dict(
                    status=state,
                    witness_id=witness,
                    route_key=partition_key(row),
                    slots=[list(slot) for slot in slots],
                )
        population.observations += 1
        if len(population.examples) < 2:
            population.examples.append(ref)
        if status != "none":
            population.witnesses.append(ref)

    def export(self, sources: dict) -> dict:
        """Bind the auxiliary evidence to both exact original source releases."""
        return {
            "schema_version": SCHEMA,
            "definition_version": ION_GROUP_VERSION,
            "partition_version": PARTITION_VERSION,
            "sources": {
                s: sources[s]["sha256"] for s in ("expanded-conditions", SCOPE)
            },
            "matches": {ref: list(pair) for ref, pair in sorted(self.matches.items())},
            "partitions": dict(sorted(self.partitions.items())),
            "groups": [
                dict(
                    ions=list(ions),
                    issue=issue,
                    observations=group.observations,
                    examples=group.examples,
                    witnesses=group.witnesses,
                    partitions=group.partitions,
                )
                for (issue, ions), group in sorted(self.groups.items())
            ],
        }


def _validate_witnesses(contexts: dict, sources: dict) -> None:
    if (
        contexts.get("schema_version") != SCHEMA
        or contexts.get("definition_version") != ION_GROUP_VERSION
        or contexts.get("sources")
        != {s: sources[s]["sha256"] for s in ("expanded-conditions", SCOPE)}
    ):
        raise ValueError("Ion evidence and source snapshots do not agree")
    seen = set()
    matches = contexts["matches"]
    for group in contexts["groups"]:
        n = group["observations"]
        refs = group["witnesses"]
        if (
            not isinstance(n, int)
            or n < 1
            or not group["ions"]
            or len(refs) > n
            or not 1 <= len(group["examples"]) <= min(2, n)
        ):
            raise ValueError("Invalid source ion counts")
        conflicting = group["issue"] == "conflicting_partition"
        if conflicting and len(refs) != n:
            raise ValueError("Missing partition conflict evidence")
        for ref in refs:
            status, witness = matches.get(ref, ("", ""))
            if (
                not ref
                or not witness
                or ref in seen
                or status != ("conflict" if conflicting else "corroborated")
            ):
                raise ValueError("Inconsistent salt witness evidence")
            seen.add(ref)
    if set(matches) != seen:
        raise ValueError("Unattached salt witness")
    validate_partitions(contexts)


def salt_recovery(demand: dict, rows: list[dict]) -> dict | None:
    """Project candidate evidence onto the retained ion-use denominator only."""
    contexts = demand.get("ion_contexts")
    if not contexts or not contexts.get("groups"):
        return None
    _validate_witnesses(contexts, demand["sources"])
    retained = Counter()
    intact = Counter()
    for row in rows:
        graph = row["params"].get("smiles")
        if row["scope"] != SCOPE:
            if (
                graph
                and "." in graph
                and row["substance_id"]
                and row["status"] == "resolved"
            ):
                intact[row["substance_id"], normalize_smiles(graph)] += row[
                    "occurrences"
                ]
        elif (
            row["corpus"] == CORPUS
            and graph
            and not row["substance_id"]
            and "CHARGED_FRAGMENT_CHECK_WHOLE_FORM" in row["warnings"]
        ):
            retained[graph] += row["occurrences"]
    used = Counter()
    held = Counter()
    candidates = {}
    reviews = {}
    for group in contexts["groups"]:
        ions = tuple(group["ions"])
        # Demand deduplicates equal ions in one observation. The chemical
        # check must still use all ions, including any below the top-N cutoff.
        included = set(ions).intersection(retained)
        if not included:
            continue
        n = group["observations"]
        for raw in included:
            used[raw] += n
        uses = n * len(included)
        if group["issue"]:
            held[group["issue"]] += uses
            continue
        match = salt_match(ions)
        if match.reason == "multiple_ion_species":
            continue
        sid = match.substance_id
        if not sid:
            held[match.reason] += uses
            review = source_graph_review(match.smiles)
            if not review:
                continue
            entry = reviews.setdefault(match.smiles, asdict(review))
        else:
            entry = candidates.setdefault(
                (sid, match.smiles),
                dict(
                    name=match.name,
                    substance_id=sid,
                    ions=match.smiles.split("."),
                    intact_uses=intact[sid, match.smiles],
                ),
            )
        if "observations" not in entry:
            entry.update(
                smiles=match.smiles,
                observations=0,
                fragment_uses=0,
                examples=[],
                corroborated_observations=0,
                witness_examples=[],
            )
        entry["observations"] += n
        entry["fragment_uses"] += uses
        entry["examples"] = (entry["examples"] + group["examples"])[:2]
        entry["corroborated_observations"] += len(group["witnesses"])
        for ref in group["witnesses"][:2]:
            if len(entry["witness_examples"]) < 2:
                entry["witness_examples"].append(
                    dict(route_id=ref, witness_id=contexts["matches"][ref][1])
                )
    if used - retained:
        raise ValueError("Ion evidence exceeds the underlying reported uses")
    missing = (retained - used).total()
    if missing:
        held["unverified_source"] += missing
    mixed = mixed_ion_report(contexts, rows, retained)
    held.update(mixed["held_uses"])
    items = sorted(
        candidates.values(),
        key=lambda c: (-c["observations"], c["substance_id"], c["smiles"]),
    )
    return {
        "schema_version": "salt_recovery.v2",
        "definition_version": ION_GROUP_VERSION,
        "scope": SCOPE,
        "fragment_uses": retained.total(),
        "candidate_uses": sum(c["fragment_uses"] for c in items)
        + mixed["corroborated_uses"]
        + mixed["whole_graph_uses"],
        "candidate_observations": sum(c["observations"] for c in items)
        + mixed["corroborated_observations"]
        + mixed["whole_graph_observations"],
        "corroborated_observations": sum(c["corroborated_observations"] for c in items)
        + mixed["corroborated_observations"],
        "mixed_ions": mixed,
        "held_uses": dict(sorted(held.items())),
        "source_reviews": sorted(
            reviews.values(), key=lambda c: (-c["observations"], c["smiles"])
        ),
        "candidates": items,
    }
