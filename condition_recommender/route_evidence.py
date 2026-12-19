"""Reconcile source pointers across proposals without transferring feasibility or ranking."""

from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from dataclasses import dataclass
from typing import Any
from urllib.parse import urlsplit

from reactive_taxonomy.chemistry.molecule_components import canonical_material_side, concrete_material_side
from reactive_taxonomy.route_joins import RouteJoinTrace, trace_route_joins

from .reported_experiments import ExperimentQuery, experiment_query
from .route_distinctions import validate_draft_routes


_SCHEMA = "route_evidence.v1"
_FIELDS = frozenset({
    "step", "reaction_smiles", "origin", "url", "locator", "assessment", "observed", "scope",
    "experiment_id", "product_bonds", "transfer",
})
_LIMITATIONS = (
    "Only pointers are shared. Conditions, atom correspondence, selectivity and success require separate checks.",
    "Use applicable_citation_indices for each step. A material match can have different mapped product bonds.",
    "Repeated locators are grouped within a reaction. Only a reviewer can link different reports of one experiment.",
    "Review labels are supplied claims. A reported observation can be an unsuccessful attempt.",
    "Inspect missing or partial coverage and earlier adverse reports. No route is removed or ranked.",
)
_Materials = tuple[str, str]


@dataclass(frozen=True)
class RecordedLookup:
    """One completed experiment lookup and its immutable receipt in the calling investigation."""

    reference: str
    reaction_smiles: str
    result: dict[str, Any]


def _text(value: Any, name: str, limit: int = 12000) -> str:
    if not isinstance(value, str) or not value.strip() or len(value) > limit:
        raise ValueError(f"Supply a nonempty {name} up to {limit} characters")
    return value


def _citation(entry: dict[str, Any], route_id: str) -> dict[str, Any]:
    if not isinstance(entry, dict) or set(entry) - _FIELDS:
        raise ValueError("Invalid route evidence fields")
    item = deepcopy(entry)
    item["route_id"] = route_id
    if type(item.get("step")) is not int or item["step"] < 1:
        raise ValueError("Supply a one-based evidence step")
    for field in ("reaction_smiles", "url", "locator"):
        _text(item.get(field), field)
    raw = item["url"]
    url = urlsplit(raw)
    if (url.scheme not in ("http", "https") or not url.hostname or url.username is not None
            or "\\" in raw or any(c.isspace() or not c.isprintable() for c in raw)):
        raise ValueError("Supply an HTTP(S) URL without credentials")
    if item.setdefault("origin", "draft") not in ("draft", "web", "review"):
        raise ValueError("Use draft, web or review for origin")
    if item.setdefault("assessment", "lead") not in ("lead", "support", "adverse", "uncertain"):
        raise ValueError("Use lead, support, adverse or uncertain for assessment")
    if item.setdefault("scope", "unspecified") not in ("exact", "analogue", "unspecified"):
        raise ValueError("Use exact, analogue or unspecified for scope")
    if "experiment_id" in item:
        _text(item["experiment_id"], "reviewer experiment ID", 120)
    if item["assessment"] != "lead" or "experiment_id" in item or "observed" in item:
        _text(item.get("observed"), "observed source details")
    if "transfer" in item:
        _text(item["transfer"], "transfer")
    return item


def _bond_review_matches(
    item: dict[str, Any], step: int, reactions: list[str], target: str,
    traces: dict[tuple[str, ...], RouteJoinTrace],
) -> bool:
    """Validate the full set of reviewed product bonds in its own coordinate system."""
    if "product_bonds" not in item:
        return True
    pairs = item["product_bonds"]
    if not isinstance(pairs, list) or not pairs or any(
        not isinstance(edge, list) or len(edge) != 2 or edge[0] == edge[1]
        or any(type(i) is not int or i < 0 for i in edge) for edge in pairs
    ):
        raise ValueError("Supply nonempty product_bonds as zero-based atom pairs")
    key = tuple(reactions)
    if key not in traces:
        traces[key] = trace_route_joins(reactions, target)
    expected = sorted(sorted(pair) for pair in pairs)
    return any(s.step == step and sorted(sorted(e) for e in join.product_bonds) == expected
               for s in traces[key].steps for join in s.joins)


def _key(smiles: str) -> _Materials | None:
    try:
        query = experiment_query(smiles)
    except ValueError:
        return None
    return None if "SUPPLIED_MAPPING_CONFLICT" in query.warnings else query.materials


def _lookup(entry: RecordedLookup) -> dict[str, Any]:
    raw = entry.result
    records = []
    expected = experiment_query(entry.reaction_smiles).materials if raw["records"] else None
    for i, record in enumerate(raw["records"]):
        if experiment_query(record["reaction_smiles"]).materials != expected:
            raise ValueError("Lookup record does not match the submitted reaction")
        row = {key: record[key] for key in (
            "observation_id", "source_url", "reference_id", "warnings", "source_transfer_blocked",
            "outcome_status", "yield_pct", "measurement_bases", "admission_tier", "admission_reasons",
        )}
        row["record_path"] = ["result", "records", i]
        records.append(row)
    return {"reference": entry.reference, "reaction_smiles": entry.reaction_smiles,
            **{key: raw[key] for key in ("status", "scope", "truncated", "lookup_complete", "query_warnings")},
            "records": records}


def _classes(entries: list[dict[str, Any]], indices: list[int], keys: tuple[str, ...]) -> list[list[int]]:
    buckets: dict[tuple[str, ...], list[int]] = defaultdict(list)
    for i in indices:
        if all(entries[i].get(k) for k in keys):
            buckets[tuple(entries[i][k] for k in keys)].append(i)
    return [items for items in buckets.values() if len(items) > 1]


def _summarize(
    group: dict[str, Any], citations: list[dict[str, Any]], lookups: list[dict[str, Any]],
    sequences: dict[str, list[str]], target: str, traces: dict[tuple[str, ...], RouteJoinTrace],
) -> None:
    indices = group["citation_indices"]
    group["repeated_locators"] = _classes(citations, indices, ("url", "locator"))
    group["linked_reports"] = _classes(citations, indices, ("experiment_id",))
    group["adverse_indices"] = [i for i in indices if citations[i]["assessment"] == "adverse"]
    exact = {citations[i]["assessment"] for i in indices if citations[i]["scope"] == "exact"}
    group["mixed_exact_claims"] = "support" in exact and "adverse" in exact
    local = [lookups[i] for i in group["lookup_indices"]]
    records = [row for lookup in local for row in lookup["records"]]
    group["incomplete_lookup"] = any(not lookup["lookup_complete"] for lookup in local)
    group["blocked_observations"] = sorted({r["observation_id"] for r in records if r["source_transfer_blocked"]})
    group["zero_or_trace"] = sorted({r["observation_id"] for r in records if r["outcome_status"] == "trace"
                                     or (r["outcome_status"] == "measured" and r["yield_pct"] == 0)})
    group["has_local_link"] = any(r["source_url"] and not r["source_transfer_blocked"] for r in records)
    for member in group["positions"]:
        applicable = [i for i in indices if _bond_review_matches(
            citations[i], member["step"], sequences[member["route_id"]], target, traces,
        )]
        member["applicable_citation_indices"] = applicable
        member["construction_mismatch_indices"] = sorted(set(indices) - set(applicable))
        own = [i for i in applicable if citations[i]["route_id"] == member["route_id"]
               and citations[i]["step"] == member["step"]]
        member["own_citation_indices"] = own
        member["pointer"] = ("direct" if own else "shared" if applicable else
                             "local" if group["has_local_link"] else "none")


def _bind(
    routes: list[dict[str, Any]], target: str, positions: dict[tuple[str, int], ExperimentQuery],
    previous: dict[str, Any] | None, traces: dict[tuple[str, ...], RouteJoinTrace],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Check a citation against its submitted step before allowing any cross-draft reuse."""
    bound = deepcopy(previous["citations"]) if previous else []
    unmatched = deepcopy(previous["unmatched"]) if previous else []
    for route in routes:
        for entry in route.get("evidence", []):
            claim = _citation(entry, route["route_id"])
            query = positions.get((claim["route_id"], claim["step"]))
            key = _key(claim["reaction_smiles"])
            if query is None or key is None or key != query.materials:
                reason = "unresolved_or_different_reaction"
            else:
                step = claim["step"]
                submitted = route["reactions"].copy()
                submitted[step - 1] = claim["reaction_smiles"]
                if all(_bond_review_matches(claim, step, seq, target, traces)
                       for seq in (submitted, route["reactions"])):
                    if claim not in bound:
                        bound.append(claim)
                    continue
                reason = "construction_mismatch"
            rejected = {"reason": reason, "citation": claim}
            if rejected not in unmatched:
                unmatched.append(rejected)
    return bound, unmatched


def collect_route_evidence(
    target_smiles: str, routes: list[dict[str, Any]], *,
    previous: dict[str, Any] | None = None, lookups: tuple[RecordedLookup, ...] = (),
) -> dict[str, Any]:
    """Keep earlier claims, their provenance and exact lookup receipts across edits to one target.

    For a new pointer put step, reaction_smiles, url and locator in the draft's
    evidence list. A reviewer can add origin, assessment, scope, observed,
    transfer and experiment_id. Explicit links apply within one reaction only.
    Previously bound citations follow the graph, never a reused step number.
    """
    validate_draft_routes(routes, minimum=1)
    if not concrete_material_side(target_smiles) or not (target := canonical_material_side(target_smiles)):
        raise ValueError("Supply one concrete target")
    if previous is not None and (previous.get("schema_version") != _SCHEMA or previous.get("target_smiles") != target):
        raise ValueError("Previous evidence must belong to this exact target and schema")
    positions: dict[tuple[str, int], ExperimentQuery] = {}
    groups: dict[_Materials, dict[str, Any]] = {}
    unresolved = []
    for route in routes:
        for i, reaction in enumerate(route["reactions"], 1):
            _text(reaction, "reaction_smiles")
            try:
                query = experiment_query(reaction)
            except ValueError as exc:
                raise ValueError(f"Invalid reaction for {route['route_id']} step {i}") from exc
            if i == len(route["reactions"]) and query.materials[1] != target:
                raise ValueError(f"Final product for {route['route_id']} must match the supplied target")
            item = {"route_id": route["route_id"], "step": i, "reaction_smiles": reaction,
                    "query_warnings": list(query.warnings)}
            if "SUPPLIED_MAPPING_CONFLICT" in query.warnings:
                unresolved.append(item)
                continue
            positions[route["route_id"], i] = query
            group = groups.setdefault(query.materials, {
                "materials": list(query.materials), "positions": [], "citation_indices": [], "lookup_indices": [],
            })
            group["positions"].append(item)
    traces: dict[tuple[str, ...], RouteJoinTrace] = {}
    citations, unmatched = _bind(routes, target, positions, previous, traces)
    saved = {x["reference"]: x for x in previous["lookups"]} if previous else {}
    for entry in lookups:
        saved[entry.reference] = _lookup(entry)
    results = list(saved.values())
    detached: list[int] = []
    detached_lookups: list[int] = []
    for entries, field, orphaned in ((citations, "citation_indices", detached),
                                     (results, "lookup_indices", detached_lookups)):
        for i, entry in enumerate(entries):
            group = groups.get(_key(entry["reaction_smiles"]))
            if group is None or "SUPPLIED_MAPPING_CONFLICT" in entry.get("query_warnings", ()):
                orphaned.append(i)
            else:
                group[field].append(i)
    sequences = {route["route_id"]: route["reactions"] for route in routes}
    for group in groups.values():
        _summarize(group, citations, results, sequences, target, traces)
    return {
        "schema_version": _SCHEMA, "definition_version": "route_evidence_rules.v1",
        "target_smiles": target, "groups": list(groups.values()), "unresolved_positions": unresolved,
        "citations": citations, "lookups": results, "unmatched": unmatched,
        "detached_citation_indices": detached, "detached_lookup_indices": detached_lookups,
        "ranking": "not_performed", "experimental_feasibility": "not_established",
        "limitations": list(_LIMITATIONS),
    }
