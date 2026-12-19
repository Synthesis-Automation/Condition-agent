"""Identify the proposed joins separating drafts and bind source reviews to those steps."""

from __future__ import annotations

from itertools import combinations
from typing import Any
from urllib.parse import urlsplit

from reactive_taxonomy.construction_sites import ConstructionSites, Sites, construction_sites
from reactive_taxonomy.fragment_search import indexed_product
from reactive_taxonomy.join_queries import join_queries
from reactive_taxonomy.route_joins import RouteJoinTrace, trace_route_joins
from reactive_taxonomy.strategic_complexity import STRATEGIC_COMPLEXITY_DEFINITION_ID


_LIMITATIONS = (
    "This compares proposed target bonds. Unmapped skeleton matches are hypotheses, not atom assignments.",
    "Equal observed joins may hide unresolved upstream steps. A shorter route alone cannot establish novelty.",
    "Inspect all joins of a ring closure together, including the substrate, competing sites and actual outcome.",
    "Search suggestions are not evidence. Source assessments are supplied by the reviewer and not independently verified.",
    "A positive review highlights a proposal for inspection. Missing evidence is neutral. All alternatives are retained.",
)
_FIELDS = {"step", "reaction_smiles", "product_bonds", "url", "locator", "observed", "assessment"}


def _pairs(edges: Sites) -> list[list[int]]:
    return [list(e) for e in sorted(edges)]


def validate_draft_routes(routes: list[dict[str, Any]], *, minimum: int = 2) -> None:
    """Validate draft IDs and bounded input lists. Each consumer checks its own evidence."""
    if type(minimum) is not int or minimum not in (1, 2):
        raise ValueError("Minimum route count must be one or two")
    if not isinstance(routes, list) or not minimum <= len(routes) <= 5:
        raise ValueError("Compare two to five draft routes" if minimum == 2 else "Supply one to five draft routes")
    seen: set[str] = set()
    for route in routes:
        if not isinstance(route, dict) or set(route) - {"route_id", "reactions", "evidence"}:
            raise ValueError("Each route accepts route_id, reactions and optional evidence")
        label = route.get("route_id")
        if (not isinstance(label, str) or not 1 <= len(label) <= 80 or label != label.strip()
                or not label.isprintable() or label in seen):
            raise ValueError("Supply unique, nonempty route_id values of up to 80 characters")
        seen.add(label)
        steps = route.get("reactions")
        if not isinstance(steps, list) or not 1 <= len(steps) <= 20 or not all(isinstance(s, str) for s in steps):
            raise ValueError("Supply one to twenty ordered forward reactions per route")
        evidence = route.get("evidence", [])
        if not isinstance(evidence, list) or len(evidence) > 40:
            raise ValueError("Supply up to forty source reviews per route")


def _bind_reviews(
    route: dict[str, Any], checks: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Retain stale or incomplete claims separately. Never let a shared step stand in for another."""
    unmatched = []
    for review in route.get("evidence", []):
        if not isinstance(review, dict) or set(review) != _FIELDS:
            raise ValueError("Each review needs step, reaction_smiles, product_bonds, url, locator, observed and assessment")
        for field in ("url", "locator", "observed", "reaction_smiles"):
            if not isinstance(review[field], str) or not review[field].strip() or len(review[field]) > 12000:
                raise ValueError(f"Supply a nonempty {field} for each review")
        url = urlsplit(review["url"])
        if url.scheme not in ("http", "https") or not url.hostname or url.username is not None:
            raise ValueError("Supply an HTTP(S) source URL without credentials")
        if review["assessment"] not in ("support", "adverse", "uncertain"):
            raise ValueError("Use support, adverse or uncertain for the source assessment")
        number = review["step"]
        if type(number) is not int or number < 1:
            raise ValueError("Supply a one-based step number")
        edges = review["product_bonds"]
        if not isinstance(edges, list) or not edges or any(
            not isinstance(pair, list) or len(pair) != 2 or pair[0] == pair[1]
            or any(type(i) is not int or i < 0 for i in pair) for pair in edges
        ):
            raise ValueError("Supply product_bonds as nonempty pairs of zero-based atom indices")
        bonds = sorted(sorted(pair) for pair in edges)
        if number > len(route["reactions"]) or route["reactions"][number - 1] != review["reaction_smiles"]:
            unmatched.append({"reason": "reaction_mismatch", "review": review})
            continue
        check = next((c for c in checks if c["step"] == number and c["product_bonds"] == bonds), None)
        if check is None:
            unmatched.append({"reason": "construction_mismatch", "review": review})
            continue
        check["reviews"].append(dict(review))
    for check in checks:
        verdicts = {v["assessment"] for v in check["reviews"]}
        if {"adverse", "support"} <= verdicts:
            check["status"] = "conflicting"
        elif "adverse" in verdicts:
            check["status"] = "adverse_reported"
        elif "support" in verdicts:
            check["status"] = "supported_by_review"
        elif verdicts:
            check["status"] = "uncertain"
    return unmatched


def _describe(route: dict[str, Any], trace: RouteJoinTrace, sites: ConstructionSites) -> dict[str, Any]:
    checks = []
    for step in trace.steps:
        for join in step.joins:
            target_edges = sites.strategic.intersection(join.target_bonds)
            if not target_edges:
                continue
            # Keep all product joins as one review unit even if symmetry makes
            # the assignment of an individual side ambiguous.
            product_edges = _pairs(frozenset(join.product_bonds))
            checks.append({
                "step": step.step, "reaction_smiles": route["reactions"][step.step - 1],
                "product_smiles": step.product_smiles, "product_bonds": product_edges,
                "target_bonds": _pairs(target_edges), "basis": join.basis,
                "pairing_ambiguous": join.pairing_ambiguous, "distinguishes_from": [],
                "possible_difference_from": [],
                "status": "unreviewed", "reviews": [],
                "searches": join_queries(step.product_smiles, product_edges),
            })
    unresolved = [s.step for s in trace.steps if not s.resolved]
    unmatched = _bind_reviews(route, checks)
    return {
        "route_id": route["route_id"], **trace.to_dict(), "checks": checks,
        "unresolved_steps": unresolved, "unmatched_reviews": unmatched,
        "distinguishing_steps": [], "comparison_complete_in_model": (
            trace.status not in {"invalid", "indeterminate"} and not unresolved and bool(sites.symmetries)
        ),
    }


def _comparison(
    left: dict[str, Any], right: dict[str, Any], sites: ConstructionSites,
) -> dict[str, Any]:
    def observed(route: dict[str, Any]) -> Sites:
        return frozenset(tuple(e) for c in route["checks"] for e in c["target_bonds"])

    diff = sites.compare(observed(left), observed(right))
    complete = left["comparison_complete_in_model"] and right["comparison_complete_in_model"]
    if diff.relation == "different_construction":
        field = "distinguishes_from" if complete else "possible_difference_from"
        for route, other, exclusive in ((left, right, diff.left_only), (right, left, diff.right_only)):
            for check in route["checks"]:
                if any(tuple(pair) in exclusive for pair in check["target_bonds"]):
                    check[field].append(other["route_id"])
    return {
        "left": left["route_id"], "right": right["route_id"],
        "relation": diff.relation if complete else "indeterminate", "observed_relation": diff.relation,
        "comparison_complete_in_model": complete, "alignment_ambiguous": diff.ambiguous,
        "shared_in_left_coordinates": _pairs(diff.shared),
        "left_only": _pairs(diff.left_only), "right_only": _pairs(diff.right_only),
    }


def validate_draft_target(target_smiles: str) -> None:
    """Reject target text that would lose information during graph normalization."""
    if not isinstance(target_smiles, str) or not target_smiles or len(target_smiles) > 2000:
        raise ValueError("Supply the intended target SMILES")
    # RDKit would silently discard a trailing molecule name or enhanced
    # stereo group when normalizing through ordinary isomeric SMILES.
    if not target_smiles.isascii() or any(
        c.isspace() or not c.isprintable() or c in "|~" for c in target_smiles
    ):
        raise ValueError("Supply plain target SMILES without a name or extended annotations")


def compare_route_constructions(target_smiles: str, routes: list[dict[str, Any]]) -> dict[str, Any]:
    """Group observed strategic cuts, retaining uncertain drafts and site-specific source reviews.

    Submit two to five drafts with route_id and ordered forward reactions. On
    review, repeat those drafts with optional evidence copied from the exact
    step and its complete canonical product_bonds. No external calls are made.
    """
    validate_draft_routes(routes)
    validate_draft_target(target_smiles)
    target, _ = indexed_product(target_smiles)
    sites = construction_sites(target)
    records = [_describe(route, trace_route_joins(route["reactions"], target), sites) for route in routes]
    pairs = [_comparison(left, right, sites) for left, right in combinations(records, 2)]
    grouped: dict[str, list[str]] = {}
    promoted = []
    for record in records:
        label = record["route_id"]
        matching = {p["left"] for p in pairs if p["right"] == label and p["relation"] == "same_construction"}
        representative = next((key for key in grouped if key in matching), label)
        grouped.setdefault(representative, []).append(label)
        decisive = [c for c in record["checks"] if c["distinguishes_from"]]
        record["distinguishing_steps"] = [c["step"] for c in decisive]
        record["possible_distinguishing_steps"] = [
            c["step"] for c in record["checks"] if c["possible_difference_from"]
        ]
        if (decisive and record["comparison_complete_in_model"]
                and all(c["status"] == "supported_by_review" for c in decisive)
                and not any(c["status"] in ("adverse_reported", "conflicting") for c in record["checks"])
                and any(p["comparison_complete_in_model"] and p["relation"] == "different_construction"
                        and label in (p["left"], p["right"]) for p in pairs)):
            promoted.append(label)
    complete = {r["route_id"] for r in records if r["comparison_complete_in_model"]}
    groups = [{
        "route_ids": members, "comparison_complete_in_model": all(m in complete for m in members),
        "representative": next((m for m in members if m in promoted), members[0]),
    } for members in grouped.values()]
    return {
        "schema_version": "route_distinctions.v1", "definition_version": "route_distinction_rules.v2",
        "strategic_policy": STRATEGIC_COMPLEXITY_DEFINITION_ID, "target_smiles": target,
        "groups": groups, "pairs": pairs, "routes": records, "promoted_route_ids": promoted,
        "symmetry_limit_reached": not sites.symmetries, "limitations": list(_LIMITATIONS),
        "ranking": "not_performed", "experimental_feasibility": "not_established",
    }
