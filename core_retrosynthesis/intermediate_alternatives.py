"""Compare observed preparations at an exact handoff before proposing a revised synthesis."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from condition_recommender.processed_catalog import ProcessedCatalog
from condition_recommender.reported_experiments import experiment_query
from condition_recommender.route_distinctions import compare_route_constructions
from reactive_taxonomy.strategic_complexity import STRATEGIC_COMPLEXITY_DEFINITION_ID

from .experimental_branches import _intermediate_candidates
from .intermediate_plans import prepare_intermediates, substitute_intermediate
from .intermediate_reviews import index_reviews, review_preparations


_Record = dict[str, Any]
_DISPLAY_ORDER = ("supported_branch", "needs_source_review", "unresolved", "repeat", "blocked")
_LIMITATIONS = (
    "Only exact isomeric intermediates in indexed multistep trees are searched. A miss is neutral.",
    "Review the original product and procedure for every source observation. The tool does not read publications.",
    "Unmapped joins are graph hypotheses. Bond indices use the canonical intermediate, starting at zero.",
    "A different preparation need not change the main target disconnection. No credit for the full route.",
    "Replacements are proposals. Verify starting material access, conditions and selectivity independently.",
)


def _compare(position: _Record, reactions: list[str]) -> _Record:
    """Compare whole preparations, including combinations of bonds seen in separate drafts."""
    earlier = position["prefix_reactions"]
    data = compare_route_constructions(position["product_smiles"], [
        {"route_id": "draft", "reactions": earlier},
        {"route_id": "source", "reactions": reactions},
    ])
    pair, = data["pairs"]
    before, after = data["routes"]
    same_materials = (
        Counter(experiment_query(s).materials for s in earlier)
        == Counter(experiment_query(s).materials for s in reactions)
    )
    return {
        "route_id": position["route_id"], "step": position["step"],
        "prefix_steps": position["prefix_steps"], "prefix_reactions": earlier,
        "relation": pair["relation"], "observed_relation": pair["observed_relation"],
        "identical_reactions": same_materials, "comparison_complete_in_model": pair["comparison_complete_in_model"],
        "alignment_ambiguous": pair["alignment_ambiguous"],
        "draft_only": pair["left_only"], "source_only": pair["right_only"],
        "shared_in_draft_coordinates": pair["shared_in_left_coordinates"],
        "draft_unresolved_steps": before["unresolved_steps"], "source_unresolved_steps": after["unresolved_steps"],
        "source_distinguishing_steps": after["distinguishing_steps"],
    }


def _different(comparison: _Record) -> bool:
    return bool(
        comparison["comparison_complete_in_model"] and comparison["relation"] == "different_construction"
        and not comparison["alignment_ambiguous"] and comparison["source_distinguishing_steps"]
        and not comparison["identical_reactions"]
    )


def _assess(
    card: _Record, target: str, positions: list[_Record], drafts: dict[str, _Record], incomplete_history: bool,
) -> _Record:
    """Require a difference against every incumbent and a verified handoff for each proposed use."""
    steps = card["steps"]
    problems = {issue for s in steps for issue in s["gap_reasons"]}
    verdicts = {s["review_status"] for s in steps}
    if verdicts & {"contradicted", "conflicting"}:
        problems.add("adverse_or_conflicting_review")
    if len(steps) > 20:
        problems.add("source_step_limit")
    card.update(comparisons=[], replacements=[], replacement_checks=[], reasons=sorted(problems))
    if problems:
        return {**card, "status": "blocked"}
    if incomplete_history:
        return {**card, "status": "unresolved", "reasons": ["omitted_draft_preparation"]}

    # Use the original atom maps when supplied. Never silently replace a
    # failed mapped comparison with a more convenient unmapped hypothesis.
    reactions = [s["source_reaction_smiles"] for s in steps]
    comparisons = [_compare(p, reactions) for p in positions]
    card["comparisons"] = comparisons
    if any(c["identical_reactions"] or c["relation"] == "same_construction" for c in comparisons):
        return {**card, "status": "repeat", "reasons": ["already_in_one_or_more_drafts"]}
    if not comparisons or not all(_different(c) for c in comparisons):
        return {**card, "status": "unresolved", "reasons": ["incomplete_nested_or_ambiguous_comparison"]}

    for p in positions:
        check = substitute_intermediate(target, drafts[p["route_id"]], p, reactions)
        if check["status"] == "connected" and check["combined_prefix_steps"] != check["inserted_steps"]:
            # A source input can itself be made in the draft. Recheck the
            # actual combined preparation before attributing a new construction.
            combined = [check["reactions"][i - 1] for i in check["combined_prefix_steps"]]
            revised = [_compare(earlier, combined) for earlier in positions]
            check["combined_comparisons"] = revised
            if not all(_different(c) for c in revised):
                check["status"] = "review"
                check["warnings"].append("INHERITED_PREFIX_NOT_DISTINCT")
        entry = {"route_id": p["route_id"], "step": p["step"], **check}
        card["replacement_checks"].append({k: v for k, v in entry.items() if k != "reactions"})
        if check["status"] == "connected" and verdicts == {"confirmed"}:
            card["replacements"].append(entry)
    if not any(c["status"] == "connected" for c in card["replacement_checks"]):
        return {**card, "status": "unresolved", "reasons": ["handoff_requires_review"]}
    if verdicts != {"confirmed"}:
        return {**card, "status": "needs_source_review", "reasons": ["check_each_experimental_product"]}
    return {**card, "status": "supported_branch"}


def _display(cards: list[_Record], limit: int) -> list[_Record]:
    """Keep specific reviewed records visible and cover products before duplicate reports."""
    result = []
    reviewed = [c for c in cards if any(s["reviews"] for s in c["steps"])]
    for group in (reviewed, cards):
        for status in _DISPLAY_ORDER:
            matching = [c for c in group if c["status"] == status and c not in result]
            result.extend(_different_examples(matching, limit - len(result)))
            if len(result) == limit:
                return result
    return result


def _different_examples(matching: list[_Record], limit: int) -> list[_Record]:
    result = []
    products, preparations = set(), set()

    def priority(c: _Record) -> tuple:
        seq = tuple(s["reaction_smiles"] for s in c["steps"])
        return (c["product_smiles"] in products, seq in preparations, c["route_id"])

    while matching and len(result) < limit:
        card = min(matching, key=priority)
        matching.remove(card)
        result.append(card)
        products.add(card["product_smiles"])
        preparations.add(tuple(s["reaction_smiles"] for s in card["steps"]))
    return result


def find_intermediate_alternatives(
    *, target_smiles: str, routes: list[_Record], route_step_index: str | Path,
    route_catalog: str | Path, evidence_catalog: str | Path, expected_route_catalog_sha256: str,
    intermediates: list[str] | None = None, limit: int = 3, reviews: list[_Record] | None = None,
) -> _Record:
    """Return inspected replacement branches separately from deposited leads and rejected transfers.

    Earlier routes run forward to one exact target. Omit intermediates to select
    up to twelve automatically. Read the primary sources, then rerun with
    reviews keyed by observation ID, the displayed reaction and publication.
    The limit affects display only, after screening all bounded candidates.
    """
    if type(limit) is not int or not 1 <= limit <= 12:
        raise ValueError("limit must be an integer from 1 through 12")
    claims = index_reviews(reviews)
    selection = prepare_intermediates(target_smiles, routes, intermediates)
    header, candidates, exclusions = _intermediate_candidates(
        target_smiles=target_smiles, intermediates=selection["intermediates"],
        route_step_index=route_step_index, route_catalog=route_catalog,
        expected_route_catalog_sha256=expected_route_catalog_sha256, evidence_catalog=evidence_catalog,
    )
    unmatched = review_preparations(candidates, ProcessedCatalog(evidence_catalog), claims)
    drafts = {r["route_id"]: r for r in routes}
    positions: dict[str, list[_Record]] = defaultdict(list)
    for position in selection["positions"]:
        positions[position["product_smiles"]].append(position)
    omitted = {p["product_smiles"] for p in selection["omitted"]}

    # Repeated occurrences of the very same observations are one preparation.
    # Preserve separate sources for the same chemistry, including adverse ones.
    seen: set[tuple[str, ...]] = set()
    assessed = []
    for card in candidates:
        key = tuple(s["observation_id"] for s in card["steps"])
        if key in seen:
            exclusions["duplicate_observation_path"] += 1
            continue
        seen.add(key)
        product = card["product_smiles"]
        assessed.append(_assess(card, header["target_smiles"], positions[product], drafts, product in omitted))
    displayed = _display(assessed, limit)
    counts = Counter(c["status"] for c in assessed)
    for row in header["coverage"]:
        row["returned_count"] = sum(c["product_smiles"] == row["product_smiles"] for c in displayed)
    stops = []
    if any(p["reason"] == "INTERMEDIATE_LIMIT" for p in selection["omitted"]):
        stops.append("intermediate_limit")
    if any(row["truncated"] for row in header["coverage"]):
        stops.append("occurrence_limit")
    if len(displayed) < len(assessed):
        stops.append("display_limit")
    warnings = list(selection["warnings"])
    if stops:
        warnings.append("Search or display bounded. Check coverage and stop_reason.")
    if unmatched:
        warnings.append("Some source reviews do not match a retrieved observation, reaction and publication.")
    if counts["blocked"]:
        warnings.append("Source problems present. Inspect blocked_observations even when a card is omitted.")
    blocked = sorted({s["observation_id"] for c in assessed for s in c["steps"]
                      if s["gap_reasons"] or s["review_status"] in {"contradicted", "conflicting"}})
    return {
        **header, "schema_version": "intermediate_alternatives.v1",
        "definition_version": "intermediate_alternative_rules.v1",
        "strategic_definition": STRATEGIC_COMPLEXITY_DEFINITION_ID,
        "selection": selection, "limits": {**header["limits"], "display": limit},
        "search_status": "partial" if stops else "complete", "stop_reason": ",".join(stops) or None,
        "screened_count": len(assessed), "counts": {s: counts[s] for s in _DISPLAY_ORDER},
        "cards": displayed, "returned_count": len(displayed), "exclusions": dict(+exclusions),
        "blocked_observations": blocked, "unmatched_reviews": unmatched, "warnings": warnings,
        "limitations": list(_LIMITATIONS), "ranking": "not_performed", "experimental_feasibility": "not_established",
    }
