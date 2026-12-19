"""Search several local cores for experimentally indexed ways to change a draft construction."""

from __future__ import annotations

from collections import Counter
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from time import monotonic
from typing import Any, Callable

from rdkit import Chem

from condition_recommender.fragment_search import FragmentSearchSession
from condition_recommender.processed_catalog import ProcessedCatalog
from reactive_taxonomy.analogue_context import compare_analogue_context
from reactive_taxonomy.analogue_cores import select_analogue_cores
from reactive_taxonomy.fragment_search import indexed_product
from reactive_taxonomy.route_joins import trace_route_joins
from reactive_taxonomy.strategic_complexity import STRATEGIC_COMPLEXITY_DEFINITION_ID

from .alternative_branches import _POOL_LIMIT, _peripheral_edges, _placements, _select
from .alternative_constructions import _Region, _region, _search_region
from .draft_history import project_draft_history
from .intermediate_plans import prepare_intermediates
from .intermediate_reviews import inspect_preparation_step
from .route_constructions import _marked_bonds
from .route_examples import _connectivity

_Record = dict[str, Any]


def _focus(target: str, routes: list[_Record], intermediate: str | None) -> tuple[str, list[_Record], list[str]]:
    """Audit the original routes first, then compare only preparations that actually supply this product."""
    selection = prepare_intermediates(target, routes, None if intermediate is None else [intermediate])
    if intermediate is None:
        return target, routes, selection["warnings"]
    focus, = selection["intermediates"]
    if any(x["product_smiles"] == focus for x in selection["omitted"]):
        raise ValueError("An earlier preparation of this intermediate cannot be resolved")
    prefixes = [{"route_id": p["route_id"], "reactions": p["prefix_reactions"]} for p in selection["positions"]]
    return focus, prefixes, selection["warnings"]


def _draft_joins(focus: str, drafts: list[_Record]) -> list[set[tuple[int, int]]]:
    canonical, order = indexed_product(focus)
    return [
        {tuple(sorted((order[i], order[j])))
         for step in trace_route_joins(r["reactions"], canonical).steps
         for join in step.joins for i, j in join.target_bonds}
        for r in drafts
    ]


def _context(region: _Region, card: _Record, *, focus: str, core: str) -> _Record | None:
    """Require the comparison for every placement, preserving even the unfavorable ones."""
    rows = []
    for src, dst, placed in _placements(region, card, Chem.MolFromSmiles(card["product_smiles"])):
        reverse = {site: i for i, site in enumerate(dst)}
        try:
            rows.append(compare_analogue_context(
                target_smiles=focus, product_smiles=card["product_smiles"], core_smiles=core,
                target_match=dst, product_match=src,
                core_bonds=tuple((reverse[i], reverse[j]) for i, j in placed),
            ))
        except ValueError:
            return None
    if not rows:
        return None
    return {
        "alignments": rows,
        "max_different_sites": max(r["different_site_count"] for r in rows),
        "join_environment_match": all(r["join_environment_match"] for r in rows),
        **{key: any(r[key] for r in rows) for key in (
            "changes_at_join", "changes_adjacent_to_join", "ring_review", "stereo_review",
        )},
    }


def _assess(card: _Record, core: str, complete: bool) -> _Record:
    """Keep local compatibility and draft completeness distinct from source confirmation."""
    context = card["transfer_context"]
    reasons = []
    if not complete:
        reasons.append("incomplete_draft_history")
    if not context["join_environment_match"]:
        reasons.append("join_environment_differs")
    if context["ring_review"] or card["origin_review"]["ring_carbonyl_context"] != "same":
        reasons.append("ring_context_differs")
    cautions = list(card["transfer_cautions"])
    if not complete:
        cautions.append("Check unresolved steps and drafts without a strategic join in this core.")
    if context["changes_adjacent_to_join"]:
        cautions.append("Substitution differs next to a proposed bond. Check competing sites and selectivity.")
    if not context["join_environment_match"]:
        cautions.append("The immediate bond environment differs in at least one placement.")
    for row in context["alignments"]:
        cautions.extend(row["warnings"])
    result = dict(card)
    result["possible_new_bond_options"] = result.pop("new_bond_options")
    return {
        **result, "core_smiles": core, "review_reasons": reasons, "evidence_scope": "unverified_analogue",
        "comparison": card["comparison"] if complete else "indeterminate",
        "transfer_cautions": list(dict.fromkeys(cautions)),
    }


def _attach_sources(
    cards: list[_Record], catalog: ProcessedCatalog, target: Chem.Mol, excluded: Counter,
) -> list[_Record]:
    """Bind the specific reference, complete original materials and outcome before display."""
    references = catalog.references(c["reference_id"] for c in cards if c["reference_id"])
    blocked_target = _connectivity(target)
    usable = []
    for card in cards:
        rx = card["reactants_smiles"] + ">>" + card["product_smiles"]
        if any(_connectivity(Chem.MolFromSmiles(s)) == blocked_target
               for side in rx.split(">>") for s in side.split(".")):
            excluded["target_connectivity"] += 1
            continue
        evidence = inspect_preparation_step({**card, "reaction_smiles": rx}, catalog, references)
        if evidence["gap_reasons"]:
            excluded.update(evidence["gap_reasons"])
            continue
        usable.append({**card, **evidence})
    return usable


def _display(
    cards: list[_Record], focus: str, limit: int, excluded: Counter,
) -> tuple[list[_Record], list[_Record]]:
    """Prefer closer contexts and keep one example per distinct possible bond pattern."""
    molecule = Chem.MolFromSmiles(focus)
    identity = _marked_bonds(molecule)

    def priority(card: _Record) -> tuple:
        ctx = card["transfer_context"]
        return (
            bool(card["review_reasons"]), not ctx["join_environment_match"], ctx["ring_review"],
            len(card["target_bond_options"]) > 1, ctx["changes_at_join"],
            ctx["changes_adjacent_to_join"], ctx["max_different_sites"], -card["product_similarity"],
            card["observation_id"], card["core_smiles"],
        )

    leads, review = [], []
    seen, observations = set(), set()
    for c in sorted(cards, key=priority):
        patterns = {tuple(sorted(identity[molecule.GetBondBetweenAtoms(i, j).GetIdx()] for i, j in opt))
                    for opt in c["possible_new_bond_options"]}
        dest = review if c["review_reasons"] else leads
        if seen.intersection(patterns) or c["observation_id"] in observations:
            excluded["duplicate_site_or_observation"] += 1
        elif len(dest) == limit:
            excluded["display_limit"] += 1
        else:
            seen.update(patterns)
            observations.add(c["observation_id"])
            dest.append(c)
    return leads, review


def find_analogue_constructions(
    *, target_smiles: str, routes: list[_Record], index_path: str | Path, route_step_index: str | Path,
    route_catalog: str | Path, evidence_catalog: str | Path, expected_route_catalog_sha256: str,
    intermediate_smiles: str | None = None, limit: int = 3, timeout_seconds: int = 90,
    progress: Callable[[_Record], None] | None = None, _session: FragmentSearchSession | None = None,
) -> _Record:
    """Find source-linked strategic joins on related substrates after independent drafting.

    Use one to five connected forward drafts. With intermediate_smiles compare
    only the relevant upstream preparations, in returned focus coordinates.
    These are search leads. No precedent is transferred to a proposed substrate.
    """
    if type(limit) is not int or not 1 <= limit <= 6:
        raise ValueError("limit must be an integer from 1 through 6")
    if type(timeout_seconds) is not int or not 1 <= timeout_seconds <= 120:
        raise ValueError("timeout_seconds must be an integer from 1 through 120")
    started = monotonic()
    focus, drafts, warnings = _focus(target_smiles, routes, intermediate_smiles)
    cores = select_analogue_cores(focus, draft_joins=_draft_joins(focus, drafts))
    excluded: Counter = Counter()
    queries, cards, stops = [], [], []
    owner = nullcontext(_session) if _session is not None or not cores else FragmentSearchSession(index_path)
    with owner as session:
        for query in cores:
            remaining = timeout_seconds - int(monotonic() - started)
            if remaining <= 0:
                stops.append("deadline")
                break
            core = query.core_smiles
            region = _region(focus, core, None)
            region, history = project_draft_history(region, drafts, _peripheral_edges(region))
            pool = _search_region(
                region, target_smiles=focus, core_smiles=core, index_path=index_path,
                route_step_index=route_step_index, route_catalog=route_catalog,
                evidence_catalog=evidence_catalog, expected_route_catalog_sha256=expected_route_catalog_sha256,
                limit=_POOL_LIMIT, timeout_seconds=remaining, progress=progress, _session=session, keep_examples=True,
                exclude_target_smiles=target_smiles if intermediate_smiles is not None else None,
            )
            selected, dropped = _select(
                region, pool["constructions"], _POOL_LIMIT, keep_examples=True,
                context_for=partial(_context, focus=focus, core=core),
            )
            excluded.update(dropped)
            queries.append({
                **query.to_dict(), "query_id": region.query_id, "draft_history": history,
                "search_status": pool["search_status"], "stop_reason": pool["stop_reason"],
                "sources": pool["sources"], "retrieval_exclusions": pool["excluded"],
                "screened": len(pool["constructions"]), "excluded": dropped, "warnings": pool["warnings"],
            })
            if pool["search_status"] != "complete":
                stops.extend((pool["stop_reason"] or "partial_source").split(","))
            cards.extend(_assess(c, core, history["comparison_complete_in_model"]) for c in selected)
    if cards:
        cards = _attach_sources(cards, ProcessedCatalog(evidence_catalog), Chem.MolFromSmiles(target_smiles), excluded)
    leads, review = _display(cards, focus, limit, excluded)
    if excluded["display_limit"]:
        stops.append("display_limit")
    if not cores:
        warnings.append("No eligible core in the bounded selection.")
    if not leads:
        warnings.append("No qualifying lead in this sample. Keep independent proposals open.")
    if review:
        warnings.append("Some placements require further review of draft history or local chemistry.")
    return {
        "schema_version": "analogue_constructions.v1", "definition_version": "analogue_selection.v1",
        "strategic_definition": STRATEGIC_COMPLEXITY_DEFINITION_ID,
        "scope": "target" if intermediate_smiles is None else "intermediate",
        "target_smiles": target_smiles, "focus_smiles": focus, "queries": queries,
        "planned_cores": [q.core_smiles for q in cores], "leads": leads, "review_only": review,
        "returned_count": len(leads), "review_only_count": len(review),
        "search_status": "partial" if stops else "complete",
        "stop_reason": ",".join(dict.fromkeys(stops)) or None,
        "excluded": dict(sorted(excluded.items())), "warnings": warnings,
        "limitations": [
            "Indices are zero-based in focus_smiles and the source product. All placements remain hypotheses.",
            "Only the indexed source is observed. Verify the original experiment and the actual isolated product.",
            "Check precursor access, stereo, chemoselectivity and the complete revised route independently.",
            "The search is bounded. An upstream change need not change the main strategy. Misses are neutral.",
        ],
        "ranking": "not_performed", "experimental_feasibility": "not_established",
        "execution": {"elapsed_seconds": round(monotonic() - started, 4)},
    }
