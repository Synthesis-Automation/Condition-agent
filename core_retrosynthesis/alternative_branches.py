"""Find source precedents for a different join, plus preparations of draft intermediates.

This is a post-draft comparison. It does not generate a target reaction by
transplanting a source edit, or give experimental credit to such a transfer.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from time import monotonic
from typing import Any, Callable

from rdkit import Chem

from condition_recommender.fragment_search import FragmentSearchSession
from condition_recommender.route_distinctions import validate_draft_target
from reactive_taxonomy.fragment_search import fragment_embeddings, fragment_search_policy
from reactive_taxonomy.strategic_complexity import load_strategic_complexity_definition

from .alternative_constructions import _Bonds, _Region, _json_options, _region, _search_region
from .draft_history import project_draft_history
from .experimental_branches import find_intermediate_branches
from .route_constructions import _marked_bonds

_RULES = "alternative_branch_selection.v4"
# The two searches contribute at most 20 route and 2 x 10 fragment candidates.
_POOL_LIMIT = 40
_MAX_COMPARISONS = 64
_Record = dict[str, Any]


def _external(mol: Chem.Mol, site: int, inside: set[int]) -> list[str]:
    """Describe only the first shell outside the matched core, in a stable order."""
    atom = mol.GetAtomWithIdx(site)
    return sorted(
        f"{bond.GetBondType()}:{other.GetSymbol()}:{other.GetFormalCharge()}:"
        f"{'aromatic' if other.GetIsAromatic() else 'nonaromatic'}"
        for bond in atom.GetBonds()
        if (other := bond.GetOtherAtom(atom)).GetIdx() not in inside
    )


def _placements(
    region: _Region, card: _Record, source: Chem.Mol,
) -> list[tuple[tuple[int, ...], tuple[int, ...], _Bonds]]:
    """Return all compatible placements or none if the alignment cannot be enumerated."""
    matches, capped = fragment_embeddings(
        region.query, source, maximum=fragment_search_policy()["max_embeddings"],
    )
    if capped:
        return []
    observed = {tuple(sorted(e)) for e in card["product_bonds"]}
    allowed = {tuple(map(tuple, opt)) for opt in card["target_bond_options"]}
    core_edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in region.query.molecule.GetBonds()]
    seen = set()
    rows = []
    for src in matches:
        if not observed <= {tuple(sorted((src[i], src[j]))) for i, j in core_edges}:
            continue
        for dst in region.matches:
            mapping = dict(zip(src, dst, strict=True))
            placed = tuple(sorted(tuple(sorted((mapping[i], mapping[j]))) for i, j in observed))
            if placed not in allowed:
                continue
            if len(rows) >= _MAX_COMPARISONS:
                return []
            seen.add(placed)
            rows.append((src, dst, placed))
    return rows if seen == allowed else []


def _transfer_context(region: _Region, card: _Record) -> _Record | None:
    """Compare every compatible core placement without selecting a favorable alignment."""
    source = Chem.MolFromSmiles(card["product_smiles"])
    rows = []
    for src, dst, placed in _placements(region, card, source):
        src_set, dst_set = set(src), set(dst)
        sites = {x for e in placed for x in e}
        differences = []
        for i, j in zip(src, dst, strict=True):
            a = _external(source, i, src_set)
            b = _external(region.target, j, dst_set)
            if a != b:
                differences.append({
                    "product_atom": i, "target_atom": j, "at_join": j in sites,
                    "source_neighbors": a, "target_neighbors": b,
                })
        rows.append({
            "target_bonds": [list(e) for e in placed],
            "differences": sorted(differences, key=lambda x: x["target_atom"]),
            "assigned_target_stereo": sorted(
                j for j in dst if region.target.GetAtomWithIdx(j).GetChiralTag()
                != Chem.ChiralType.CHI_UNSPECIFIED
            ),
        })
    if not rows:
        return None
    return {
        "alignments": rows,
        "max_different_sites": max(len(r["differences"]) for r in rows),
        "changes_at_join": any(d["at_join"] for r in rows for d in r["differences"]),
        "stereo_review": any(r["assigned_target_stereo"] for r in rows),
    }


def _peripheral_edges(region: _Region) -> set[tuple[int, int]]:
    """Keep ring closures and cuts with substantial material on both sides in the core.

    Apply the existing heavy-atom policy to the selected core alone. Large
    substituents outside the query cannot turn a small handle into a scaffold
    split. If a placement can be peripheral, do not claim a strategic cut.
    """
    policy = load_strategic_complexity_definition()["retrosynthetic_reduction"]
    minimum = policy["minimum_substantive_fragment_heavy_atoms"]
    core = region.query.molecule
    peripheral = set()
    for bond in core.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        cut = Chem.RWMol(core)
        cut.RemoveBond(i, j)
        groups = Chem.GetMolFrags(cut)
        if len(groups) == 1:
            continue
        sizes = [sum(core.GetAtomWithIdx(k).GetAtomicNum() > 1 for k in group) for group in groups]
        if min(sizes) < minimum:
            peripheral.update(tuple(sorted((m[i], m[j]))) for m in region.matches)
    return peripheral


def _select(
    region: _Region, cards: list[_Record], limit: int,
    *, keep_examples: bool = False,
    context_for: Callable[[_Region, _Record], _Record | None] = _transfer_context,
) -> tuple[list[_Record], dict[str, int]]:
    """Require a previously unreported site in every placement of the pivotal step."""
    labels = _marked_bonds(region.target)
    identity = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): labels[b.GetIdx()]
                for b in region.target.GetBonds()}
    prior = {identity[edge] for route in region.known_routes for edge in route}
    peripheral = _peripheral_edges(region)
    excluded: Counter[str] = Counter()
    candidates = []
    for position, card in enumerate(cards):
        if card.get("admission_tier") == "rejected" or not card.get("citation"):
            excluded["rejected_or_uncited"] += 1
            continue
        unseen = [tuple(tuple(e) for e in opt if identity[tuple(e)] not in prior)
                  for opt in card["target_bond_options"]]
        if not unseen or not all(unseen):
            excluded["possible_reuse_of_supplied_sites"] += 1
            continue
        new = [tuple(edge for edge in opt if edge not in peripheral) for opt in unseen]
        if not all(new):
            excluded["peripheral_only"] += 1
            continue
        review = card["origin_review"]
        expected = "different_joins" if region.known_routes else "no_history"
        if (review["comparison"] != expected or not review["all_core_atoms_traced"]
                or review["competing_origins"]):
            excluded["unresolved_or_overlapping_origins"] += 1
            continue
        context = context_for(region, card)
        if context is None:
            excluded["incomplete_alignment"] += 1
            continue
        risks = list(review["warnings"])
        if context["max_different_sites"]:
            risks.append("Substitution outside the core differs. Check the listed target sites.")
        if context["changes_at_join"]:
            risks.append("An attachment at a proposed bond endpoint differs from the example.")
        if context["stereo_review"] and "join_environment_match" not in context:
            risks.append("The target has assigned centers in this core. Verify stereochemical access.")
        if review["scope"] != "route":
            risks.append("Only the selected step is traced. Its upstream preparation is open.")
        pattern = tuple(sorted({tuple(sorted(identity[e] for e in opt)) for opt in new}))
        result = {
            **card, "comparison": review["comparison"],
            "new_bond_options": [[list(e) for e in opt] for opt in new],
            "transfer_context": context, "transfer_cautions": risks,
        }
        rank = (
            review["ring_carbonyl_context"] != "same", context["changes_at_join"],
            len(pattern) > 1, context["max_different_sites"], position,
        )
        candidates.append((rank, pattern, result))
    chosen = []
    seen = set()
    for _, pattern, card in sorted(candidates):
        if not keep_examples and any(option in seen for option in pattern):
            excluded["overlapping_new_pattern"] += 1
        elif len(chosen) >= limit:
            excluded["result_limit"] += 1
        else:
            seen.update(pattern)
            chosen.append(card)
    return chosen, dict(sorted(excluded.items()))


def _document_leads(
    region: _Region, cards: list[_Record], alternatives: list[_Record], limit: int,
) -> list[_Record]:
    """Keep distinct publications behind peripheral edits as source locators only."""
    peripheral = _peripheral_edges(region)
    seen = {a["citation"] for a in alternatives}
    leads = []
    for item in cards:
        citation = item.get("citation")
        if not citation or citation in seen or item.get("admission_tier") == "rejected":
            continue
        sites = {tuple(e) for opt in item["target_bond_options"] for e in opt}
        if not sites or not sites <= peripheral:
            continue
        # A recorded peripheral transformation locates a document. It says
        # nothing about how the starting core was made in that publication.
        leads.append({
            **{k: item.get(k) for k in (
                "citation", "observation_id", "reference_id", "reactants_smiles",
                "product_smiles", "admission_tier", "admission_reasons", "warnings",
            )},
            "scope": "peripheral_step_only",
            "caution": "Look up how the source prepared the core. No new scaffold join established.",
        })
        seen.add(citation)
        if len(leads) == limit:
            break
    return leads


def find_alternative_branches(
    *, target_smiles: str, core_smiles: str, known_route_joins: list[list[list[int]]] | None = None,
    routes: list[dict[str, Any]] | None = None,
    index_path: str | Path, route_step_index: str | Path, route_catalog: str | Path,
    evidence_catalog: str | Path, expected_route_catalog_sha256: str,
    intermediates: list[str] | None = None, limit: int = 3, timeout_seconds: int = 90,
    progress: Callable[[_Record], None] | None = None, _session: FragmentSearchSession | None = None,
) -> _Record:
    """Search after drafting, preserving exact intermediate and analogue evidence separately.

    Supply one to five drafts or explicit joins grouped by proposed route.
    Drafts use route_id and ordered forward reactions. Their optional evidence
    has no effect on the search. If any draft has unresolved steps or no
    strategic joins in the core, retain possible leads under review_only.
    Positions use the target as submitted. The lists have separate limits.
    A new site relative to the supplied history is necessary here, but is
    insufficient to establish a distinct, feasible synthesis.
    """
    if type(limit) is not int or not 1 <= limit <= 6:
        raise ValueError("limit must be an integer from 1 through 6")
    if type(timeout_seconds) is not int or not 1 <= timeout_seconds <= 120:
        raise ValueError("timeout_seconds must be an integer from 1 through 120")
    start = monotonic()
    if routes is not None:
        if known_route_joins is not None:
            raise ValueError("Supply either routes or known_route_joins, never both")
        validate_draft_target(target_smiles)
    region = _region(target_smiles, core_smiles, None, known_route_joins)
    history = None
    if routes is not None:
        region, history = project_draft_history(region, routes, _peripheral_edges(region))
    elif not region.known_routes:
        raise ValueError("Supply at least one route in known_route_joins")
    if progress:
        progress({"stage": "checking_intermediate_branches"})
    exact = find_intermediate_branches(
        target_smiles=target_smiles, intermediates=[] if intermediates is None else intermediates,
        route_step_index=route_step_index, route_catalog=route_catalog,
        evidence_catalog=evidence_catalog, expected_route_catalog_sha256=expected_route_catalog_sha256,
        limit=limit,
    )
    remaining = timeout_seconds - int(monotonic() - start)
    if remaining > 0:
        pool = _search_region(
            region, target_smiles=target_smiles, core_smiles=core_smiles, index_path=index_path,
            route_step_index=route_step_index, route_catalog=route_catalog,
            evidence_catalog=evidence_catalog, expected_route_catalog_sha256=expected_route_catalog_sha256,
            limit=_POOL_LIMIT, timeout_seconds=remaining, progress=progress, _session=_session,
        )
    else:
        pool = {
            "search_status": "partial", "stop_reason": "deadline", "constructions": [],
            "sources": {}, "excluded": {}, "warnings": ["No time left for analogue search."],
        }
    alternatives, excluded = _select(region, pool["constructions"], limit)
    leads = _document_leads(region, pool["constructions"], alternatives, limit)
    warnings = list(pool["warnings"]) + list(exact["warnings"])
    if not alternatives:
        warnings.append("No qualifying new site in this sample. Keep untested strategies open.")
    review_only = []
    if history is not None:
        warnings.extend(history["warnings"])
        if not history["comparison_complete_in_model"]:
            for card in alternatives:
                card["comparison"] = "indeterminate"
                card["possible_new_bond_options"] = card.pop("new_bond_options")
                card["needs_comparison_review"] = True
                card["transfer_cautions"].append("Some earlier constructions are unknown. Verify any difference.")
            review_only, alternatives = alternatives, []
    reasons = [pool.get("stop_reason")]
    if exact["search_status"] != "complete":
        reasons.append("intermediate_search_incomplete")
    partial = pool["search_status"] != "complete" or exact["search_status"] != "complete"
    return {
        "schema_version": "alternative_branches.v2", "definition_version": _RULES,
        "strategic_definition": load_strategic_complexity_definition()["definition_id"],
        "fragment_definition_version": region.definition_version, "query_id": region.query_id,
        "target_smiles": target_smiles, "core_smiles": core_smiles,
        "known_route_joins": _json_options(region.known_routes),
        "draft_history": history, "review_only": review_only, "review_only_count": len(review_only),
        "search_status": "partial" if partial else "complete",
        "stop_reason": ",".join(filter(None, reasons)) or None,
        "alternatives": alternatives, "branches": exact["branches"],
        "document_leads": leads, "document_lead_count": len(leads),
        "sources": pool["sources"], "retrieval_exclusions": pool["excluded"],
        "excluded": excluded, "screened_patterns": len(pool["constructions"]),
        "intermediate_search": {k: v for k, v in exact.items() if k != "branches"},
        "returned_count": len(alternatives) + len(exact["branches"]),
        "warnings": warnings,
        "limitations": [
            "Each new site is relative to supplied joins only. Check the whole earlier plan.",
            "Acyclic splits need two substantial fragments within the chosen core.",
            "Target and product indices are zero-based in the respective SMILES. Placements are hypotheses.",
            "First-shell differences omit distal effects, stereochemical compatibility and reaction conditions.",
            "An exact intermediate preparation may repeat the draft. It earns no diversity credit by itself.",
            "Document leads are peripheral observations only and are excluded from returned_count.",
            "Review-only candidates are excluded from returned_count and carry no claim of novelty.",
            "Inspect each original experiment. Inferred source connections do not establish feasibility.",
        ],
        "execution": {"elapsed_seconds": round(monotonic() - start, 4)},
    }
