"""Reconstruct source-linked, forward-ordered examples from similar route targets."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
from typing import Any

from rdkit import Chem

from condition_recommender.conversion.identities import canonical_reaction_identity
from condition_recommender.processed_catalog import ProcessedCatalog
from condition_registry.models import CONDITION_RECIPE_COMPONENT_BUCKETS
from .processed_routes import ProcessedRouteCatalog
from .route_contract import ReactionRouteTree, iter_molecule_occurrences
from .route_similarity import search_route_candidates


_FIELDS = ("reaction_smiles", "yield_pct", "time_h", "temperature_c", "resolved_recipe",
           "admission_tier", "admission_reasons", "reference_identity")
_MAX_CARD_BYTES = 12_000
_CANDIDATES = 30


class _Excluded(ValueError):
    """A failed qualification excludes the entire sequence without bridging gaps."""


def _conditions(row: dict[str, Any], agents: tuple[str, ...]) -> dict[str, Any]:
    """Preserve raw agent graphs, including disconnected ions, without guessing roles."""
    recipe = row.get("resolved_recipe") or {}
    values = {k: row.get(k) if row.get(k) is not None else recipe.get(k)
              for k in ("temperature_c", "time_h", "atmosphere")}
    if agents:
        values["agents_smiles"] = ".".join(agents)
    else:
        raw = [item["raw_identifier"] for bucket in CONDITION_RECIPE_COMPONENT_BUCKETS
               for item in recipe.get(bucket, ()) if item.get("raw_identifier")]
        if raw:
            values["reported_identifiers"] = raw
    return {k: v for k, v in values.items() if v is not None}


def _connectivity(mol: Chem.Mol) -> str:
    """Exclude direct target occurrences even when stereo annotation differs."""
    copy = Chem.Mol(mol)
    Chem.RemoveStereochemistry(copy)
    return Chem.MolToSmiles(copy)


def _steps(
    tree: ReactionRouteTree, members: list[dict[str, Any]], evidence: ProcessedCatalog,
    query_graph: str, *, branch_nodes: set[str] | None = None,
    excluded_target: str | None = None,
) -> list[dict[str, Any]]:
    """Join by source occurrence, verify both graph sides, and order by dependencies."""
    by_id = {m["reaction_id"]: m for m in members}
    if len(by_id) != len(members) or len(members) != tree.reaction_count:
        raise _Excluded("nonunique_or_missing_step")
    numbers: dict[str, int] = {}
    steps = []
    for node in reversed(list(iter_molecule_occurrences(tree))):
        mol = Chem.MolFromSmiles(node.smiles)
        if mol is None:
            raise _Excluded("invalid_molecule")
        if _connectivity(mol) in (query_graph, excluded_target):
            raise _Excluded("exact_target_occurrence")
        rxn = node.reaction
        # Always screen the full source tree for the query, even when hydrating
        # only the connected upstream preparations of one internal occurrence.
        if not rxn or (branch_nodes is not None and node.occurrence_id not in branch_nodes):
            continue
        rid = rxn.evidence.source_reaction_id
        member = by_id.pop(rid, None)
        if (rxn.evidence.evidence_kind != "observed" or not member or member["join_status"] != "resolved"
                or len(member["observation_ids"]) != 1
                or member.get("structural_disposition", "structural_precedent") != "structural_precedent"):
            raise _Excluded("unresolved_step_membership")
        oid, = member["observation_ids"]
        fields = _FIELDS if branch_nodes is None else _FIELDS + ("reference_id", "warnings")
        row = evidence.observation(oid, fields)
        if row.get("reaction_id") != rid or row.get("observation_id") != oid:
            raise _Excluded("source_identity_mismatch")
        patent = (row.get("reference_identity") or {}).get("patent_number")
        if tree.patent_id and patent and tree.patent_id != patent:
            raise _Excluded("source_patent_mismatch")
        disposition = next(evidence.source_step_dispositions(observation_id=oid), None)
        if disposition != (oid, rid, ()):
            raise _Excluded("source_structure_excluded")
        source = canonical_reaction_identity(rxn.reaction_smiles)
        joined = canonical_reaction_identity(row.get("reaction_smiles", ""))
        if (not source or not joined or joined.reaction_id != source.reaction_id
                or source.products != (node.smiles,)
                or source.reactants != tuple(sorted(c.smiles for c in rxn.children))):
            raise _Excluded("reaction_graph_mismatch")
        if source.agents and joined.agents and source.agents != joined.agents:
            raise _Excluded("conflicting_agent_graphs")
        numbers[node.occurrence_id] = len(steps) + 1
        steps.append({
            "step": len(steps) + 1,
            "depends_on": sorted(numbers[c.occurrence_id] for c in rxn.children if c.reaction),
            "reaction_id": rid, "observation_id": oid,
            "reaction_smiles": ".".join(source.reactants) + ">>" + node.smiles,
            "conditions": _conditions(row, source.agents or joined.agents),
            "yield_pct": row.get("yield_pct"),
            "admission_tier": row.get("admission_tier"),
            "admission_reasons": row.get("admission_reasons", []),
        })
        if branch_nodes is not None:
            # Private for the branch caller's additional origin and citation checks.
            steps[-1]["_joined_observation"] = row
    return steps


def _card(
    candidate: dict[str, Any], query: Chem.Mol, catalog: ProcessedRouteCatalog,
    evidence: ProcessedCatalog,
) -> dict[str, Any]:
    record = catalog.route(candidate["route_id"], include_tree=True)
    if record["status"] != "validated_tree" or not record.get("tree"):
        raise _Excluded("unqualified_route")
    tree = ReactionRouteTree.from_dict(record["tree"])
    if (tree.route_kind != "observed" or tree.source_route_id != candidate["route_id"]
            or tree.reaction_count < 2 or tree.reaction_count != candidate["reaction_count"]
            or tree.target_smiles != candidate["target_smiles"]):
        raise _Excluded("route_index_mismatch")
    steps = _steps(tree, record["memberships"], evidence, _connectivity(query))
    analogue = Chem.MolFromSmiles(tree.target_smiles)
    return {
        "route_id": tree.source_route_id, "target_smiles": tree.target_smiles,
        "citation": tree.patent_id or tree.source_reference,
        "similarity": candidate["similarity"], "same_scaffold": candidate["same_scaffold"],
        "weak_similarity": candidate["weak_similarity"], "scaffold_smiles": candidate["scaffold_smiles"],
        "heavy_atom_delta_vs_query": analogue.GetNumHeavyAtoms() - query.GetNumHeavyAtoms(),
        "ring_delta_vs_query": analogue.GetRingInfo().NumRings() - query.GetRingInfo().NumRings(),
        "connectivity_scope": record["connectivity_scope"],
        "reaction_count": tree.reaction_count, "longest_linear_sequence": tree.maximum_depth,
        "steps": steps, "warnings": list(tree.warnings),
    }


def find_similar_routes(
    target_smiles: str, *, index_path: Path, route_catalog: Path, evidence_catalog: Path,
    expected_route_catalog_sha256: str, limit: int = 3,
) -> dict[str, Any]:
    """Find qualified source trees, keeping distinct references and targets visible."""
    if type(limit) is not int or not 1 <= limit <= 5:
        raise ValueError("limit must be an integer from 1 through 5")
    result = search_route_candidates(
        index_path, target_smiles, expected_route_catalog_sha256=expected_route_catalog_sha256,
        limit=_CANDIDATES,
    )
    query = Chem.MolFromSmiles(result["target_smiles"])
    catalog, evidence = ProcessedRouteCatalog(route_catalog), ProcessedCatalog(evidence_catalog)
    routes: list[dict[str, Any]] = []
    references: set[str] = set()
    targets: set[str] = set()
    signatures: set[tuple[str, ...]] = set()
    exclusions: Counter[str] = Counter()
    examined = 0
    for weak in (False, True):
        deferred = []
        for candidate in result["candidates"]:
            if len(routes) >= limit:
                break
            if candidate["weak_similarity"] != weak:
                continue
            examined += 1
            try:
                card = _card(candidate, query, catalog, evidence)
            except _Excluded as exc:
                exclusions[str(exc)] += 1
                continue
            except KeyError:
                exclusions["missing_source_record"] += 1
                continue
            if len(json.dumps(card, ensure_ascii=False).encode()) > _MAX_CARD_BYTES:
                exclusions["route_exceeds_card_budget"] += 1
                continue
            signature = tuple(sorted(s["reaction_smiles"] for s in card["steps"]))
            if signature in signatures:
                exclusions["duplicate_sequence"] += 1
                continue
            signatures.add(signature)
            if card["citation"] in references or card["target_smiles"] in targets:
                deferred.append(card)
                continue
            references.add(card["citation"])
            targets.add(card["target_smiles"])
            routes.append(card)
        routes.extend(deferred[:limit - len(routes)])
    warnings = list(result.get("warnings", []))
    if not routes:
        warnings.append("No qualifying analogue in the shortlist. Other routes may exist.")
    if any(r["weak_similarity"] for r in routes):
        warnings.append("Weak analogues require additional scrutiny.")
    return {
        "schema_version": "similar_route_examples.v1", "target_smiles": result["target_smiles"],
        "search_status": "bounded_shortlist", "index_id": result["index_id"],
        "scaffold_smiles": result["scaffold_smiles"], "ranking": result["ranking"],
        "weak_similarity_below": result["weak_similarity_below"],
        "indexed_route_count": result["indexed_route_count"],
        "excluded_exact_count": result["excluded_exact_count"],
        "candidate_count": len(result["candidates"]), "examined_count": examined,
        "exclusions": dict(exclusions), "returned_count": len(routes), "routes": routes,
        "warnings": warnings,
        "limitations": [
            "Connectivity is inferred. Step order respects dependencies. Independent branches may run in either order.",
            "Conditions are partial source records. Agent graphs can include workup materials. Verify original procedures.",
            "Similarity describes products only. Check substrate changes, selectivity and sourcing before transfer.",
            "Distinct targets and references are preferred within similarity tiers. Patent families may overlap.",
        ],
    }
