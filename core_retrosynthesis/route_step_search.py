"""Retrieve observed core constructions at any depth in qualified multistep trees."""

from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
import sqlite3
from typing import Any

from rdkit import Chem, DataStructs

from condition_recommender.processed_catalog import ProcessedCatalog
from reactive_taxonomy.fragment_search import (
    FragmentQuery, classify_fragment_embedding, compile_fragment_query, fragment_embeddings,
    fragment_search_policy, project_formed_core_bonds, validate_fragment_target,
)
from .processed_routes import ProcessedRouteCatalog
from .route_contract import ReactionRouteTree, iter_molecule_occurrences
from .route_examples import _connectivity, _Excluded, _steps
from .route_step_index import check_step_index, open_readonly, pattern_bits
from .source_origins import _mapped, trace_route_origins


_Bonds = tuple[tuple[int, int], ...]
_Pattern = tuple[_Bonds, ...]
_MAX_CANDIDATES = 80
_MAX_NEIGHBORS = 3


@dataclass(frozen=True)
class _Candidate:
    route_id: str
    reaction_id: str
    mapped: str
    product: str
    bonds: _Bonds
    options: _Pattern
    similarity: float


def _formed_bonds(mapped: str, product: str) -> _Bonds:
    """Check all supplied heavy-atom origins, then compare actual adjacency."""
    return _mapped(mapped, product).formed


def _placements(
    query: FragmentQuery, target: Chem.Mol, target_matches: tuple[tuple[int, ...], ...],
    source_matches: tuple[tuple[int, ...], ...], formed: _Bonds,
) -> dict[_Bonds, _Pattern]:
    """Retain every placement for each distinct set of witnessed source bonds."""
    if not formed:
        return {}
    evidence = {
        "evidence_status": "validated_supplied_mapping",
        "changes": [{"kind": "formed", "product_atoms": pair} for pair in formed],
    }
    # Both the projected changes and source embeddings use the written canonical product.
    order = tuple(range(1 + max(max(match) for match in source_matches)))
    placements: dict[_Bonds, set[_Bonds]] = defaultdict(set)
    for indices in source_matches:
        match = classify_fragment_embedding(query, indices, order, evidence)
        if "constructed" not in match["relationships"]:
            continue
        for destination in target_matches:
            edits = project_formed_core_bonds(match, destination, target)
            if edits:
                key = tuple(sorted(w["product_atoms"] for _, w in edits))
                placements[key].add(tuple(sorted(p for p, _ in edits)))
    return {k: tuple(sorted(v)) for k, v in placements.items()}


def _screen(
    db: sqlite3.Connection, query: FragmentQuery, target: Chem.Mol, target_matches: tuple[tuple[int, ...], ...],
    metadata: dict[str, Any], exclusions: Counter, counts: Counter, stops: set[str],
) -> dict[_Pattern, list[_Candidate]]:
    """Bound verification work for broad cores while preserving explicit partial coverage."""
    policy = fragment_search_policy()
    mask = int.from_bytes(pattern_bits(query.molecule), "little")
    fp = Chem.RDKFingerprint(target)
    pool = defaultdict(list)
    for product, bits in db.execute("SELECT product,bits FROM products ORDER BY rowid"):
        counts["scanned"] += 1
        if not bits or len(bits) * 8 != metadata["pattern_bits"]:
            raise ValueError("Invalid step index fingerprint")
        if int.from_bytes(bits, "little") & mask != mask:
            continue
        if counts["verified_products"] >= policy["max_observations"]:
            stops.add("product_screen_limit")
            break
        counts["verified_products"] += 1
        source = Chem.MolFromSmiles(product)
        matches, capped = fragment_embeddings(query, source, maximum=policy["max_embeddings"])
        if capped:
            stops.add("source_alignment_limit")
            continue
        if not matches:
            continue
        if counts["matched_products"] >= policy["max_matched_products"]:
            stops.add("matched_product_limit")
            break
        counts["matched_products"] += 1
        similarity = DataStructs.TanimotoSimilarity(fp, Chem.RDKFingerprint(source))
        rows = db.execute(
            "SELECT route_id,reaction_id,mapped FROM steps WHERE product=? ORDER BY route_id,reaction_id",
            (product,),
        )
        for rid, rxid, mapped in rows:
            if counts["step_occurrences"] >= policy["max_observations"]:
                stops.add("occurrence_limit")
                return pool
            counts["step_occurrences"] += 1
            try:
                formed = _formed_bonds(mapped, product)
            except ValueError as exc:
                exclusions[str(exc)] += 1
                continue
            for bonds, options in _placements(query, target, target_matches, matches, formed).items():
                pool[options].append(_Candidate(rid, rxid, mapped, product, bonds, options, similarity))
    else:
        if counts["scanned"] != metadata["product_count"]:
            raise ValueError("Incomplete route product fingerprints")
    return pool


def _hydrate(
    item: _Candidate, catalog: ProcessedRouteCatalog, evidence: ProcessedCatalog, connectivity: str,
    excluded_target: str | None = None,
) -> dict[str, Any]:
    """Verify the actual source tree, indexed occurrence and joined observation before use."""
    record = catalog.route(item.route_id, include_tree=True)
    if record["status"] != "validated_tree" or not record.get("tree"):
        raise _Excluded("unqualified_route")
    tree = ReactionRouteTree.from_dict(record["tree"])
    if tree.route_kind != "observed" or tree.reaction_count < 2 or tree.source_route_id != item.route_id:
        raise _Excluded("route_index_mismatch")
    steps = _steps(tree, record["memberships"], evidence, connectivity, excluded_target=excluded_target)
    occurrence = next((node for node in iter_molecule_occurrences(tree)
                       if node.reaction and node.reaction.evidence.source_reaction_id == item.reaction_id), None)
    if (occurrence is None or occurrence.reaction.reaction_smiles != item.mapped
            or occurrence.smiles != item.product):
        raise _Excluded("indexed_step_mismatch")
    step = next(s for s in steps if s["reaction_id"] == item.reaction_id)
    row = evidence.observation(
        step["observation_id"], ("reaction_smiles", "reference_id", "reference_identity", "warnings"),
    )
    # A graph match alone cannot reconcile different supplied atom origins.
    if row["reaction_smiles"] != item.mapped:
        if _formed_bonds(row["reaction_smiles"], item.product) != _formed_bonds(item.mapped, item.product):
            raise _Excluded("conflicting_supplied_formation")

    def observation(oid: str) -> str:
        if oid == step["observation_id"]:
            return row["reaction_smiles"]
        return evidence.observation(oid, ("reaction_smiles",))["reaction_smiles"]

    identity = row.get("reference_identity") or {}
    neighbors = []
    for other in steps:
        if other["step"] in step["depends_on"] or step["step"] in other["depends_on"]:
            neighbors.append({
                "relation": "prior" if other["step"] in step["depends_on"] else "following",
                **{k: other[k] for k in ("step", "reaction_id", "observation_id", "reaction_smiles")},
            })
    return {
        "target_bond_options": [[list(p) for p in option] for option in item.options],
        "observation_count": 1, "known_reference_count": int(bool(row.get("reference_id"))),
        "observation_id": step["observation_id"], "reaction_id": item.reaction_id,
        "reference_id": row.get("reference_id"),
        "citation": identity.get("doi") or identity.get("patent_number") or tree.patent_id or tree.source_reference,
        "reactants_smiles": step["reaction_smiles"].split(">>")[0],
        "_mapped_reaction": item.mapped,
        "source_origins": trace_route_origins(occurrence, steps, observation),
        "product_smiles": item.product, "product_bonds": [list(p) for p in item.bonds],
        "exact_target_component": False, "reported_yield_pct": step["yield_pct"],
        "admission_tier": step["admission_tier"], "admission_reasons": step["admission_reasons"],
        "warnings": sorted(set(tree.warnings) | set(row.get("warnings") or ())),
        "route_context": {
            "route_id": item.route_id, "step": step["step"], "reaction_count": tree.reaction_count,
            "connectivity_scope": record["connectivity_scope"], "neighbors": neighbors[:_MAX_NEIGHBORS],
            "neighbors_truncated": len(neighbors) > _MAX_NEIGHBORS,
        },
    }


def search_route_constructions(
    *, target_smiles: str, core_smiles: str, index_path: Path, route_catalog: Path,
    evidence_catalog: Path, expected_route_catalog_sha256: str, limit: int = 20,
    exclude_target_smiles: str | None = None,
) -> dict[str, Any]:
    """Return one qualified source per core join pattern, using input target coordinates."""
    if type(limit) is not int or not 1 <= limit <= _MAX_CANDIDATES:
        raise ValueError(f"limit must be an integer between 1 and {_MAX_CANDIDATES}")
    core = compile_fragment_query(core_smiles)
    if not core.molecule.GetNumBonds() or not validate_fragment_target(core, target_smiles).matches_target:
        raise ValueError("Choose a connected core containing a target bond")
    target = Chem.MolFromSmiles(target_smiles)
    if any(atom.GetAtomMapNum() for atom in target.GetAtoms()):
        raise ValueError("Remove target atom maps before searching for analogues")
    target_matches, capped = fragment_embeddings(core, target, maximum=fragment_search_policy()["max_embeddings"])
    counts, exclusions, stops = Counter(), Counter(), set()
    with closing(open_readonly(index_path)) as db:
        meta = check_step_index(db, expected_route_catalog_sha256)
        if capped or not target_matches:
            stops.add("target_alignment_limit")
            pool = {}
        else:
            pool = _screen(db, core, target, target_matches, meta, exclusions, counts, stops)
    catalog, evidence = ProcessedRouteCatalog(route_catalog), ProcessedCatalog(evidence_catalog)
    connectivity = _connectivity(target)
    excluded_target = None
    if exclude_target_smiles is not None:
        blocked = Chem.MolFromSmiles(exclude_target_smiles)
        if blocked is None or not blocked.GetNumAtoms():
            raise ValueError("Supply the original target when searching an intermediate")
        excluded_target = _connectivity(blocked)
    cards = []
    for group in pool.values():
        group.sort(key=lambda c: (-c.similarity, c.route_id, c.reaction_id, c.bonds))
    patterns = sorted(pool, key=lambda opt: (-len(opt[0]), -pool[opt][0].similarity, opt))
    for options in patterns:
        if len(cards) >= limit:
            stops.add("pattern_limit")
            break
        for item in pool[options]:
            if counts["hydrated"] >= _MAX_CANDIDATES:
                stops.add("route_validation_limit")
                break
            counts["hydrated"] += 1
            try:
                cards.append(_hydrate(item, catalog, evidence, connectivity, excluded_target))
            except _Excluded as exc:
                exclusions[str(exc)] += 1
                continue
            except KeyError:
                exclusions["missing_source_record"] += 1
                continue
            except ValueError:
                exclusions["invalid_source_or_mapping"] += 1
                continue
            break
    return {
        "schema_version": "route_step_constructions.v1", "index_id": meta["index_id"],
        "definition_version": core.definition_version, "query_id": core.query_id,
        "target_smiles": target_smiles, "core_smiles": core.expression,
        "search_status": "partial" if stops else "complete",
        "stop_reason": ",".join(sorted(stops)) or None,
        "warnings": ["Partial search. Additional constructions may exist."] if stops else [],
        "counts": dict(counts), "exclusions": dict(exclusions),
        "constructions": cards, "returned_count": len(cards),
        "limitations": [
            "Each target placement is a hypothesis. Only the source reaction is recorded.",
            "Neighboring steps may reflect inferred connectivity. Check the original experiment.",
        ],
    }
