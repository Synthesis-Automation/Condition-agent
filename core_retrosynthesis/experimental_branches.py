"""Recover a connected preparation of an exact intermediate from one observed tree."""

from __future__ import annotations

from collections import Counter
from contextlib import closing
from pathlib import Path
from typing import Any

from rdkit import Chem

from condition_recommender.processed_catalog import ProcessedCatalog
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from .processed_routes import ProcessedRouteCatalog
from .route_contract import ReactionRouteTree, iter_molecule_occurrences, validate_route_tree
from .route_examples import _connectivity, _Excluded, _steps
from .route_step_index import check_step_index, open_readonly
from .source_origins import _assignment_key, _mapped


_INTERMEDIATES = 12
_OCCURRENCES_PER_PRODUCT = 16
_MAX_BRANCHES = 6


def _molecule(value: str) -> Chem.Mol:
    if not isinstance(value, str) or not value or any(c.isspace() for c in value):
        raise ValueError("Provide one plain molecule SMILES per structure")
    mol = Chem.MolFromSmiles(value)
    if (mol is None or len(Chem.GetMolFrags(mol)) != 1
            or any(a.HasProp("molAtomMapNumber") or not a.GetAtomicNum() for a in mol.GetAtoms())):
        raise ValueError("Provide a connected molecule without atom maps or wildcards")
    return mol


def _check_agents(reaction: str, target: str) -> None:
    fields = split_reaction_fields(reaction)
    if len(fields) != 3:
        raise _Excluded("invalid_source_reaction")
    if fields[1]:
        agents = Chem.MolFromSmiles(fields[1])
        if agents is None:
            raise _Excluded("invalid_source_agents")
        for atom in agents.GetAtoms():
            atom.SetAtomMapNum(0)
        if any(_connectivity(mol) == target for mol in Chem.GetMolFrags(agents, asMols=True)):
            raise _Excluded("exact_target_occurrence")


def _branch(
    product: str, route_id: str, reaction_id: str, mapped: str, target: str,
    catalog: ProcessedRouteCatalog, evidence: ProcessedCatalog,
) -> dict[str, Any]:
    record = catalog.route(route_id, include_tree=True)
    if record["status"] != "validated_tree" or not record.get("tree"):
        raise _Excluded("unqualified_route")
    tree = ReactionRouteTree.from_dict(record["tree"])
    if (tree.route_kind != "observed" or tree.source_route_id != route_id
            or tree.reaction_count < 2 or not validate_route_tree(tree).valid):
        raise _Excluded("route_index_mismatch")
    nodes = {}
    for node in iter_molecule_occurrences(tree):
        if node.reaction:
            rid = node.reaction.evidence.source_reaction_id
            if rid in nodes:
                raise _Excluded("nonunique_or_missing_step")
            nodes[rid] = node
            _check_agents(node.reaction.reaction_smiles, target)
    root = nodes.get(reaction_id)
    if root is None or root.smiles != product or root.reaction.reaction_smiles != mapped:
        raise _Excluded("indexed_step_mismatch")
    # Follow occurrence links, never splice other hits on the same molecular graph.
    pending = [root]
    wanted = set()
    while pending:
        node = pending.pop()
        wanted.add(node.occurrence_id)
        pending.extend(c for c in node.reaction.children if c.reaction)
    steps = _steps(tree, record["memberships"], evidence, target, branch_nodes=wanted)
    warnings = set(tree.warnings)
    for step in steps:
        if step["admission_tier"] == "rejected":
            raise _Excluded("rejected_observation")
        row = step.pop("_joined_observation")
        node = nodes[step["reaction_id"]]
        source = node.reaction.reaction_smiles
        joined = row["reaction_smiles"]
        if joined != source:
            _check_agents(joined, target)
            try:
                agrees = (_assignment_key(_mapped(source, node.smiles))
                          == _assignment_key(_mapped(joined, node.smiles)))
            except ValueError as exc:
                raise _Excluded("unresolved_atom_origins") from exc
            if not agrees:
                raise _Excluded("conflicting_atom_origins")
        identity = row.get("reference_identity") or {}
        citation = (identity.get("doi") or identity.get("patent_number")
                    or tree.patent_id or tree.source_reference)
        if not (citation or row.get("reference_id")):
            raise _Excluded("missing_reference")
        step.update(citation=citation, reference_id=row.get("reference_id"))
        warnings.update(row.get("warnings") or ())
    return {
        "product_smiles": product, "route_id": route_id, "citation": steps[-1]["citation"],
        "connectivity_scope": record["connectivity_scope"], "reaction_count": len(steps),
        "steps": steps, "warnings": sorted(warnings),
    }


def _select(
    cards: list[dict[str, Any]], limit: int, exclusions: Counter,
) -> tuple[list[dict[str, Any]], bool]:
    """Collapse equivalent or nested preparations but allow different paths to a shared join."""
    unique = {}
    for card in cards:
        graphs = frozenset(step["reaction_smiles"] for step in card["steps"])
        if graphs in unique:
            exclusions["duplicate_branch"] += 1
        else:
            unique[graphs] = card
    pool = [g for g in unique if not any(g < other for other in unique)]
    exclusions["contained_branch"] += len(unique) - len(pool)

    selected, products, seen = [], set(), set()

    def priority(graphs: frozenset[str]) -> tuple:
        card = unique[graphs]
        # A normalized final reaction includes both the product and its precursor set.
        return (card["product_smiles"] in products, card["steps"][-1]["reaction_smiles"] in seen,
                len(graphs & seen), -len(graphs), card["route_id"])

    while pool and len(selected) < limit:
        best = min(pool, key=priority)
        pool.remove(best)
        card = unique[best]
        selected.append(card)
        products.add(card["product_smiles"])
        seen.update(best)
    return selected, bool(pool)


def _intermediate_candidates(
    *, target_smiles: str, intermediates: list[str], route_step_index: str | Path,
    route_catalog: str | Path, evidence_catalog: str | Path,
    expected_route_catalog_sha256: str,
) -> tuple[dict[str, Any], list[dict[str, Any]], Counter]:
    """Bound database reads before selection, retaining each observation for review."""
    if not isinstance(intermediates, list) or len(intermediates) > _INTERMEDIATES:
        raise ValueError(f"intermediates must be a list of up to {_INTERMEDIATES} SMILES")
    target = _molecule(target_smiles)
    connectivity = _connectivity(target)
    products = sorted({Chem.MolToSmiles(_molecule(s)) for s in intermediates})
    catalog, evidence = ProcessedRouteCatalog(route_catalog), ProcessedCatalog(evidence_catalog)
    coverage, cards, exclusions = [], [], Counter()
    with closing(open_readonly(Path(route_step_index))) as db:
        meta = check_step_index(db, expected_route_catalog_sha256)
        for product in products:
            if _connectivity(Chem.MolFromSmiles(product)) == connectivity:
                exclusions["target_as_intermediate"] += 1
                continue
            count = db.execute("SELECT COUNT(*) FROM steps WHERE product=?", (product,)).fetchone()[0]
            rows = db.execute(
                "SELECT route_id,reaction_id,mapped FROM steps WHERE product=? "
                "ORDER BY route_id,reaction_id,mapped LIMIT ?", (product, _OCCURRENCES_PER_PRODUCT),
            ).fetchall()
            before = len(cards)
            for route_id, reaction_id, mapped in rows:
                try:
                    card = _branch(product, route_id, reaction_id, mapped, connectivity, catalog, evidence)
                    cards.append(card)
                except _Excluded as exc:
                    exclusions[str(exc)] += 1
                except KeyError:
                    exclusions["missing_source_record"] += 1
            coverage.append({
                "product_smiles": product, "occurrence_count": count, "examined_count": len(rows),
                "qualified_count": len(cards) - before, "truncated": len(rows) < count,
            })
    return {
        "index_id": meta["index_id"], "target_smiles": Chem.MolToSmiles(target),
        "coverage": coverage, "limits": {
            "intermediates": _INTERMEDIATES, "occurrences_per_product": _OCCURRENCES_PER_PRODUCT,
        },
    }, cards, exclusions


def find_intermediate_branches(
    *, target_smiles: str, intermediates: list[str], route_step_index: str | Path,
    route_catalog: str | Path, evidence_catalog: str | Path,
    expected_route_catalog_sha256: str, limit: int = 3,
) -> dict[str, Any]:
    """Look up exact isomeric products and return independent, forward-ordered source branches."""
    if type(limit) is not int or not 1 <= limit <= _MAX_BRANCHES:
        raise ValueError(f"limit must be an integer between 1 and {_MAX_BRANCHES}")
    header, cards, exclusions = _intermediate_candidates(
        target_smiles=target_smiles, intermediates=intermediates, route_step_index=route_step_index,
        route_catalog=route_catalog, evidence_catalog=evidence_catalog,
        expected_route_catalog_sha256=expected_route_catalog_sha256,
    )
    coverage = header["coverage"]
    selected, capped = _select(cards, limit, exclusions)
    returned = Counter(card["product_smiles"] for card in selected)
    for item in coverage:
        item["returned_count"] = returned[item["product_smiles"]]
    stops = []
    if any(item["truncated"] for item in coverage):
        stops.append("occurrence_limit")
    if capped:
        stops.append("branch_limit")
    return {
        **header, "schema_version": "intermediate_branches.v1",
        "search_status": "partial" if stops else "complete",
        "partial": bool(stops), "stop_reason": ",".join(stops) or None,
        "limits": {**header["limits"], "branches": limit},
        "exclusions": dict(+exclusions), "returned_count": len(selected), "branches": selected,
        "warnings": ["Partial search. Additional preparations may exist."] if stops else [],
        "limitations": [
            "Exact isomeric products in indexed multistep source trees only. Missing hits carry no penalty.",
            "Connectivity may be inferred. Check the original experiment and step admission flags.",
            "Each branch ends at its named intermediate. Any continuation to the target is a proposal.",
        ],
    }
