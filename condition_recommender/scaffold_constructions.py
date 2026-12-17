"""Compact, source-linked examples of bonds made inside a chosen target core."""

from __future__ import annotations

from collections import defaultdict
from contextlib import nullcontext
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from time import monotonic
from typing import Any, Callable

from rdkit import Chem, DataStructs

from reactive_taxonomy.chemistry.molecule_components import canonical_material_side
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.fragment_search import (
    compile_fragment_query, fragment_embeddings, fragment_search_policy,
    indexed_product, project_formed_core_bonds, validate_fragment_target,
)
from .fragment_search import (
    FragmentSearchSession, _ProductWindow, _validate_search_bounds, search_fragment_precedents,
)


_Bonds = tuple[tuple[int, int], ...]
_Pattern = tuple[_Bonds, ...]


@dataclass(frozen=True)
class _Example:
    observation_id: str
    reference_id: str | None
    product_smiles: str
    component_index: int
    source_bonds: _Bonds
    similarity: float


def _card(
    hit: dict[str, Any], pattern: _Pattern, examples: list[_Example], target: str,
) -> dict[str, Any]:
    """Keep structures, evidence identifiers and uncertainty tied to one observation."""
    best = examples[0]
    record = hit["record"]
    reactants, _, products = split_reaction_fields(record["reaction_smiles"])
    product, order = indexed_product(products.split(".")[best.component_index])
    if product != best.product_smiles:
        raise ValueError("Indexed construction product differs from the source record")
    positions = {atom: i for i, atom in enumerate(order)}
    bonds = sorted(sorted(positions[a] for a in pair) for pair in best.source_bonds)
    identity = record.get("reference_identity") or {}
    citation = identity.get("doi") or identity.get("patent_number") or identity.get("raw_reference")
    return {
        "target_bond_options": [[list(pair) for pair in option] for option in pattern],
        "observation_count": len({e.observation_id for e in examples}),
        "known_reference_count": len({e.reference_id for e in examples if e.reference_id}),
        "observation_id": best.observation_id,
        "reaction_id": hit["reaction_id"],
        "reference_id": best.reference_id,
        "citation": citation if isinstance(citation, str) else None,
        "reactants_smiles": canonical_material_side(reactants) or reactants,
        "product_smiles": product,
        "product_bonds": bonds,
        "exact_target_component": product == target,
        "reported_yield_pct": record.get("yield_pct"),
        "admission_tier": hit.get("admission_tier"),
        "admission_reasons": hit.get("admission_reasons"),
        "warnings": hit["warnings"],
    }


def find_scaffold_constructions(
    index_path: str | Path, target_smiles: str, core_smiles: str, limit: int = 5,
    timeout_seconds: int = 30, *,
    analogues_only: bool = False,
    progress: Callable[[dict[str, Any]], None] | None = None,
    _session: FragmentSearchSession | None = None,
    _additional_page: bool = False,
) -> dict[str, Any]:
    """Group resolved internal joins by their possible placements on the target.

    Every option keeps simultaneous joins together. Symmetric placements and
    multiple occurrences of the same core remain alternatives. Only the best
    example for each pattern is hydrated, after graph and mapping checks.
    In analogue mode exclude the target connectivity before choosing that
    representative, even when stereochemical annotations differ.
    Internal two-page mode ranks the next confirmed products separately
    after a breadth limit. Both pages share one library and time budget.
    """
    if type(analogues_only) is not bool:
        raise ValueError("analogues_only must be a boolean")
    if type(_additional_page) is not bool:
        raise ValueError("_additional_page must be a boolean")
    window = _ProductWindow(monotonic()) if _additional_page else None
    core = compile_fragment_query(core_smiles)
    if core.molecule.GetNumBonds() == 0:
        raise ValueError("Choose a connected core containing at least one bond")
    validation = validate_fragment_target(core, target_smiles)
    if not validation.matches_target:
        raise ValueError("core_smiles does not match target_smiles. Preserve ring systems and specified stereo.")
    canonical = validation.target_smiles
    target = Chem.MolFromSmiles(canonical)
    alignments, capped = fragment_embeddings(
        core, target, maximum=fragment_search_policy()["max_embeddings"],
    )
    target_fp = Chem.RDKFingerprint(target)
    groups: dict[_Pattern, list[_Example]] = defaultdict(list)
    observed: dict[str, set[str]] = defaultdict(set)

    @lru_cache(maxsize=512)
    def connectivity(smiles: str) -> str:
        molecule = Chem.MolFromSmiles(smiles)
        Chem.RemoveStereochemistry(molecule)
        return Chem.MolToSmiles(molecule)

    @lru_cache(maxsize=512)
    def similarity(smiles: str) -> float:
        fp = Chem.RDKFingerprint(Chem.MolFromSmiles(smiles))
        return DataStructs.TanimotoSimilarity(target_fp, fp)

    def rank(example: _Example) -> tuple[Any, ...]:
        return (example.product_smiles != canonical, not example.reference_id,
                -example.similarity, example.observation_id, example.component_index,
                example.source_bonds)

    def representatives(hits: list[dict[str, Any]]) -> list[dict[str, Any]]:
        if _additional_page:
            for hit in hits:
                for relationship in hit["relationships"]:
                    observed[relationship].add(hit["observation_id"])
        if capped:
            return []
        by_id = {hit["observation_id"]: hit for hit in hits}
        for hit in hits:
            for match in hit["matches"]:
                if "constructed" not in match["relationships"]:
                    continue
                if analogues_only and (
                    connectivity(match["product_smiles"]) == connectivity(canonical)
                    or "PARTIAL_ATOM_MAPPING" in hit["warnings"]
                ):
                    continue
                first = project_formed_core_bonds(match, alignments[0], target)
                if not first:
                    continue
                options = {tuple(sorted(pair for pair, _ in first))}
                for alignment in alignments[1:]:
                    joins = project_formed_core_bonds(match, alignment, target)
                    options.add(tuple(sorted(pair for pair, _ in joins)))
                source_bonds = tuple(sorted(tuple(sorted(w["product_atoms"])) for _, w in first))
                groups[tuple(sorted(options))].append(_Example(
                    hit["observation_id"], hit["reference_id"], match["product_smiles"],
                    match["product_component_index"], source_bonds, similarity(match["product_smiles"]),
                ))
        for examples in groups.values():
            examples.sort(key=rank)
        # A multi-product observation may represent several patterns.
        ids = dict.fromkeys(examples[0].observation_id for _, examples in ordered_groups()[:limit])
        return [by_id[oid] for oid in ids]

    def ordered_groups() -> list[tuple[_Pattern, list[_Example]]]:
        return sorted(groups.items(), key=lambda item: (rank(item[1][0]), item[0]))

    _validate_search_bounds(limit, timeout_seconds)
    cards, pages = [], []
    patterns: set[_Pattern] = set()
    executions = []
    missing = set()
    truncated = False
    with (FragmentSearchSession(index_path) if _additional_page and _session is None
          else nullcontext(_session)) as session:
        for page in (1, 2):
            groups.clear()
            search = search_fragment_precedents(
                index_path, core_smiles, limit=limit, timeout_seconds=timeout_seconds,
                target_smiles=canonical, progress=progress, _session=session,
                _sample_broad_matches=True, _select_hits=representatives, _window=window,
            )
            truncated |= bool(search.get("output_truncated"))
            patterns.update(groups)
            hydrated = {h["observation_id"]: h for h in search["hits"]}
            before = len(cards)
            for pattern, examples in ordered_groups()[:limit]:
                best = examples[0]
                hit = hydrated.get(best.observation_id)
                if hit is None:
                    continue
                card = _card(hit, pattern, examples, canonical)
                if _additional_page:
                    card.update(page=page, _mapped_reaction=hit["record"]["reaction_smiles"],
                                _product_component_index=best.component_index)
                cards.append(card)
            if window is None:
                break
            executions.append(search["execution"])
            info = search["window"]
            pages.append({
                "page": page, "matched_product_count": info["matched_product_count"],
                "search_status": search["search_status"], "stop_reason": search["stop_reason"],
                "resolved_pattern_count": len(groups), "returned_count": len(cards) - before,
                "source_coverage_complete": search["source_coverage_complete"],
                "embedding_truncated": info["embedding_truncated"],
                "output_truncated": bool(search.get("output_truncated")),
            })
            if info["embedding_truncated"]:
                missing.add("embedding_limit")
            if len(groups) > limit:
                missing.add("source_shortlist")
            if page == 2 or info["next_id"] is None or capped:
                break
            window = _ProductWindow(window.started, info["next_id"])
            if progress:
                progress({"stage": "additional_fragment_page", "page": 2})

    status = search["search_status"]
    reason = search["stop_reason"] or ("target_alignment_limit" if capped else None)
    execution = search["execution"]
    counts = {k: v["value"] for k, v in search["relationship_groups"].items()}
    if window is not None:
        counts = {k: len(observed[k]) for k in counts}
        elapsed = monotonic() - window.started
        execution = {"pages": executions, "elapsed_seconds": round(elapsed, 6)}
        if truncated:
            missing.add("output_limit")
        if not search["source_coverage_complete"]:
            missing.add("source_scope")
        if elapsed >= timeout_seconds:
            missing.add("deadline")
        if missing:
            if reason:
                missing.add(reason)
            status, reason = "partial", ",".join(sorted(missing))
    warnings = []
    if capped:
        warnings.append("Too many target alignments to project safely. Choose a more specific core.")
    if status != "complete":
        warnings.append("Partial sample only. Include a substituent or a larger ring system to narrow the search.")
    if truncated:
        warnings.append("Source size limit removed examples.")
    if not cards:
        warnings.append("No resolved example returned. Other sources or constructions may exist.")
    return {
        "schema_version": "scaffold_constructions.v1",
        "definition_version": core.definition_version, "query_id": core.query_id,
        "index_id": search["index_id"], "source_scope": search["source_scope"],
        "source_coverage_complete": search["source_coverage_complete"],
        "target_smiles": canonical, "core_smiles": core.expression,
        "search_status": "partial" if capped and status == "complete" else status,
        "stop_reason": reason, "relationship_counts": counts,
        "group_count_scope": "Overlapping observations in searched sample, before excluding unresolved matches.",
        "resolved_pattern_count": len(patterns), "returned_count": len(cards), "constructions": cards,
        **({"pages": pages} if _additional_page else {}),
        "ranking": ("Analogue products only, known reference, then RDKit path fingerprint Tanimoto to target."
                    if analogues_only else
                    "Exact product, known reference, then RDKit path fingerprint Tanimoto to target."),
        "limitations": [
            "Zero-based RDKit indices use returned product_smiles and target_smiles, respectively.",
            "Product bonds use validated source maps. Each target option projects all joins together by core alignment.",
            "Examples describe source substrates. Check the original experiment and target compatibility independently.",
        ],
        "warnings": warnings, "execution": execution,
    }
