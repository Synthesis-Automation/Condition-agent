"""Pool source-mapped fragment and route-step constructions at a specified core.

All target positions here refer to the caller's SMILES. The graph of the supplied
core determines which bonds are comparable. A construction is a simultaneous
set of joins in one recorded step, not an assessment of an entire proposed plan.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import nullcontext
from dataclasses import dataclass
from pathlib import Path
from time import monotonic
from typing import Any, Callable

from rdkit import Chem, DataStructs

from condition_recommender.conversion.identities import canonical_reaction_identity
from condition_recommender.fragment_search import FragmentSearchSession
from condition_recommender.scaffold_constructions import find_scaffold_constructions
from reactive_taxonomy.fragment_search import (
    FragmentQuery, compile_fragment_query, fragment_embeddings, fragment_search_policy,
    indexed_product, validate_fragment_target,
)
from .construction_context import construction_context
from .route_examples import _connectivity
from .route_step_search import search_route_constructions


_Bonds = tuple[tuple[int, int], ...]
_Options = tuple[_Bonds, ...]
_MAX_HISTORY = 24


@dataclass(frozen=True)
class _Region:
    target: Chem.Mol
    canonical: str
    original_order: tuple[int, ...]
    edges: tuple[frozenset[tuple[int, int]], ...]
    known: _Options
    known_routes: _Options
    query: FragmentQuery
    matches: tuple[tuple[int, ...], ...]
    definition_version: str
    query_id: str


def _bonds(value: list[list[int]], mol: Chem.Mol) -> _Bonds:
    """Validate a whole simultaneous set without silently dropping an invalid edge."""
    if not isinstance(value, list) or not 1 <= len(value) <= mol.GetNumBonds():
        raise ValueError("Each construction needs a nonempty list of bonds")
    pairs = set()
    for edge in value:
        if (not isinstance(edge, list) or len(edge) != 2 or
                any(type(i) is not int or not 0 <= i < mol.GetNumAtoms() for i in edge)):
            raise ValueError("Use pairs of zero-based integer RDKit atom indices")
        i, j = sorted(edge)
        if i == j or mol.GetBondBetweenAtoms(i, j) is None:
            raise ValueError(f"No bond between {i} and {j} in the supplied SMILES")
        if (i, j) in pairs:
            raise ValueError("Repeated bond within a construction")
        pairs.add((i, j))
    return tuple(sorted(pairs))


def _region(
    target_smiles: str, core_smiles: str, history: list | None, known_routes: list | None = None,
) -> _Region:
    if (not isinstance(target_smiles, str) or not target_smiles or len(target_smiles) > 4000
            or any(c.isspace() for c in target_smiles)):
        raise ValueError("Use one unmapped target_smiles without trailing text")
    target = Chem.MolFromSmiles(target_smiles)
    if (target is None or not 1 <= target.GetNumAtoms() <= 150 or len(Chem.GetMolFrags(target)) != 1
            or any(a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in target.GetAtoms())):
        raise ValueError("Use one connected, unmapped, closed-shell target of at most 150 atoms")
    if not isinstance(core_smiles, str) or any(c.isspace() for c in core_smiles):
        raise ValueError("Use one core_smiles without trailing text")
    query = compile_fragment_query(core_smiles)
    if not query.molecule.GetNumBonds() or not validate_fragment_target(query, target_smiles).matches_target:
        raise ValueError("Choose a bonded core_smiles matching the target, complete rings and specified stereo")
    matches, capped = fragment_embeddings(query, target, maximum=fragment_search_policy()["max_embeddings"])
    if capped or not matches:
        raise ValueError("Cannot enumerate target alignments safely. Choose a more specific core_smiles")
    edges = tuple(frozenset(
        tuple(sorted((match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()])))
        for b in query.molecule.GetBonds()
    ) for match in matches)
    def checked(value: list | None, name: str) -> _Options:
        if value is None:
            return ()
        if not isinstance(value, list) or len(value) > _MAX_HISTORY:
            raise ValueError(f"{name} must be a list of up to {_MAX_HISTORY} bond sets")
        known = tuple(sorted({_bonds(row, target) for row in value}))
        if any(not any(e.issuperset(row) for e in edges) for row in known):
            raise ValueError(f"Each set in {name} must lie within one occurrence of core_smiles")
        return known

    canonical, order = indexed_product(target_smiles)
    return _Region(target, canonical, order, edges, checked(history, "known_constructions"),
                   checked(known_routes, "known_route_joins"), query, matches, query.definition_version,
                   query.query_id)


def _environment(mol: Chem.Mol, bonds: _Bonds) -> tuple:
    """Distinguish acyclic joins such as an amide versus an amine before ranking."""
    def endpoint(i: int) -> tuple:
        atom = mol.GetAtomWithIdx(i)
        multiples = sorted((b.GetOtherAtom(atom).GetAtomicNum(), b.GetBondTypeAsDouble())
                           for b in atom.GetBonds() if not b.GetIsAromatic() and b.GetBondTypeAsDouble() > 1)
        return (atom.GetAtomicNum(), atom.GetFormalCharge(), atom.GetIsAromatic(),
                int(atom.GetHybridization()), tuple(multiples))

    return tuple(sorted(tuple(sorted((endpoint(i), endpoint(j)))) for i, j in bonds
                        if not mol.GetBondBetweenAtoms(i, j).IsInRing()))


def _json_options(options: _Options) -> list[list[list[int]]]:
    return [[list(edge) for edge in bonds] for bonds in options]


def _placements(card: dict[str, Any], region: _Region, source: str) -> _Options:
    """Preserve the alignment alternatives together, including symmetric target sites."""
    rows = card["target_bond_options"]
    if source == "fragments":
        rows = [[[region.original_order[i], region.original_order[j]] for i, j in row] for row in rows]
    options = tuple(sorted({_bonds(row, region.target) for row in rows}))
    if not options or any(not any(e.issuperset(row) for e in region.edges) for row in options):
        raise ValueError("Source projected outside the requested core")
    return options


def _pool(
    region: _Region, sources: dict[str, dict[str, Any]], limit: int,
    *, keep_examples: bool = False,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Deduplicate observations before selecting one example per target pattern.

    Repeated graphs with conflicting projections are withheld. A single possible
    placement matching the history vetoes that example. Merely sharing one bond
    with a larger simultaneous set is allowed.
    """
    target = region.target
    query_graph = _connectivity(target)
    target_fp = Chem.RDKFingerprint(target)
    omitted: Counter[str] = Counter()
    by_graph = defaultdict(list)
    by_observation = defaultdict(set)
    for source, result in sources.items():
        for card in result["constructions"]:
            if not card.get("observation_id") or not (card.get("citation") or card.get("reference_id")):
                omitted["missing_reference"] += 1
                continue
            if "PARTIAL_ATOM_MAPPING" in card.get("warnings", ()):
                omitted["partial_mapping"] += 1
                continue
            identity = canonical_reaction_identity(card["reactants_smiles"] + ">>" + card["product_smiles"])
            if not identity or len(identity.products) != 1:
                raise ValueError("Invalid source reaction in construction evidence")
            if any(_connectivity(Chem.MolFromSmiles(s)) == query_graph
                   for s in identity.reactants + identity.products):
                omitted["target_connectivity"] += 1
                continue
            product = Chem.MolFromSmiles(card["product_smiles"])
            observed = _bonds(card["product_bonds"], product)
            options = _placements(card, region, source)
            if any(len(o) != len(observed) for o in options):
                raise ValueError("Source and target join counts disagree")
            context = _environment(product, observed)
            if any(_environment(target, option) != context for option in options):
                omitted["incompatible_acyclic_context"] += 1
                continue
            by_observation[card["observation_id"]].add(identity.reaction_id)
            by_graph[identity.reaction_id].append((options, source, card))

    ranked = []
    pattern_sources = defaultdict(set)
    for graph, rows in by_graph.items():
        options = rows[0][0]
        if any(o != options or len(by_observation[c["observation_id"]]) > 1 for o, _, c in rows):
            omitted["conflicting_evidence"] += len(rows)
            continue
        if any(option in region.known for option in options):
            omitted["known_construction"] += len(rows)
            continue
        omitted["repeated_reaction"] += len(rows) - 1
        pattern_sources[options].update(s for _, s, _ in rows)
        # Keep the route context attached to its own observation and source.
        rows.sort(key=lambda r: (not r[2].get("citation"), not r[2].get("route_context"),
                                 r[2]["observation_id"], r[1]))
        best = rows[0][2]
        ring_count = sum(target.GetBondBetweenAtoms(i, j).IsInRing() for i, j in options[0])
        product = Chem.MolFromSmiles(best["product_smiles"])
        similarity = DataStructs.TanimotoSimilarity(target_fp, Chem.RDKFingerprint(product))
        example = {name: best.get(name) for name in (
            "observation_id", "reaction_id", "reference_id", "citation", "reactants_smiles",
            "product_smiles", "product_bonds", "admission_tier", "admission_reasons", "warnings",
        )}
        if best.get("route_context"):
            example["route_context"] = best["route_context"]
        context = construction_context(
            best, product=product, target=target, query=region.query, target_matches=region.matches,
            options=options, history=region.known, routes=region.known_routes,
        )
        example["origin_review"] = context
        comparison = context["comparison"]
        caution = (
            comparison in {"same_route_joins", "same_step_joins", "part_of_known_set", "unresolved"}
            or context["ring_carbonyl_context"] != "same"
        )
        example["needs_comparison_review"] = caution
        example.update(
            construction="ring_construction" if ring_count else "core_connection",
            sources=sorted({s for _, s, _ in rows}),
            target_bond_options=_json_options(options),
            product_similarity=round(similarity, 4),
            supporting_records=[{"source": s, "observation_id": c["observation_id"],
                                 **({"page": c["page"]} if "page" in c else {}),
                                 "citation": c.get("citation")} for _, s, c in rows],
        )
        rank = (caution, len(options) > 1, not ring_count, -ring_count, not best.get("citation"),
                -similarity, not best.get("route_context"), graph)
        ranked.append((rank, options, example))
    chosen = []
    used = set()
    for _, options, card in sorted(ranked):
        if not keep_examples and options in used:
            omitted["same_pattern"] += 1
        else:
            used.add(options)
            if len(chosen) < limit:
                # Another source may offer this pattern via a different reaction.
                # Its citation must not be attributed to the chosen reaction.
                card["pattern_sources"] = sorted(pattern_sources[options])
                chosen.append(card)
            else:
                omitted["result_limit"] += 1
    return chosen, {key: n for key, n in sorted(omitted.items()) if n}


def find_alternative_constructions(
    *, target_smiles: str, core_smiles: str, index_path: str | Path, route_step_index: str | Path,
    route_catalog: str | Path, evidence_catalog: str | Path, expected_route_catalog_sha256: str,
    known_constructions: list[list[list[int]]] | None = None, limit: int = 3,
    known_route_joins: list[list[list[int]]] | None = None,
    timeout_seconds: int = 90, progress: Callable[[dict[str, Any]], None] | None = None,
    _session: FragmentSearchSession | None = None,
) -> dict[str, Any]:
    """Find source examples of other ways to form bonds in a target region.

    known_constructions excludes exact simultaneous formations. known_route_joins
    compares one union of core joins per prior route regardless of step order.
    Target bonds always refer to the original input. Use the scientific workspace
    for a hard timeout around native code and for pinned source identities.
    """
    if type(limit) is not int or not 1 <= limit <= 6:
        raise ValueError("limit must be an integer from 1 through 6")
    region = _region(target_smiles, core_smiles, known_constructions, known_route_joins)
    return _search_region(
        region, target_smiles=target_smiles, core_smiles=core_smiles, index_path=index_path,
        route_step_index=route_step_index, route_catalog=route_catalog,
        evidence_catalog=evidence_catalog, expected_route_catalog_sha256=expected_route_catalog_sha256,
        limit=limit, timeout_seconds=timeout_seconds, progress=progress, _session=_session,
    )


def _search_region(
    region: _Region, *, target_smiles: str, core_smiles: str, index_path: str | Path,
    route_step_index: str | Path, route_catalog: str | Path, evidence_catalog: str | Path,
    expected_route_catalog_sha256: str, limit: int, timeout_seconds: int,
    progress: Callable[[dict[str, Any]], None] | None, _session: FragmentSearchSession | None,
    keep_examples: bool = False,
    exclude_target_smiles: str | None = None,
) -> dict[str, Any]:
    """Share one validated retrieval path before each consumer applies its display limit."""
    if type(timeout_seconds) is not int or not 1 <= timeout_seconds <= 120:
        raise ValueError("timeout_seconds must be an integer from 1 through 120")
    start = monotonic()
    if progress:
        progress({"stage": "searching_route_steps"})
    routes = search_route_constructions(
        target_smiles=target_smiles, core_smiles=core_smiles, index_path=Path(route_step_index),
        route_catalog=Path(route_catalog), evidence_catalog=Path(evidence_catalog),
        expected_route_catalog_sha256=expected_route_catalog_sha256, limit=20,
        exclude_target_smiles=exclude_target_smiles,
    )
    if progress:
        progress({"stage": "loading_fragment_index"})
    with (nullcontext(_session) if _session is not None else FragmentSearchSession(index_path)) as session:
        session.ensure_open()
        if session.index_path.resolve() != Path(index_path).resolve():
            raise ValueError("Fragment session is bound to a different index")
        binding = session.manifest.get("evidence_catalog")
        if binding and (Path(index_path).parent / binding["relative_path"]).resolve() != Path(evidence_catalog).resolve():
            raise ValueError("Fragment index and route search require the same evidence catalog")
        # Charge the cold library load against the overall budget, separately
        # from the fragment engine's own 30-second cooperative query limit.
        session.load_library()
        remaining = int(timeout_seconds - (monotonic() - start))
        if remaining < 1:
            fragments = {"index_id": session.manifest["index_id"], "search_status": "partial",
                         "stop_reason": "deadline", "constructions": [], "warnings": []}
        else:
            fragments = find_scaffold_constructions(
                index_path, target_smiles, core_smiles, limit=10, timeout_seconds=min(30, remaining),
                analogues_only=True, progress=progress, _session=session, _additional_page=True,
            )
            if fragments["target_smiles"] != region.canonical:
                raise ValueError("Fragment projection and input target disagree")

    sources = {"routes": routes, "fragments": fragments}
    chosen, excluded = _pool(region, sources, limit, keep_examples=keep_examples)
    diagnostics = {}
    warnings = []
    for name, result in sources.items():
        meta = {k: result[k] for k in ("search_status", "stop_reason", "index_id", "source_scope",
                                       "source_coverage_complete", "resolved_pattern_count",
                                       "counts", "exclusions", "pages") if k in result}
        meta["returned_count"] = len(result["constructions"])
        if result.get("resolved_pattern_count", 0) > meta["returned_count"] and meta["search_status"] == "complete":
            meta.update(search_status="partial", stop_reason="source_shortlist")
        diagnostics[name] = meta
        warnings.extend(f"{name}: {message}" for message in result.get("warnings", []))
    incomplete = [s for s in diagnostics.values() if s["search_status"] != "complete"
                  or s.get("source_coverage_complete") is False]
    reasons = dict.fromkeys(s.get("stop_reason") or "source_scope" for s in incomplete)
    if excluded.get("conflicting_evidence"):
        warnings.append("Conflicting projections or observation identities were withheld. Inspect source records.")
    if not chosen:
        warnings.append("No qualifying alternative in the searched sample. Other constructions may exist.")
    elif all(row["needs_comparison_review"] for row in chosen):
        warnings.append("Every lead needs comparison review. No distinct transferable strategy is established.")
    return {
        "schema_version": "alternative_constructions.v2", "definition_version": region.definition_version,
        "query_id": region.query_id, "target_smiles": target_smiles, "core_smiles": core_smiles,
        "known_constructions": _json_options(region.known), "sources": diagnostics,
        "known_route_joins": _json_options(region.known_routes),
        "search_status": "partial" if incomplete else "complete",
        "stop_reason": ",".join(reasons) or None,
        "constructions": chosen, "returned_count": len(chosen), "excluded": excluded,
        "ranking": "Defer prior sets, uncertain origins and carbonyl differences, then prefer unique placement, "
                   "ring formation, citation, product path similarity and route context.",
        "warnings": warnings,
        "limitations": [
            "Indices use zero-based RDKit atoms of the input target and each example product respectively.",
            "Only source bonds are observed. Target options are alternative placements of one simultaneous set.",
            "Precursor groups project the earliest traceable source inputs. A single-step record has no upstream history.",
            "A distinct set can still implement the same strategy. Compare earlier steps and fragment origins.",
            "Route continuity is inferred. Check the original experiment, transfer risks and condition admission.",
        ],
        "execution": {"elapsed_seconds": round(monotonic() - start, 4)},
    }
