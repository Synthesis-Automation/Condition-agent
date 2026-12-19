"""Bounded, source-linked fragment retrieval and offline build/search CLI."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict, dataclass
import argparse
from contextlib import closing, nullcontext
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from time import monotonic
from typing import Any, Callable

from reactive_taxonomy.chemistry.mapping_agreement import supplied_mapping_conflict
from reactive_taxonomy.fragment_bond import (
    FragmentBondFocus, classify_fragment_bond, indexed_bond_witnesses, locate_fragment_bond,
)
from reactive_taxonomy.fragment_search import (
    FragmentQuery, classify_fragment_embedding, compile_fragment_query, fragment_embeddings, fragment_search_policy,
    validate_fragment_target,
)
from reactive_taxonomy.material_identity import identify_material
from reactive_taxonomy.reaction_models import SUPPLIED_MAPPING_AGREEMENT_VERSION
from .fragment_index import build_fragment_index, open_fragment_index, unpack, load_fragment_library
from .conversion.source_evidence import structural_search_exclusions
from .processed_catalog import ProcessedCatalog


def find_molecule_occurrences(
    index_path: str | Path, smiles: str, *, side: str = "either", offset: int = 0, limit: int = 20,
) -> dict[str, Any]:
    """Page exact component occurrences on either side without loading the RDKit library."""
    if side not in ("product", "reactant", "either"):
        raise ValueError("side must be product, reactant or either")
    if type(offset) is not int or offset < 0 or type(limit) is not int or not 1 <= limit <= 100:
        raise ValueError("Supply a nonnegative offset and a limit of 1..100")
    material = identify_material(smiles)
    connection, manifest = open_fragment_index(index_path)
    with closing(connection):
        product = connection.execute(
            "SELECT id FROM products WHERE smiles=?", (material.canonical_smiles,),
        ).fetchone()
        rows = [] if product is None else connection.execute(
            """SELECT o.id, o.reaction_id, o.reference_id, l.component_index, l.side
               FROM links l JOIN observations o ON o.id=l.observation_id
               WHERE l.product_id=? AND (?='either' OR l.side=?) ORDER BY l.rowid LIMIT ? OFFSET ?""",
            (product[0], side, side, limit + 1, offset),
        ).fetchall()
    return {
        "schema_version": "molecule_occurrences.v1",
        "status": "matched" if rows else "not_found",
        "canonical_smiles": material.canonical_smiles,
        "identity_method": material.identity_method,
        "index_id": manifest["index_id"],
        "index_schema_version": manifest["schema_version"],
        "definition_version": manifest["definition_version"],
        "source_scope": manifest["source_scope"],
        "source_coverage_complete": manifest["source_coverage_complete"],
        "match_scope": "exact_component", "search_side": side,
        "offset": offset, "next_offset": offset + limit if len(rows) > limit else None,
        "returned_count": min(len(rows), limit), "hits": [
            {"observation_id": oid, "reaction_id": reaction_id,
             "reference_id": reference_id or None, "component_index": component,
             "matched_side": matched_side, "match_extent": "whole_molecule"}
            for oid, reaction_id, reference_id, component, matched_side in rows[:limit]
        ],
        "has_more": len(rows) > limit,
    }


def lookup_exact_product(
    index_path: str | Path, smiles: str, *, limit: int = 5,
) -> dict[str, Any]:
    """Find an identical product component using the existing SQLite unique index."""
    if type(limit) is not int or not 1 <= limit <= 10:
        raise ValueError("limit must be an integer between 1 and 10")
    page = find_molecule_occurrences(index_path, smiles, side="product", limit=limit)
    rows = page["hits"]
    return {
        **{k: page[k] for k in ("status", "canonical_smiles", "identity_method", "index_id",
                                "index_schema_version", "definition_version", "source_scope",
                                "source_coverage_complete", "has_more")},
        "schema_version": "exact_product_lookup.v1", "match_scope": "exact_product_component",
        "precedents": [
            {**{k: v for k, v in hit.items() if k != "component_index"},
             "product_component_index": hit["component_index"]} for hit in rows
        ],
        "warnings": [
            "Reported product occurrence does not verify availability or an inspected preparation."
        ] if rows else ["No exact product in the indexed source scope; this is not a corpus-wide absence claim."],
    }


def _count(value: int, complete: bool) -> dict[str, Any]:
    return {"value": value, "precision": "exact" if complete else "at_least"}


def _text_chunks(value: Any, remaining: list[int]) -> Any:
    if isinstance(value, str) and len(value) > 300:
        shown = value[:max(0, remaining[0])]
        remaining[0] -= len(shown)
        return {"source_sha256": hashlib.sha256(value.encode()).hexdigest(),
                "total_characters": len(value), "truncated": len(shown) < len(value),
                "chunks": [{"start": i, "end": min(i + 300, len(shown)), "text": shown[i:i + 300]}
                           for i in range(0, len(shown), 300)]}
    if isinstance(value, dict):
        identifier_is_structure = str(value.get("identifier_type") or "").casefold() in {"smiles", "smarts"}
        return {k: v if (str(k).casefold() in {"smiles", "smarts"}
                         or str(k).casefold().endswith(("_smiles", "_smarts"))
                         or identifier_is_structure and k in {"value", "raw_identifier"})
                else _text_chunks(v, remaining) for k, v in value.items()}
    if isinstance(value, list):
        return [_text_chunks(v, remaining) for v in value]
    return value



class FragmentSearchSession:
    """One request-owned index/library lifetime; complete candidate sets are reusable.

    No global cache is retained. Candidate restriction is reserved for nested
    queries generated by the automatic core planner, not arbitrary query edits.
    """

    def __init__(self, index_path: str | Path) -> None:
        self.index_path = Path(index_path)
        self.connection = None
        self.manifest: dict[str, Any] = {}
        self.library: Any = None
        self.library_loads = 0
        self.candidates: dict[str, tuple[int, ...]] = {}

    def __enter__(self) -> "FragmentSearchSession":
        self.ensure_open()
        return self

    def ensure_open(self) -> None:
        """Open lazily so query/target validation can precede index access."""
        if self.connection is None:
            self.connection, self.manifest = open_fragment_index(self.index_path)

    def load_library(self) -> Any:
        """Deserialize the integrity-checked library once in this session."""
        if self.library is None:
            self.library = load_fragment_library(self.connection, self.manifest)
            self.library_loads += 1
        return self.library

    def __exit__(self, *args: Any) -> None:
        if self.connection is not None:
            self.connection.close()
        self.connection = None
        self.library = None
        self.candidates.clear()


@dataclass(frozen=True)
class _ProductWindow:
    """Resume one ordered product scan without restarting its cooperative clock."""

    started: float
    first_id: int = 0


def _validate_search_bounds(limit: int, timeout_seconds: int) -> None:
    if type(limit) is not int or not 1 <= limit <= 10:
        raise ValueError("limit must be an integer between 1 and 10")
    if type(timeout_seconds) is not int or not 1 <= timeout_seconds <= 30:
        raise ValueError("timeout_seconds must be an integer between 1 and 30")


def _focus_hits(
    hits: list[dict[str, Any]], query: FragmentQuery, focus: FragmentBondFocus,
    required_fate: str = "formed",
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Keep mapped fates first, separating uncertain source leads and known bypasses."""
    groups: dict[str, list[dict[str, Any]]] = {
        required_fate: [], "ambiguous": [], "unresolved": [], f"not_{required_fate}": [],
    }
    for hit in hits:
        evidence = classify_fragment_bond(query, focus, hit["matches"], required_fate=required_fate)
        hit["bond_evidence"] = evidence.status
        hit["focus_match_indices"] = list(evidence.match_indices)
        if required_fate != "formed" and evidence.status in {"ambiguous", "unresolved"}:
            hit["warnings"].append(f"BOND_FATE_{evidence.status.upper()}")
        groups[evidence.status].append(hit)
    selected = []
    for status in (required_fate, "ambiguous", "unresolved"):
        # Show different source reactions before repeats. Keep every observation
        # available because a repeated graph can carry a different outcome.
        seen = set()
        repeats = []
        for hit in groups[status]:
            key = hit["reaction_id"] or hit["observation_id"]
            (repeats if key in seen else selected).append(hit)
            seen.add(key)
        selected.extend(repeats)
    return selected, {status: len(group) for status, group in groups.items()}


def search_fragment_precedents(
    index_path: str | Path, query: str, query_format: str = "smiles",
    topology: str = "preserve_rings", limit: int = 5, timeout_seconds: int = 30,
    *, target_smiles: str | None = None,
    search_side: str = "product",
    required_formed_bond: list[int] | None = None,
    required_broken_bond: list[int] | None = None,
    required_preserved_bond: list[int] | None = None,
    progress: Callable[[dict[str, Any]], None] | None = None,
    _session: FragmentSearchSession | None = None,
    _candidate_ids: tuple[int, ...] | None = None,
    _sample_broad_matches: bool = False,
    _select_hits: Callable[[list[dict[str, Any]]], list[dict[str, Any]]] | None = None,
    _window: _ProductWindow | None = None,
) -> dict[str, Any]:
    """Search a prepared corpus; only verified graph hits enter result cards.

This library call checks cooperative deadlines between bounded batches. The
workspace adds a killable subprocess deadline around imports and RDKit calls.
Supply target_smiles for target-derived queries; mismatches fail before index access.
For focused searches include the entire required context in one query and identify
one bond by its two zero-based query indices. Use product for formation,
reactant for breakage and either explicit side for preservation. Ambiguous
and unresolved observations are leads only. A matching bond cannot prove selectivity.
"""
    _validate_search_bounds(limit, timeout_seconds)
    if search_side not in {"product", "reactant", "either"}:
        raise ValueError("search_side must be product, reactant, or either")
    if _window is not None and _candidate_ids is not None:
        raise ValueError("Product windows require an unrestricted traversal")
    started = monotonic() if _window is None else _window.started
    try:
        compiled = compile_fragment_query(query, query_format, topology)
    except ValueError as exc:
        raise ValueError(f"Core fragment (query): {exc}") from exc
    target_validation = None
    if target_smiles is not None:
        try:
            target_validation = validate_fragment_target(compiled, target_smiles)
        except ValueError as exc:
            raise ValueError(f"Target molecule (target_smiles): {exc}") from exc
        if not target_validation.matches_target:
            raise ValueError(
                "Fragment query does not match target_smiles under the requested "
                "aromaticity, bond, stereochemistry and topology constraints; "
                "revise the query explicitly. No corpus absence claim is supported."
            )
    requested = [(kind, atoms) for kind, atoms in (
        ("formed", required_formed_bond), ("broken", required_broken_bond),
        ("preserved", required_preserved_bond),
    ) if atoms is not None]
    if len(requested) > 1:
        raise ValueError("Specify only one required bond fate per fragment search")
    focus = None
    required_fate = "formed"
    if requested:
        required_fate, indices = requested[0]
        expected = {"formed": "product", "broken": "reactant"}.get(required_fate)
        if target_validation is None or search_side == "either" or (expected and search_side != expected):
            sides = f"'{expected}'" if expected else "'reactant' or 'product'"
            raise ValueError(f"required_{required_fate}_bond needs search_side={sides} and target_smiles")
        focus = locate_fragment_bond(compiled, target_validation, indices, required_fate=required_fate)
    inspect_edges = bool(focus and required_fate != "formed")
    policy = fragment_search_policy()
    timings: dict[str, float] = {}

    def stage(name: str) -> None:
        timings[name] = round(monotonic() - started, 6)
        if progress:
            progress({"stage": name, "elapsed_seconds": timings[name]})

    stage("query_validated")
    with (nullcontext(_session) if _session is not None else FragmentSearchSession(index_path)) as session:
        if session.index_path.resolve() != Path(index_path).resolve():
            raise ValueError("Fragment session is bound to a different index")
        session.ensure_open()
        connection, manifest = session.connection, session.manifest
        stage("index_opened")
        catalogs = [ProcessedCatalog(Path(index_path).parent / manifest[key]["relative_path"])
                    for key in ("evidence_catalog", "supplemental_evidence_catalog") if key in manifest]

        def source_catalog(oid: str) -> ProcessedCatalog | None:
            if len(catalogs) > 1 and connection.execute(
                "SELECT 1 FROM supplemental_observations WHERE id=?", (oid,),
            ).fetchone():
                return catalogs[1]
            return catalogs[0] if catalogs else None

        @lru_cache(maxsize=512)
        def legacy_center_conflict(oid: str) -> bool:
            payload = connection.execute("SELECT payload FROM observations WHERE id=?", (oid,)).fetchone()[0]
            source = unpack(payload)
            if supplied_mapping_conflict(str(source.get("reaction_smiles") or "")):
                return True
            catalog = source_catalog(oid)
            if catalog:
                stored = next(catalog.source_step_dispositions(observation_id=oid), None)
                if stored is None:
                    raise ValueError(f"Fragment observation is absent from its evidence catalog: {oid}")
                _, _, exclusions = stored
            else:
                exclusions = structural_search_exclusions(source)
            return "source_supplied_map_center_conflict" in exclusions

        def edge_witnesses(
            oid: str, side: str, ci: int, pairs: set[tuple[int, int]],
        ) -> tuple[dict[tuple[int, int], dict[str, Any]], set[str]]:
            """Load only the matched observation's indexed projections and source graph."""
            projections = {
                component: unpack(blob) for component, blob in connection.execute(
                    "SELECT component_index,evidence FROM links WHERE observation_id=? AND side='product'",
                    (oid,),
                )
            }
            warnings = {warning for p in projections.values() for warning in p.get("warnings", ())}
            if not projections or any(
                p.get("evidence_status") != "validated_supplied_mapping" for p in projections.values()
            ):
                return {}, warnings
            if any(p.get("mapping_agreement_version") != SUPPLIED_MAPPING_AGREEMENT_VERSION
                   for p in projections.values()) and legacy_center_conflict(oid):
                return {}, warnings | {"SUPPLIED_MAP_CENTER_CONFLICT"}
            payload = connection.execute("SELECT payload FROM observations WHERE id=?", (oid,)).fetchone()[0]
            reaction = str(unpack(payload).get("reaction_smiles") or "")
            return indexed_bond_witnesses(
                reaction, projections, side=side, component_index=ci, pairs=pairs,
            ), warnings

        library = session.load_library()
        stage("library_loaded")
        status, reason = "complete", None
        records: dict[str, dict[str, Any]] = {}
        product_ids, observations, references = set(), set(), set()
        groups: dict[str, set[str]] = defaultdict(set)
        verified_embeddings = 0
        searched_products = 0
        link_count = 0
        embedding_truncated = False
        matched_products = []
        batch = policy["search_batch_size"]
        search_size = len(library) if _candidate_ids is None else len(_candidate_ids)
        first_id = _window.first_id if _window is not None else 0
        resume_id = None
        for start in range(first_id, search_size, batch):
            if monotonic() - started >= timeout_seconds:
                status, reason = "partial", "deadline"
                break
            end = min(start + batch, search_size)
            candidates = (library.GetMatches(compiled.molecule, start, end,
                                            useChirality=True, numThreads=1, maxResults=batch)
                          if _candidate_ids is None else _candidate_ids[start:end])
            for product_id in sorted(candidates):
                if search_side != "either" and not connection.execute(
                    "SELECT 1 FROM links WHERE product_id=? AND side=? LIMIT 1",
                    (product_id, search_side),
                ).fetchone():
                    continue
                if monotonic() - started >= timeout_seconds:
                    status, reason = "partial", "deadline"
                    break
                matches, capped = fragment_embeddings(compiled, library.GetMol(product_id),
                                                       maximum=policy["max_embeddings"])
                if not matches:
                    continue
                product_ids.add(product_id)
                if len(product_ids) > policy["max_matched_products"]:
                    status, reason = "too_broad", "confirmed_product_limit"
                    # The extra match establishes the cap. It has not been
                    # classified, so resume at this product, not the next batch.
                    resume_id = product_id
                    break
                matched_products.append((product_id, matches, capped))
            if status != "complete":
                break
            searched_products = end - first_id
        product_search_complete = status == "complete"
        if product_search_complete and _window is None:
            session.candidates[compiled.query_id] = tuple(sorted(product_ids))
        stage("product_matching_finished")
        broad_sample = _sample_broad_matches and status == "too_broad"
        if broad_sample:
            status, reason = "complete", None
        for product_id, matches, capped in (matched_products if product_search_complete or broad_sample else []):
            embedding_truncated |= capped
            smiles = connection.execute("SELECT smiles FROM products WHERE id=?", (product_id,)).fetchone()[0]
            links = connection.execute("""SELECT l.observation_id,l.component_index,l.atom_order,l.evidence,
                l.side,
                o.reaction_id,o.reference_id FROM links l JOIN observations o ON o.id=l.observation_id
                WHERE l.product_id=? AND (?='either' OR l.side=?)
                ORDER BY l.observation_id,l.side,l.component_index""", (product_id, search_side, search_side))
            for oid, ci, order, evidence_blob, side, reaction_id, reference_id in links:
                if link_count >= policy["max_observations"] or monotonic() - started >= timeout_seconds:
                    status = "partial"
                    reason = "observation_limit" if link_count >= policy["max_observations"] else "deadline"
                    break
                link_count += 1
                observations.add(oid)
                if reference_id:
                    references.add(reference_id)
                evidence, atom_order = unpack(evidence_blob), tuple(json.loads(order))
                if (
                    side == "product"
                    and evidence.get("evidence_status") == "validated_supplied_mapping"
                    and evidence.get("mapping_agreement_version") != SUPPLIED_MAPPING_AGREEMENT_VERSION
                    and legacy_center_conflict(oid)
                ):
                    evidence = {"evidence_status": "unresolved",
                                "warnings": [*evidence.get("warnings", ()), "SUPPLIED_MAP_CENTER_CONFLICT"]}
                hit = records.setdefault(oid, {
                    "hit_id": "FH1:" + hashlib.sha256((compiled.query_id + oid).encode()).hexdigest(),
                    "observation_id": oid, "reaction_id": reaction_id, "reference_id": reference_id or None,
                    "relationships": [], "matches": [], "warnings": [],
                    "matched_molecule_smiles": smiles, "matched_sides": [],
                    "citation_availability": "identifier_present" if reference_id else "missing",
                })
                if side not in hit["matched_sides"]:
                    hit["matched_sides"].append(side)
                if side == "product":
                    hit.setdefault("product_smiles", smiles)
                if inspect_edges:
                    witnesses, warnings = {}, set()
                    if not capped:
                        pairs = {focus.source_pair([atom_order[i] for i in match]) for match in matches}
                        witnesses, warnings = edge_witnesses(oid, side, ci, pairs)
                    hit["warnings"] = sorted(set(hit["warnings"]) | warnings)
                distinct = set()
                for match in matches:
                    if side == "product":
                        result = classify_fragment_embedding(compiled, match, atom_order, evidence)
                        result["query_to_original_atoms"] = result["query_to_original_product_atoms"]
                    else:
                        result = {"query_to_original_atoms": [atom_order[i] for i in match],
                                  "relationships": ["reported_use"], "witnesses": [],
                                  "atom_origins": [], "evidence_status": "reported_reactant_occurrence"}
                    # Symmetric embeddings may place the selected bond on
                    # different source edges even when the atom set is identical.
                    atoms = result["query_to_original_atoms"]
                    key = json.dumps([sorted(atoms), result["relationships"], result["witnesses"],
                                      focus.source_pair(atoms) if focus else None], sort_keys=True)
                    if key in distinct:
                        continue
                    distinct.add(key)
                    verified_embeddings += 1
                    extent = "substructure"
                    if query_format == "smiles" and identify_material(query).canonical_smiles == smiles:
                        extent = "whole_molecule"
                    match_result = {"matched_side": side, "component_index": ci,
                                    "matched_molecule_smiles": smiles, "match_extent": extent,
                                    "occurrence_id": f"{oid}:{side}:{ci}",
                                    "side_label": "Reported as starting material" if side == "reactant" else "Reported product",
                                    "embedding_truncated": capped, **result}
                    if side == "product":
                        match_result.update(product_component_index=ci, product_smiles=smiles)
                    if inspect_edges:
                        witness = witnesses.get(focus.source_pair(atoms))
                        if "unresolved" in result["relationships"]:
                            witness = None
                        match_result["focus_bond_witness"] = witness
                    hit["matches"].append(match_result)
                    for relationship in result["relationships"]:
                        groups[relationship].add(oid)
                        if relationship not in hit["relationships"]:
                            hit["relationships"].append(relationship)
                hit["warnings"] = sorted(set(hit["warnings"]) | set(evidence.get("warnings", ())))
            if status != "complete":
                break
        if broad_sample and status == "complete":
            status, reason = "too_broad", "confirmed_product_limit"
        if embedding_truncated and status == "complete":
            status, reason = "partial", "embedding_limit"
        stage("matching_and_evidence_finished")
        precedence = policy["relationship_order"]

        def rank(hit: dict[str, Any]) -> tuple[Any, ...]:
            return (min(precedence.index(r) for r in hit["relationships"]),
                    0 if hit["reference_id"] else 1, hit["observation_id"])

        ordered = sorted(records.values(), key=rank)
        selected, used = [], set()
        # Prefer distinct queried bond changes, then independent references.
        def transformation(hit: dict[str, Any]) -> str:
            signatures = set()
            for match in hit["matches"]:
                positions = {a: i for i, a in enumerate(match["query_to_original_atoms"])}
                for witness in match["witnesses"]:
                    signature = [witness["kind"],
                                 sorted(positions.get(a, -1) for a in witness["product_atoms"]),
                                 witness.get("before"), witness.get("after")]
                    signatures.add(json.dumps(signature, sort_keys=True))
            return json.dumps(sorted(signatures))

        # A distinct transformation gets its first representative before repeats.
        for hit in ordered:
            key = (rank(hit)[0], transformation(hit))
            if key not in used:
                selected.append(hit)
                used.add(key)
        used = {(h["reference_id"] or h["observation_id"], transformation(h)) for h in selected}
        for hit in ordered:
            key = (hit["reference_id"] or hit["observation_id"], transformation(hit))
            if key not in used:
                selected.append(hit)
                used.add(key)
        selected_ids = {h["observation_id"] for h in selected}
        selected.extend(h for h in ordered if h["observation_id"] not in selected_ids)
        selected.sort(key=lambda hit: rank(hit)[0])
        if focus:
            selected, focus_counts = _focus_hits(selected, compiled, focus, required_fate)
        # A focused view may select representatives from all classified records
        # before the bounded source/procedure hydration, never before graph checks.
        if _select_hits is not None:
            selected = _select_hits(selected)
        selected = [] if status == "too_broad" and not broad_sample else selected[:limit]
        for hit in selected:
            hit["matched_side"] = hit["matched_sides"][0] if len(hit["matched_sides"]) == 1 else "both"
            hit["match_extents"] = sorted({m["match_extent"] for m in hit["matches"]})
            hit["relationship_summary"] = ", ".join(hit["relationships"])
            hit["transformation_key"] = "FT1:" + hashlib.sha256(transformation(hit).encode()).hexdigest()
            details = unpack(connection.execute("SELECT payload FROM observations WHERE id=?",
                                                 (hit["observation_id"],)).fetchone()[0])
            catalog = source_catalog(hit["observation_id"])
            if catalog:
                from .fragment_index import _RECORD_FIELDS
                details = catalog.observation(hit["observation_id"], _RECORD_FIELDS)
                source_data = details.get("source")
                if isinstance(source_data, dict) and source_data.get("source_transfer_assessment"):
                    details.update(catalog.observation(hit["observation_id"], ("reaction_signature",)))
            hit["admission_tier"] = details.get("admission_tier")
            hit["admission_reasons"] = details.get("admission_reasons")
            hit["record"] = _text_chunks(details, [policy["max_procedure_characters"]])
            procedures = []
            rows = connection.execute("""SELECT observation_id,payload FROM procedures
                WHERE observation_id=? OR (observation_id='' AND reaction_id<>'' AND reaction_id=?)
                ORDER BY CASE WHEN observation_id=? THEN 0 ELSE 1 END, rowid LIMIT 21""",
                                      (hit["observation_id"], hit["reaction_id"], hit["observation_id"]))
            for oid, blob in rows:
                procedures.append({"link_scope": "exact_observation" if oid else "unassigned_reaction",
                                   "record": _text_chunks(unpack(blob), [policy["max_procedure_characters"]])})
            if catalog:
                procedure = catalog.observation_procedure(hit["observation_id"])
                if procedure:
                    procedures.append({"link_scope": "exact_observation",
                                       "record": _text_chunks(procedure, [policy["max_procedure_characters"]])})
            hit["procedure_records_truncated"] = len(procedures) > 20
            hit["procedures"] = procedures[:20]
            hit["procedure_match_scope"] = (
                "exact_observation" if any(p["link_scope"] == "exact_observation" for p in procedures)
                else "unassigned_reaction_only" if procedures else None
            )
            hit["procedure_availability"] = "linked" if procedures else "not_found" if manifest["counts"].get("procedures") else "catalog_unavailable"
            i = selected.index(hit)
            hit["inspect_paths"] = {key: ["result", "hits", i, key] for key in ("matches", "record", "procedures")}
        stage("hydration_finished")
        if monotonic() - started >= timeout_seconds and (status == "complete" or _window is not None):
            status, reason = "partial", "deadline"
        complete = status == "complete"
        result = {
            "schema_version": "fragment_precedent_search.v2", "query": compiled.describe(),
            "search_side": search_side,
            "search_status": status, "stop_reason": reason, "index_id": manifest["index_id"],
            "source_scope": manifest["source_scope"], "source_coverage_complete": manifest["source_coverage_complete"],
            "indexed_counts": manifest["counts"],
            "counts": {"molecules": _count(len(product_ids), product_search_complete),
                       "products": _count(len(product_ids), product_search_complete) if search_side == "product" else _count(0, False),
                       "occurrences": _count(link_count, complete), "observations": _count(len(observations), complete),
                       "known_references": _count(len(references), complete)},
            "relationship_groups": {key: _count(len(groups[key]), complete) for key in precedence},
            "group_count_scope": "distinct_observations_per_group_nonadditive",
            "ranking_scope": "complete_indexed_scope" if complete else "examined_subset",
            "hits": selected, "returned_count": len(selected),
            "refinement_hints": ["Retain the complete ring system, heteroatom positions, or a specific functional handle"] if status == "too_broad" else [],
            "limitations": ["Product presence is not evidence of core construction or target feasibility.",
                            "Starting-material occurrence establishes reported use, not its preparation or purchasability.",
                            "A substructure match does not establish occurrence of the standalone query compound.",
                            "Relationship projection currently uses validated supplied maps; other correspondence remains unresolved.",
                            "Missing citations, procedures, and yields remain missing."],
            "execution": {"timings": timings, "elapsed_seconds": round(monotonic() - started, 6),
                          "library_products_examined": searched_products, "classified_links": link_count,
                          "candidate_set_reused": _candidate_ids is not None,
                          "candidate_search_size": search_size,
                          "broad_product_sample": broad_sample,
                          "distinct_embedding_witnesses": verified_embeddings},
        }
        if target_validation is not None:
            result["target_validation"] = asdict(target_validation)
        if focus:
            result["bond_focus"] = {
                "schema_version": "fragment_bond_focus.v1",
                "definition_version": compiled.definition_version,
                "query_atoms": list(focus.query_atoms),
                "target_bond_options": [list(pair) for pair in focus.target_bond_options],
                "target_site_ambiguous": focus.target_site_ambiguous,
                "target_embeddings_truncated": focus.target_embeddings_truncated,
                "counts": focus_counts,
                "count_scope": "classified_observations_before_limit",
            }
            if inspect_edges:
                result["bond_focus"]["required_fate"] = required_fate
                result["limitations"].append(
                    "Bond focus compares validated mapped source graphs. Preserved denotes the "
                    "same bond order and stereo, not an unchanged surrounding group. A projected "
                    "loss concerns the reported product only. Ambiguous and unresolved hits "
                    "are leads only. Known mismatches are counted and omitted."
                )
            else:
                result["limitations"].append(
                    "Bond focus reports a mapped product edit only. Check the original substrates, "
                    "competing features, outcome and other edits. Ambiguous and unresolved hits are "
                    "leads only. Known non-formations are counted and omitted. Gaps are neutral."
                )
        if _window is not None:
            result["window"] = {
                "next_id": resume_id if status == "too_broad" else None,
                "matched_product_count": len(matched_products),
                "embedding_truncated": embedding_truncated,
            }
        while len(json.dumps(result).encode()) > policy["max_result_bytes"] and result["hits"]:
            result["hits"].pop()
            result["returned_count"] = len(result["hits"])
            result["output_truncated"] = True
        return result


def main(argv: list[str] | None = None) -> int:
    """Build or query a local fragment index without starting a service."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build")
    build.add_argument("--source", required=True)
    build.add_argument("--output", required=True)
    build.add_argument("--procedure-catalog")
    build.add_argument("--max-records", type=int, help="Explicit prefix pilot, never full-corpus coverage")
    search = commands.add_parser("search")
    search.add_argument("--index", required=True)
    search.add_argument("--query", required=True)
    search.add_argument("--target-smiles")
    search.add_argument("--required-formed-bond", type=int, nargs=2, metavar=("I", "J"),
                        help="Zero-based query atom indices for a product bond. Requires --target-smiles.")
    search.add_argument("--required-broken-bond", type=int, nargs=2, metavar=("I", "J"),
                        help="Zero-based query atom indices for a reactant bond. Requires --target-smiles.")
    search.add_argument("--required-preserved-bond", type=int, nargs=2, metavar=("I", "J"),
                        help="Check mapped persistence of this query bond. Requires --target-smiles.")
    search.add_argument("--query-format", choices=("smiles", "smarts"), default="smiles")
    search.add_argument("--search-side", choices=("product", "reactant", "either"), default="product")
    search.add_argument("--topology", choices=("preserve_rings", "subgraph"), default="preserve_rings")
    search.add_argument("--limit", type=int, default=5)
    search.add_argument("--timeout-seconds", type=int, default=30)
    search.add_argument("--output")
    args = parser.parse_args(argv)
    if args.command == "build":
        result = build_fragment_index(args.source, args.output, procedure_catalog=args.procedure_catalog,
                                      max_records=args.max_records,
                                      progress=lambda item: print(json.dumps(item), flush=True))
    else:
        result = search_fragment_precedents(args.index, args.query, args.query_format,
                                            args.topology, args.limit, args.timeout_seconds,
                                            search_side=args.search_side, target_smiles=args.target_smiles,
                                            required_formed_bond=args.required_formed_bond,
                                            required_broken_bond=args.required_broken_bond,
                                            required_preserved_bond=args.required_preserved_bond)
        if args.output:
            Path(args.output).write_text(json.dumps(result, indent=2), "utf-8")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
