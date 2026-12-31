"""Propose material alternatives supported by verified reaction analogues."""

from __future__ import annotations

from collections import Counter
from contextlib import ExitStack
from dataclasses import dataclass
import json
from pathlib import Path
import sqlite3
from typing import Iterator

from condition_recommender.hte_selection import validate_budget
from condition_recommender.reagent_analogs import (
    Analogue,
    DEFINITION_SHA,
    EditContext,
    RULES,
    Support,
    acid_amine_coupling,
    edit_context,
    rank_analogues,
    rank_general_uses,
)
from condition_registry.screening import DEFINITION_VERSION, coupling_motif
from condition_registry.similarity import substance_profile, morgan_tanimoto
from precedent_poc.database import Database
from reactive_taxonomy.reaction_graph import build_reaction_graph
from .demand import DATA, _claims
from .hte import SOURCING, PanelMaterial, _pool, _reference, _resolve_exclusions
from .precedents import ReportedUse
from .similarity import SimilarityEngine


@dataclass(frozen=True)
class Example:
    """A cited single observation. Similarity is local to the edited partners."""

    corpus: str
    similarity: float
    exact_reaction: bool
    reported: ReportedUse


@dataclass(frozen=True)
class ReactionWell:
    """A reference or a proposed alternative with unpooled precedent evidence."""

    number: int
    material: PanelMaterial
    motif: str
    cross_motif: bool
    parents: int
    exact_parents: int
    near_parents: int
    weighted_support: float
    examples: tuple[Example, ...]
    general_parents: int = 0
    general_example: ReportedUse | None = None


@dataclass(frozen=True)
class ReactionPanel:
    """A bounded one-factor proposal with explicit gaps and provenance."""

    reaction_smiles: str
    role: str
    precursor: str
    context: EditContext
    budget: int
    sourcing: str
    exclude: tuple[str, ...]
    wells: tuple[ReactionWell, ...]
    eligible: int
    exclusions: dict[str, int]
    unfilled: int
    warnings: tuple[str, ...]
    revision: str
    snapshots: dict[str, str]
    schema_version: str = "reaction_panel.v1"
    screening_version: str = DEFINITION_VERSION
    definition_sha256: str = DEFINITION_SHA
    near_threshold: float = RULES["near_threshold"]
    frequency_fallback: bool = False


def source_fields(role: str, precursor: str) -> tuple[str, ...]:
    """Restrict reported fields after checking identity and registry role."""
    if role == "ligand":
        return ("catalyst",) if precursor else ("ligand", "catalyst", "reagent")
    if role == "solvent":
        return ("solvent",)
    return ("reagent", "catalyst")


def analogue_rows(
    db: sqlite3.Connection, signature: str, ids: set[str], fields: tuple[str, ...]
) -> Iterator[Analogue]:
    """Read all matching observations before ranking, with no source order cap."""
    sql = """SELECT u.sid,u.field,e.corpus,e.scope,e.oid,e.parent,e.signature,e.reaction,e.features
           FROM evidence e JOIN uses u ON u.n=e.n WHERE e.signature=?
           AND u.sid IN (SELECT value FROM json_each(?))
           AND u.field IN (SELECT value FROM json_each(?))"""
    for *row, features in db.execute(
        sql, (signature, json.dumps(sorted(ids)), json.dumps(fields))
    ):
        yield Analogue(*row, frozenset(json.loads(features)))


def _general_uses(
    db: sqlite3.Connection, ids: set[str], fields: tuple[str, ...]
) -> dict[str, tuple[int, Analogue]]:
    """Count background uses separately and retain a reproducible source locator."""
    sql = """
        WITH counts AS (
            SELECT u.sid, COUNT(DISTINCT e.parent) AS parents, MIN(e.oid) AS oid
            FROM uses u JOIN evidence e ON e.n=u.n
            WHERE u.sid IN (SELECT value FROM json_each(?1))
            AND u.field IN (SELECT value FROM json_each(?2))
            GROUP BY u.sid
        )
        SELECT c.parents, c.sid, MIN(u.field), e.corpus, e.scope, e.oid,
               e.parent, e.signature, e.reaction, e.features
        FROM counts c JOIN evidence e ON e.oid=c.oid
        JOIN uses u ON u.n=e.n AND u.sid=c.sid
        WHERE u.field IN (SELECT value FROM json_each(?2))
        GROUP BY c.sid
    """
    return {
        row[0]: (count, Analogue(*row, frozenset(json.loads(features))))
        for count, *row, features in db.execute(
            sql, (json.dumps(sorted(ids)), json.dumps(fields))
        )
    }


def _reported(
    db: Database,
    hit: Analogue,
    claims: dict,
) -> ReportedUse:
    try:
        row = db.get(hit.oid)
    except KeyError as exc:
        raise ValueError("A cited observation is missing from its source.") from exc
    raw = row.raw
    matched = tuple(
        c
        for c in raw["conditions"]["components"]
        if c.get("source_role_hint") == hit.field
        and claims.get((hit.scope, hit.corpus, hit.field, _claims(c))) == hit.sid
    )
    context = edit_context(row.graph)
    if (
        not matched
        or row.source != hit.corpus
        or raw["source"]["corpus_id"] != hit.corpus
        or raw["observation_id"] != hit.oid
        or context.signature != hit.signature
        or context.reaction != hit.reaction
        or frozenset(context.features) != hit.features
    ):
        raise ValueError(
            "The indexed evidence does not agree with the original reaction."
        )
    return ReportedUse(
        row.observation_id,
        raw["source"].get("source_record_id") or "",
        row.conditions.citation,
        row.reaction_smiles,
        row.graph_status,
        row.ingestion_status,
        matched,
        raw["conditions"],
        tuple(raw.get("outcomes") or ()),
        tuple(dict.fromkeys((*row.conditions.warnings, *context.warnings))),
    )


def reaction_panel(
    query: str,
    reaction_smiles: str,
    *,
    role: str = "",
    precursor: str = "",
    budget: int = 4,
    sourcing: str = "all",
    exclude: tuple[str, ...] = (),
    frequency_fallback: bool = False,
    engine: SimilarityEngine | None = None,
    index_path: Path | None = None,
    data: Path = DATA,
) -> ReactionPanel:
    """Rank eligible whole materials by source support for a verified graph change.

    Only a verified carboxylic acid to amide transformation permits the separate
    cross-motif activation proposals. This does not change ordinary HTE screens.
    """
    from .reaction_index import INDEX, SCOPES, open_index
    from .enrich import CatalogStore

    validate_budget(budget, 1)
    if type(frequency_fallback) is not bool:
        raise ValueError("Frequency fallback must be true or false.")
    if sourcing not in SOURCING:
        raise ValueError("Choose all, supported or linked supplier evidence.")
    if not isinstance(reaction_smiles, str) or not reaction_smiles.strip():
        raise ValueError("Provide a complete reaction SMILES with product.")
    if engine is None:
        engine = SimilarityEngine(board=CatalogStore().current(), source=None)
    board = engine.board
    if board is None:
        raise ValueError(
            "Publish the local reagent catalog before using reaction evidence."
        )
    _, role, precursor, ref, forms = _reference(engine, query, "", role, precursor)
    graph = build_reaction_graph(reaction_smiles.strip())
    context = edit_context(graph)
    amide = role == "condensation_agent"
    profile = substance_profile(ref.axis.smiles, role)
    if amide and not (acid_amine_coupling(graph) and coupling_motif(profile)):
        raise ValueError(
            "Coupling transfers require a verified carboxylic acid and amine forming an amide and a supported activator."
        )
    excluded = _resolve_exclusions(engine.library, exclude, ref, "")
    counts = Counter()
    pool = {
        item.material.substance_id: item
        for item in _pool(
            engine,
            ref,
            profile,
            precursor,
            sourcing,
            forms,
            excluded,
            counts,
            amide_transfer=amide,
        )
    }
    sid = ref.material.substance_id
    ids = set(pool) | {sid}
    sources_meta = board.snapshot["sources"]
    if any(s not in sources_meta for s in SCOPES):
        raise ValueError("Publish the full and expanded source catalog first.")
    snapshots = {s: sources_meta[s]["sha256"] for s in SCOPES}
    claims = {
        (r["scope"], r["corpus"], r["role"], _claims(r)): target
        for target, r in board.resolved_materials()
        if target in ids
    }
    warnings = [
        "Source groups count reported use. No yield or compatibility is predicted.",
        "The reaction filter requires matching edits and first-shell environments. Check remote groups, co-reagents and original conditions.",
        "Records without a declared stage count may have incomplete conditions. Patent routes with unspecified roles are excluded.",
    ]
    if precursor:
        warnings.append(
            "Use each preformed complex as one material. Its bound ligand is not a separate addition."
        )
    if ref.material.supply_rank < SOURCING.index(sourcing):
        warnings.append(
            "The reference lacks the requested supplier evidence. The filter applies to alternatives."
        )
    with ExitStack() as stack:
        index = stack.enter_context(open_index(board, index_path or INDEX))
        sources = {
            s: stack.enter_context(Database(data / s / "precedents.sqlite"))
            for s in SCOPES
        }
        if any(
            db.metadata["sample_sha256"] != snapshots[s] for s, db in sources.items()
        ):
            raise ValueError(
                "Source snapshot changed. Rebuild the catalog and reaction index."
            )
        fields = source_fields(role, precursor)
        rows = analogue_rows(index, context.signature, ids, fields)
        ranks = rank_analogues(context, rows)
        by_id = {r.sid: r for r in ranks}
        unmatched = set(pool) - by_id.keys()
        general = (
            _general_uses(index, unmatched, fields)
            if frequency_fallback and unmatched and budget > 1
            else {}
        )
        extra = rank_general_uses({k: n for k, (n, _) in general.items()})
        counts["no_matching_precedent"] = len(unmatched) - len(extra)
        motif = coupling_motif(profile)
        wells = []
        chosen = []
        for key in [sid, *(r.sid for r in ranks if r.sid != sid), *extra]:
            if len(wells) >= budget:
                break
            item = ref if key == sid else pool[key]
            if any(
                morgan_tanimoto(item.axis.smiles, prev, role=role) == 1
                for prev in chosen
            ):
                counts["duplicate_fingerprint"] += 1
                continue
            support = by_id.get(key, Support(key, 0, 0, 0, 0.0, ()))
            examples = tuple(
                Example(
                    hit.corpus,
                    sim,
                    hit.reaction == context.reaction,
                    _reported(sources[hit.scope], hit, claims),
                )
                for sim, hit in support.examples
            )
            general_count = 0
            general_example = None
            if key in general:
                general_count, hit = general[key]
                general_example = _reported(sources[hit.scope], hit, claims)
            family = coupling_motif(substance_profile(item.axis.smiles, role))
            wells.append(
                ReactionWell(
                    len(wells) + 1,
                    item.material,
                    family,
                    family != motif,
                    support.parents,
                    support.exact_parents,
                    support.near_parents,
                    support.score,
                    examples,
                    general_count,
                    general_example,
                )
            )
            chosen.append(item.axis.smiles)
    if any(w.general_parents for w in wells):
        warnings.append(
            "General-use choices have no matching reaction precedent. Their examples document use in other reactions only."
        )
    if any(w.cross_motif for w in wells):
        warnings.append(
            "Different activation motifs can require changes to additives, base, workup and stoichiometry. Review each recipe before testing."
        )
    if not wells[0].parents:
        warnings.append(
            "The reference has no matching reaction precedent in this index."
        )
    if len(wells) < budget:
        warnings.append(
            "Insufficient distinct supported alternatives. Remaining wells are open."
        )
    return ReactionPanel(
        reaction_smiles.strip(),
        role,
        precursor,
        context,
        budget,
        sourcing,
        tuple(sorted(excluded)),
        tuple(wells),
        len(set(pool) & by_id.keys()) + len(extra),
        dict(sorted(counts.items())),
        budget - len(wells),
        tuple(warnings),
        board.revision,
        snapshots,
        frequency_fallback=frequency_fallback,
    )
