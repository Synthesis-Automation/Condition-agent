"""Source-bound reaction examples for a resolved reagent or proposed alternative."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import sqlite3
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .workbench import ReviewBoard


@dataclass(frozen=True)
class ReportedUse:
    """A reported condition component and its observation-level outcomes."""

    observation_id: str
    source_record_id: str
    reference: str
    reaction_smiles: str
    graph_status: str
    ingestion_status: str
    components: tuple[dict[str, Any], ...]
    conditions: dict[str, Any]
    outcomes: tuple[dict[str, Any], ...]
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class CorpusExamples:
    """A bounded sample in source order, with explicit missing evidence."""

    scope: str
    corpus: str
    sample_sha256: str
    examples: tuple[ReportedUse, ...]
    truncated: bool
    issue: str = ""


@dataclass(frozen=True)
class PrecedentReport:
    """Unpooled observations, independent of matched Roche comparisons."""

    substance_id: str
    name: str
    reactant: str
    revision: str
    sources: tuple[CorpusExamples, ...]
    warnings: tuple[str, ...]
    schema_version: str = "reagent_precedents.v1"


def reported_uses(
    query: str,
    *,
    board: ReviewBoard | None = None,
    reactant: str = "",
    limit: int = 3,
    data: Path | None = None,
) -> PrecedentReport:
    """Find reported uses per corpus, optionally requiring one exact reactant.

    The ingredient index is a prefilter. Confirm the entire identifier set and
    reported field on a single original component before displaying any result.
    """
    from precedent_poc.database import Database, components
    from .demand import DATA, SCOPES, _claims
    from .enrich import CatalogStore

    if type(limit) is not int or not 1 <= limit <= 20:
        raise ValueError("Choose 1 to 20 examples per corpus.")
    if reactant and len(components(reactant)) != 1:
        raise ValueError("Provide one concrete reactant SMILES.")
    board = board or CatalogStore().current()
    if board is None:
        raise ValueError("Build the local reagent catalog first.")
    identity = board.library.lookup(query)
    if (
        identity.status != "resolved"
        or not identity.substance
        or identity.substance.caution
    ):
        raise ValueError("Resolve the material to one undisputed registry ID first.")
    sid = identity.substance.substance_id
    by_source = defaultdict(set)
    for group in board.resolved_groups(sid):
        if group["scope"] in SCOPES:
            by_source[group["scope"], group["corpus"]].add(
                (group["role"], _claims(group))
            )
    sources = []
    warnings = [
        "Examples are in source order. Outcomes belong to the whole reported experiment. "
        "They cannot establish the effect of changing this reagent."
    ]
    seen = set()
    for (scope, corpus), keys in sorted(by_source.items()):
        meta = board.snapshot["sources"][scope]
        stamp = meta["sha256"]
        if meta["returned_groups"] < meta["groups"]:
            warnings.append(
                f"{scope} has partial identity coverage from a limited extraction."
            )
        # One literal per group suffices. Prefer an explicit code over short names.
        tokens = tuple(
            min(claims, key=lambda p: (p[0] == "name", p))[1] for _, claims in keys
        )
        path = (data or DATA) / scope / "precedents.sqlite"
        found = []
        truncated = False
        issue = ""
        try:
            with Database(path) as db:
                if db.metadata["sample_sha256"] != stamp:
                    raise ValueError("Different source release")
                rows = db.ingredient_examples(
                    tokens, source=corpus, reactant=reactant, limit=201
                )
                truncated = len(rows) > 200
                for row in rows[:200]:
                    if row.observation_id in seen:
                        continue
                    raw = row.raw
                    if (
                        raw["observation_id"] != row.observation_id
                        or raw["source"]["corpus_id"] != corpus
                    ):
                        raise ValueError("Original and index disagree")
                    matched = tuple(
                        c
                        for c in raw["conditions"]["components"]
                        if (c.get("source_role_hint") or "Unspecified", _claims(c))
                        in keys
                    )
                    if not matched:
                        continue
                    if len(found) == limit:
                        truncated = True
                        break
                    seen.add(row.observation_id)
                    found.append(
                        ReportedUse(
                            row.observation_id,
                            raw["source"].get("source_record_id") or "",
                            row.conditions.citation,
                            row.reaction_smiles,
                            row.graph_status,
                            row.ingestion_status,
                            matched,
                            raw["conditions"],
                            tuple(raw.get("outcomes") or ()),
                            row.conditions.warnings,
                        )
                    )
        except (sqlite3.Error, OSError, KeyError, ValueError):
            found.clear()
            issue = "Source missing, incompatible or changed. Rebuild against the current snapshot."
        sources.append(
            CorpusExamples(scope, corpus, stamp, tuple(found), truncated, issue)
        )
    if not sources:
        warnings.append(
            "No resolved whole-material group in the published precedent audit."
        )
    return PrecedentReport(
        sid,
        identity.substance.name,
        reactant,
        board.revision,
        tuple(sources),
        tuple(dict.fromkeys(warnings)),
    )
