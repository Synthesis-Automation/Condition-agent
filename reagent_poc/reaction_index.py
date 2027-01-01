"""Build the private, versioned reaction index from original labelled observations."""

from __future__ import annotations

from collections import Counter
from contextlib import closing, contextmanager
import json
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile
from typing import Iterator

from condition_recommender.reagent_analogs import DEFINITION_SHA, edit_context
from precedent_poc.database import Database, Observation
from precedent_poc.graphs import chemistry_key
from .demand import Claims, DATA, _claims, _parent
from .pipeline import HOME
from .workbench import ReviewBoard

INDEX = HOME / "reaction_uses.sqlite"
SCOPES = ("full", "expanded-conditions")
SCHEMA = "reaction_uses.v1"
Assignments = dict[tuple[str, str, str, Claims], str]


def _manifest(board: ReviewBoard) -> dict[str, str]:
    meta = {
        "schema": SCHEMA,
        "revision": board.revision,
        "chemistry": chemistry_key(),
        "definitions": DEFINITION_SHA,
    }
    for scope in SCOPES:
        if scope not in board.snapshot["sources"]:
            raise ValueError(f"Rebuild the catalog including the {scope} snapshot.")
        src = board.snapshot["sources"][scope]
        if src["returned_groups"] != src["groups"]:
            raise ValueError(
                "Rebuild the complete reagent catalog without a preview limit."
            )
        meta[scope] = src["sha256"]
    return meta


def _assignments(board: ReviewBoard) -> Assignments:
    return {
        (r["scope"], r["corpus"], r["role"], _claims(r)): sid
        for sid, r in board.resolved_materials()
        if r["scope"] in SCOPES
    }


def _reported_inputs(
    scope: str, row: Observation, raw: dict, keys: Assignments,
) -> set[tuple[str, str]] | None:
    """Use whole reported claims. Return None for a pooled stage, an empty set for no matches."""
    if raw["observation_id"] != row.observation_id or raw["source"]["corpus_id"] != row.source:
        raise ValueError("Source and observation index disagree.")
    conditions = raw["conditions"]
    flags = (*raw.get("warnings", ()), *conditions.get("warnings", ()))
    if conditions.get("declared_stage_count") not in (None, 1) or any(
        "MULTISTAGE" in f for f in flags
    ):
        return None
    resolved = set()
    for component in conditions["components"]:
        field = component.get("source_role_hint")
        if field in {"catalyst", "solvent", "ligand", "reagent"}:
            sid = keys.get((scope, row.source, field, _claims(component)))
            if sid:
                resolved.add((sid, field))
    return resolved


def _populate(
    target: sqlite3.Connection, board: ReviewBoard, data: Path
) -> dict[str, int]:
    meta = _manifest(board)
    target.executescript("""
        CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE evidence(n INTEGER PRIMARY KEY, signature TEXT, reaction TEXT,
            features TEXT, scope TEXT, corpus TEXT, parent TEXT, oid TEXT UNIQUE);
        CREATE TABLE uses(n INTEGER, sid TEXT, field TEXT, PRIMARY KEY(n,sid,field)) WITHOUT ROWID;
    """)
    keys = _assignments(board)
    counts = Counter()
    seen = set()
    for scope in SCOPES:
        with Database(data / scope / "precedents.sqlite") as db:
            if db.metadata["sample_sha256"] != meta[scope]:
                raise ValueError(f"{scope} differs from the published catalog.")
            for row in db.reactions():
                oid = row.observation_id
                if oid in seen:
                    counts["duplicate"] += 1
                    continue
                seen.add(oid)
                if row.graph_status != "resolved" or row.ingestion_status != "accepted":
                    counts["unverified"] += 1
                    continue
                raw = row.raw
                source = raw["source"]
                resolved = _reported_inputs(scope, row, raw, keys)
                if resolved is None:
                    counts["multistage"] += 1
                    continue
                if not resolved:
                    counts["no_material"] += 1
                    continue
                graph = row.graph
                if any("CONFLICT" in w for w in graph.warnings):
                    counts["conflict"] += 1
                    continue
                context = edit_context(graph)
                basis, parent = _parent(source, source.get("source_record_id") or oid)
                n = target.execute(
                    "INSERT INTO evidence VALUES(NULL,?,?,?,?,?,?,?)",
                    (
                        context.signature,
                        context.reaction,
                        json.dumps(context.features),
                        scope,
                        row.source,
                        json.dumps([basis, parent]),
                        oid,
                    ),
                ).lastrowid
                target.executemany(
                    "INSERT INTO uses VALUES(?,?,?)",
                    [(n, *pair) for pair in sorted(resolved)],
                )
                counts[row.source] += 1
                if n % 25000 == 0:
                    print(f"Indexed {n:,} observations", flush=True)
            if len(seen) != sum(
                board.snapshot["sources"][s]["observations"]
                for s in SCOPES[: SCOPES.index(scope) + 1]
            ):
                raise ValueError("Source count differs from the published extraction.")
    target.execute("CREATE INDEX by_signature ON evidence(signature)")
    target.executemany("INSERT INTO meta VALUES(?,?)", meta.items())
    return dict(counts)


def build_index(
    board: ReviewBoard, *, path: Path = INDEX, data: Path = DATA
) -> dict[str, int]:
    """Publish only a complete build, leaving an existing index intact on failure."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, suffix=".sqlite", delete=False) as stream:
        tmp = Path(stream.name)
    try:
        with closing(sqlite3.connect(tmp)) as db, db:
            counts = _populate(db, board, data)
        tmp.replace(path)
        return counts
    finally:
        tmp.unlink(missing_ok=True)


@contextmanager
def open_index(board: ReviewBoard, path: Path = INDEX) -> Iterator[sqlite3.Connection]:
    """Reject stale assignments, graph definitions or source releases."""
    try:
        db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    except sqlite3.Error as exc:
        raise ValueError(
            "Build the local reaction index with python -m reagent_poc.reaction_index."
        ) from exc
    try:
        with closing(db):
            if dict(db.execute("SELECT key,value FROM meta")) != _manifest(board):
                raise ValueError(
                    "Stale reaction index. Rebuild with python -m reagent_poc.reaction_index."
                )
            yield db
    except sqlite3.Error as exc:
        raise ValueError(
            "Cannot read the reaction index or the original precedent databases."
        ) from exc


if __name__ == "__main__":
    from .enrich import CatalogStore

    current = CatalogStore().current()
    if current is None:
        raise SystemExit("Publish the local reagent catalog first.")
    print(json.dumps(build_index(current), sort_keys=True))
