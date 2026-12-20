"""Optional read-only comparison with the active local production release.

Run `python -m precedent_poc.checks.baseline` after sampling. Only this diagnostic
needs the production packages and release. Candidate visits are a replay of
the shared-core lookup before qualification, scoring or condition selection.
"""

from __future__ import annotations

from collections import Counter
from contextlib import closing
import gzip
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Any, Callable, Iterable, Iterator

from ..sample import _digest

if TYPE_CHECKING:
    from condition_recommender.processed_catalog import ProcessedCatalog
    from condition_recommender.shared_core_index import SharedCoreIndex

DATA = Path(__file__).resolve().parents[1] / "data"
PANEL = DATA.parents[1] / "docs/AI-native/condition_task_panel.json"


def _sample_ids(data: Path, manifest: dict, sources: list[dict]) -> dict[str, str]:
    """Check that the sampled input files belong to this release."""
    sample = data / "sample.jsonl.gz"
    if _digest(sample) != manifest["sha256"]:
        raise ValueError("Sample checksum mismatch")
    known = {item["sha256"] for item in sources}
    if any(item["sha256"] not in known for item in manifest["sources"]):
        raise ValueError("Sample source absent from the pinned release")
    ids = {}
    with gzip.open(sample, "rb") as stream:
        for line in stream:
            row = json.loads(line)
            oid = row["observation_id"]
            if not oid or oid in ids:
                raise ValueError("Missing or repeated sample observation ID")
            ids[oid] = row["source"]["corpus_id"]
    expected = {s["source"]: s["selected_count"] for s in manifest["sources"]}
    if len(ids) != manifest["row_count"] or Counter(ids.values()) != expected:
        raise ValueError("Sample counts do not match manifest")
    return ids


def _evidence(db: sqlite3.Connection, catalog: ProcessedCatalog,
              ids: dict[str, str]) -> dict[str, str]:
    """Read scalar fields without expanding nested evidence or source text."""
    reactions = {}
    with closing(catalog._connect()) as source:
        for oid in sorted(ids):
            item = source.execute(
                "SELECT reaction_id,source_dataset,has_procedure,payload "
                "FROM observations WHERE id=?", (oid,),
            ).fetchone()
            status = (None, None, None, None)
            if item is not None:
                rid, dataset, procedure, payload = item
                raw = catalog._decode(payload)
                if (dataset != ids[oid] or raw["observation_id"] != oid
                        or raw["reaction_id"] != rid):
                    raise ValueError("Evidence catalog identity mismatch")
                reactions[oid] = rid
                status = (raw["admission_tier"], raw["chemistry_status"],
                          raw["condition_status"], procedure)
            db.execute("INSERT INTO membership VALUES (?,?,?,NULL,?,?,?,?)",
                       (oid, ids[oid], item is not None, *status))
    return reactions


def _trusted(index: sqlite3.Connection, reactions: dict[str, str],
             decode: Callable[[bytes], Any]) -> dict[int, str]:
    """Check each observation ID against the actual indexed row at its position.

    A reaction ID is a lookup hint. Two observations can share one and a
    catalog admission tier alone does not establish trusted index membership.
    """
    positions = {}
    for rid in sorted(set(reactions.values())):
        item = index.execute(
            "SELECT positions FROM lookups WHERE lookup_kind='reaction_ids' "
            "AND lookup_key=?", (rid,),
        ).fetchone()
        if item is not None:
            for position in decode(item[0]):
                positions[position] = rid
    members = {}
    for position in sorted(positions):
        (payload,) = index.execute(
            "SELECT payload FROM precedents WHERE position=?", (position,),
        ).fetchone()
        row = decode(payload)
        oid = row["observation_id"]
        if row["reaction_id"] != positions[position]:
            raise ValueError("Condition index lookup identity mismatch")
        if oid in reactions:
            if reactions[oid] != row["reaction_id"]:
                raise ValueError("Condition and catalog reaction IDs disagree")
            members[position] = oid
    if len(set(members.values())) != len(members):
        raise ValueError("Repeated observation ID in condition index")
    return members


def _visits(shared: SharedCoreIndex, keys: Iterable[tuple[str, str]],
            members: dict[int, str]) -> Iterator[tuple[int, str, str, int]]:
    """Restrict to the sample before deduplicating and applying any visit cap."""
    seen = set()
    for kind, key in keys:
        positions, capped = shared.lookup(kind, key, shared.row_count)
        if capped:
            raise ValueError("Unexpected truncation of full shared-core posting list")
        for position in positions:
            if position in members and position not in seen:
                seen.add(position)
                yield len(seen), members[position], kind, position


def _panel(db: sqlite3.Connection, shared: SharedCoreIndex,
           members: dict[int, str], panel: dict) -> dict:
    """Replay the ordered keys in collect_reaction_precedent_support."""
    from condition_recommender.reaction_precedent_support import reaction_evidence_core

    cap = panel["assignment"]["reference_search_limit"]
    cases = {}
    for case_id, case in panel["cases"].items():
        query = reaction_evidence_core(case["reaction"])
        keys = []
        if query is not None and query.levels:
            keys.append(("whole_reaction", query.reaction_identity))
            keys.extend((level.level, level.key) for level in query.levels)
            keys.append(("product_identity", query.product_identity))
        visits = list(_visits(shared, keys, members))
        db.executemany("INSERT INTO candidates VALUES (?,?,?,?,?)",
                       ((case_id, *visit) for visit in visits))
        cases[case_id] = {
            "query_resolved": bool(keys),
            "unique_candidates": len(visits),
            "visited": min(cap, len(visits)),
            "truncated": len(visits) > cap,
            "first_matching_key": Counter(kind for _, _, kind, _ in visits),
        }
    return {"visit_cap": cap, "cases": cases}


def _compare(data: Path, output: Path) -> dict[str, Any]:
    from condition_recommender.processed_catalog import ProcessedCatalog
    from condition_recommender.processed_release import resolve_processed_release
    from condition_recommender.shared_core_index import load_shared_core_index
    from condition_recommender.sqlite_indexing import _decompress_json, load_sqlite_generic_index

    release = resolve_processed_release()
    manifest = json.loads((data / "sample_manifest.json").read_bytes())
    ids = _sample_ids(data, manifest, release.manifest["sources"])
    catalog = ProcessedCatalog(release.artifact("evidence_catalog"))
    path = release.artifact("condition_index")
    index = load_sqlite_generic_index(path)
    shared = load_shared_core_index(release.artifact("shared_core_index"), index)
    coverage = release.manifest["coverage"]
    if (index.precedent_scope.value != "trusted"
            or catalog.catalog_id != coverage["evidence_catalog"]["catalog_id"]
            or shared.source_identity != coverage["condition_index"]["index_id"]):
        raise ValueError("Unexpected release artifact identity or index scope")

    with closing(sqlite3.connect(output)) as db:
        db.executescript("""
            CREATE TABLE membership(
                observation_id TEXT PRIMARY KEY, source TEXT, present INTEGER,
                position INTEGER UNIQUE, admission_tier TEXT, chemistry_status TEXT,
                condition_status TEXT, has_procedure INTEGER
            ) WITHOUT ROWID;
            CREATE TABLE candidates(
                case_id TEXT, visit INTEGER, observation_id TEXT, kind TEXT,
                position INTEGER, PRIMARY KEY(case_id, visit)
            ) WITHOUT ROWID;
        """)
        reactions = _evidence(db, catalog, ids)
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as source:
            members = _trusted(source, reactions, _decompress_json)
        db.executemany("UPDATE membership SET position=? WHERE observation_id=?",
                       members.items())
        summary = {
            "schema_version": "precedent_baseline.v1",
            "release_id": release.manifest["release_id"],
            "catalog_id": catalog.catalog_id,
            "index_id": shared.source_identity,
            "definition_hash": shared.definition_hash,
            "sample_sha256": manifest["sha256"],
            "panel_sha256": _digest(PANEL),
            "observations": len(ids),
            "catalog_present": len(reactions),
            "trusted_index": len(members),
            "by_source": {
                name: dict(sample=n, catalog_present=c, trusted_index=t, procedures=p)
                for name, n, c, t, p in db.execute(
                    "SELECT source,count(*),sum(present),count(position),sum(has_procedure) "
                    "FROM membership GROUP BY source"
                )
            },
            "scope": "Sample-restricted candidate visits before graph qualification",
            **_panel(db, shared, members, json.loads(PANEL.read_bytes())),
        }
        db.commit()
    return summary


def build(data: Path = DATA) -> dict[str, Any]:
    """Save membership and candidate visits using one pinned release."""
    with TemporaryDirectory(prefix="baseline.", dir=data) as stage:
        db = Path(stage) / "baseline.sqlite"
        report = Path(stage) / "baseline.json"
        summary = _compare(data, db)
        report.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        db.replace(data / db.name)
        report.replace(data / report.name)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
