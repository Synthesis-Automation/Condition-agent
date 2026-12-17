"""Index all product occurrences from qualified multistep trees for core searches."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from contextlib import closing, nullcontext
import hashlib
import json
from pathlib import Path
import re
import sqlite3
from typing import Any, Callable, Iterator
from uuid import uuid4
import zlib

from rdkit import Chem, DataStructs, rdBase

from condition_recommender.corpus_io import file_sha256
from .processed_routes import ProcessedRouteCatalog
from .route_contract import ROUTE_TREE_SCHEMA_VERSION
from .route_curation import ROUTE_CURATION_POLICY_VERSION
from .route_similarity import search_route_candidates


_POLICY = {
    "schema_version": "route_step_index.v1", "rdkit_version": rdBase.rdkitVersion,
    "route_curation_policy": ROUTE_CURATION_POLICY_VERSION,
    "route_tree_version": ROUTE_TREE_SCHEMA_VERSION, "pattern_bits": 2048,
}


def _digest(data: dict[str, Any]) -> str:
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


def open_readonly(path: Path) -> sqlite3.Connection:
    """Open one immutable index. Never implicitly create a database."""
    return sqlite3.connect(path.resolve(strict=True).as_uri() + "?mode=ro&immutable=1", uri=True)


def check_step_index(db: sqlite3.Connection, expected_route_catalog_sha256: str) -> dict[str, Any]:
    """Fail closed on incompatible fingerprints, metadata, source binding or coverage."""
    row = db.execute("SELECT payload FROM metadata").fetchone()
    data = json.loads(row[0]) if row else {}
    if any(data.get(k) != v for k, v in _POLICY.items()):
        raise ValueError("Incompatible route step index")
    if not re.fullmatch(r"[a-f0-9]{64}", expected_route_catalog_sha256 or ""):
        raise ValueError("A pinned route catalog SHA-256 is required")
    if data.get("route_catalog_sha256") != expected_route_catalog_sha256:
        raise ValueError("Step index belongs to a different route catalog")
    identity = data.pop("index_id", None)
    if identity != _digest(data):
        raise ValueError("Step index metadata checksum mismatch")
    if db.execute("SELECT count(*) FROM steps").fetchone()[0] != data["step_count"]:
        raise ValueError("Incomplete route step index")
    return {**data, "index_id": identity}


def verify_route_step_index(index_path: Path, *, expected_route_catalog_sha256: str) -> dict[str, Any]:
    """Validate the step index and its source binding before attaching it to a workspace."""
    with closing(open_readonly(index_path)) as db:
        metadata = check_step_index(db, expected_route_catalog_sha256)
        if db.execute("SELECT COUNT(*) FROM products").fetchone()[0] != metadata["product_count"]:
            raise ValueError("Incomplete route product fingerprints")
        return metadata


def pattern_bits(mol: Chem.Mol) -> bytes:
    """Produce the pattern inclusion prefilter only. Always verify graph matches."""
    return DataStructs.BitVectToBinaryText(Chem.PatternFingerprint(mol, fpSize=_POLICY["pattern_bits"]))


def _fingerprints(batch: list[tuple[str]]) -> list[tuple[str, bytes]]:
    return [(s, pattern_bits(Chem.MolFromSmiles(s))) for s, in batch]


def _walk(node: dict[str, Any]) -> Iterator[tuple[str, str, str]]:
    reaction = node["reaction"]
    if reaction is None:
        return
    evidence = reaction["evidence"]
    if evidence["evidence_kind"] != "observed":
        raise ValueError("Route contains a non-observed step")
    yield node["smiles"], evidence["source_reaction_id"], reaction["reaction_smiles"]
    for child in reaction["children"]:
        yield from _walk(child)


def _populate(
    db: sqlite3.Connection, routes: sqlite3.Connection, targets: sqlite3.Connection,
    workers: int, progress: Callable[[dict[str, Any]], None] | None,
) -> dict[str, int]:
    db.executescript("""
        CREATE TABLE metadata(payload TEXT NOT NULL);
        CREATE TABLE steps(product TEXT, route_id TEXT, reaction_id TEXT, mapped TEXT);
        CREATE TABLE products(product TEXT, bits BLOB);
    """)
    wanted = {k: (n, s) for k, n, s in targets.execute("SELECT route_id,steps,smiles FROM targets")}
    counts = {"route_count": 0, "step_count": 0, "product_count": 0}
    for rid, blob in routes.execute("SELECT id,tree FROM routes WHERE status='validated_tree'"):
        if rid not in wanted:
            continue
        tree = json.loads(zlib.decompress(blob))
        expected, target = wanted.pop(rid)
        root = tree["root"]["smiles"]
        if (tree["source_route_id"] != rid or tree["route_kind"] != "observed" or expected < 2
                or tree["schema_version"] != ROUTE_TREE_SCHEMA_VERSION
                or (root != target and Chem.MolToSmiles(Chem.MolFromSmiles(root)) != target)):
            raise ValueError("Indexed route identity or target mismatch")
        items = list(_walk(tree["root"]))
        if len(items) != expected or expected != tree["reaction_count"]:
            raise ValueError("Indexed step count mismatch")
        db.executemany("INSERT INTO steps VALUES (?,?,?,?)", ((s, rid, k, m) for s, k, m in items))
        counts["route_count"] += 1
        counts["step_count"] += len(items)
        if progress and counts["route_count"] % 25000 == 0:
            progress(dict(counts))
    if wanted:
        raise ValueError("Indexed routes missing from catalog")
    db.execute("CREATE INDEX step_product ON steps(product)")
    cursor = db.execute("SELECT DISTINCT product FROM steps ORDER BY product")
    pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
    with pool as executor:
        while batch := cursor.fetchmany(workers * 2048):
            chunks = [batch[i:i+256] for i in range(0, len(batch), 256)]
            results = executor.map(_fingerprints, chunks) if executor else map(_fingerprints, chunks)
            for rows in results:
                db.executemany("INSERT INTO products VALUES (?,?)", rows)
            counts["product_count"] += len(batch)
            if progress:
                progress(dict(counts))
    return counts


def build_route_step_index(
    route_catalog: Path, route_similarity_index: Path, destination: Path, *, workers: int = 1,
    progress: Callable[[dict[str, Any]], None] | None = None,
) -> dict[str, Any]:
    """Use a content-bound route shortlist and index all its observed reaction nodes."""
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")
    destination = destination.resolve()
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(exist_ok=True, parents=True)
    tmp = destination.with_name(destination.name + "." + uuid4().hex + ".tmp")
    catalog = ProcessedRouteCatalog(route_catalog)
    sources = (catalog.path, route_similarity_index)

    def stamps() -> tuple:
        return tuple((p.stat().st_size, p.stat().st_mtime_ns) for p in sources)

    before = stamps()
    digest = file_sha256(catalog.path)
    # Check versions, content binding and completeness before using the qualification list.
    verified = search_route_candidates(
        route_similarity_index, "CCO", expected_route_catalog_sha256=digest, limit=1,
    )
    try:
        with closing(sqlite3.connect(tmp)) as db, closing(catalog._connect()) as routes, \
                closing(open_readonly(route_similarity_index)) as targets:
            counts = _populate(db, routes, targets, workers, progress)
            if counts["route_count"] != verified["indexed_route_count"] or before != stamps():
                raise ValueError("Route source changed or incomplete during step indexing")
            report = {
                **_POLICY, **counts, "route_catalog_sha256": digest,
                "route_similarity_index_id": verified["index_id"],
            }
            report["index_id"] = _digest(report)
            db.execute("INSERT INTO metadata VALUES (?)", (json.dumps(report, sort_keys=True),))
            db.commit()
        tmp.rename(destination)
        return report
    finally:
        tmp.unlink(missing_ok=True)
