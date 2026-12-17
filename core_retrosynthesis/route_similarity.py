"""Content-bound structural search over observed multistep route targets."""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing, nullcontext
import hashlib
import heapq
import json
from pathlib import Path
import re
import sqlite3
from typing import Any, Callable, Iterator
from uuid import uuid4
import zlib

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

from condition_recommender.corpus_io import file_sha256
from .processed_routes import ProcessedRouteCatalog, _historical_route_issue
from .route_contract import ReactionRouteTree, ROUTE_TREE_SCHEMA_VERSION
from .route_curation import ROUTE_CURATION_POLICY_VERSION


INDEX_VERSION = "route_similarity_index.v1"
SEARCH_VERSION = "route_candidate_search.v1"
_WEAK_SIMILARITY = 0.40
_POLICY = {
    "schema_version": INDEX_VERSION, "rdkit_version": rdBase.rdkitVersion,
    "route_curation_policy": ROUTE_CURATION_POLICY_VERSION,
    "route_tree_version": ROUTE_TREE_SCHEMA_VERSION,
    "fingerprint": "chirality-aware binary Morgan radius 2, 2048 bits",
    "scaffold": "nonstereo Bemis-Murcko", "minimum_steps": 2,
}


def _generator() -> Any:
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def _describe(smiles: str, generator: Any) -> tuple[str, str, str, bytes]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms() or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("A single connected route target is required")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    canonical = Chem.MolToSmiles(mol)
    fp = DataStructs.BitVectToBinaryText(generator.GetFingerprint(mol))
    Chem.RemoveStereochemistry(mol)
    return canonical, Chem.MolToSmiles(mol), Chem.MolToSmiles(Chem.MurckoDecompose(mol)), fp


def _batch(rows: list[tuple[str, bytes, bytes | None]]) -> tuple[list[tuple], Counter]:
    """Recheck typed topology and requalify old catalog entries against actual source."""
    indexed, rejected = [], Counter()
    generator = _generator()
    for key, tree_blob, source in rows:
        try:
            data = json.loads(zlib.decompress(tree_blob))
            if data["reaction_count"] < _POLICY["minimum_steps"]:
                rejected["single_step"] += 1
                continue
            tree = ReactionRouteTree.from_dict(data)
            if (data["schema_version"] != ROUTE_TREE_SCHEMA_VERSION or tree.route_kind != "observed"
                    or tree.source_route_id != key):
                rejected["incompatible_tree"] += 1
                continue
            if source is not None and (reason := _historical_route_issue(source)):
                rejected[reason] += 1
                continue
            description = _describe(tree.target_smiles, generator)
            indexed.append((key, tree.patent_id, tree.reaction_count, *description))
        except (ValueError, KeyError, TypeError, zlib.error, AttributeError):
            rejected["malformed_tree_or_source"] += 1
    return indexed, rejected


def build_route_similarity_index(
    route_catalog: str | Path, destination: str | Path, *, workers: int = 1,
    progress: Callable[[dict[str, Any]], None] | None = None,
) -> dict[str, Any]:
    """Build a new deterministic target index from all qualifying catalog trees."""
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")
    catalog, path = ProcessedRouteCatalog(route_catalog), Path(destination).resolve()
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f"{path.name}.{uuid4().hex}.tmp")
    before = catalog.path.stat()
    digest = file_sha256(catalog.path)
    counts, rejected = Counter(), Counter()
    try:
        with closing(catalog._connect()) as db, closing(sqlite3.connect(temporary)) as out:
            metadata = catalog._metadata(db)
            historical = metadata.get("route_curation_policy") != ROUTE_CURATION_POLICY_VERSION
            source = "COALESCE(source, X'')" if historical else "NULL"
            out.executescript("""
                CREATE TABLE metadata(payload TEXT NOT NULL);
                CREATE TABLE targets(route_id TEXT PRIMARY KEY, patent_id TEXT, steps INTEGER,
                    smiles TEXT, connectivity TEXT, scaffold TEXT, fp BLOB);
            """)
            cursor = db.execute(f"SELECT id,tree,{source} FROM routes WHERE status='validated_tree'")
            pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
            with pool as executor:
                # Bound queued blobs and worker output, including on Python < 3.14.
                while batch := cursor.fetchmany(workers * 1024):
                    chunks = [batch[i:i+128] for i in range(0, len(batch), 128)]
                    results = executor.map(_batch, chunks) if executor else map(_batch, chunks)
                    for entries, exclusions in results:
                        out.executemany("INSERT INTO targets VALUES (?,?,?,?,?,?,?)", entries)
                        rejected.update(exclusions)
                        counts["indexed_route_count"] += len(entries)
                    counts["validated_tree_count"] += len(batch)
                    if progress:
                        progress({**counts, "excluded": dict(rejected)})
            after = catalog.path.stat()
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                raise ValueError("Route catalog changed while indexing")
            if counts["indexed_route_count"] == 0:
                raise ValueError("No qualified multistep routes in the source catalog")
            report = {
                **_POLICY, **counts, "route_catalog_sha256": digest,
                "source_schema": metadata["schema_version"], "historical_requalification": historical,
                "excluded": dict(rejected), "catalog_route_count": metadata.get("route_count"),
            }
            report["index_id"] = hashlib.sha256(json.dumps(report, sort_keys=True).encode()).hexdigest()
            out.execute("INSERT INTO metadata VALUES (?)", (json.dumps(report, sort_keys=True),))
            out.commit()
        temporary.rename(path)
        return report
    finally:
        temporary.unlink(missing_ok=True)


def search_route_candidates(
    index_path: str | Path, target_smiles: str, *, expected_route_catalog_sha256: str,
    limit: int = 50,
) -> dict[str, Any]:
    """Scan all indexed fingerprints and retain a bounded, deterministic shortlist.

    Stereo is respected for similarity but ignored for excluding the actual
    target. This checks route roots only. Check intermediate occurrences and
    observation joins when hydrating a source route.
    """
    if type(limit) is not int or not 1 <= limit <= 100:
        raise ValueError("limit must be an integer in [1, 100]")
    if not isinstance(target_smiles, str) or not target_smiles.strip() or re.search(r"\s", target_smiles):
        raise ValueError("Provide one connected target SMILES")
    if not re.fullmatch(r"[a-f0-9]{64}", expected_route_catalog_sha256 or ""):
        raise ValueError("A pinned route catalog SHA-256 is required")
    canonical, connectivity, scaffold, fingerprint = _describe(target_smiles, _generator())
    query = int.from_bytes(fingerprint, "little")
    excluded = scanned = 0

    def ranked(rows: sqlite3.Cursor) -> Iterator[tuple]:
        nonlocal excluded, scanned
        for key, patent, count, smiles, graph, framework, bits in rows:
            scanned += 1
            if graph == connectivity:
                excluded += 1
                continue
            if len(bits) != len(fingerprint):
                raise ValueError("Malformed route target fingerprint")
            # Binary Morgan Tanimoto. Streaming keeps memory bounded by limit.
            other = int.from_bytes(bits, "little")
            score = (query & other).bit_count() / (query | other).bit_count()
            shared = bool(scaffold and scaffold == framework)
            yield -score, not shared, key, patent, count, smiles, framework

    uri = Path(index_path).resolve().as_uri() + "?mode=ro&immutable=1"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        record = db.execute("SELECT payload FROM metadata").fetchone()
        meta = json.loads(record[0]) if record else {}
        if any(meta.get(k) != v for k, v in _POLICY.items()):
            raise ValueError("Incompatible route similarity index or chemistry definitions")
        if meta["route_catalog_sha256"] != expected_route_catalog_sha256:
            raise ValueError("Route similarity index belongs to a different route catalog")
        index_id = meta.pop("index_id")
        if index_id != hashlib.sha256(json.dumps(meta, sort_keys=True).encode()).hexdigest():
            raise ValueError("Route similarity index metadata checksum mismatch")
        rows = db.execute("SELECT route_id,patent_id,steps,smiles,connectivity,scaffold,fp FROM targets")
        best = heapq.nsmallest(limit, ranked(rows))
        if scanned != meta["indexed_route_count"]:
            raise ValueError("Incomplete route similarity index")
    candidates = [
        {
            "route_id": key, "patent_id": patent, "reaction_count": count,
            "target_smiles": smiles, "similarity": round(-negative, 6),
            "weak_similarity": -negative < _WEAK_SIMILARITY, "same_scaffold": not different,
            "scaffold_smiles": framework or None,
        }
        for negative, different, key, patent, count, smiles, framework in best
    ]
    return {
        "schema_version": SEARCH_VERSION, "index_id": index_id, "target_smiles": canonical,
        "scaffold_smiles": scaffold or None, "indexed_route_count": scanned,
        "excluded_exact_count": excluded, "candidates": candidates,
        "ranking": "Binary Morgan radius 2 Tanimoto, then nonempty shared Murcko scaffold, then route ID",
        "weak_similarity_below": _WEAK_SIMILARITY,
        "warnings": [
            "Whole-target similarity is a structural retrieval heuristic. Check reaction sites, order and substrate differences.",
            "Connectivity can be inferred. Distinct routes or patents can describe the same experiments.",
        ],
    }
