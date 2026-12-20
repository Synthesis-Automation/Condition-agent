"""Resumable offline graph analysis, independent of production admission or ranking."""

from __future__ import annotations

import argparse
from contextlib import closing
import gzip
from hashlib import sha256
import json
from multiprocessing import get_context
from pathlib import Path
import sqlite3
from time import monotonic
from typing import Any, Iterator
import zlib

from rdkit import rdBase

import reactive_taxonomy
from reactive_taxonomy.reaction_graph import build_reaction_graph

DATA = Path(__file__).resolve().parent / "data"
CACHE_SCHEMA = "poc.graphs.v1"


def chemistry_key() -> str:
    """Pin code, definitions and runtime used to interpret graphs."""
    root = Path(reactive_taxonomy.__file__).resolve().parent
    digest = sha256((CACHE_SCHEMA + rdBase.rdkitVersion).encode())
    for path in sorted(root.rglob("*")):
        if path.suffix in {".json", ".py"} and path.is_file():
            digest.update(path.relative_to(root).as_posix().encode())
            digest.update(sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def observations(path: Path) -> Iterator[tuple[dict[str, Any], bytes]]:
    """Read one immutable intermediate row at a time."""
    with gzip.open(path, "rb") as stream:
        for line in stream:
            row = json.loads(line)
            if row["schema_version"] != "source_observation.v1":
                raise ValueError("Unexpected intermediate observation version")
            yield row, line


def _analyze(smiles: str) -> tuple[str, bytes]:
    graph = build_reaction_graph(smiles)
    data = json.dumps(graph.to_dict(), separators=(",", ":"), allow_nan=False).encode()
    return smiles, zlib.compress(data, level=2)


def _worker_init() -> None:
    rdBase.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.error")


def prepare(sample: Path, cache: Path, workers: int = 4) -> None:
    """Cache graph projections by exact input. Commit checkpoints even in a long build."""
    if workers < 1:
        raise ValueError("workers must be positive")
    key = chemistry_key()
    start = monotonic()
    with closing(sqlite3.connect(cache)) as con:
        con.execute("CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT)")
        con.execute("CREATE TABLE IF NOT EXISTS graphs(smiles TEXT PRIMARY KEY, payload BLOB)")
        con.execute("INSERT OR IGNORE INTO meta VALUES('chemistry',?)", (key,))
        if con.execute("SELECT value FROM meta WHERE key='chemistry'").fetchone()[0] != key:
            raise ValueError("Incompatible graph cache. Use a fresh cache path.")
        con.commit()
        existing = {v for v, in con.execute("SELECT smiles FROM graphs")}
        needed = dict.fromkeys(str(r["reaction"]["reaction_smiles"] or "")
                               for r, _ in observations(sample))
        queue = [v for v in needed if v not in existing]
        print(f"{len(needed)} reaction strings, {len(queue)} to analyze", flush=True)
        if not queue:
            return

        def store(rows: Iterator[tuple[str, bytes]]) -> None:
            for n, pair in enumerate(rows, 1):
                con.execute("INSERT INTO graphs VALUES(?, ?)", pair)
                if n % 250 == 0:
                    con.commit()
                if n % 1000 == 0 or n == len(queue):
                    print(f"{n}/{len(queue)} graphs in {monotonic()-start:.1f}s", flush=True)
            con.commit()

        if workers == 1:
            store(map(_analyze, queue))
        else:
            with get_context("spawn").Pool(workers, initializer=_worker_init) as pool:
                store(pool.imap_unordered(_analyze, queue, chunksize=8))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    prepare(DATA / "sample.jsonl.gz", DATA / "graphs.sqlite", args.workers)
