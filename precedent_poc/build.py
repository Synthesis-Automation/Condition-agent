"""Build the isolated, read-only pilot from one frozen intermediate sample."""

from __future__ import annotations

import argparse
from contextlib import closing, contextmanager
from functools import lru_cache
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
from time import monotonic
from typing import Iterator
import zlib

from rdkit import Chem, rdBase
from rdkit.Chem import rdSubstructLibrary as sl

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.reaction_graph import ReactionGraph

from .database import SCHEMA, _labels, components, element_pair
from .graphs import DATA, chemistry_key, observations, prepare
from .sample import _digest

_TABLES = """
CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE observations(
    n INTEGER PRIMARY KEY, observation_id TEXT UNIQUE NOT NULL, source TEXT,
    reference TEXT, smiles TEXT, ingredients TEXT, ingestion_status TEXT, missing_sides TEXT
);
CREATE TABLE originals(n INTEGER PRIMARY KEY, payload BLOB);
CREATE TABLE identifiers(value TEXT, n INTEGER, PRIMARY KEY(value, n)) WITHOUT ROWID;
CREATE TABLE molecules(id INTEGER PRIMARY KEY, smiles TEXT UNIQUE NOT NULL);
CREATE TABLE components(side TEXT, id INTEGER, n INTEGER, PRIMARY KEY(side,id,n)) WITHOUT ROWID;
CREATE TABLE library(payload BLOB);
CREATE TABLE graphs(smiles TEXT PRIMARY KEY, status TEXT, payload BLOB);
CREATE TABLE bonds(kind TEXT, pair TEXT, smiles TEXT, PRIMARY KEY(kind,pair,smiles)) WITHOUT ROWID;
"""
_INDEXES = """
CREATE INDEX obs_source ON observations(source);
CREATE INDEX obs_reference ON observations(reference);
CREATE INDEX obs_graph ON observations(smiles);
CREATE INDEX graph_status ON graphs(status);
"""


def _index_source(con: sqlite3.Connection, sample: Path) -> int:
    library = sl.SubstructLibrary(sl.CachedMolHolder(), sl.PatternHolder())
    mol_ids: dict[str, int] = {}
    canonical = lru_cache(maxsize=32_768)(components)
    start, n = monotonic(), 0
    for n, (row, line) in enumerate(observations(sample), 1):
        smiles = str(row["reaction"]["reaction_smiles"] or "")
        fields = split_reaction_fields(smiles)
        missing = []
        for side, index in (("reactant", 0), ("product", 2)):
            parts = canonical(fields[index]) if len(fields) == 3 else ()
            if not parts:
                missing.append(side)
            for part in sorted(set(parts)):
                if part not in mol_ids:
                    mol_ids[part] = library.AddMol(Chem.MolFromSmiles(part))
                con.execute("INSERT INTO components VALUES(?,?,?)", (side, mol_ids[part], n))
        source = row["source"]
        labels, values = _labels(row["conditions"])
        con.execute("INSERT INTO observations VALUES(?,?,?,?,?,?,?,?)", (
            n, row["observation_id"], source["corpus_id"], source["reference"] or "",
            smiles, json.dumps(labels, ensure_ascii=False), row["ingestion_status"], json.dumps(missing),
        ))
        con.execute("INSERT INTO originals VALUES(?,?)", (n, zlib.compress(line, 2)))
        con.executemany("INSERT INTO identifiers VALUES(?,?)", ((v, n) for v in sorted(values)))
        if n % 5000 == 0:
            print(f"{n} rows, {len(mol_ids)} molecules in {monotonic()-start:.1f}s", flush=True)
    con.executemany("INSERT INTO molecules VALUES(?,?)", ((i, s) for s, i in mol_ids.items()))
    con.execute("INSERT INTO library VALUES(?)", (library.Serialize(),))
    return n


def _index_graphs(con: sqlite3.Connection, cache: Path, key: str) -> None:
    con.execute("ATTACH DATABASE ? AS cache", (cache.resolve().as_uri() + "?mode=ro",))
    if dict(con.execute("SELECT key,value FROM cache.meta")).get("chemistry") != key:
        raise ValueError("Incompatible graph cache")
    # Only import graphs actually needed for the frozen sample.
    query = """SELECT o.smiles, c.payload FROM (SELECT DISTINCT smiles FROM observations) o
               LEFT JOIN cache.graphs c ON o.smiles=c.smiles"""
    for smiles, payload in con.execute(query):
        if payload is None:
            raise ValueError("Incomplete graph cache")
        graph = ReactionGraph.from_dict(json.loads(zlib.decompress(payload)))
        con.execute("INSERT INTO graphs VALUES(?,?,?)", (smiles, graph.status, payload))
        if graph.status == "resolved":
            pairs = {(e.edit_type, element_pair(e.atom_1.element, e.atom_2.element))
                     for e in graph.edits if e.edit_type in ("formed", "broken") and e.atom_2}
            con.executemany("INSERT INTO bonds VALUES(?,?,?)", (
                (kind, pair, smiles) for kind, pair in sorted(pairs)
            ))


@contextmanager
def staged_index(data: Path) -> Iterator[tuple[Path, Path]]:
    """Build source projections first and publish only once the graph cache is complete."""
    manifest = json.loads((data / "sample_manifest.json").read_bytes())
    sample, cache = data / "sample.jsonl.gz", data / "graphs.sqlite"
    if manifest["schema_version"] != "precedent_sample.v1" or _digest(sample) != manifest["sha256"]:
        raise ValueError("Unexpected sample schema or checksum")
    destination = data / "precedents.sqlite"
    key = chemistry_key()
    with TemporaryDirectory(dir=data) as temp:
        path = Path(temp) / destination.name
        with closing(sqlite3.connect(path.resolve().as_uri(), uri=True)) as con:
            con.execute("PRAGMA cache_size=-65536")
            con.executescript(_TABLES)
            with rdBase.BlockLogs():
                n = _index_source(con, sample)
            if n != manifest["row_count"] or not n or _digest(sample) != manifest["sha256"]:
                raise ValueError("Empty, changed or incomplete sample")
            con.executescript(_INDEXES)
            print("Source projections complete. Waiting for verified graphs.", flush=True)
            yield sample, cache
            if _digest(sample) != manifest["sha256"]:
                raise ValueError("Sample changed during graph preparation")
            _index_graphs(con, cache, key)
            if key != chemistry_key():
                raise ValueError("Chemistry changed during build")
            metadata = {"schema": SCHEMA, "chemistry": key, "rdkit": rdBase.rdkitVersion,
                        "sample_sha256": manifest["sha256"], "rows": str(n)}
            con.executemany("INSERT INTO metadata VALUES(?,?)", metadata.items())
            con.commit()
            if con.execute("PRAGMA quick_check").fetchall() != [("ok",)]:
                raise ValueError("Invalid pilot database")
        path.replace(destination)


def build(data: Path = DATA, workers: int = 4) -> Path:
    """Reuse compatible graph work and publish one self-contained database."""
    with staged_index(data) as (sample, cache):
        prepare(sample, cache, workers)
    return data / "precedents.sqlite"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    print(build(workers=parser.parse_args().workers))
