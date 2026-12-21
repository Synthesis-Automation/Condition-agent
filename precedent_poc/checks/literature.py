"""Build one isolated Phase 5 literature snapshot using the existing pilot."""

from __future__ import annotations

import argparse
from contextlib import closing
from dataclasses import replace
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from ..build import build
from ..database import Database
from ..graphs import DATA, chemistry_key
from ..sample import SOURCE_ROOT, SOURCES, _digest, build_sample

SIZES = {"lit10": 10_000, "lit35": 35_000, "scale": 100_000, "full": 257_499}
SOURCE_SHA256 = "d790d8d5c6e6ce2aa78cf588c52880147be90bbc89902d34c45c5cc45f688ce9"


def _seed_cache(source: Path, destination: Path) -> None:
    """Reuse only compatible graph work. Each public index contains its own rows."""
    if destination.exists() or not source.is_file():
        return
    with closing(sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True)) as src:
        if dict(src.execute("SELECT key,value FROM meta")).get("chemistry") != chemistry_key():
            return
        with TemporaryDirectory(dir=destination.parent) as temp:
            path = Path(temp) / destination.name
            with closing(sqlite3.connect(path)) as dst:
                src.backup(dst)
            path.rename(destination)


def make_index(snapshot: str, workers: int = 4) -> Path:
    """Freeze a literature prefix and resume graph work without replacing a published index."""
    if snapshot not in SIZES or workers < 1:
        raise ValueError("Choose a Phase 5 snapshot and a positive worker count")
    group = replace(SOURCES[0], count=SIZES[snapshot])
    if _digest(SOURCE_ROOT / group.path) != SOURCE_SHA256:
        raise ValueError("Expected the frozen Phase 5 literature source")
    folder = DATA / snapshot
    manifest = build_sample(source_root=SOURCE_ROOT, output=folder, sources=(group,))
    if manifest["sources"][0]["sha256"] != SOURCE_SHA256:
        raise ValueError("Literature source changed during sampling")
    index = folder / "precedents.sqlite"
    if index.exists():
        with Database(index) as db:
            if (db.metadata["sample_sha256"] != manifest["sha256"]
                    or int(db.metadata["rows"]) != group.count):
                raise ValueError("Existing index does not match the sample")
        return index
    _seed_cache(DATA / "scale" / "graphs.sqlite", folder / "graphs.sqlite")
    return build(folder, workers=workers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", choices=SIZES)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    print(make_index(args.snapshot, args.workers))
