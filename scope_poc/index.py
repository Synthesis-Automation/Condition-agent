"""Build a local, immutable scope snapshot. No production index writes."""

from __future__ import annotations

import argparse
import json
import sqlite3
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import orjson

from condition_recommender.conversion.identities import canonical_reaction_identity
from condition_recommender.corpus_io import file_sha256
from reactive_taxonomy.reaction_core.keys import digest

from .graph import screened_product
from .hitea import SOURCE as HITEA
from .hitea import iter_hitea
from .screens import SOURCE as CURATED
from .screens import read_cells

VERSION = "scope_review_index.v2"


@dataclass(frozen=True)
class Evidence:
    """One labelled experiment or a group of replicate screen readings."""

    reaction: str
    source: str
    reference: str
    series: str
    recipe: str
    description: str
    measure: str
    values: tuple[float | None, ...]
    ids: tuple[str, ...]
    edits: tuple[str, ...] = ()
    sites: tuple[str, ...] = ()
    reaction_id: str = ""
    quality: str = ""


def _catalog(study: Path) -> Iterator[Evidence]:
    for k in range(3):
        with (study / f"part{k}.exact").open("rb") as stream:
            for line in stream:
                row = orjson.loads(line)
                identity = canonical_reaction_identity(row["rxn"])
                if not identity:
                    raise ValueError(f"Invalid replay {row['obs']}")
                sites = tuple(a[1]["marked"] for a in row["anchors"])
                inputs = tuple(sorted(a[1]["smiles"] for a in row["anchors"]))
                if identity.agents or identity.reactants != inputs:
                    sites = ()
                yield Evidence(
                    identity.canonical_reaction_smiles,
                    row["src"],
                    row["ref"],
                    row["series"],
                    row["recipe"],
                    "",
                    "reported_yield_pct",
                    (row["y"],),
                    (row["obs"],),
                    tuple(row["edits"]),
                    sites,
                    row["rid"],
                    "core_" + row["quality"] + "_replayed",
                )


def _cells(study: Path) -> Iterator[Evidence]:
    for cell in read_cells(study / "cells.json"):
        target, _, halide = screened_product(cell.aryl, cell.amine)
        pair = ".".join(sorted([cell.aryl.smiles, cell.amine.smiles]))
        bond = "-".join(sorted(["C", halide]))
        edits = (
            f"broken:{bond}:SINGLE>NONE",
            "formed:C-N:NONE>SINGLE",
            "hydrogen_change:N-H:SINGLE>NONE",
        )
        yield Evidence(
            pair + ">>" + target,
            cell.source,
            "",
            "",
            digest("CN.recipe.v1", cell.recipe),
            " · ".join(cell.recipe[::2]),
            "screen_yield_pct",
            tuple(y for _, y in cell.readings),
            tuple(f"BH_HTE:{i}" for i, _ in cell.readings),
            edits,
            (cell.aryl.marked, cell.amine.marked),
            quality="assay_target_replayed",
        )


def _uv(stats: Counter, db: sqlite3.Connection) -> Iterator[Evidence]:
    for r in iter_hitea():
        stats["uv_" + r.status] += 1
        if r.review_reason or r.status == "invalid":
            reason = r.review_reason or "invalid_assay"
            stats["excluded_" + reason] += 1
            db.execute(
                "INSERT INTO excluded VALUES(?,?,?,?)",
                (r.observation_id, r.source_id, r.screen, reason),
            )
            continue
        yield Evidence(
            r.reaction,
            "HiTEA UV",
            "",
            r.screen,
            r.recipe,
            r.recipe_description,
            "uv_area_yield_pct",
            (r.value,),
            (r.observation_id,),
            reaction_id=r.source_id,
            quality="exact_only_source_mapping_unverified",
        )


def insert(db: sqlite3.Connection, rows: Iterator[Evidence]) -> Counter:
    """Store full provenance once, with separate lookups on both sides of each join."""
    stats = Counter()
    for r in rows:
        cur = db.execute(
            "INSERT INTO observations(reaction,payload) VALUES(?,?)", (r.reaction, orjson.dumps(r))
        )
        stats[r.measure] += 1
        if len(r.sites) == 2:
            a, b = r.sites
            for fixed, other in sorted({(a, b), (b, a)}):
                db.execute(
                    "INSERT INTO partners VALUES (?,?,?,?)",
                    (fixed, "|".join(r.edits), other, cur.lastrowid),
                )
    return stats


def create(db: sqlite3.Connection) -> None:
    """Create a fresh experimental schema."""
    db.executescript("""
        CREATE TABLE metadata(payload BLOB);
        CREATE TABLE excluded(observation_id TEXT, source_id TEXT, screen TEXT, reason TEXT);
        CREATE TABLE observations(id INTEGER PRIMARY KEY,reaction TEXT,payload BLOB);
        CREATE TABLE partners(fixed TEXT,edits TEXT,other TEXT,record INTEGER);
    """)


def build(study: Path, destination: Path) -> None:
    """Verify incoming artifacts against the previous study receipt before indexing."""
    receipt = json.loads((study / "receipt.json").read_text(encoding="utf-8"))
    inputs = [study / f"part{i}.exact" for i in range(3)] + [
        study / "cells.json",
        CURATED,
        study / "features.json",
        study / "external.json",
    ]
    hashes = {p.name: file_sha256(p) for p in inputs + [HITEA]}
    expected = {p.replace("\\", "/").split("/")[-1]: v for p, v in receipt["sha256"].items()}
    if receipt["version"] != "scope.v1" or any(hashes[p.name] != expected[p.name] for p in inputs):
        raise ValueError("Unbound or modified scope study input")
    if destination.exists():
        raise FileExistsError(destination)
    tmp = destination.with_suffix(".building")
    if tmp.exists():
        raise FileExistsError(tmp)
    db = sqlite3.connect(tmp)
    counts = Counter()
    try:
        create(db)
        with db:
            for source in (_catalog(study), _cells(study), _uv(counts, db)):
                counts.update(insert(db, source))
                print(counts, flush=True)
            db.execute("CREATE INDEX exact ON observations(reaction)")
            db.execute("CREATE INDEX matched ON partners(fixed,edits)")
            metadata = dict(
                version=VERSION,
                catalog=receipt["catalog"],
                catalog_id=receipt["metadata"]["catalog_id"],
                inputs=hashes,
                counts=counts,
            )
            features = orjson.loads((study / "features.json").read_bytes())
            effect = next(
                x for x in features["aryl"]["ranked"] if x["feature"] == "branched_neighbor"
            )
            metadata["aryl_cn_association"] = dict(
                feature=effect["feature"],
                original_screen="Merck 2025",
                validation_difference_points=effect["validation"],
                validation_partners=effect["checked"],
                bromide_comparisons=orjson.loads((study / "external.json").read_bytes()),
                description="Adjacent carbon with at least three heavy neighbours. "
                "Differences compare the fraction reaching 20% yield with and without this feature. "
                "Magnitude varies by source. No ranking adjustment or causal inference.",
            )
            db.execute("INSERT INTO metadata VALUES(?)", (orjson.dumps(metadata),))
    finally:
        db.close()
    tmp.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("destination", type=Path)
    build(**vars(parser.parse_args()))
