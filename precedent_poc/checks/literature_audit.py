"""Verify nested literature snapshots against the intermediate source, read-only.

Counts describe observations. A reference is a nonempty trimmed source string,
and component slots are source hints only. Bond pairs and warnings can overlap.
Graph checks test consistency and indexing, not chemical correctness.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import gzip
from hashlib import sha256
import json
from pathlib import Path
from typing import Any
import zlib

from .. import Database
from ..database import _labels
from ..graphs import DATA, observations
from ..sample import INPUT_SCHEMA, SEED, SOURCE_ROOT, SOURCES, _digest


def _ranked_source(path: Path) -> list[bytes]:
    """Reconstruct the full order independently of the sampler's bounded heap."""
    ranked: dict[bytes, bytes] = {}
    for row, line in observations(path):
        key = row["observation_id"]
        if not key.strip() or row["source"]["corpus_id"] != SOURCES[0].source:
            raise ValueError("Invalid source identity")
        rank = sha256(f"{SEED}\0{key}".encode()).digest()
        if rank in ranked:
            raise ValueError("Duplicate observation or rank")
        ranked[rank] = sha256(line if line.endswith(b"\n") else line + b"\n").digest()
    return [ranked[rank] for rank in sorted(ranked)]


@dataclass
class _Counts:
    counts: Counter[str] = field(default_factory=Counter)
    references: set[str] = field(default_factory=set)
    joint: set[str] = field(default_factory=set)

    def add(self, reference: str, ingredients: bool, stage: int | None, roles: set[str]) -> None:
        single = type(stage) is int and stage == 1
        multi = type(stage) is int and stage > 1
        jointly = single and ingredients and bool(reference)
        if reference:
            self.references.add(reference)
        if jointly:
            self.joint.add(reference)
        self.counts.update(
            rows=1, with_reference=bool(reference), with_ingredients=ingredients,
            single_stage=single, multistage=multi, unknown_stage=not (single or multi),
            single_stage_with_reference_and_ingredients=jointly,
            with_catalyst_hint="catalyst" in roles, with_reagent_hint="reagent" in roles,
            joint_with_reagent_or_catalyst_hint=jointly and bool(roles & {"catalyst", "reagent"}),
        )

    def summary(self) -> dict[str, int]:
        return dict(self.counts, distinct_references=len(self.references),
                    distinct_joint_references=len(self.joint))


def _pairs(graph: dict[str, Any]) -> set[tuple[str, str]]:
    """Independently recover the element-pair index from serialized edits."""
    if graph["status"] != "resolved":
        return set()
    atoms = graph["atoms"]
    return {
        (edit["edit_type"], "-".join(sorted(
            atoms[edit[key]]["element"] for key in ("atom_1", "atom_2")
        )))
        for edit in graph["edits"]
        if edit["edit_type"] in ("formed", "broken") and edit["atom_2"] is not None
    }


def _scan(db: Database, sample: Path, ranked: list[bytes], count: int,
          prior: dict[str, Any] | None) -> dict[str, Any]:
    """Check every observation, raw payload, overlapping graph and indexed bond."""
    con = db._con
    for table in ("observations", "originals"):
        if con.execute(f"SELECT count(*) FROM {table}").fetchone()[0] != count:
            raise ValueError(f"Incorrect row count in {table}")
    rows = con.execute("""
        SELECT o.n,o.observation_id,o.source,o.reference,o.smiles,o.ingredients,
               o.ingestion_status,o.missing_sides,r.payload,g.status,g.payload
        FROM observations o JOIN originals r USING(n) JOIN graphs g USING(smiles)
        ORDER BY o.n""")
    prefix = prior["all"]["rows"] if prior else 0
    counts: dict[str, _Counts] = defaultdict(_Counts)
    warnings: Counter[str] = Counter()
    missing: Counter[str] = Counter()
    graph_status: dict[str, str] = {}
    bonds: set[tuple[str, str, str]] = set()
    raw_hash, graph_hash = sha256(), sha256()
    with gzip.open(sample, "rb") as stream:
        for i, (row, line, expected) in enumerate(zip(rows, stream, ranked[:count], strict=True), 1):
            n, oid, corpus, ref, smiles, labels, status, sides, payload, state, packed = row
            if n != i or sha256(line).digest() != expected or line != zlib.decompress(payload):
                raise ValueError(f"Source bytes or position differ at row {i}")
            raw_hash.update(line)
            raw = json.loads(line)
            source, conditions = raw["source"], raw["conditions"]
            names, _ = _labels(conditions)
            if (oid, corpus, ref, smiles, json.loads(labels), status) != (
                raw["observation_id"], source["corpus_id"], source["reference"] or "",
                str(raw["reaction"]["reaction_smiles"] or ""), names, raw["ingestion_status"],
            ):
                raise ValueError(f"Observation projection differs at row {i}")
            data = zlib.decompress(packed)
            graph_hash.update(sha256(data).digest())
            if prior and i == prefix and graph_hash.hexdigest() != prior["graph_sequence_sha256"]:
                raise ValueError("Overlapping graph payloads changed")
            graph = json.loads(data)
            if state != graph["status"]:
                raise ValueError(f"Graph status differs at row {i}")
            graph_status[smiles] = state
            if state == "unresolved":
                warnings.update({w.split(":")[0] for w in graph["warnings"]})
                missing[",".join(json.loads(sides)) or "neither"] += 1
            roles = {c.get("source_role_hint") for c in conditions["components"]
                     if any(str(x.get("value") or "").strip() for x in c["identifiers"])}
            groups = ["all", state]
            for kind, pair in _pairs(graph):
                bonds.add((kind, pair, smiles))
                groups.append(f"{kind}_{pair}")
            for group in groups:
                counts[group].add(ref.strip(), bool(names), conditions.get("declared_stage_count"), roles)
            if i in (1, count):
                record = db.get(oid)
                if db.get(record.ref).observation_id != oid:
                    raise ValueError("Citation round trip failed")
    if len(graph_status) != con.execute("SELECT count(*) FROM graphs").fetchone()[0]:
        raise ValueError("Unexpected graph rows")
    for bond in con.execute("SELECT kind,pair,smiles FROM bonds"):
        if bond not in bonds:
            raise ValueError("Spurious indexed bond")
        bonds.remove(bond)
    if bonds:
        raise ValueError("Missing indexed bond")
    return {
        "content_sha256": raw_hash.hexdigest(), "graph_sequence_sha256": graph_hash.hexdigest(),
        "verified_prefix_rows": prefix, "distinct_smiles_by_status": Counter(graph_status.values()),
        "unresolved_warnings": warnings, "unresolved_unindexed_sides": missing,
        **{key: counts[key].summary() for key in sorted(counts)},
    }


def audit(folders: list[Path], source_root: Path = SOURCE_ROOT) -> dict[str, Any]:
    """Audit increasing literature-only snapshots, checking each against the original."""
    if not folders or len({p.name for p in folders}) != len(folders):
        raise ValueError("Provide uniquely named snapshots")
    source = SOURCES[0]
    path = source_root / source.path
    digest = _digest(path)
    ranked = _ranked_source(path)
    reports: dict[str, Any] = {}
    prior = None
    for folder in folders:
        manifest = json.loads((folder / "sample_manifest.json").read_bytes())
        sample = folder / "sample.jsonl.gz"
        count = manifest["row_count"]
        info, = manifest["sources"]
        if not (prior["all"]["rows"] if prior else 0) < count <= len(ranked):
            raise ValueError("Expected increasing sample sizes within the literature source")
        if (manifest["schema_version"], manifest["source_schema"], manifest["seed"],
                info["source"], info["path"], info["sha256"], info["source_count"],
                info["selected_count"], manifest["sha256"]) != (
                    "precedent_sample.v1", INPUT_SCHEMA, SEED, source.source, source.path,
                    digest, len(ranked), count, _digest(sample)):
            raise ValueError("Unexpected literature sample provenance")
        with Database(folder / "precedents.sqlite") as db:
            if (db.metadata["sample_sha256"] != manifest["sha256"]
                    or db.metadata["rows"] != str(count)):
                raise ValueError("Database sample mismatch")
            report = _scan(db, sample, ranked, count, prior)
            if report["content_sha256"] != manifest["content_sha256"]:
                raise ValueError("Unexpected sample contents")
            prior = reports[folder.name] = dict(report, metadata=db.metadata)
    if _digest(path) != digest:
        raise ValueError("Source changed during audit")
    return {"schema_version": "literature_audit.v1", "source_sha256": digest,
            "source_rows": len(ranked), "snapshots": reports}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshots", nargs="+", help="Folder names under precedent_poc/data")
    args = parser.parse_args()
    print(json.dumps(audit([DATA / name for name in args.snapshots]), indent=2))
