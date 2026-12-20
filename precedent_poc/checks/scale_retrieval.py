"""Replay a frozen panel on nested literature samples. Run small before large."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from .. import Database
from .exhaustive import _Hit, _LITERATURE, _scan, _summary
from .partner_check import _direct
from .site_access import _smarts
from .site_check import DATA, LEVELS, _Question, _questions

SIZES = {"small": 35_000, "large": 100_000}
PANEL_SIZE = 30


def _open(size: str, data: Path) -> Database:
    if size == "large":
        return Database(data / "scale" / "precedents.sqlite")
    return Database() if data == DATA else Database(data / "precedents.sqlite")


def _case(db: Database, q: _Question, hits: dict[str, _Hit]) -> dict:
    """Time the public query twice, then check details on the same oriented bond."""
    query = _smarts(q)
    elapsed = {}
    for run in ("cold", "warm"):
        start = perf_counter()
        pool = db.reactions(source=_LITERATURE, formed_bond=q.bond)
        matches = pool.at_site(query)
        elapsed[run + "_seconds"] = round(perf_counter() - start, 6)
        if run == "cold":
            cold = matches
    cold_ids = [r.observation_id for r in cold]
    rows = list(matches)
    if cold_ids != [r.observation_id for r in rows]:
        raise ValueError(f"{q.key} cold and warm IDs differ")
    if len(set(cold_ids)) != len(cold_ids):
        raise ValueError(f"{q.key} duplicate indexed observation")

    cache, single = {}, set()
    indexed = {level: set() for level in LEVELS}
    for row in rows:
        oid, smiles = row.observation_id, row.reaction_smiles
        indexed["local"].add(oid)
        if smiles not in cache:
            cache[smiles] = _direct(row.graph, q)
        for level in cache[smiles]:
            indexed[level].add(oid)
        if row.stage_count == 1:
            single.add(oid)

    stages, referenced, unique, single_unique = {}, {}, {}, {}
    for level, ids in indexed.items():
        expected = {oid for oid, hit in hits.items() if level in hit.direct}
        if expected != ids:
            raise ValueError(f"{q.key} {level} mismatch: missing {sorted(expected - ids)[:5]}, "
                             f"extra {sorted(ids - expected)[:5]}")
        references = {oid: hits[oid].reference.strip() for oid in ids if hits[oid].reference.strip()}
        stages[level] = len(ids & single)
        cited = references.keys() & single
        referenced[level] = len(cited)
        unique[level] = len(set(references.values()))
        single_unique[level] = len({references[oid] for oid in cited})
    return {
        **{arm: _summary(hits, arm) for arm in ("strict", "direct", "additional")},
        "literature": len(hits), "single_stage_literature": len(single),
        "single_stage": stages, "referenced_single_stage": referenced,
        "distinct_reference_text": unique, "single_stage_distinct_reference_text": single_unique,
        "smarts": query, "pool": len(pool), **elapsed, "parity": True,
        "indexed": {level: len(ids) for level, ids in indexed.items()},
    }


def _baseline(data: Path, panel_hash: str, ids: set[str], hits: dict) -> dict:
    """Check all small literature IDs, then each retained hit and its original levels."""
    folder = data / "scale" / "small"
    raw = (folder / "reference.json").read_bytes()
    report = json.loads(raw)
    payload = (folder / "reference_hits.jsonl").read_bytes()
    with _open("small", data) as db:
        if (not report["ok"] or db.metadata != report["database"]
                or report["panel_sha256"] != panel_hash or report["cases"].keys() != hits.keys()
                or report["hits_sha256"] != sha256(payload).hexdigest()):
            raise ValueError("Small reference inputs changed")
        previous = {row.observation_id for row in db.reactions(source=_LITERATURE)}
    if len(previous) != SIZES["small"] or not previous <= ids:
        raise ValueError("Missing small literature observations")
    for line in payload.splitlines():
        record = json.loads(line)
        key, oid = record["case_id"], record["observation_id"]
        hit = hits[key].get(oid)
        if not hit or list(hit.direct) != record["direct"] or list(hit.strict) != record["strict"]:
            raise ValueError(f"{key} lost or changed levels for {oid}")
    return {"reference_sha256": sha256(raw).hexdigest(), "database": report["database"],
            "observations": len(previous), "question_observation_hits": report["question_observation_hits"],
            "superset": True}


def evaluate(size: str, data: Path = DATA) -> dict:
    """Publish checksummed evidence only after every indexed ID comparison succeeds."""
    scale = data / "scale"
    panel = (scale / "panel.json").read_bytes()
    panel_hash = sha256(panel).hexdigest()
    questions = _questions(json.loads(panel))
    if len(questions) != PANEL_SIZE:
        raise ValueError("Incomplete scale panel")
    with _open(size, data) as db:
        meta = db.metadata
        rows = db.reactions(source=_LITERATURE)
        if len(rows) != SIZES[size]:
            raise ValueError("Wrong number of literature rows")
        start = perf_counter()
        counts, hits = _scan(rows, questions)
        seconds = round(perf_counter() - start, 6)
        if counts["observations"] != len(rows):
            raise ValueError("Incomplete literature scan")
        print(f"{size} scan {len(rows)} rows in {seconds:.2f}s", flush=True)
        baseline = (_baseline(data, panel_hash, {r.observation_id for r in rows}, hits)
                    if size == "large" else None)

    cases = {}
    for q in questions:
        with _open(size, data) as db:
            if db.metadata != meta:
                raise ValueError("Database changed during benchmark")
            case = cases[q.key] = _case(db, q, hits[q.key])
        print(q.key, case["indexed"], case["cold_seconds"], case["warm_seconds"], flush=True)
    payload = b"".join(
        (json.dumps({"case_id": key, "observation_id": oid, "source": r.source,
                     "direct": r.direct, "strict": r.strict}, separators=(",", ":")) + "\n").encode()
        for key, bucket in hits.items() for oid, r in sorted(bucket.items())
    )
    summary = {
        "schema_version": "scale_reference.v1", "database": meta, **counts,
        "source": _LITERATURE, "sample_sha256": meta["sample_sha256"], "chemistry": meta["chemistry"],
        "panel_sha256": panel_hash, "hits_sha256": sha256(payload).hexdigest(),
        "question_observation_hits": sum(map(len, hits.values())), "cases": cases, "ok": True,
        "size": size, "baseline": baseline, "scan_seconds": seconds,
        "timing": "Literature formed_bond + at_site on a fresh Database then immediate repeat. "
                  "Excludes opening, result iteration and detail checks. OS caches are retained.",
    }
    output = scale / size
    output.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output) as temp:
        records, report = Path(temp) / "reference_hits.jsonl", Path(temp) / "reference.json"
        records.write_bytes(payload)
        report.write_bytes((json.dumps(summary, indent=2, sort_keys=True) + "\n").encode())
        records.replace(output / records.name)
        report.replace(output / report.name)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("size", choices=SIZES)
    evaluate(parser.parse_args().size)
