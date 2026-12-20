"""Audit matched literature sessions, keeping agent judgments separate from site checks."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
from random import Random

from .. import Database
from .exhaustive import _LITERATURE
from .paired import _evidence, _hash, _read, _records
from .scale import BLOCKS, OUT, PANEL
from .scale_retrieval import _open
from .site_check import DATA

SIZES = ("small", "large")


def _freeze(path: Path, payload: dict) -> None:
    data = (json.dumps(payload, ensure_ascii=False, indent=2) + "\n").encode()
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f"Trial evidence changed: {path.name}")
    if not path.exists():
        path.write_bytes(data)


def _check_inputs() -> dict:
    lock = _read(OUT / "lock.json")
    for path, digest in lock["hashes"].items():
        if _hash(DATA.parent / path) != digest:
            raise ValueError(f"Trial input changed: {path}")
    for size in SIZES:
        groups = [v["cases"] for v in lock["runs"].values() if v["size"] == size]
        if groups != BLOCKS:
            raise ValueError(f"Incorrect trial assignments for {size}")
    return lock


def _resolve(db: Database, token: str) -> tuple[dict, dict]:
    """Resolve each short citation independently, retaining full IDs for export."""
    try:
        row = db.get(token)
    except (KeyError, ValueError):
        return {}, {"ref": token, "id": None, "valid": False, "stages": None}
    if row.ref != token or row.source != _LITERATURE or row.raw["observation_id"] != row.observation_id:
        raise ValueError("Invalid sample citation")
    return _evidence(row), {"ref": token, "id": row.observation_id, "stages": row.stage_count,
                            "valid": bool(row.reference.strip()), "status": row.graph_status}


def _collect(db: Database, name: str, config: dict, cases: dict) -> tuple[list, dict]:
    folder = OUT / "sessions" / name
    result = _read(folder / "result.json")
    events = _records(folder / "events.jsonl")
    if set(result) != set(config["cases"]) or not events:
        raise ValueError(f"Missing questions or logs in {name}")
    run = {**config, "result_sha256": _hash(folder / "result.json"),
           "calls": Counter(ev["call"] for ev in events),
           "errors": sum("error" in ev for ev in events)}
    rows = []
    for key in config["cases"]:
        leads = result[key]["leads"]
        if len(leads) > 5:
            raise ValueError(f"Too many proposals for {key}")
        for rank, lead in enumerate(leads, 1):
            if not 1 <= len(lead["evidence"]) <= 2:
                raise ValueError(f"Wrong number of citations for {key}")
            proposal = {"case": key, "target": cases[key]["reaction"], "system": lead["system"],
                        "gap": lead["gap"], "sources": []}
            link = {"case": key, "rank": rank, "session": name, "sources": []}
            for evidence in lead["evidence"]:
                record, ref = _resolve(db, evidence["ref"])
                proposal["sources"].append({"conditions": evidence["conditions"],
                                            "match": evidence["match"], "record": record})
                link["sources"].append(ref)
            rows.append((proposal, link))
    return rows, run


def prepare(block: int) -> None:
    """Freeze a masked packet for one matched block, without result rankings or size labels."""
    config, runs, rows = _check_inputs(), {}, []
    cases = _read(PANEL)["cases"]
    for name, run in config["runs"].items():
        if run["block"] == block:
            with _open(run["size"], DATA) as db:
                if db.metadata != config["snapshots"][run["size"]]:
                    raise ValueError("Sample differs from assignment")
                proposals, runs[name] = _collect(db, name, run, cases)
                rows.extend(proposals)
    if {r["size"] for r in runs.values()} != set(SIZES) or len(runs) != 2:
        raise ValueError("Incomplete block")
    Random(20000 + block).shuffle(rows)
    packet, links = {}, {}
    for i, (proposal, link) in enumerate(rows, 1):
        packet[f"B{block}P{i:02}"] = proposal
        links[f"B{block}P{i:02}"] = link
    folder = OUT / "review"
    folder.mkdir(exist_ok=True)
    _freeze(folder / f"map{block}.json", {"links": links, "runs": runs})
    _freeze(folder / f"blind{block}.json", packet)
    print(f"Block {block}: {len(links)} proposals", flush=True)


def _validate(links: dict, review: dict) -> None:
    if set(review) != set(links):
        raise ValueError("Incomplete or unexpected review keys")
    for key, vote in review.items():
        paired = len(links[key]["sources"]) == 2
        if (type(vote["supported"]) is not bool or not vote["reason"].strip()
                or (vote["supported"] and not vote["group"].strip())
                or vote["stage"] not in ("single", "explicit", "unclear")
                or vote["extra"] not in ("none", "useful", "unclear", "redundant")
                or paired == (vote["extra"] == "none")):
            raise ValueError(f"Invalid grade for {key}")


def _grade(items: dict, votes: dict, matches: dict, original: set[str]) -> tuple[dict, dict]:
    """Score only the first source, blocking duplicate IDs, overclaims and ambiguous stages."""
    _validate(items, votes)
    claimed, groups, old_groups, single, detailed = set(), set(), set(), set(), set()
    counts = dict.fromkeys(("proposed", "citations", "valid", "lead_ids", "local", "detail",
                            "joint", "single", "supported", "supported_detail", "extra", "useful",
                            "new_leads", "new_supported", "repeated", "unclear"), 0)
    grades = {}
    for key, link in sorted(items.items(), key=lambda pair: pair[1]["rank"]):
        first, *extra = link["sources"]
        oid = first["id"]
        vote = votes[key]
        levels = matches.get((link["case"], oid), [])
        fresh = first["valid"] and oid not in claimed
        local = fresh and "local" in levels
        stage = vote["stage"] == "explicit" or (vote["stage"] == "single" and first["stages"] == 1)
        supported = local and stage and vote["supported"]
        additional = bool(oid and oid not in original)
        counts["proposed"] += 1
        counts["citations"] += len(link["sources"])
        counts["valid"] += sum(s["valid"] for s in link["sources"])
        counts["lead_ids"] += fresh
        counts["repeated"] += bool(oid and oid in claimed)
        counts["local"] += local
        counts["detail"] += local and "either_detail" in levels
        counts["joint"] += local and "joint" in levels
        counts["single"] += fresh and first["stages"] == 1
        counts["unclear"] += local and not stage
        counts["supported"] += supported
        counts["supported_detail"] += supported and "either_detail" in levels
        counts["extra"] += bool(extra)
        counts["useful"] += bool(extra and extra[0]["valid"] and extra[0]["id"] != oid
                                 and vote["extra"] == "useful")
        counts["new_leads"] += fresh and additional
        counts["new_supported"] += supported and additional
        if supported:
            group = vote["group"]
            groups.add(group)
            if not additional:
                old_groups.add(group)
            if first["stages"] == 1:
                single.add(group)
            if "either_detail" in levels:
                detailed.add(group)
        claimed.add(oid)
        grades[key] = {**link, "review": vote, "levels": levels, "supported": supported,
                       "new": additional, "local": local}
    counts.update(groups=len(groups), single_groups=len(single), detailed_groups=len(detailed),
                  groups_only_new=len(groups - old_groups))
    return counts, grades


def _reference(size: str, config: dict) -> dict:
    path = OUT / size
    report, hits = _read(path / "reference.json"), path / "reference_hits.jsonl"
    if (report["database"] != config["snapshots"][size] or report["hits_sha256"] != _hash(hits)
            or not report["ok"] or report["panel_sha256"] != _hash(PANEL)):
        raise ValueError(f"{size} reference differs from assignment")
    return {(r["case_id"], r["observation_id"]): r["direct"] for r in _records(hits)}


def score() -> dict:
    """Compare hit levels and masked agent judgments, including all empty shortlists."""
    config = _check_inputs()
    with Database() as db:
        original = {r.observation_id for r in db.reactions(source=_LITERATURE)}
    matches = {size: _reference(size, config) for size in SIZES}
    folder = OUT / "review"
    totals = {size: Counter() for size in SIZES}
    cases, grades, sessions, hashes = {}, {}, {}, {}
    for i, block in enumerate(BLOCKS, 1):
        for prefix in ("map", "blind", "votes"):
            filename = f"{prefix}{i}.json"
            hashes[filename] = _hash(folder / filename)
        data, votes = _read(folder / f"map{i}.json"), _read(folder / f"votes{i}.json")
        links = data["links"]
        _validate(links, votes)
        if set(links) != set(_read(folder / f"blind{i}.json")):
            raise ValueError("Inconsistent masked packet")
        for session, run in data["runs"].items():
            if (run["result_sha256"] != _hash(OUT / "sessions" / session / "result.json")
                    or run["cases"] != block or run["size"] != config["runs"][session]["size"]):
                raise ValueError("Changed original submission")
            sessions[session] = run
            size = run["size"]
            for case in block:
                items = {key: r for key, r in links.items() if r["session"] == session and r["case"] == case}
                counts, rows = _grade(items, {k: votes[k] for k in items}, matches[size], original)
                cases.setdefault(case, {})[size] = counts
                grades.update(rows)
                totals[size].update(counts)
    delta = [v["large"]["groups"] - v["small"]["groups"] for v in cases.values()]
    if set(sessions) != set(config["runs"]) or len(cases) != len(_read(PANEL)["cases"]):
        raise ValueError("Missing sessions or targets")
    return {"schema_version": "scale_trials.v1", "totals": totals, "cases": cases, "grades": grades,
            "sessions": sessions, "hashes": hashes, "large_wins": sum(d > 0 for d in delta),
            "ties": delta.count(0), "large_losses": sum(d < 0 for d in delta)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", type=int, choices=range(1, len(BLOCKS) + 1))
    args = parser.parse_args()
    if args.block:
        prepare(args.block)
    else:
        results = score()
        (OUT / "scores.json").write_text(json.dumps(results, indent=2) + "\n", "utf-8")
        print(results["totals"])

