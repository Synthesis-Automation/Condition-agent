"""Freeze and score evidence retention before and after masked reading of original records."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from random import Random

from .. import Database
from .paired import _hash, _read, _records
from .refine_trials import _evaluate, _proposal, _submission
from .retention import BLOCKS, OUT, PANEL, revise
from .scale import OUT as SCALE
from .scale_trials import _freeze, _validate

KINDS = ("initial", "ordinary", "targeted")
POLICIES = ("submitted", "retained")
SITES = ("broad", "controlled")
REVIEW = OUT / "review"


def _inputs() -> dict:
    lock = _read(OUT / "lock.json")
    for path, digest in lock["hashes"].items():
        if _hash(OUT.parents[1] / path) != digest:
            raise ValueError(f"Trial input changed: {path}")
    assigned = []
    for run in lock["runs"].values():
        block = run["block"]
        if run["cases"] != BLOCKS[block - 1]:
            raise ValueError("Block mismatch")
        assigned.append((block, run["kind"]))
    if sorted(assigned) != sorted(
        (i, k) for i in range(1, len(BLOCKS) + 1) for k in KINDS
    ):
        raise ValueError("Incomplete assignments")
    return lock


def _plans(block: list[str], links: dict) -> dict:
    """Assign the same proposed edits to both policies without access to review or graph grades."""
    stages = {k: v["sources"][0]["stages"] for k, v in links.items()}
    plans = {}
    for key in block:
        ordered = sorted(
            (
                (v["rank"], k)
                for k, v in links.items()
                if v["case"] == key and v["session"] == "initial"
            )
        )
        start = [k for rank, k in ordered]
        if [rank for rank, _ in ordered] != list(range(1, len(start) + 1)) or len(
            start
        ) > 5:
            raise ValueError("Invalid initial slots")
        by = {"initial": start}
        for kind in KINDS[1:]:
            changes = sorted(
                (v["rank"], k)
                for k, v in links.items()
                if v["case"] == key and v["session"] == kind
            )
            trial = revise(start, changes, stages)
            by[kind] = dict(
                edits=[k for _, k in changes],
                submitted=list(trial.submitted),
                retained=list(trial.retained),
                pending=[k for _, k in trial.pending],
            )
        plans[key] = by
    return plans


def prepare(index: int) -> None:
    """Verify both copies of the original shortlist and preserve citations for every pending edit."""
    cfg = _inputs()
    cases, block = _read(PANEL)["cases"], BLOCKS[index - 1]
    names = {r["kind"]: n for n, r in cfg["runs"].items() if r["block"] == index}
    initial = OUT / "sessions" / names["initial"]
    seed = _read(OUT / f"start{index}.json")
    if seed["source"] != initial.name or any(
        _hash(initial / f) != d for f, d in seed["hashes"].items()
    ):
        raise ValueError("The initial submission has changed")
    result = _read(initial / "result.json")
    events = _records(initial / "events.jsonl")
    if set(result) != set(block) or not events:
        raise ValueError("Missing questions or logs")
    rows = []
    runs = {
        initial.name: dict(
            cfg["runs"][initial.name],
            hashes=seed["hashes"],
            calls=Counter(e["call"] for e in events),
            errors=sum("error" in e for e in events),
        )
    }
    with Database(SCALE / "precedents.sqlite") as db:
        if db.metadata != cfg["database"]:
            raise ValueError("Sample mismatch")
        for key in block:
            for rank, item in enumerate(result[key]["leads"], 1):
                rows.append(
                    _proposal(
                        db, key, cases[key]["reaction"], "initial", rank, item, set()
                    )
                )
        for kind in KINDS[1:]:
            name = names[kind]
            folder = OUT / "sessions" / name
            if _read(folder / "start.json") != result:
                raise ValueError("Unequal starting lists")
            run, changes = _submission(db, folder, cfg["runs"][name], cases)
            run["hashes"]["start.json"] = _hash(folder / "start.json")
            runs[name] = run
            for claim, link in changes:
                rows.append((claim, dict(link, session=kind)))
    Random(24700 + index).shuffle(rows)
    links, packet = {}, {}
    for i, (claim, link) in enumerate(rows, 1):
        key = f"B{index}P{i:02}"
        links[key], packet[key] = link, claim
    plans = _plans(block, links)
    REVIEW.mkdir(exist_ok=True)
    _freeze(REVIEW / f"map{index}.json", dict(links=links, runs=runs, plans=plans))
    _freeze(REVIEW / f"blind{index}.json", packet)
    print(
        "Packet",
        index,
        len(links),
        "claims",
        sum(len(b[k]["pending"]) for b in plans.values() for k in KINDS[1:]),
        "held",
    )


def _assess(plan: dict, links: dict, votes: dict, matches: dict) -> dict:
    """Keep record attribution independent of the policy, recomputing distinct groups by slot."""
    original = {links[k]["sources"][0]["id"] for k in plan["initial"]}

    def grade(slots: list[str]) -> dict:
        return _evaluate(slots, links, votes, matches, original)

    by = {"initial": grade(plan["initial"])}
    for kind in KINDS[1:]:
        before, after = (grade(plan[kind][p]) for p in POLICIES)
        a, b = set(before["groups"]), set(after["groups"])
        by[kind] = dict(
            submitted=before,
            retained=after,
            pending=plan[kind]["pending"],
            edits=plan[kind]["edits"],
            preserved=sorted(b - a),
            foregone=sorted(a - b),
            delta=len(b) - len(a),
            detail_delta=len(after["details"]) - len(before["details"]),
        )
    return by


def score(*, secondary: bool = False) -> dict:
    """Score only the assigned, frozen arms; show the original motif results alongside the control."""
    cfg = _inputs()
    reference = _read(OUT / "reference.json")
    if (
        reference["panel"] != _hash(PANEL)
        or reference["database"] != cfg["database"]
        or reference["hits"] != _hash(OUT / "hits.jsonl")
        or not reference["parity"]
    ):
        raise ValueError("Unverified structural evidence")
    hits = _records(OUT / "hits.jsonl")
    matches = {site: {(r["case"], r["id"]): r[site] for r in hits} for site in SITES}
    reader = "second" if secondary else "votes"
    cases, runs, records, hashes = {}, {}, {}, {}
    for index, block in enumerate(BLOCKS, 1):
        paths = [
            REVIEW / f"{suffix}{index}.json" for suffix in ("map", "blind", reader)
        ]
        hashes.update({f.name: _hash(f) for f in paths})
        data, blind, votes = map(_read, paths)
        links = data["links"]
        _validate(links, votes)
        if set(links) != set(blind) or _plans(block, links) != data["plans"]:
            raise ValueError("Proposal or plan mismatch")
        for name, run in data["runs"].items():
            if name in runs or any(v != run[k] for k, v in cfg["runs"][name].items()):
                raise ValueError("Session assignment changed")
            for f, digest in run["hashes"].items():
                if _hash(OUT / "sessions" / name / f) != digest:
                    raise ValueError("Session payload changed")
            runs[name] = run
        for key, plan in data["plans"].items():
            cases[key] = {
                site: _assess(plan, links, votes, matches[site]) for site in SITES
            }
        for k, link in links.items():
            ref = (link["case"], link["sources"][0]["id"])
            records[k] = dict(
                link,
                review=votes[k],
                levels={site: matches[site].get(ref, []) for site in SITES},
            )
    if set(runs) != set(cfg["runs"]) or set(cases) != set(reference["cases"]):
        raise ValueError("Missing trial results")
    return dict(
        schema_version="retention_scores.v1",
        reader=reader,
        records=records,
        cases=cases,
        sessions=runs,
        hashes=hashes,
        reference=_hash(OUT / "reference.json"),
        lock=_hash(OUT / "lock.json"),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", type=int, choices=range(1, len(BLOCKS) + 1))
    args = parser.parse_args()
    if args.block:
        prepare(args.block)
    else:
        for second, name in ((False, "scores"), (True, "second_scores")):
            data = score(secondary=second)
            (OUT / f"{name}.json").write_text(
                json.dumps(data, indent=2) + "\n", "utf-8"
            )
            print(name, len(data["records"]), "claims")
