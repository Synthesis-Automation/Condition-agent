"""Matched follow-up trials on the frozen literature pilot. No production ranking."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
from random import Random

from reactive_taxonomy.reaction_graph import build_reaction_graph

from .. import Database
from ..sites import _SiteQuery
from .paired import _hash, _read, _records
from .scale import OUT as SCALE, PANEL
from .scale_trials import _freeze, _grade, _reference, _resolve, _validate
from .site_check import DATA

OUT = DATA / "refine"
ARMS = ("ordinary", "targeted")
REPEATS = (1, 2)


def _assignments() -> dict:
    lock = _read(OUT / "lock.json")
    for path, digest in lock["hashes"].items():
        if _hash(DATA.parent / path) != digest:
            raise ValueError(f"Trial input changed: {path}")
    if lock["database"] != _read(SCALE / "lock.json")["snapshots"]["large"]:
        raise ValueError("Database assignment changed")
    cases = [key for block in lock["blocks"] for key in block]
    if len(cases) != len(set(cases)) or len(cases) != 12:
        raise ValueError("Expected 12 distinct targets")
    assigned = []
    for run in lock["runs"].values():
        block = run["block"]
        if run["cases"] != lock["blocks"][block - 1]:
            raise ValueError("Incorrect block assignment")
        assigned.append((block, run["arm"], run["repeat"]))
    if sorted(assigned) != [
        (b, a, r) for b in range(1, 5) for a in ARMS for r in REPEATS
    ]:
        raise ValueError("Incomplete or duplicated assignment")
    return lock


def _slots(base: list[str], edits: list[tuple[int, str]]) -> list[str]:
    """Apply edits simultaneously by original rank, allowing contiguous additions only."""
    slots = dict(enumerate(base, 1))
    ranks = [slot for slot, _ in edits]
    if (
        len(edits) > 2
        or len(set(ranks)) != len(ranks)
        or any(type(i) is not int for i in ranks)
    ):
        raise ValueError("Use up to two different integer slots")
    slots.update(edits)
    if len(slots) > 5 or sorted(slots) != list(range(1, len(slots) + 1)):
        raise ValueError("Expected consecutive slots from 1 to at most 5")
    return [slots[i] for i in sorted(slots)]


def _query(smarts: str, events: list[dict], target: str) -> dict:
    """Distinguish a reported query, an executed call and a query covering the target itself."""
    calls = [e for e in events if e["call"] == "at_site" and "positions" in e]
    reported = [
        e
        for e in calls
        if (e["args"][0] if e["args"] else e["kwargs"]["smarts"]) == smarts
    ]
    if any(len(e["positions"]) != e["count"] for e in reported):
        raise ValueError("Missing query positions")
    covers = False
    if reported:
        covers = _SiteQuery.parse(smarts).matches(build_reaction_graph(target))
    return dict(
        smarts=smarts,
        executed=bool(reported),
        covers=covers,
        rows=sorted({n for event in reported for n in event["positions"]}),
    )


def _proposal(
    db: Database,
    case: str,
    target: str,
    name: str,
    slot: int,
    item: dict,
    hit_rows: set[int],
) -> tuple[dict, dict]:
    """Show the same fields for starting and revised slots, hiding assignment and ranks."""
    evidence, link = _resolve(db, item["ref"])
    if not link["valid"]:
        raise ValueError(f"Unresolved citation in {case} {name} slot {slot}")
    observation = db.get(link["id"])
    fields = observation.raw["raw_fields"]
    evidence["original_columns"] = {
        k: fields[k]
        for k in ("reagent_cas", "solvent_cas", "catalyst_cas")
        if fields.get(k)
    }
    claim = {
        "case": case,
        "target": target,
        "system": item["system"],
        "gap": item["gap"],
        "sources": [
            {
                "conditions": item["conditions"],
                "match": item["match"],
                "record": evidence,
            }
        ],
    }
    if not all(
        isinstance(item[k], str) and item[k].strip()
        for k in ("system", "conditions", "match", "gap")
    ):
        raise ValueError("Incomplete claim")
    private = dict(
        case=case,
        session=name,
        rank=slot,
        sources=[link],
        from_query=observation._n in hit_rows,
    )
    return claim, private


def _submission(
    db: Database, folder: Path, assignment: dict, cases: dict
) -> tuple[dict, list]:
    result = _read(folder / "result.json")
    events = _records(folder / "events.jsonl")
    if set(result) != set(assignment["cases"]) or not events:
        raise ValueError(f"Incomplete trial in {folder.name}")
    queries, rows = {}, []
    initial = _read(folder / "start.json")
    for key in assignment["cases"]:
        item = result[key]
        target = cases[key]["reaction"]
        query = _query(item["query"], events, target)
        selected = set(query.pop("rows"))
        queries[key] = dict(query, returned=len(selected))
        _slots(
            ["base"] * len(initial[key]["leads"]),
            [(x["slot"], "new") for x in item["edits"]],
        )
        for edit in item["edits"]:
            rows.append(
                _proposal(db, key, target, folder.name, edit["slot"], edit, selected)
            )
    return {
        **assignment,
        "calls": Counter(ev["call"] for ev in events),
        "errors": sum("error" in ev for ev in events),
        "queries": queries,
        "hashes": {f: _hash(folder / f) for f in ("events.jsonl", "result.json")},
    }, rows


def prepare(block: int) -> None:
    """Freeze a masked packet with each starting proposal included exactly once."""
    lock = _assignments()
    cases, start = _read(PANEL)["cases"], _read(OUT / f"start{block}.json")
    runs, rows = {}, []
    with Database(SCALE / "precedents.sqlite") as db:
        if db.metadata != lock["database"]:
            raise ValueError("Mismatch with frozen literature sample")
        for key in lock["blocks"][block - 1]:
            for slot, lead in enumerate(start[key]["leads"], 1):
                item = {
                    "system": lead["system"],
                    "gap": lead["gap"],
                    **lead["evidence"][0],
                }
                rows.append(
                    _proposal(
                        db, key, cases[key]["reaction"], "base", slot, item, set()
                    )
                )
        for name, run in lock["runs"].items():
            if run["block"] == block:
                directory = OUT / "sessions" / name
                if _read(directory / "start.json") != start:
                    raise ValueError("Unequal starting lists")
                runs[name], submissions = _submission(db, directory, run, cases)
                rows.extend(submissions)
    Random(20030 + block).shuffle(rows)
    folder = OUT / "review"
    folder.mkdir(exist_ok=True)
    links, packet = {}, {}
    for i, (proposal, link) in enumerate(rows, 1):
        alias = f"B{block}P{i:02}"
        links[alias], packet[alias] = link, proposal
    _freeze(folder / f"map{block}.json", {"links": links, "runs": runs})
    _freeze(folder / f"blind{block}.json", packet)
    print("Packet", block, len(packet), flush=True)


def _evaluate(
    keys: list[str], links: dict, votes: dict, matches: dict, starting_ids: set[str]
) -> dict:
    """Recompute all filters and duplicates after edits, including displaced evidence."""
    items = {k: links[k] for k in keys}
    if len(items) != len(keys) or [items[k]["rank"] for k in keys] != list(
        range(1, len(keys) + 1)
    ):
        raise ValueError("Duplicate or misordered slot")
    counts, grades = _grade(items, {k: votes[k] for k in keys}, matches, starting_ids)
    kept = [v for v in grades.values() if v["supported"]]
    groups = sorted({v["review"]["group"] for v in kept})
    details = sorted(
        {v["review"]["group"] for v in kept if "either_detail" in v["levels"]}
    )
    joint = sorted({v["review"]["group"] for v in kept if "joint" in v["levels"]})
    return dict(
        counts=counts,
        groups=groups,
        details=details,
        joint=joint,
        slots=keys,
        supported=[k for k in keys if grades[k]["supported"]],
    )


def _change(base: dict, final: dict) -> dict:
    old, new = set(base["groups"]), set(final["groups"])
    gained, lost = new - old, old - new
    upgraded = (old & new & set(final["details"])) - set(base["details"])
    return dict(
        gained=sorted(gained),
        lost=sorted(lost),
        upgraded=sorted(upgraded),
        delta=len(new) - len(old),
        detail_delta=len(final["details"]) - len(base["details"]),
    )


def _case(key: str, links: dict, votes: dict, runs: dict, matches: dict) -> dict:
    relevant = {k: v for k, v in links.items() if v["case"] == key}
    first = sorted(
        (k for k, v in relevant.items() if v["session"] == "base"),
        key=lambda k: relevant[k]["rank"],
    )
    original = {relevant[k]["sources"][0]["id"] for k in first}
    base = _evaluate(first, relevant, votes, matches, original)
    attempts = {}
    for name in runs:
        changes = [(v["rank"], k) for k, v in relevant.items() if v["session"] == name]
        slots = _slots(first, changes)
        final = _evaluate(slots, relevant, votes, matches, original)
        attempts[name] = dict(
            final, edited=[k for _, k in sorted(changes)], **_change(base, final)
        )
    return dict(base=base, attempts=attempts)


def score(*, secondary: bool = False) -> dict:
    """Join all masked decisions to the original graph checks and final slot assignments."""
    lock = _assignments()
    matches = _reference("large", _read(SCALE / "lock.json"))
    folder = OUT / "review"
    cases, sessions, hashes, decisions = {}, {}, {}, {}
    for i, block in enumerate(lock["blocks"], 1):
        paths = {kind: folder / f"{kind}{i}.json" for kind in ("map", "blind", "votes")}
        if secondary:
            paths["votes"] = folder / f"second{i}.json"
        hashes.update({f.name: _hash(f) for f in paths.values()})
        data, votes, packet = (_read(paths[kind]) for kind in ("map", "votes", "blind"))
        links, runs = data["links"], data["runs"]
        _validate(links, votes)
        if set(links) != set(packet):
            raise ValueError("Review packet mismatch")
        if set(runs) != {name for name, r in lock["runs"].items() if r["block"] == i}:
            raise ValueError("Missing session")
        for name, run in runs.items():
            if any(run[k] != v for k, v in lock["runs"][name].items()):
                raise ValueError("Assignment changed")
            for file, digest in run["hashes"].items():
                if _hash(OUT / "sessions" / name / file) != digest:
                    raise ValueError("Session changed")
        sessions.update(runs)
        for key in block:
            cases[key] = _case(key, links, votes, runs, matches)
        for k, link in links.items():
            levels = matches.get((link["case"], link["sources"][0]["id"]), [])
            decisions[k] = dict(link, review=votes[k], levels=levels)
    return dict(
        schema_version="refine_trials.v1",
        cases=cases,
        sessions=sessions,
        decisions=decisions,
        hashes=hashes,
        lock_sha256=_hash(OUT / "lock.json"),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", type=int, choices=range(1, 5))
    args = parser.parse_args()
    if args.block:
        prepare(args.block)
    else:
        results = score()
        (OUT / "scores.json").write_text(json.dumps(results, indent=2) + "\n", "utf-8")
        print(len(results["cases"]), "cases", len(results["decisions"]), "claims")
