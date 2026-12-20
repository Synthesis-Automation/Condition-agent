"""Replay archived evidence availability without making new chemistry judgments.

Counts are sums of distinct IDs or reviewed groups within each attempt. The
two retention arms share a start, so the pooled total counts that start twice.
The union measures evidence available for review, not a selected shortlist.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Iterator
import json
from pathlib import Path

from .. import Database
from ..graphs import DATA
from .paired import _hash, _read


def _sources(records: dict, tags: list[str]) -> list[dict]:
    return [s for tag in tags for s in records[tag]["sources"]]


def retention_attempts(
    scores: dict,
) -> Iterator[tuple[str, str, list[dict], list[dict]]]:
    """Yield target, arm, original citations and proposed citations in slot order."""
    for key, case in scores["cases"].items():
        row = case["controlled"]
        for arm in ("ordinary", "targeted"):
            yield (
                key,
                arm,
                _sources(scores["records"], row["initial"]["slots"]),
                _sources(scores["records"], row[arm]["edits"]),
            )


def _retention(scores: dict) -> dict:
    counts = {arm: Counter() for arm in ("ordinary", "targeted", "total")}
    for key, arm, original, edits in retention_attempts(scores):
        row = scores["cases"][key]["controlled"]
        initial = row["initial"]
        submitted, held = row[arm]["submitted"], row[arm]["retained"]
        before = {s["id"] for s in original}
        after = {s["id"] for s in _sources(scores["records"], submitted["slots"])}
        available = before | {s["id"] for s in edits}
        if available != before | after:
            raise ValueError("Submitted citations disagree with the proposed edits")
        # The frozen grades include the local partner and stage checks. A
        # citation alone does not establish a supported condition system.
        start, end = set(initial["groups"]), set(submitted["groups"])
        change = dict(
            attempts=1,
            sources_start=len(before),
            sources_submitted=len(after),
            sources_union=len(available),
            groups_start=len(start),
            groups_submitted=len(end),
            groups_with_holds=len(set(held["groups"])),
            groups_union=len(start | end),
            groups_gained=len(end - start),
            groups_lost=len(start - end),
            attempts_with_loss=int(bool(start - end)),
        )
        counts[arm].update(change)
        counts["total"].update(change)
    return counts


def _complement(scores: dict, reader: str) -> dict:
    results = {}
    for arm in ("one", "optional"):
        links = [
            link
            for link in scores["links"]
            if scores["runs"][link["session"]]["arm"] == arm
        ]
        # The one-citation arm is an independent selection. Evaluate additional
        # evidence against the same proposal's first source within each arm.
        grades = [
            (link["case"], scores[reader]["grades"][link["alias"]]) for link in links
        ]
        first = {(case, g["group"]) for case, g in grades if g["first_supported"]}
        either = {(case, g["group"]) for case, g in grades if g["either_supported"]}
        gains = [(case, g) for case, g in grades if g["gain"]]
        results[arm] = dict(
            proposals=len(links),
            sources_first=len(
                {(link["case"], link["sources"][0]["id"]) for link in links}
            ),
            sources_union=len(
                {(link["case"], s["id"]) for link in links for s in link["sources"]}
            ),
            pairs=sum(g["pair"] for _, g in grades),
            credited_pairs=len(gains),
            credited_on_supported=sum(g["first_supported"] for _, g in gains),
            credited_on_partial=sum(not g["first_supported"] for _, g in gains),
            credited_groups=len({(case, g["group"]) for case, g in gains}),
            groups_first=len(first),
            groups_either=len(either),
            groups_gained=len(either - first),
            groups_lost=len(first - either),
        )
    return results


def _verify(db: Database, metadata: dict, records: Iterable[dict]) -> set[str]:
    """Check all citations against their original snapshot, including short refs."""
    if db.metadata != metadata:
        raise ValueError("Database does not match the archived sample")
    seen = set()
    for record in records:
        for source in record["sources"]:
            row = db.get(source["id"])
            if row.observation_id != source["id"] or (
                "ref" in source and source["ref"] != row.ref
            ):
                raise ValueError("Archived citation does not match its original ID")
            seen.add(row.observation_id)
    return seen


def replay(data: Path = DATA) -> dict:
    """Verify both frozen studies read-only and report each study separately."""
    retention, complement = data / "retention", data / "complement"
    report: dict = {"schema_version": "archived_accumulation.v1"}
    for study, folder, index in (
        ("retention", retention, data / "scale/precedents.sqlite"),
        ("complement", complement, data / "precedents.sqlite"),
    ):
        lock = folder / "lock.json"
        metadata = _read(lock)["database"]
        scores = _read(folder / "scores.json")
        with Database(index) as db:
            if study == "retention":
                other = _read(folder / "second_scores.json")
                if scores["lock"] != _hash(lock) or other["lock"] != _hash(lock):
                    raise ValueError("Retention lock changed")
                ids = _verify(db, metadata, scores["records"].values())
                if ids != _verify(db, metadata, other["records"].values()):
                    raise ValueError("Readers evaluated different citations")
                primary, second = _retention(scores), _retention(other)
            else:
                if scores["hashes"]["lock.json"] != _hash(lock):
                    raise ValueError("Complement lock changed")
                ids = _verify(db, metadata, scores["links"])
                primary, second = (
                    _complement(scores, r) for r in ("primary", "second")
                )
        report[study] = dict(
            sample=metadata["sample_sha256"][:12],
            verified_unique_ids=len(ids),
            primary=primary,
            secondary_agrees=second == primary,
        )
        if second != primary:
            report[study]["secondary"] = second
    return report


if __name__ == "__main__":
    print(json.dumps(replay(), separators=(",", ":")))
