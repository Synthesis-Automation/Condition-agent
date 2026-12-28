"""Mask source labels and original ranks for an offline paired agent check."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
from typing import Any

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.chemistry import digest

from .assays import add_assays
from .benchmark import correct_index, paired
from .comparison import eligible
from .panel import save


REPEAT_SIZE = 23


def _arms(position: int) -> dict[str, str]:
    return {name: "evidence" if (position + i) % 2 == 0 else "control"
            for i, name in enumerate(("A", "B"))}


def _choices(case: dict[str, Any]) -> tuple[int, ...]:
    valid = [i for i, c in enumerate(case["candidates"][:5]) if eligible(c)]
    return tuple(sorted(valid, key=lambda i: digest("blind.v1", case["id"], str(i))))


def _context(match: dict[str, Any], evidence: dict[str, dict[str, Any]]) -> str:
    rid = match["reaction_id"]
    analogue = evidence[rid]
    values = [
        f"{v['outcome_type']}={v['value']}" for v in analogue["outcomes"]
        if v.get("value") is not None and v.get("outcome_type") in {
            "reported_yield_pct", "uv_area_yield_pct",
        }
    ]
    outcome = ", ".join(values) or "yield unknown"
    return f"{analogue['precursors']}>>{analogue['product']} ({outcome})"


def packets(
    folder: Path, per_source: int = 12, *, offset: int = 0, output: Path | None = None,
) -> None:
    """Assign each reviewer one arm per target, balanced within each source."""
    if offset < 0 or per_source < 1:
        raise ValueError("Invalid masked review range")
    summary = json.loads((folder / "summary.json").read_bytes())
    hashes = {
        **summary["inputs"],
        "comparison.json": summary["comparison_sha256"],
        "assays.json": summary["assays_sha256"],
    }
    for name in ("cases.json", "comparison.json", "evidence.json", "assays.json"):
        if file_sha256(folder / name) != hashes[name]:
            raise ValueError(f"Changed review source: {name}")
    cases = json.loads((folder / "cases.json").read_bytes())
    details = {r["id"]: r["details"] for r in json.loads((folder / "comparison.json").read_bytes())}
    evidence = json.loads((folder / "evidence.json").read_bytes())
    add_assays(folder, evidence)
    selections: Counter[str] = Counter()
    keys = {}
    packets_by_reviewer: dict[str, dict[str, Any]] = {"A": {}, "B": {}}
    for case in sorted(cases, key=lambda c: digest("review.v1", c["id"])):
        source, rid = case["source"], case["id"]
        if selections[source] >= offset + per_source:
            continue
        indices = _choices(case)
        correct = correct_index(case)
        if len(indices) < 3 or correct not in indices:
            continue
        if selections[source] < offset:
            selections[source] += 1
            continue
        labels = {i: chr(ord("a") + j) for j, i in enumerate(indices)}
        code = f"Q{len(keys) + 1:02d}"
        assignments = _arms(selections[source])
        selections[source] += 1
        options, examples, records = {}, {}, {}
        for i in indices:
            candidate = case["candidates"][i]
            label = labels[i]
            options[label] = candidate["precursors"]
            match = details[rid][i]["full"]
            if match:
                examples[label] = _context(match, evidence)
                records[label] = match["reaction_id"]
        keys[code] = {"id": rid, "source": source, "correct": labels[correct],
                      "assignments": assignments, "evidence": records, "options": list(options)}
        for name, arm in assignments.items():
            entry = {"target": case["target"], "options": options}
            if arm == "evidence":
                entry["analogues"] = examples
            packets_by_reviewer[name][code] = entry
    if not keys:
        raise ValueError("No eligible challenge")
    output = output or folder / "reviewers"
    output.mkdir(exist_ok=True)
    if any(output.glob("answers_*.json")):
        raise ValueError("This review already has responses. Grade the existing packets.")
    save(output / "key.json", keys)
    for name, packet in packets_by_reviewer.items():
        save(output / f"packet_{name}.json", packet)
    save(output / "bindings.json", {
        "summary": file_sha256(folder / "summary.json"),
        "offset": offset, "per_source": per_source,
        "packets": {k: file_sha256(output / k) for k in ("key.json", "packet_A.json", "packet_B.json")},
    })


def grade(folder: Path, *, output: Path | None = None) -> dict[str, Any]:
    """Accept only a complete forced choice for every reviewer and target."""
    output = output or folder / "reviewers"
    bindings = json.loads((output / "bindings.json").read_bytes())
    if (bindings["summary"] != file_sha256(folder / "summary.json")
            or any(file_sha256(output / name) != sha for name, sha in bindings["packets"].items())):
        raise ValueError("Review packet, key or benchmark changed")
    keys = json.loads((output / "key.json").read_bytes())
    responses = {name: json.loads((output / f"answers_{name}.json").read_bytes())
                 for name in ("A", "B")}
    if any(answers.keys() != keys.keys() for answers in responses.values()):
        raise ValueError("Missing or unexpected review answers")
    rows = []
    for code, key in keys.items():
        picks = {arm: responses[name][code] for name, arm in key["assignments"].items()}
        if any(choice not in key["options"] for choice in picks.values()):
            raise ValueError(f"Unknown option for {code}")
        ranks = {arm: 1 if choice == key["correct"] else None for arm, choice in picks.items()}
        rows.append(dict(code=code, picks=picks, source=key["source"], ranks=ranks))
    summary = {
        "n": len(rows),
        "correct": {arm: sum(r["ranks"][arm] == 1 for r in rows) for arm in ("control", "evidence")},
        "paired": paired(rows, "control", "evidence"),
        "rows": rows,
    }
    save(output / "scores.json", summary)
    return summary


def repeats(folder: Path) -> None:
    """Partition the remaining eligible targets into new masked packets."""
    for i in range(3):
        packets(folder, REPEAT_SIZE, offset=12 + i * REPEAT_SIZE, output=folder / f"repeat_{i+1}")


def grade_repeats(folder: Path) -> dict[str, Any]:
    """Check all paired blocks for duplicate exposure before aggregating scores."""
    runs = ("reviewers", "repeat_1", "repeat_2", "repeat_3")
    seen = set()
    rows = []
    for run in runs:
        output = folder / run
        summary = grade(folder, output=output)
        key = json.loads((output / "key.json").read_bytes())
        for r in summary["rows"]:
            rid = key[r["code"]]["id"]
            if rid in seen:
                raise ValueError(f"Duplicated review of {rid}")
            seen.add(rid)
            rows.append(dict(r, block=run, id=rid))

    def counts(group: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "n": len(group),
            "control": sum(r["ranks"]["control"] == 1 for r in group),
            "evidence": sum(r["ranks"]["evidence"] == 1 for r in group),
            "changed": sum(r["picks"]["control"] != r["picks"]["evidence"] for r in group),
            **paired(group, "control", "evidence"),
        }

    report = {
        "all": counts(rows),
        "followup": counts([r for r in rows if r["block"] != "reviewers"]),
        "by_block": {name: counts([r for r in rows if r["block"] == name]) for name in runs},
        "by_source": {s: counts([r for r in rows if r["source"] == s])
                      for s in sorted({r["source"] for r in rows})},
    }
    save(folder / "agent_summary.json", report)
    return report
