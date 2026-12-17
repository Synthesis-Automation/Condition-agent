"""Audit delivery, graph identity, cost proxies and tool use without rating chemistry."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import re
from statistics import median
from typing import Any

from chem_coworker.scientific_workspace import InvestigationStore
from core_retrosynthesis.chemistry import canonical_smiles, split_reaction_smiles
from .scaffold_review import ARMS


def _steps(text: str) -> list[tuple[str, str]]:
    """Parse only the requested standalone reaction lines, allowing Markdown quoting."""
    rows = []
    for line in text.splitlines():
        if ">>" not in line:
            continue
        fields = split_reaction_smiles(line.strip(" \t`"))
        if not fields or any(re.search(r"\s", s) for s in fields):
            return []
        left, right = map(canonical_smiles, fields)
        if not left or not right:
            return []
        rows.append((left, right))
    return rows


def _patent_ids(text: str) -> set[str]:
    """Compare explicit patent strings across optional zero padding and punctuation."""
    return {f"{cc}{int(number)}{kind}" for cc, number, kind in re.findall(
        r"\b(US|EP|WO|CN|JP|GB)[ -]?(\d{6,12})[ -]?([AB]\d?)\b", text.upper(),
    )}


def _trial(directory: Path, target: str) -> dict[str, Any]:
    outcome = json.loads((directory / "outcome.json").read_text("utf-8"))
    store = InvestigationStore(directory)
    text = outcome["answer"] or ""
    log = directory / "turn" / "runtime.jsonl"
    counts: Counter[str] = Counter()
    unexpected = []
    if log.exists():
        for line in log.read_text("utf-8", errors="replace").splitlines():
            try:
                event = json.loads(line)
            except ValueError:
                counts["incomplete_events"] += 1
                continue
            if event.get("type") != "item.completed":
                continue
            item = event["item"]
            kind = item["type"]
            counts[kind] += 1
            if kind == "command_execution" and "rdkit" in item.get("command", "").lower():
                counts["rdkit_commands"] += int(item.get("exit_code") == 0)
            if kind == "mcp_tool_call" and (
                directory.name == "baseline" or item.get("server") != "scaffold_pilot"
                or item.get("tool") != "find_scaffold_constructions"
            ):
                unexpected.append(item["id"])
    calls = []
    references: set[str] = set()
    for event in store.events():
        if event.kind != "call":
            continue
        call = store.read_artifact(event.artifact_ref)
        data = call.get("result") or {}
        cards = data.get("constructions", [])
        for card in cards:
            references.update(_patent_ids(card.get("citation") or ""))
        calls.append({
            "artifact": event.artifact_ref, "status": call["execution_status"],
            "seconds": call["duration_seconds"], "core": call["arguments"].get("core_smiles"),
            "returned": len(cards), "search": data.get("search_status"),
            "exact_product": any(c["exact_target_component"] for c in cards),
        })
    steps = _steps(text)
    return {
        "status": outcome["status"], "seconds": outcome["seconds"], "usage": outcome.get("usage"),
        "web_events": counts["web_search"], "rdkit_commands": counts["rdkit_commands"],
        "mcp_events": counts["mcp_tool_call"], "unexpected_mcp": unexpected,
        "incomplete_events": counts["incomplete_events"], "calls": calls,
        "patents_also_in_answer": sorted(references & _patent_ids(text)),
        "steps": steps, "ends_at_target": steps[-1][1] == canonical_smiles(target) if steps else None,
    }


def diagnostics(root: Path) -> dict[str, Any]:
    """Keep all assigned trials. Outcome and study files remain unchanged."""
    design = json.loads((root / "design.json").read_text("utf-8"))
    trials = {}
    for case in design["cases"]:
        key = case["case_id"]
        trials[key] = {arm: _trial(root / "trials" / key / arm, case["target_smiles"]) for arm in ARMS}
    summary = {}
    for arm in ARMS:
        rows = [pair[arm] for pair in trials.values()]
        calls = [call for row in rows for call in row["calls"]]
        usage = [row["usage"] for row in rows if row["usage"]]
        summary[arm] = {
            "assigned": len(rows),
            "delivery": dict(Counter(r["status"] for r in rows)),
            "median_seconds_all_attempts": round(median(r["seconds"] for r in rows), 1),
            "ends_at_target": sum(r["ends_at_target"] is True for r in rows),
            "unparsed_or_missing": sum(r["ends_at_target"] is None for r in rows),
            "with_web_events": sum(bool(r["web_events"]) for r in rows),
            "with_rdkit_command": sum(bool(r["rdkit_commands"]) for r in rows),
            "with_mcp_events": sum(bool(r["mcp_events"]) for r in rows),
            "unexpected_mcp_events": sum(len(r["unexpected_mcp"]) for r in rows),
            "tool_calls": dict(Counter(c["status"] for c in calls)),
            "with_constructions": sum(any(c["returned"] for c in r["calls"]) for r in rows),
            "with_exact_target_card": sum(any(c["exact_product"] for c in r["calls"]) for r in rows),
            "with_patent_overlap": sum(bool(r["patents_also_in_answer"]) for r in rows),
            "usage_reported": len(usage),
            "total_reported_tokens": {k: sum(u.get(k, 0) for u in usage) for k in
                                      ("input_tokens", "cached_input_tokens", "output_tokens")},
        }
    comparable = [pair for pair in trials.values() if all(pair[arm]["steps"] for arm in ARMS)]
    return {
        "arms": summary, "both_parseable": len(comparable),
        "identical_forward_steps": sum(p["baseline"]["steps"] == p["assisted"]["steps"] for p in comparable),
        "trials": trials, "limitations": [
            "Graph equality checks only the written structures. Neither transfer nor source accuracy is scored.",
            "A patent identifier in both tool output and answer does not establish causality or inspection.",
            "Event counts do not measure unique searches. Token usage is not a monetary charge.",
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    report = diagnostics(args.root)
    (args.root / "diagnostics.json").write_text(json.dumps(report, indent=2), "utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "trials"}, indent=2))
