"""Audit proposed route graphs, starting-material limits and variation across three runs."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import re
from statistics import median
from typing import Any

from rdkit import Chem

from chem_coworker.scientific_workspace import InvestigationStore
from core_retrosynthesis.chemistry import canonical_smiles, split_reaction_smiles
from reactive_taxonomy.chemistry.molecule_components import canonical_molecule_components

from .route_agent_comparison import ARMS, MAX_ATOMS, MAX_RINGS, MAX_STEPS
from .scaffold_diagnostics import _patent_ids

_HEADER = re.compile(r"(?im)^[ \t]*#{1,4}\s*Route[ \t]+([1-9]\d*)\b[^\n]*")


def _leaf_issues(smiles: str) -> list[str]:
    mol = Chem.MolFromSmiles(smiles)
    violations = []
    if mol.GetNumHeavyAtoms() > MAX_ATOMS:
        violations.append("heavy_atom_limit")
    if mol.GetRingInfo().NumRings() > MAX_RINGS:
        violations.append("ring_limit")
    return violations


def _check(number: int, text: str, target: str) -> dict[str, Any]:
    """Check only the written material flow. Never infer missing intermediates or bonds."""
    steps = []
    issues = []
    for line in text.splitlines():
        if ">>" not in line:
            continue
        token = line.split("|", 1)[0].strip(" \t\x60")
        parts = split_reaction_smiles(token)
        if not parts or re.search(r"\s", token):
            issues.append("invalid_step_line")
            continue
        inputs = canonical_molecule_components(parts[0])
        product = canonical_smiles(parts[1])
        if not inputs or not product or "." in product:
            issues.append("invalid_structure")
            continue
        steps.append((inputs, product))
    if not steps:
        issues.append("missing_steps")
    if len(steps) > MAX_STEPS:
        issues.append("too_many_steps")
    products = [item[1] for item in steps]
    if len(set(products)) != len(products):
        issues.append("duplicate_producer")
    if not products or products[-1] != target:
        issues.append("target_mismatch")
    # Traverse backwards so each intermediate must be consumed by a later,
    # reachable reaction, including both branches of a convergent synthesis.
    required = {target}
    for inputs, product in reversed(steps):
        if product not in required:
            issues.append("unconnected_step")
        else:
            required.remove(product)
            required.update(inputs)
    if required.intersection(products):
        issues.append("cyclic_or_out_of_order")
    leaves = sorted({s for inputs, _ in steps for s in inputs} - set(products))
    blocked = {s: reasons for s in leaves if (reasons := _leaf_issues(s))}
    if blocked:
        issues.append("sourcing_limit")
    normalized = sorted(".".join(inputs) + ">>" + p for inputs, p in steps)
    return {
        "rank": number, "step_count": len(steps), "issues": sorted(set(issues)),
        "written_graph_pass": not issues, "noncompliant_leaves": blocked,
        "leaves": leaves, "normalized_steps": normalized,
        "last_reactants": list(steps[-1][0]) if steps else [],
        "intermediates": sorted(set(products) - {target}),
    }


def check_answer(answer: str, target_smiles: str) -> list[dict[str, Any]]:
    """Preserve each submitted route and its rank, including invalid proposals."""
    target = canonical_smiles(target_smiles)
    if not target:
        raise ValueError("Invalid benchmark target")
    matches = list(_HEADER.finditer(answer))
    routes = []
    for i, match in enumerate(matches):
        end = matches[i + 1].start() if i + 1 < len(matches) else len(answer)
        row = _check(int(match[1]), answer[match.end():end], target)
        if row["rank"] != i + 1 or i >= 3:
            row["issues"].append("invalid_rank")
            row["written_graph_pass"] = False
        routes.append(row)
    return routes


def _observations(trial: Path) -> dict[str, Any]:
    counts: Counter[str] = Counter()
    log = trial / "turn" / "runtime.jsonl"
    if log.exists():
        for line in log.read_text("utf-8", errors="replace").splitlines():
            try:
                entry = json.loads(line)
            except ValueError:
                counts["incomplete_events"] += 1
                continue
            if entry.get("type") != "item.completed":
                continue
            item = entry["item"]
            kind = item["type"]
            counts[kind] += 1
            if kind == "command_execution" and item.get("exit_code") == 0:
                counts["rdkit_commands"] += int("rdkit" in item.get("command", "").lower())
            if kind == "mcp_tool_call" and (
                trial.name != "assisted" or item.get("server") != "route_pilot"
                or item.get("tool") != "find_similar_routes"
            ):
                counts["unexpected_mcp"] += 1
    return dict(counts)


def _trial(trial: Path, target: str) -> dict[str, Any]:
    record = json.loads((trial / "outcome.json").read_text("utf-8"))
    store = InvestigationStore(trial)
    text = record["answer"] if record["status"] == "delivered" else ""
    calls = []
    for event in store.events():
        if event.kind != "call":
            continue
        call = store.read_artifact(event.artifact_ref)
        result = call.get("result") or {}
        cards = result.get("routes", [])
        citations = [r["citation"] for r in cards if r.get("citation")]
        calls.append({
            "artifact": event.artifact_ref, "status": call["execution_status"],
            "seconds": call["duration_seconds"], "query": call["arguments"]["target_smiles"],
            "returned": len(cards), "similarities": [r["similarity"] for r in cards],
            "lengths": [r["reaction_count"] for r in cards],
            "excluded_exact": result.get("excluded_exact_count"),
            "weak": sum(r["weak_similarity"] for r in cards),
            "source_ids": citations,
            "patents_also_in_answer": sorted(_patent_ids(" ".join(citations)) & _patent_ids(text)),
        })
    return {
        "status": record["status"], "seconds": record["seconds"], "usage": record.get("usage"),
        "thread_id": record.get("thread_id"), "observations": _observations(trial), "calls": calls,
        "routes": check_answer(text, target) if text else [],
    }


def _preferred(row: dict) -> dict | None:
    first = row["routes"][0] if row["routes"] else None
    return first if first and first["written_graph_pass"] else None


def _summary(rows: list[dict]) -> dict:
    routes = [r for row in rows for r in row["routes"]]
    usage = [row["usage"] for row in rows if row["usage"]]
    calls = [c for row in rows for c in row["calls"]]
    return {
        "assigned": len(rows), "delivery": dict(Counter(r["status"] for r in rows)),
        "median_seconds_all_attempts": round(median(r["seconds"] for r in rows), 1),
        "route_count": len(routes), "graph_pass_routes": sum(r["written_graph_pass"] for r in routes),
        "preferred_graph_pass": sum(_preferred(r) is not None for r in rows),
        "multiple_passing_graphs": sum(
            len({tuple(r["normalized_steps"]) for r in row["routes"] if r["written_graph_pass"]}) > 1
            for row in rows
        ),
        "issues_by_route": dict(Counter(i for r in routes for i in r["issues"])),
        "with_web_events": sum(bool(r["observations"].get("web_search")) for r in rows),
        "with_rdkit_commands": sum(bool(r["observations"].get("rdkit_commands")) for r in rows),
        "unexpected_mcp": sum(r["observations"].get("unexpected_mcp", 0) for r in rows),
        "tool_invoked": sum(bool(r["observations"].get("mcp_tool_call")) for r in rows),
        "tool_status": dict(Counter(c["status"] for c in calls)),
        "with_routes_returned": sum(any(c["returned"] for c in row["calls"]) for row in rows),
        "with_patent_overlap": sum(any(c["patents_also_in_answer"] for c in row["calls"]) for row in rows),
        "reported_usage_count": len(usage),
        "reported_tokens": {k: sum(u.get(k, 0) for u in usage) for k in
                            ("input_tokens", "cached_input_tokens", "output_tokens")},
    }


def diagnostics(root: Path) -> dict[str, Any]:
    """Compare exact step sets and last-step inputs without calling them strategies."""
    design = json.loads((root / "design.json").read_text("utf-8"))
    trials = {
        c["case_id"]: {arm: _trial(root / "trials" / c["case_id"] / arm, c["target_smiles"]) for arm in ARMS}
        for c in design["cases"]
    }
    comparisons = {}
    for a, b in (("baseline", "repeat"), ("baseline", "assisted"), ("repeat", "assisted")):
        pairs = [(_preferred(row[a]), _preferred(row[b])) for row in trials.values()]
        valid = [(x, y) for x, y in pairs if x and y]
        comparisons[a + "_vs_" + b] = {
            "comparable_preferred": len(valid),
            "identical_step_sets": sum(x["normalized_steps"] == y["normalized_steps"] for x, y in valid),
            "same_last_reactants": sum(x["last_reactants"] == y["last_reactants"] for x, y in valid),
            "shared_intermediate": sum(bool(set(x["intermediates"]) & set(y["intermediates"])) for x, y in valid),
        }
    return {
        "arms": {a: _summary([row[a] for row in trials.values()]) for a in ARMS},
        "comparisons": comparisons, "trials": trials,
        "limitations": [
            "The written graph check only tests parsing, endpoint, dependency order, connectivity and leaf size.",
            "No atom balance, actual sourcing, individual transformation or strategy acceptance is inferred.",
            "The same disconnection may use different precursors. Patent overlap cannot establish causal influence.",
            "Missed deadlines remain assigned. Graph comparisons require two passing preferred graphs.",
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    report = diagnostics(args.root)
    (args.root / "diagnostics.json").write_text(json.dumps(report, indent=2), "utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "trials"}, indent=2))
