"""Paired recovery, evidence depth and workload on two separate development panels."""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
from statistics import mean
from typing import Any

from condition_recommender.corpus_io import file_sha256

from .benchmark import check_split, correct_index, paired
from .candidates import SearchLimits, check_freeze
from .panel import save
from .scope_rank import RULE
from .scope_review import workload
from .scope_search import LIB, read

CONTROL = "baseline.original"
PRIMARY = "compact.positions"


def measure(row: dict[str, Any], order: list[int], correct: int | None) -> dict[str, Any]:
    """Evaluate one proposed order. Aggregate workload only over actual visible rows."""
    if sorted(order) != list(range(len(row["candidates"]))):
        raise ValueError("Invalid permutation")
    rank = order.index(correct) + 1 if correct is not None else None
    depth = Counter()
    sites = set()
    for i in order[:5]:
        detail = row["details"][i]
        depth[detail["status"]] += 1
        sites.add(row["candidates"][i]["site"])
    return dict(rank=rank, depth=dict(depth), sites=len(sites))


def evaluate(case: dict[str, str], arms: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Join labels only after both candidate sets and orders have been saved."""
    output = {}
    costs = {}
    for arm, row in arms.items():
        if (row["target"] != case["target"] or len(row["details"]) != len(row["candidates"])
                or len(row["candidates"]) > SearchLimits().top_k):
            raise ValueError("Misaligned cases")
        hit = correct_index(dict(row, expected=case["expected"], id=case["id"]))
        costs[arm] = dict(seconds=row["seconds"], attempts=row["attempts"],
                          candidates=len(row["candidates"]),
                          hit_depth=row["details"][hit]["status"] if hit is not None else "absent")
        for rule, permutation in row["orders"].items():
            output[f"{arm}.{rule}"] = measure(row, permutation, hit)
    return dict(id=case["id"], source=case["source"], costs=costs, metrics=output)


def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Count misses in the denominator and compute a two-sided paired sign test."""
    metrics = {}
    for name in rows[0]["metrics"]:
        values = [r["metrics"][name] for r in rows]
        ranks = [v["rank"] for v in values]
        depth: Counter[str] = Counter()
        for v in values:
            depth.update(v["depth"])
        tests = {}
        for k in (1, 5, 10):
            tests[k] = paired([dict(ranks={a: int((r["metrics"][a]["rank"] or 99) <= k)
                                         for a in (CONTROL, name)}) for r in rows], CONTROL, name)
        metrics[name] = dict(
            hits={str(k): sum(rank is not None and rank <= k for rank in ranks)
                  for k in (1, 3, 5, 10)},
            mrr=round(mean(1 / n if n else 0 for n in ranks), 4),
            top5_depth=dict(depth), visible=sum(depth.values()),
            sites_per_five=round(mean(v["sites"] for v in values), 3),
            paired_vs_original={str(k): test for k, test in tests.items()},
        )
    costs = {}
    for arm in rows[0]["costs"]:
        values = [r["costs"][arm] for r in rows]
        costs[arm] = dict(attempts=sum(v["attempts"] for v in values),
                          candidates=sum(v["candidates"] for v in values),
                          seconds=round(sum(v["seconds"] for v in values), 2),
                          reported_hit_depth=dict(Counter(v["hit_depth"] for v in values)))
    return dict(n=len(rows), metrics=metrics, costs=costs)


def benchmark(original: Path, root: Path) -> dict[str, Any]:
    """Verify provenance, then score previously frozen predictions."""
    check_freeze(original)
    discovery = read(original / "targets.json")
    fresh = read(root / "replication.json")
    cases = discovery + fresh["cases"]
    check_split(cases, read(original / "evidence.json"))
    arms = {}
    for name, folder in (("baseline", original), ("compact", root)):
        path = root / name
        config = read(path / "config.json")
        ranking = read(path / "ranking.json")
        if (config["training"] != file_sha256(folder / LIB)
                or config["replication"] != file_sha256(root / "replication.json")
                or ranking["aliases"] != file_sha256(root / "aliases.json")
                or ranking["profiles"] != file_sha256(root / "profile_audit.json")
                or ranking["compiler"] != file_sha256(Path(__file__).with_name("scope_rank.py"))
                or ranking["version"] != RULE or len(ranking["rows"]) != len(cases)):
            raise ValueError("Rankings refer to another study")
        arms[name] = ranking["rows"]
    rows = [evaluate(case, {name: data[i] for name, data in arms.items()})
            for i, case in enumerate(cases)]
    saved = read(original / "summary.json")
    summary = {}
    for panel, subset in (("development", rows[:len(discovery)]), ("replication", rows[len(discovery):])):
        report = summarize(subset)
        section = slice(None, len(discovery)) if panel == "development" else slice(len(discovery), None)
        report["workload"] = {name: workload(cases[section], data[section]) for name, data in arms.items()}
        report["by_source"] = {s: summarize([r for r in subset if r["source"] == s])
                               for s in ("literature", "patent")}
        summary[panel] = report
    baseline = summary["development"]["metrics"][CONTROL]["hits"]
    if any(saved["all"]["arms"]["original"][f"top{k}"] != value for k, value in baseline.items()):
        raise ValueError("Earlier baseline failed to reproduce")
    save(root / "evaluation.json", rows)
    save(root / "summary.json", summary)
    return summary


def gate_report(root: Path) -> dict[str, Any]:
    """Assess the exploratory intervention against the same replication targets."""
    manifest = read(root / "gate/freeze.json")
    config = read(root / "gate/config.json")
    if any(file_sha256(root / file) != sha for file, sha in config["inputs"].items()):
        raise ValueError("Gate inputs changed")
    cases = read(root / "replication.json")["cases"]
    lookup = {row["id"]: row for row in read(root / "evaluation.json")}
    events = []
    totals: Counter[str] = Counter()
    for i, case in enumerate(cases):
        path = root / "gate" / f"{i:04d}.json"
        if manifest[path.name] != file_sha256(path):
            raise ValueError("Gate predictions changed")
        row = read(path)
        if row["target"] != case["target"]:
            raise ValueError("Wrong gate target")
        totals.update(row["counts"])
        totals["candidates"] += len(row["candidates"])
        totals["attempts"] += row["attempts"]
        index = correct_index(dict(row, expected=case["expected"], id=case["id"]))
        metrics = lookup[case["id"]]["metrics"]
        events.append(dict(id=case["id"], source=case["source"],
                           ranks=dict(gate=index + 1 if index is not None else None,
                                      compact=metrics["compact.original"]["rank"],
                                      baseline=metrics[CONTROL]["rank"])))
    scores = {}
    for k in (1, 3, 5, 10):
        flags = [dict(ranks={name: int((rank or 99) <= k) for name, rank in r["ranks"].items()})
                 for r in events]
        scores[str(k)] = dict(hits=sum(r["ranks"]["gate"] for r in flags),
                              vs_compact=paired(flags, "compact", "gate"),
                              vs_baseline=paired(flags, "baseline", "gate"))
    report = dict(totals=dict(totals), scores=scores)
    save(root / "gate/results.json", dict(**report, events=events))
    return report


def main() -> None:
    """Report each stage separately."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    for panel, result in benchmark(args.original, args.root).items():
        print(panel, result["n"], result["costs"])
        for name, stats in result["metrics"].items():
            print(name, stats["hits"], stats["top5_depth"])
        print("Primary comparison", result["metrics"][PRIMARY]["paired_vs_original"]["5"])
    if (args.root / "gate/freeze.json").exists():
        print("Early gate", gate_report(args.root))


if __name__ == "__main__":
    main()
