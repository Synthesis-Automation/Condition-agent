"""Apply the unchanged scope checks to the restored-witness experiment."""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

from condition_recommender.corpus_io import file_sha256

from .candidates import check_freeze
from .scope_benchmark import evaluate, summarize
from .scope_rank import DEPTHS, load_index, order
from .scope_review import workload
from .scope_search import LIB, pin, read


def followup(original: Path, root: Path) -> dict[str, Any]:
    """Keep the original endpoints fixed and publish separate exploratory scores."""
    check_freeze(original)
    base = root / "union"
    if file_sha256(base / LIB) != read(base / "audit.json")["sha256"]:
        raise ValueError("Restored library changed")
    index = load_index(original, root)
    baseline = read(root / "baseline/ranking.json")["rows"]
    output = []
    results = {}
    for panel, cases in (("development", read(original / "targets.json")),
                         ("replication", read(root / "replication.json")["cases"])):
        directory = base / panel
        frozen = read(directory / "freeze.json")
        scored = []
        start = len(output)
        for i, case in enumerate(cases, start):
            path = directory / f"{i:04d}.json"
            if file_sha256(path) != frozen[path.name]:
                raise ValueError("Follow-up prediction changed")
            row = read(path)
            details = [index.assess(c) for c in row["candidates"]]
            row["details"] = details
            row["orders"] = dict(original=list(range(len(details))),
                                 **{depth: order(details, depth) for depth in DEPTHS})
            scored.append(evaluate(case, {"baseline": baseline[i], "restored": row}))
            output.append(row)
        report = summarize(scored)
        report["workload"] = workload(cases, output[start:])
        report["hits"] = [s["metrics"]["restored.original"]["rank"] for s in scored]
        earlier = read(directory / "results.json")
        if report["hits"] != [v["ranks"]["union"] for v in earlier["cases"]]:
            raise ValueError("Independent restoration score mismatch")
        results[panel] = report
        print(panel, {k: v["hits"] for k, v in report["metrics"].items() if k.startswith("restored.")})
        print(report["workload"])
    pin(base / "ranking.json", dict(rows=output))
    pin(base / "summary.json", results)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    followup(args.original, args.root)
