"""Separate exploratory comparison when the candidate set is allowed to change."""

from __future__ import annotations

import json
from pathlib import Path
from statistics import mean
from typing import Any

from condition_recommender.corpus_io import file_sha256

from .assays import add_assays
from .benchmark import correct_index, paired
from .candidates import check_freeze
from .comparison import evidence_for, index_support, ordering
from .panel import save


def _read(path: Path) -> Any:
    return json.loads(path.read_bytes())


def _summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    arms = {}
    for arm in ("original", "late", "early", "both"):
        ranks = [r["ranks"][arm] for r in rows]
        arms[arm] = {
            **{f"top{k}": sum(rank is not None and rank <= k for rank in ranks)
               for k in (1, 3, 5, 10)},
            "mrr": round(mean(1 / rank if rank else 0 for rank in ranks), 5),
        }
    entered = sum(r["ranks"]["original"] is None and r["ranks"]["early"] is not None for r in rows)
    left = sum(r["ranks"]["original"] is not None and r["ranks"]["early"] is None for r in rows)
    coverage = [{"ranks": {arm: int(rank is not None) for arm, rank in r["ranks"].items()}}
                for r in rows]
    return {
        "targets": len(rows), "arms": arms,
        "entered": entered, "left": left, "coverage_change": paired(coverage, "original", "early"),
        "early_vs_original": paired(rows, "original", "early"),
        "both_vs_original": paired(rows, "original", "both"),
        "both_vs_early": paired(rows, "early", "both"),
        "attempts": {k: sum(row[k] for row in rows) for k in ("original_attempts", "early_attempts")},
    }


def compare_expanded(folder: Path) -> dict[str, Any]:
    """Score expanded proposals and an optional subsequent full-support sort."""
    check_freeze(folder)
    dest = folder / "expanded"
    baseline = _read(folder / "summary.json")
    expanded = _read(dest / "freeze.json")
    if (_read(dest / "settings.json")["original"] != _read(folder / "predictions/settings.json")
            or baseline["inputs"]["cases.json"] != file_sha256(folder / "cases.json")
            or baseline["comparison_sha256"] != file_sha256(folder / "comparison.json")):
        raise ValueError("Mismatch with reference predictions")
    evidence = _read(folder / "evidence.json")
    add_assays(folder, evidence)
    index = index_support(evidence)
    originals = _read(folder / "cases.json")
    comparisons = _read(folder / "comparison.json")
    result = []
    for i, (case, scored) in enumerate(zip(originals, comparisons, strict=True)):
        file = dest / f"{i:04d}.json"
        if expanded["files"][file.name] != file_sha256(file) or case["id"] != scored["id"]:
            raise ValueError("Changed expanded case or order")
        proposals = _read(file)
        if proposals["target"] != case["target"]:
            raise ValueError("Different query across arms")
        options = proposals["candidates"]
        details = [evidence_for(proposals["target"], dict(candidate, retained=[]), index, evidence)
                   for candidate in options]
        order = ordering(details, "full")
        correct = correct_index(dict(case, candidates=options))
        ranks = {"original": scored["ranks"]["original"], "late": scored["ranks"]["full"],
                 "early": correct + 1 if correct is not None else None,
                 "both": order.index(correct) + 1 if correct is not None else None}
        result.append(dict(
            id=case["id"], source=case["source"], ranks=ranks, order=order,
            original_attempts=case["attempts"], early_attempts=proposals["attempts"],
            nearest=[d["full"] for d in details],
        ))
    report = {
        "all": _summary(result),
        "by_source": {s: _summary([r for r in result if r["source"] == s])
                      for s in sorted({r["source"] for r in result})},
        "baseline": file_sha256(folder / "summary.json"),
        "expanded": file_sha256(dest / "freeze.json"),
    }
    save(dest / "scores.json", result)
    save(dest / "summary.json", report)
    return report
