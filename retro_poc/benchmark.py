"""Evaluate the frozen selector without letting reference labels reach ranking."""

from __future__ import annotations

from collections import Counter
import json
from math import comb
from pathlib import Path
from statistics import mean
from time import perf_counter
from typing import Any

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.chemistry import canonical_smiles
from core_retrosynthesis.precursor_compatibility import assess_precursor_compatibility

from .assays import add_assays
from .candidates import check_freeze
from .comparison import ARMS, RULE, evidence_for, index_support, ordering
from .panel import product_key, save


def check_split(cases: list[dict[str, Any]], evidence: dict[str, dict[str, Any]]) -> None:
    """Fail closed on reused IDs, references or product graphs, including stereoisomers."""
    ids = set(evidence)
    refs = {r["reference"] for r in evidence.values() if r["reference"]}
    products = {product_key(r["product"]) for r in evidence.values()}
    for case in cases:
        rid, ref, product = case["id"], case["reference"], product_key(case["target"])
        if rid in ids or not ref or ref in refs or product in products:
            raise ValueError(f"Unknown reference or overlapping observation, reference or product: {rid}")
        ids.add(rid)
        refs.add(ref)
        products.add(product)


def correct_index(case: dict[str, Any]) -> int | None:
    """Exact reported contributors, ignoring component order but retaining stereo."""
    expected = canonical_smiles(case["expected"])
    options = [canonical_smiles(c["precursors"]) for c in case["candidates"]]
    if not expected or not all(options) or len(set(options)) != len(options):
        raise ValueError(f"Invalid or duplicate alternatives: {case['id']}")
    return options.index(expected) if expected in options else None


def paired(rows: list[dict[str, Any]], before: str, after: str) -> dict[str, Any]:
    """Two-sided exact sign test on discordant top-one decisions only."""
    differences = [(r["ranks"][after] == 1) - (r["ranks"][before] == 1) for r in rows]
    wins, losses = differences.count(1), differences.count(-1)
    n = wins + losses
    p = min(1.0, sum(comb(n, k) for k in range(min(wins, losses) + 1)) * 2 / 2**n)
    return dict(gains=wins, losses=losses, ties=len(rows) - n, exact_p=p)


def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Count all targets, including empty candidate sets and irrecoverable misses."""
    if not rows:
        raise ValueError("An empty benchmark cannot be scored")
    arms = {}
    for arm in ARMS:
        ranks = [r["ranks"][arm] for r in rows]
        arms[arm] = {
            **{f"top{k}": sum(rank is not None and rank <= k for rank in ranks)
               for k in (1, 3, 5, 10)},
            "mrr": round(mean(1 / rank if rank else 0 for rank in ranks), 5),
        }
    options = [d for r in rows for d in r["details"]]
    return {
        "targets": len(rows), "proposals": len(options),
        "targets_with_candidates": sum(bool(r["details"]) for r in rows),
        "out_of_list": sum(r["ranks"]["original"] is None for r in rows),
        "eligible": sum(d["eligible"] for d in options),
        "over_eight": sum(d["linked"] > 8 for d in options),
        "comparisons": sum(d["compared"] for d in options),
        "unscored": sum(d["full"] is None for d in options),
        "count_mismatch": sum(bool(d.get("count_mismatch")) for d in options),
        "first_count_mismatch": sum(
            bool(r["details"] and r["details"][0].get("count_mismatch")) for r in rows
        ),
        "any_top_change": sum(r["orders"]["full"][:1] != r["orders"]["original"][:1] for r in rows),
        "arms": arms,
        "full_vs_original": paired(rows, "original", "full"),
        "full_vs_retained": paired(rows, "retained", "full"),
    }


def evaluate(folder: Path, *, replay: bool = False) -> dict[str, Any]:
    """Compare four orders of one immutable development panel, saving per-row evidence."""
    start = perf_counter()
    case_path = folder / "cases.json"
    if replay:
        evidence_path = folder / "evidence_mapped.json"
        audit = json.loads((folder / "mapping_audit.json").read_bytes())
        if (file_sha256(evidence_path) != audit["output_sha256"]
                or file_sha256(case_path) != audit["inputs"]["cases.json"]):
            raise ValueError("Changed external replay inputs")
    else:
        check_freeze(folder)
        evidence_path = folder / "evidence.json"
        generation = json.loads((folder / "search.json").read_bytes())
        if (generation["cases_sha256"] != file_sha256(case_path)
                or generation["panel"] != file_sha256(folder / "freeze.json")):
            raise ValueError("Candidate freeze mismatch")
    cases = json.loads(case_path.read_bytes())
    if replay:
        # Older lists retained reaction compatibility but lacked the separate
        # precursor checks available in the current graph engine.
        for case in cases:
            for candidate in case["candidates"]:
                if "precursor_compatibility" not in candidate:
                    check = assess_precursor_compatibility(candidate["precursors"])
                    candidate["precursor_compatibility"] = check.disposition
    evidence = json.loads(evidence_path.read_bytes())
    if not replay:
        add_assays(folder, evidence)
    check_split(cases, evidence)
    index = index_support(evidence)
    results = []
    for case in cases:
        details = [evidence_for(case["target"], c, index, evidence) for c in case["candidates"]]
        orders = {arm: ordering(details, arm) for arm in ARMS}
        correct = correct_index(case)
        ranks = {k: order.index(correct) + 1 if correct is not None else None
                 for k, order in orders.items()}
        results.append(dict(id=case["id"], source=case["source"], details=details,
                            orders=orders, ranks=ranks))
    save(folder / "comparison.json", results)
    sources = Counter(c["source"] for c in cases)
    report = {
        "rule": RULE,
        "inputs": {p.name: file_sha256(p) for p in (case_path, evidence_path)},
        "assays_sha256": None if replay else file_sha256(folder / "assays.json"),
        "comparison_sha256": file_sha256(folder / "comparison.json"),
        "all": summarize(results),
        "by_source": {s: summarize([r for r in results if r["source"] == s]) for s in sources},
        "seconds": round(perf_counter() - start, 3),
    }
    save(folder / "summary.json", report)
    return report
