"""Paired precursor recovery on the frozen original-library panels."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from time import perf_counter

from condition_recommender.corpus_io import file_sha256
from retro_poc.benchmark import correct_index

from .assessment import Holdout, ScopeReview, product_key
from .priority import review_order
from .step import Proposal


def _read(path: Path) -> dict | list:
    return json.loads(path.read_text(encoding="utf-8"))


def predict(panel: Path, root: Path, holdout: Holdout) -> None:
    """Freeze orders before looking up any expected precursor identities."""
    saved = _read(root / "proposals.json")
    if file_sha256(panel) != saved["panel_sha256"]:
        raise ValueError("Candidate panel changed")
    predictions = []
    start = perf_counter()
    with ScopeReview(root / "scope_review.sqlite", holdout=holdout) as db:
        for i, (r, items) in enumerate(zip(_read(panel)["rows"], saved["proposals"], strict=True)):
            if len(items) != len(r["candidates"]):
                raise ValueError("Misaligned candidate list")
            tiers = []
            eligible = []
            coverage = []
            for item, c, detail in zip(items, r["candidates"], r["details"], strict=True):
                proposal = Proposal(**item)
                result = db.evaluate(proposal)
                if result["exact"]["records"]:
                    raise ValueError("Direct evidence leaked into product holdout")
                tiers.append(result["tier"])
                eligible.append(
                    c["round_trip"] == "verified_signature"
                    and c["compatibility"] == "pass"
                    and c["precursor_compatibility"] == "pass"
                    and detail["status"] != "assay_caution"
                    and not result["other_sites"]
                )
                coverage.append(sum(sum(a["counts"].values()) for a in result["axes"]))
            orders = dict(
                baseline=list(range(len(items))),
                review=review_order(tiers, eligible),
                conservative=review_order(tiers, eligible, conservative=True),
            )
            predictions.append(
                dict(target=r["target"], orders=orders, tiers=tiers, coverage=coverage)
            )
            if (i + 1) % 80 == 0:
                print(i + 1, perf_counter() - start, flush=True)
    (root / "orders.json").write_text(json.dumps(predictions), encoding="utf-8")


def summarize(rows: list[dict]) -> dict:
    """Count all targets, including those with no candidate matching the literature."""
    out = dict(
        queries=len(rows),
        candidates=sum(len(x["tiers"]) for x in rows),
        with_analogues=sum(any(r["coverage"]) for r in rows),
        tiers=Counter(t for x in rows for t in x["tiers"]),
    )
    for method in rows[0]["orders"]:
        totals = {"changed": sum(r["orders"][method] != r["orders"]["baseline"] for r in rows)}
        for k in (1, 3, 5):
            hits = [r["ranks"][method] <= k for r in rows]
            before = [r["ranks"]["baseline"] <= k for r in rows]
            totals[k] = dict(
                recovered=sum(hits),
                gained=sum(a and not b for a, b in zip(hits, before)),
                lost=sum(b and not a for a, b in zip(hits, before)),
            )
        out[method] = totals
    return out


def evaluate(original: Path, previous: Path, root: Path) -> None:
    """Exclude the union of both panels from every candidate assessment."""
    dev = _read(original / "targets.json")
    cases = dev + _read(previous / "replication.json")["cases"]
    holdout = Holdout(
        frozenset(product_key(c["target"]) for c in cases),
        frozenset(c["reference"] for c in cases if c.get("reference")),
        frozenset(c["id"] for c in cases if c.get("id")),
    )
    panel = previous / "baseline" / "ranking.json"
    predict(panel, root, holdout)
    rows = _read(root / "orders.json")
    for case, r, out in zip(cases, _read(panel)["rows"], rows, strict=True):
        if r["target"] != case["target"] or out["target"] != case["target"]:
            raise ValueError("Target mismatch")
        index = correct_index(dict(r, id=case["id"], expected=case["expected"]))
        out["ranks"] = {
            k: order.index(index) + 1 if index is not None else 999
            for k, order in out["orders"].items()
        }
    report = dict(
        development=summarize(rows[: len(dev)]),
        replication=summarize(rows[len(dev) :]),
        excluded=dict(
            products=len(holdout.products),
            references=len(holdout.references),
            reactions=len(holdout.reaction_ids),
        ),
    )
    (root / "recovery.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "previous", "root"):
        parser.add_argument(name, type=Path)
    evaluate(**vars(parser.parse_args()))
