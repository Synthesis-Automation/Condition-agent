"""Separate product-held-out stress test of measured C–N precursor alternatives."""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from statistics import mean, median
from typing import Any

from .graph import screened_product
from .screens import Cell, read_cells

HIT_THRESHOLD = 20.0
IODIDE_FIRST = ("I", "Br", "Cl", "F")
BROMIDE_FIRST = ("Br", "I", "Cl", "F")


@dataclass(frozen=True)
class Assay:
    """One already-curated experimental cell and its graph-derived target."""

    cell: Cell
    target: str
    family: str
    halide: str

    @property
    def stratum(self) -> tuple:
        """Source-local protocol, anchored amine, and leaving atom."""
        return self.cell.source, self.cell.recipe, self.cell.amine, self.halide


def _reading(assay: Assay) -> dict:
    c = assay.cell
    return dict(
        target=assay.target,
        aryl=c.aryl.marked,
        amine=c.amine.marked,
        halide=assay.halide,
        readings=c.readings,
        yield_pct=c.y,
    )


def _judge(batch: list[Assay], pool: dict[tuple, list[Assay]]) -> dict:
    first = batch[0]
    group = sorted(batch, key=lambda a: (a.cell.aryl, a.cell.amine))
    if len({(a.cell.aryl.smiles, a.cell.amine.smiles) for a in group}) != len(group):
        raise ValueError("A precursor pair has multiple assignments in the same choice set")
    # Filter out the whole product family, even if a different site led to the same target.
    support = [[s for s in pool[a.stratum] if s.family != first.family] for a in group]
    estimates = [median(s.cell.y for s in rows) if rows else None for rows in support]

    def fixed(priority: tuple[str, ...]) -> int:
        return min(range(len(group)), key=lambda i: priority.index(group[i].halide))

    fallback = fixed(IODIDE_FIRST)
    choices = dict(iodide_first=fallback, bromide_first=fixed(BROMIDE_FIRST))
    if None in estimates:
        abstain = "missing_analogue"
        best = [fallback]
    else:
        best = [i for i, score in enumerate(estimates) if score == max(estimates)]
        abstain = "top_tie" if len(best) > 1 else ""
    choices["median_with_fallback"] = min(best, key=lambda i: IODIDE_FIRST.index(group[i].halide))
    choices["median_selective"] = None if abstain else best[0]
    # Read held-out values only after the method-specific selections are final.
    options = [
        dict(**_reading(a), estimate=score, analogues=[_reading(x) for x in examples])
        for a, score, examples in zip(group, estimates, support)
    ]
    return dict(
        source=first.cell.source,
        recipe=first.cell.recipe,
        target=first.target,
        held_out_graph=first.family,
        choices=choices,
        abstain=abstain,
        different_amine=len({a.cell.amine for a in group}) > 1,
        alternatives=options,
    )


def _summarize(rows: list[dict]) -> dict:
    report = {}
    if not rows:
        return report
    for method in rows[0]["choices"]:
        regret, hits = defaultdict(list), defaultdict(list)
        counts = Counter()
        for row in rows:
            i = row["choices"][method]
            if i is None:
                continue
            ys = [o["yield_pct"] for o in row["alternatives"]]
            target = row["target"]
            loss = max(ys) - ys[i]
            regret[target].append(loss)
            hits[target].append(int(ys[i] >= HIT_THRESHOLD))
            counts.update(
                selected=1,
                best=int(loss == 0),
                zeros=int(ys[i] == 0),
                hits=int(ys[i] >= HIT_THRESHOLD),
                missed_hit=int(ys[i] < HIT_THRESHOLD <= max(ys)),
            )
        report[method] = dict(
            covered_targets=len(regret),
            covered_choices=counts["selected"],
            best=counts["best"],
            hits=counts["hits"],
            zeros=counts["zeros"],
            missed_hit=counts["missed_hit"],
            macro_regret=mean(map(mean, regret.values())) if regret else None,
            macro_hit_rate=mean(map(mean, hits.values())) if hits else None,
        )
    return report


def evaluate(cells: list[Cell]) -> tuple[dict, list[dict]]:
    """Compare measured options at fixed recipe and target, weighting products equally."""
    groups, pool = defaultdict(list), defaultdict(list)
    targets = set()
    for cell in cells:
        if cell.conflict:
            continue
        assay = Assay(cell, *screened_product(cell.aryl, cell.amine))
        targets.add(assay.target)
        groups[cell.source, cell.recipe, assay.target].append(assay)
        pool[assay.stratum].append(assay)
    rows = [_judge(batch, pool) for _, batch in sorted(groups.items()) if len(batch) > 1]
    summary: dict[str, Any] = dict(
        schema="alternative_stress.v1",
        total_cells=len(cells),
        excluded_conflicts=sum(c.conflict for c in cells),
        unique_targets=len(targets),
        evaluated_targets=len({r["target"] for r in rows}),
        choices=len(rows),
        different_amine=sum(r["different_amine"] for r in rows),
        threshold=HIT_THRESHOLD,
        methods=_summarize(rows),
        abstentions=Counter(r["abstain"] for r in rows if r["abstain"]),
        covered_only=_summarize([r for r in rows if not r["abstain"]]),
        per_source={
            src: _summarize([r for r in rows if r["source"] == src])
            for src in sorted({r["source"] for r in rows})
        },
    )
    outcomes = [[a["yield_pct"] for a in r["alternatives"]] for r in rows]
    summary["large_gaps"] = sum(max(y) - min(y) >= HIT_THRESHOLD for y in outcomes)
    summary["zero_and_hit"] = sum(min(y) == 0 and max(y) >= HIT_THRESHOLD for y in outcomes)
    return summary, rows


def run(cells: Path, output: Path) -> None:
    """Save summary and selections, including source CSV rows for every analogue."""
    summary, rows = evaluate(read_cells(cells))
    summary["cells_sha256"] = sha256(cells.read_bytes()).hexdigest()
    for name, result in (("alternative_summary", summary), ("alternative_choices", rows)):
        (output / f"{name}.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(summary["evaluated_targets"], "products,", len(rows), "choices")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=Path)
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
