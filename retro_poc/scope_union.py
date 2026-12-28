"""Exploratory rescue after grading. Preserve every previously retained witness."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Any

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.generic_library import load_generic_library, save_generic_library

from .benchmark import correct_index, paired
from .candidates import check_freeze
from .panel import save
from .scope_search import LIB, _batch, pin, read


def union_library(original: Path, root: Path, path: Path) -> None:
    """Retain the same representatives and change only their lookup examples."""
    initial = {t.template_id: t for t in load_generic_library(original / LIB).templates}
    compact = load_generic_library(root / LIB)
    aliases = read(root / "aliases.json")
    templates = []
    for t in compact.templates:
        examples = {}
        for tid in aliases.get(t.template_id, [t.template_id]):
            for p in initial[tid].precedents:
                if examples.setdefault(p.reaction_id, p) != p:
                    raise ValueError("Inconsistent witness")
        if not set(t.precedents) <= set(examples.values()):
            raise ValueError("Removed a compact example")
        templates.append(replace(t, precedents=tuple(examples[k] for k in sorted(examples))))
    save_generic_library(replace(compact, templates=tuple(templates)), path / LIB)
    sizes = [sum(len(t.precedents) for t in group)
             for group in (initial.values(), compact.templates, templates)]
    pin(path / "audit.json", dict(embedded=sizes, count=len(templates), sha256=file_sha256(path / LIB)))
    print("Embedded examples before, compact and restored", sizes, flush=True)


def evaluate(root: Path, folder: Path, cases: list[dict[str, Any]], start: int) -> None:
    """Compare exact recovery to both completed arms."""
    prior = {r["id"]: r for r in read(root / "evaluation.json")}
    rows = []
    for i, case in enumerate(cases, start):
        row = read(folder / f"{i:04d}.json")
        if row["target"] != case["target"]:
            raise ValueError("Unexpected product")
        match = correct_index(dict(row, expected=case["expected"], id=case["id"]))
        original = prior[case["id"]]["metrics"]
        ranks = {k: original[k + ".original"]["rank"] for k in ("baseline", "compact")}
        ranks["union"] = match + 1 if match is not None else None
        rows.append(dict(id=case["id"], source=case["source"], ranks=ranks, attempts=row["attempts"]))
    stats = {}
    for k in (1, 3, 5, 10):
        flags = [dict(ranks={name: int((val or 99) <= k) for name, val in r["ranks"].items()})
                 for r in rows]
        stats[str(k)] = dict(hits=sum(r["ranks"]["union"] for r in flags),
                             vs_compact=paired(flags, "compact", "union"),
                             vs_original=paired(flags, "baseline", "union"))
    lost = [r for r in rows if (r["ranks"]["baseline"] or 99) <= 5 < (r["ranks"]["compact"] or 99)]
    summary = dict(tests=stats, attempts=sum(r["attempts"] for r in rows),
                   rescued=sum((r["ranks"]["union"] or 99) <= 5 for r in lost), losses=len(lost))
    save(folder / "results.json", dict(**summary, cases=rows))
    print(summary)


def main() -> None:
    """Repeat an already-graded panel with the full pool of earlier representatives."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("panel", choices=("development", "replication"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    check_freeze(args.original)
    base = args.root / "union"
    folder = base / args.panel
    folder.mkdir(exist_ok=True, parents=True)
    pin(base / "inputs.json", dict(compact=file_sha256(args.root / LIB),
                                    aliases=file_sha256(args.root / "aliases.json"),
                                    original=file_sha256(args.original / LIB),
                                    runner=file_sha256(Path(__file__)),
                                    search=file_sha256(Path(__file__).with_name("scope_search.py"))))
    if not (base / "audit.json").exists():
        union_library(args.original, args.root, base)
    if read(base / "audit.json")["sha256"] != file_sha256(base / LIB):
        raise ValueError("Union library changed")
    cases = read(args.original / "targets.json")
    start = 0
    if args.panel == "replication":
        start = len(cases)
        cases = read(args.root / "replication.json")["cases"]
    tasks = [(folder / f"{i:04d}.json", case["target"]) for i, case in enumerate(cases, start)]
    pending = [(p, t) for p, t in tasks if not p.exists()]
    n = args.workers
    with ProcessPoolExecutor(max_workers=n) as pool:
        jobs = [pool.submit(_batch, base / LIB, pending[i::n]) for i in range(min(n, len(pending)))]
        for job in jobs:
            job.result()
    pin(folder / "freeze.json", {p.name: file_sha256(p) for p, _ in tasks})
    evaluate(args.root, folder, cases, start)


if __name__ == "__main__":
    main()
