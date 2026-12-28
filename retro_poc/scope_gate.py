"""One isolated experimental intervention before seed ranking and validation.

Run only as a stand-alone development command. Each fresh subprocess intercepts
the existing graph applicator for one sequential batch. No production files or
parent process globals are changed.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import multiprocessing
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis import generic_search
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.hierarchical_ranking import build_completion_prior_index

from .candidates import SearchLimits, check_freeze
from .panel import save
from .scope_profile import profile
from .scope_rank import ScopeIndex, load_index
from .scope_search import LIB, pin, read


def withhold(mapped: str, groups: set[str], index: ScopeIndex) -> bool:
    """Fail open on ambiguous, stale or incomplete applicability evidence."""
    if len(groups) != 1:
        return False
    head = next(iter(groups))
    if not index.measurable[head] or index.measurable[head] != index.totals[head]:
        return False
    q = profile(mapped)
    return bool(q and not index.bins.get((head, "center", q.key("center"))))


def _batch(original: Path, root: Path, tasks: list[tuple[Path, str]]) -> None:
    if multiprocessing.parent_process() is None:
        raise RuntimeError("Run the gate only in a dedicated child")
    library = load_generic_library(root / LIB)
    prior = build_completion_prior_index(library)
    index = load_index(original, root)
    lookup: dict[str, set[str]] = defaultdict(set)
    for t in library.templates:
        lookup[t.reaction_smarts].add(t.template_id)
    apply = generic_search._apply
    counts: Counter[str] = Counter()

    def screen(smarts: str, product: str, *, preserve_correspondences: bool = False) -> tuple:
        outcomes = apply(smarts, product, preserve_correspondences=preserve_correspondences)
        filtered = tuple(o for o in outcomes if not withhold(o[1], lookup[smarts], index))
        counts["applications"] += 1
        counts["generated"] += len(outcomes)
        counts["withheld"] += len(outcomes) - len(filtered)
        return filtered

    with patch.object(generic_search, "_apply", screen):
        for i, (path, target) in enumerate(tasks, 1):
            counts.clear()
            start = perf_counter()
            values, diag = generic_search.disconnect_operator_ladder_detailed(
                target, library, completion_prior_index=prior, **asdict(SearchLimits()),
            )
            proposals = [dict(precursors=c.precursor_smiles, template_id=c.template_id,
                              mapped=c.condition_query_reaction_smiles, site=c.disconnection_site_key,
                              round_trip=c.forward_validation_status) for c in values]
            save(path, dict(target=target, candidates=proposals, seconds=perf_counter() - start,
                            attempts=diag.validation_attempt_count, counts=dict(counts)))
            if i % 10 == 0:
                print(f"Finished {path.name} ({i}/{len(tasks)})", flush=True)


def main() -> None:
    """Run only the independent replication targets with product-only workers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    root = args.root
    check_freeze(args.original)
    path = root / "gate"
    path.mkdir(exist_ok=True)
    metadata = dict(limits=asdict(SearchLimits()), runner=file_sha256(Path(__file__)),
                    inputs={f: file_sha256(root / f) for f in (
                        "replication.json", "profile_audit.json", "aliases.json", LIB)})
    pin(path / "config.json", metadata)
    tasks = [(path / f"{i:04d}.json", row["target"])
             for i, row in enumerate(read(root / "replication.json")["cases"])]
    todo = [(p, t) for p, t in tasks if not p.exists()]
    n = args.workers
    if n < 1:
        raise ValueError("Positive worker count required")
    with ProcessPoolExecutor(max_workers=n, mp_context=multiprocessing.get_context("spawn")) as pool:
        jobs = [pool.submit(_batch, args.original, root, todo[i::n]) for i in range(min(n, len(todo)))]
        for job in jobs:
            job.result()
    if any(read(p)["target"] != target for p, target in tasks):
        raise ValueError("Misaligned replication predictions")
    pin(path / "freeze.json", {p.name: file_sha256(p) for p, _ in tasks})


if __name__ == "__main__":
    main()
