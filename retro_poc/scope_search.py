"""Source-separated replication and mapped search for the scope pilot."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
from pathlib import Path
from time import perf_counter
from typing import Any

from rdkit import rdBase

from condition_recommender.corpus_io import file_sha256
from condition_recommender.processed_release import resolve_processed_release
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_search import disconnect_operator_ladder_detailed
from core_retrosynthesis.hierarchical_ranking import build_completion_prior_index

from .candidates import SearchLimits, check_freeze
from .panel import Panel, SOURCES, _paths, _probes, save, select_cases

LIB = "operator_library_v3.json.gz"


def read(path: Path) -> Any:
    """Read an immutable study input."""
    return json.loads(path.read_bytes())


def pin(path: Path, value: Any) -> None:
    """Refuse to resume across changed inputs."""
    if path.exists() and read(path) != value:
        raise ValueError(f"Changed inputs for {path}")
    if not path.exists():
        save(path, value)


def prepare(original: Path, root: Path) -> None:
    """Take the next 24 unused shards per source, excluding all previous cases."""
    check_freeze(original)
    inputs = read(original / "inputs.json")
    release = resolve_processed_release()
    if release.manifest["release_id"] != inputs["release"]:
        raise ValueError("Wrong release")
    directory = release.artifact("retro_library").parent / "shards"
    panel = Panel(**{**inputs["panel"], "test_shards": 48, "targets": 80})
    excluded = set(inputs["train"] + inputs["test"])
    by_source = {name: _paths(directory, name, panel)[-24:] for name in SOURCES}
    manifests = [m for group in by_source.values() for m in group]
    shards = {Path(m["source_path"]).name: file_sha256(Path(m["library_path"])) for m in manifests}
    if excluded.intersection(shards) or len(shards) != 48:
        raise ValueError("Overlapping shard selection")
    known = read(original / "evidence.json")
    for row in read(original / "targets.json"):
        known[row["id"]] = dict(reference=row["reference"], product=row["target"])
    probes = {name: _probes(group) for name, group in by_source.items()}
    cases, exclusions = select_cases(probes, known, panel)
    root.mkdir(exist_ok=True, parents=True)
    pin(root / "replication.json", dict(cases=cases, excluded=exclusions, shards=shards,
                                       initial=file_sha256(original / "freeze.json")))


def _batch(library_path: Path, tasks: list[tuple[Path, str]]) -> None:
    library = load_generic_library(library_path)
    prior = build_completion_prior_index(library)
    for i, (path, target) in enumerate(tasks, 1):
        start = perf_counter()
        values, diagnostics = disconnect_operator_ladder_detailed(
            target, library, completion_prior_index=prior, **asdict(SearchLimits()),
        )
        candidates = [
            dict(precursors=c.precursor_smiles, template_id=c.template_id,
                 operator_id=c.operator_id, level=c.abstraction_level,
                 compatibility=c.reaction_compatibility_disposition,
                 precursor_compatibility=c.precursor_compatibility_disposition,
                 round_trip=c.forward_validation_status, retained=c.precedent_reaction_ids,
                 site=c.disconnection_site_key, score=c.score,
                 mapped=c.condition_query_reaction_smiles)
            for c in values
        ]
        save(path, dict(target=target, candidates=candidates, seconds=perf_counter() - start,
                        attempts=diagnostics.validation_attempt_count))
        if i % 8 == 0:
            print(f"Completed {path.name} ({i}/{len(tasks)} in batch)", flush=True)


def search(original: Path, root: Path, arm: str, workers: int) -> None:
    """Run on targets only. Replication labels stay outside the worker processes."""
    check_freeze(original)
    if workers < 1:
        raise ValueError("Workers must be positive")
    fresh = read(root / "replication.json")
    previous = read(original / "search.json")
    if (fresh["initial"] != file_sha256(original / "freeze.json")
            or previous["limits"] != asdict(SearchLimits())
            or previous["rdkit"] != rdBase.rdkitVersion):
        raise ValueError("Mismatched replication")
    path = root / arm
    path.mkdir(exist_ok=True)
    library_path = (original if arm == "baseline" else root) / LIB
    cases = read(original / "targets.json") + fresh["cases"]
    start = len(cases) - len(fresh["cases"]) if arm == "baseline" else 0
    pin(path / "config.json", dict(training=file_sha256(library_path), search=previous,
                                   runner=file_sha256(Path(__file__)),
                                   replication=file_sha256(root / "replication.json")))
    tasks = [(path / f"{i:04d}.json", case["target"]) for i, case in enumerate(cases) if i >= start]
    todo = [(p, s) for p, s in tasks if not p.exists()]
    if todo:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(_batch, library_path, todo[i::workers]) for i in range(min(workers, len(todo)))]
            for job in jobs:
                job.result()
    if any(read(p)["target"] != target for p, target in tasks):
        raise ValueError("Prediction target mismatch")
    pin(path / "freeze.json", {p.name: file_sha256(p) for p, _ in tasks})


def main() -> None:
    """Prepare or resume the development search."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("arm", choices=("baseline", "compact"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.arm == "baseline":
        prepare(args.original, args.root)
    search(args.original, args.root, args.arm, args.workers)


if __name__ == "__main__":
    main()
