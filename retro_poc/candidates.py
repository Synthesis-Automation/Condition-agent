"""Generate and freeze one set of verified precursors for every comparison arm."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
import json
from pathlib import Path
from time import perf_counter
from typing import Any

from rdkit import rdBase

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_search import disconnect_operator_ladder_detailed
from core_retrosynthesis.hierarchical_ranking import build_completion_prior_index

from .panel import save


@dataclass(frozen=True)
class SearchLimits:
    """Bound the existing verification ladder, independently of evaluation."""

    top_k: int = 10
    max_templates_to_apply: int = 50
    max_candidates_to_validate: int = 16


def _batch(
    library_path: Path, tasks: list[tuple[Path, str]], limits: SearchLimits,
) -> None:
    library = load_generic_library(library_path)
    prior = build_completion_prior_index(library)
    for i, (path, target) in enumerate(tasks, 1):
        start = perf_counter()
        values, diagnostics = disconnect_operator_ladder_detailed(
            target, library, completion_prior_index=prior, **asdict(limits),
        )
        candidates = [
            dict(precursors=c.precursor_smiles, template_id=c.template_id,
                 operator_id=c.operator_id, level=c.abstraction_level,
                 compatibility=c.reaction_compatibility_disposition,
                 precursor_compatibility=c.precursor_compatibility_disposition,
                 round_trip=c.forward_validation_status, retained=c.precedent_reaction_ids,
                 site=c.disconnection_site_key, score=c.score)
            for c in values
        ]
        save(path, dict(target=target, candidates=candidates, seconds=perf_counter() - start,
                        attempts=diagnostics.validation_attempt_count))
        if i % 10 == 0:
            print(f"Completed {path.name} ({i}/{len(tasks)} in batch)", flush=True)


def check_freeze(folder: Path) -> None:
    """Reject changed training or evaluation inputs before replay."""
    for name, sha in json.loads((folder / "freeze.json").read_bytes())["sha256"].items():
        if file_sha256(folder / name) != sha:
            raise ValueError(f"Frozen panel input changed: {name}")


def generate(folder: Path, workers: int = 1, limits: SearchLimits = SearchLimits()) -> None:
    """Run on product structures only. Join labels after all results are saved."""
    check_freeze(folder)
    if workers < 1:
        raise ValueError("workers must be positive")
    path = folder / "predictions"
    path.mkdir(exist_ok=True)
    metadata = path / "settings.json"
    settings = dict(limits=asdict(limits), rdkit=rdBase.rdkitVersion,
                    panel=file_sha256(folder / "freeze.json"),
                    runner=file_sha256(Path(__file__)))
    if metadata.exists() and json.loads(metadata.read_bytes()) != settings:
        raise ValueError("Predictions belong to another panel or configuration")
    save(metadata, settings)
    queries = json.loads((folder / "targets.json").read_bytes())
    tasks = [(path / f"{i:04d}.json", q["target"]) for i, q in enumerate(queries)]
    todo = [(f, t) for f, t in tasks if not f.exists()]
    library = folder / "operator_library_v3.json.gz"
    if todo:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            pending = [pool.submit(_batch, library, todo[i::workers], limits)
                       for i in range(min(workers, len(todo)))]
            for job in pending:
                job.result()
    results: list[dict[str, Any]] = []
    for query, (file, target) in zip(queries, tasks, strict=True):
        row = json.loads(file.read_bytes())
        if row["target"] != target:
            raise ValueError("Prediction target mismatch")
        results.append({**query, **row})
    save(folder / "cases.json", results)
    save(folder / "search.json", {
        **settings, "cases_sha256": file_sha256(folder / "cases.json"),
        "count": len(results), "seconds_sum": sum(r["seconds"] for r in results),
        "candidates": sum(len(r["candidates"]) for r in results),
    })
