"""Build or attach a route index, then open a source-pinned scientific workspace."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from chem_coworker.scientific_workspace import InvestigationStore
from chem_coworker.scientific_workspace.core.baseline import capture_baseline
from chem_coworker.scientific_workspace.paths import REPOSITORY_ROOT
from condition_recommender.processed_release import resolve_processed_release
from core_retrosynthesis.route_similarity import build_route_similarity_index, search_route_candidates

from .pilot_runtime import write_json


def prepare_search(destination: Path, *, index: Path | None, workers: int = 1) -> Path:
    """Verify source hashes and save the workspace and optional chat configuration."""
    release = resolve_processed_release()
    catalogs = {key: release.artifact(key) for key in ("route_catalog", "evidence_catalog")}
    digest = release.manifest["artifacts"]["route_catalog"]["sha256"]
    destination = destination.resolve()
    destination.mkdir(exist_ok=False, parents=True)
    if index is None:
        index = destination / "routes.sqlite"

        def report(row: dict[str, Any]) -> None:
            print(json.dumps(row), flush=True)

        build = build_route_similarity_index(catalogs["route_catalog"], index, workers=workers, progress=report)
        if build["route_catalog_sha256"] != digest:
            raise ValueError("Route catalog differs from active release")
        write_json(destination / "build.json", {**build, "release_id": release.manifest["release_id"]})
    else:
        index = index.resolve(strict=True)
        # One read-only scan checks chemistry versions, source binding and row count.
        search_route_candidates(index, "CCO", expected_route_catalog_sha256=digest, limit=1)

    paths = {**catalogs, "route_similarity_index": index}
    baseline = capture_baseline(
        REPOSITORY_ROOT, paths, fingerprint_cache=REPOSITORY_ROOT / "results/ai_native/.fingerprint-cache",
    )
    for name in catalogs:
        if baseline["artifacts"][name]["sha256"] != release.manifest["artifacts"][name]["sha256"]:
            raise ValueError(f"{name} differs from active release")
    workspace = destination / "workspace"
    InvestigationStore.create(
        workspace, baseline=baseline, objective="Compare multistep source routes to structural analogues",
    )
    write_json(destination / "artifacts.json", {
        "processed_dataset": str(release.root / "manifest.json"), "route_similarity_index": str(index),
    })
    return workspace


def main() -> None:
    """Prepare a fresh output directory without rewriting an existing investigation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New directory for a local investigation")
    parser.add_argument("--index", type=Path, help="Reuse an existing index instead of building")
    parser.add_argument("--workers", type=int, default=1, help="Index build worker count")
    args = parser.parse_args()
    print(prepare_search(args.destination, index=args.index, workers=args.workers))


if __name__ == "__main__":
    main()
