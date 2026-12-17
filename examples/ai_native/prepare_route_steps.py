"""Build the mapped route-step prefilter and pin it to the active scientific workspace."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from chem_coworker.scientific_workspace import InvestigationStore
from chem_coworker.scientific_workspace.core.baseline import capture_baseline
from chem_coworker.scientific_workspace.paths import REPOSITORY_ROOT
from condition_recommender.processed_release import resolve_processed_release
from core_retrosynthesis.route_step_index import build_route_step_index, verify_route_step_index

from .pilot_runtime import write_json


def prepare_steps(
    destination: Path, *, route_index: Path | None = None, index: Path | None = None, workers: int = 1,
) -> Path:
    """Build or verify the step index and create a fresh workspace for agent calls."""
    if (route_index is None) == (index is None):
        raise ValueError("Supply either route_index for a new build or index to reuse a step index")
    release = resolve_processed_release()
    destination = destination.resolve()
    destination.mkdir(parents=True, exist_ok=False)
    catalogs = {key: release.artifact(key) for key in ("route_catalog", "evidence_catalog")}

    def report(row: dict[str, Any]) -> None:
        print(json.dumps(row), flush=True)

    if route_index is not None:
        index = destination / "steps.sqlite"
        info = build_route_step_index(catalogs["route_catalog"], route_index, index, workers=workers, progress=report)
    else:
        assert index is not None
        index = index.resolve(strict=True)
        info = verify_route_step_index(
            index, expected_route_catalog_sha256=release.manifest["artifacts"]["route_catalog"]["sha256"],
        )
    if info["route_catalog_sha256"] != release.manifest["artifacts"]["route_catalog"]["sha256"]:
        raise ValueError("Route catalog differs from active release")
    paths = {**catalogs, "route_step_index": index, "fragment_index": release.artifact("fragment_index")}
    if route_index is not None:
        paths["route_similarity_index"] = route_index.resolve()
    baseline = capture_baseline(
        REPOSITORY_ROOT, paths, fingerprint_cache=REPOSITORY_ROOT / "results/ai_native/.fingerprint-cache",
    )
    for name in (*catalogs, "fragment_index"):
        if baseline["artifacts"][name]["sha256"] != release.manifest["artifacts"][name]["sha256"]:
            raise ValueError(f"{name} differs from active release")
    write_json(destination / "build.json", {**info, "release_id": release.manifest["release_id"]})
    write_json(destination / "artifacts.json", {
        "processed_dataset": str(release.root / "manifest.json"), "route_step_index": str(index),
    })
    store = InvestigationStore.create(
        destination / "workspace", baseline=baseline, objective="Compare mapped constructions across route steps",
    )
    store.attach_file(destination / "build.json", description="Source binding and route step coverage")
    return index


def main() -> None:
    """Prepare a fresh output directory without rewriting an existing investigation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New directory for an investigation")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--route-index", type=Path, help="Build from an existing route similarity index")
    source.add_argument("--index", type=Path, help="Reuse an existing route step index")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    print(prepare_steps(args.destination, route_index=args.route_index, index=args.index, workers=args.workers))


if __name__ == "__main__":
    main()
