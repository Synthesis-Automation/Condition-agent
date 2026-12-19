"""Select the scientific chat inputs without changing a published dataset."""

from __future__ import annotations

import json
import logging
import sqlite3
from pathlib import Path

from chem_coworker.scientific_workspace.paths import REPOSITORY_ROOT


_LOG = logging.getLogger(__name__)
_DEFAULT_CONFIG = Path("examples/ai_native/artifacts.local.example.json")


def chat_artifacts(
    config: str | Path | None, *, repository: Path = REPOSITORY_ROOT,
) -> dict[str, str]:
    """Keep explicit configurations exact. Check optional default indexes at launch."""
    selection = Path(config) if config is not None else repository / _DEFAULT_CONFIG
    inputs = json.loads(selection.read_text(encoding="utf-8"))
    if config is not None or "processed_dataset" not in inputs:
        return inputs

    directory = repository / "datasets" / "route_indexes"
    candidates = {
        "route_similarity_index": directory / "routes.sqlite",
        "route_step_index": directory / "steps.sqlite",
    }
    candidates = {key: path for key, path in candidates.items() if key not in inputs and path.is_file()}
    if not candidates:
        return inputs

    from condition_recommender.processed_release import resolve_processed_release
    from core_retrosynthesis.route_similarity import search_route_candidates
    from core_retrosynthesis.route_step_index import verify_route_step_index

    try:
        release = resolve_processed_release(repository / inputs["processed_dataset"])
        artifacts = release.manifest["artifacts"]
        if not {"route_catalog", "evidence_catalog"}.issubset(artifacts):
            _LOG.warning("Skipping optional route indexes. The release lacks route or evidence data.")
            return inputs
        digest = artifacts["route_catalog"]["sha256"]
    except (OSError, ValueError, KeyError) as exc:
        # Leave normal baseline validation authoritative, including for a broken release.
        _LOG.warning("Could not check optional route indexes against the processed release: %s", exc)
        return inputs

    similarity_id = None
    for key, path in candidates.items():
        try:
            if key == "route_similarity_index":
                # The existing read-only probe checks fingerprint versions and scans every row.
                probe = search_route_candidates(path, "CCO", expected_route_catalog_sha256=digest, limit=1)
                similarity_id = probe["index_id"]
            else:
                steps = verify_route_step_index(path, expected_route_catalog_sha256=digest)
                if similarity_id and steps["route_similarity_index_id"] != similarity_id:
                    raise ValueError("Step index was built from another similarity index")
        except (OSError, sqlite3.Error, ValueError, KeyError, TypeError, AttributeError) as exc:
            _LOG.warning("Skipping optional %s at %s: %s", key, path, exc)
            continue
        # Bind the same resolved release even if the active pointer changes after launch.
        inputs["processed_dataset"] = str(release.root / "manifest.json")
        inputs[key] = str(path)
    return inputs
