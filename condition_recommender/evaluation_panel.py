"""Freeze reproducible evaluation inputs before recommendation outcomes exist."""

from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Any, Iterable, Literal

from .conversion.atomic import atomic_json
from .evaluation import grouped_holdout_split, select_evaluation_queries, _leakage_summary
from .evaluation_identity import domain_hashes, file_sha256, identity_digest
from .generic_indexing import GenericIndexedReaction, build_generic_index_from_rows, load_generic_index
from .sqlite_indexing import save_sqlite_generic_index
from .shared_core_index import _index_identity
from .support import mapping_equivalence_key


def panel_protocol() -> dict[str, Any]:
    """The project's versioned shared-core comparison policy, frozen before outcomes."""
    return {"top_k": 5, "minimum_pool_size": 2, "engines": ["baseline", "shared_core"],
            "no_tuning_after_outcomes": True, "maximum_coverage_loss": 0.05,
            "maximum_top5_recipe_recovery_loss": 0.02, "independent_precision_review": "pending"}


def leakage_tokens(row: GenericIndexedReaction) -> set[str]:
    """Identify source and structure groups that must stay in one partition."""
    return {f"{key}:{value}" for key, value in (
        ("observation", row.observation_id), ("reference", row.reference_id),
        ("reaction", row.canonical_reaction_id), ("mapping", mapping_equivalence_key(row)),
    ) if value}


def freeze_evaluation_panel(
    source_path: str | Path,
    output_dir: str | Path,
    *,
    size: int,
    seed: int,
    exclusion_paths: Iterable[str | Path] = (),
    test_fraction: float = 0.2,
    max_queries: int = 500,
    split_modes: tuple[str, ...] = ("grouped_random", "scaffold_disjoint"),
    partition: Literal["development", "untouched"] = "development",
) -> dict[str, Any]:
    """Sample source observations and freeze all split/query IDs and code hashes.

    Prior observations, publications, canonical reactions and map-independent
    exact core identities are excluded by direct token overlap. This does not
    assert transitive exclusion through source rows outside the sampled panel.
    Neither retrieval results nor condition outcomes influence selection.
    """
    if size < 2 or max_queries < 1:
        raise ValueError("Panel size must be at least two and max_queries positive")
    if partition not in {"development", "untouched"}:
        raise ValueError("Unknown evaluation partition")
    destination = Path(output_dir)
    manifest_path = destination / "frozen_panel_manifest.json"
    panel_path = destination / "frozen_panel.sqlite"
    if manifest_path.exists() or panel_path.exists():
        raise FileExistsError("Refusing to overwrite frozen evaluation inputs")
    source = load_generic_index(source_path)
    if size > len(source.rows):
        raise ValueError("Requested panel exceeds source size")
    excluded = set()
    exclusions = []
    for path in exclusion_paths:
        prior = load_generic_index(path)
        for row in prior.rows:
            excluded.update(leakage_tokens(row))
        exclusions.append({"path": str(path), "row_count": len(prior.rows),
                           "index_identity": _index_identity(prior),
                           "sha256": file_sha256(Path(path))})
    order = random.Random(seed).sample(range(len(source.rows)), len(source.rows))
    selected = []
    positions = []
    skipped = 0
    for start in range(0, len(order), 500):
        chunk = order[start:start + 500]
        for position, row in zip(chunk, source.select(chunk)):
            if leakage_tokens(row) & excluded:
                skipped += 1
                continue
            selected.append(row)
            positions.append(position)
            if len(selected) == size:
                break
        if len(selected) == size:
            break
    if len(selected) < size:
        raise ValueError("Insufficient observations after prior-evidence exclusions")
    index = build_generic_index_from_rows(selected)
    splits = {}
    for mode in split_modes:
        split = grouped_holdout_split(index.rows, seed=seed, test_fraction=test_fraction, split_mode=mode)
        queries = select_evaluation_queries(split.test_rows, seed=seed, max_queries=max_queries)
        splits[mode] = {
            "train_ids": [row.observation_id for row in split.train_rows],
            "test_ids": [row.observation_id for row in split.test_rows],
            "query_ids": [row.observation_id for row in queries],
            "train_groups": split.train_group_ids, "test_groups": split.test_group_ids,
            **_leakage_summary(split),
        }
    destination.mkdir(parents=True, exist_ok=True)
    save_sqlite_generic_index(index, panel_path)
    hashes = domain_hashes()
    manifest = {
        "schema_version": "1.1", "status": "frozen_before_retrieval_outcomes", "partition": partition,
        "source_path": str(source_path), "source_count": len(source.rows),
        "source_identity": _index_identity(source),
        "row_count": size, "positions_in_draw_order": positions,
        "prior_exclusions": exclusions, "skipped_prior_overlap_count": skipped,
        "prior_overlap_policy": "direct observation/reference/reaction/mapping token exclusion",
        "seed": seed, "test_fraction": test_fraction, "max_queries": max_queries,
        "protocol": panel_protocol(),
        "splits": splits, "code_definition_sha256": hashes,
        "panel_sha256": file_sha256(panel_path),
    }
    atomic_json(manifest_path, manifest)
    return manifest


def verified_panel(
    manifest_path: str | Path, records_path: str | Path, *, split_mode: str, train_ids: list[str],
    test_ids: list[str], query_ids: list[str], identity: dict[str, Any], top_k: int,
) -> dict[str, Any]:
    """Bind the scored queries, training rows, software and limits to a predeclared panel."""
    path = Path(manifest_path)
    manifest = json.loads(path.read_text("utf-8"))
    split = manifest.get("splits", {}).get(split_mode, {})
    protocol = manifest.get("protocol", {})
    if (manifest.get("status") != "frozen_before_retrieval_outcomes"
            or manifest.get("partition") not in {"development", "untouched"}
            or protocol != panel_protocol()
            or not manifest.get("source_identity")
            or manifest.get("panel_sha256") != file_sha256(Path(records_path))
            or identity_digest(manifest.get("code_definition_sha256")) != identity["code_definition_sha256"]
            or (train_ids, test_ids, query_ids) != (split.get("train_ids"), split.get("test_ids"), split.get("query_ids"))
            or protocol.get("no_tuning_after_outcomes") is not True or protocol.get("top_k") != top_k
            or identity["engine"] not in protocol.get("engines", [])
            or protocol.get("minimum_pool_size") != identity["minimum_pool_size"]
            or identity["retrieval_strategy"] != "hybrid"):
        raise ValueError("Evaluation inputs, chemistry definitions or settings differ from the frozen panel")
    return {"manifest_path": str(path.resolve()), "manifest_sha256": file_sha256(path), "panel_sha256": manifest["panel_sha256"],
            "source_identity": manifest["source_identity"], "partition": manifest["partition"],
            "protocol": protocol, "query_ids_sha256": identity_digest(query_ids),
            "prior_exclusions": manifest.get("prior_exclusions", [])}
