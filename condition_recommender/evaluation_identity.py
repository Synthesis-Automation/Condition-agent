"""Comparable source, implementation and retrieval identities for review and evaluation."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Mapping
from rdkit import rdBase

from .corpus_io import file_sha256
from .generic_indexing import GenericReactionIndex
from .generic_retrieval import load_generic_retrieval_rules
from .recipe_ranking import load_generic_ranking_rules
from .shared_core_index import _index_identity
from .shared_core_retrieval import load_shared_retrieval_rules


def identity_digest(value: Any) -> str:
    """Identify a normalized JSON value independently of object field order."""
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def domain_hashes() -> dict[str, str]:
    """Hash the chemistry, registry and recommendation code and definitions used by a run."""
    root = Path(__file__).resolve().parents[1]
    return {
        path.relative_to(root).as_posix(): file_sha256(path)
        for package in ("reactive_taxonomy", "condition_registry", "condition_recommender")
        for path in sorted((root / package).rglob("*"))
        if path.suffix in {".py", ".json", ".jsonl"} and "__pycache__" not in path.parts
    }


def evaluation_identity(
    index: GenericReactionIndex, *, shared: bool, strategy: str = "hybrid",
    minimum_pool_size: int | None = None, ranking_weights: Mapping[str, float] | None = None,
) -> dict[str, Any]:
    """Identify the actual engine settings separately from the source index."""
    return {**retrieval_settings(shared=shared, strategy=strategy, minimum_pool_size=minimum_pool_size,
                                 ranking_weights=ranking_weights), "index_identity": _index_identity(index)}


def retrieval_settings(
    *, shared: bool = True, strategy: str = "hybrid", minimum_pool_size: int | None = None,
    ranking_weights: Mapping[str, float] | None = None,
) -> dict[str, Any]:
    """Resolve operational defaults before comparing evaluations across data partitions."""
    if minimum_pool_size is None:
        minimum_pool_size = (load_shared_retrieval_rules()["minimum_independent_support"] if shared
                             else load_generic_retrieval_rules()["minimum_pool_size"])
    ranking = load_generic_ranking_rules()
    defaults = ranking["evaluation_baseline_weights"].get(strategy, ranking["weights"])
    return {"schema_version": "recommendation_evaluation_identity.v1",
            "code_definition_sha256": identity_digest(domain_hashes()),
            "rdkit_version": rdBase.rdkitVersion,
            "engine": "shared_core" if shared else "baseline", "retrieval_strategy": strategy,
            "minimum_pool_size": minimum_pool_size, "ranking_weights": dict(ranking_weights or defaults)}
