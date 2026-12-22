"""Build isolated condition and patent-route pilot snapshots from local sources."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
import gzip
import json
from pathlib import Path

from ..build import staged_index
from ..database import Database
from ..graphs import DATA, prepare
from ..sample import SOURCES, SOURCE_ROOT, Stratum, _digest, build_sample
from .literature import _seed_cache

INTERMEDIATE = SOURCE_ROOT.parent
DISPOSITIONS = INTERMEDIATE.parent / (
    "processed_datasets/curation/cbyd-v2026.11/routes/step_dispositions.jsonl.gz"
)


@dataclass(frozen=True)
class Source:
    """Local source stratum pinned to the migration manifest."""

    stratum: Stratum
    sha256: str
    rows: int


def _screened_ids(path: Path, expected_rows: int) -> frozenset[str]:
    """Reuse the curated CbyD structural disposition by observation ID."""
    seen = set()
    accepted = set()
    with gzip.open(path, "rb") as stream:
        for line in stream:
            row = json.loads(line)
            oid, disposition = row["observation_id"], row["disposition"]
            if not isinstance(oid, str) or not oid or oid in seen:
                raise ValueError(f"Invalid or duplicate observation ID in {path}")
            seen.add(oid)
            if disposition == "structural_precedent":
                accepted.add(oid)
            elif disposition not in {"quarantined", "source_lookup_only"}:
                raise ValueError(f"Unknown structural disposition in {path}: {disposition}")
    if len(seen) != expected_rows or not accepted:
        raise ValueError(f"CbyD structural disposition ledger has unexpected coverage: {path}")
    return frozenset(accepted)


def _sources(snapshot: str) -> tuple[Source, ...]:
    manifest = json.loads((INTERMEDIATE / "migration.manifest.json").read_bytes())
    compiled = {
        row.get("output_relative_path") or row.get("bundle_relative_path"): row["report"]
        for row in manifest["sources"]
        if row["category"] in {"single_step", "routes_and_single_step"}
    }

    def single(group: Stratum) -> Source:
        path = f"single_step/{group.path}"
        report = compiled[path]
        count = report["output_row_count"]
        return Source(replace(group, path=path, count=count), report["output_sha256"], count)

    def routes(corpus: str, bundle: str, *, screened: bool = False) -> Source:
        report = compiled[bundle]
        name = "route_steps.observations.jsonl.gz"
        count = report["counts"]["output_step_observations"]
        ids = _screened_ids(DISPOSITIONS, count) if screened else None
        stratum = Stratum(corpus, f"{bundle}/{name}", len(ids) if ids else count, ids)
        return Source(stratum, report["output_sha256"][name], count)

    if snapshot == "expanded-conditions":
        return (
            *(single(group) for group in SOURCES),
            routes("cbyd", "routes/cbyd/v2026.11", screened=True),
        )
    if snapshot == "patent-routes":
        return (routes("higher_level_original_route_steps", "routes/higher_level_retrosynthesis"),)
    raise ValueError(f"Unknown intermediate snapshot: {snapshot}")


def _freeze(folder: Path, sources: tuple[Source, ...]) -> dict:
    """Validate original inputs and reuse only a matching frozen sample."""
    for source in sources:
        if _digest(INTERMEDIATE / source.stratum.path) != source.sha256:
            raise ValueError(f"Source differs from migration manifest: {source.stratum.path}")
    manifest_path = folder / "sample_manifest.json"
    if manifest_path.exists() and (folder / "sample.jsonl.gz").is_file():
        manifest = json.loads(manifest_path.read_bytes())
    else:
        print(f"Freezing {sum(source.stratum.count for source in sources):,} source observations", flush=True)
        manifest = build_sample(INTERMEDIATE, folder, tuple(source.stratum for source in sources))
    for source, item in zip(sources, manifest["sources"], strict=True):
        group = source.stratum
        if (item["source"], item["path"], item["sha256"], item["source_count"],
                item["selected_count"], item.get("eligibility_sha256")) != (
            group.source, group.path, source.sha256, source.rows,
            group.count, group.eligibility_sha256,
        ):
            raise ValueError(f"Frozen sample provenance differs: {group.source}")
    if manifest["row_count"] != sum(source.stratum.count for source in sources):
        raise ValueError("Frozen sample total differs")
    if _digest(folder / "sample.jsonl.gz") != manifest["sha256"]:
        raise ValueError("Frozen sample checksum differs")
    return manifest


def make_index(snapshot: str, workers: int = 4) -> Path:
    """Build and publish one separate snapshot with exact original source bytes."""
    if workers < 1:
        raise ValueError("workers must be positive")
    sources = _sources(snapshot)
    folder = DATA / snapshot
    manifest = _freeze(folder, sources)
    index = folder / "precedents.sqlite"
    if index.exists():
        with Database(index) as db:
            if (db.metadata["sample_sha256"], int(db.metadata["rows"])) != (
                manifest["sha256"], manifest["row_count"],
            ):
                raise ValueError("Existing index does not match the sample")
        return index
    if snapshot == "expanded-conditions":
        _seed_cache(DATA / "full" / "graphs.sqlite", folder / "graphs.sqlite")
    sample, cache = folder / "sample.jsonl.gz", folder / "graphs.sqlite"
    # Source projection and graph analysis share the immutable sample but write
    # separate databases. Keep both active and publish only after both finish.
    with ThreadPoolExecutor(max_workers=1) as executor:
        graphs = executor.submit(prepare, sample, cache, workers)
        with staged_index(folder):
            graphs.result()
    return index


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", choices=("expanded-conditions", "patent-routes"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    print(make_index(args.snapshot, args.workers))
