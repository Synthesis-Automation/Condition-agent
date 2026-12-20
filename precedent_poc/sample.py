"""Freeze an ID-hash sample of whole intermediate observations for the local pilot."""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import hashlib
import heapq
import json
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SOURCE_ROOT = ROOT.parent / "datasets" / "intermediate_datasets" / "single_step"
SEED = "precedent-poc-v1"
INPUT_SCHEMA = "source_observation.v1"


@dataclass(frozen=True)
class Stratum:
    """Source corpus, relative path and number of observations to keep."""

    source: str
    path: str
    count: int


SOURCES = (
    Stratum("literature_reaction_dataset",
            "reaction_dataset_from_rdf/original_dataset_combined_deduplicated.csv.observations.jsonl.gz",
            35_000),
    Stratum("uspto_condition_reactions_cleaned",
            "USPTO/USPTO_condition_reactions_cleaned.csv.observations.jsonl.gz", 10_000),
    Stratum("hitea", "HiTEA/8_SEPT_APPROVED_full_dataset.csv.observations.jsonl.gz", 5_000),
)


def _digest(path: Path) -> str:
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def _select(path: Path, group: Stratum) -> tuple[list[tuple[int, str, bytes]], dict]:
    """Keep only the k lowest ranked rows in memory. All source statuses participate."""
    if group.count < 1:
        raise ValueError("Source quotas must be positive")
    heap: list[tuple[int, str, bytes]] = []
    versions: set[tuple[str, str, str]] = set()
    total = 0
    digest = _digest(path)
    with gzip.open(path, "rb") as stream:
        for total, line in enumerate(stream, 1):
            record = json.loads(line)
            oid = record.get("observation_id")
            source = record.get("source", {})
            if (record.get("schema_version") != INPUT_SCHEMA
                    or source.get("corpus_id") != group.source
                    or not isinstance(oid, str) or not oid.strip()):
                raise ValueError(f"{path.name} line {total}: invalid schema, source or observation ID")
            versions.add((source["adapter_id"], source["adapter_version"], source["release_id"]))
            key = hashlib.sha256(f"{SEED}\0{oid}".encode("utf-8")).digest()
            item = (-int.from_bytes(key, "big"), oid, line)
            if len(heap) < group.count:
                heapq.heappush(heap, item)
            elif item > heap[0]:
                heapq.heapreplace(heap, item)
    if len(heap) != group.count:
        raise ValueError(f"{group.source} has {total} rows, expected at least {group.count}")
    if _digest(path) != digest:
        raise ValueError(f"Source changed while sampling {group.source}")
    return heap, {
        "source": group.source, "path": group.path, "sha256": digest,
        "source_count": total, "selected_count": len(heap),
        "versions": [{"adapter_id": a, "adapter_version": v, "release_id": r}
                     for a, v, r in sorted(versions)],
    }


def build_sample(
    source_root: Path = SOURCE_ROOT, output: Path = ROOT / "data",
    sources: tuple[Stratum, ...] = SOURCES,
) -> dict:
    """Write a reproducible snapshot without replacing different existing evidence."""
    if not sources or len({group.source for group in sources}) != len(sources):
        raise ValueError("Select distinct source corpora")
    selected: list[tuple[int, str, bytes]] = []
    provenance = []
    for group in sources:
        rows, metadata = _select(source_root / group.path, group)
        selected.extend(rows)
        provenance.append(metadata)
    if len({oid for _, oid, _ in selected}) != len(selected):
        raise ValueError("Duplicate observation ID in selected sample")

    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temp:
        sample = Path(temp) / "sample.jsonl.gz"
        manifest_path = Path(temp) / "sample_manifest.json"
        content = hashlib.sha256()
        with sample.open("wb") as file, gzip.GzipFile(
            filename="", fileobj=file, mode="wb", compresslevel=6, mtime=0,
        ) as writer:
            for _, _, row in sorted(selected, reverse=True):
                line = row if row.endswith(b"\n") else row + b"\n"
                content.update(line)
                writer.write(line)
        manifest = {
            "schema_version": "precedent_sample.v1", "source_schema": INPUT_SCHEMA,
            "seed": SEED, "selection": "Per-source bottom k by SHA-256(seed + NUL + observation_id), UTF-8",
            "sources": provenance, "row_count": len(selected), "sample": sample.name,
            "sha256": _digest(sample), "content_sha256": content.hexdigest(),
        }
        manifest_path.write_bytes((json.dumps(manifest, indent=2) + "\n").encode())
        for artifact in (sample, manifest_path):
            final = output / artifact.name
            if final.exists() and _digest(final) != _digest(artifact):
                raise FileExistsError(f"Different snapshot exists at {final}. Choose a new output directory.")
        for artifact in (sample, manifest_path):
            final = output / artifact.name
            if not final.exists():
                artifact.rename(final)
    return manifest


if __name__ == "__main__":
    result = build_sample()
    print(result["row_count"], result["sha256"])
