"""Check raw content, nested literature membership and short references for both snapshots."""

from __future__ import annotations

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import zlib

from .. import Database
from ..sample import _digest
from .exhaustive import _LITERATURE
from .scale import OUT
from .site_check import DATA


def _check(db: Database, folder: Path, other: Database, prior: dict[str, bytes] | None) -> tuple[dict, dict]:
    manifest = json.loads((folder / "sample_manifest.json").read_bytes())
    sample = folder / "sample.jsonl.gz"
    if _digest(sample) != db.metadata["sample_sha256"] or manifest["sha256"] != db.metadata["sample_sha256"]:
        raise ValueError("Database sample mismatch")
    rows = db.reactions()
    if len(rows) != manifest["row_count"]:
        raise ValueError("Row count mismatch")
    digest = sha256()
    literature, refs = {}, set()
    counts = Counter()
    payloads = db._con.execute("SELECT payload FROM originals ORDER BY n")
    with gzip.open(sample, "rb") as stream:
        for record, (stored,), line in zip(rows, payloads, stream, strict=True):
            if line != zlib.decompress(stored):
                raise ValueError("Stored source bytes changed")
            digest.update(line)
            if record.source != _LITERATURE:
                continue
            oid = record.observation_id
            if json.loads(line)["observation_id"] != oid or oid in literature:
                raise ValueError("Unstable source ID")
            literature[oid] = sha256(line).digest()
            if record.ref in refs or db.get(record.ref).observation_id != oid:
                raise ValueError("Unstable short reference")
            refs.add(record.ref)
            if prior is None:
                try:
                    other.get(record.ref)
                except KeyError:
                    pass
                else:
                    raise ValueError("Cross-snapshot reference accepted")
            counts[record.graph_status] += 1
            counts["with_reference"] += bool(record.reference.strip())
            counts["with_conditions"] += bool(record.ingredients)
            counts["with_reference_and_single_stage"] += bool(record.reference.strip()) and record.stage_count == 1
    if digest.hexdigest() != manifest["content_sha256"]:
        raise ValueError("Content hash mismatch")
    if prior is not None and not prior.items() <= literature.items():
        raise ValueError("Existing source observations lost or changed")
    return {"sample": db.metadata, "content_sha256": digest.hexdigest(), "records": len(literature),
            "short_refs": len(refs), "bytes": (folder / "precedents.sqlite").stat().st_size,
            **counts}, literature


def verify() -> dict:
    """Compare every original payload, ID, compact locator and prior literature record."""
    with Database() as small, Database(OUT / "precedents.sqlite") as large:
        before, prior = _check(small, DATA, large, None)
        after, current = _check(large, OUT, small, prior)
        if len(prior) != 35_000 or len(current) != 100_000 or len(current) != len(large.reactions()):
            raise ValueError("Wrong literature sample sizes")
        return {"schema_version": "scale_integrity.v1", "small": before, "large": after,
                "identical_records": len(prior), "cross_sample_rejections": len(prior)}


if __name__ == "__main__":
    report = verify()
    (OUT / "integrity.json").write_text(json.dumps(report, indent=2) + "\n", "utf-8")
    print(report)
