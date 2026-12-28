"""Audit the source of every training link, retaining measurement types and gaps."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
from typing import Any

from condition_recommender.corpus_io import file_sha256
from condition_recommender.processed_release import resolve_processed_release

from .candidates import check_freeze
from .panel import save
from .support import TemplateSupport


def audit(folder: Path) -> dict[str, Any]:
    """Record catalog identities and outcomes separately from structural proximity."""
    check_freeze(folder)
    release = resolve_processed_release()
    if release.manifest["release_id"] != json.loads((folder / "inputs.json").read_bytes())["release"]:
        raise ValueError("Panel requires a different evidence release")
    db = TemplateSupport(release.root, support_db=folder / "support.sqlite3")
    evidence = json.loads((folder / "evidence.json").read_bytes())
    rows = {}
    types: Counter[str] = Counter()
    for r in db.observations():
        rid = r.reaction_id
        if (rid in rows or r.status != "resolved"
                or evidence[rid]["reference"] != (r.reference_id or "")):
            raise ValueError(f"Unresolved training observation {rid} ({r.status})")
        types.update(o["outcome_type"] for o in r.outcomes)
        rows[rid] = dict(source_transfer_blocked=r.source_transfer_blocked,
                         outcomes=r.outcomes, observation_id=r.observation_id,
                         source=r.source_dataset, citation=r.citation)
        if len(rows) % 5000 == 0:
            print(f"Checked {len(rows)} training assays", flush=True)
    if rows.keys() != evidence.keys():
        raise ValueError("Incomplete observation audit")
    save(folder / "assays.json", rows)
    report = {
        "observations": len(rows), "outcome_types": dict(types),
        "blocked": sum(bool(r["source_transfer_blocked"]) for r in rows.values()),
        "unknown": sum(not r["outcomes"] for r in rows.values()),
        "panel": file_sha256(folder / "freeze.json"),
        "sha256": file_sha256(folder / "assays.json"),
    }
    save(folder / "assay_audit.json", report)
    return report


def add_assays(folder: Path, evidence: dict[str, dict[str, Any]]) -> None:
    """Bind the matching transfer decisions and outcomes before comparison."""
    report = json.loads((folder / "assay_audit.json").read_bytes())
    path = folder / "assays.json"
    if (report["sha256"] != file_sha256(path)
            or report["panel"] != file_sha256(folder / "freeze.json")):
        raise ValueError("Assay audit input mismatch")
    rows = json.loads(path.read_bytes())
    if rows.keys() != evidence.keys():
        raise ValueError("Evidence and source observations differ")
    for rid, row in rows.items():
        evidence[rid].update(row)
