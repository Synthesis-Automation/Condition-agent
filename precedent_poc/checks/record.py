"""Verify the comparison and archive a local scientific-workspace investigation."""

from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import closing
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import zlib

from .. import Database
from ..database import _display_name
from ..graphs import DATA
from ..sample import _digest
from .site_check import PANEL


def _coverage(data: Path, manifest: dict, sites: dict) -> dict:
    """Count unique observations across tasks, preserving graph and admission distinctions."""
    cas, multistage, cas_only = Counter(), 0, 0
    with closing(sqlite3.connect((data / "precedents.sqlite").as_uri() + "?mode=ro", uri=True)) as con:
        content = sha256()
        for blob, in con.execute("SELECT payload FROM originals ORDER BY n"):
            line = zlib.decompress(blob)
            content.update(line)
            row = json.loads(line)
            if row["source"]["corpus_id"] == "literature_reaction_dataset":
                conditions = row["conditions"]
                multistage += "UNSTRUCTURED_MULTISTAGE_CONDITIONS" in conditions["warnings"]
                ids = [i for c in conditions["components"] for i in c["identifiers"]]
                if ids and all(i["identifier_type"] == "cas" for i in ids):
                    cas_only += 1
                    cas.update(i["value"] for i in ids)
        if content.hexdigest() != manifest["content_sha256"]:
            raise ValueError("Archived source observations differ from the sample")
        counts = {table: con.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
                  for table in ("observations", "graphs", "molecules")}
    with closing(sqlite3.connect((data / "baseline.sqlite").as_uri() + "?mode=ro", uri=True)) as con:
        outside = {oid for oid, in con.execute("SELECT observation_id FROM membership WHERE position IS NULL")}
        procedure = {oid for oid, in con.execute("SELECT observation_id FROM membership WHERE has_procedure")}
    hits = defaultdict(set)
    per_case = Counter()
    seen = set()
    for line in (data / "sites_hits.jsonl").read_text("utf-8").splitlines():
        row = json.loads(line)
        oid, case = row["observation_id"], row["case_id"]
        if (case, oid) in seen or row["trusted"] != (oid not in outside):
            raise ValueError("Duplicate or inconsistent review hit")
        seen.add((case, oid))
        for level in row["levels"]:
            hits[level].add(oid)
            per_case[case, level] += 1
    for case, results in sites["cases"].items():
        if not results["identical_hits"] or any(
            per_case[case, k] != n for k, n in results["exhaustive"].items() if k != "pool"
        ):
            raise ValueError("Incomplete site evidence")

    by_source = defaultdict(Counter)
    with Database(data / "precedents.sqlite") as db:
        if (db.metadata["sample_sha256"] != manifest["sha256"]
                or db.metadata["chemistry"] != sites["chemistry"]):
            raise ValueError("Database does not match the evaluation")
        for row in db.reactions():
            by_source[row.source].update(
                rows=1, resolved=int(row.graph_status == "resolved"),
                missing_side=int(bool(row.missing_sides)), ingredients=int(bool(row.ingredients)),
                reference=int(bool(row.reference)),
            )
    displayed = {value for value in cas if _display_name("cas", value) != value}
    return {
        "schema_version": "precedent_coverage.v1", "sample_sha256": manifest["sha256"],
        "content_sha256": content.hexdigest(), "counts": counts, "by_source": by_source,
        "literature": {
            "unstructured_multistage": multistage, "cas_only": cas_only,
            "distinct_cas": len(cas), "mentions": cas.total(), "distinct_with_names": len(displayed),
            "mentions_with_names": sum(cas[v] for v in displayed),
        },
        "with_procedure": len(procedure), "outside_with_procedure": len(outside & procedure),
        "unique_across_panel": {
            level: {"rows": len(hits[level]), "outside": len(hits[level] & outside),
                    "outside_with_procedure": len(hits[level] & outside & procedure)}
            for level in ("local", "either_detail", "joint")
        },
    }


def record(data: Path = DATA) -> Path:
    """Pin one verified build and its development checks without copying the corpus."""
    from chem_coworker.scientific_workspace import InvestigationStore
    from chem_coworker.scientific_workspace.core.baseline import capture_baseline
    from condition_recommender.processed_release import resolve_processed_release

    data = data.resolve()
    reports = ["sample_manifest", "baseline", "audit", "sites"]
    sample, base, audit, sites = [json.loads((data / f"{name}.json").read_bytes()) for name in reports]
    release = resolve_processed_release()
    if (not audit["ok"] or audit["chemistry"] != sites["chemistry"]
            or not sites["baseline_release"] == base["release_id"] == release.manifest["release_id"]
            or not sites["panel_sha256"] == base["panel_sha256"] == _digest(PANEL)
            or not sample["sha256"] == _digest(data / "sample.jsonl.gz")
            or any(r["sample_sha256"] != sample["sha256"] for r in (base, audit, sites))):
        raise ValueError("Missing or inconsistent comparison")
    coverage = _coverage(data, sample, sites)
    (data / "coverage.json").write_text(json.dumps(coverage, indent=2) + "\n", encoding="utf-8")
    files = ("sample.jsonl.gz", "precedents.sqlite", "baseline.sqlite", "sites_hits.jsonl")
    paths = {name: data / name for name in files}
    paths.update(panel=PANEL, comparison_manifest=release.root / "manifest.json")
    baseline = capture_baseline(DATA.parents[1], paths, include_guidance=False)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    store = InvestigationStore.create(
        data / "investigations" / stamp,
        objective="Can a small read-only Python interface recover site-specific precedent evidence?",
        baseline=baseline, constraints=("Frozen development panel", "No experimental validation"),
    )
    for folder in (DATA.parent, DATA.parent / "checks"):
        for path in sorted(folder.glob("*.py")):
            store.attach_file(path, description="Pilot source and reproducible analysis")
    store.attach_file(PANEL, description="Pre-existing development questions and structural controls")
    for name in reports + ["coverage"]:
        store.attach_file(data / f"{name}.json", description=f"Pilot {name} evidence")
    store.note("review", f"All {len(audit['checks'])} index probes and {len(sites['cases'])} "
               "anchored comparisons agree with the corresponding scan.")
    store.note("limitation", "Graph and source matches do not establish condition efficacy. "
               "Candidate visits precede production qualification and ranking.")
    store.set_status("completed", "Offline pilot evidence and reproducibility checks complete.")
    store.events(verify_artifacts=True)
    return store.root


if __name__ == "__main__":
    print(record())
