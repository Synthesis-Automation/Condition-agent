"""Compare an exhaustive graph scan with site retrieval for the paired C–N panel."""

from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .. import Database
from .exhaustive import _Hit, _LITERATURE, _scan, _summary
from .partner_check import _direct
from .site_access import _smarts
from .site_check import DATA, LEVELS, _Question, _questions

PANEL = Path(__file__).with_name("paired_questions.json")


def _case(db: Database, question: _Question, hits: dict[str, _Hit]) -> dict:
    """Check ID sets, counting declared single-stage literature separately in each arm."""
    expected = {level: {oid for oid, hit in hits.items() if level in hit.direct}
                for level in LEVELS}
    literature = {oid for oid, hit in hits.items() if hit.source == _LITERATURE}
    single = {oid for oid in literature if db.get(oid).stage_count == 1}
    expected.update(literature=literature, single_stage_literature=single)

    query = _smarts(question)
    matches = db.reactions(formed_bond=question.bond).at_site(query)
    indexed = {key: set() for key in expected}
    for row in matches:
        oid = row.observation_id
        if oid in indexed["local"]:
            raise ValueError(f"{question.key} duplicate indexed observation {oid}")
        indexed["local"].add(oid)
        # Two separate at_site queries could match different edits in the same row.
        # Check the extra motifs together at each oriented bond of a retrieved graph.
        for level in _direct(row.graph, question) - {"local"}:
            indexed[level].add(oid)
        if row.source == _LITERATURE:
            indexed["literature"].add(oid)
            if row.stage_count == 1:
                indexed["single_stage_literature"].add(oid)

    for key, ids in expected.items():
        if ids != indexed[key]:
            raise ValueError(f"{question.key} {key} mismatch: missing {sorted(ids - indexed[key])}, "
                             f"extra {sorted(indexed[key] - ids)}")
    return {
        **{arm: _summary(hits, arm) for arm in ("strict", "direct", "additional")},
        "literature": len(literature), "single_stage_literature": len(single),
        "smarts": query, "indexed": {key: len(ids) for key, ids in indexed.items()},
        "parity": True,
    }


def evaluate(db: Database, data: Path = DATA, panel: Path = PANEL) -> dict:
    """Write the two paired-study evidence files only after all ID comparisons pass."""
    raw = panel.read_bytes()
    questions = _questions(json.loads(raw))
    if not questions or any(q.bond != "C-N" for q in questions):
        raise ValueError("Expected C–N questions")
    counts, hits = _scan(db.reactions(), questions)
    if counts["observations"] != int(db.metadata["rows"]):
        raise ValueError("Incomplete observation scan")
    cases = {q.key: _case(db, q, hits[q.key]) for q in questions}
    lines = [
        json.dumps({"case_id": key, "observation_id": oid, "source": r.source,
                    "direct": r.direct, "strict": r.strict}, separators=(",", ":")) + "\n"
        for key, bucket in hits.items() for oid, r in sorted(bucket.items())
    ]
    payload = "".join(lines).encode()
    summary = {
        "schema_version": "paired_reference.v1", "database": db.metadata, **counts,
        "sample_sha256": db.metadata["sample_sha256"], "chemistry": db.metadata["chemistry"],
        "panel_sha256": sha256(raw).hexdigest(), "hits_sha256": sha256(payload).hexdigest(),
        "question_observation_hits": len(lines), "cases": cases, "ok": True,
    }
    output = data / "paired"
    output.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output) as temp:
        records, report = Path(temp) / "reference_hits.jsonl", Path(temp) / "reference.json"
        records.write_bytes(payload)
        report.write_bytes((json.dumps(summary, indent=2, sort_keys=True) + "\n").encode())
        records.replace(output / records.name)
        report.replace(output / report.name)
    return summary


if __name__ == "__main__":
    with Database() as database:
        result = evaluate(database)
    print(result["observations"], "observations, all indexed ID sets match")
    print("case strict local literature single-stage-literature either-detail joint")
    for case, values in result["cases"].items():
        print(case, values["strict"]["local"], values["direct"]["local"], values["literature"],
              values["single_stage_literature"], values["direct"]["either_detail"],
              values["direct"]["joint"])
