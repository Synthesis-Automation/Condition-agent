"""Replay both development panels with the public site query and compare every ID."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from rdkit import Chem

from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

from .. import Database
from .site_check import DATA, PANEL, _Question, _questions

EXTRA = Path(__file__).with_name("cn_questions.json")
OUT = DATA / "followup"


def _smarts(question: _Question) -> str:
    """Map the predeclared anchors on copies, preserving the shared SMARTS cache."""
    def mark(i: int, labels: dict[int, int]) -> str:
        pattern = Chem.Mol(compile_smarts(question.patterns[i], validate=True))
        for index, label in labels.items():
            pattern.GetAtomWithIdx(index).SetAtomMapNum(label)
        return Chem.MolToSmarts(pattern)

    a, b = question.product_anchors[1]
    product = mark(1, {a: 1, b: 2})
    return f"{mark(0, {0: 1})}.{mark(2, {0: 2})}>>{product}"


def indexed(output: Path = OUT) -> dict:
    """Run real public queries and store hit IDs privately for independent inspection."""
    output.mkdir(parents=True, exist_ok=True)
    cases = {}
    hashes = {}
    with Database() as db:
        for path in (PANEL, EXTRA):
            raw = path.read_bytes()
            hashes[path.name] = sha256(raw).hexdigest()
            for q in _questions(json.loads(raw)):
                if q.key in cases:
                    raise ValueError("Repeated question")
                query = _smarts(q)
                start = perf_counter()
                pool = db.reactions(formed_bond=q.bond)
                matches = pool.at_site(query)
                elapsed = perf_counter() - start
                rows = list(matches)
                literature = [o for o in rows if o.source == "literature_reaction_dataset"]
                cases[q.key] = {
                    "smarts": query, "pool": len(pool), "seconds": round(elapsed, 3),
                    "hits": len(matches), "ids": [o.observation_id for o in rows],
                    "literature": len(literature),
                    "single_stage_literature": sum(o.stage_count == 1 for o in literature),
                    "reference_texts": len({o.reference for o in literature if o.reference}),
                }
                print(q.key, len(rows), len(literature), f"{elapsed:.2f}s", flush=True)
        result = {"schema_version": "site_access.v1", "database": db.metadata,
                  "panels": hashes, "cases": cases}
    (output / "indexed.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def compare(output: Path = OUT) -> dict:
    """Fail if any query returns a missing, extra or duplicate observation ID."""
    result = json.loads((output / "indexed.json").read_bytes())
    if result["panels"] != {p.name: sha256(p.read_bytes()).hexdigest() for p in (PANEL, EXTRA)}:
        raise ValueError("The indexed panel changed")
    lines = (output / "reference_hits.jsonl").read_bytes()
    reference = json.loads((output / "reference.json").read_bytes())
    if (reference["hits_sha256"] != sha256(lines).hexdigest()
            or reference["panel_sha256"] != result["panels"][PANEL.name]
            or reference["cn_panel_sha256"] != result["panels"][EXTRA.name]
            or any(reference[k] != result["database"][k] for k in ("sample_sha256", "chemistry"))
            or reference["observations"] != int(result["database"]["rows"])
            or reference["cases"].keys() != result["cases"].keys()):
        raise ValueError("Reference inputs differ from indexed run")
    expected = {key: {} for key in result["cases"]}
    for line in lines.splitlines():
        record = json.loads(line)
        key, oid = record["case_id"], record["observation_id"]
        if oid in expected[key] or "local" not in record["direct"]:
            raise ValueError("Invalid reference hit")
        expected[key][oid] = record
    counts = {}
    for key, case in result["cases"].items():
        ids, truth = set(case["ids"]), expected[key]
        if (len(truth) != reference["cases"][key]["direct"]["local"]
                or case["hits"] != len(case["ids"])):
            raise ValueError("Incomplete hit list")
        records = list(truth.values())
        counts[key] = {
            "strict": sum("local" in x["strict"] for x in records),
            "direct": len(truth), "indexed": len(ids),
            "detail": sum("either_detail" in x["direct"] for x in records),
            "joint": sum("joint" in x["direct"] for x in records),
            "literature": case["literature"], "single_stage_literature": case["single_stage_literature"],
            "missing": sorted(truth.keys() - ids), "extra": sorted(ids - truth.keys()),
            "duplicates": len(case["ids"]) - len(ids),
        }
    valid = all(not (v["missing"] or v["extra"] or v["duplicates"]) for v in counts.values())
    report = {"schema_version": "site_access_check.v1", "ok": valid, "cases": counts,
              "database": result["database"], "reference_hits_sha256": sha256(lines).hexdigest(),
              "panels": result["panels"]}
    (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if not valid:
        raise ValueError("Site ID mismatch. See comparison.json.")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-only", action="store_true")
    parser.add_argument("--query-only", action="store_true")
    args = parser.parse_args()
    if not args.compare_only:
        indexed()
    if not args.query_only:
        print("Exact ID agreement:", compare()["ok"])
