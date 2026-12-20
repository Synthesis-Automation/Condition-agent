"""Audit a frozen paired trial against local evidence and masked condition reviews."""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from .. import Database, Observation
from .exhaustive import _LITERATURE
from .paired_reference import PANEL
from .site_check import DATA

OUT = DATA / "paired"
ARMS = ("base", "site")


def _hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _read(path: Path) -> dict:
    return json.loads(path.read_bytes())


def _records(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_bytes().splitlines() if line.strip()]


def _snapshot(db: Database) -> dict:
    """Reject drift between the paired trial, graph scan and opened database."""
    lock = _read(OUT / "lock.json")
    for path, digest in lock["hashes"].items():
        if _hash(DATA.parent / path) != digest:
            raise ValueError(f"Trial input changed: {path}")
    meta = _read(OUT / "reference.json")
    if (not meta["ok"] or db.metadata != meta["database"]
            or meta["panel_sha256"] != _hash(PANEL)
            or meta["hits_sha256"] != _hash(OUT / "reference_hits.jsonl")):
        raise ValueError("Reference snapshot mismatch")
    return lock["sessions"]


def _evidence(row: Observation) -> dict:
    """Keep condition evidence and source caveats. Omit trial and match metadata."""
    raw = row.raw
    source, conditions = raw["raw_fields"], raw["conditions"]
    # The scalar yield can describe only the first of several competing products.
    by_product = [{"smiles": outcome["metadata"]["product_smiles"],
                   "reported_pct": outcome["value"]}
                  for outcome in raw.get("outcomes", [])
                  if outcome["outcome_type"] == "reported_product_yield_pct"
                  and outcome.get("metadata", {}).get("product_smiles")]
    return {
        "reaction": row.reaction_smiles, "reference": row.reference,
        "ingredients": row.ingredients, "labels": row.ingredient_names,
        "stages": row.stage_count, "warnings": conditions["warnings"],
        "procedure": conditions["procedure_text"],
        "product_outcomes": by_product,
        **{k: source[k] for k in ("title", "notes", "temperature_c", "time_h")
           if source.get(k)},
    }


def _collect(db: Database) -> tuple[dict, list[dict], dict]:
    """Shuffle individual condition claims and resolve their full source IDs."""
    sessions = _snapshot(db)
    cases = _read(PANEL)["cases"]
    hits = {(r["case_id"], r["observation_id"]): r
            for r in _records(OUT / "reference_hits.jsonl")}
    runs, claims, seen = {}, [], set()
    for name, config in sessions.items():
        path = OUT / "sessions" / name
        results = _read(path / "result.json")
        arm = config["arm"]
        if set(results) != set(config["cases"]):
            raise ValueError(f"Wrong questions in {name}")
        events = _records(path / "events.jsonl")
        calls = Counter(e["call"] for e in events)
        if not events or (arm == "base" and calls["at_site"]):
            raise ValueError(f"Invalid event log for {name}")
        runs[name] = {**config, "calls": calls, "errors": sum("error" in e for e in events),
                      "result_sha256": _hash(path / "result.json")}
        for key in config["cases"]:
            leads = results[key]["leads"]
            if (key, arm) in seen or len(leads) > 5:
                raise ValueError(f"Unexpected repeated case or too many leads in {name}")
            seen.add((key, arm))
            for rank, lead in enumerate(leads, 1):
                claims.append((key, name, rank, lead["observation_id"], lead["system"]))
    if seen != {(k, a) for k in cases for a in ARMS}:
        raise ValueError("Incomplete paired study")
    Random(8173).shuffle(claims)
    packet, links = {}, []
    for i, (key, name, rank, oid, system) in enumerate(claims, 1):
        alias = f"P{i:02}"
        hit = hits.get((key, oid), {})
        try:
            row = db.get(oid)
        except KeyError:
            row = None
        source = _evidence(row) if row else {}
        if row and row.raw["observation_id"] != oid:
            raise ValueError(f"Observation ID mismatch in {alias}")
        packet[alias] = {"case": key, "target": cases[key]["reaction"],
                         "claim": system, "record": source}
        links.append({
            "alias": alias, "session": name, "case": key, "rank": rank, "id": oid,
            "valid": bool(row), "literature": bool(row and row.source == _LITERATURE
                                                   and row.reference.strip()),
            "graph_status": row.graph_status if row else None,
            "reference": source.get("reference", ""), "stages": source.get("stages"),
            "levels": hit.get("direct", []), "strict": bool(hit.get("strict")),
        })
    return packet, links, runs


def _counts(rows: list[dict], review: dict) -> dict:
    """Count evidence once per ID and diverse systems once per target and arm."""
    unique = {}
    for item in sorted(rows, key=lambda x: x["rank"]):
        unique.setdefault(item["id"], item)
    resolved = [r for r in unique.values() if r["valid"]]
    cited = [r for r in resolved if r["literature"]]
    local = [r for r in cited if "local" in r["levels"]]
    systems, usable = set(), []
    for row in local:
        judgment = review[row["alias"]]
        stage = judgment["stage"]
        if judgment["supported"] and (
            stage == "explicit" or (stage == "single" and row["stages"] == 1)
        ):
            systems.add(judgment["group"])
            usable.append(row)
    return {
        "selected": len(rows), "valid": len(resolved), "literature": len(cited),
        "references": len({r["reference"] for r in cited}),
        "single": sum(r["stages"] == 1 for r in cited),
        "strict": sum(r["strict"] for r in local), "local": len(local),
        "local_single": sum(r["stages"] == 1 for r in local),
        "detail": sum("either_detail" in r["levels"] for r in local),
        "joint": sum("joint" in r["levels"] for r in local),
        "supported": len(usable), "systems": len(systems),
        "supported_detail": sum("either_detail" in r["levels"] for r in usable),
    }


def _compare(runs: dict, links: list[dict], review: dict) -> dict:
    """Include abstentions and reject missing, extra or malformed masked decisions."""
    if set(review) != {r["alias"] for r in links}:
        raise ValueError("Incomplete or unexpected review keys")
    for alias, item in review.items():
        if (type(item["supported"]) is not bool
                or item["stage"] not in ("single", "explicit", "unclear")
                or not item["reason"].strip() or (item["supported"] and not item["group"].strip())):
            raise ValueError(f"Invalid condition review for {alias}")
    by_case, totals = {}, {arm: Counter() for arm in ARMS}
    for name, run in runs.items():
        arm = run["arm"]
        for key in run["cases"]:
            rows = [r for r in links if r["case"] == key and r["session"] == name]
            counts = _counts(rows, review)
            by_case.setdefault(key, {})[arm] = counts
            totals[arm].update(counts)
    delta = [v["site"]["systems"] - v["base"]["systems"] for v in by_case.values()]
    return {"cases": dict(sorted(by_case.items())), "totals": totals,
            "site_wins": sum(d > 0 for d in delta), "ties": delta.count(0),
            "site_losses": sum(d < 0 for d in delta)}


def main() -> None:
    """Freeze a masked packet on first run. Replay the saved reviews on later runs."""
    with Database() as db:
        packet, links, runs = _collect(db)
    path = OUT / "packet.json"
    payload = (json.dumps(packet, indent=2, ensure_ascii=False) + "\n").encode()
    if not path.exists():
        path.write_bytes(payload)
        print(f"Review {len(packet)} masked claims in {path}")
        return
    if path.read_bytes() != payload:
        raise ValueError("Evidence or claim changed since masking")
    results = {"schema_version": "paired_claims.v1", "packet_sha256": _hash(path),
               "sessions": runs, "links": links}
    for name in ("primary", "second"):
        review_path = OUT / f"{name}.json"
        report = _compare(runs, links, _read(review_path))
        results[name] = {**report, "review_sha256": _hash(review_path)}
        print(name, report["totals"], "wins / ties / losses",
              report["site_wins"], report["ties"], report["site_losses"])
    (OUT / "comparison.json").write_bytes((json.dumps(results, indent=2) + "\n").encode())


if __name__ == "__main__":
    main()
