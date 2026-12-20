"""Mask and score a frozen comparison of one versus up to two citations per proposal."""

from __future__ import annotations

from collections import Counter
import json
from random import Random

from .. import Database
from ..database import components
from .citation_sites import site_evidence
from .exhaustive import _LITERATURE
from .paired import _evidence, _hash, _read, _records
from .paired_reference import PANEL
from .site_check import DATA, _Question, _questions

OUT = DATA / "complement"
ARMS = ("one", "optional")
MOTIFS = ("aryl", "amine", "aryl_detail", "amine_detail")


def _frozen(db: Database) -> dict:
    lock = _read(OUT / "lock.json")
    if db.metadata != lock["database"]:
        raise ValueError("Database changed since assignment")
    for path, digest in lock["hashes"].items():
        if _hash(DATA.parent / path) != digest:
            raise ValueError(f"Trial input changed: {path}")
    return lock["sessions"]


def _identity(smiles: str) -> list:
    """Ignore atom maps, component order and the reagent field when detecting repeats."""
    sides = smiles.split(">")
    if len(sides) != 3:
        return []
    parts = [sorted(components(side)) for side in (sides[0], sides[2])]
    return parts if all(parts) else []


def _lookup(db: Database, question: _Question, oid: str) -> tuple[dict, dict]:
    """Resolve the full ID, keeping unavailable evidence visible and ineligible."""
    try:
        row = db.get(oid)
    except KeyError:
        return {}, {"id": oid, "literature": False, "sites": [], "identity": [],
                    "reference": "", "stages": None, "status": "missing"}
    if row.raw["observation_id"] != oid:
        raise ValueError(f"Source mismatch for {oid}")
    return _evidence(row), {
        "id": oid, "literature": row.source == _LITERATURE and bool(row.reference.strip()),
        "sites": site_evidence(row.graph, question), "status": row.graph_status,
        "reference": row.reference.strip(), "stages": row.stage_count,
        "identity": _identity(row.reaction_smiles) if row.graph_status == "resolved" else [],
    }


def _collect(db: Database) -> tuple[dict, dict, list, dict]:
    """Generate two separate packets, one hiding all cross-citation links."""
    sessions = _frozen(db)
    panel = _read(PANEL)
    questions = {q.key: q for q in _questions(panel)}
    proposals, runs, assigned = [], {}, set()
    for name, cfg in sessions.items():
        folder = OUT / "sessions" / name
        results = _read(folder / "result.json")
        events = _records(folder / "events.jsonl")
        if not events or set(results) != set(cfg["cases"]):
            raise ValueError(f"Invalid session {name}")
        runs[name] = {**cfg, "calls": Counter(e["call"] for e in events),
                      "errors": sum("error" in e for e in events),
                      "bytes": len(json.dumps(results, ensure_ascii=False,
                                              separators=(",", ":")).encode()),
                      "sha256": _hash(folder / "result.json")}
        for key in cfg["cases"]:
            leads = results[key]["leads"]
            if (key, cfg["arm"]) in assigned or len(leads) > 5:
                raise ValueError(f"Repeated case or excess proposals in {name}")
            assigned.add((key, cfg["arm"]))
            for rank, lead in enumerate(leads, 1):
                if not 1 <= len(lead["evidence"]) <= (1 if cfg["arm"] == "one" else 2):
                    raise ValueError(f"Citation budget exceeded or no citation in {name}")
                proposals.append((key, name, rank, lead))
    if assigned != {(k, a) for k in questions for a in ARMS}:
        raise ValueError("Incomplete paired trial")
    rng = Random(2998)
    rng.shuffle(proposals)
    individual, joint, links, claims = {}, {}, [], []
    for i, (key, name, rank, lead) in enumerate(proposals, 1):
        alias = f"L{i:02}"
        target = {"case": key, "target": panel["cases"][key]["reaction"]}
        joint[alias] = {**target, "system": lead["system"], "gap": lead["gap"], "sources": []}
        link = {"case": key, "session": name, "rank": rank, "alias": alias, "sources": []}
        for item in lead["evidence"]:
            record, source = _lookup(db, questions[key], item["observation_id"])
            claim = {"conditions": item["conditions"], "record": record}
            claims.append((source, {**target, **claim}))
            joint[alias]["sources"].append({**claim, "match": item["match"]})
            link["sources"].append(source)
        links.append(link)
    rng.shuffle(claims)
    for i, (source, claim) in enumerate(claims, 1):
        source["key"] = f"S{i:02}"
        individual[source["key"]] = claim
    return individual, joint, links, runs


def _supported(source: dict, judgment: dict) -> bool:
    """A pooled list alone cannot attribute a condition to a specific step."""
    return source["literature"] and judgment["supported"] and (
        judgment["stage"] == "explicit"
        or (judgment["stage"] == "single" and source["stages"] == 1)
    )


def _has(source: dict, tag: str) -> bool:
    return any(tag in site for site in source["sites"])


def _judge(link: dict, individual: dict, decision: dict) -> dict:
    """A second source may support another aspect but cannot merge into a joint hit."""
    first, *extra = link["sources"]
    primary = individual[first["key"]]
    eligible = _supported(first, primary) and decision["lead_ok"]
    local = _has(first, "local")
    result = {
        "local": local, "eligible": eligible, "first_supported": eligible and local,
        "group": primary["group"], "either_supported": eligible and local and decision["clean"],
        "pair": bool(extra), "compatible": False, "gain": False, "new_tags": [],
        "different_reference": False, "different_reaction": False, "same_group": False,
    }
    if extra:
        second, = extra
        secondary = individual[second["key"]]
        distinct = bool(first["id"] != second["id"] and first["identity"] and second["identity"]
                        and first["identity"] != second["identity"])
        same_group = primary["group"] == secondary["group"]
        # A record with conflicting site patterns cannot identify the particular
        # edit supporting the reviewer's rationale. Do not combine their tags.
        unambiguous = len(first["sites"]) == len(second["sites"]) == 1
        compatible = bool(eligible and distinct and _supported(second, secondary)
                          and unambiguous and same_group
                          and decision["same"] and decision["clean"])
        result.update(
            compatible=compatible, gain=compatible and decision["adds"],
            new_tags=[t for t in MOTIFS if unambiguous and _has(second, t) and not _has(first, t)],
            different_reference=first["reference"] != second["reference"],
            different_reaction=distinct, same_group=same_group,
            either_supported=result["either_supported"] or (compatible and _has(second, "local")),
        )
    return result


def _validate(links: list[dict], individual: dict, offers: dict) -> None:
    if (set(individual) != {r["key"] for link in links for r in link["sources"]}
            or set(offers) != {link["alias"] for link in links}):
        raise ValueError("Missing or unexpected review keys")
    for key, r in individual.items():
        if (type(r["supported"]) is not bool or not r["reason"].strip()
                or r["stage"] not in ("single", "explicit", "unclear")
                or (r["supported"] and not r["group"].strip())):
            raise ValueError(f"Invalid condition review {key}")
    for key, r in offers.items():
        if (any(type(r[k]) is not bool for k in ("lead_ok", "same", "adds", "clean"))
                or not r["reason"].strip()):
            raise ValueError(f"Invalid proposal review {key}")
    for link in links:
        r = offers[link["alias"]]
        if len(link["sources"]) == 1 and (r["same"] or r["adds"]):
            raise ValueError("A single citation cannot receive a pair assessment")


def _compare(runs: dict, links: list[dict], individual: dict, offers: dict) -> dict:
    """Count qualifying proposals and distinct primary groups within each target."""
    _validate(links, individual, offers)
    grades = {r["alias"]: _judge(r, individual, offers[r["alias"]]) for r in links}
    cases, totals = {}, {arm: Counter() for arm in ARMS}
    for name, run in runs.items():
        arm = run["arm"]
        for key in run["cases"]:
            items = [r for r in links if r["case"] == key and r["session"] == name]
            sources = [s for item in items for s in item["sources"]]
            rows = [grades[r["alias"]] for r in items]
            counts = {field: sum(r[field] for r in rows) for field in
                      ("local", "first_supported", "either_supported", "pair", "compatible", "gain")}
            counts.update(
                proposed=len(items), citations=len(sources),
                cited=sum(r["literature"] for r in sources),
                local_sources=sum(_has(r, "local") for r in sources),
                without_detail=sum(not (_has(r, "aryl_detail") or _has(r, "amine_detail"))
                                   for r in sources),
                pooled=sum((r["stages"] or 0) > 1 for r in sources),
                unresolved=sum(r["status"] != "resolved" for r in sources),
                gain_frozen=sum(r["gain"] and bool(r["new_tags"]) for r in rows),
                gain_reference=sum(r["gain"] and r["different_reference"] for r in rows),
                first_groups=len({r["group"] for r in rows if r["first_supported"]}),
                either_groups=len({r["group"] for r in rows if r["either_supported"]}),
                gain_groups=len({r["group"] for r in rows if r["gain"]}),
                joint=sum(any("aryl_detail" in s and "amine_detail" in s for s in r["sites"])
                          for r in sources),
            )
            cases.setdefault(key, {})[arm] = counts
            totals[arm].update(counts)
    return {"grades": grades, "cases": dict(sorted(cases.items())), "totals": totals}


def _encode(data: dict) -> bytes:
    return (json.dumps(data, ensure_ascii=False, indent=2) + "\n").encode()


def main() -> None:
    """Freeze packets first, then replay both proposal reviews against masked sources."""
    with Database() as db:
        individual, joint, links, runs = _collect(db)
    packets = {"sources.json": individual, "proposals.json": joint}
    create = all(not (OUT / f).exists() for f in packets)
    for name, data in packets.items():
        path = OUT / name
        if create:
            path.write_bytes(_encode(data))
        elif not path.exists() or path.read_bytes() != _encode(data):
            raise ValueError(f"Frozen packet drift: {name}")
    if create:
        print(f"Review {len(individual)} sources and {len(joint)} proposals.")
        return
    files = [*packets, "conditions.json", "primary.json", "second.json", "lock.json",
             "CONDITIONS.md", "PROPOSALS.md"]
    report = {"schema_version": "citation_trial.v1", "links": links, "runs": runs,
              "analysis": {name: _hash(PANEL.with_name(name)) for name in
                           ("citation_study.py", "citation_sites.py", "paired.py", "site_check.py")},
              "hashes": {name: _hash(OUT / name) for name in files}}
    for reviewer in ("primary", "second"):
        scores = _compare(runs, links, _read(OUT / "conditions.json"), _read(OUT / f"{reviewer}.json"))
        report[reviewer] = scores
        print(reviewer, scores["totals"])
    (OUT / "scores.json").write_bytes(_encode(report))


if __name__ == "__main__":
    main()
