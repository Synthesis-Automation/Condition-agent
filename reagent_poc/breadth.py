"""Compile a repeatable, usage-weighted curation queue from a published workbench.

This is a view over the active decisions. External references, unmatched names
and source fields never supply an accepted identity or a role.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
import json
from pathlib import Path
from typing import Iterable

from condition_registry import get_registry
from condition_registry.normalization import normalize_cas, normalize_smiles
from rdkit import rdBase

from .demand import _claims
from .pipeline import digest
from .record_coverage import replay_records
from .references import load_references, reference_key
from .role_coverage import build_role_coverage
from .workbench import ReviewBoard, USABLE_GRAPH_STATES

POLICY = Path(__file__).with_name("breadth.v1.json")
SCHEMA = "reagent_breadth.v1"


@dataclass(frozen=True)
class BreadthPolicy:
    """Select high-use groups per source field and those reused across parents."""

    target_percent: int
    minimum_parents: int
    excluded_fields: tuple[str, ...]

    @classmethod
    def load(cls, path: Path = POLICY) -> BreadthPolicy:
        """Validate the complete selection rule and its version."""
        data = json.loads(path.read_text(encoding="utf-8"))
        if (
            not isinstance(data, dict)
            or set(data) != {"schema_version", "target_percent", "minimum_parents", "excluded_fields"}
            or data["schema_version"] != "reagent_breadth_policy.v1"
            or type(data["target_percent"]) is not int
            or not 1 <= data["target_percent"] <= 100
            or type(data["minimum_parents"]) is not int
            or data["minimum_parents"] < 1
            or not isinstance(data["excluded_fields"], list)
            or not all(isinstance(s, str) and s == s.strip().casefold() for s in data["excluded_fields"])
            or len(set(data["excluded_fields"])) != len(data["excluded_fields"])
        ):
            raise ValueError("Invalid reagent breadth policy")
        return cls(
            data["target_percent"], data["minimum_parents"], tuple(data["excluded_fields"])
        )


def _selection(groups: list[dict], policy: BreadthPolicy) -> tuple[int, list[dict]]:
    """Include every tied group at the frequency boundary, then apply the reuse rule."""
    if not groups:
        return 0, []
    ordered = sorted(groups, key=lambda g: (-g["uses"], g["group_id"]))
    required = sum(g["uses"] for g in ordered) * policy.target_percent
    used = 0
    for group in ordered:
        cutoff = group["uses"]
        used += cutoff
        if used * 100 >= required:
            break
    return cutoff, [
        g for g in ordered
        if g["uses"] >= cutoff or g["parents"] >= policy.minimum_parents
    ]


def _evidence(board: ReviewBoard, status: str, row: dict) -> dict:
    """Surface the exact unsupported claim, never a suggestion from text similarity."""
    if (
        status != "review" or row["conflicts"] or row.get("reported_form")
        or row["warnings"] != ["UNCORROBORATED_IDENTIFIER"]
    ):
        return {}
    result = board.library.lookup(scope=row["mapping_scope"], **row["params"])
    if result.status != "review" or result.identity.warnings != ("UNCORROBORATED_IDENTIFIER",):
        return {}
    claims = result.identity.claims
    pools = [set(c.candidates) for c in claims if c.candidates]
    common = set.intersection(*pools) if pools else set()
    if len(common) != 1 or not any(not c.candidates for c in claims):
        return {}
    return {
        "candidate_only": next(iter(common)),
        "supported_by": sorted({c.kind for c in claims if c.candidates}),
        "unconfirmed": sorted({c.kind for c in claims if not c.candidates}),
    }


def _shared_graph(board: ReviewBoard, sid: str, references: dict[str, list[dict]]) -> dict:
    """Expose competing identities, including ones outside the selected source data."""
    entry = board.materials.get(sid, {})
    if entry.get("status") != "ambiguous_graph":
        return {}
    competitors = []
    for other in sorted(set(entry.get("candidates", ())) - {sid}):
        rival = get_registry().resolve_id(other).substance
        if not rival:
            raise ValueError(f"Unknown shared-graph candidate {other}")
        competitors.append({
            "substance_id": other, "name": rival.canonical_name, "cas": rival.cas,
            "primary_graph": normalize_smiles(rival.smiles or "") == entry["canonical_smiles"],
            "references": references.get(rival.cas or "", []),
        })
    return {"shared_graph": competitors}


def _detail(
    board: ReviewBoard, status: str, sid: str, row: dict, references: dict[str, list[dict]],
) -> dict:
    """Describe exactly one reported material, retaining all original identifiers."""
    registry = get_registry()
    sid = sid if status == "resolved" else ""
    material = registry.resolve_id(sid).substance if sid else None
    graph = board.materials.get(sid, {}).get("status", "")
    roles = sorted(c.role_id for c in material.roles) if material else []
    if not material:
        gap = "identity"
    elif graph not in USABLE_GRAPH_STATES:
        gap = "structure" if roles else "structure_and_role"
    else:
        gap = "" if roles else "role"
    raw = _claims(row)
    field = row["scope"], row["corpus"], row["role"]
    key = digest([field, raw])
    queries = {v.strip() for k, v in raw if k == "cas" and normalize_cas(v)}
    queries.update(
        v.strip().upper() for k, v in raw
        if k == "mfcd" and v.strip().isascii() and v.strip().upper().startswith("MFCD")
    )
    if material and material.cas:
        queries.add(material.cas)
    evidence = [ref for number in sorted(queries) for ref in references.get(number, ())]
    return {
        "group_id": key,
        "workbench_id": row["id"],
        "scope": field[0], "corpus": field[1], "field": field[2],
        "identifiers": [{"identifier_type": k, "value": v} for k, v in raw],
        "label": row["label"],
        "uses": row["occurrences"], "parents": row["parents"], "examples": row.get("examples", []),
        "status": status, "substance_id": sid,
        "name": material.canonical_name if material else "",
        "registry_smiles": material.smiles if material else None,
        "roles": roles, "graph_status": graph, "gap": gap,
        "warnings": sorted(row["warnings"]),
        "conflicts": row["conflicts"], "source_review": row.get("source_review"),
        "candidate_ids": sorted(row["candidate_ids"]),
        **{
            k: row[k] for k in ("component_ids", "bound_examples", "reported_form", "paired_name")
            if row.get(k)
        },
        "references": evidence,
        **_shared_graph(board, sid, references),
        **_evidence(board, status, row),
    }


def _counts(groups: Iterable[dict]) -> dict[str, int]:
    counts = Counter(dict.fromkeys((
        "groups", "uses", "resolved", "graph", "complete", "form_evidence", "form_only",
        "form_component_uses", "form_conflict_uses",
    ), 0))
    for group in groups:
        n = group["uses"]
        counts["groups"] += 1
        counts["uses"] += n
        counts["resolved"] += n * bool(group["substance_id"])
        counts["graph"] += n * (group["graph_status"] in USABLE_GRAPH_STATES)
        counts["complete"] += n * (not group["gap"])
        if group.get("reported_form"):
            form = group["reported_form"]
            counts["form_component_uses"] += n * bool(form.get("component_claims"))
            counts["form_conflict_uses"] += n * bool(form.get("conflicting_claims"))
            counts["form_evidence"] += n
            counts["form_only"] += n * (not group["substance_id"])
    return dict(counts)


def _undated(rows: list[dict]) -> list[dict]:
    return [{k: v for k, v in row.items() if k != "as_of"} for row in rows]


def _fingerprint(groups: list[dict]) -> str:
    """An extra occurrence, new example or date refresh alone does not reopen review."""
    records = []
    for group in groups:
        record = {
            k: v for k, v in group.items()
            if k not in {"uses", "parents", "examples", "workbench_id", "references"}
        }
        record["references"] = _undated(group["references"])
        if "shared_graph" in record:
            record["shared_graph"] = [
                dict(rival, references=_undated(rival["references"]))
                for rival in record["shared_graph"]
            ]
        if "reported_form" in record:
            record["reported_form"] = {
                k: v for k, v in record["reported_form"].items() if k != "definition_version"
            }
        if "bound_examples" in record:
            record["bound_examples"] = sorted(
                ({k: v for k, v in e.items() if k != "wells"} for e in record["bound_examples"]),
                key=digest,
            )
        records.append(record)
    return digest(records)


def _tasks(core: list[dict]) -> list[dict]:
    pending = defaultdict(list)
    for group in core:
        if group["gap"]:
            key = group["substance_id"] or group["group_id"]
            pending[key].append(group)
    tasks = []
    for key, items in pending.items():
        groups = sorted(items, key=lambda g: g["group_id"])
        tasks.append({
            "task_id": key, "fingerprint": _fingerprint(groups),
            "gap": groups[0]["gap"],
            "uses": sum(g["uses"] for g in groups),
            "max_parents": max(g["parents"] for g in groups),
            "groups": groups,
        })
    return sorted(tasks, key=lambda x: (-x["uses"], -x["max_parents"], x["task_id"]))


def _reference_audit(core: list[dict]) -> dict:
    """Keep adverse search evidence visible even for apparently complete materials.

    The same query may yield several different compounds. Flag the search for
    inspection without subtracting from completeness or selecting a winner.
    """
    comparisons = Counter()
    differences = Counter()
    checked, questions = [], []
    seen = set()
    for group in core:
        refs = group["references"]
        if not refs:
            continue
        checked.append(group)
        sid = group["substance_id"]
        for ref in refs:
            key = reference_key(ref), ref["source"], ref["record_id"]
            if key not in seen:
                comparisons[ref["comparison"]] += 1
                if difference := ref.get("graph_difference"):
                    differences[difference["kind"]] += 1
                seen.add(key)
        if not group["gap"] and any(
            r["comparison"] != "agrees" or r.get("graph_id") != sid for r in refs
        ):
            questions.append(group)
    return {
        "groups": len(checked),
        "uses": sum(g["uses"] for g in checked),
        "distinct_results": dict(sorted(comparisons.items())),
        "graph_differences": dict(sorted(differences.items())),
        "complete_groups_to_check": len(questions),
        "complete_uses_to_check": sum(g["uses"] for g in questions),
        "checks": sorted(questions, key=lambda g: (-g["uses"], g["group_id"])),
    }


def _previous(previous: dict | None) -> dict[str, str]:
    if previous is None:
        return {}
    if (
        not isinstance(previous, dict) or previous.get("schema_version") != SCHEMA
        or not isinstance(previous.get("tasks"), list)
    ):
        raise ValueError("Expected a prior reagent_breadth.v1 report")
    hashes = {}
    for task in previous["tasks"]:
        if (
            not isinstance(task, dict)
            or not isinstance(task.get("task_id"), str)
            or not task["task_id"]
            or task["task_id"] in hashes
            or not isinstance(task.get("groups"), list)
            or not task["groups"]
            or not all(_valid_group(g, task["task_id"]) for g in task["groups"])
            or len({g["group_id"] for g in task["groups"]}) != len(task["groups"])
            or task.get("fingerprint") != _fingerprint(task["groups"])
        ):
            raise ValueError("Invalid or repeated previous task")
        hashes[task["task_id"]] = task["fingerprint"]
    return hashes


def _valid_group(group: object, key: str) -> bool:
    """Validate a saved group before fingerprinting, even on an in-place refresh."""
    if not isinstance(group, dict):
        return False
    fields = ("scope", "corpus", "field")
    if (
        not all(isinstance(group.get(k), str) for k in fields)
        or not isinstance(group.get("substance_id"), str)
        or not isinstance(group.get("identifiers"), list) or not group["identifiers"]
        or not isinstance(group.get("references"), list)
        or not isinstance(group.get("reported_form", {}), dict)
        or not isinstance(group.get("bound_examples", []), list)
        or not isinstance(group.get("shared_graph", []), list)
        or not all(
            isinstance(r, dict) and isinstance(r.get("references"), list)
            and all(isinstance(ref, dict) for ref in r["references"])
            for r in group.get("shared_graph", [])
        )
        or not all(isinstance(e, dict) for e in group.get("bound_examples", []))
        or not all(isinstance(r, dict) for r in group["references"])
        or not all(
            isinstance(c, dict) and isinstance(c.get("identifier_type"), str)
            and isinstance(c.get("value"), str) for c in group["identifiers"]
        )
    ):
        return False
    expected = digest([tuple(group[k] for k in fields), _claims(group)])
    return group.get("group_id") == expected and (group["substance_id"] or expected) == key


def build_breadth(
    board: ReviewBoard,
    *,
    references: Path | None = None,
    previous: dict | None = None,
    policy_path: Path = POLICY,
    record_data: Path | None = None,
    roles: bool = False,
) -> dict:
    """Return all open tasks, field totals and evidence changes without writing decisions."""
    policy = BreadthPolicy.load(policy_path)
    old = _previous(previous)
    refs = load_references(references) if references else {}
    fields = defaultdict(list)
    excluded = Counter()
    seen = set()
    for status, sid, row in board.reported_groups():
        role = row["role"].strip().casefold()
        if role in policy.excluded_fields or status in {"missing", "control"}:
            excluded[role or "unspecified"] += row["occurrences"]
            continue
        entry = _detail(board, status, sid, row, refs)
        if entry["group_id"] in seen or any(
            type(entry[k]) is not int or entry[k] <= 0 for k in ("uses", "parents")
        ) or entry["parents"] > entry["uses"]:
            raise ValueError("Invalid counts or duplicated source group")
        seen.add(entry["group_id"])
        fields[row["scope"], row["corpus"], row["role"]].append(entry)
    selected, summaries = [], []
    for (scope, corpus, field), groups in sorted(fields.items()):
        cutoff, core = _selection(groups, policy)
        selected.extend(core)
        summaries.append({
            "scope": scope, "corpus": corpus, "field": field, "cutoff": cutoff,
            "all": _counts(groups), "core": _counts(core),
        })
    tasks = _tasks(selected)
    changes = {"new": [], "changed": [], "unchanged": []}
    by_gap = Counter()
    for task in tasks:
        key = task["task_id"]
        before = old.pop(key, None)
        change = "new" if before is None else (
            "unchanged" if before == task["fingerprint"] else "changed"
        )
        changes[change].append(key)
        by_gap[task["gap"]] += 1
    changes["left_queue"] = sorted(old)
    rules = {**asdict(policy), "excluded_fields": list(policy.excluded_fields)}
    eligible = [g for entries in fields.values() for g in entries]
    audit = _reference_audit(selected)
    report = {
        "schema_version": SCHEMA, "catalog_revision": board.revision,
        "demand_sha256": board.snapshot["demand_sha256"],
        "registry_version": board.library.registry_version,
        "rdkit_version": rdBase.rdkitVersion,
        "policy": rules, "policy_sha256": digest(rules),
        "reference_sha256": digest(refs),
        "sources": board.snapshot["sources"],
        "excluded_uses": dict(sorted(excluded.items())),
        "all": _counts(eligible),
        "core": _counts(selected), "fields": summaries,
        "task_counts": dict(sorted(by_gap.items())),
        "candidate_groups": sum("candidate_only" in g for g in selected),
        "with_reference": sum(bool(g["references"]) for g in selected if g["gap"]),
        "reference_audit": audit,
        "changes": changes, "tasks": tasks,
    }
    role_status = None
    if roles:
        coverage = build_role_coverage(eligible)
        report["role_coverage"] = coverage
        role_status = {d["group_id"]: d["status"] for d in coverage["decisions"]}
    if record_data is not None:
        report["record_coverage"] = replay_records(
            board.snapshot, eligible, tasks, audit["checks"], record_data,
            role_status=role_status,
        )
    return report
