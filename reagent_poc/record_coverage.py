"""Replay the source observations behind a breadth export, without estimating co-use.

Two tasks may block the same reaction. Count the record once only if fixing a
single task's selected groups would remove every outstanding gap on that record.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from statistics import mean

from .demand import SCOPES, Key, _claims, _roche, _snapshot
from .library import ROCHE_SCOPE
from .role_coverage import ROLE_OUTCOMES
from .source import DEFAULT_SOURCE
from .workbench import USABLE_GRAPH_STATES


@dataclass(frozen=True)
class _Material:
    resolved: bool
    graph: bool
    complete: bool
    flagged_group: bool
    flagged_identity: bool
    task_id: str | None
    role_status: str | None


@dataclass
class _RecordRoles:
    """Partition complete observations without counting repeated problems twice."""

    assigned: int = 0
    ambiguous_only: int = 0
    conflicting_only: int = 0
    ambiguous_and_conflicting: int = 0
    sole_supported: int = 0
    assigned_without_flagged_identities: int = 0

    def observe(self, items: list[_Material], flagged: bool) -> None:
        statuses = {item.role_status for item in items}
        if "ambiguous" in statuses and "conflicting" in statuses:
            self.ambiguous_and_conflicting += 1
        elif "ambiguous" in statuses:
            self.ambiguous_only += 1
        elif "conflicting" in statuses:
            self.conflicting_only += 1
        else:
            self.assigned += 1
            self.sole_supported += statuses == {"sole_supported"}
            self.assigned_without_flagged_identities += not flagged


@dataclass
class _Counts:
    observations: int = 0
    eligible: int = 0
    resolved: int = 0
    graph: int = 0
    complete: int = 0
    without_flagged_groups: int = 0
    without_flagged_identities: int = 0
    single_task: int = 0
    multiple_tasks: int = 0
    outside_core: int = 0
    parents: Counter[tuple[str, str]] = field(default_factory=Counter)
    successes: Counter[tuple[str, str]] = field(default_factory=Counter)
    roles: _RecordRoles = field(default_factory=_RecordRoles)

    def totals(self) -> dict[str, int]:
        return {
            "observations": self.observations,
            "eligible": self.eligible,
            "parents": len(self.parents),
            "resolved": self.resolved,
            "graph": self.graph,
            "complete": self.complete,
            "without_flagged_groups": self.without_flagged_groups,
            "without_flagged_identities": self.without_flagged_identities,
            "single_task": self.single_task,
            "multiple_tasks": self.multiple_tasks,
            "outside_core": self.outside_core,
        }

    def equal_parent_rate(self) -> float | None:
        if not self.parents:
            return None
        return mean(self.successes[p] / n for p, n in self.parents.items())


class _Replay:
    """A read-only visitor over the exact type-preserving demand extractor."""

    def __init__(self, *, check_roles: bool) -> None:
        self.check_roles = check_roles
        self.materials: dict[Key, _Material] = {}
        self.by_corpus: dict[str, _Counts] = defaultdict(_Counts)
        self.affected: Counter[str] = Counter()
        self.standalone: Counter[str] = Counter()

    def observe(
        self, corpus: str, parent: tuple[str, str], observed: frozenset[Key],
    ) -> None:
        counts = self.by_corpus[corpus]
        counts.observations += 1
        items = [self.materials[k] for k in observed if k in self.materials]
        if not items:
            return
        counts.eligible += 1
        counts.parents[parent] += 1
        counts.resolved += all(item.resolved for item in items)
        counts.graph += all(item.graph for item in items)
        gaps = {item.task_id for item in items if not item.complete}
        if not gaps:
            counts.complete += 1
            counts.successes[parent] += 1
            counts.without_flagged_groups += not any(item.flagged_group for item in items)
            flagged = any(item.flagged_identity for item in items)
            counts.without_flagged_identities += not flagged
            if self.check_roles:
                counts.roles.observe(items, flagged)
            return
        self.affected.update(task for task in gaps if task is not None)
        if None in gaps:
            counts.outside_core += 1
        elif len(gaps) == 1:
            counts.single_task += 1
            self.standalone.update(task for task in gaps if task is not None)
        else:
            counts.multiple_tasks += 1


def _check_groups(expected: list[dict], actual: list[dict], scope: str) -> None:
    def index(rows: list[dict]) -> dict[Key, tuple[int, int]]:
        return {
            (r["corpus"], r["role"], _claims(r)): (r["occurrences"], r["parents"])
            for r in rows
        }

    groups = index(expected)
    if len(groups) != len(expected) or len(groups) != len(actual) or groups != index(actual):
        raise ValueError(f"Material groups differ from published demand for {scope}")


def replay_records(
    snapshot: dict,
    groups: list[dict],
    tasks: list[dict],
    checks: list[dict],
    data: Path,
    roche: Path = DEFAULT_SOURCE,
    *,
    role_status: dict[str, str] | None = None,
) -> dict:
    """Compare eligible observations and calculate disjoint review opportunities.

    Only scan through the last scope with eligible groups. Read earlier
    snapshots in the same order used to exclude overlapping observation IDs.
    Reject previews and changed snapshots rather than crediting missing inputs.
    """
    sources = snapshot["sources"]
    if role_status is not None and (
        set(role_status) != {g["group_id"] for g in groups if not g["gap"]}
        or not set(role_status.values()).issubset(ROLE_OUTCOMES)
    ):
        raise ValueError("Role decisions must cover exactly the complete material groups")
    for scope, metadata in sources.items():
        if "groups" not in metadata or metadata.get("returned_groups") != metadata["groups"]:
            raise ValueError(f"Record replay needs complete demand for {scope}")
    requested = {g["scope"] for g in groups}
    if not requested.issubset(sources) or requested.difference((ROCHE_SCOPE, *SCOPES)):
        raise ValueError("Record replay requires the original Roche or precedent sources")
    last = max((i for i, scope in enumerate(SCOPES) if scope in requested), default=-1)
    scopes = [ROCHE_SCOPE] if ROCHE_SCOPE in requested else []
    scopes.extend(SCOPES[:last + 1])
    task_ids = {
        g["group_id"]: task["task_id"] for task in tasks for g in task["groups"]
    }
    flagged = {g["group_id"] for g in checks}
    identities = {g["substance_id"] for g in checks}
    total: Counter[str] = Counter()
    role_totals: Counter[str] = Counter(asdict(_RecordRoles()))
    seen: set[str] = set()
    rows = []
    replay = _Replay(check_roles=role_status is not None)
    for scope in scopes:
        if scope not in sources:
            raise ValueError(f"Missing earlier scope {scope} for duplicate exclusion")
        expected = sources[scope]
        replay.materials.clear()
        replay.by_corpus.clear()
        for g in groups:
            if g["scope"] != scope:
                continue
            key = g["corpus"], g["field"], _claims(g)
            replay.materials[key] = _Material(
                resolved=bool(g["substance_id"]),
                graph=g["graph_status"] in USABLE_GRAPH_STATES,
                complete=not g["gap"],
                flagged_group=g["group_id"] in flagged,
                flagged_identity=g["substance_id"] in identities,
                task_id=task_ids.get(g["group_id"]),
                role_status=role_status.get(g["group_id"]) if role_status is not None else None,
            )
        if scope == ROCHE_SCOPE:
            actual, records = _roche(roche, visit=replay.observe)
        else:
            actual, records = _snapshot(
                data / scope / "precedents.sqlite", scope, None, seen, None, visit=replay.observe,
            )
        if actual != expected:
            raise ValueError(f"Source metadata or demand counts differ for {scope}")
        _check_groups([
            r for r in snapshot["rows"] if r["scope"] == scope and not r.get("supplemental")
        ], records, scope)
        for corpus, counts in sorted(replay.by_corpus.items()):
            total.update(counts.totals())
            row = {
                "scope": scope, "corpus": corpus, **counts.totals(),
                "equal_parent_complete": counts.equal_parent_rate(),
            }
            if role_status is not None:
                row["role_counts"] = asdict(counts.roles)
                role_totals.update(row["role_counts"])
            rows.append(row)
    priorities = [
        {
            "task_id": t["task_id"],
            "records_affected": replay.affected[t["task_id"]],
            "additional_if_resolved": replay.standalone[t["task_id"]],
        }
        for t in tasks
    ]
    return {
        "schema_version": "reagent_record_coverage.v1",
        "unit": "source observation or Roche well",
        "scopes": scopes,
        "totals": {**_Counts().totals(), **total},
        **({"role_counts": dict(role_totals)} if role_status is not None else {}),
        "corpora": rows,
        "priorities": sorted(priorities, key=lambda x: (
            -x["additional_if_resolved"], -x["records_affected"], x["task_id"],
        )),
    }
