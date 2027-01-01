"""Build the offline demand index and freeze a panel before consulting suppliers."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
from typing import Any

from condition_registry import condition_registry_definition_versions, get_registry
from condition_registry.ionic_groups import ION_GROUP_VERSION
from condition_registry.material_forms import get_material_forms

from .audit import ligand_observation
from .graph_checks import identity_conflict
from .library import ROCHE_SCOPE, ReagentLibrary, source_marker
from .salt_demand import salt_recovery
from .salts import PARTITION_VERSION
from .suppliers import enrich_suppliers, product_proposals
from .verification import CHECK_VERSION, EVIDENCE, supplier_checks

HOME = Path(__file__).resolve().parents[1] / "results/ai_native/reagent_v02"
PROPOSALS = Path(__file__).with_name("proposals.v1.json")
BENCHMARK = Path(__file__).with_name("commercial_panel.v1.json")
SCHEMA = "reagent_workbench.v2"
PANEL_VERSION = "demand_panel.v1"
ROLE_QUOTA = 20


def encode(data: object) -> str:
    """Canonical JSON for reproducible publication and content keys."""
    return json.dumps(
        data, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":")
    )


def digest(data: object) -> str:
    """Fingerprint a versioned set of inputs, independent of dictionary order."""
    return hashlib.sha256(encode(data).encode()).hexdigest()


def benchmark_panel(demand_sha256: str, size: int) -> dict | None:
    """Reproduce the original cohort for the frozen preview and complete extractions."""
    data = json.loads(BENCHMARK.read_text("utf-8"))
    panel = data["panel"]
    if (
        panel["schema_version"] != PANEL_VERSION
        or panel["size"] != len(panel["members"])
        or data["panel_sha256"] != digest(panel)
        or not all(isinstance(s, str) and s for s in panel["members"].values())
    ):
        raise ValueError("Invalid benchmark panel")
    if demand_sha256 in (data["demand_sha256"], data["complete_demand_sha256"]) and panel["size"] == size:
        return panel
    return None


def reported_digest(demand: dict) -> str:
    """Keep the original benchmark membership independent of auxiliary hypotheses."""
    return digest({k: v for k, v in demand.items() if k != "ion_contexts"})


def resolve_demand(row: dict, library: ReagentLibrary) -> dict:
    """Keep the original claims together. A source column is never a role assignment."""
    claims = row["identifiers"]
    if not claims or not row["scope"] or row["occurrences"] < 1:
        raise ValueError(
            "A demand row requires its scope, occurrence count and identifiers"
        )
    args = {}
    unsupported = False
    for claim in claims:
        kind, value = claim["identifier_type"], claim["value"].strip()
        key = {"name": "query", "cas": "cas", "smiles": "smiles", "mfcd": "mfcd"}.get(
            kind
        )
        if not key or not value or args.get(key, value) != value:
            unsupported = True
        else:
            args[key] = value
    label = (
        args.get("query") or args.get("cas") or args.get("smiles") or claims[0]["value"]
    )
    scope = row["scope"]
    if scope == "expanded-conditions":
        scope += "/" + row["corpus"]
    result = {
        **row,
        "mapping_scope": scope,
        "role": row["role"] or "Unspecified",
        "label": label,
        "params": args,
        "substance_id": "",
        "candidate_ids": [],
        "component_ids": [],
        "conflicts": [],
        "warnings": [],
    }
    if unsupported:
        return dict(
            result,
            status="review",
            kind="identifier",
            warnings=["REPEATED_OR_UNSUPPORTED_IDENTIFIER"],
        )
    report = library.lookup(**args, scope=scope)
    if report.source_review:
        result["source_review"] = asdict(report.source_review)
    if report.reported_form:
        result["reported_form"] = asdict(report.reported_form)
    identity = report.identity
    if identity.paired_name:
        result["paired_name"] = asdict(identity.paired_name)
    conflicts = [
        asdict(e.product)
        for part in (report, *report.components)
        for e in part.listings
        if e.status == "conflict"
    ]
    for part in (report, *report.components):
        if "DISPUTED_REGISTRY_IDENTITY" in part.warnings:
            for item in part.alternatives:
                hold = identity_conflict(item.substance_id, item.name)
                if hold:
                    conflicts.append(hold)
    sid = identity.substance_id or ""
    notes = set(report.warnings + identity.warnings)
    bound = []
    if scope == ROCHE_SCOPE and report.status == "ambiguous":
        for catalyst, wells in row.get("co_reported_catalysts", {}).items():
            obs = ligand_observation(library.lookup(catalyst, scope=scope), report)
            if obs.status == "bound":
                bound.append(dict(asdict(obs), wells=wells))
    if len({p["bound_ligand_id"] for p in bound}) > 1:
        notes.add("DIFFERENT_BOUND_LIGANDS")
        kind = "conflict"
    elif conflicts:
        kind = "conflict"
    elif sid:
        kind = "product"
    elif report.status in {"components", "missing", "control"}:
        kind = "covered"
    elif (
        args.get("query")
        and not report.components
        and not report.reported_form
        and not report.listings
        and not {
            "CHARGED_FRAGMENT_CHECK_WHOLE_FORM",
            "SOURCE_GRAPH_REVIEW",
            "DISPUTED_REGISTRY_GRAPH",
            "INCOMPLETE_REGISTRY_GRAPH",
        }.intersection(report.warnings)
        and report.status in {"unresolved", "ambiguous", "review"}
        and any(c.kind == "name" for c in identity.claims)
        and not source_marker(row["scope"], label)
    ):
        kind = "name"
    else:
        kind = "identifier"
    return dict(
        result,
        status=report.status,
        kind=kind,
        substance_id=sid,
        candidate_ids=[c.substance_id for c in report.alternatives],
        component_ids=[p.identity.substance_id for p in report.components],
        conflicts=conflicts,
        warnings=sorted(notes),
        bound_examples=bound,
    )


def ranked_materials(rows: Iterable[dict]) -> list[dict]:
    """Interleave snapshots by distinct-parent support, independent of supplier hits.

    Within a snapshot take the best-supported mention of each material. Never
    sum ELN counts across aliases, or infer chemical roles from demand columns.
    """
    sources: dict[str, dict[str, tuple[int, int]]] = defaultdict(dict)
    for row in rows:
        sid = row["substance_id"]
        if not sid or row["status"] != "resolved":
            continue
        scope = sources[row["scope"]]
        scope[sid] = max(scope.get(sid, (0, 0)), (row["parents"], row["occurrences"]))
    order = {}
    for scope, entries in sorted(sources.items()):
        ids = sorted(entries, key=lambda x: (-entries[x][0], -entries[x][1], x))
        for rank, sid in enumerate(ids, 1):
            order.setdefault(sid, {})[scope] = rank
    ranked = []
    for sid, ranks in sorted(
        order.items(), key=lambda p: (min(p[1].values()), -len(p[1]), p[0])
    ):
        substance = get_registry().resolve_id(sid).substance
        ranked.append(
            {
                "substance_id": sid,
                "name": substance.canonical_name,
                "roles": sorted({r.role_id for r in substance.roles}),
                "ranks": ranks,
            }
        )
    return ranked


def freeze_panel(ranked: list[dict], size: int = 300) -> dict:
    """Balance common registered roles, then fill by demand without supplier selection."""
    if size < 1:
        raise ValueError("Select a positive panel size")
    selected: dict[str, str] = {}
    per_role: Counter[str] = Counter()
    for entry in ranked:
        if len(selected) == size:
            break
        roles = [role for role in entry["roles"] if per_role[role] < ROLE_QUOTA]
        if roles:
            role = min(roles, key=lambda k: (per_role[k], k))
            per_role[role] += 1
            selected[entry["substance_id"]] = role
    for entry in ranked:
        if len(selected) == size:
            break
        selected.setdefault(
            entry["substance_id"], (entry["roles"] or ["Unassigned"])[0]
        )
    return {
        "schema_version": PANEL_VERSION,
        "size": size,
        "role_quota": ROLE_QUOTA,
        "ranking_sha256": digest(ranked),
        "members": selected,
    }


def compile_catalog(
    demand: dict,
    *,
    panel: dict | None = None,
    size: int = 300,
    portfolio: Path | None = None,
    proposals: Path | None = None,
    evidence: Path = EVIDENCE,
    supplemental_ids: tuple[str, ...] = (),
) -> dict[str, Any]:
    """Resolve grouped claims, freeze evaluation membership, then join supplier leads."""
    if demand.get("schema_version") != "reagent_demand.v1" or not demand.get("rows"):
        raise ValueError("Expected a nonempty reagent_demand.v1 snapshot")
    library = ReagentLibrary()
    rows = [resolve_demand(row, library) for row in demand["rows"]]
    included = Counter()
    for row in rows:
        included[row["scope"]] += row["occurrences"]
    if any(
        scope not in demand["sources"] or n > demand["sources"][scope]["occurrences"]
        for scope, n in included.items()
    ):
        raise ValueError("Demand rows exceed source counts")
    salts = salt_recovery(demand, rows)
    ranked = ranked_materials(rows)
    if panel is None:
        panel = freeze_panel(ranked, size)
    if panel.get("schema_version") != PANEL_VERSION or not isinstance(
        panel.get("members"), dict
    ):
        raise ValueError("Invalid frozen panel")
    proposed = product_proposals(proposals) if proposals else []
    proposed_ids = sorted(
        {
            r["substance_id"]
            for r in proposed
            if r["status"] == "linked" and not r["collision"] and r["substance_id"]
        }
    )
    ids = list(
        dict.fromkeys(
            [r["substance_id"] for r in ranked]
            + sorted(panel["members"])
            + list(supplemental_ids)
            + proposed_ids
        )
    )
    suppliers = enrich_suppliers(ids, portfolio=portfolio)
    if suppliers["portfolio"]["status"] == "index_error":
        raise ValueError(
            "Supplier index unreadable. Check the source before publishing."
        )
    return {
        "schema_version": SCHEMA,
        "registry_version": library.registry_version,
        "product_version": library.product_version,
        "definition_sha256": definition_digest(),
        "demand_sha256": digest(demand),
        "reported_sha256": reported_digest(demand),
        "salt_recovery": salts,
        "salt_witnesses": demand["ion_contexts"]["matches"] if salts else {},
        "salt_partitions": demand["ion_contexts"]["partitions"] if salts else {},
        "sources": demand["sources"],
        "rows": rows,
        "ranked": ranked,
        "panel": panel,
        "suppliers": suppliers,
        "proposals": proposed,
        "supplier_checks": supplier_checks(proposed, suppliers["rows"], evidence)
        if proposed
        else [],
    }


def definition_digest() -> str:
    """Invalidate published evidence when a panel relationship or hold changes."""
    return digest(
        [
            ION_GROUP_VERSION, PARTITION_VERSION, CHECK_VERSION, get_material_forms().version,
            condition_registry_definition_versions()["paired_names.v1.json"],
        ]
        + [
            json.loads(Path(__file__).with_name(filename).read_text("utf-8"))
            for filename in (
                "graph_checks.v1.json",
                "pd_ligands.v1.json",
                "roche_labels.v1.json",
                "supplier_evidence.v1.json",
            )
        ]
    )
