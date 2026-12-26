"""Reproducible demand and identity audit for the pinned Roche screen."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from .library import ROCHE_SCOPE, ReagentLibrary, ReagentReport
from .source import DEFAULT_SOURCE, SOURCE_SHA256, read_source


FIELDS = ("Catalyst", "Ligand", "Base", "Solvent", "Coupling Reagent", "Additive")


@dataclass(frozen=True)
class LigandObservation:
    """Association between co-reported labels, independent of free-ligand dosing."""

    catalyst: str
    ligand: str
    status: str
    bound_ligand_id: str | None = None
    evidence: str | None = None


def ligand_observation(
    catalyst: ReagentReport,
    ligand: ReagentReport,
) -> LigandObservation:
    """Use a unique exact complex to interpret a ligand within one row only."""
    labels = (catalyst.query, ligand.query)
    if not catalyst.substance:
        return LigandObservation(*labels, "unknown")
    forms = [
        f
        for f in catalyst.bound_forms
        if f.substance_id == catalyst.substance.substance_id and f.ligand_id
    ]
    ids = {f.ligand_id for f in forms}
    if len(ids) != 1 or ligand.status not in {"resolved", "ambiguous"}:
        return LigandObservation(*labels, "unknown")
    expected = forms[0]
    supplied = (
        (ligand.identity.substance_id,)
        if ligand.identity.substance_id
        else ligand.identity.candidates
    )
    if expected.ligand_id not in supplied:
        return LigandObservation(*labels, "conflict", evidence=expected.source)
    return LigandObservation(*labels, "bound", expected.ligand_id, expected.source)


def audit_roche(
    library: ReagentLibrary,
    path: Path = DEFAULT_SOURCE,
) -> dict:
    """Count complete name matches, mixtures and product evidence separately."""
    table = read_source(path)
    elns = table["ELN_ID"].to_pylist()
    reports: dict[str, ReagentReport] = {}

    def lookup(label: str) -> ReagentReport:
        if label not in reports:
            reports[label] = library.lookup(label, scope=ROCHE_SCOPE)
        return reports[label]

    rows = []
    summary = {}
    for field in FIELDS:
        counts = Counter()
        experiments = defaultdict(set)
        for value, eln in zip(table[field].to_pylist(), elns, strict=True):
            name = (value or "").strip()
            if not name or name.casefold() == "no ligand":
                continue
            counts[name] += 1
            experiments[name].add(eln)
        total = sum(counts.values())
        cumulative = 0
        statuses = Counter()
        linked = 0
        for name in sorted(counts, key=lambda x: (-counts[x], x)):
            report = lookup(name)
            n = counts[name]
            statuses[report.status] += n
            confirmed = [
                (e.product.supplier, e.product.code)
                for e in report.listings
                if e.status == "linked"
                and report.substance
                and e.substance_id == report.substance.substance_id
            ]
            if confirmed:
                linked += n
            rows.append(
                {
                    "field": field,
                    "raw_label": name,
                    "occurrences": n,
                    "elns": len(experiments[name]),
                    "priority": cumulative * 10 < total * 9,
                    "status": report.status,
                    "substance_id": report.identity.substance_id,
                    "canonical_name": report.substance.name
                    if report.substance
                    else None,
                    "components": [c.identity.substance_id for c in report.components],
                    "component_labels": [c.query for c in report.components],
                    "candidate_ids": report.identity.candidates
                    if not report.substance
                    else (),
                    "suggestion_ids": report.identity.suggestions,
                    "linked_products": confirmed,
                    "conflicts": [
                        e.product.url for e in report.listings if e.status == "conflict"
                    ],
                    "warnings": report.identity.warnings + report.warnings,
                    "needs_review": report.status
                    not in {"resolved", "components", "missing", "control"}
                    or "PRODUCT_CONFLICT" in report.warnings,
                }
            )
            cumulative += n
        summary[field] = {
            "labels": len(counts),
            "occurrences": total,
            "status_counts": dict(sorted(statuses.items())),
            "resolved_pct": round(100 * statuses["resolved"] / total, 2),
            "linked_product_occurrences": linked,
        }
    pairs = Counter(zip(table["Catalyst"].to_pylist(), table["Ligand"].to_pylist()))
    observations = []
    for (catalyst, ligand), count in pairs.items():
        if not catalyst or not ligand:
            continue
        obs = ligand_observation(lookup(catalyst.strip()), lookup(ligand.strip()))
        if obs.status != "unknown":
            observations.append(
                {
                    "catalyst": catalyst,
                    "ligand": ligand,
                    "wells": count,
                    "status": obs.status,
                    "bound_ligand_id": obs.bound_ligand_id,
                    "evidence": obs.evidence,
                }
            )
    return {
        "schema_version": "reagent_audit.v1",
        "scope": ROCHE_SCOPE,
        "source_sha256": SOURCE_SHA256,
        "registry_version": library.registry_version,
        "product_version": library.product_version,
        "reviews_version": library.reviews_version,
        "wells": table.num_rows,
        "experiments": len(set(elns)),
        "fields": summary,
        "rows": rows,
        "ligand_observations": observations,
    }
