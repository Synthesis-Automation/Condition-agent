"""Review a proposed reaction or every realization in a recorded disconnection."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.adapters.step_selection import _call
from condition_recommender.processed_catalog import ProcessedCatalog

from .assessment import POLICY, ScopeReview
from .priority import review_order

LABELS = {
    "direct_positive": "Measured yield reached the review cutoff",
    "direct_caution": "Check low, zero or conflicting direct readings",
    "direct_other": "Direct records without a qualifying yield",
    "both_sides": "Both partners tested separately in a shared protocol",
    "one_side": "Repeated analogue support, no qualifying shared protocol",
    "analogue_caution": "Comparable analogues include adverse readings",
    "unknown": "Insufficient comparable evidence",
    "unresolved": "Outside verified single-join transfer",
}


def _enrich(result: dict, catalog: ProcessedCatalog) -> None:
    def hydrate(row: dict) -> None:
        if row["measure"] != "reported_yield_pct":
            return
        obs = catalog.observation(
            row["ids"][0],
            fields=[
                "resolved_recipe_id",
                "reference_identity",
                "condition_resolution",
                "time_h",
                "temperature_c",
            ],
        )
        if obs["resolved_recipe_id"] != row["recipe"]:
            raise ValueError("Recipe does not match the stored observation")
        row["components"] = [
            {k: c.get(k) for k in ("canonical_name", "substance_id", "raw_identifier")}
            for c in obs["condition_resolution"]["components"]
        ]
        row["description"] = " · ".join(
            c["canonical_name"]
            if c.get("canonical_name") and "?" not in c["canonical_name"]
            else c.get("substance_id") or c.get("raw_identifier") or "unresolved"
            for c in row["components"]
        )
        row["citation"] = (obs.get("reference_identity") or {}).get("normalized_citation")
        row["time_h"] = obs.get("time_h")
        row["temperature_c"] = obs.get("temperature_c")

    for row in result["exact"]["observations"]:
        hydrate(row)
    for row in result["other_sites"]:
        hydrate(row)
    for axis in result["axes"]:
        for row in axis["same_protocol_controls"]:
            hydrate(row)
        for examples in axis["examples"].values():
            for row in examples:
                hydrate(row)
        if axis["matched_contrast"]:
            for row in axis["matched_contrast"].values():
                hydrate(row)


def _header(db: ScopeReview, catalog: ProcessedCatalog | None) -> dict:
    if catalog and catalog.catalog_id != db.metadata["catalog_id"]:
        raise ValueError("Catalog release does not match the scope snapshot")
    return dict(
        schema="step_scope_review.v1",
        policy=asdict(POLICY),
        snapshot={k: v for k, v in db.metadata.items() if k != "aryl_cn_association"},
        notice="Development review only. Experimental ranks do not change search order. "
        "Analogue readings belong to their own substrates and protocols.",
    )


def review_saved(
    db: ScopeReview,
    workspace: ScientificWorkspace,
    reference: str,
    *,
    recipe: str | None = None,
    catalog: ProcessedCatalog | None = None,
) -> dict:
    """Retain every saved representative, alternate and displaced strategy with its IDs."""
    payload = _call(workspace.store, reference, {"disconnect_target"})
    result = payload["result"]
    if not result.get("valid"):
        raise ValueError("Cannot review an invalid search")
    report = dict(
        _header(db, catalog),
        source_ref=reference,
        search_warnings=result.get("warnings", []),
        library=result.get("library_path"),
        selected_strategy_id=result.get("selected_strategy_id"),
        selected_realization_id=result.get("selected_realization_id"),
        candidates=[],
    )
    for pool in ("strategies", "displaced_baseline"):
        for i, s in enumerate(result.get(pool, ()), 1):
            for j, c in enumerate([s["representative"], *s.get("alternate_realizations", ())], 1):
                proposal = dict(
                    precursor_smiles=c["precursor_smiles"], target_smiles=c["target_smiles"]
                )
                mapped = c.get("condition_query_reaction_smiles")
                if mapped:
                    proposal["saved_candidate"] = dict(
                        source_ref=reference,
                        strategy_id=s["strategy_id"],
                        realization_id=c["realization_id"],
                    )
                checked = db.review(
                    c["precursor_smiles"] + ">>" + c["target_smiles"],
                    mapped=mapped or None,
                    recipe=recipe,
                )
                if catalog:
                    _enrich(checked, catalog)
                flags = c.get("selectivity_warnings", [])
                gates = {
                    k: c.get(k)
                    for k in (
                        "forward_validation_status",
                        "precursor_compatibility_disposition",
                        "reaction_compatibility_disposition",
                    )
                }
                eligible = (
                    bool(mapped)
                    and gates["forward_validation_status"] == "verified_signature"
                    and gates["reaction_compatibility_disposition"] == "pass"
                    and gates["precursor_compatibility_disposition"] == "pass"
                    and not flags
                    and not checked["other_sites"]
                )
                report["candidates"].append(
                    dict(
                        pool=pool,
                        strategy_id=s["strategy_id"],
                        realization_id=c["realization_id"],
                        strategy_rank=s.get("strategy_rank", i),
                        realization_rank=j,
                        site=c.get("disconnection_site_key"),
                        template_id=c.get("template_id"),
                        template_sources=c.get("precedent_reaction_ids", []),
                        gates=gates,
                        selectivity_warnings=flags,
                        eligible_for_experimental_order=eligible,
                        proposal=proposal,
                        scope=checked,
                    )
                )
    # Preserve separate queues. Never promote a displaced realization over a selected strategy.
    for pool in ("strategies", "displaced_baseline"):
        subset = [c for c in report["candidates"] if c["pool"] == pool]
        order = review_order(
            [c["scope"]["tier"] for c in subset],
            [c["eligible_for_experimental_order"] for c in subset],
        )
        for i, c in enumerate(subset, 1):
            c["original_position"] = i
            c["experimental_position"] = order.index(i - 1) + 1
    report["direct_evidence"] = [
        dict(
            pool=c["pool"],
            strategy_rank=c["strategy_rank"],
            realization_rank=c["realization_rank"],
            realization_id=c["realization_id"],
            counts=c["scope"]["exact"]["counts"],
        )
        for c in report["candidates"]
        if c["scope"]["exact"]["records"]
    ]
    return report


def review_step(
    db: ScopeReview,
    reaction: str,
    *,
    recipe: str | None = None,
    catalog: ProcessedCatalog | None = None,
) -> dict:
    """Review a user-supplied step without fabricating a search or validation status."""
    report = _header(db, catalog)
    report["scope"] = db.review(reaction, recipe=recipe)
    if catalog:
        _enrich(report["scope"], catalog)
    return report


def concise(report: dict) -> str:
    """Display the original queue, including the strongest and weakest exact values."""
    lines = [report["notice"]]
    if "source_ref" in report:
        lines.append(report["source_ref"])
        for c in report["direct_evidence"]:
            lines.append(
                f"Direct evidence in {c['pool']} {c['strategy_rank']}.{c['realization_rank']}  {c['counts']}"
            )
    for row in report.get("candidates", [report]):
        result = row["scope"]
        prefix = (
            f"{row['pool']} {row['strategy_rank']}.{row['realization_rank']}  "
            if "pool" in row
            else ""
        )
        lines.append(f"\n{prefix}{result['proposal']['reaction'] or 'Invalid reaction'}")
        lines.append(f"  {LABELS[result['tier']]} · {result['proposal']['status']}")
        exact = result["exact"]
        lines.append(f"  {exact['records']} direct records · {exact['protocols']} protocols")
        if result["environmental_association"]:
            lines.append("  " + result["environmental_association"]["description"])
        for measure in sorted({r["measure"] for r in exact["observations"]}):
            hits = [r for r in exact["observations"] if r["measure"] == measure]
            values = [
                (v, i, j)
                for i, r in enumerate(hits)
                for j, v in enumerate(r["values"])
                if v is not None
            ]
            if values:
                for v, i, j in sorted({min(values), max(values)}):
                    r = hits[i]
                    lines.append(
                        f"  {measure} {v:g} · {r['description'] or r['recipe']} · {r['ids'][j]}"
                    )
        for site in result["other_sites"][:2]:
            lines.append(
                f"  Different site · {site['reaction']} · {site['values']} · {site['ids'][0]}"
            )
        for a in result["axes"]:
            lines.append(
                f"  Fixed {a['fixed']} · {a['favourable_structures']} favourable analogue structures"
            )
            for category in (
                "same_protocol_controls",
                "positive",
                "counterexample",
                "context_differs",
            ):
                samples = (
                    a["same_protocol_controls"]
                    if category == "same_protocol_controls"
                    else a["examples"].get(category)
                )
                if not samples:
                    continue
                sample = samples[0]
                lines.append(
                    f"    {category} · {sample['variable']} · {sample['values']} · {sample['ids'][0]}"
                )
        lines.extend("  " + message for message in result["cautions"])
        if row.get("selectivity_warnings"):
            lines.append("  Selectivity warnings retained in the saved result.")
    return "\n".join(lines)


def main() -> None:
    """Print a concise review, or serialize complete evidence for inspection."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=Path)
    parser.add_argument("--recipe", help="Exact source recipe ID from a previous review")
    parser.add_argument("--catalog", type=Path, help="Hydrate catalog recipe names and citations")
    parser.add_argument("--output", type=Path, help="Save the full local JSON report")
    parser.add_argument("--html", type=Path, help="Save an offline structure and evidence viewer")
    parser.add_argument("--json", action="store_true")
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("step").add_argument("reaction")
    saved = commands.add_parser("saved")
    saved.add_argument("workspace", type=Path)
    saved.add_argument("reference")
    suggest = commands.add_parser("suggest")
    suggest.add_argument("workspace", type=Path)
    suggest.add_argument("target")
    suggest.add_argument("--top-k", type=int, default=5)
    args = parser.parse_args()
    catalog = ProcessedCatalog(args.catalog) if args.catalog else None
    with ScopeReview(args.index) as db:
        if args.action == "step":
            report = review_step(db, args.reaction, recipe=args.recipe, catalog=catalog)
        else:
            workspace = ScientificWorkspace(args.workspace)
            if args.action == "suggest":
                call = workspace.run(
                    "disconnect_target",
                    dict(target_smiles=args.target, top_k=args.top_k, diverse_constructions=True),
                )
                reference = call.artifact_ref
            else:
                reference = args.reference
            report = review_saved(db, workspace, reference, recipe=args.recipe, catalog=catalog)
    raw = json.dumps(report, indent=2)
    if args.output:
        args.output.write_text(raw, encoding="utf-8")
    if args.html:
        from .review_page import render

        render([report], args.html)
    print(raw if args.json else concise(report))


if __name__ == "__main__":
    main()
