"""Display a short review queue and keep every other alternative accessible."""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict
import json
from pathlib import Path
from typing import Any

from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_search import disconnect_operator_ladder_detailed
from core_retrosynthesis.chemistry import canonical_smiles

from .assays import add_assays
from .benchmark import correct_index
from .candidates import SearchLimits, check_freeze
from .scope_profile import profile
from .scope_rank import DEPTHS, ScopeIndex, load_index, order
from .scope_search import LIB, read

LABELS = {
    "positions": "Same local features and recorded positional features",
    "local": "Local match, ring substituent context differs",
    "center": "Same reacting atom states, different neighbors",
    "topology": "Same number of contributors, different edit context",
    "different_topology": "No matching contributor count",
    "assay_caution": "Nonpositive or conflicting measurements at the closest depth",
    "unresolved": "Insufficient mapped evidence",
}


def queue(details: list[dict[str, Any]], depth: str, protect: bool) -> list[int]:
    """Return original top-five indices for review, leaving unresolved cases visible."""
    if depth not in DEPTHS:
        raise ValueError(depth)
    return [i for i, d in enumerate(details[:5])
            if (protect and i == 0) or d["status"] in ("unresolved", "assay_caution")
            or d["counts"][depth] > 0]


def workload(cases: list[dict[str, str]], rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Separate workload reduction from recovery, including empty queues."""
    counts: Counter[str] = Counter()
    subtotals = {name: Counter() for name in (*DEPTHS, "center_first", "local_first")}
    for case, row in zip(cases, rows, strict=True):
        if row["target"] != case["target"]:
            raise ValueError("Mismatched query")
        hit = correct_index(dict(row, expected=case["expected"], id=case["id"]))
        counts["cases"] += 1
        counts["cards"] += min(5, len(row["details"]))
        counts["hits"] += int(hit is not None and hit < 5)
        for rule, subtotal in subtotals.items():
            kept = queue(row["details"], rule.removesuffix("_first"), rule.endswith("_first"))
            subtotal["kept"] += len(kept)
            subtotal["empty"] += int(not kept)
            subtotal["hits"] += int(hit in kept)
    return dict(original=dict(counts), **{name: dict(value) for name, value in subtotals.items()})


def explain(detail: dict[str, Any], source: dict[str, Any], records: dict[str, Any]) -> dict[str, Any]:
    """Describe the strongest observed scope. A broader example is explicitly marked."""
    results = []
    for rid in detail["examples"]:
        e = source[rid]
        example = records[rid]["profile"]
        query = detail["query"]
        results.append(dict(
            reaction_id=rid, reference=e["reference"], citation=e.get("citation"),
            observed_precursors=e["precursors"], observed_product=e["product"],
            reported_outcomes=e.get("outcomes", []),
            source_only=sorted(set(example["positions"]) - set(query["positions"])),
            query_only=sorted(set(query["positions"]) - set(example["positions"])),
        ))
    return dict(
        assessment=LABELS[detail["status"]], linked=detail["total"], profiled=detail["profiled"],
        count_by_depth=detail["counts"], closest_depth=detail["status"],
        distinct_input_sets=detail.get("distinct_inputs", 0), references=detail.get("references", 0),
        measured_positive=detail.get("positive_yields", 0), examples=results,
        outcome_cautions=detail.get("assay_cautions", []),
    )


def local_partners(index: ScopeIndex, group: str, mapped: str, precursors: str) -> dict[str, Any] | None:
    """Distinguish a local match from actual occurrence of each contributing molecule."""
    descriptor = profile(mapped)
    if not descriptor:
        return None
    pool = index.bins.get((group, "local", descriptor.key("local")), [])
    usable = [index.examples[rid] for rid in pool
              if index.examples[rid].outcome in {"positive", "unmeasured"}]
    return dict(observations=len(usable),
                known_references=len({e.reference for e in usable if e.reference}),
                distinct_input_sets=len({e.precursors for e in usable}),
                exact_partner_occurrences={
                    component: sum(component in e.precursors.split(".") for e in usable)
                    for component in sorted(set(precursors.split(".")))
                },
                all_inputs_together=sum(sorted(precursors.split(".")) == sorted(e.precursors.split("."))
                                        for e in usable))


def suggest(original: Path, root: Path, target: str, *, compact: bool = False,
            restored: bool = False, depth: str = "center") -> dict[str, Any]:
    """Run the pinned search and expose only a review order, never a feasibility claim."""
    check_freeze(original)
    if compact and restored:
        raise ValueError("Choose only one library")
    library_path = (root / "union" if restored else root if compact else original) / LIB
    library = load_generic_library(library_path)
    index = load_index(original, root)
    source = read(original / "evidence.json")
    add_assays(original, source)
    records = read(root / "profiles.json")
    values, diagnostics = disconnect_operator_ladder_detailed(
        target, library, **asdict(SearchLimits()),
    )
    details = []
    output = []
    for i, c in enumerate(values, 1):
        option = dict(precursors=c.precursor_smiles, template_id=c.template_id,
                      round_trip=c.forward_validation_status, compatibility=c.reaction_compatibility_disposition,
                      precursor_compatibility=c.precursor_compatibility_disposition)
        detail = index.assess(dict(option, mapped=c.condition_query_reaction_smiles))
        details.append(detail)
        output.append(dict(rank=i, **option, evidence=explain(detail, source, records),
                           local_partners=local_partners(index, detail["group"],
                                                         c.condition_query_reaction_smiles, c.precursor_smiles),
                           selectivity_warnings=[w.message for w in c.selectivity_warnings]))
    visible = queue(details, depth, True)
    reordered = order(details, "local")
    for rank, i in enumerate(reordered, 1):
        output[i]["experimental_local_rank"] = rank
    return dict(target=canonical_smiles(target), compact=compact or restored,
                restored_examples=restored, depth=depth,
                notice="Training subset. First retained for review. Structural scope does not predict yield or selectivity.",
                attempts=diagnostics.validation_attempt_count,
                experimental_local_top_five=[output[i]["precursors"] for i in reordered[:5]],
                review=[v for i, v in enumerate(output) if i in visible],
                deferred=[v for i, v in enumerate(output) if i not in visible])


def main() -> None:
    """Inspect any valid product SMILES against the pilot training fold."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("smiles")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--compact", action="store_true", help="Up to eight examples per merged template")
    mode.add_argument("--restored", action="store_true", help="All previously retained examples")
    parser.add_argument("--depth", choices=DEPTHS, default="center")
    args = parser.parse_args()
    print(json.dumps(suggest(args.original, args.root, args.smiles,
                             compact=args.compact, restored=args.restored, depth=args.depth), indent=2))


if __name__ == "__main__":
    main()
