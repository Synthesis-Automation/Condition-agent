"""Show a single new target and its closest source observations in the pilot library."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_search import disconnect_operator_ladder_detailed
from core_retrosynthesis.chemistry import canonical_smiles

from .assays import add_assays
from .candidates import SearchLimits, check_freeze
from .comparison import evidence_for, index_support, ordering


def suggest(folder: Path, target: str) -> dict[str, Any]:
    """Run the same graph search and expose the evidence for both orderings."""
    check_freeze(folder)
    evidence = json.loads((folder / "evidence.json").read_bytes())
    add_assays(folder, evidence)
    index = index_support(evidence)
    library = load_generic_library(folder / "operator_library_v3.json.gz")
    limits = SearchLimits()
    candidates, diagnostics = disconnect_operator_ladder_detailed(
        target, library, top_k=limits.top_k,
        max_templates_to_apply=limits.max_templates_to_apply,
        max_candidates_to_validate=limits.max_candidates_to_validate,
    )
    details = []
    for c in candidates:
        query = dict(precursors=c.precursor_smiles, template_id=c.template_id,
                     round_trip=c.forward_validation_status, retained=c.precedent_reaction_ids,
                     compatibility=c.reaction_compatibility_disposition,
                     precursor_compatibility=c.precursor_compatibility_disposition)
        details.append(evidence_for(c.target_smiles, query, index, evidence))

    rows = []
    for i in ordering(details, "full"):
        candidate = candidates[i]
        entry = details[i]
        match = entry["full"]
        observation = None
        if match:
            source = evidence[match["reaction_id"]]
            observation = {k: v for k, v in source.items() if k != "templates"}
            observation["relationship"] = (
                "same_structures" if (candidate.target_smiles == source["product"]
                                      and canonical_smiles(candidate.precursor_smiles)
                                      == canonical_smiles(source["precursors"]))
                else "analogue"
            )
        rows.append({
            "original_rank": i + 1, "precursors": candidate.precursor_smiles,
            "template_id": candidate.template_id, "level": candidate.abstraction_level,
            "validation": candidate.forward_validation_status,
            "compatibility": candidate.reaction_compatibility_disposition,
            "precursor_compatibility": candidate.precursor_compatibility_disposition,
            "eligible_for_reordering": entry["eligible"],
            "linked": entry["linked"], "comparable": entry["compared"],
            "precursor_count": entry["precursor_count"],
            "observed_counts": entry["observed_counts"],
            "count_mismatch": entry["count_mismatch"],
            "known_references": entry["known_references"],
            "closest": match, "observation": observation,
        })
    return {
        "target": target, "scope": "Development subset. Similarity does not establish feasibility.",
        "validation_attempts": diagnostics.validation_attempt_count, "candidates": rows,
    }
