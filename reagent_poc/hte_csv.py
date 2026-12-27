"""A spreadsheet-safe review export. Well numbers denote proposal order only."""

from __future__ import annotations

import csv
from io import StringIO

from .hte import HtePanel


def _cell(value: object) -> object:
    if isinstance(value, str) and value.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def panel_csv(panel: HtePanel) -> str:
    """Export the current proposal with whole-material IDs and supplier provenance."""
    stream = StringIO(newline="")
    writer = csv.writer(stream)
    context = panel.context
    labels = context.partners if context and context.partners else ("", "")
    writer.writerow(
        (
            "Proposed well",
            "Role",
            "Objective",
            "Strategy",
            "Material",
            "Substance ID",
            "CAS",
            "Fixed precursor",
            "Bound ligand (information only)",
            "Bound ligand ID",
            "Form source",
            "Supplier evidence",
            "Linked products",
            "Pending corroborated proposals",
            "Reference Tanimoto",
            "Min distance",
            "Roche wells for candidate",
            "Matched ELNs",
            "Matched plates",
            "Matched backgrounds",
            "Median LC area change (points)",
            "Example ELN",
            "Example plate",
            "Reference wells",
            "Candidate wells",
            "Reason",
            "Review notes",
            "Budget",
            "Unfilled",
            "Supplier filter",
            "Minimum ELNs",
            "Excluded IDs",
            "Schema",
            "Screening rules",
            "Selection rules",
            "Roche SHA256",
            "Catalog revision",
            "Reaction SMILES",
            "Source reaction",
            "Partner A",
            "Partner B",
            "Context catalyst",
            "Context ligand",
            "Matched source contexts",
            "Context wells",
            "Context reference wells",
            "Matched source pairs",
            "Reaction signature",
            "Context schema",
        )
    )
    for well in panel.wells:
        material, ligand, pair = well.material, well.ligand, well.behavior
        example = pair.examples[0] if pair and pair.examples else None
        writer.writerow(
            map(
                _cell,
                (
                    well.number,
                    panel.role,
                    panel.objective,
                    well.strategy,
                    material.name,
                    material.substance_id,
                    material.cas,
                    panel.precursor,
                    ligand.name if ligand else "",
                    ligand.substance_id if ligand else "",
                    well.form_source,
                    material.supplier_status,
                    " | ".join(
                        f"{p.supplier} {p.code} {p.form} {p.as_of} {p.url}"
                        for p in material.products
                    ),
                    " | ".join(
                        f"{p.supplier} {p.code} {p.form} {p.as_of} {p.source_url}"
                        for p in material.corroborated
                    ),
                    well.structure,
                    well.min_distance,
                    pair.candidate_wells if pair else None,
                    pair.experiments if pair else None,
                    pair.plates if pair else None,
                    pair.matched_groups if pair else None,
                    pair.plate_median_delta if pair else None,
                    example.experiment if example else None,
                    example.plate if example else None,
                    " ".join(w.coordinate for w in example.anchor) if example else "",
                    " ".join(w.coordinate for w in example.candidate)
                    if example
                    else "",
                    well.reason,
                    " ".join((*panel.warnings, *material.warnings)),
                    panel.budget,
                    panel.unfilled,
                    panel.sourcing,
                    panel.minimum_experiments,
                    " | ".join(panel.exclude),
                    panel.schema_version,
                    panel.screening_version,
                    panel.selection_version,
                    panel.source_sha256,
                    panel.catalog_revision,
                    context.reaction_smiles if context else "",
                    context.reaction if context else "",
                    *labels,
                    context.catalyst if context else "",
                    context.ligand if context else "",
                    context.matched_contexts if context else None,
                    context.wells if context else None,
                    context.reference_wells if context else None,
                    " | ".join(
                        f"{p.reaction} ({', '.join(p.partners)})"
                        for p in context.matches
                    )
                    if context
                    else "",
                    context.handles.signature_id if context and context.handles else "",
                    context.schema_version if context else "",
                ),
            )
        )
    return stream.getvalue()
