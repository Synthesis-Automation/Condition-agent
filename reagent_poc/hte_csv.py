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
                ),
            )
        )
    return stream.getvalue()
