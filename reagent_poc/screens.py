"""Paired Pd precatalyst comparisons within the source-reported Roche context."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from math import isfinite
from pathlib import Path
from statistics import median
from typing import Iterable, Mapping

import pyarrow.compute as pc
from rdkit import rdBase

from condition_registry import condition_registry_definition_versions

from .catalog import (
    Catalog,
    Product,
    StructuralNeighbor,
    load_catalog,
    structural_neighbors,
)
from .source import DEFAULT_SOURCE, SOURCE_SHA256, read_source

BACKGROUND_FIELDS = (
    "FG A",
    "FG B",
    "Base",
    "Solvent",
    "Secondary Solvent",
    "Tertiary Solvent",
    "Additive",
    "Coupling Reagent",
    "output_column",
)


@dataclass(frozen=True)
class Context:
    """Source-reported reaction and unordered partner labels used for retrieval."""

    reaction: str
    partners: tuple[str, str]

    @classmethod
    def of(cls, reaction: str, a: str, b: str) -> "Context":
        """Normalize order only, retaining source chemistry and spelling."""
        if not all(value and value.strip() for value in (reaction, a, b)):
            raise ValueError(
                "Supply the source reaction label and both functional groups."
            )
        left, right = sorted((a.strip(), b.strip()))
        return cls(reaction.strip(), (left, right))


@dataclass(frozen=True)
class Well:
    """Original Roche coordinate and reduced LC peak area."""

    coordinate: str
    area: float


@dataclass(frozen=True)
class MatchedWells:
    """Two sets of wells with matching reported background and precursor form."""

    experiment: str
    plate: int
    background: tuple[tuple[str, str | None], ...]
    anchor: tuple[Well, ...]
    candidate: tuple[Well, ...]
    delta_area: float


@dataclass(frozen=True)
class Comparison:
    """Direction, absolute difference and traceable support for one ligand exchange."""

    candidate: str
    candidate_id: str
    form: str
    anchor_catalyst: str
    candidate_catalyst: str
    anchor_product: Product | None
    candidate_product: Product | None
    plates: int
    experiments: int
    matched_groups: int
    candidate_higher: int
    candidate_lower: int
    ties: int
    plate_median_delta: float
    plate_median_absolute_delta: float
    plate_median_anchor_area: float
    plate_median_candidate_area: float
    evidence: tuple[MatchedWells, ...] = field(repr=False)


@dataclass(frozen=True)
class LigandReport:
    """Separate structural and observed evidence for a requested ligand and context."""

    schema_version: str
    panel_version: str
    registry_version: str
    rdkit_version: str
    source_sha256: str
    ligand: str
    substance_id: str
    context: Context
    form_filter: str | None
    context_rows: int
    eligible_panel_wells: int
    anchor_wells: int
    neighbors: tuple[StructuralNeighbor, ...]
    comparisons: tuple[Comparison, ...]


def _source_forms(catalog: Catalog) -> dict[tuple[str, str], str]:
    return {
        (ligand.name, label): form
        for ligand in catalog.ligands
        for form, label in ligand.forms
    }


def available_contexts(ligand: str, path: Path = DEFAULT_SOURCE) -> Counter[Context]:
    """Discover reported contexts with approved anchor catalyst/ligand pairs."""
    anchor = load_catalog().get(ligand)
    table = read_source(path)
    table = table.filter(pc.equal(table["Ligand"], anchor.name))
    labels = {label for _, label in anchor.forms}
    counts: Counter[Context] = Counter()
    for row in table.select(["Catalyst", "Reaction Type", "FG A", "FG B"]).to_pylist():
        if row["Catalyst"] in labels and row["FG A"] and row["FG B"]:
            counts[Context.of(row["Reaction Type"], row["FG A"], row["FG B"])] += 1
    return counts


def _summarize(
    catalog: Catalog, anchor: str, candidate: str, form: str, pairs: list[MatchedWells]
) -> Comparison:
    by_plate = defaultdict(list)
    for pair in pairs:
        by_plate[pair.experiment, pair.plate].append(pair)
    deltas = [p.delta_area for p in pairs]
    other = catalog.get(candidate)
    anchor_catalyst = dict(catalog.get(anchor).forms)[form]
    candidate_catalyst = dict(other.forms)[form]
    return Comparison(
        candidate=candidate,
        candidate_id=other.substance_id,
        form=form,
        anchor_catalyst=anchor_catalyst,
        candidate_catalyst=candidate_catalyst,
        anchor_product=catalog.product_for(anchor_catalyst),
        candidate_product=catalog.product_for(candidate_catalyst),
        plates=len(by_plate),
        experiments=len({p.experiment for p in pairs}),
        matched_groups=len(pairs),
        candidate_higher=sum(d > 0 for d in deltas),
        candidate_lower=sum(d < 0 for d in deltas),
        ties=deltas.count(0),
        plate_median_delta=median(
            median(p.delta_area for p in plate) for plate in by_plate.values()
        ),
        plate_median_absolute_delta=median(
            median(abs(p.delta_area) for p in plate) for plate in by_plate.values()
        ),
        plate_median_anchor_area=median(
            median(median(w.area for w in p.anchor) for p in plate)
            for plate in by_plate.values()
        ),
        plate_median_candidate_area=median(
            median(median(w.area for w in p.candidate) for p in plate)
            for plate in by_plate.values()
        ),
        evidence=tuple(pairs),
    )


def _compare_rows(
    rows: Iterable[Mapping], ligand: str, context: Context, form: str | None
) -> LigandReport:
    catalog = load_catalog()
    anchor = catalog.get(ligand)
    forms = _source_forms(catalog)
    if form is not None and form not in dict(anchor.forms):
        raise ValueError(
            f"Unknown form for {anchor.name}. Choose from {', '.join(dict(anchor.forms))}."
        )
    groups = defaultdict(lambda: defaultdict(list))
    seen = set()
    total = eligible = anchor_count = 0
    for row in rows:
        if (
            row["Reaction Type"] != context.reaction
            or not row["FG A"]
            or not row["FG B"]
        ):
            continue
        if tuple(sorted((row["FG A"], row["FG B"]))) != context.partners:
            continue
        total += 1
        name = row["Ligand"]
        actual_form = forms.get((name, row["Catalyst"]))
        if actual_form is None or (form is not None and actual_form != form):
            continue
        exp, plate, coord = row["ELN_ID"], row["PLATENUMBER"], row["Coordinate"]
        area = row["AREA_TOTAL_REDUCED"]
        if not exp or plate is None or not coord or area is None or not isfinite(area):
            continue
        well_id = (exp, plate, coord)
        if well_id in seen:
            raise ValueError(f"Duplicate source well {well_id}")
        seen.add(well_id)
        background = tuple((key, row[key]) for key in BACKGROUND_FIELDS)
        groups[exp, plate, actual_form, background][name].append(Well(coord, area))
        eligible += 1
        anchor_count += name == anchor.name

    matched = defaultdict(list)
    for (exp, plate, actual_form, background), panel in groups.items():
        if anchor.name not in panel:
            continue
        control = tuple(sorted(panel[anchor.name], key=lambda w: w.coordinate))
        baseline = median(w.area for w in control)
        for candidate, wells in panel.items():
            if candidate != anchor.name:
                ordered = tuple(sorted(wells, key=lambda w: w.coordinate))
                delta = median(w.area for w in ordered) - baseline
                matched[candidate, actual_form].append(
                    MatchedWells(exp, plate, background, control, ordered, delta)
                )

    comparisons = []
    for (candidate, actual_form), pairs in matched.items():
        pairs.sort(key=lambda p: (p.experiment, p.plate, p.anchor[0].coordinate))
        comparisons.append(
            _summarize(catalog, anchor.name, candidate, actual_form, pairs)
        )
    comparisons.sort(key=lambda c: (-c.plates, -c.matched_groups, c.candidate, c.form))
    return LigandReport(
        schema_version="1",
        panel_version=catalog.version,
        registry_version=condition_registry_definition_versions()[
            "substances.v2.jsonl"
        ],
        rdkit_version=rdBase.rdkitVersion,
        source_sha256=SOURCE_SHA256,
        ligand=anchor.name,
        substance_id=anchor.substance_id,
        context=context,
        form_filter=form,
        context_rows=total,
        eligible_panel_wells=eligible,
        anchor_wells=anchor_count,
        neighbors=structural_neighbors(anchor.name),
        comparisons=tuple(comparisons),
    )


def compare_ligands(
    ligand: str,
    *,
    reaction: str,
    partners: tuple[str, str],
    form: str | None = None,
    path: Path = DEFAULT_SOURCE,
) -> LigandReport:
    """Compare one anchor with panel ligands in the requested source context."""
    context = Context.of(reaction, *partners)
    table = read_source(path)
    subset = table.filter(pc.equal(table["Reaction Type"], context.reaction))
    return _compare_rows(subset.to_pylist(), ligand, context, form)
