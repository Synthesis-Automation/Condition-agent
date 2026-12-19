"""Source observations for an exact precursor and product graph, independent of ranking."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping
from dataclasses import asdict, dataclass
from pathlib import Path
import sqlite3
from typing import Any, Literal

from condition_registry import CONDITION_RECIPE_COMPONENT_BUCKETS
from reactive_taxonomy.chemistry.mapping_agreement import assess_mapping_agreement
from reactive_taxonomy.chemistry.molecule_components import (
    canonical_material_side, concrete_material_side, join_molecule_components,
)
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.rdkit_utils import parse_smiles
from reactive_taxonomy.chemistry.source_mapping import source_mapping_conflicts
from zstandard import ZstdError

from .condition_normalization import split_identifiers
from .conversion.identities import canonical_reaction_identity
from .conversion.intermediate import _condition_inputs
from .conversion.outcomes import LEGACY_MULTIPLE_ASSAY_DATASETS, TargetYield, project_target_yield
from .conversion.references import publication_url
from .conversion.source_evidence import structural_search_exclusions
from .models import GENERIC_CONVERTER_DEFINITION_VERSION
from .processed_catalog import ProcessedCatalog


_OPERATING = ("temperature_c", "time_h", "pressure_bar", "concentration_m", "atmosphere")
# These adapters wrap reaction-wide columns in a single ConditionStageInput.
# That row does not document a stage sequence, even if it has component_keys.
_REACTION_WIDE = {
    "top_level_columns", "reaction_middle_field", "condition_smiles_columns",
    "screening_columns", "TEMPERATURE and raw_description",
}


@dataclass(frozen=True)
class ReportedComponent:
    """A material as recorded; source_role is the source's label for that material."""

    name: str
    raw_identifier: str
    source_role: str | None
    stage_index: int | None
    amount: float | str | None
    amount_unit: str | None
    name_basis: Literal["source", "registry", "raw_identifier"]
    identifier_type: str = "auto"
    source_identifiers: tuple[tuple[str, str], ...] = ()

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ReportedComponent:
        """Restore source identifiers without assigning a type to older records."""
        return cls(**{**data, "source_identifiers": tuple(
            (kind, value) for kind, value in data.get("source_identifiers", ())
        )})


@dataclass(frozen=True)
class ReportedExperiment:
    """One occurrence, including unsuccessful experiments with an intended product."""

    observation_id: str
    reaction_id: str
    reaction_smiles: str
    reference_id: str
    reference: dict[str, Any]
    source_locator: dict[str, Any]
    components: tuple[ReportedComponent, ...]
    declared_absences: tuple[str, ...]
    declared_stage_count: int | None
    stages: tuple[dict[str, Any], ...]
    unassigned_conditions: dict[str, Any]
    procedure_text: str | None
    source_notes: str | None
    outcome_status: str
    yield_pct: float | None
    measurement_bases: tuple[str, ...]
    reported_outcomes: tuple[dict[str, Any], ...]
    missing_fields: tuple[str, ...]
    warnings: tuple[str, ...]
    source_url: str | None = None
    admission_tier: str | None = None
    admission_reasons: tuple[str, ...] = ()
    source_transfer_blocked: bool = False


@dataclass(frozen=True)
class ReportedExperimentLookup:
    """A bounded lookup; coverage applies only to the bound source catalog."""

    status: Literal["found", "not_found", "incomplete", "unavailable", "invalid_query"]
    scope: str
    lookup_complete: bool
    truncated: bool
    candidates_examined: int
    records: tuple[ReportedExperiment, ...]
    schema_version: str = "reported_experiments.v2"
    query_warnings: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Return the serialized lookup with the supporting observation for each result."""
        return asdict(self)

    @classmethod
    def unavailable(
        cls, scope: str = "catalog_unavailable", *, query_warnings: tuple[str, ...] = (),
    ) -> ReportedExperimentLookup:
        """Distinguish unavailable source coverage from a complete search with no hits."""
        return cls("unavailable", scope, False, False, 0, (), query_warnings=query_warnings)


def _source_locator(record: Mapping, original: Mapping, source: Mapping) -> dict:
    origin = original.get("source") or {}
    locator = {k: record[k] for k in ("source_dataset", "source_path", "source_row_number")
               if record.get(k) is not None}
    locator.update({k: origin[k] for k in ("source_file", "source_record_id", "source_row_number",
                                           "source_file_sha256", "corpus_id", "release_id") if origin.get(k) is not None})
    fields = original.get("raw_fields") or (source.get("raw_fields") or {}).get("source_raw_fields") or {}
    locator.update({k: fields[k] for k in ("source_location", "source_url", "table", "entry", "plate",
                                           "well", "well_id", "plate_id") if fields.get(k) is not None})
    return locator


def _stage_evidence(conditions: Mapping, source: Mapping, record: Mapping, raw_fields: Mapping) -> tuple[
    int | None, tuple[dict[str, Any], ...], dict[str, Any], dict[str, set[int]]
]:
    count = conditions.get("declared_stage_count") or source.get("stages") or raw_fields.get("stages")
    count = int(count) if str(count).isdecimal() and int(count) > 0 else None
    rows = conditions.get("stages")
    recipe_only = False
    if rows is None:
        rows = source.get("condition_process_stages")
    if rows is None:
        recipe_only = True
        rows = (record.get("resolved_recipe") or {}).get("stages") or ()
    stages = []
    memberships: dict[str, set[int]] = defaultdict(set)
    unassigned = {}
    for row in rows:
        idx = row.get("stage_index")
        if type(idx) is not int or idx < 1:
            continue
        provenance = row.get("provenance") or {}
        operating = {k: row[k] for k in _OPERATING if row.get(k) is not None}
        illumination = provenance.get("illumination", row.get("illumination"))
        if illumination is not None:
            operating["illumination"] = illumination
        text = row.get("source_text") or provenance.get("source_text") or None
        if provenance.get("source") in _REACTION_WIDE or (recipe_only and not text and not provenance):
            unassigned.update(operating)
            continue
        keys = row.get("component_keys") or ()
        if not (operating or text or keys):
            continue
        stages.append({"stage_index": idx, **{k: operating.get(k) for k in _OPERATING},
                       "illumination": illumination, "source_text": text})
        # Condition strings from the weak-label adapter parse temperature/time only.
        # Their full component list is copied to every row and is not an assignment.
        if provenance.get("source") != "conditions":
            for key in keys:
                memberships[key].add(idx)
    # In the original claims the adapter default is 1. A later stage, or a
    # source field specifically documenting assignment, is independent evidence.
    for item in conditions.get("components") or ():
        stage = item.get("introduced_in_stage")
        key = item.get("component_key")
        if not key or type(stage) is not int or stage < 1:
            continue
        provenance = item.get("provenance") or {}
        explicit = stage > 1 or provenance.get("stage_field") or provenance.get("source_stage_index") == stage
        if explicit and (count is None or stage <= count):
            memberships[key].add(stage)
    for k in _OPERATING:
        if k not in unassigned and not any(s[k] is not None for s in stages):
            value = record.get(k)
            if value is None and recipe_only:
                value = (record.get("resolved_recipe") or {}).get(k)
            if value is not None:
                unassigned[k] = value
    return count, tuple(stages), unassigned, memberships


def _source_components(
    record: Mapping, source: Mapping, conditions: Mapping, memberships: Mapping[str, set[int]],
) -> tuple[tuple[ReportedComponent, ...], tuple[str, ...]]:
    """Keep separately recorded ions distinct from any inferred full salt or metal."""
    recipe = record.get("resolved_recipe") or {}
    resolved = [component for bucket in CONDITION_RECIPE_COMPONENT_BUCKETS for component in recipe.get(bucket) or ()]
    names = {}
    for item in resolved:
        key = (item.get("provenance") or {}).get("component_key")
        names[key, item.get("raw_identifier")] = item.get("canonical_name")
    if "components" in conditions:
        components = [asdict(item) for item in _condition_inputs(conditions)]
    else:
        components = source.get("condition_component_inputs") or resolved
        if not components:
            raw = source.get("raw_condition_identifiers") or record.get("conditions") or {}
            components = []
            for field in ("catalyst_cas", "reagent_cas", "solvent_cas"):
                values = raw.get(field) or ()
                if isinstance(values, str):
                    values = split_identifiers(values)
                components.extend({"raw_identifier": value, "identifier_type": "cas",
                                   "source_role_hint": field.removesuffix("_cas")}
                                  for value in values)
    result = []
    warnings = set()
    for item in components:
        raw_id = item.get("raw_identifier")
        if not raw_id:
            continue
        provenance = item.get("provenance") or {}
        key = provenance.get("component_key")
        source_name = next((i.get("value") for i in provenance.get("source_identifiers") or ()
                            if i.get("identifier_type") == "name" and i.get("value")), None)
        registry_name = names.get((key, raw_id)) or item.get("canonical_name")
        kind = provenance.get("source_identifier_type") or item.get("identifier_type") or provenance.get("identifier_type")
        if registry_name and not source_name and kind == "smiles":
            # A bare ion cannot identify a counterion. Do not mix independent
            # components to reconstruct a salt or substitute a neutral metal.
            mol = parse_smiles(raw_id)
            if mol is not None and sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) != 0:
                registry_name = None
                warnings.add("CHARGED_COMPONENT_REGISTRY_NAME_WITHHELD")
        name = source_name or registry_name or raw_id
        name_basis = "source" if source_name else "registry" if registry_name else "raw_identifier"
        assignments = memberships.get(key, set())
        stage = next(iter(assignments)) if len(assignments) == 1 else None
        identifiers = tuple((str(i.get("identifier_type") or "auto"), str(i["value"]))
                            for i in provenance.get("source_identifiers") or () if i.get("value"))
        result.append(ReportedComponent(name, raw_id, item.get("source_role_hint"), stage,
                                        item.get("amount"), item.get("amount_unit"), name_basis,
                                        kind or "auto", identifiers))
    return tuple(result), tuple(sorted(warnings))


def _target_outcome(record: Mapping, original: Mapping, reaction_smiles: str) -> TargetYield:
    if "outcomes" in original:
        return project_target_yield(reaction_smiles, original["outcomes"] or (), preserve_enhanced_stereo=True)
    # Some historical converters selected a scalar without checking its assay's target.
    value = record.get("yield_pct")
    if ("|" in split_reaction_fields(reaction_smiles)[-1]
            or (record.get("source_dataset") in LEGACY_MULTIPLE_ASSAY_DATASETS
                and record.get("converter_definition_version") != GENERIC_CONVERTER_DEFINITION_VERSION)):
        return TargetYield("unreported", warnings=("ORIGINAL_TARGET_ASSAYS_UNAVAILABLE",))
    status = record.get("outcome_status")
    if status == "reported_trace" and value is None:
        return TargetYield("trace")
    if status == "usable" and type(value) in (int, float) and 0 <= value <= 100:
        kind = (record.get("source") or {}).get("primary_outcome_type")
        return TargetYield("measured", value, measurement_bases=("UV area" if kind == "uv_area_yield_pct" else "source_unspecified",),
                           warnings=("CANONICAL_YIELD_WITHOUT_RAW_ASSAY",))
    if value is not None or status in {"unverified", "invalid", "ambiguous", "conflicting"}:
        return TargetYield("unusable")
    return TargetYield("unreported")


def _reference_evidence(record: Mapping, reference: Mapping) -> tuple[dict, str | None, tuple[str, ...]]:
    """Keep the original observation when its publication identity requires review."""
    local = record.get("reference_identity") or {}
    key = record.get("reference_id")
    for candidate in (local, reference):
        if candidate.get("reference_id") and candidate["reference_id"] != key:
            return {}, None, ("CONFLICTING_REFERENCE_IDENTITY",)
    for field in ("doi", "patent_number"):
        a, b = local.get(field), reference.get(field)
        if a and b and str(a).casefold() != str(b).casefold():
            return {}, None, ("CONFLICTING_REFERENCE_IDENTITY",)
    merged = dict(reference) | {k: v for k, v in local.items() if v is not None and v != ""}
    if merged.get("doi") and merged.get("patent_number"):
        return merged, None, ("AMBIGUOUS_PUBLICATION_IDENTIFIER",)
    url = publication_url(doi=merged.get("doi"), patent_number=merged.get("patent_number"))
    return merged, url, ()


def _mapping_warnings(reaction_smiles: str) -> tuple[str, ...]:
    agreement = assess_mapping_agreement(reaction_smiles)
    if agreement is not None and agreement.status == "conflicting":
        return ("SUPPLIED_MAPPING_CONFLICT", agreement.reason)
    if agreement is not None and agreement.reason == "partial_atom_mapping":
        return ("PARTIAL_ATOM_MAPPING",)
    return ()


def _reported_experiment(record: Mapping, reference: Mapping, reaction_smiles: str) -> ReportedExperiment:
    source = record.get("source") or {}
    original = (source.get("raw_fields") or {}).get("source_observation") or {}
    conditions = original.get("conditions") or {}
    raw_fields = original.get("raw_fields") or (source.get("raw_fields") or {}).get("source_raw_fields") or {}
    count, stages, unassigned, assignments = _stage_evidence(conditions, source, record, raw_fields)
    components, component_warnings = _source_components(record, source, conditions, assignments)
    procedure = str(conditions.get("procedure_text") or source.get("experimental_procedure")
                    or raw_fields.get("experimental_procedure") or "").strip() or None
    notes = str(raw_fields.get("notes") or source.get("notes") or "").strip() or None
    reference, url, issues = _reference_evidence(record, reference)
    citation = (original.get("source") or {}).get("reference") or source.get("reference")
    if citation:
        reference["raw_reference"] = citation
    absences = tuple(conditions.get("declared_absences", source.get("condition_declared_absences")) or ())
    outcome = _target_outcome(record, original, reaction_smiles)
    conflicts = source_mapping_conflicts(structural_search_exclusions(record))
    mapping = _mapping_warnings(record["reaction_smiles"])
    blocked = bool(source.get("source_transfer_blocked") or conflicts or "SUPPLIED_MAPPING_CONFLICT" in mapping)
    warnings = set((*outcome.warnings, *issues, *conflicts, *mapping, *component_warnings))
    if blocked:
        warnings.add("SOURCE_EVIDENCE_REQUIRES_REVIEW")
    stage_indices = {s["stage_index"] for s in stages}
    present = {
        "citation": any(reference.get(k) for k in ("raw_reference", "normalized_citation", "doi", "patent_number")),
        "conditions": bool(components or absences or stages or unassigned), "procedure": procedure is not None,
        "target_yield": outcome.status in {"measured", "trace"},
        "stage_count": count is not None,
        "stage_details": bool(stages) and (count is None or
                                           (len(stage_indices) == count and max(stage_indices) == count)),
        "ingredient_stage_assignments": all(c.stage_index is not None for c in components),
        "ingredient_quantities": all(c.amount is not None for c in components),
        **{k: k in unassigned or any(s.get(k) is not None for s in stages) for k in _OPERATING},
    }
    return ReportedExperiment(
        observation_id=record["observation_id"], reaction_id=record.get("reaction_id") or "",
        reaction_smiles=reaction_smiles, reference_id=record.get("reference_id") or "",
        reference=reference, source_locator=_source_locator(record, original, source),
        components=components, declared_absences=absences, declared_stage_count=count,
        stages=stages, unassigned_conditions=unassigned, procedure_text=procedure, source_notes=notes,
        outcome_status=outcome.status, yield_pct=outcome.value_pct, measurement_bases=outcome.measurement_bases,
        reported_outcomes=tuple(original.get("outcomes") or ()),
        missing_fields=tuple(k for k, available in present.items() if not available), warnings=tuple(sorted(warnings)),
        source_url=url, admission_tier=record.get("admission_tier"),
        admission_reasons=tuple(record.get("admission_reasons") or ()), source_transfer_blocked=blocked,
    )


def _reported_graph(record: Mapping, original: Mapping, broad_id: str) -> tuple[str, str] | None:
    """Recover whole-side stereo from retained structures, rejecting conflicting witnesses."""
    stored = record["reaction_smiles"]
    left, _, right = split_reaction_fields(stored)
    reaction = original.get("reaction") or {}
    labels = reaction.get("source_labels") or {}
    source_raw = (record.get("source") or {}).get("raw_fields") or {}
    raw = original.get("raw_fields") or source_raw.get("source_raw_fields") or source_raw
    cbyd_step = raw.get("source_step") or {}
    smiles = {stored, reaction.get("reaction_smiles") or stored}
    # Some adapters expose an ungrouped converted structure plus an original
    # molecular or reaction CXSMILES in source labels or raw columns.
    for data, fields in (
        (labels, ("source_reaction_smiles", "source_unmapped_reaction_smiles", "canonical_reaction_smiles")),
        (raw, ("reaction_smiles", "canonical_rxn", "remapped_rxn", "rxn_smiles", "RXN_SMILES")),
        (cbyd_step, ("reaction_smiles", "reaction_smiles_mapped")),
    ):
        smiles.update(data[k] for k in fields if isinstance(data.get(k), str) and "|" in data[k])
    for key, column in (("reactants", "reactant_smiles"), ("products", "product_smiles")):
        variants = [raw.get(column) or ""]
        members = [item.get("smiles") or "" for item in labels.get(key) or () if isinstance(item, Mapping)]
        if any("|" in m for m in members):
            if not all(canonical_material_side(m) for m in members):
                return None
            variants.append(join_molecule_components(members))
        for side in variants:
            if "|" in side:
                smiles.add(f"{side}>>{right}" if key == "reactants" else f"{left}>>{side}")
    side_evidence: tuple[set[str], set[str]] = (set(), set())
    for value in smiles:
        if not isinstance(value, str) or not _valid_fields(value):
            return None
        baseline = canonical_reaction_identity(value)
        if baseline is None or baseline.reaction_id != broad_id:
            return None
        parts = split_reaction_fields(value)
        side_evidence[0].add(parts[0])
        side_evidence[1].add(parts[2])
    exact = []
    for sides in side_evidence:
        # Compare complete material multisets. CX atom indices are relative to
        # the submitted side, so individual dot-separated strings cannot be parsed here.
        enriched = [s for s in sides if "|" in s]
        graphs = {canonical_material_side(side) for side in enriched or sides}
        if None in graphs or len(graphs) != 1:
            return None
        exact.append(graphs.pop())
    return exact[0], exact[1]


def _valid_fields(smiles: str) -> bool:
    sides = split_reaction_fields(smiles)
    return (len(sides) == 3 and concrete_material_side(sides[0]) and concrete_material_side(sides[2])
            and (not sides[1] or concrete_material_side(sides[1])))


@dataclass(frozen=True)
class ExperimentQuery:
    """Directed, map-free material multisets. A catalog key alone can lose enhanced stereo."""

    materials: tuple[str, str]
    reaction_id: str
    warnings: tuple[str, ...]


def experiment_query(reaction_smiles: str) -> ExperimentQuery:
    """Validate a whole reaction for direct lookup or cross-draft source comparison."""
    if not isinstance(reaction_smiles, str) or not _valid_fields(reaction_smiles):
        raise ValueError("invalid_reaction_graph")
    identity = canonical_reaction_identity(reaction_smiles)
    if identity is None:
        raise ValueError("invalid_reaction_graph")
    left, _, right = split_reaction_fields(reaction_smiles)
    reactants, products = canonical_material_side(left), canonical_material_side(right)
    if not reactants or not products:
        raise ValueError("unsupported_material_graph")
    return ExperimentQuery((reactants, products), identity.reaction_id, _mapping_warnings(reaction_smiles))


def inspect_reported_observation(
    record: Mapping, reference: Mapping, *, reaction_smiles: str,
) -> ReportedExperiment:
    """Check a single catalog observation against a specific preparation's exact materials.

    An explicit route membership already identifies the row. Apply the same
    stereo and assay checks as direct lookup without a second candidate search.
    """
    query = experiment_query(reaction_smiles)
    if "SUPPLIED_MAPPING_CONFLICT" in query.warnings:
        raise ValueError("Observation does not establish these exact materials")
    return _inspect_materials(record, reference, query)


def read_reported_observation(record: Mapping, reference: Mapping) -> ReportedExperiment:
    """Read an observation on its own materials, retaining blocked mapping evidence.

    Unlike a join to a proposed step, a source lookup can report measurements
    on exact material graphs even when the source's atom correspondence is disputed.
    """
    return _inspect_materials(record, reference, experiment_query(record.get("reaction_smiles") or ""))


def _inspect_materials(record: Mapping, reference: Mapping, query: ExperimentQuery) -> ReportedExperiment:
    original = ((record.get("source") or {}).get("raw_fields") or {}).get("source_observation") or {}
    if (original.get("observation_id", record["observation_id"]) != record["observation_id"]
            or _reported_graph(record, original, query.reaction_id) != query.materials):
        raise ValueError("Observation does not establish these exact materials")
    return _reported_experiment(record, reference, record["reaction_smiles"])


def lookup_reported_experiments(
    reaction_smiles: str, catalog: ProcessedCatalog | str | Path | None, *,
    fragment_index: str | Path | None = None, limit: int = 20,
) -> ReportedExperimentLookup:
    """Look up the exact whole reaction and bind reported fields to individual observations."""
    if type(limit) is not int or not 1 <= limit <= 512:
        raise ValueError("experiment candidate limit must be between 1 and 512")
    try:
        identity = experiment_query(reaction_smiles)
    except ValueError as exc:
        return ReportedExperimentLookup("invalid_query", str(exc), False, False, 0, ())
    target = identity.materials
    has_relative_stereo = any("|" in side for side in target)
    warnings = identity.warnings
    if catalog is None:
        return ReportedExperimentLookup.unavailable(query_warnings=warnings)
    try:
        store = ProcessedCatalog(catalog) if isinstance(catalog, (str, Path)) else catalog
        lookup = store.experiment_candidates(reaction_smiles, fragment_index=fragment_index,
                                             limit=limit, include_analogues=False, product_scan_limit=512)
        if lookup.scope == "exact_graph_index_unavailable":
            return ReportedExperimentLookup.unavailable(lookup.scope, query_warnings=warnings)
        references = store.references(row["reference_id"] for row in lookup.records if row.get("reference_id"))
        records = []
        # The catalog key drops AND/OR and can put equivalent mirrored
        # representations of one relative group under different lookup keys.
        complete = lookup.lookup_complete and not has_relative_stereo
        for row in lookup.records:
            source = row.get("source") or {}
            original = (source.get("raw_fields") or {}).get("source_observation") or {}
            if original.get("observation_id", row["observation_id"]) != row["observation_id"]:
                complete = False
                continue
            graph = _reported_graph(row, original, identity.reaction_id)
            if graph is None:
                complete = False
                continue
            if graph != target:
                continue
            display = row["reaction_smiles"]
            if has_relative_stereo:
                display = f"{graph[0]}>{split_reaction_fields(display)[1]}>{graph[1]}"
            records.append(_reported_experiment(row, references.get(row.get("reference_id"), {}), display))
    except (OSError, sqlite3.Error, ZstdError, ValueError, KeyError, TypeError, AttributeError):
        return ReportedExperimentLookup.unavailable(query_warnings=warnings)
    status = "found" if records else "not_found" if complete else "incomplete"
    scope = f"{lookup.scope}_enhanced_stereo_partial" if has_relative_stereo else lookup.scope
    return ReportedExperimentLookup(status, scope, complete, lookup.truncated,
                                    lookup.candidates_examined, tuple(records), query_warnings=warnings)
