"""Plan a reviewable one-factor HTE panel from resolved materials and recorded screens."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import dataclass, replace

from condition_registry import get_registry
from condition_registry.identity import MaterialIdentity
from condition_registry.screening import (
    DEFINITION_VERSION as SCREENING_VERSION,
    coupling_motif,
    screening_anchor_issue,
    screening_issue,
)
from condition_registry.similarity import SubstanceProfile, substance_profile
from condition_recommender.hte_selection import (
    DEFINITION_VERSION as SELECTION_VERSION,
    DEFAULT_MINIMUM_EXPERIMENTS,
    OBJECTIVES,
    PanelCandidate,
    PanelPick,
    select_alternatives,
    validate_budget,
    validate_objective,
)

from .behavior import ROCHE_ROLES, BehaviorEvidence
from .library import CatalystForm, Chemical, ReagentLibrary, ReagentReport
from .panel_context import PanelContext, PanelContexts, context_menu, scope_evidence
from .products import Product
from .similarity import SimilarityEngine, similarity_roles

SOURCING = ("all", "supported", "linked")


@dataclass(frozen=True)
class HteOptions:
    """The available axes for a specific resolved lookup."""

    query: str
    roles: tuple[str, ...]
    precursors: tuple[str, ...]
    locked_precursor: str
    objectives: tuple[str, ...] = OBJECTIVES


@dataclass(frozen=True)
class Proposal:
    """A pending listing with independent corroboration, still requiring review."""

    supplier: str
    code: str
    form: str
    source_url: str
    as_of: str


@dataclass(frozen=True)
class PanelMaterial:
    """Identity and commercial evidence scoped to the material actually varied."""

    substance_id: str
    name: str
    cas: str | None
    smiles: str | None
    products: tuple[Product, ...]
    corroborated: tuple[Proposal, ...]
    supplier_status: str
    warnings: tuple[str, ...]

    @property
    def supply_rank(self) -> int:
        """Prefer exact links, then pending corroborated proposals, in ties."""
        return 2 if self.products else int(bool(self.corroborated))


@dataclass(frozen=True)
class PanelWell:
    """A proposed test. A bound ligand explains the graph and is never a second input."""

    number: int
    strategy: str
    reason: str
    material: PanelMaterial
    ligand: Chemical | None
    form_source: str
    structure: float | None
    min_distance: float | None
    behavior: BehaviorEvidence | None


@dataclass(frozen=True)
class HtePanel:
    """An ordered, single-variable proposal with support and explicit shortfalls."""

    query: str
    scope: str
    identity: MaterialIdentity
    role: str
    precursor: str
    budget: int
    objective: str
    context: PanelContext | None
    sourcing: str
    minimum_experiments: int
    exclude: tuple[str, ...]
    eligible: int
    unfilled: int
    exclusions: dict[str, int]
    wells: tuple[PanelWell, ...]
    warnings: tuple[str, ...]
    registry_version: str
    product_version: str
    reviews_version: str
    catalog_revision: str | None
    source_sha256: str | None
    rdkit_version: str
    profile_version: str
    screening_version: str = SCREENING_VERSION
    selection_version: str = SELECTION_VERSION
    schema_version: str = "reagent_hte.v1"


def _forms(library: ReagentLibrary) -> dict[tuple[str, str], CatalystForm]:
    """Require a single mapping in both directions. Never guess a missing complex."""
    by_material = defaultdict(set)
    by_ligand = defaultdict(set)
    forms = {}
    for form in library.forms:
        if form.substance_id and form.ligand_id:
            key = form.ligand_id, form.precursor
            by_material[form.substance_id].add(key)
            by_ligand[key].add(form.substance_id)
            forms[key] = form
    return {
        key: form
        for key, form in forms.items()
        if len(by_material[form.substance_id]) == len(by_ligand[key]) == 1
    }


def _resolved(report: ReagentReport) -> bool:
    return bool(
        report.status == "resolved"
        and report.substance
        and not report.substance.caution
        and "INCOMPLETE_REGISTRY_GRAPH" not in report.warnings
    )


def _axis_issue(chemical: Chemical, profile: SubstanceProfile) -> str:
    if profile.role == "solvent" and set(chemical.possible_roles) & {"acid", "base"}:
        return "acid_or_base_solvent"
    if profile.smiles:
        identity = get_registry().resolve_identifier(
            profile.smiles, identifier_type="smiles"
        )
        if (
            not identity.substance
            or identity.substance.substance_id != chemical.substance_id
        ):
            return "nonunique_graph"
    return screening_anchor_issue(profile)


def hte_options(report: ReagentReport, library: ReagentLibrary) -> HteOptions | None:
    """Identify usable reference roles and any required complex form."""
    if not _resolved(report):
        return None
    sid = report.substance.substance_id
    forms = _forms(library)
    bound = next((f for f in forms.values() if f.substance_id == sid), None)
    if bound:
        report = library.lookup(bound.ligand_id)
        if not _resolved(report):
            return None
    roles = tuple(
        role
        for role in similarity_roles(report)
        if (not bound or role == "ligand")
        and not _axis_issue(
            report.substance, substance_profile(report.substance.smiles, role)
        )
    )
    if not roles:
        return None
    if bound:
        return HteOptions(sid, roles, (bound.precursor,), bound.precursor)
    choices = tuple(
        sorted(
            precursor
            for (ligand_id, precursor), form in forms.items()
            if "ligand" in roles
            and ligand_id == sid
            and _resolved(library.lookup(form.substance_id))
        )
    )
    return HteOptions(sid, roles, choices, "")


def _material(engine: SimilarityEngine, item: Chemical, bound: bool) -> PanelMaterial:
    """Check the complete test material. An ingredient-only offer cannot qualify."""
    sid = item.substance_id
    forms = ("complex",) if bound else ("substance", "hydrate")
    products = tuple(p for p in engine.linked_products(sid) if p.form in forms)
    pending = []
    board = engine.board
    if board and not products and board.pending_products(sid):
        for check in board.supplier_checks(sid):
            source = check["source"]
            if check["status"] == "corroborated" and source and source["form"] in forms:
                pending.append(
                    Proposal(
                        check["supplier"],
                        check["code"],
                        source["form"],
                        source["source_url"],
                        source["as_of"],
                    )
                )
    warnings = []
    if not item.smiles:
        warnings.append(
            "No registered whole-complex drawing. Check the mapped precursor before use."
        )
    status = engine.supplier_status(sid)
    if not products and engine.linked_products(sid):
        status = "No linked product for this form"
    return PanelMaterial(
        sid,
        item.name,
        item.cas,
        item.smiles,
        products,
        tuple(pending),
        status,
        tuple(warnings),
    )


@dataclass(frozen=True)
class _Entry:
    """The whole test material and the ingredient whose graph defines distance."""

    material: PanelMaterial
    axis: Chemical
    form_source: str = ""


def _entry(
    engine: SimilarityEngine, axis: Chemical, form: CatalystForm | None
) -> _Entry | None:
    if form is None:
        return _Entry(_material(engine, axis, False), axis)
    complex_report = engine.library.lookup(form.substance_id)
    if not _resolved(complex_report):
        return None
    material = _material(engine, complex_report.substance, True)
    return _Entry(replace(material, name=form.name), axis, form.source)


def _pool(
    engine: SimilarityEngine,
    reference: _Entry,
    profile: SubstanceProfile,
    precursor: str,
    sourcing: str,
    forms: dict[tuple[str, str], CatalystForm],
    exclude: set[str],
    counts: Counter[str],
    *,
    amide_transfer: bool = False,
) -> Iterator[_Entry]:
    """Apply constraints before any fingerprint or screen comparisons."""
    for axis in engine.role_candidates(profile.role, reference.axis.substance_id):
        sid = axis.substance_id
        form = forms.get((sid, precursor)) if precursor else None
        if precursor and not form:
            counts["no_exact_precursor"] += 1
            continue
        if sid in exclude or (form and form.substance_id in exclude):
            counts["excluded"] += 1
            continue
        other = substance_profile(axis.smiles, profile.role)
        issue = _axis_issue(axis, other)
        if not issue:
            if amide_transfer and coupling_motif(profile):
                issue = "" if coupling_motif(other) else "unsupported_activation_motif"
            else:
                issue = screening_issue(profile, other)
        if issue:
            counts[issue] += 1
            continue
        entry = _entry(engine, axis, form)
        if not entry:
            counts["unresolved_complex"] += 1
            continue
        if entry.material.supply_rank < SOURCING.index(sourcing):
            counts["supplier_evidence"] += 1
            continue
        yield entry


def _well(
    number: int,
    entry: _Entry,
    pick: PanelPick | None = None,
    evidence: BehaviorEvidence | None = None,
) -> PanelWell:
    strategy = pick.strategy if pick else "reference"
    if strategy == "reference":
        reason = "Reference for this screen. Hold all other conditions fixed."
    elif strategy == "matched":
        reason = (
            f"Matched Roche measurements in {evidence.experiments} experiments "
            f"across {evidence.matched_groups} backgrounds."
        )
    elif strategy == "close":
        reason = f"Closest remaining structure to the reference (Tanimoto {pick.structure:.3f})."
    elif strategy == "diverse":
        reason = f"Farthest from its nearest earlier selection (distance {pick.min_distance:.3f})."
    elif strategy == "higher_area":
        plates = "plate" if evidence.plates == 1 else "plates"
        experiments = "experiment" if evidence.experiments == 1 else "experiments"
        reason = (
            f"Median LC area change vs reference {evidence.plate_median_delta:+.3g} "
            f"points across {evidence.plates} matched {plates} "
            f"from {evidence.experiments} {experiments}."
        )
    elif strategy == "frequent":
        noun = "well" if evidence.candidate_wells == 1 else "wells"
        reason = (
            f"Frequency fallback based on {evidence.candidate_wells:,} Roche {noun}."
        )
        if evidence.plate_median_delta is not None:
            experiments = "experiment" if evidence.experiments == 1 else "experiments"
            reason += (
                f" Matched median LC area change {evidence.plate_median_delta:+.3g} "
                f"points across {evidence.experiments} {experiments}."
            )
    elif strategy == "nearest":
        reason = (
            "Structural fallback without available Roche evidence for this form "
            f"(Tanimoto {pick.structure:.3f})."
        )
    else:
        raise ValueError(f"Unknown HTE strategy {strategy!r}")
    return PanelWell(
        number,
        strategy,
        reason,
        entry.material,
        entry.axis if entry.form_source else None,
        entry.form_source,
        pick.structure if pick else None,
        pick.min_distance if pick else None,
        evidence,
    )


def _resolve_exclusions(
    library: ReagentLibrary, labels: tuple[str, ...], reference: _Entry, scope: str
) -> set[str]:
    if not isinstance(labels, (list, tuple)) or not all(
        isinstance(s, str) for s in labels
    ):
        raise ValueError("Provide a list of materials to exclude.")
    result = set()
    for label in labels:
        report = library.lookup(label, scope=scope)
        if report.status != "resolved" or not report.substance:
            raise ValueError(f"Resolve the exclusion {label!r} to one registry ID.")
        sid = report.substance.substance_id
        if sid in {reference.material.substance_id, reference.axis.substance_id}:
            raise ValueError("The reference and its bound ligand cannot be excluded.")
        result.add(sid)
    return result


def _reference(
    engine: SimilarityEngine,
    query: str,
    scope: str,
    role: str,
    precursor: str,
) -> tuple[ReagentReport, str, str, _Entry, dict[tuple[str, str], CatalystForm]]:
    """Resolve the same reference for menu discovery and panel selection."""
    library = engine.library
    report = library.lookup(query, scope=scope)
    options = hte_options(report, library)
    if not options:
        raise ValueError(
            "Choose a resolved material or mapped complex with an "
            "undisputed, supported structure for the varied ingredient."
        )
    if not role and len(options.roles) == 1:
        role = options.roles[0]
    if role not in options.roles:
        raise ValueError("Choose a supported role from " + ", ".join(options.roles))
    precursor = precursor or options.locked_precursor
    if precursor and (role != "ligand" or precursor not in options.precursors):
        raise ValueError(
            "Select an exact precursor available for this ligand or complex."
        )
    forms = _forms(library)
    axis = report.substance
    if options.locked_precursor:
        bound = next(f for f in forms.values() if f.substance_id == options.query)
        axis = library.lookup(bound.ligand_id).substance
    form = forms[axis.substance_id, precursor] if precursor else None
    reference = _entry(engine, axis, form)
    if not reference:
        raise ValueError("The selected reference complex could not be verified.")
    return report, role, precursor, reference, forms


def panel_contexts(
    query: str,
    *,
    engine: SimilarityEngine | None = None,
    role: str = "",
    scope: str = "",
    precursor: str = "",
    reaction_smiles: str = "",
) -> PanelContexts:
    """Discover reported pairs and fixed catalyst systems for this reference."""
    engine = engine or SimilarityEngine()
    _, role, precursor, reference, _ = _reference(engine, query, scope, role, precursor)
    index = None if role not in ROCHE_ROLES or (role == "ligand" and not precursor) else engine.behavior_index()
    return context_menu(
        index, role, reference.axis.substance_id, precursor, reaction_smiles
    )


def design_panel(
    query: str,
    *,
    engine: SimilarityEngine | None = None,
    role: str = "",
    scope: str = "",
    budget: int = 8,
    objective: str = "balanced",
    precursor: str = "",
    sourcing: str = "all",
    minimum_experiments: int = DEFAULT_MINIMUM_EXPERIMENTS,
    exclude: tuple[str, ...] = (),
    reaction_smiles: str = "",
    reaction: str = "",
    partners: tuple[str, ...] = (),
    catalyst: str = "",
    ligand: str = "",
) -> HtePanel:
    """Propose a one-factor panel with optional reaction-specific Roche evidence.

    The source filters apply to both measured outcomes and usage counts.
    Supply filters apply to alternatives. No quantities or reaction compatibility
    are inferred.
    """
    validate_budget(budget, minimum_experiments)
    validate_objective(objective)
    if sourcing not in SOURCING:
        raise ValueError("Choose all, supported or linked supplier evidence.")
    engine = engine or SimilarityEngine()
    library = engine.library
    report, role, precursor, reference, forms = _reference(
        engine, query, scope, role, precursor
    )
    axis = reference.axis
    excluded = _resolve_exclusions(library, exclude, reference, scope)
    free = role == "ligand" and not precursor
    index, context = scope_evidence(
        None if free or role not in ROCHE_ROLES else engine.behavior_index(),
        role,
        axis.substance_id,
        precursor,
        reaction_smiles=reaction_smiles,
        reaction=reaction,
        partners=partners,
        catalyst=catalyst,
        ligand=ligand,
    )
    profile = substance_profile(axis.smiles, role)
    counts = Counter()
    pool = {
        e.material.substance_id: e
        for e in _pool(
            engine, reference, profile, precursor, sourcing, forms, excluded, counts
        )
    }
    evidence = {}
    choices = []
    for sid, entry in pool.items():
        pair = (
            index.compare(
                role,
                axis.substance_id,
                entry.axis.substance_id,
                precursor=precursor or None,
            )
            if index
            else None
        )
        evidence[sid] = pair
        choices.append(
            PanelCandidate(
                substance_id=sid,
                smiles=entry.axis.smiles,
                experiments=pair.experiments if pair else 0,
                matched_groups=pair.matched_groups if pair else 0,
                supply_rank=entry.material.supply_rank,
                candidate_wells=pair.candidate_wells if pair else 0,
                plate_median_delta=pair.plate_median_delta if pair else None,
            )
        )
    picks = select_alternatives(
        profile.smiles,
        tuple(choices),
        role=role,
        budget=budget,
        objective=objective,
        minimum_experiments=minimum_experiments,
    )
    wells = [_well(1, reference)]
    for pick in picks:
        sid = pick.substance_id
        wells.append(_well(len(wells) + 1, pool[sid], pick, evidence[sid]))
    warnings = [
        "Review compatibility, formulation and stock before use. This proposal varies one factor."
    ]
    if context:
        warnings.append(
            "Roche reports partner groups without substrate structures. Context matches are approximate."
        )
        if context.handles:
            warnings.extend(context.handles.warnings)
        if not context.wells:
            warnings.append(
                "No matching Roche evidence. Selection uses structure only."
            )
        elif not context.reference_wells:
            warnings.append(
                "No reference wells in this context. Only usage and structural evidence are available."
            )
        elif not any(pair and pair.experiments for pair in evidence.values()):
            warnings.append(
                "No matched measurements for eligible alternatives in this context."
            )
    if precursor:
        warnings.append(
            "Use each listed complex as one material. Its bound ligand is shown for comparison only."
        )
    if free:
        warnings.append(
            "Free ligands have no matched data here. Roche reports bound ligands in complexes."
        )
    elif role not in ROCHE_ROLES:
        warnings.append("No dedicated Roche field for this role. Selection uses structure only.")
    elif index:
        warnings.append(
            "Roche support counts matched backgrounds. Missing readout labels exclude nearly all zero-area wells. "
            "LC areas cannot predict yield."
        )
    else:
        warnings.append(
            "Roche data are unavailable or disabled. Only structural selections were possible."
        )
    if objective == "performance" and picks:
        higher = sum(p.strategy == "higher_area" for p in picks)
        if higher < len(picks):
            warnings.append(
                f"{higher} of {len(picks)} alternatives have higher matched median LC "
                f"area with at least {minimum_experiments} experiments. "
                "Fallback picks may perform worse than the reference."
            )
    if reference.material.supply_rank < SOURCING.index(sourcing):
        warnings.append(
            "The reference lacks the requested supplier evidence. The filter applies to alternatives."
        )
    if len(wells) < budget:
        warnings.append(
            f"{budget - len(wells)} wells left open. No more distinct candidates meet these constraints."
        )
    return HtePanel(
        query=query,
        scope=scope,
        identity=report.identity,
        role=role,
        precursor=precursor,
        budget=budget,
        objective=objective,
        sourcing=sourcing,
        context=context,
        minimum_experiments=minimum_experiments,
        exclude=tuple(sorted(excluded)),
        eligible=len(pool),
        unfilled=budget - len(wells),
        exclusions=dict(sorted(counts.items())),
        wells=tuple(wells),
        warnings=tuple(warnings),
        registry_version=library.registry_version,
        product_version=library.product_version,
        reviews_version=library.reviews_version,
        catalog_revision=engine.board.revision if engine.board else None,
        source_sha256=index.source_sha256 if index else None,
        rdkit_version=profile.rdkit_version,
        profile_version=profile.definition_version,
    )
