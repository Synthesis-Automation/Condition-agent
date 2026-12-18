"""Data-independent graph audit of proposed forward reaction sequences.

A route can be convergent. An intermediate must be drawn exactly where it is
used. Structural alerts prompt review and never imply an experimental outcome.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Any

from rdkit import Chem, rdBase

from .chemistry.mapping_agreement import assess_mapping_agreement
from .chemistry.molecule_components import canonical_molecule_components
from .chemistry.rdkit_utils import parse_smiles
from .chemistry.reaction_smiles import split_reaction_fields
from .chemistry.scaffold_consistency import (
    RingInventory, carbon_block_growth, carbon_contraction_sites,
    cleavage_skeleton_change, ring_change, ring_inventory,
)
from .chemistry.source_mapping import mapped_atom_identities, product_atom_origins_agree
from .chemistry.stereo_retention import (
    STEREO_RETENTION_VERSION, alkene_retention_warnings, retention_warnings,
)
from .reaction_bond_changes import supplied_map_bond_changes


_MAX_STEPS = 100
_MAX_CHARACTERS = 12000
_Coord = tuple[int, int]
_Mols = tuple[Chem.Mol, ...]
_LIMITATIONS = (
    "Advisory only. A clear screen does not establish feasibility, selectivity or precedent.",
    "Carbon counts use the written components once each. Reagents or equivalents may be missing.",
    "Ring changes can be intentional. Map-free comparisons do not establish atom origins.",
    "Stereo review covers assigned tetrahedral carbons and alkenes with comparable local ligands.",
    "Molecular handoffs retain isotopes, charges and stereochemistry. Agents do not link steps.",
)


@dataclass(frozen=True)
class ConsistencyFinding:
    """One observation. Step numbers start at one, component and atom indices at zero."""

    step: int | None
    code: str
    severity: str
    message: str
    basis: str
    reactant_atom: _Coord | None = None
    product_atom: _Coord | None = None


@dataclass(frozen=True)
class MappedBondChange:
    """A supplied-map bond difference between two retained atoms."""

    atom_maps: tuple[int, int]
    change_type: str
    old_order: str | None
    new_order: str | None


@dataclass(frozen=True)
class StepConsistency:
    """Observed properties of a single forward reaction and its branch links."""

    step: int
    reaction_smiles: str
    reactants: tuple[str, ...] = ()
    products: tuple[str, ...] = ()
    depends_on: tuple[int, ...] = ()
    mapping_status: str = "unavailable"
    mapped_bond_changes: tuple[MappedBondChange, ...] = ()
    reactant_carbons: int | None = None
    product_carbons: int | None = None
    reactant_rings: RingInventory | None = None
    product_rings: RingInventory | None = None


@dataclass(frozen=True)
class RouteConsistencyReport:
    """A serializable screen with no scoring or ranking side effects."""

    status: str
    target_smiles: str | None
    target_match: str
    step_count: int
    steps: tuple[StepConsistency, ...]
    findings: tuple[ConsistencyFinding, ...]
    limitations: tuple[str, ...] = _LIMITATIONS
    ranking_impact: str = "none"
    rdkit_version: str = rdBase.rdkitVersion
    schema_version: str = "route_consistency.v1"
    definition_version: str = "route_consistency_rules.v3"
    stereo_version: str = STEREO_RETENTION_VERSION

    def to_dict(self) -> dict[str, Any]:
        """Retain the original reaction strings, evidence and limitations."""
        return asdict(self)


def _parse_side(value: str) -> _Mols:
    # RDKit would otherwise consume a trailing name or condition as metadata.
    if not value or not value.isascii() or any(
        c.isspace() or not c.isprintable() or c in "|~" for c in value
    ):
        raise ValueError("Supply plain component SMILES without names or conditions.")
    mol = parse_smiles(value)
    if mol is None or not mol.GetNumAtoms() or any(not a.GetAtomicNum() for a in mol.GetAtoms()):
        raise ValueError("Supply a concrete, sanitizable molecular graph.")
    return Chem.GetMolFrags(mol, asMols=True)


def _carbons(mols: _Mols) -> int:
    return sum(a.GetAtomicNum() == 6 for m in mols for a in m.GetAtoms())


def _atom_index(mols: _Mols) -> dict[int, _Coord]:
    return {
        atom.GetAtomMapNum(): (i, atom.GetIdx())
        for i, mol in enumerate(mols) for atom in mol.GetAtoms() if atom.GetAtomMapNum()
    }


def _mapping(
    reaction: str, left: _Mols, agents: _Mols, right: _Mols,
) -> tuple[str, dict[_Coord, _Coord] | None, tuple[MappedBondChange, ...]]:
    """Check map identity before using any claims about individual atoms."""
    source = [x for m in left for x in mapped_atom_identities(m)]
    product = [x for m in right for x in mapped_atom_identities(m)]
    other = [x for m in agents for x in mapped_atom_identities(m)]
    inputs = source + other
    if not any(n for n, _, _ in inputs + product):
        return "absent", None, ()
    for side in (inputs, product):
        numbered = [n for n, _, _ in side if n]
        if len(set(numbered)) != len(numbered):
            return "duplicate_atom_maps", None, ()
    nuclei = {n: (z, isotope) for n, z, isotope in inputs if n}
    if any(n in nuclei and nuclei[n] != (z, isotope) for n, z, isotope in product):
        return "mapped_nucleus_differs", None, ()
    if not product_atom_origins_agree(source, product):
        return "incomplete_product_origins", None, ()
    agreement = assess_mapping_agreement(reaction)
    if agreement and agreement.status == "conflicting":
        return agreement.reason, None, ()
    a, b = _atom_index(left), _atom_index(right)
    changes = tuple(
        MappedBondChange(tuple(edit["atom_maps"]), edit["change_type"],
                         edit["old_order"], edit["new_order"])
        for edit in supplied_map_bond_changes(reaction)
        if all(n in b for n in edit["atom_maps"])
    )
    return "product_origins_checked", {a[n]: b[n] for n in b}, changes


def _separate_edits(changes: tuple[MappedBondChange, ...], products: _Mols) -> bool:
    """Group edits sharing or adjoining atoms, without assuming intended chemistry."""
    if len(changes) < 2:
        return False
    atoms = {n for c in changes for n in c.atom_maps}
    edges = [c.atom_maps for c in changes]
    for mol in products:
        for bond in mol.GetBonds():
            pair = bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum()
            if all(n in atoms for n in pair):
                edges.append(pair)
    reached = {min(atoms)}
    while True:
        expanded = reached | {n for pair in edges if reached.intersection(pair) for n in pair}
        if expanded == reached:
            return expanded != atoms
        reached = expanded


def _check_mapping(
    n: int, reaction: str, left: _Mols, agents: _Mols, right: _Mols,
    findings: list[ConsistencyFinding],
) -> tuple[str, tuple[MappedBondChange, ...]]:
    status, mapping, changes = _mapping(reaction, left, agents, right)
    if status != "absent" and mapping is None:
        findings.append(ConsistencyFinding(
            n, "MAP_UNRESOLVED", "review",
            f"Check atom maps ({status.replace('_', ' ')}). Mapped edits and stereo withheld.",
            "supplied_atom_mapping",
        ))
        return status, changes
    if _separate_edits(changes, right):
        findings.append(ConsistencyFinding(
            n, "SEPARATE_EDIT_SITES", "review",
            "The supplied maps change bonds at separate sites. Check each intended transformation.",
            "supplied_atom_mapping",
        ))
    for warning in retention_warnings(left, right, correspondence=mapping):
        findings.append(ConsistencyFinding(
            n, "RETAINED_CENTER_INVERSION", "review",
            f"Components {warning.reactant[0]} to {warning.product[0]} (zero-based). "
            f"{warning.message}", warning.basis,
            warning.reactant, warning.product,
        ))
    for warning in alkene_retention_warnings(left, right, correspondence=mapping):
        findings.append(ConsistencyFinding(
            n, "RETAINED_ALKENE_REVERSAL", "review", warning.message, warning.basis,
            warning.reactant, warning.product,
        ))
    return status, changes


def _check_scaffold(
    n: int, left: _Mols, agents: _Mols, right: _Mols, findings: list[ConsistencyFinding],
) -> tuple[int, int, RingInventory, RingInventory]:
    a, b = _carbons(left), _carbons(right)
    if b > a:
        possible = _carbons(agents) >= b - a
        findings.append(ConsistencyFinding(
            n, "CARBON_SOURCE_GAP", "notice" if possible else "review",
            f"Reactants show {a} carbon atoms and products show {b}. "
            + ("Check whether an agent supplies carbon." if possible else
               "Check for missing equivalents, an omitted donor or an extra drawn carbon."),
            "written_component_counts",
        ))
    before, after = ring_inventory(left), ring_inventory(right)
    growth = carbon_block_growth(left, right) if a >= b and before == after else None
    if growth:
        findings.append(ConsistencyFinding(
            n, "CARBON_BLOCK_GROWTH", "review",
            f"The carbon skeleton grows from {list(growth[0])} to {list(growth[1])} "
            "carbons per connected C-C fragment despite no overall carbon gain. "
            "Check the new C-C linkage, carbon source or rearrangement.",
            "carbon_induced_components",
        ))
    elif a > b and len(left) == len(right) == 1:
        extra_edit = cleavage_skeleton_change(left[0], right[0])
        if extra_edit:
            findings.append(ConsistencyFinding(
                n, "ADDITIONAL_SKELETAL_EDIT", "notice",
                "No single cleavage gives the product skeleton. A fragment matches "
                f"with one additional internal carbon {extra_edit}. "
                "If only removing a group, check the retained chain length.",
                "single_cut_plus_carbon_bypass",
            ))
    if a == b + 1 and len(left) == len(right) == 1:
        sites = carbon_contraction_sites(left[0], right[0])
        if sites:
            findings.append(ConsistencyFinding(
                n, "SKELETAL_CARBON_LOSS", "review",
                f"Carbon count {a} to {b}. Bypassing one internal carbon at any of the "
                f"zero-based reactant indices {list(sites)} reproduces the product skeleton "
                "ignoring bond orders. Verify the carbon loss.",
                "single_carbon_bypass", (0, sites[0]) if len(sites) == 1 else None,
            ))
    change = ring_change(left, right, before, after)
    if change:
        message = {
            "RING_SIZE_REPLACED": "Check the proposed expansion, contraction or ring exchange.",
            "CARBOCYCLE_LOST_DURING_RING_FORMATION": "Check the disappearing all-carbon ring.",
            "RING_GRAPH_CHANGED": "Check the changed ring connectivity and heteroatom positions.",
            "RING_SUBSTITUTION_MOVED": "Check the relative positions of substituents on the ring.",
        }[change]
        extra = ""
        if before.carbocycles != after.carbocycles:
            extra = f" All-carbon rings {list(before.carbocycles)} to {list(after.carbocycles)}."
        # Ring exchange alone also occurs in valid rearrangements. Prioritize a
        # displaced carbon ring during annulation only if an entire lost ring
        # cannot simply have left with the departing fragment.
        removed = Counter(before.carbocycles) - Counter(after.carbocycles)
        displaced = bool(
            removed and len(after.sizes) > len(before.sizes) and a - b < min(removed)
        )
        severity = "review" if displaced or change == "RING_GRAPH_CHANGED" else "notice"
        findings.append(ConsistencyFinding(
            n, change, severity,
            f"Ring sizes {list(before.sizes)} to {list(after.sizes)}.{extra} {message}",
            "ring_graph_comparison",
        ))
    return a, b, before, after


def _check_step(
    n: int, reaction: str, prior: list[StepConsistency], findings: list[ConsistencyFinding],
) -> StepConsistency:
    fields = split_reaction_fields(reaction.strip())
    if len(fields) != 3 or not fields[0] or not fields[2]:
        findings.append(ConsistencyFinding(
            n, "INVALID_REACTION", "error", "Expected reactants>agents>products or reactants>>products.",
            "reaction_fields",
        ))
        return StepConsistency(n, reaction)
    try:
        left = _parse_side(fields[0])
        agents = _parse_side(fields[1]) if fields[1] else ()
        right = _parse_side(fields[2])
    except ValueError as exc:
        findings.append(ConsistencyFinding(n, "INVALID_STRUCTURE", "error", str(exc), "rdkit_parse"))
        return StepConsistency(n, reaction)
    inputs = canonical_molecule_components(fields[0], sort=False)
    products = canonical_molecule_components(fields[2], sort=False)
    if not inputs or not products:
        raise ValueError(f"Step {n} has unreadable components")
    # Match the entire written product, including counterions, and allow several
    # earlier branches to converge. Never use a matching spectator alone.
    available = Counter(inputs)
    links = []
    for previous in reversed(prior):
        needed = Counter(previous.products)
        if needed and needed <= available:
            links.append(previous.step)
            available.subtract(needed)
    mapping, edits = _check_mapping(n, reaction.strip(), left, agents, right, findings)
    a, b, before, after = _check_scaffold(n, left, agents, right, findings)
    return StepConsistency(
        n, reaction, inputs, products, tuple(reversed(links)), mapping, edits, a, b, before, after,
    )


def _check_handoffs(steps: list[StepConsistency], findings: list[ConsistencyFinding]) -> None:
    """Every intermediate must feed the final product through a directed dependency."""
    if any(not s.products for s in steps):
        return  # Do not cascade parse failures into inferred route errors.
    reached = {len(steps)}
    for step in reversed(steps):
        if step.step in reached:
            reached.update(step.depends_on)
        else:
            findings.append(ConsistencyFinding(
                step.step, "UNLINKED_INTERMEDIATE", "review",
                "The full product does not feed the final step. Check stereo, salts, byproducts "
                "and omitted or redundant branches.",
                "exact_material_handoff",
            ))


def _check_target(
    target: str | None, final: StepConsistency, findings: list[ConsistencyFinding],
) -> str:
    if target is None:
        return "not_requested"
    try:
        _parse_side(target.strip())
    except ValueError as exc:
        findings.append(ConsistencyFinding(None, "INVALID_TARGET", "error", str(exc), "rdkit_parse"))
        return "invalid"
    if not final.products:
        return "unavailable"
    expected = canonical_molecule_components(target.strip())
    if expected == tuple(sorted(final.products)):
        return "exact"
    # Accept added specificity only after exact constitutional identity and
    # a full match respecting every stereochemical constraint of the target.
    goal = parse_smiles(".".join(expected))
    drawn = parse_smiles(".".join(final.products))
    if goal is not None and drawn is not None:
        copies = [Chem.Mol(m) for m in (goal, drawn)]
        for mol in copies:
            Chem.RemoveStereochemistry(mol)
        if (Chem.MolToSmiles(copies[0]) == Chem.MolToSmiles(copies[1])
                and drawn.HasSubstructMatch(goal, useChirality=True)):
            return "more_specific_stereo"
    findings.append(ConsistencyFinding(
        final.step, "TARGET_MISMATCH", "review",
        "Final product differs from the exact supplied target. Check connectivity, stereochemistry, "
        "isotopes, charge and any extra components.",
        "exact_isomeric_identity",
    ))
    return "mismatch"


def check_route_consistency(
    reactions: Sequence[str], *, target_smiles: str | None = None,
) -> RouteConsistencyReport:
    """Screen a forward list of plain reaction SMILES, including convergent branches.

    Give every step one product material, retaining its counterions. All incoming
    intermediates must occur in reactants. The last product is compared to the
    optional target, distinguishing exact identity from added stereochemistry.
    Incomplete product origins disable parity inference on that step.
    """
    if (
        isinstance(reactions, (str, bytes)) or not isinstance(reactions, Sequence)
        or not 1 <= len(reactions) <= _MAX_STEPS
    ):
        raise ValueError(f"Supply a sequence of 1 to {_MAX_STEPS} forward reactions")
    if target_smiles is not None and (
        not isinstance(target_smiles, str) or len(target_smiles) > _MAX_CHARACTERS
    ):
        raise ValueError(f"Target must be SMILES text up to {_MAX_CHARACTERS} characters")
    steps: list[StepConsistency] = []
    findings: list[ConsistencyFinding] = []
    for n, rx in enumerate(reactions, 1):
        if not isinstance(rx, str) or len(rx) > _MAX_CHARACTERS:
            raise ValueError(f"Step {n} must be reaction text up to {_MAX_CHARACTERS} characters")
        steps.append(_check_step(n, rx, steps, findings))
    _check_handoffs(steps, findings)
    match = _check_target(target_smiles, steps[-1], findings)
    severity = {f.severity for f in findings}
    status = "invalid" if "error" in severity else "review" if findings else "no_findings"
    return RouteConsistencyReport(
        status, target_smiles, match, len(steps), tuple(steps), tuple(findings),
    )
