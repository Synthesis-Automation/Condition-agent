"""Check supplied atom assignments against complete map-free skeletal embeddings."""

from __future__ import annotations

from functools import lru_cache

from rdkit import Chem

from ..reaction_models import MappingAgreement
from .reaction_smiles import split_reaction_fields
from .rdkit_utils import parse_smiles


# Exhaust the embeddings within the bound. A truncated enumeration cannot
# establish which pair of chemically distinct positions participated.
_MAX_EMBEDDINGS = 32
_MAX_SCAFFOLD_ATOMS = 80
_COVALENT_BONDS = frozenset((
    Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE, Chem.BondType.AROMATIC,
))


def _skeleton(molecule: Chem.Mol) -> Chem.Mol:
    """Keep element, isotope and adjacency in the original atom order."""
    skeleton = Chem.RWMol()
    for atom in molecule.GetAtoms():
        node = Chem.Atom(atom.GetAtomicNum())
        node.SetIsotope(atom.GetIsotope())
        node.SetNoImplicit(True)
        skeleton.AddAtom(node)
    for bond in molecule.GetBonds():
        skeleton.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    result = skeleton.GetMol()
    result.UpdatePropertyCache(strict=False)
    return result


def _numbered_identity(molecule: Chem.Mol, indices: tuple[int, ...]) -> str:
    """Distinguish rooted positions using complete stereochemical graph identity."""
    labelled = Chem.Mol(molecule)
    for label, index in enumerate(indices, 1):
        labelled.GetAtomWithIdx(index).SetAtomMapNum(label)
    return Chem.MolToCXSmiles(
        labelled, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_ENHANCEDSTEREO,
    )


def _bond_edit_count(reactant: Chem.Mol, product: Chem.Mol, assignment: tuple[int, ...]) -> int:
    """Count formed, broken and order-changed bonds using product-index coordinates."""
    def bonds(molecule: Chem.Mol, indices: tuple[int, ...]) -> dict[tuple[int, int], Chem.BondType]:
        return {
            tuple(sorted((indices[b.GetBeginAtomIdx()], indices[b.GetEndAtomIdx()]))): b.GetBondType()
            for b in molecule.GetBonds()
        }

    before = bonds(reactant, assignment)
    after = bonds(product, tuple(range(product.GetNumAtoms())))
    return sum(before.get(edge) != after.get(edge) for edge in before.keys() | after.keys())


def _one_chemical_assignment(
    reactant: Chem.Mol, product: Chem.Mol, matches: tuple[tuple[int, ...], ...],
) -> bool:
    """Join assignments equivalent under whole-reactant or whole-product symmetry."""
    if len(matches) == 1:
        return True
    # Each embedding assigns reactant indices to product indices. Equal
    # labelled product strings prove exact equivalence on the product side.
    # Invert the assignment to make the analogous test on the reactant side.
    identities = []
    for match in matches:
        inverse = tuple(sorted(range(len(match)), key=match.__getitem__))
        identities.append((_numbered_identity(reactant, inverse), _numbered_identity(product, match)))
    reached = {0}
    pending = [0]
    while pending:
        left, right = identities[pending.pop()]
        for index, (other_left, other_right) in enumerate(identities):
            if index not in reached and (left == other_left or right == other_right):
                reached.add(index)
                pending.append(index)
    return len(reached) == len(matches)


@lru_cache(maxsize=4096)
def assess_mapping_agreement(reaction_smiles: str) -> MappingAgreement | None:
    """Corroborate a complete single-substrate skeletal assignment without atom maps.

    Nucleus and map-uniqueness checks apply across components. A scaffold
    comparison requires all atoms and edges of the skeleton on both sides.
    The symmetry comparison retains changed bond orders, hydrogen counts and
    stereochemistry. A conflicting alternative must explain the skeleton
    with strictly fewer bond edits than the supplied assignment.
    """
    if ":" not in reaction_smiles:
        return None
    parts = split_reaction_fields(reaction_smiles)
    if len(parts) != 3 or not parts[0] or not parts[2]:
        return None
    if ":" not in parts[0] and ":" not in parts[2]:
        return None
    left, right = parse_smiles(parts[0]), parse_smiles(parts[2])
    if left is None or right is None:
        return None
    sources = [a for a in left.GetAtoms() if a.GetAtomMapNum()]
    targets = [a for a in right.GetAtoms() if a.GetAtomMapNum()]
    if not sources and not targets:
        return None
    origins = {atom.GetAtomMapNum(): atom for atom in sources}
    destinations = {atom.GetAtomMapNum(): atom for atom in targets}
    if len(origins) != len(sources) or len(destinations) != len(targets):
        return MappingAgreement("conflicting", "duplicate_atom_maps", method="mapped_atom_identity")
    for number in origins.keys() & destinations.keys():
        before, after = origins[number], destinations[number]
        if (before.GetAtomicNum(), before.GetIsotope()) != (after.GetAtomicNum(), after.GetIsotope()):
            return MappingAgreement("conflicting", "mapped_nucleus_differs", method="mapped_atom_identity")
    if len(origins) != left.GetNumAtoms() or len(destinations) != right.GetNumAtoms():
        return MappingAgreement("inconclusive", "partial_atom_mapping")
    if (
        len(Chem.GetMolFrags(left)) != 1 or len(Chem.GetMolFrags(right)) != 1
        or origins.keys() != destinations.keys() or left.GetNumBonds() != right.GetNumBonds()
    ):
        return MappingAgreement("inconclusive", "requires_one_complete_conserved_scaffold")
    if left.GetNumAtoms() > _MAX_SCAFFOLD_ATOMS:
        return MappingAgreement("inconclusive", "scaffold_atom_limit")
    if any(
        bond.GetBondType() not in _COVALENT_BONDS
        for molecule in (left, right) for bond in molecule.GetBonds()
    ):
        return MappingAgreement("inconclusive", "unsupported_scaffold_bond")
    source_skeleton, target_skeleton = _skeleton(left), _skeleton(right)
    if Chem.MolToSmiles(source_skeleton) != Chem.MolToSmiles(target_skeleton):
        return MappingAgreement("inconclusive", "no_conserved_skeleton_embedding")
    embeddings = target_skeleton.GetSubstructMatches(
        source_skeleton, uniquify=False, maxMatches=_MAX_EMBEDDINGS + 1,
    )
    if len(embeddings) > _MAX_EMBEDDINGS:
        return MappingAgreement("inconclusive", "embedding_limit")
    matches = tuple(match for match in embeddings if all(
        left.GetAtomWithIdx(i).GetIsotope() == right.GetAtomWithIdx(j).GetIsotope()
        for i, j in enumerate(match)
    ))
    if not matches:
        return MappingAgreement("inconclusive", "no_conserved_skeleton_embedding")
    if not _one_chemical_assignment(left, right, matches):
        return MappingAgreement("inconclusive", "distinct_map_free_assignments", alternative_count=len(matches))
    supplied = tuple(destinations[a.GetAtomMapNum()].GetIdx() for a in left.GetAtoms())
    if supplied in matches:
        return MappingAgreement("corroborated", "conserved_skeleton_agrees", alternative_count=len(matches))
    if _bond_edit_count(left, right, supplied) <= _bond_edit_count(left, right, matches[0]):
        return MappingAgreement(
            "inconclusive", "supplied_bond_edits_at_least_as_parsimonious", alternative_count=len(matches),
        )
    return MappingAgreement(
        "conflicting", "supplied_assignment_changes_conserved_skeleton",
        alternative_count=len(matches), map_free_product_indices=matches[0],
    )


def supplied_mapping_conflict(reaction_smiles: str) -> bool:
    """Return whether current graph checks contradict a stored supplied assignment."""
    agreement = assess_mapping_agreement(reaction_smiles)
    return agreement is not None and agreement.status == "conflicting"
