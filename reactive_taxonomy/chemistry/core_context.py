"""Graph observations for projecting a mapped construction into a target region."""

from __future__ import annotations

from rdkit import Chem

from .reaction_smiles import split_reaction_fields


def ring_carbonyl_sites(molecule: Chem.Mol) -> frozenset[int]:
    """Find ring carbons with an exocyclic double bond to oxygen in this drawing."""
    return frozenset(
        atom.GetIdx() for atom in molecule.GetAtoms()
        if atom.GetAtomicNum() == 6 and atom.IsInRing() and any(
            bond.GetBondType() == Chem.BondType.DOUBLE and not bond.IsInRing()
            and bond.GetOtherAtom(atom).GetAtomicNum() == 8
            for bond in atom.GetBonds()
        )
    )


def competing_ring_origins(mapped: str) -> tuple[tuple[int, int, int], ...]:
    """Report a competing retained contact without inferring an alternative map.

    At a newly formed ring bond A–B, the supplied origin of B has kept another
    ring contact. A lost neighbor of A of the same element and isotope as B
    could instead explain the A–B contact. This is a local ambiguity caution,
    never a correction of the supplied map. All three numbers are map labels
    from that record, in the order (A, B, lost neighbor).
    """
    left, _, right = split_reaction_fields(mapped)
    before, after = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if before is None or after is None:
        return ()
    origin = {a.GetAtomMapNum(): a for a in before.GetAtoms()}
    final = {a.GetAtomMapNum(): a for a in after.GetAtoms()}
    if (0 in origin or len(origin) != before.GetNumAtoms() or len(final) != after.GetNumAtoms()
            or not final.keys() <= origin.keys()):
        return ()

    def nucleus(atom: Chem.Atom) -> tuple[int, int]:
        return atom.GetAtomicNum(), atom.GetIsotope()

    if any(nucleus(origin[i]) != nucleus(a) for i, a in final.items()):
        return ()
    neighbors = {i: {b.GetAtomMapNum() for b in a.GetNeighbors()} for i, a in origin.items()}
    candidates = set()
    for i, atom in final.items():
        lost = neighbors[i] - final.keys()
        if not lost:
            continue
        for bond in atom.GetBonds():
            if not bond.IsInRing():
                continue
            other = bond.GetOtherAtom(atom)
            j = other.GetAtomMapNum()
            if j in neighbors[i] or not any(
                b.IsInRing() and b.GetOtherAtom(other).GetAtomMapNum() in neighbors[j]
                for b in other.GetBonds()
            ):
                continue
            candidates.update((i, j, k) for k in lost if nucleus(origin[k]) == nucleus(other))
    return tuple(sorted(candidates))
