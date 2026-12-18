"""Map-free observations on the cyclic skeleton of a drawn reaction.

These graph invariants do not establish which individual atoms were retained.
Ring perception uses RDKit's symmetrized smallest set of smallest rings.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

from rdkit import Chem


@dataclass(frozen=True)
class RingInventory:
    """Ring sizes and sizes of cycles containing only carbon atoms."""

    sizes: tuple[int, ...]
    carbocycles: tuple[int, ...]


def ring_inventory(molecules: tuple[Chem.Mol, ...]) -> RingInventory:
    """Count all written cycles, without picking the largest component."""
    sizes = []
    carbon = []
    for mol in molecules:
        for ring in mol.GetRingInfo().AtomRings():
            sizes.append(len(ring))
            if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in ring):
                carbon.append(len(ring))
    return RingInventory(tuple(sorted(sizes)), tuple(sorted(carbon)))


def _ring_key(mol: Chem.Mol, *, sites: bool, elements: bool) -> str:
    """Canonical colored graph. Exclude side chains, bond orders and atom maps."""
    graph = Chem.RWMol()
    indices = {}
    for atom in mol.GetAtoms():
        if atom.IsInRing():
            # Temporary node colors encode element and external heavy-atom degree.
            color = Chem.Atom(0)
            degree = sum(
                not bond.IsInRing() and bond.GetOtherAtom(atom).GetAtomicNum() > 1
                for bond in atom.GetBonds()
            )
            color.SetIsotope(100 * atom.GetAtomicNum() + (degree if sites else 0))
            indices[atom.GetIdx()] = graph.AddAtom(color)
    for bond in mol.GetBonds():
        if bond.IsInRing():
            graph.AddBond(
                indices[bond.GetBeginAtomIdx()], indices[bond.GetEndAtomIdx()],
                Chem.BondType.SINGLE,
            )
    if elements:
        for i, j in indices.items():
            for bond in mol.GetAtomWithIdx(i).GetBonds():
                other = bond.GetOtherAtomIdx(i)
                atom = mol.GetAtomWithIdx(other)
                if not bond.IsInRing() and atom.GetAtomicNum() > 1:
                    leaf = Chem.Atom(0)
                    leaf.SetIsotope(atom.GetAtomicNum())
                    graph.AddBond(j, graph.AddAtom(leaf), Chem.BondType.SINGLE)
    return Chem.MolToSmiles(graph)


def _attachments(mols: tuple[Chem.Mol, ...]) -> list[int]:
    return sorted(
        bond.GetOtherAtom(atom).GetAtomicNum()
        for mol in mols for atom in mol.GetAtoms() if atom.IsInRing()
        for bond in atom.GetBonds() if not bond.IsInRing()
        and bond.GetOtherAtom(atom).GetAtomicNum() > 1
    )


def ring_change(
    left: tuple[Chem.Mol, ...],
    right: tuple[Chem.Mol, ...],
    before: RingInventory,
    after: RingInventory,
) -> str | None:
    """Detect replacements, including loss of a carbon ring during annulation.

    A pure gain or deletion of cycles is not sufficient. Different attachments
    with unchanged cardinality are weaker evidence than a changed cyclic core.
    """
    if not before.sizes or not after.sizes:
        return None
    old, new = Counter(before.sizes), Counter(after.sizes)
    if old - new and new - old:
        return "RING_SIZE_REPLACED"
    carbon = Counter(before.carbocycles) - Counter(after.carbocycles)
    if carbon and new - old:
        return "CARBOCYCLE_LOST_DURING_RING_FORMATION"
    if old != new:
        return None

    def keys(molecules: tuple[Chem.Mol, ...], sites: bool, elements: bool = False) -> list[str]:
        # Joining two separate ring systems by an acyclic bond does not fuse them.
        return sorted(
            key for m in molecules if m.GetRingInfo().NumRings()
            for key in _ring_key(m, sites=sites, elements=elements).split(".")
        )

    if keys(left, False) != keys(right, False):
        return "RING_GRAPH_CHANGED"
    old_sites, new_sites = _attachments(left), _attachments(right)
    if len(old_sites) == len(new_sites):
        bind = old_sites == new_sites
        if keys(left, True, bind) != keys(right, True, bind):
            return "RING_SUBSTITUTION_MOVED"
    return None


def _skeleton(mol: Chem.Mol) -> Chem.RWMol:
    """Encode heavy-atom connectivity by element, ignoring bond order."""
    graph = Chem.RWMol()
    for atom in mol.GetAtoms():
        node = Chem.Atom(0)
        node.SetIsotope(atom.GetAtomicNum())
        graph.AddAtom(node)
    for bond in mol.GetBonds():
        graph.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return graph


def carbon_contraction_sites(left: Chem.Mol, right: Chem.Mol) -> tuple[int, ...]:
    """Find every C-C-C bypass that yields the observed product skeleton.

    This is a counterfactual graph test, not a reconstruction of atom origins.
    Limit the enumeration to small substrates. An empty set proves nothing.
    """
    if left.GetNumAtoms() != right.GetNumAtoms() + 1 or left.GetNumAtoms() > 128:
        return ()
    return _bypass_sites(_skeleton(left), _skeleton(right), carbon_neighbors=True)


def _bypass_sites(
    source: Chem.Mol, target: Chem.Mol, *, carbon_neighbors: bool,
) -> tuple[int, ...]:
    """Compare element-colored graphs under one internal C deletion."""
    goal = Chem.MolToSmiles(target)
    sites = []
    for atom in source.GetAtoms():
        if atom.GetIsotope() != 6 or atom.GetDegree() != 2:
            continue
        a, b = atom.GetNeighbors()
        if carbon_neighbors and (a.GetIsotope() != 6 or b.GetIsotope() != 6):
            continue
        if source.GetBondBetweenAtoms(a.GetIdx(), b.GetIdx()):
            continue
        test = Chem.RWMol(source)
        test.AddBond(a.GetIdx(), b.GetIdx(), Chem.BondType.SINGLE)
        test.RemoveAtom(atom.GetIdx())
        if Chem.MolToSmiles(test) == goal:
            sites.append(atom.GetIdx())
    return tuple(sites)


def cleavage_skeleton_change(left: Chem.Mol, right: Chem.Mol) -> str | None:
    """Test a single-cleavage hypothesis, without assigning atom origins.

    If any single cut yields the product skeleton, no discrepancy is raised.
    Otherwise test whether a retained fragment requires one additional internal
    carbon insertion or loss. Conflicting possibilities remain unresolved.
    """
    size = right.GetNumAtoms()
    if not 3 <= size <= left.GetNumAtoms() - 2 or left.GetNumAtoms() > 80:
        return None
    source, product = _skeleton(left), _skeleton(right)
    goal = Chem.MolToSmiles(product)
    candidates = {}
    for bond in left.GetBonds():
        if bond.IsInRing():
            continue
        cut = Chem.RWMol(source)
        cut.RemoveBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        for part in Chem.GetMolFrags(cut, asMols=True, sanitizeFrags=False):
            delta = part.GetNumAtoms() - size
            if abs(delta) > 1:
                continue
            key = Chem.MolToSmiles(part)
            if key == goal:
                return None
            if delta:
                candidates[key] = (delta, part)
    changes = set()
    for delta, part in candidates.values():
        larger, smaller = (part, product) if delta > 0 else (product, part)
        if _bypass_sites(larger, smaller, carbon_neighbors=False):
            changes.add("loss" if delta > 0 else "insertion")
    return changes.pop() if len(changes) == 1 else None


def _carbon_blocks(mol: Chem.Mol) -> tuple[int, ...]:
    """Sizes of the connected components of the carbon-induced subgraph."""
    carbon = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6}
    sizes = []
    while carbon:
        frontier = [carbon.pop()]
        size = 0
        while frontier:
            atom = mol.GetAtomWithIdx(frontier.pop())
            size += 1
            for neighbor in atom.GetNeighbors():
                idx = neighbor.GetIdx()
                if idx in carbon:
                    carbon.remove(idx)
                    frontier.append(idx)
        sizes.append(size)
    return tuple(sorted(sizes))


def carbon_block_growth(
    left: tuple[Chem.Mol, ...], right: tuple[Chem.Mol, ...],
) -> tuple[tuple[int, ...], tuple[int, ...]] | None:
    """Detect growth hidden by carbon lost elsewhere in a single substrate.

    Joining fragments is routine for multiple carbon-bearing reactants. Restrict
    this observation to a single organic component on each side.
    """
    sources = [blocks for m in left if (blocks := _carbon_blocks(m))]
    products = [blocks for m in right if (blocks := _carbon_blocks(m))]
    if len(sources) == len(products) == 1 and sources[0][-1] < products[0][-1]:
        return sources[0], products[0]
    return None
