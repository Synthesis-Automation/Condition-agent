"""Screen drawn inversions at carbon tetrahedra and alkenes with retained ligands.

Version 3 compares assigned sites with constitutionally distinct ligands.
Without supplied correspondence it requires a single product, full product
atom coverage and consensus on the local frame across bounded embeddings.
Prefer intact matches for identical graphs and loss of a terminal group.
Otherwise allow one product bond edit. A warning prompts chemical review.
Isomerization or resolution may be intentional. Silence cannot establish
retention, selectivity or the absence of an error.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from rdkit import Chem


STEREO_RETENTION_VERSION = "stereo_retention.v3"
_Key = tuple[int, int]
_Reverse = dict[_Key, _Key]
VIRTUAL_HYDROGEN: _Key = (-1, -1)
_MAX_ATOMS = 80
_MAX_EMBEDDINGS = 64
_TETRAHEDRAL = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
_OPPOSITE = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
_TOGETHER = (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS)
_AlkeneEnd = tuple[_Key, tuple[_Key, ...]]
_AlkeneFrame = tuple[tuple[_AlkeneEnd, ...], bool]


@dataclass(frozen=True)
class StereoRetentionWarning:
    """Zero-based (component, atom) references to a center or one end of a bond."""

    reactant: _Key
    product: _Key
    basis: str
    message: str


def tetrahedral_neighbors(atom: Chem.Atom, component: int) -> list[_Key]:
    """Read RDKit's ligand order including a virtual H in its last slot."""
    neighbors = [(component, a.GetIdx()) for a in atom.GetNeighbors()]
    return neighbors + [VIRTUAL_HYDROGEN] * atom.GetTotalNumHs()


def tetrahedral_inverted(
    before: Chem.Atom,
    after: Chem.Atom,
    old: Sequence[_Key],
    new: Sequence[_Key],
) -> bool:
    """Compare two assigned tetrahedra in the same four-ligand coordinate frame."""
    order = [old.index(a) for a in new]
    swaps = sum(a > b for i, a in enumerate(order) for b in order[i + 1:])
    return (before.GetChiralTag() != after.GetChiralTag()) != bool(swaps % 2)


def _centers(mols: Sequence[Chem.Mol]) -> dict[_Key, Chem.Atom]:
    """Exclude enhanced stereo and constitutionally indistinguishable ligands.

    Map numbers can make otherwise equivalent branches appear distinct to
    RDKit. Constitutional symmetry must be assessed without those labels.
    """
    centers = {}
    for component, mol in enumerate(mols):
        if mol.GetStereoGroups():
            continue
        ranks = None
        for atom in mol.GetAtoms():
            if (
                atom.GetChiralTag() not in _TETRAHEDRAL
                or atom.GetAtomicNum() != 6
                or atom.GetFormalCharge() != 0
                or atom.GetTotalDegree() != 4
                or atom.GetTotalNumHs() > 1
                or any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds())
            ):
                continue
            if ranks is None:
                ranks = Chem.CanonicalRankAtoms(
                    mol, breakTies=False, includeChirality=False, includeAtomMaps=False,
                )
            if len({ranks[n.GetIdx()] for n in atom.GetNeighbors()}) == atom.GetDegree():
                centers[component, atom.GetIdx()] = atom
    return centers


def _terminal_loss(source: Chem.Mol, product: Chem.Mol, match: tuple[int, ...]) -> bool:
    """Require one cleavage and an induced subgraph with no other lost bonds."""
    kept = set(match)
    inside = boundary = 0
    for bond in source.GetBonds():
        a = bond.GetBeginAtomIdx() in kept
        b = bond.GetEndAtomIdx() in kept
        inside += a and b
        boundary += a != b
    return boundary == 1 and inside == product.GetNumBonds()


def _inferred_embeddings(
    reactants: Sequence[Chem.Mol], products: Sequence[Chem.Mol],
) -> tuple[tuple[_Reverse, ...], str]:
    """Enumerate possible product-to-reactant frames for a local consensus.

    Keep every symmetry permutation, since two matches to the same set of
    atoms can reverse a ligand assignment. A truncated enumeration gives no
    evidence. The intact terminal loss rule requires a single substrate so
    a second supplier of the same ligand cannot be silently ignored.
    """
    if len(products) != 1 or not reactants:
        return (), "unresolved"
    product = products[0]
    total = sum(mol.GetNumAtoms() for mol in reactants)
    if (
        total > _MAX_ATOMS or product.GetNumAtoms() > total
        or len(Chem.GetMolFrags(product)) != 1
        or any(a.GetAtomMapNum() for m in (*reactants, product) for a in m.GetAtoms())
    ):
        return (), "unresolved"
    source = reactants[0]
    for mol in reactants[1:]:
        source = Chem.CombineMols(source, mol)
    settings = Chem.SubstructMatchParameters()
    settings.uniquify = False
    settings.maxMatches = _MAX_EMBEDDINGS + 1
    basis = "inferred_conserved_neighbors"
    embeddings: set[tuple[int, ...]] = set()
    if len(reactants) == 1 and len(Chem.GetMolFrags(source)) == 1:
        embeddings.update(source.GetSubstructMatches(product, settings))
        if len(embeddings) > _MAX_EMBEDDINGS:
            return (), "unresolved"
        if total > product.GetNumAtoms():
            # For an intact product only a single cut supports the terminal
            # loss hypothesis. A match also requiring edits elsewhere is not
            # evidence under that hypothesis. Keep all equally simple matches.
            simple = {m for m in embeddings if _terminal_loss(source, product, m)}
            if embeddings and not simple:
                return (), "unresolved"
            if simple:
                basis = "inferred_single_cleavage"
            embeddings = simple
        elif source.GetNumBonds() != product.GetNumBonds():
            embeddings.clear()
    if not embeddings:
        for bond in product.GetBonds():
            query = Chem.RWMol(product)
            query.RemoveBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
            embeddings.update(source.GetSubstructMatches(query, settings))
            if len(embeddings) > _MAX_EMBEDDINGS:
                return (), "unresolved"
    # RDKit treats isotope zero in a query as unrestricted.
    source_isotopes = [a.GetIsotope() for a in source.GetAtoms()]
    product_isotopes = [a.GetIsotope() for a in product.GetAtoms()]
    embeddings = {
        m for m in embeddings if [source_isotopes[j] for j in m] == product_isotopes
    }
    if not embeddings:
        return (), "unresolved"
    positions = [
        (component, atom.GetIdx())
        for component, mol in enumerate(reactants) for atom in mol.GetAtoms()
    ]
    return tuple(
        {(0, i): positions[j] for i, j in enumerate(m)} for m in sorted(embeddings)
    ), basis


def _frames(
    reactants: Sequence[Chem.Mol], products: Sequence[Chem.Mol],
    correspondence: Mapping[_Key, _Key] | None,
) -> tuple[tuple[_Reverse, ...], str]:
    """Use only the supplied mapping when provided, even on a partial frame."""
    if correspondence is None:
        return _inferred_embeddings(reactants, products)
    reverse = {p: r for r, p in correspondence.items()}
    return ((reverse,) if len(reverse) == len(correspondence) else ()), "validated_atom_mapping"


def retention_warnings(
    reactants: Sequence[Chem.Mol],
    products: Sequence[Chem.Mol],
    *,
    correspondence: Mapping[_Key, _Key] | None = None,
) -> tuple[StereoRetentionWarning, ...]:
    """Flag inverted frames without comparing CIP labels or raw SMILES tags.

    Supply validated reactant-to-product atom coordinates when available.
    An incomplete supplied frame stays unresolved. Only unmapped input with
    no supplied correspondence is eligible for the bounded inference.
    """
    left = _centers(reactants)
    right = _centers(products)
    if not left or not right:
        return ()
    frames, basis = _frames(reactants, products, correspondence)
    if not frames:
        return ()
    reverse = {
        p: r for p, r in frames[0].items() if all(other[p] == r for other in frames[1:])
    }
    evidence = (
        "All bounded graph matches suggest the same four ligands"
        if correspondence is None else "The supplied atom mapping preserves all four ligands"
    )

    if basis == "inferred_single_cleavage":
        evidence = "Under single-fragment loss, all matches retain the four ligands"
    warnings = []
    for p, after in right.items():
        r = reverse.get(p)
        if r is None or r not in left:
            continue
        before = left[r]
        old = tetrahedral_neighbors(before, r[0])
        product = tetrahedral_neighbors(after, p[0])
        if any(a != VIRTUAL_HYDROGEN and a not in reverse for a in product):
            continue
        new = [reverse[a] if a != VIRTUAL_HYDROGEN else a for a in product]
        if set(old) != set(new) or not tetrahedral_inverted(before, after, old, new):
            continue
        warnings.append(StereoRetentionWarning(
            r, p, basis,
            f"{evidence}, but configuration reverses from reactant atom {r[1]} "
            f"to product atom {p[1]} (zero-based). "
            "Check the stereocenter or explain the inversion.",
        ))
    return tuple(warnings)


def _alkenes(mols: Sequence[Chem.Mol]) -> list[tuple[int, Chem.Bond]]:
    """Keep fully assigned carbon double bonds with distinct substituents."""
    out = []
    for component, mol in enumerate(mols):
        if mol.GetStereoGroups():
            continue
        ranks = None
        for bond in mol.GetBonds():
            if (
                bond.GetBondType() != Chem.BondType.DOUBLE
                or bond.GetStereo() not in (*_OPPOSITE, *_TOGETHER)
                or len(bond.GetStereoAtoms()) != 2
            ):
                continue
            if ranks is None:
                ranks = Chem.CanonicalRankAtoms(
                    mol, breakTies=False, includeChirality=False, includeAtomMaps=False,
                )
            for atom in (bond.GetBeginAtom(), bond.GetEndAtom()):
                others = [b for b in atom.GetBonds() if b.GetIdx() != bond.GetIdx()]
                if (
                    atom.GetAtomicNum() != 6 or atom.GetFormalCharge() != 0
                    or atom.GetTotalDegree() != 3 or atom.GetTotalNumHs() > 1
                    or any(b.GetBondType() != Chem.BondType.SINGLE for b in others)
                    or len({ranks[b.GetOtherAtomIdx(atom.GetIdx())] for b in others}) != len(others)
                ):
                    break
            else:
                out.append((component, bond))
    return out


def _alkene_frame(
    component: int, bond: Chem.Bond, reverse: _Reverse | None = None,
) -> _AlkeneFrame | None:
    """Orient the double bond relative to the lowest-coordinate ligand at each end.

    RDKit's chosen stereo atoms can switch when priority changes downstream.
    Switching the reference ligand on one end reverses the comparison sign.
    Interchanging both carbon endpoints leaves the sign unchanged.
    """
    ends: list[_AlkeneEnd] = []
    opposite = bond.GetStereo() in _OPPOSITE
    atoms = (bond.GetBeginAtom(), bond.GetEndAtom())
    for atom, index in zip(atoms, bond.GetStereoAtoms(), strict=True):
        center = (component, atom.GetIdx())
        reference = (component, index)
        neighbors = [
            (component, b.GetOtherAtomIdx(atom.GetIdx()))
            for b in atom.GetBonds() if b.GetIdx() != bond.GetIdx()
        ]
        if reference not in neighbors:
            return None
        if reverse is not None:
            if center not in reverse or any(n not in reverse for n in neighbors):
                return None
            center = reverse[center]
            reference = reverse[reference]
            neighbors = [reverse[n] for n in neighbors]
        if atom.GetTotalNumHs():
            neighbors.append(VIRTUAL_HYDROGEN)
        neighbors.sort()
        opposite ^= reference != neighbors[0]
        ends.append((center, tuple(neighbors)))
    return tuple(sorted(ends)), opposite


def alkene_retention_warnings(
    reactants: Sequence[Chem.Mol],
    products: Sequence[Chem.Mol],
    *,
    correspondence: Mapping[_Key, _Key] | None = None,
) -> tuple[StereoRetentionWarning, ...]:
    """Flag a geometry reversal only on an otherwise retained C=C first shell.

    Every embedding must identify the same source bond, ligand sets and
    relative geometry. Symmetric alkenes can exchange equivalent ends. The
    atom references locate each bond and need not imply an endpoint mapping.
    """
    left = _alkenes(reactants)
    right = _alkenes(products)
    if not left or not right:
        return ()
    frames, basis = _frames(reactants, products, correspondence)
    if not frames:
        return ()
    original = {_alkene_frame(c, b) for c, b in left}
    warnings = []
    for component, bond in right:
        candidates = {_alkene_frame(component, bond, mapping) for mapping in frames}
        if len(candidates) != 1 or None in candidates:
            continue
        ends, opposite = candidates.pop()
        if (ends, not opposite) not in original:
            continue
        first, second = (end[0] for end in ends)
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        product = (component, i)
        origins = {mapping[product] for mapping in frames}
        reactant = origins.pop() if len(origins) == 1 else first
        evidence = "Graph matches suggest" if correspondence is None else "Atom maps show"
        if basis == "inferred_single_cleavage":
            evidence = "Single-fragment loss suggests"
        warnings.append(StereoRetentionWarning(
            reactant, product, basis,
            f"{evidence} unchanged first-shell ligands at reactant C=C atoms "
            f"{first[1]}–{second[1]} and product atoms {i}–{j} (zero-based). "
            "The drawn geometry reverses. Check the alkene or explain isomerization.",
        ))
    return tuple(warnings)
