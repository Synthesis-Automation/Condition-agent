"""Compare a single supplied core placement in an analogue and proposed product.

The comparison keeps whole substituents separate from the first coordination
shell at a join. It observes product graphs only. It never infers a reaction
map, an experimental outcome or the best placement among symmetry alternatives.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from typing import Any

from rdkit import Chem

from .chemistry.core_context import ring_carbonyl_sites
from .fragment_search import FragmentQuery, compile_fragment_query, fragment_embeddings, fragment_search_policy
from .molecule_comparison import _boundaries, _compatible_alignment
from .molecule_inspection import molecule_inspection_policy


_Bond = tuple[int, int]
_Record = dict[str, Any]


def _aligned(
    smiles: str, match: Sequence[int], core: FragmentQuery, maximum: int, policy: _Record,
) -> tuple[Chem.Mol, tuple[int, ...]]:
    """Validate the actual embedding, including core stereo and complete rings."""
    if (not isinstance(smiles, str) or not smiles or len(smiles) > policy["max_characters"]
            or any(c.isspace() for c in smiles)):
        raise ValueError("Provide one SMILES without trailing text")
    molecule = Chem.MolFromSmiles(smiles)
    if (molecule is None or not 1 <= molecule.GetNumAtoms() <= policy["max_atoms"]
            or len(Chem.GetMolFrags(molecule)) != 1
            or any(not a.GetAtomicNum() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                   for a in molecule.GetAtoms())):
        raise ValueError("Choose one connected unmapped closed-shell molecule within the inspection limits")
    if (not isinstance(match, (tuple, list)) or len(match) != core.molecule.GetNumAtoms()
            or any(type(i) is not int for i in match) or len(set(match)) != len(match)):
        raise ValueError("Supply one distinct zero-based atom index per core atom, in query order")
    matches, capped = fragment_embeddings(core, molecule, maximum=maximum)
    if capped or tuple(match) not in matches:
        raise ValueError("Unverified core embedding or alignment limit reached")
    return molecule, tuple(match)


def _bonds(core: Chem.Mol, edges: Sequence[Sequence[int]]) -> tuple[_Bond, ...]:
    if not isinstance(edges, (tuple, list)) or not 1 <= len(edges) <= core.GetNumBonds():
        raise ValueError("Supply a nonempty collection of distinct core bonds")
    pairs = set()
    for edge in edges:
        if (not isinstance(edge, (tuple, list)) or len(edge) != 2
                or any(type(i) is not int or not 0 <= i < core.GetNumAtoms() for i in edge)):
            raise ValueError("Use pairs of zero-based core indices")
        i, j = sorted(edge)
        if i == j or core.GetBondBetweenAtoms(i, j) is None or (i, j) in pairs:
            raise ValueError("Repeated or missing core bond")
        pairs.add((i, j))
    return tuple(sorted(pairs))


def _substituents(mol: Chem.Mol, match: tuple[int, ...]) -> dict[int, list[str]]:
    """Cut only acyclic attachments. An unlabelled dummy marks the core end."""
    boundary = _boundaries(mol, match)
    if not boundary:
        return {}
    cuts = [mol.GetBondBetweenAtoms(b.core_atom_id, b.substituent_atom_id).GetIdx() for b in boundary]
    cut = Chem.FragmentOnBonds(mol, cuts, dummyLabels=[(0, 0)] * len(cuts))
    groups = []
    fragments = Chem.GetMolFrags(cut, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=groups)
    fragments_by_atom = {}
    inside = set(match)
    for atoms, fragment in zip(groups, fragments, strict=True):
        if not inside.intersection(atoms):
            smiles = Chem.MolToSmiles(fragment, canonical=True, isomericSmiles=True)
            fragments_by_atom.update(dict.fromkeys(atoms, smiles))
    result = defaultdict(list)
    for b in boundary:
        result[b.core_position].append(fragments_by_atom[b.substituent_atom_id])
    return {i: sorted(groups) for i, groups in result.items()}


def _local(mol: Chem.Mol, match: tuple[int, ...]) -> list[_Record]:
    """Describe the first shell only. Internal core edges and identities already agree."""
    inside = set(match)
    carbonyls = ring_carbonyl_sites(mol)
    result = []
    for i in match:
        atom = mol.GetAtomWithIdx(i)
        neighbors = []
        multiples = []
        for bond in atom.GetBonds():
            other = bond.GetOtherAtom(atom)
            if other.GetIdx() in inside:
                continue
            identity = (f"{bond.GetBondType()}:{other.GetSymbol()}:{other.GetIsotope()}:"
                        f"{other.GetFormalCharge()}:{'aromatic' if other.GetIsAromatic() else 'nonaromatic'}:"
                        f"{'ring' if other.IsInRing() else 'acyclic'}")
            neighbors.append(identity)
            if atom.IsInRing() and bond.GetBondTypeAsDouble() > 1:
                multiples.append(identity)
        result.append({
            "hybridization": str(atom.GetHybridization()), "hydrogen_count": atom.GetTotalNumHs(),
            "external_neighbors": sorted(neighbors), "ring_carbonyl": i in carbonyls,
            "exocyclic_multiple_bonds": sorted(multiples),
        })
    return result


def _stereo(mol: Chem.Mol, match: tuple[int, ...]) -> list[_Record]:
    """List potential, assigned and unassigned features without comparing CIP labels as parity."""
    positions = {atom: i for i, atom in enumerate(match)}
    result = []
    for info in Chem.FindPotentialStereo(mol):
        if str(info.type).startswith("Atom_"):
            atom = mol.GetAtomWithIdx(info.centeredOn)
            atoms = [atom.GetIdx()]
            label = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None
        else:
            bond = mol.GetBondWithIdx(info.centeredOn)
            atoms = [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()]
            label = str(bond.GetStereo()) if str(info.specified) == "Specified" else None
        result.append({
            "type": str(info.type), "atom_ids": atoms, "core_positions": [positions.get(i) for i in atoms],
            "specification": str(info.specified), "label": label,
        })
    return result


def compare_analogue_context(
    *, target_smiles: str, product_smiles: str, core_smiles: str,
    target_match: Sequence[int], product_match: Sequence[int], core_bonds: Sequence[Sequence[int]],
) -> _Record:
    """Describe one candidate transfer using zero-based indices in the provided SMILES.

    Matches use the input atom order of compile_fragment_query(core_smiles).
    Each entry points to the corresponding atom in the supplied target or
    source product. The caller must retain other viable placements. A changed
    branch is located by its point of attachment, even for a remote difference.
    Join environment agreement excludes stereo and atoms beyond the first shell.
    """
    if not isinstance(core_smiles, str) or any(c.isspace() for c in core_smiles):
        raise ValueError("Use a connected core SMILES without trailing text")
    core = compile_fragment_query(core_smiles)
    edges = _bonds(core.molecule, core_bonds)
    policy = molecule_inspection_policy()
    maximum = fragment_search_policy()["max_embeddings"]
    target, dst = _aligned(target_smiles, target_match, core, maximum, policy)
    product, src = _aligned(product_smiles, product_match, core, maximum, policy)
    if not _compatible_alignment(target, product, dst, src):
        raise ValueError("The aligned core has incompatible atomic identities or induced bonds")

    target_local, product_local = _local(target, dst), _local(product, src)
    target_groups, product_groups = _substituents(target, dst), _substituents(product, src)
    sites = {x for e in edges for x in e}
    distances = Chem.GetDistanceMatrix(core.molecule)
    differences = []
    for i, (a, b) in enumerate(zip(target_local, product_local, strict=True)):
        left, right = target_groups.get(i, []), product_groups.get(i, [])
        if a != b or left != right:
            differences.append({
                "core_atom": i, "target_atom": dst[i], "product_atom": src[i],
                "at_join": i in sites, "distance_to_join": int(min(distances[i, j] for j in sites)),
                "immediate_environment_match": a == b,
                "target": {**a, "substituents": left}, "product": {**b, "substituents": right},
            })
    ring_review = any(a["exocyclic_multiple_bonds"] != b["exocyclic_multiple_bonds"]
                      for a, b in zip(target_local, product_local, strict=True))
    target_stereo, product_stereo = _stereo(target, dst), _stereo(product, src)
    stereo_review = bool(target_stereo or product_stereo)
    warnings = []
    if ring_review:
        warnings.append("Exocyclic multiple bonds differ on the ring. Check oxidation state and tautomer.")
    if stereo_review:
        warnings.append("Check assigned and potential stereochemistry separately. Transfer of configuration is open.")

    def project(match: tuple[int, ...]) -> list[list[int]]:
        return sorted(sorted((match[i], match[j])) for i, j in edges)

    return {
        "schema_version": "analogue_context.v1", "definition_version": "analogue_context.v1",
        "query_definition": core.definition_version, "inspection_definition": policy["definition_version"],
        "target_match": list(dst), "product_match": list(src), "core_bonds": [list(e) for e in edges],
        "target_bonds": project(dst), "product_bonds": project(src),
        "ring_sizes_by_core_bond": [
            sorted(len(r) for r in core.molecule.GetRingInfo().BondRings()
                   if core.molecule.GetBondBetweenAtoms(i, j).GetIdx() in r) for i, j in edges
        ],
        "differences": differences, "different_site_count": len(differences),
        "changes_at_join": any(d["at_join"] for d in differences),
        "changes_adjacent_to_join": any(d["distance_to_join"] == 1 for d in differences),
        "join_environment_match": all(target_local[i] == product_local[i] for i in sites),
        "ring_review": ring_review, "stereo_review": stereo_review,
        "target_stereo": target_stereo, "product_stereo": product_stereo, "warnings": warnings,
        "scope": "one_product_alignment_first_shell_without_stereo",
    }
