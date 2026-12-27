"""Molecular gates for exploratory, single-role reagent screens.

These are conservative boundaries on graph variation. Eligibility cannot
establish reaction compatibility, dosing, commercial form or availability.
"""

from __future__ import annotations

from functools import lru_cache

from rdkit import Chem

from .similarity import SubstanceProfile, substance_profile

DEFINITION_VERSION = "screening.v1@1.0"


def _oxo_center(atom: Chem.Atom) -> bool:
    """Carbonyl, phosphoryl or sulfonyl center adjacent to a potential leaving group."""
    return atom.GetSymbol() in {"C", "P", "S"} and any(
        bond.GetBondType() == Chem.BondType.DOUBLE
        and bond.GetOtherAtom(atom).GetSymbol() == "O"
        for bond in atom.GetBonds()
    )


def _acid_or_anhydride(mol: Chem.Mol) -> bool:
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 8:
            continue
        centers = sum(_oxo_center(n) for n in atom.GetNeighbors())
        if centers and (atom.GetTotalNumHs() or centers > 1):
            return True
    return False


def _basic_nitrogen(mol: Chem.Mol) -> bool:
    """Allow potential amine, imine or pyridine sites, excluding nitriles and amides."""
    return any(
        atom.GetSymbol() == "N"
        and not atom.GetFormalCharge()
        and atom.GetTotalDegree() >= 2
        and not (atom.GetIsAromatic() and atom.GetTotalDegree() > 2)
        and not any(_oxo_center(n) for n in atom.GetNeighbors())
        for atom in mol.GetAtoms()
    )


def _ferrocene(mol: Chem.Mol) -> bool:
    """Recognize the disconnected Fe(II) and two substituted Cp anion convention."""
    parts = Chem.GetMolFrags(mol, asMols=True)
    if len(parts) != 3 or sum(Chem.MolToSmiles(p) == "[Fe+2]" for p in parts) != 1:
        return False
    return (
        sum(
            Chem.GetFormalCharge(p) == -1
            and any(
                len(ring) == 5
                and all(
                    p.GetAtomWithIdx(i).GetIsAromatic()
                    and p.GetAtomWithIdx(i).GetAtomicNum() == 6
                    for i in ring
                )
                and sum(p.GetAtomWithIdx(i).GetFormalCharge() for i in ring) == -1
                for ring in p.GetRingInfo().AtomRings()
            )
            for p in parts
        )
        == 2
    )


def _ligand_sites(profile: SubstanceProfile, mol: Chem.Mol) -> tuple:
    """Conserve phosphine count while allowing substitution and extra ether sites."""
    phosphorus = [a for a in mol.GetAtoms() if a.GetSymbol() == "P"]
    if phosphorus:
        if not all(
            not a.GetFormalCharge() and a.GetTotalValence() == 3 and a.GetDegree() == 3
            for a in phosphorus
        ):
            return ()
        # A phosphite and a tertiary phosphine do not present the same P center.
        return tuple(
            sorted(
                tuple(sorted(n.GetSymbol() for n in a.GetNeighbors()))
                for a in phosphorus
            )
        )
    # Keep donor atom type, aromaticity, charge and H count, ignoring substituents.
    return tuple(sorted(site.partition("(")[0] for site in profile.donor_environments))


def _anion_sites(mol: Chem.Mol) -> tuple:
    """Distinguish isolated hydroxide, alkoxide and resonance-stabilized oxyanions."""
    return tuple(
        sorted(
            (
                atom.GetSymbol(),
                atom.GetFormalCharge(),
                tuple(
                    sorted(
                        (n.GetSymbol(), str(n.GetHybridization()))
                        for n in atom.GetNeighbors()
                    )
                ),
            )
            for atom in mol.GetAtoms()
            if atom.GetFormalCharge() < 0
        )
    )


@lru_cache(maxsize=2048)
def _boundary(profile: SubstanceProfile) -> tuple[str, tuple]:
    if profile.role not in {"ligand", "base", "solvent"}:
        return "unsupported_role", ()
    if not profile.smiles:
        return "missing_structure", ()
    if profile != substance_profile(profile.smiles, profile.role):
        return "invalid_profile", ()
    mol = Chem.MolFromSmiles(profile.smiles)
    if any(atom.GetIsotope() for atom in mol.GetAtoms()):
        return "isotope_label", ()
    if profile.role == "ligand":
        if profile.form != "neutral" and not _ferrocene(mol):
            return "unsupported_ligand_form", ()
        sites = _ligand_sites(profile, mol)
        return ("", sites) if sites else ("unsupported_donor", ())

    values = {d.key: d.value for d in profile.descriptors}
    if profile.role == "base" and profile.form == "ionic":
        return "", (
            values["anion_charge"],
            values["cation_count"],
            values["waters"],
            profile.anion_centers,
            _anion_sites(mol),
        )
    if profile.form != "neutral":
        return "unsupported_form", ()
    if _acid_or_anhydride(mol):
        return "acid_or_anhydride", ()
    if _basic_nitrogen(mol) != (profile.role == "base"):
        return "basic_solvent" if profile.role == "solvent" else "unsupported_base", ()
    return "", (bool(values["hbd"]),)


def screening_anchor_issue(profile: SubstanceProfile) -> str:
    """Return a stable reason for an unsupported anchor, or an empty string."""
    return _boundary(profile)[0]


def screening_issue(anchor: SubstanceProfile, candidate: SubstanceProfile) -> str:
    """Return the first molecular exclusion reason, or an empty string if eligible."""
    if anchor.role != candidate.role:
        return "role_mismatch"
    issue, reference = _boundary(anchor)
    problem, other = _boundary(candidate)
    if issue or problem:
        return issue or problem
    if anchor.role == "ligand":
        return "" if reference == other else "ligand_donor_mismatch"
    if anchor.form != candidate.form:
        return "base_form_mismatch"
    if anchor.form == "ionic":
        return "" if reference == other else "ionic_base_mismatch"
    return "" if reference == other else "hydrogen_donor_mismatch"
