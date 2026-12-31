"""Molecular gates for exploratory, single-role reagent screens.

These are conservative boundaries on graph variation. Eligibility cannot
establish reaction compatibility, dosing, commercial form or availability.
"""

from __future__ import annotations

from functools import lru_cache
import json

from reactive_taxonomy.chemistry.smarts_cache import compile_smarts_batch
from .loader import DEFINITIONS_DIR

from rdkit import Chem

from .similarity import SubstanceProfile, substance_profile

DEFINITION_VERSION = "screening.v1@1.2"
REAGENT_ROLES = ("condensation_agent", "oxidant", "reductant", "acid", "additive")


@lru_cache(maxsize=1)
def _motifs() -> dict[str, tuple[tuple[str, Chem.Mol], ...]]:
    """Load the curated reactive motifs once. Never infer a role from a match."""
    data = json.loads((DEFINITIONS_DIR / "screening.v1.json").read_text("utf8"))
    if (
        data.get("schema_version") != "screening.v1"
        or data.get("definition_version") != DEFINITION_VERSION
        or set(data["motifs"]) != set(REAGENT_ROLES)
    ):
        raise ValueError("Incompatible reagent screening definition")
    rules = {}
    for role, motifs in data["motifs"].items():
        if not isinstance(motifs, dict) or not motifs or not all(motifs):
            raise ValueError("Missing screening motif")
        if any(not isinstance(s, str) or not s.strip() for s in motifs.values()):
            raise ValueError("Missing screening SMARTS")
        rules[role] = tuple(compile_smarts_batch(motifs, validate=True).items())
    return rules


def _reagent_boundary(profile: SubstanceProfile, mol: Chem.Mol) -> tuple[str, tuple]:
    """Require an unambiguous reactive motif and preserve form and hydration."""
    if profile.form not in {"neutral", "ionic"}:
        return "unsupported_form", ()
    matches = [
        (key, len(mol.GetSubstructMatches(pattern)))
        for key, pattern in _motifs()[profile.role]
        if mol.HasSubstructMatch(pattern)
    ]
    if len(matches) != 1:
        return "ambiguous_motif" if matches else "unsupported_motif", ()
    waters = sum(part == "O" for part in profile.smiles.split("."))
    key, count = matches[0]
    # Ring size is the intended variable in a crown-ether comparison.
    return "", (profile.form, waters, key, 1 if key == "crown_ether" else count)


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
    if profile.role not in {"ligand", "base", "solvent", *REAGENT_ROLES}:
        return "unsupported_role", ()
    if not profile.smiles:
        return "missing_structure", ()
    if profile != substance_profile(profile.smiles, profile.role):
        return "invalid_profile", ()
    mol = Chem.MolFromSmiles(profile.smiles)
    if any(atom.GetIsotope() for atom in mol.GetAtoms()):
        return "isotope_label", ()
    if profile.role in REAGENT_ROLES:
        return _reagent_boundary(profile, mol)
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


def coupling_motif(profile: SubstanceProfile) -> str:
    """Return the single verified activation motif for an unhydrated reagent."""
    issue, boundary = _boundary(profile)
    if issue or profile.role != "condensation_agent":
        return ""
    _, waters, key, count = boundary
    if waters or count != 1 or key not in _activation_motifs():
        return ""
    return key


@lru_cache(maxsize=1)
def _activation_motifs() -> frozenset[str]:
    data = json.loads((DEFINITIONS_DIR / "screening.v1.json").read_text("utf8"))
    keys = data["amide_activation_motifs"]
    if not keys or not set(keys) <= set(data["motifs"]["condensation_agent"]):
        raise ValueError("Invalid amide activation motifs")
    return frozenset(keys)


def screening_issue(anchor: SubstanceProfile, candidate: SubstanceProfile) -> str:
    """Return the first molecular exclusion reason, or an empty string if eligible."""
    if anchor.role != candidate.role:
        return "role_mismatch"
    issue, reference = _boundary(anchor)
    problem, other = _boundary(candidate)
    if issue or problem:
        return issue or problem
    if anchor.role in REAGENT_ROLES:
        return "" if reference == other else "reagent_motif_mismatch"
    if anchor.role == "ligand":
        return "" if reference == other else "ligand_donor_mismatch"
    if anchor.form != candidate.form:
        return "base_form_mismatch"
    if anchor.form == "ionic":
        return "" if reference == other else "ionic_base_mismatch"
    return "" if reference == other else "hydrogen_donor_mismatch"
