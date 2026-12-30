"""Role-specific molecular comparisons for resolved, complete substance graphs.

These are descriptive graph calculations. No model of coordination, acid/base
strength, bulk solvent properties, compatibility or reaction yield is applied.
"""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors, rdFingerprintGenerator, rdMolDescriptors

from .ionic_groups import binary_composition
from .loader import DEFINITIONS_DIR, load_role_definitions

DEFINITION_VERSION = "substance_similarity.v1@1.1"
_RULES_PATH = DEFINITIONS_DIR / "substance_similarity.v1.json"


@dataclass(frozen=True)
class Descriptor:
    """One calculated value on the supplied graph, with its unit and method."""

    key: str
    label: str
    unit: str
    method: str
    value: float | None


@dataclass(frozen=True)
class SubstanceProfile:
    """Properties of a molecular form under one requested role, never a role assignment."""

    role: str
    smiles: str | None
    formula: str | None
    form: str
    donor_environments: tuple[str, ...]
    descriptors: tuple[Descriptor, ...]
    warnings: tuple[str, ...]
    anion_centers: tuple[str, ...] = ()
    rdkit_version: str = rdBase.rdkitVersion
    definition_version: str = DEFINITION_VERSION
    schema_version: str = "substance_profile.v1"


@dataclass(frozen=True)
class DescriptorComparison:
    """The score declines to zero at the specified absolute difference."""

    key: str
    label: str
    unit: str
    method: str
    left: float | None
    right: float | None
    score: float | None
    scale: float
    weight: float


@dataclass(frozen=True)
class ProfileComparison:
    """Independent scores, with no combined rank or imputation of missing evidence."""

    structure: float | None
    donor_similarity: float | None
    properties: float | None
    components: tuple[DescriptorComparison, ...]
    warnings: tuple[str, ...]
    definition_version: str = DEFINITION_VERSION
    schema_version: str = "profile_comparison.v1"


# The method remains bound to its units and implementation, independent of weights.
_MOLECULAR = {
    "mass": ("Molar mass", "g/mol", "RDKit MolWt", Descriptors.MolWt),
    "tpsa": (
        "Topological polar surface area",
        "Å²",
        "RDKit CalcTPSA including S and P",
        lambda mol: rdMolDescriptors.CalcTPSA(mol, includeSandP=True),
    ),
    "rotatable": (
        "Rotatable bonds",
        "count",
        "RDKit CalcNumRotatableBonds",
        rdMolDescriptors.CalcNumRotatableBonds,
    ),
    "fraction_sp3": (
        "Fraction of sp³ carbon",
        "fraction",
        "RDKit CalcFractionCSP3",
        rdMolDescriptors.CalcFractionCSP3,
    ),
    "rings": ("Rings", "count", "RDKit CalcNumRings", rdMolDescriptors.CalcNumRings),
    "hba": (
        "H-bond acceptors",
        "count",
        "RDKit CalcNumHBA, one O site for water",
        rdMolDescriptors.CalcNumHBA,
    ),
    "hbd": (
        "H-bond donors",
        "count",
        "RDKit CalcNumHBD, one O site for water",
        rdMolDescriptors.CalcNumHBD,
    ),
    "logp": ("Calculated logP", "log10", "RDKit Crippen MolLogP", Descriptors.MolLogP),
}
_IONIC = {
    "anion_size": ("Anion heavy atoms", "count", "RDKit heavy atoms in anions"),
    "anion_charge": ("Anionic charge magnitude", "e", "RDKit net anion charges"),
    "cation_count": ("Cations per formula", "count", "RDKit positive fragments"),
    "waters": ("Waters per formula", "count", "RDKit disconnected water molecules"),
}


def _validate_rules(data: dict) -> None:
    """Fail closed on unsupported descriptors, roles, versions or scales."""
    fields = {
        "schema_version",
        "definition_version",
        "morgan",
        "count_fingerprint_roles",
        "molecular_elements",
        "isolated_cations",
        "donor_max_valence",
        "scales",
    }
    if (
        not isinstance(data, dict)
        or data.keys() != fields
        or data["schema_version"] != "substance_similarity.v1"
        or data["definition_version"] != DEFINITION_VERSION
        or data["morgan"] != {"radius": 2, "fpSize": 2048, "includeChirality": True}
        or data["morgan"]["includeChirality"] is not True
        or any(type(data["morgan"][key]) is not int for key in ("radius", "fpSize"))
    ):
        raise ValueError("Unsupported substance similarity definition")
    elements = {Chem.GetPeriodicTable().GetElementSymbol(i) for i in range(1, 119)}
    for field in ("molecular_elements", "isolated_cations"):
        symbols = data[field]
        if (
            not isinstance(symbols, list)
            or not symbols
            or any(not isinstance(s, str) or s not in elements for s in symbols)
            or len(symbols) != len(set(symbols))
        ):
            raise ValueError(f"Invalid similarity elements in {field}")
    organic = set(data["molecular_elements"])
    cations = set(data["isolated_cations"])
    donors = data["donor_max_valence"]
    if (
        organic & cations
        or not isinstance(donors, dict)
        or not donors
        or not donors.keys() <= organic
        or any(type(v) is not int or v < 1 for v in donors.values())
    ):
        raise ValueError("Invalid similarity element definitions")
    roles = {row["id"] for row in load_role_definitions()["roles"]}
    counts = data["count_fingerprint_roles"]
    if not isinstance(counts, list) or any(r not in roles for r in counts) or len(counts) != len(set(counts)):
        raise ValueError("Invalid count fingerprint roles")
    allowed = {"neutral": set(_MOLECULAR), "ionic": {"mass", *_IONIC}}
    if not isinstance(data["scales"], dict) or data["scales"].keys() != allowed.keys():
        raise ValueError("Unsupported form in similarity scales")
    for form, by_role in data["scales"].items():
        if not isinstance(by_role, dict) or not by_role or not by_role.keys() <= roles:
            raise ValueError("Unknown similarity role")
        for scales in by_role.values():
            if (
                not isinstance(scales, dict)
                or not scales
                or not scales.keys() <= allowed[form]
                or any(
                    type(x) not in (int, float) or not isfinite(x) or x <= 0
                    for x in scales.values()
                )
            ):
                raise ValueError(f"Invalid {form} descriptors or scales")


@lru_cache(maxsize=1)
def _rules() -> dict:
    data = json.loads(_RULES_PATH.read_text("utf-8"))
    _validate_rules(data)
    return data


@lru_cache(maxsize=4096)
def _graph(smiles: str | None) -> tuple[Chem.Mol | None, str, str]:
    """Accept an entire graph or a single balanced formula, including hydration."""
    if not smiles:
        return None, "unknown", "No usable structure was supplied."
    with rdBase.BlockLogs():
        mol = None if any(c.isspace() for c in smiles) else Chem.MolFromSmiles(smiles)
    if (
        not mol
        or not mol.GetNumAtoms()
        or any(
            not a.GetAtomicNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()
        )
    ):
        return None, "unknown", "The graph is invalid, incomplete or contains radicals."
    if Chem.GetFormalCharge(mol):
        return None, "unknown", "The supplied graph is not charge-balanced."
    rules = _rules()
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    if any(
        a.GetSymbol() not in rules["molecular_elements"]
        and not (
            a.GetSymbol() in rules["isolated_cations"]
            and a.GetFormalCharge() > 0
            and not a.GetDegree()
        )
        for a in mol.GetAtoms()
    ):
        return (
            mol,
            "unsupported",
            "The graph contains elements or metal bonds outside the descriptor model.",
        )
    parts = Chem.MolToSmiles(mol).split(".")
    if len(parts) == 1:
        return mol, "neutral", ""
    ions = tuple(part for part in parts if part != "O")
    if binary_composition(ions).reason != "balanced":
        return (
            None,
            "unknown",
            "Multiple fragments do not specify a single supported salt or hydrate.",
        )
    return mol, "ionic", ""


@lru_cache(maxsize=4096)
def _fingerprint(smiles: str | None, counts: bool) -> DataStructs.ExplicitBitVect | DataStructs.UIntSparseIntVect | None:
    mol, _, _ = _graph(smiles)
    if mol is None:
        return None
    generator = rdFingerprintGenerator.GetMorganGenerator(**_rules()["morgan"])
    return generator.GetCountFingerprint(mol) if counts else generator.GetFingerprint(mol)


def morgan_tanimoto(left: str | None, right: str | None, *, role: str = "") -> float | None:
    """Chiral radius-2 Morgan Tanimoto. Selected roles retain motif multiplicity."""
    counts = role in _rules()["count_fingerprint_roles"]
    a, b = _fingerprint(left, counts), _fingerprint(right, counts)
    if a is None or b is None:
        return None
    return DataStructs.TanimotoSimilarity(a, b)


def _environment(atom: Chem.Atom) -> str:
    """Encode local branching and aromaticity independently of atom ordering."""
    symbol = atom.GetSymbol().lower() if atom.GetIsAromatic() else atom.GetSymbol()
    h = atom.GetTotalNumHs()
    return f"{symbol}{'H' if h else ''}{h if h > 1 else ''}"


def _donors(mol: Chem.Mol) -> tuple[str, ...]:
    """Potential heteroatom contacts only, without selecting a bound site or denticity."""
    limits = _rules()["donor_max_valence"]
    signatures = []
    for a in mol.GetAtoms():
        if (
            a.GetSymbol() not in limits
            or a.GetFormalCharge() > 0
            or not a.GetDegree()
            or a.GetTotalValence() > limits[a.GetSymbol()]
            or (a.GetIsAromatic() and a.GetSymbol() == "N" and a.GetTotalDegree() > 2)
        ):
            continue
        if a.GetSymbol() == "N" and any(
            neighbor.GetSymbol() in {"C", "P", "S"}
            and any(
                b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetOtherAtom(neighbor).GetSymbol() in {"O", "S"}
                for b in neighbor.GetBonds()
            )
            for neighbor in a.GetNeighbors()
        ):
            continue
        neighbors = sorted(_environment(n) for n in a.GetNeighbors())
        charge = "−" if a.GetFormalCharge() < 0 else ""
        signatures.append(f"{_environment(a)}{charge}({', '.join(neighbors)})")
    return tuple(sorted(signatures))


def _ionic_values(mol: Chem.Mol) -> tuple[dict[str, int], tuple[str, ...]]:
    fragments = Chem.GetMolFrags(mol, asMols=True)
    anions = [m for m in fragments if Chem.GetFormalCharge(m) < 0]
    centers = {
        a.GetSymbol() for m in anions for a in m.GetAtoms() if a.GetFormalCharge() < 0
    }
    return {
        "anion_size": sum(m.GetNumHeavyAtoms() for m in anions),
        "anion_charge": -sum(Chem.GetFormalCharge(m) for m in anions),
        "cation_count": sum(Chem.GetFormalCharge(m) > 0 for m in fragments),
        "waters": sum(Chem.GetFormalCharge(m) == 0 for m in fragments),
    }, tuple(sorted(centers))


def _descriptor(key: str, mol: Chem.Mol, ionic: dict[str, int]) -> Descriptor:
    if key in _IONIC:
        return Descriptor(key, *_IONIC[key], ionic[key])
    label, unit, method, calculate = _MOLECULAR[key]
    if key in {"fraction_sp3", "logp"} and not any(
        a.GetAtomicNum() == 6 for a in mol.GetAtoms()
    ):
        value = None
    elif key in {"hba", "hbd"} and Chem.MolToSmiles(mol) == "O":
        # RDKit's organic site patterns do not count isolated molecular water.
        value = 1
    else:
        value = calculate(mol)
    return Descriptor(key, label, unit, method, value)


@lru_cache(maxsize=4096)
def substance_profile(smiles: str | None, role: str) -> SubstanceProfile:
    """Profile a resolved SMILES, preserving stoichiometry, stereo and missing data."""
    scales = _rules()["scales"]
    if not any(role in roles for roles in scales.values()):
        raise ValueError(f"Unsupported substance similarity role {role!r}")
    mol, form, reason = _graph(smiles)
    if mol is not None:
        # Sum descriptors in canonical atom order so input traversal cannot
        # create roundoff differences and change a tie in the ranking.
        smiles = Chem.MolToSmiles(mol)
        mol, form, reason = _graph(smiles)
    if mol is None:
        return SubstanceProfile(role, None, None, form, (), (), (reason,))
    keys = scales.get(form, {}).get(role, {})
    ionic, centers = _ionic_values(mol) if form == "ionic" else ({}, ())
    descriptors = tuple(_descriptor(key, mol, ionic) for key in keys)
    warnings = []
    if not descriptors:
        warnings.append(reason or f"No {role} descriptor model covers this form.")
    if form == "ionic":
        warnings.append(
            "Binary fingerprints may hide repeated ions. Check formula and hydration."
        )
    if any(d.value is None for d in descriptors):
        warnings.append("Carbon-based descriptors are unavailable for this graph.")
    return SubstanceProfile(
        role,
        smiles,
        rdMolDescriptors.CalcMolFormula(mol),
        form,
        _donors(mol) if role == "ligand" else (),
        descriptors,
        tuple(warnings),
        centers,
    )


def compare_profiles(
    left: SubstanceProfile, right: SubstanceProfile
) -> ProfileComparison:
    """Compare profiles of one role. Each profile carries its own graph warnings."""
    if left.role != right.role:
        raise ValueError("Choose the same role for both profiles")
    if any(
        p.definition_version != DEFINITION_VERSION
        or p.schema_version != "substance_profile.v1"
        or p.rdkit_version != rdBase.rdkitVersion
        for p in (left, right)
    ):
        raise ValueError(
            "Recalculate profiles with the current similarity definitions and RDKit"
        )
    structure = morgan_tanimoto(left.smiles, right.smiles, role=left.role)
    donors = None
    if left.donor_environments and right.donor_environments:
        sites_a = Counter(left.donor_environments)
        sites_b = Counter(right.donor_environments)
        donors = (sites_a & sites_b).total() / (sites_a | sites_b).total()
    warnings = []
    if not left.descriptors or not right.descriptors:
        return ProfileComparison(structure, donors, None, (), ())
    if left.form != right.form:
        warnings.append("Neutral molecules and salts use different descriptor models.")
    elif left.anion_centers != right.anion_centers:
        warnings.append(
            "Different elements carry the anionic charges. Salt properties were not compared."
        )
    else:
        scales = _rules()["scales"][left.form][left.role]
        left_values = {d.key: d for d in left.descriptors}
        right_values = {d.key: d for d in right.descriptors}
        if (
            left_values.keys() != scales.keys()
            or right_values.keys() != scales.keys()
            or len(left.descriptors) != len(scales)
            or len(right.descriptors) != len(scales)
        ):
            raise ValueError("Descriptor keys must match the similarity definition")
        n = sum(
            left_values[key].value is not None and right_values[key].value is not None
            for key in scales
        )
        components = []
        for key, scale in scales.items():
            a, b = left_values[key], right_values[key]
            if (a.unit, a.method) != (b.unit, b.method):
                raise ValueError("Descriptor units and methods must agree")
            score = None
            if a.value is not None and b.value is not None:
                score = max(0.0, 1 - abs(a.value - b.value) / scale)
            components.append(
                DescriptorComparison(
                    key,
                    a.label,
                    a.unit,
                    a.method,
                    a.value,
                    b.value,
                    score,
                    scale,
                    1 / n if score is not None else 0.0,
                )
            )
        properties = (
            sum(c.score for c in components if c.score is not None) / n if n else None
        )
        return ProfileComparison(
            structure, donors, properties, tuple(components), tuple(warnings)
        )
    return ProfileComparison(structure, donors, None, (), tuple(warnings))
