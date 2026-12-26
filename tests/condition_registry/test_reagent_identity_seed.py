"""Identity, composition and provenance checks for the commercial reagent seed."""

import json
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from condition_registry import get_registry, resolve_identifier


@pytest.mark.parametrize(("name", "cas"), [
    ("P(t-Bu)3", "13716-12-6"),
    ("P(t-Bu)3 Pd G2", "1375325-71-5"),
    ("P(t-Bu)3 Pd(crotyl)Cl", "1334497-00-5"),
    ("t-BuBrettPhos", "1160861-53-9"),
    ("t-BuBrettPhos Pd G3", "1536473-72-9"),
    ("tBuBrettPhos Pd(allyl)OTf", "1798782-15-6"),
    ("tBuXPhos Pd(allyl)OTf", "1798782-25-8"),
    ("tBuXPhos Pd G3", "1447963-75-8"),
    ("XantPhos Pd(allyl)Cl", "879689-28-8"),
    ("XantPhos Pd G2", "1375325-77-1"),
    ("XPhos Pd(crotyl)Cl", "1798782-02-1"),
    ("SPhos Pd(crotyl)Cl", "1798781-99-3"),
    ("SPhos Pd(allyl)OTf", "1846557-10-5"),
    ("BrettPhos Pd(crotyl)OTf", "1798782-11-2"),
    ("RuPhos Pd(crotyl)Cl", "1798781-96-0"),
    ("(R)-BINAP Pd(allyl)Cl", "879689-47-1"),
    ("rac-BINAP Pd G3", "2151915-22-7"),
    ("JosiphosSL-J009-1", "158923-11-6"),
    ("JosiphosSL-J009-1 Pd G3", "1702311-34-9"),
    ("[Pd(allyl)(JohnPhos)]OTf", "1846556-43-1"),
    ("VPhos Pd G4", "1848244-57-4"),
    ("NiCl2·6H2O", "7791-20-0"),
    ("Trifluoroacetic acid", "76-05-1"),
])
def test_precise_name_and_cas_agree(name: str, cas: str) -> None:
    result = resolve_identifier(name, identifier_type="name")
    assert result.status == "resolved"
    assert result.substance.substance_id == f"cas:{cas}"


@pytest.mark.parametrize("name", [
    "Pd(crotyl)Cl", "Pd(allyl)Cl", "Pd-170", "BINAP", "Missing",
    "AmPhos Pd(crotyl)Cl", "Me3(OMe)-tBuXPhos", "Octanoic acid, TMEDA",
])
def test_underspecified_or_held_names_cannot_assign_a_substance(name: str) -> None:
    assert resolve_identifier(name, identifier_type="name").status != "resolved"


@pytest.mark.parametrize(("name", "formula"), [
    ("meCgPPh Pd G3", "C29H34NO6PPdS"),
    ("MorDalphos Pd G3", "C43H55N2O4PPdS"),
    ("TrixiePhos Pd G3", "C41H44NO3PPdS"),
    ("PEPPSI-IPENT", "C40H56Cl3N3Pd"),
    ("XPhos Pd G3", "C46H62NO3PPdS"),
    ("t-BuBrettPhos Pd G3", "C44H62NO5PPdS"),
    ("SPhos Pd G2", "C38H45ClNO2PPd"),
    ("P(tBu)(Cy)2", "C16H31P"),
    ("KOPiv", "C5H9KO2"),
    ("NaH", "HNa"),
    ("HATU", "C10H15F6N6OP"),
    ("NiCl2", "Cl2Ni"),
    ("Nickel(II) chloride hexahydrate", "H12Cl2NiO6"),
    ("Carbonyldihydridotris(triphenylphosphine)ruthenium(II)", "C55H47OP3Ru"),
])
def test_seed_graph_has_complete_composition(name: str, formula: str) -> None:
    substance = resolve_identifier(name, identifier_type="name").substance
    mol = Chem.MolFromSmiles(substance.smiles)
    assert Chem.GetFormalCharge(mol) == 0
    assert rdMolDescriptors.CalcMolFormula(mol) == formula
    assert resolve_identifier(substance.smiles, identifier_type="smiles").substance == substance


def test_gas_formula_smiles_and_ruthenium_complex_are_distinct() -> None:
    gas = resolve_identifier("CO", identifier_type="name").substance
    assert gas.cas == "630-08-0"
    assert gas.smiles == "[C-]#[O+]"
    assert resolve_identifier("Co", identifier_type="name").substance != gas
    assert resolve_identifier("CO", identifier_type="smiles").substance.cas == "67-56-1"
    assert get_registry().resolve(cas="25360-32-1").substance.canonical_name.startswith(
        "Carbonyldihydrido"
    )


def test_base_identity_is_independent_of_formulation_and_acid_has_multiple_roles() -> None:
    assert get_registry().resolve(name="NaH").substance.canonical_name == "Sodium hydride"
    acid = get_registry().resolve(name="TFA").substance
    assert {role.role_id for role in acid.roles} >= {"acid", "additive", "solvent"}


def test_evidence_records_identify_the_reviewed_substances() -> None:
    file = Path(__file__).resolve().parents[2] / "reagent_poc" / "identity_evidence.v1.jsonl"
    seen = set()
    for line in file.read_text(encoding="utf-8").splitlines():
        record = json.loads(line)
        sid = record["substance_id"]
        assert sid not in seen
        seen.add(sid)
        assert get_registry().resolve_id(sid).substance.canonical_name == record["name"]
        assert record["reasons"] and record["sources"]
        assert all(url.startswith("https://") for url in record["sources"])
    assert {"cas:1798782-15-6", "cas:7791-20-0", "cas:630-08-0"} <= seen
