"""Neutral but incomplete drawings, precursor identities and ambiguous material claims."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from reagent_poc.hte import hte_options
from reagent_poc.library import ROCHE_SCOPE, ReagentLibrary


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize("cas,formula", [
    ("166445-62-1", "C24H54I2P2Pd2"),
    ("1314-23-4", "O2Zr"),
    ("13767-34-5", "CuMoO4"),
    ("14516-54-2", "C5BrMnO5"),
    ("14588-08-0", "C40H36O4P2Pd"),
    ("15684-36-3", "H12B2F8NiO6"),
    ("1295649-40-9", "C29H30ClNOP2Ru"),
    ("73482-96-9", "C32H60O8Rh2"),
    ("14874-82-9", "C7H7O4Rh"),
    ("59738-27-1", "C16H24F12N3RhSb2"),
    ("15321-51-4", "C9Fe2O9"),
    ("5588-84-1", "C9H21O4V"),
    ("2526-64-9", "C18H15Cl2P"),
    ("1212008-99-5", "C39H50Cl2F3N3O2Ru"),
    ("3153-26-2", "C10H14O5V"),
    ("14523-22-9", "C4Cl2O4Rh2"),
    ("139220-25-0", "C30H35F12MoNO2"),
    ("34767-55-0", "C21H35O2Rh"),
    ("10210-68-1", "C8Co2O8"),
    ("12245-39-5", "C13H19O2Rh"),
    ("14871-41-1", "C37H30ClIrOP2"),
    ("149796-59-8", "C31H32O4P2Pd"),
    ("17185-29-4", "C55H46OP3Rh"),
    ("2361069-97-6", "C43H65ClNO3PPd"),
])
def test_complete_formula_unit_resolves_in_both_directions(
    library: ReagentLibrary, cas: str, formula: str,
) -> None:
    item = library.lookup(cas=cas).substance
    assert item.sources and item.possible_roles
    mol = Chem.MolFromSmiles(item.smiles)
    assert Chem.GetFormalCharge(mol) == 0
    assert CalcMolFormula(mol) == formula
    assert library.lookup(smiles=item.smiles).substance.cas == cas


@pytest.mark.parametrize("cas,old", [
    ("1314-23-4", "O=[Zr]"),
    ("2526-64-9", "[Au+].[Br-].[Br-].[Na+]"),
    ("15684-36-3", "[Ni+2].F[B-](F)(F)F.F[B-](F)(F)F"),
    ("14523-22-9", "[Rh].[Rh]" + ".[C-]#[O+]" * 4),
    ("1212008-99-5", "C=C.[Pt]" + ".P(c1ccccc1)(c1ccccc1)c1ccccc1" * 2),
])
def test_charge_balance_is_insufficient_for_identity(
    library: ReagentLibrary, cas: str, old: str,
) -> None:
    assert Chem.GetFormalCharge(Chem.MolFromSmiles(old)) == 0
    assert library.lookup(smiles=old).identity.substance_id != "cas:" + cas
    conflict = library.lookup(cas=cas, smiles=old)
    assert conflict.status == "conflict" and not conflict.substance


@pytest.mark.parametrize("name,metal,count", [
    ("Co(acac)3", "Co", 3), ("Co(acac)2", "Co", 2),
    ("Mn(acac)3", "Mn", 3), ("Mn(acac)2", "Mn", 2), ("Ru(acac)3", "Ru", 3),
])
def test_acac_is_a_monoanion_on_each_ligand(
    library: ReagentLibrary, name: str, metal: str, count: int,
) -> None:
    mol = Chem.MolFromSmiles(library.lookup(name).substance.smiles)
    anion = Chem.MolToSmiles(Chem.MolFromSmiles("CC(=O)C=C([O-])C"))
    assert Chem.MolToSmiles(mol).split(".").count(anion) == count
    centers = [a for a in mol.GetAtoms() if a.GetSymbol() == metal]
    assert len(centers) == 1 and centers[0].GetFormalCharge() == count


def test_chiral_ts_dpen_is_not_unspecified(library: ReagentLibrary) -> None:
    cas = "174813-81-1"
    mol = Chem.MolFromSmiles(library.lookup(cas).substance.smiles)
    sites = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    assert [code for _, code in sites] == ["S", "S"]
    Chem.RemoveStereochemistry(mol)
    assert library.lookup(cas=cas, smiles=Chem.MolToSmiles(mol)).status == "conflict"


@pytest.mark.parametrize("cas,kind", [
    ("15244-10-7", "hydrate"), ("12067-99-1", "hydrate"),
    ("68478-92-2", "solution"), ("1336-21-6", "solution"),
])
def test_variable_compositions_preserve_the_claim_without_a_fixed_graph(
    library: ReagentLibrary, cas: str, kind: str,
) -> None:
    report = library.lookup(cas)
    assert report.substance.cas == cas and not report.substance.smiles
    assert report.substance.caution and "INCOMPLETE_REGISTRY_GRAPH" in report.warnings
    form = report.reported_form
    assert form.kind == kind and len(form.components) == 2 and form.sources
    assert form.concentration is None and form.loading is None
    assert not report.components


def test_ammonia_solution_does_not_select_neat_ammonia(library: ReagentLibrary) -> None:
    active = library.lookup("NH3").substance
    solution = library.lookup("NH4OH")
    assert solution.substance.cas == "1336-21-6"
    assert solution.reported_form.components[0].substance_id == active.substance_id
    assert not library.lookup("NH4OH", cas=active.cas).substance
    graph = "[NH4+].[OH-]"
    patent = library.lookup(smiles=graph, scope="expanded-conditions/uspto_condition_reactions_cleaned")
    assert patent.status == "review" and patent.source_review.sources
    assert not library.lookup(smiles=graph).source_review


@pytest.mark.parametrize("query,role", [
    ("Et2Zn", "organometallic_reagent"), ("Ph2Zn", "organometallic_reagent"),
    ("Ph3PCl2", "halogenating_agent"), ("Bu4NBF4", "additive"),
    ("PCy3-HBF4", "ligand_precursor"), ("223655-16-1", "ligand"),
    ("(phen)CuCF3", "organometallic_reagent"),
])
def test_possible_roles_distinguish_reagents_from_catalysts_and_donors(
    library: ReagentLibrary, query: str, role: str,
) -> None:
    item = library.lookup(query).substance
    assert item.sources and item.possible_roles == (role,)


@pytest.mark.parametrize("name,roles", [
    ("Ac2O", {"solvent", "acylating_agent"}),
    ("POCl3", {"halogenating_agent", "dehydrating_agent", "condensation_agent"}),
    ("TEMPO", {"oxidant", "organo_catalyst"}),
    ("TCCA", {"oxidant", "halogenating_agent"}),
    ("Sodium azide", {"additive", "azidating_agent"}),
    ("BCl3", {"acid", "deprotecting_agent"}),
    ("BBr3", {"acid", "deprotecting_agent"}),
    ("Selectfluor", {"oxidant", "halogenating_agent"}),
    ("BSTFA", {"additive", "silylating_agent"}),
])
def test_role_choices_are_preserved(
    library: ReagentLibrary, name: str, roles: set[str],
) -> None:
    assert roles <= set(library.lookup(name).substance.possible_roles)


@pytest.mark.parametrize("label,first,second", [
    ("BSA", "10416-59-8", "132255-83-5"),
    ("Ag2O", "20667-12-3", "11113-88-5"),
    ("Silver oxide", "20667-12-3", "11113-88-5"),
    ("amyl nitrite", "463-04-7", "110-46-3"),
])
def test_shared_name_requires_independent_identifiers(
    library: ReagentLibrary, label: str, first: str, second: str,
) -> None:
    query = library.lookup(label, scope=ROCHE_SCOPE)
    assert query.status == "ambiguous" and not query.substance
    assert set(query.identity.candidates) == {"cas:" + first, "cas:" + second}
    graph = library.lookup(first).substance.smiles
    result = library.lookup(label, scope="expanded-conditions/cbyd", smiles=graph)
    assert result.substance.cas == first
    assert not library.lookup(label, cas=second, smiles=graph).substance


def test_linear_and_branched_nitrites_have_distinct_graphs(library: ReagentLibrary) -> None:
    linear = library.lookup("amyl nitrite", smiles="CCCCCON=O")
    branched = library.lookup("amyl nitrite", smiles="CC(C)CCON=O")
    assert linear.substance.cas == "463-04-7"
    assert branched.substance.cas == "110-46-3"
    assert library.lookup("iAmONO", smiles="CCCCCON=O").status == "conflict"


@pytest.mark.parametrize("label,ligand,precursor", [
    ("XPhos Pd G1", "XPhos", "Pd G1"),
    ("tBuXPhos Pd G1", "tBuXPhos", "Pd G1"),
    ("tBuXPhos Pd G4e", "tBuXPhos", "Pd G4e"),
    ("BrettPhos Pd G2", "BrettPhos", "Pd G2"),
    ("RuPhos Pd G1 MTBE adduct", "RuPhos", "Pd G1 MTBE"),
])
def test_new_precatalysts_lock_an_exact_form(
    library: ReagentLibrary, label: str, ligand: str, precursor: str,
) -> None:
    report = library.lookup(label)
    assert report.substance.smiles and report.substance.sources
    options = hte_options(report, library)
    assert options.precursors == (options.locked_precursor,) == (precursor,)
    free = library.lookup(ligand)
    assert free.substance.cas != report.substance.cas
    assert any(x.substance_id == report.substance.substance_id for x in free.bound_forms)


def test_historical_ruphos_claim_cannot_supply_an_mtbe_solvate(
    library: ReagentLibrary,
) -> None:
    historical = library.lookup("1028206-60-1")
    assert historical.substance.caution and not historical.substance.smiles
    assert not hte_options(historical, library)
    assert not library.lookup("RuPhos Pd G1 MTBE adduct", cas="1028206-60-1").substance
