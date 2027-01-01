"""Coupling reagent isomers, complete salts and conflicting formulation evidence."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from reagent_poc.library import ReagentLibrary
from reagent_poc.pipeline import resolve_demand


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize("name,cas,other", [
    ("TBTU", "125700-67-6", "CN(C)C(On1nnc2ccccc21)=[N+](C)C.F[B-](F)(F)F"),
    ("TCTU", "330641-16-2", "CN(C)C(On1nnc2ccc(Cl)cc21)=[N+](C)C.F[B-](F)(F)F"),
    ("HCTU", "330645-87-9", "CN(C)C(On1nnc2ccc(Cl)cc21)=[N+](C)C.F[P-](F)(F)(F)(F)F"),
    ("HBPyU", "105379-24-6", "C1CCN(C1)C(=[N+]2CCCC2)On1nnc2ccccc21.F[P-](F)(F)(F)(F)F"),
])
def test_uronium_drawings_are_not_aliases_of_the_n_oxide(
    library: ReagentLibrary, name: str, cas: str, other: str,
) -> None:
    material = library.lookup(name, cas=cas).substance
    assert material.cas == cas and material.possible_roles == ("condensation_agent",)
    assert material.sources and "[O-]" in material.smiles
    assert library.lookup(smiles=material.smiles).substance.cas == cas
    molecule = Chem.MolFromSmiles(material.smiles)
    alternative = Chem.MolFromSmiles(other)
    assert Chem.GetFormalCharge(molecule) == 0
    assert CalcMolFormula(molecule) == CalcMolFormula(alternative)
    assert Chem.MolToSmiles(molecule) != Chem.MolToSmiles(alternative)
    for result in (library.lookup(smiles=other), library.lookup(name, cas=cas, smiles=other)):
        assert result.status in {"review", "conflict"} and not result.substance
        assert result.source_review.sources and name in result.source_review.title
        assert "SOURCE_GRAPH_REVIEW" in result.warnings
    demand = resolve_demand({
        "scope": "test", "corpus": "test", "role": "reagent", "occurrences": 2,
        "identifiers": [{"identifier_type": "smiles", "value": other}],
    }, library)
    assert demand["status"] == "review" and not demand["substance_id"]


@pytest.mark.parametrize("code,formula", [
    ("101385-69-7", "C5H10ClF6N2P"), ("TDBTU", "C12H16BF4N5O2"),
    ("TPTU", "C10H16BF4N3O2"), ("HDMC", "C13H17ClF6N5O2P"),
    ("PyClocK", "C18H27ClF6N6OP2"), ("CITU", "C13H12Cl4F6N3O3P"),
    ("HSPyU", "C13H20F6N3O3P"), ("AOP", "C11H21F6N7OP2"),
    ("PyCIU", "C9H16ClF6N2P"), ("EDC methiodide", "C9H20IN3"),
])
def test_activation_salts_require_the_complete_counterion(
    library: ReagentLibrary, code: str, formula: str,
) -> None:
    item = library.lookup(code).substance
    assert item.possible_roles == ("condensation_agent",)
    graph = Chem.MolFromSmiles(item.smiles)
    assert CalcMolFormula(graph) == formula and Chem.GetFormalCharge(graph) == 0
    assert len(Chem.GetMolFrags(graph)) == 2
    assert library.lookup(smiles=item.smiles).substance.cas == item.cas
    for part in item.smiles.split("."):
        result = library.lookup(smiles=part)
        assert not result.substance or result.substance.cas != item.cas


@pytest.mark.parametrize("name", ["TOTU", "PyOxim"])
def test_missing_oxime_geometry_cannot_identify_a_specific_isomer(
    library: ReagentLibrary, name: str,
) -> None:
    item = library.lookup(name).substance
    graph = Chem.MolFromSmiles(item.smiles)
    assert any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in graph.GetBonds())
    drawing = Chem.MolToSmiles(graph, isomericSmiles=False)
    held = library.lookup(smiles=drawing)
    assert held.status == "review" and held.source_review and not held.substance
    assert library.lookup(smiles=item.smiles).substance.cas == item.cas


def test_incomplete_or_disputed_salt_drawings_are_withheld(library: ReagentLibrary) -> None:
    for label in ("TNTU", "TBATB", "9050-97-9"):
        held = library.lookup(label)
        assert not held.substance.smiles
        assert "INCOMPLETE_REGISTRY_GRAPH" in held.warnings
    assert library.lookup("TBATB").substance.cas != library.lookup("TBAB").substance.cas
    assert library.lookup(smiles="C[N+](C)(C)C.[Cl-]").substance.cas == "75-57-0"


@pytest.mark.parametrize("first,second", [
    ("59-67-6", "54-86-4"), ("95-95-4", "136-32-3"),
    ("1499-21-4", "2524-64-3"), ("13590-82-4", "10294-42-5"),
    ("131-08-8", "153277-35-1"), ("101385-69-7", "37091-73-9"),
])
def test_acid_salt_hydrate_and_constitution_are_part_of_identity(
    library: ReagentLibrary, first: str, second: str,
) -> None:
    a, b = (library.lookup(cas=number).substance for number in (first, second))
    assert a.smiles != b.smiles
    assert library.lookup(smiles=a.smiles).substance.cas == first
    assert library.lookup(smiles=b.smiles).substance.cas == second
    assert library.lookup(cas=first, smiles=b.smiles).status == "conflict"
    assert library.lookup(cas=second, smiles=a.smiles).status == "conflict"


def test_phosphinic_chloride_keeps_both_carbon_phosphorus_bonds(library: ReagentLibrary) -> None:
    reagent = library.lookup("Diphenylphosphinic chloride").substance
    assert reagent.cas == "1499-21-4"
    assert library.lookup("Ph2POCl").substance.cas == reagent.cas
    assert CalcMolFormula(Chem.MolFromSmiles(reagent.smiles)) == "C12H10ClOP"
    assert CalcMolFormula(Chem.MolFromSmiles(library.lookup("FDPP").substance.smiles)) == "C18H10F5O2P"
    assert not library.lookup(cas="136-32-3").substance.possible_roles


@pytest.mark.parametrize("code,formula", [
    ("CTAB", "C19H42BrN"), ("762-04-9", "C4H11O3P"), ("Me3N.BH3", "C3H12BN"),
    ("10025-84-0", "H14Cl3LaO7"), ("12037-29-5", "O11Pr6"),
    ("6381-59-5", "C4H12KNaO10"), ("25316-59-0", "C19H34BrN"),
])
def test_complete_materials_preserve_formula_and_charge(
    library: ReagentLibrary, code: str, formula: str,
) -> None:
    item = library.lookup(code).substance
    graph = Chem.MolFromSmiles(item.smiles)
    assert CalcMolFormula(graph) == formula and Chem.GetFormalCharge(graph) == 0
    assert item.sources and library.lookup(smiles=item.smiles).substance.cas == item.cas


def test_aqueous_quaternary_base_is_not_a_neat_reagent(library: ReagentLibrary) -> None:
    salt = library.lookup("Benzyltrimethylammonium hydroxide")
    assert salt.substance.cas == "100-85-6" and not salt.reported_form
    label = "Benzyltrimethylammoniumhydroxide,w/waq.soln."
    solution = library.lookup(label, cas="100-85-6")
    assert not solution.substance and solution.status == "review"
    form = solution.reported_form
    assert form.kind == "solution" and not form.concentration
    assert [c.substance_id for c in form.components] == ["cas:100-85-6", "cas:7732-18-5"]
    assert form.component_claims[0].value == "100-85-6"
    water = library.lookup(label, cas="7732-18-5")
    assert water.status == "review" and not water.substance
    assert not water.reported_form.component_claims
    assert library.lookup(label, cas="64-17-5").status == "conflict"
