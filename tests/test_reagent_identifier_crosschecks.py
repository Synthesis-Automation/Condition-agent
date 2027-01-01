"""Cross-check reported names, MDL codes, stereo, hydrates and complete metal assemblies."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from condition_registry import get_registry
from reagent_poc.library import ReagentLibrary


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize("code,cas,formula", [
    ("MFCD00005953", "110-85-0", "C4H10N2"),
    ("MFCD00011732", "110-86-1", "C5H5N"),
    ("MFCD00003527", "7558-80-7", "H2NaO4P"),
    ("MFCD00003496", "7558-79-4", "HNa2O4P"),
    ("MFCD00014148", "7784-09-0", "Ag3O4P"),
    ("MFCD00052271", "51285-26-8", "C6H8ClN3"),
    ("MFCD00075322", "2004-14-0", "C3H9LiOSi"),
    ("MFCD00143911", "55120-75-7", "C2CaF6O6S2"),
    ("MFCD01863108", "111324-03-9", "C14H39N7P2"),
    ("MFCD00149670", "50525-27-4", "C30H36Cl2N6O6Ru"),
    ("MFCD00013206", "12081-16-2", "C8H16Cl2Rh2"),
    ("MFCD09038820", "146960-90-9", "C34H52FeP2"),
    ("MFCD01630818", "84680-95-5", "C26H44FeP2"),
    ("MFCD00075435", "12354-84-6", "C20H30Cl4Ir2"),
    ("MFCD08064027", "90614-07-6", "C20H28I4Ru2"),
    ("MFCD00134224", "14783-09-6", "C12H8Cl2CuN2"),
    ("MFCD00192008", "14783-10-9", "C12H8Cl2N2Pd"),
])
def test_crosschecked_identifier_has_whole_graph(
    library: ReagentLibrary, code: str, cas: str, formula: str,
) -> None:
    report = library.lookup(mfcd=code, cas=cas)
    assert report.status == "resolved" and report.substance.cas == cas
    assert report.substance.sources
    molecule = Chem.MolFromSmiles(report.substance.smiles)
    assert Chem.GetFormalCharge(molecule) == 0
    assert CalcMolFormula(molecule) == formula
    assert library.lookup(mfcd=code, smiles=report.substance.smiles).status == "resolved"


@pytest.mark.parametrize("name,code", [
    ("Pyridine", "MFCD00005953"),
    ("Piperazine", "MFCD00011732"),
    ("NaH2PO4", "MFCD00003496"),
    ("Na2HPO4", "MFCD00003527"),
    ("NaOTf", "MFCD00003515"),
    ("CumeneOOH", "MFCD00010911"),
    ("Ru(bpy)3Cl2", "MFCD00149670"),
])
def test_supplier_code_never_overrides_incompatible_name(
    library: ReagentLibrary, name: str, code: str,
) -> None:
    report = library.lookup(name, mfcd=code, scope="expanded-conditions/hitea")
    assert report.status == "conflict" and not report.substance
    assert "CONTRADICTORY_IDENTIFIERS" in report.identity.warnings


@pytest.mark.parametrize("anhydrous,hydrate,waters", [
    ("110-85-0", "142-63-2", 6),
    ("7558-80-7", "13472-35-0", 2),
    ("7778-53-2", "27176-10-9", 1),
    ("7786-30-3", "7791-18-6", 6),
    ("373-68-2", "17787-40-5", 4),
    ("14323-06-9", "50525-27-4", 6),
])
def test_neither_direction_of_hydrate_substitution_is_a_match(
    library: ReagentLibrary, anhydrous: str, hydrate: str, waters: int,
) -> None:
    dry = library.lookup(cas=anhydrous).substance
    wet = library.lookup(cas=hydrate).substance
    assert wet.smiles.split(".").count("O") == waters
    assert "O" not in dry.smiles.split(".")
    assert library.lookup(cas=dry.cas, smiles=wet.smiles).status == "conflict"
    assert library.lookup(cas=wet.cas, smiles=dry.smiles).status == "conflict"


def test_repeated_code_across_hydration_states_does_not_confirm_the_salt(
    library: ReagentLibrary,
) -> None:
    assert not library.lookup(mfcd="MFCD00011106").substance
    assert library.lookup("MgCl2", mfcd="MFCD00011106").status == "review"
    assert not library.lookup("Bu3P").substance
    assert not library.lookup("PMP", scope="expanded-conditions/hitea").substance


def test_saturated_rings_do_not_stand_in_for_cyclopentadienyl_donors(
    library: ReagentLibrary,
) -> None:
    saturated = "C1CCC(P(C2CCCCC2)C2CCCC2)CC1"
    old = library.lookup(mfcd="MFCD09038820", smiles=f"{saturated}.{saturated}.[Fe]")
    assert old.status == "conflict" and not old.substance
    cp = "C1(C(C(C(C1C)C)C)C)C"
    old = library.lookup(mfcd="MFCD00075435", smiles=f"{cp}.{cp}.[Ir](Cl)Cl.[Ir](Cl)Cl")
    assert old.status == "conflict" and not old.substance
    assert not library.lookup("PCypCy2").substance
    assert library.lookup("dcypf").substance.cas == "146960-90-9"


def test_relative_and_absolute_diamine_labels_remain_distinct(library: ReagentLibrary) -> None:
    rr = library.lookup(mfcd="MFCD00671527").substance
    assert rr.cas == "68737-65-5"
    graph = Chem.MolFromSmiles(rr.smiles)
    assert [s for _, s in Chem.FindMolChiralCenters(graph)] == ["R", "R"]
    assert library.lookup(mfcd="MFCD00671527", smiles="CN[C@H]1CCCC[C@@H]1NC").status == "conflict"
    relative = library.lookup(cas="67579-81-1")
    assert relative.substance and not relative.substance.smiles
    assert library.lookup(cas="67579-81-1", smiles=rr.smiles).status == "conflict"
    assert not library.lookup(mfcd="MFCD04038734").substance
    assert not library.lookup(cas="362524-23-0").substance.smiles


def test_disputed_and_isotope_specific_records(library: ReagentLibrary) -> None:
    d4 = library.lookup(mfcd="MFCD00064508").substance
    atoms = Chem.MolFromSmiles(d4.smiles).GetAtoms()
    assert sum(a.GetIsotope() == 2 for a in atoms) == 4
    assert library.lookup("NH4Cl", mfcd="MFCD00064508").status == "conflict"
    assert library.lookup("isopropylmagnesium chloride").substance.cas == "1068-55-9"
    assert library.lookup("Turbo Grignard").substance.cas == "745038-86-2"
    assert not library.lookup(cas="807329-97-1").substance.smiles
    assert not library.lookup("iPrMgCl", cas="807329-97-1").substance


def test_fluorescein_reuses_the_existing_identity(library: ReagentLibrary) -> None:
    found = library.lookup("fluorescein", cas="2321-07-5", mfcd="MFCD00005050")
    assert found.identity.substance_id == "registry-row:19765"
    assert get_registry().resolve_id("registry-row:19765").substance.cas == "2321-07-5"
    quinoid = "O=C(O)c1ccccc1-c1c2ccc(=O)cc-2oc2cc(O)ccc12"
    alternate = library.lookup(smiles=quinoid)
    assert found.identity.substance_id == alternate.identity.substance_id
    assert library.lookup(cas="518-47-8", smiles=quinoid).status == "conflict"


@pytest.mark.parametrize("cas,formula,other", [
    ("563-63-3", "C2H3AgO2", "610791-05-4"),
    ("610791-05-4", "C10H17NO4", "563-63-3"),
    ("16961-25-4", "H7AuCl4O3", "7440-57-5"),
    ("2002-24-6", "C2H8ClNO", "141-43-5"),
    ("7782-85-6", "H15Na2O11P", "7558-79-4"),
    ("1295649-41-0", "C29H34BNOP2Ru", "66534-97-2"),
    ("66534-97-2", "C28H30ClNP2", "1295649-41-0"),
    ("13746-66-2", "C6FeK3N6", "13943-58-3"),
    ("13943-58-3", "C6FeK4N6", "13746-66-2"),
    ("105832-38-0", "C9H16BF4N3O3", "615-67-8"),
])
def test_different_compositions_no_longer_share_graphs(
    library: ReagentLibrary, cas: str, formula: str, other: str,
) -> None:
    material = library.lookup(cas=cas).substance
    mol = Chem.MolFromSmiles(material.smiles)
    assert CalcMolFormula(mol) == formula and Chem.GetFormalCharge(mol) == 0
    assert library.lookup(smiles=material.smiles).substance.cas == cas
    assert library.lookup(cas=other, smiles=material.smiles).status == "conflict"


def test_repaired_graphs_have_distinct_functions(library: ReagentLibrary) -> None:
    assert "metal_catalyst" not in library.lookup(cas="610791-05-4").substance.possible_roles
    assert library.lookup("AgOAc").substance.cas == "563-63-3"
    assert "condensation_agent" in library.lookup("TSTU").substance.possible_roles
    assert "metal_catalyst" in library.lookup("Ru-MACHO-BH").substance.possible_roles
    for cas, valence in (("13746-66-2", 3), ("13943-58-3", 2)):
        mol = Chem.MolFromSmiles(library.lookup(cas=cas).substance.smiles)
        assert [a.GetFormalCharge() for a in mol.GetAtoms() if a.GetSymbol() == "Fe"] == [valence]


@pytest.mark.parametrize("ss,rr,centres", [
    ("21436-03-3", "20439-47-8", 2),
    ("824395-67-7", "528565-79-9", 4),
])
def test_opposite_enantiomers_have_distinct_graphs(
    library: ReagentLibrary, ss: str, rr: str, centres: int,
) -> None:
    for cas, other, label in ((ss, rr, "S"), (rr, ss, "R")):
        material = library.lookup(cas=cas).substance
        mol = Chem.MolFromSmiles(material.smiles)
        assigned = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        assert [c for _, c in assigned] == [label] * centres
        assert library.lookup(cas=other, smiles=material.smiles).status == "conflict"
        plain = Chem.MolToSmiles(mol, isomericSmiles=False)
        assert not library.lookup(smiles=plain).substance
    assert not library.lookup("rac-1,2-Diaminocyclohexane").substance


@pytest.mark.parametrize("cas,form,incompatible", [
    ("39394-84-8", "mixture", "1314-56-3"),
    ("1121-22-8", "mixture", "21436-03-3"),
    ("6143-29-9", "mixture", "498-66-8"),
    ("556-48-9", "mixture", "123-31-9"),
    ("68168-23-0", "hydrate", "7585-39-9"),
    ("143983-91-9", "hydrate", "10025-82-8"),
    ("27610-45-3", "hydrate", "1313-82-2"),
    ("9002-89-5", "polymer", "75-07-0"),
    ("55279-75-9", "polymer", "100-52-7"),
    ("63148-62-9", "polymer", "1825-61-2"),
    ("7782-42-5", "solid", "74-82-8"),
    ("99685-96-8", "solid", "74-82-8"),
])
def test_material_form_does_not_inherit_single_compound_graph(
    library: ReagentLibrary, cas: str, form: str, incompatible: str,
) -> None:
    report = library.lookup(cas=cas)
    assert report.reported_form.kind == form
    assert not report.substance.smiles
    graph = library.lookup(cas=incompatible).substance.smiles
    assert graph
    conflict = library.lookup(cas=cas, smiles=graph)
    assert conflict.status == "conflict" and not conflict.reported_form


def test_eaton_constituents_are_not_individual_additions(library: ReagentLibrary) -> None:
    result = library.lookup("Eaton's reagent")
    assert result.reported_form.kind == "mixture" and not result.components
    assert {p.substance_id for p in result.reported_form.components} == {
        "cas:1314-56-3", "cas:75-75-2",
    }
    assert not library.lookup("Phosphorus pentoxide").reported_form


@pytest.mark.parametrize("scope", [
    "expanded-conditions/uspto_condition_reactions_cleaned", "patent-routes",
])
def test_standalone_patent_carbon_requires_context(library: ReagentLibrary, scope: str) -> None:
    held = library.lookup(smiles="C", scope=scope)
    assert held.status == "review" and held.source_review and not held.substance
    assert "SOURCE_GRAPH_REVIEW" in held.warnings
    assert library.lookup(smiles="C").substance.cas == "74-82-8"
    assert library.lookup(smiles="C", cas="74-82-8", scope=scope).status == "resolved"
    assert library.lookup(smiles="C", cas="7782-42-5", scope=scope).status == "conflict"
    assert library.lookup(smiles="CC", scope=scope).source_review is None


@pytest.mark.parametrize("query,cas,formula", [
    ("RhCl3", "10049-07-7", "Cl3Rh"),
    ("TiCl3", "7705-07-9", "Cl3Ti"),
    ("CeCl3.7H2O", "18618-55-8", "H14CeCl3O7"),
    ("LTBA", "17476-04-9", "C12H28AlLiO3"),
    ("InI", "13966-94-4", "IIn"),
    ("InI3", "13510-35-5", "I3In"),
    ("ZrCl4", "10026-11-6", "Cl4Zr"),
    ("CoI2", "15238-00-3", "CoI2"),
    ("PhMgCl", "100-59-4", "C6H5ClMg"),
    ("iPrMgBr", "920-39-8", "C3H7BrMg"),
    ("TMSCH2Li", "1822-00-0", "C4H11LiSi"),
    ("Cp2ZrH2", "37342-98-6", "C10H12Zr"),
    ("P(t-Bu)3HBF4", "131274-22-1", "C12H28BF4P"),
    ("P(NMe2)3", "1608-26-0", "C6H18N3P"),
    ("(S,S)-PhBPE", "824395-67-7", "C34H36P2"),
    ("[Ir(ppy)2(bpy)]PF6", "106294-60-4", "C32H24F6IrN4P"),
    ("[Pd(IPr)Cl2]2", "444910-17-2", "C54H72Cl4N4Pd2"),
    ("FPhos Pd G6 TES", "3059853-81-2", "C38H46BrF6O4PPdSi"),
])
def test_reviewed_formulas_include_precursors_and_counterions(
    library: ReagentLibrary, query: str, cas: str, formula: str,
) -> None:
    result = library.lookup(query)
    assert result.status == "resolved" and result.substance.cas == cas
    assert result.substance.sources
    mol = Chem.MolFromSmiles(result.substance.smiles)
    assert Chem.GetFormalCharge(mol) == 0 and CalcMolFormula(mol) == formula
    assert library.lookup(smiles=result.substance.smiles).substance.cas == cas


def test_graph_repair_does_not_invent_reagent_stereochemistry(library: ReagentLibrary) -> None:
    salen = library.lookup(cas="250611-13-3").substance
    mol = Chem.MolFromSmiles(salen.smiles)
    assert CalcMolFormula(mol) == "C36H52AlClN2O2"
    assert [s for _, s in Chem.FindMolChiralCenters(mol)] == ["R", "R"]
    assert library.lookup(
        cas=salen.cas, smiles=Chem.MolToSmiles(mol, isomericSmiles=False)
    ).status == "conflict"
    assert not library.lookup(cas="583844-38-6").substance.smiles
    assert not library.lookup(cas="199684-47-4").substance.smiles


def test_protonated_donor_and_bound_ligand_are_separate(library: ReagentLibrary) -> None:
    salt = library.lookup("P(t-Bu)3HBF4").substance
    assert salt.possible_roles == ("ligand_precursor",)
    assert library.lookup("P(tBu)3", smiles=salt.smiles).status == "conflict"
    complex_report = library.lookup("FPhos Pd G6 TES")
    assert complex_report.bound_forms[0].ligand_id == "cas:3059853-80-1"
    assert not complex_report.components
    assert "BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION" in complex_report.warnings
    assert not library.lookup("FPhos Pd G6 OTES", scope="roche-v2.1").substance


def test_deuterated_boron_compounds_do_not_select_each_other(library: ReagentLibrary) -> None:
    d4 = library.lookup("NaBD4").substance
    d3 = library.lookup("BD3").substance
    for substance, hydrogen_count in ((d4, 4), (d3, 3)):
        molecule = Chem.MolFromSmiles(substance.smiles)
        assert sum(a.GetIsotope() == 2 for a in molecule.GetAtoms()) == hydrogen_count
    assert library.lookup("NaBH4", smiles=d4.smiles).status == "conflict"
    assert library.lookup("NaBD4", smiles=d3.smiles).status == "conflict"
    assert library.lookup(smiles="[B]").substance.cas == "7440-42-8"
    assert not library.lookup(smiles="B").substance


def test_chlorides_and_solutions_have_distinct_lookups(library: ReagentLibrary) -> None:
    dry = library.lookup("RhCl3")
    wet = library.lookup(cas="20765-98-4")
    assert wet.reported_form.kind == "hydrate" and not wet.substance.smiles
    assert library.lookup(cas=wet.substance.cas, smiles=dry.substance.smiles).status == "conflict"
    titanium = library.lookup("TiCl3").substance
    for query in ("Titanium(III) chloride in hydrochloric acid", "12003-13-3"):
        report = library.lookup(query)
        assert not report.substance.smiles and report.reported_form
        assert report.substance.cas != titanium.cas
        assert titanium.substance_id in {p.substance_id for p in report.reported_form.components}
    assert not library.lookup("TiCl3").reported_form


def test_triple_salt_and_active_salt_do_not_share_a_drawing(library: ReagentLibrary) -> None:
    active = library.lookup("KHSO5").substance
    assert active.cas == "10058-23-8" and active.smiles
    for cas in ("37222-66-5", "70693-62-8"):
        product = library.lookup(cas=cas)
        assert product.reported_form.kind == "mixture" and not product.substance.smiles
        assert {c.substance_id for c in product.reported_form.components} == {
            "cas:10058-23-8", "cas:7646-93-7", "cas:7778-80-5",
        }
        assert library.lookup(cas=cas, smiles=active.smiles).status == "conflict"


@pytest.mark.parametrize("query,graph,kind", [
    ("aq NaOH", "[Na+].[OH-]", "solution"),
    ("aq. KOH", "[K+].[OH-]", "solution"),
    ("30% H2O2", "OO", "solution"),
    ("aq. HCHO", "C=O", "solution"),
    ("10% Pd-C", "[Pd]", "supported_catalyst"),
    ("Pd/CaCO3", "[Pd]", "supported_catalyst"),
    ("RaNi", "[Ni]", "solid"),
    ("(HCHO)n", "C=O", "polymer"),
])
def test_an_active_ingredient_is_insufficient_for_whole_material_assignment(
    library: ReagentLibrary, query: str, graph: str, kind: str,
) -> None:
    result = library.lookup(query, smiles=graph, scope="expanded-conditions/cbyd")
    assert result.status == "review" and not result.substance
    assert result.reported_form.kind == kind and "FORM_EVIDENCE_ONLY" in result.warnings
    if kind == "solution":
        assert result.reported_form.component_claims
        assert not library.lookup(query).reported_form


@pytest.mark.parametrize("cas,formula", [
    ("14293-78-8", "K3O4V"),
    ("15060-59-0", "LiO3V"),
    ("13815-39-9", "K2N4O8Pt"),
    ("16920-94-8", "C6K2N6Pt"),
    ("17218-47-2", "F6K2Ni"),
    ("17712-66-2", "K3N6O12Rh"),
])
def test_salt_composition_does_not_assign_a_catalytic_role(
    library: ReagentLibrary, cas: str, formula: str,
) -> None:
    record = library.lookup(cas=cas).substance
    mol = Chem.MolFromSmiles(record.smiles)
    assert CalcMolFormula(mol) == formula and Chem.GetFormalCharge(mol) == 0
    assert not record.possible_roles
    assert library.lookup(cas=cas, smiles="[V]").status == "conflict"


def test_supplier_hydration_disagreements_are_not_fixed_by_dropping_water(
    library: ReagentLibrary,
) -> None:
    for cas in ("14323-36-5", "14516-46-2", "15375-84-5", "15708-41-5", "39208-16-7"):
        substance = library.lookup(cas=cas).substance
        assert substance.sources and not substance.smiles and not substance.possible_roles
    polymer = library.lookup(cas="921213-39-0")
    assert polymer.reported_form.kind == "polymer" and not polymer.substance.smiles
    assert not polymer.substance.possible_roles
    assert "metal_catalyst" not in library.lookup(cas="610-27-5").substance.possible_roles
