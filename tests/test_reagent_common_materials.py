"""Whole-material identity, coordination and formulation regressions for common synthesis."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from condition_registry import get_material_forms, get_registry
from condition_registry.material_forms import FORM_DEFINITIONS, load_material_forms
from reagent_poc.audit import ligand_observation
from reagent_poc.library import ROCHE_SCOPE, ReagentLibrary
from reagent_poc.pipeline import resolve_demand


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize("name,free_cas,salt_cas,free_formula,salt_formula", [
    ("IPr", "244187-81-3", "250285-32-6", "C27H36N2", "C27H37ClN2"),
    ("SIPr", "258278-28-3", "258278-25-0", "C27H38N2", "C27H39ClN2"),
    ("IMes", "141556-42-5", "141556-45-8", "C21H24N2", "C21H25ClN2"),
    ("SIMes", "173035-11-5", "173035-10-4", "C21H26N2", "C21H27ClN2"),
])
def test_free_carbene_and_precursor_are_distinct(
    library: ReagentLibrary, name: str, free_cas: str, salt_cas: str,
    free_formula: str, salt_formula: str,
) -> None:
    free = library.lookup(name).substance
    salt = library.lookup(name + ".HCl").substance
    assert (free.cas, salt.cas) == (free_cas, salt_cas)
    assert free.possible_roles == ("ligand",)
    assert salt.possible_roles == ("ligand_precursor",)
    assert CalcMolFormula(Chem.MolFromSmiles(free.smiles)) == free_formula
    assert CalcMolFormula(Chem.MolFromSmiles(salt.smiles)) == salt_formula
    assert library.lookup(name, smiles=salt.smiles).status == "conflict"
    assert library.lookup(name + "·HCl", smiles=free.smiles).status == "conflict"
    assert free.sources and salt.sources


@pytest.mark.parametrize("label,formula", [
    ("IPENT Cl", "C35H50Cl2N2"), ("DiMeIHept Cl", "C51H82Cl2N2"),
])
def test_roche_dichlorinated_backbone_is_one_donor(
    library: ReagentLibrary, label: str, formula: str,
) -> None:
    report = library.lookup(label, scope=ROCHE_SCOPE)
    graph = Chem.MolFromSmiles(report.substance.smiles)
    assert CalcMolFormula(graph) == formula
    assert len(Chem.GetMolFrags(graph)) == 1
    assert report.substance.possible_roles == ("ligand",)
    assert report.bound_forms and not report.components
    assert "BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION" in report.warnings
    assert not library.lookup(label).substance


@pytest.mark.parametrize("cas,formula", [
    ("14044-65-6", "C4H11BO"), ("13292-87-0", "C2H9BS"),
    ("52522-40-4", "C52H43Cl3O3Pd2"), ("1075198-30-9", "C12H19F6N4O4P"),
    ("30698-64-7", "C12H34Cl2Cu2N4O2"), ("1317-61-9", "Fe3O4"),
    ("7758-11-4", "HK2O4P"), ("28923-39-9", "C4H10Br2NiO2"),
])
def test_material_formula_includes_counterions_and_adducts(
    library: ReagentLibrary, cas: str, formula: str,
) -> None:
    record = library.lookup(cas).substance
    molecule = Chem.MolFromSmiles(record.smiles)
    assert Chem.GetFormalCharge(molecule) == 0
    assert CalcMolFormula(molecule) == formula
    assert record.sources and record.possible_roles
    assert library.lookup(cas=cas, smiles=record.smiles).substance == record


def test_carbodiimide_and_hydrochloride_are_separate(library: ReagentLibrary) -> None:
    edc = library.lookup("EDC").substance
    salt = library.lookup("EDCI.HCl").substance
    assert edc.cas == "1892-57-5" and salt.cas == "25952-53-8"
    assert edc.possible_roles == salt.possible_roles == ("condensation_agent",)
    assert library.lookup("EDC.HCl", smiles=edc.smiles).status == "conflict"
    assert library.lookup("EDC", cas=salt.cas).status == "conflict"


@pytest.mark.parametrize("label,r_cas,s_cas", [
    ("BINAP", "76189-55-4", "76189-56-5"),
    ("SEGPHOS", "244261-66-3", "210169-54-3"),
    ("DM-SEGPHOS", "850253-53-1", "210169-57-6"),
    ("DTBM-SEGPHOS", "566940-03-2", "210169-40-7"),
])
def test_axial_enantiomers_require_evidence_beyond_connectivity(
    library: ReagentLibrary, label: str, r_cas: str, s_cas: str,
) -> None:
    right = library.lookup("(R)-" + label).substance
    left = library.lookup("(S)-" + label).substance
    assert (right.cas, left.cas) == (r_cas, s_cas)
    assert library.lookup(label).status == "ambiguous"
    assert library.lookup(smiles=right.smiles).status == "ambiguous"
    assert library.lookup("(S)-" + label, cas=right.cas).status == "conflict"


def test_chiral_phospholanes_and_proline(library: ReagentLibrary) -> None:
    for label, assignment in (("(R,R)-Me-DuPhos", "R"), ("(S,S)-Me-DuPhos", "S")):
        molecule = Chem.MolFromSmiles(library.lookup(label).substance.smiles)
        centers = Chem.FindMolChiralCenters(molecule, includeUnassigned=True)
        assert [code for _, code in centers] == [assignment] * 4
    left = library.lookup("L-proline").substance
    right = library.lookup("D-proline").substance
    assert left.smiles != right.smiles
    assert library.lookup("L-proline", smiles=right.smiles).status == "conflict"
    assert not library.lookup("DL-proline").substance.smiles


@pytest.mark.parametrize("cas", ["67579-81-1", "158923-11-6", "1702311-34-9"])
def test_missing_stereochemistry_keeps_its_evidence(library: ReagentLibrary, cas: str) -> None:
    report = library.lookup(cas)
    assert report.status == "resolved"
    assert "INCOMPLETE_REGISTRY_GRAPH" in report.warnings
    assert not report.substance.smiles
    assert report.substance.caution and report.substance.sources
    assert not get_registry().resolve(cas=cas).substance.smiles


@pytest.mark.parametrize("name,cas,core", [
    ("cphos-pd-g3", "1447963-73-6", "N"),
    ("cphos-pd-g4", "1810068-32-6", "CN"),
    ("tbubrettphos-pd-g3", "1536473-72-9", "N"),
])
def test_generation_and_mesylate_are_part_of_the_precatalyst(
    library: ReagentLibrary, name: str, cas: str, core: str,
) -> None:
    report = library.lookup(name)
    ligand = library.lookup(report.bound_forms[0].ligand_id).substance
    assert report.substance.cas == cas and report.substance != ligand
    assert report.substance.possible_roles == ("metal_catalyst",)
    assert "BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION" in report.warnings
    backbone = "c1ccccc1-c1ccccc1[Pd]"
    salt = "OS(=O)(=O)C"
    proposed = f"{ligand.smiles}.{core}{backbone}{salt}"
    swapped = "CN" if core == "N" else "N"
    assert library.lookup(name, smiles=proposed).substance == report.substance
    for wrong in (
        ligand.smiles, f"{ligand.smiles}.{swapped}{backbone}{salt}",
        f"{ligand.smiles}.{core}{backbone}", proposed + ".[Cl-]",
    ):
        result = library.lookup(name, smiles=wrong)
        assert not result.substance and result.status in {"review", "conflict"}


def test_roche_allyl_forms_retain_conflicting_evidence(library: ReagentLibrary) -> None:
    dpe = library.lookup("DPEPhos Pd(allyl)Cl", scope=ROCHE_SCOPE)
    assert dpe.bound_forms[0].ligand_id == "cas:166330-10-5"
    assert CalcMolFormula(Chem.MolFromSmiles(dpe.substance.smiles)) == "C39H33ClOP2Pd"
    assert not library.lookup("DPEPhos Pd(allyl)Cl").substance
    cbridge = library.lookup("cBridP Pd(allyl)Cl", scope=ROCHE_SCOPE)
    assert cbridge.bound_forms[0].ligand_id == "cas:742103-27-1"
    assert not cbridge.substance.smiles and cbridge.substance.caution
    conflict = library.lookup("AmPhos Pd(crotyl)Cl", scope=ROCHE_SCOPE)
    assert conflict.status == "conflict" and not conflict.substance


@pytest.mark.parametrize("tag,ligand,formula", [
    ("P(tBu)2Ph)2PdCl2", "P(tBu)2Ph", "C28H46Cl2P2Pd"),
    ("P(tBu)(Cy)2)2PdCl2", "P(tBu)(Cy)2", "C32H62Cl2P2Pd"),
    ("dppdtbpf)PdCl2", "dppdtbpf", "C30H36Cl2FeP2Pd"),
    ("VPhos Pd G4", "VPhos", "C47H64NO4PPdS"),
    ("N-XantPhos Pd G3", "N-XantPhos", "C49H40N2O4P2PdS"),
    ("[Pd(allyl)(Me4-tBu-XPhos)]OTf", "Me4tBuXPhos", "C37H58F3O3PPdS"),
    ("[Pd(allyl)(RockPhos)]OTf", "RockPhos", "C35H54F3O4PPdS"),
    ("XPhos Pd(tBuInd)Cl", "XPhos", "C46H64ClPPd"),
    ("Jackie CPhos Pd G4", "Jackie CPhos", "C48H44F12N3O5PPdS"),
    ("(CyMPhos)PdCl2", "CyMPhos", "C42H60Cl2FeP2Pd"),
    ("IPent Pd(tBuInd)Cl]", "IPent", "C48H67ClN2Pd"),
    ("Piperidinyl-amino-pincer PdCl", "Piperidinyl-amino-pincer", "C26H45ClN6P2Pd"),
    ("Pd-PEPPSI-IPent Cl 3-chloropyridine", "IPENT Cl", "C40H54Cl5N3Pd"),
    ("SPhos Pd(tBuInd)Cl", "SPhos", "C39H50ClO2PPd"),
])
def test_roche_bound_forms_never_elect_an_additional_donor(
    library: ReagentLibrary, tag: str, ligand: str, formula: str,
) -> None:
    catalyst = library.lookup(tag, scope=ROCHE_SCOPE)
    free = library.lookup(ligand, scope=ROCHE_SCOPE)
    assert catalyst.substance.possible_roles == ("metal_catalyst",)
    assert "ligand" in free.substance.possible_roles
    assert CalcMolFormula(Chem.MolFromSmiles(catalyst.substance.smiles)) == formula
    pair = ligand_observation(catalyst, free)
    assert pair.status == "bound" and pair.bound_ligand_id == free.substance.substance_id
    assert pair.bound_ligand_id != catalyst.substance.substance_id
    assert ligand_observation(catalyst, library.lookup("PPh3")).status == "conflict"
    assert library.lookup(tag, smiles=free.substance.smiles, scope=ROCHE_SCOPE).status == "conflict"
    if tag.endswith("PdCl2"):
        assert not library.lookup(tag).substance
        assert not library.lookup(tag).bound_forms


@pytest.mark.parametrize("name,cas,other", [
    ("EDCI", "1892-57-5", "25952-53-8"), ("EDCl", "25952-53-8", "1892-57-5"),
])
def test_paired_name_is_evidence_for_one_source_drawing(
    library: ReagentLibrary, name: str, cas: str, other: str,
) -> None:
    def report(number: str, corpus: str = "cbyd") -> dict:
        graph = get_registry().resolve_id("cas:" + number).substance.smiles
        return resolve_demand({
            "scope": "expanded-conditions", "corpus": corpus, "role": "reagent",
            "occurrences": 1, "parents": 1,
            "identifiers": [
                {"identifier_type": "name", "value": name},
                {"identifier_type": "smiles", "value": graph},
            ],
        }, library)

    hit = report(cas)
    assert hit["substance_id"] == hit["paired_name"]["substance_id"] == "cas:" + cas
    assert hit["identifiers"][0]["value"] == hit["paired_name"]["label"] == name
    for miss in (report(other), report(cas, "hitea")):
        assert not miss["substance_id"] and "paired_name" not in miss


@pytest.mark.parametrize("name,cas,other,formula", [
    ("HFIP", "920-66-1", "38701-74-5", "C3H2F6O"),
    ("Octanoic acid", "124-07-2", "16577-52-9", "C8H16O2"),
    ("Sodium octanoate", "1984-06-1", "124-07-2", "C8H15NaO2"),
    ("AgF", "7775-41-9", "62965-10-0", "AgF"),
    ("P(tBu)2Ph", "32673-25-9", "34409-44-4", "C14H23P"),
])
def test_wrong_duplicate_graphs_are_separated_by_composition(
    library: ReagentLibrary, name: str, cas: str, other: str, formula: str,
) -> None:
    expected = library.lookup(name).substance
    previous_collision = library.lookup(other).substance
    assert expected.cas == cas and expected.smiles != previous_collision.smiles
    assert expected.sources and previous_collision.sources
    assert CalcMolFormula(Chem.MolFromSmiles(expected.smiles)) == formula
    assert library.lookup(smiles=expected.smiles).substance == expected
    assert library.lookup(name, smiles=previous_collision.smiles).status == "conflict"


@pytest.mark.parametrize("right,left,formula", [
    ("(+)-DET", "(-)-DET", "C8H14O6"),
    ("L-(+)-DIPT", "D-(-)-DIPT", "C10H18O6"),
    ("(R,R)-TsDPEN", "(S,S)-TsDPEN", "C21H22N2O2S"),
    ("(R,R)-TADDOL", "(S,S)-TADDOL", "C31H30O4"),
])
def test_donor_pairs_preserve_absolute_configuration(
    library: ReagentLibrary, right: str, left: str, formula: str,
) -> None:
    for name, other, config in [(right, left, "R"), (left, right, "S")]:
        record = library.lookup(name).substance
        molecule = Chem.MolFromSmiles(record.smiles)
        assert CalcMolFormula(molecule) == formula
        assert [code for _, code in Chem.FindMolChiralCenters(molecule)] == [config, config]
        assert library.lookup(other, smiles=record.smiles).status == "conflict"
        assert library.lookup(name, smiles=record.smiles).substance == record
        assert "ligand" in record.possible_roles


@pytest.mark.parametrize("name,number,cas", [
    ("P2-Et", "MFCD00145113", "165535-45-5"),
    ("P1-t-Bu", "MFCD00145111", "81675-81-2"),
    ("P1-t-Bu-tris", "MFCD00214188", "161118-67-8"),
    ("P4-t-Bu", "MFCD00145114", "111324-04-0"),
    ("BEMP", "MFCD00043143", "98015-45-3"),
    ("TBD", "MFCD00043003", "5807-14-7"),
    ("TMP.MgCl.LiCl", "MFCD12546030", "898838-07-8"),
])
def test_hitea_reagent_requires_agreement_with_typed_mfcd(
    library: ReagentLibrary, name: str, number: str, cas: str,
) -> None:
    scope = "expanded-conditions/hitea"
    report = library.lookup(name, mfcd=number, scope=scope)
    assert report.status == "resolved" and report.substance.cas == cas
    assert "base" in report.substance.possible_roles
    assert library.lookup(name, mfcd="MFCD00003548", scope=scope).status == "conflict"


def test_bound_precursor_salt_and_free_phosphine(library: ReagentLibrary) -> None:
    assert library.lookup("PMe3", smiles="CP(C)C").substance.cas == "594-09-2"
    assert library.lookup("PMe3", smiles="C#CC(CCC(=O)O)N").status == "conflict"
    salt = library.lookup("IPent.HCl", mfcd="MFCD27978383").substance
    assert salt.possible_roles == ("ligand_precursor",) and salt.cas == "1157867-61-2"
    chloride = library.lookup("IPENT Cl", scope=ROCHE_SCOPE).substance
    donor = library.lookup("IPent").substance
    assert len({salt.smiles, chloride.smiles, donor.smiles}) == 3


def test_hydroxyprolines_keep_both_stereocentres(library: ReagentLibrary) -> None:
    cas = ("51-35-4", "2584-71-6", "3398-22-9", "618-27-9")
    graphs = {library.lookup(c).substance.smiles for c in cas}
    assert len(graphs) == 4 and all("@" in s for s in graphs)
    assert library.lookup("trans-Hyp", scope=ROCHE_SCOPE).substance.cas == "51-35-4"
    assert library.lookup(smiles="O=C(O)C1CC(O)CN1").identity.substance_id not in {
        "cas:" + c for c in cas
    }


@pytest.mark.parametrize("label,kind,parts", [
    ("Pd/C", "supported_catalyst", 2), ("148618-32-0", "mixture", 4),
    ("AD-mix-α", "mixture", 4), ("Adams' catalyst", "hydrate", 2),
])
def test_form_is_evidence_only_and_never_a_standalone_component(
    library: ReagentLibrary, label: str, kind: str, parts: int,
) -> None:
    report = library.lookup(label)
    form = report.reported_form
    assert report.status == "review" and "FORM_EVIDENCE_ONLY" in report.warnings
    assert not report.substance and not report.components
    assert form and form.kind == kind and len(form.components) == parts
    assert form.caution and form.sources and form.definition_version == get_material_forms().version
    assert not library.lookup("Pd/C", cas="148618-32-0").reported_form


def test_aqueous_qualifiers_are_scoped_and_do_not_approve_the_solute(
    library: ReagentLibrary,
) -> None:
    scope = "expanded-conditions/hitea"
    report = library.lookup("NaOH(aq.)", mfcd="MFCD00003548", scope=scope)
    assert not report.substance and report.status == "review"
    solution = report.reported_form
    assert solution and solution.kind == "solution" and not solution.concentration
    assert [(p.kind, p.substance_id) for p in solution.components] == [
        ("solute", "cas:1310-73-2"), ("solvent", "cas:7732-18-5"),
    ]
    assert not library.lookup("NaOH(aq.)").reported_form
    assert not library.lookup("NaOH", scope=scope).reported_form
    assert not library.lookup("NaOH(aq.) 10eq.", scope=scope).reported_form.concentration
    known = library.lookup("NaOH(aq.) 0.1M", scope=scope)
    assert known.reported_form.concentration == "0.1 M"
    assert not library.lookup("NaOH(aq.) 5M", scope=scope).reported_form
    row = resolve_demand({
        "scope": "expanded-conditions", "corpus": "hitea", "role": "reagent",
        "occurrences": 1, "parents": 1,
        "identifiers": [{"identifier_type": "name", "value": "NaOH(aq.)"}],
    }, library)
    assert row["kind"] == "identifier" and row["status"] == "review"
    assert not row["substance_id"] and row["reported_form"]["scope"] == scope


def test_supported_loadings_and_variable_hydrates(library: ReagentLibrary) -> None:
    for label, metal in [("5% Rh/C", "Rh"), ("5% Pd/C", "Pd"), ("10% Pt/C", "Pt")]:
        report = library.lookup(label, scope="expanded-conditions/hitea")
        assert not report.substance and report.status == "review"
        assert metal in report.reported_form.loading
        assert not report.reported_form.concentration
    assert not library.lookup("Pd/C").reported_form.loading
    assert library.lookup("10% Pd/C").reported_form.loading.startswith("10%")
    iridium = library.lookup("14996-61-3")
    assert iridium.reported_form.kind == "hydrate" and not iridium.substance.smiles
    drawn = library.lookup(smiles="O.Cl[Ir](Cl)Cl")
    assert drawn.status == "review" and drawn.source_review and not drawn.substance
    assert library.lookup("10025-83-9", smiles="Cl[Ir](Cl)Cl").status == "resolved"


@pytest.mark.parametrize("short_name,material_id,amount", [
    ("MeLi", "material:methyllithium-1-6m-ether", "1.6 M"),
    ("MeMgBr", "material:memgbr-3m-ether", "3 M"),
    ("sec-BuLi", "material:secbuli-1-3m-cyclohexane", "1.3 M"),
])
def test_separate_organometallic_substance_and_specified_solution(
    library: ReagentLibrary, short_name: str, material_id: str, amount: str,
) -> None:
    solute = library.lookup(short_name)
    solution = library.lookup(material_id)
    assert solute.substance.smiles and not solute.reported_form
    assert solution.substance.substance_id == material_id
    assert not solution.substance.smiles
    form = solution.reported_form
    assert form.kind == "solution" and form.concentration == amount
    assert form.components[0].substance_id == solute.substance.substance_id
    assert form.components[1].kind == "solvent"


@pytest.mark.parametrize("change", [
    {"kind": "bad"}, {"components": []}, {"sources": ["http://example.org"]},
    {"loading": "5%"},
    {"labels": ["A", "a"]}, {"extra": True}, {"query_cas": "64-17-5"},
    {"components": [{"kind": "solute", "substance_id": "id:missing", "name": "a"}]},
])
def test_form_schema_validates_chemistry_references_and_scopes(
    tmp_path: Path, change: dict,
) -> None:
    data = json.loads(FORM_DEFINITIONS.read_text(encoding="utf-8"))
    item = next(i for i in data["forms"] if i["id"] == "aqueous-naoh")
    item.update(change)
    path = tmp_path / "forms.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError):
        load_material_forms(path)


@pytest.mark.parametrize("name,code,sid", [
    ("K2CO3(evap.)", "MFCD00011382", "cas:584-08-7"),
    ("K3PO4(evap.)", "MFCD00036295", "cas:7778-53-2"),
    ("s. NaHCO3(aq.)", "MFCD00003528", "cas:144-55-8"),
    ("1M K3PO4(aq.)", "MFCD00036295", "cas:7778-53-2"),
    ("NaOH(aq.)", "MFCD00003548", "cas:1310-73-2"),
])
def test_preparation_claims_can_confirm_a_component_without_promoting_it(
    library: ReagentLibrary, name: str, code: str, sid: str,
) -> None:
    scope = "expanded-conditions/hitea"
    report = library.lookup(name, mfcd=code, scope=scope)
    assert report.status == "review" and report.substance is None
    form = report.reported_form
    assert not form.conflicting_claims
    assert [(c.kind, c.value, c.candidates) for c in form.component_claims] == [
        ("mfcd", code, (sid,)),
    ]
    if "evap." in name:
        assert form.kind == "preparation" and not form.concentration
        assert not library.lookup(name).reported_form
    assert not library.lookup(name, scope=scope).reported_form.component_claims
    assert not library.lookup(name, cas="7732-18-5", scope=scope).reported_form.component_claims
    clash = library.lookup(name, mfcd="MFCD00010960", scope=scope)
    assert clash.status == "conflict" and not clash.substance
    assert "FORM_COMPONENT_CONFLICT" in clash.warnings
    assert clash.reported_form.conflicting_claims[0].candidates == ("cas:13400-13-0",)
    invalid = library.lookup(name, mfcd="MFCD00", scope=scope)
    assert invalid.status == "invalid_identifier" and not invalid.reported_form


@pytest.mark.parametrize("cas,formula", [
    ("1149-23-1", "C13H19NO4"), ("5980-97-2", "C9H13BO2"),
    ("109-05-7", "C6H13N"), ("75336-86-6", "C5H12N2"),
    ("941-37-7", "C12H19Br"), ("7487-94-7", "Cl2Hg"),
    ("330645-87-9", "C11H15ClF6N5OP"), ("56-37-1", "C13H22ClN"),
    ("3109-63-5", "C16H36F6NP"), ("7758-99-8", "H10CuO9S"),
    ("14220-64-5", "C14H10Cl2N2Pd"), ("12168-54-6", "Fe2NiO4"),
    ("2052-49-5", "C16H37NO"), ("7601-54-9", "Na3O4P"),
    ("21645-51-2", "H3AlO3"), ("2273-43-0", "C4H10O2Sn"),
    ("13478-10-9", "H8Cl2FeO4"), ("577-11-7", "C20H37NaO7S"),
    ("1271-19-8", "C10H10Cl2Ti"), ("1185-53-1", "C4H12ClNO3"),
    ("12030-49-8", "IrO2"), ("12137-21-2", "H2O3Pt"),
    ("16009-13-5", "C34H32ClFeN4O4"), ("1772-03-8", "C6H14ClNO5"),
    ("207121-46-8", "C3H10ClNO3S"), ("2156-56-1", "C2HCl2NaO2"),
    ("2696-84-6", "C9H13N"), ("35013-72-0", "C14H19N3O5S"),
    ("10124-56-8", "Na6O18P6"), ("769-42-6", "C6H8N2O3"),
])
def test_cross_reference_repairs_have_neutral_whole_graphs(
    library: ReagentLibrary, cas: str, formula: str,
) -> None:
    substance = library.lookup(cas).substance
    molecule = Chem.MolFromSmiles(substance.smiles)
    assert Chem.GetFormalCharge(molecule) == 0
    assert CalcMolFormula(molecule) == formula
    assert len(substance.sources) >= 2


def test_crossed_graphs_do_not_survive_as_alternative_identifiers(library: ReagentLibrary) -> None:
    ester = "CCOC(=O)C1=C(C)NC(C)=C(C1)C(=O)OCC"
    assert library.lookup(smiles=ester).substance.cas == "1149-23-1"
    assert library.lookup(cas="5980-97-2", smiles=ester).status == "conflict"
    assert library.lookup("Mesitylboronic acid").substance.cas == "5980-97-2"
    assert library.lookup(cas="1149-23-1", smiles="CCOC(=O)C1=C(C)N=C(C)C(C(=O)OCC)C1").status == "conflict"
    assert library.lookup(smiles="CC1CCCCN1").substance.cas == "109-05-7"
    assert library.lookup(smiles="C[C@@H]1CNCCN1").substance.cas == "75336-86-6"
    assert library.lookup(cas="75336-86-6", smiles="C[C@H]1CNCCN1").status == "conflict"
    assert library.lookup("Na3PO4").substance.smiles.count("[Na+]") == 3
    assert library.lookup("CuSO4").substance.cas == "7758-98-7"
    assert library.lookup("CuSO4.5H2O").substance.cas == "7758-99-8"


def test_meo_biphep_requires_axial_evidence_and_does_not_absorb_biphep(
    library: ReagentLibrary,
) -> None:
    assert library.lookup("MeO-BIPHEP").status == "ambiguous"
    for label, cas in (("(R)-MeOBiPHEP", "133545-16-1"), ("(S)-MeO-BIPHEP", "133545-17-2")):
        report = library.lookup(label)
        assert not report.substance.smiles and report.substance.cas == cas
        assert report.substance.possible_roles == ("ligand",)
        assert "INCOMPLETE_REGISTRY_GRAPH" in report.warnings
    assert library.lookup("MeO-BIPHEP", smiles=library.lookup("BIPHEP").substance.smiles).status == "conflict"
    assert not library.lookup("528814-26-8").substance.smiles
    clay = library.lookup("1318-93-0")
    assert not clay.substance.smiles and clay.reported_form.kind == "solid"


@pytest.mark.parametrize("name,cas,formula", [
    ("MNBO", "2072108-68-8", "C20H18N2O2"),
    ("BTMO", "920366-91-2", "C12H12N2O2S2"),
    ("BHMPO", "1809288-95-6", "C18H20N2O4"),
    ("BPMPO", "1809289-04-0", "C28H24N2O2"),
    ("NFO", "428840-15-7", "C17H14N2O3"),
    ("PPBO", "1909333-78-3", "C21H18N2O2"),
])
def test_copper_oxalamides_keep_both_substituents(
    library: ReagentLibrary, name: str, cas: str, formula: str,
) -> None:
    report = library.lookup(name, scope=ROCHE_SCOPE)
    assert report.substance.cas == cas and report.substance.possible_roles == ("ligand",)
    assert CalcMolFormula(Chem.MolFromSmiles(report.substance.smiles)) == formula
    assert library.lookup(name, cas="1909333-82-9").status == "conflict"


def test_distinct_ipent_auxiliaries_and_chain_lengths(library: ReagentLibrary) -> None:
    chloro = library.lookup("Pd-PEPPSI-IPent Cl 3-chloropyridine")
    methyl = library.lookup("Pd-PEPPSI-IPent Cl 2-methylpyridine")
    hept = library.lookup("Pd-PEPPSI-IHept Cl 3-chloropyridine")
    ipent = library.lookup("Pd-PEPPSI-IPent")
    ids = {x.substance.substance_id for x in (chloro, methyl, hept, ipent)}
    assert len(ids) == 4 and not chloro.substance.cas
    assert chloro.bound_forms[0].ligand_id == methyl.bound_forms[0].ligand_id
    assert chloro.bound_forms[0].ligand_id != hept.bound_forms[0].ligand_id
    assert library.lookup(chloro.query, smiles=ipent.substance.smiles).status == "conflict"
    assert library.lookup(chloro.query, smiles=hept.substance.smiles).status == "conflict"


def test_gphos_tes_has_its_complete_ester_and_oxygenated_donor(library: ReagentLibrary) -> None:
    report = library.lookup("GPhos Pd G6 TES")
    donor = library.lookup("GPhos")
    fragments = Chem.GetMolFrags(Chem.MolFromSmiles(report.substance.smiles), asMols=True)
    assert sorted(CalcMolFormula(x) for x in fragments) == ["C12H17BrO2PdSi", "C35H53O2P"]
    assert Chem.MolToSmiles(Chem.MolFromSmiles(donor.substance.smiles)) in {
        Chem.MolToSmiles(x) for x in fragments
    }
    assert not library.lookup("GPhos Pd G6 Br", scope=ROCHE_SCOPE).substance
