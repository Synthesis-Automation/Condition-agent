"""Check complete metal complexes, counterions, ligand stereochemistry and material forms."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from reagent_poc.audit import ligand_observation
from reagent_poc.library import ReagentLibrary


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize("name,cas,formula,alternate,wrong", [
    ("NiBr2", "13462-88-9", "Br2Ni", "Br[Ni]Br", "[Ni+2].[Br-]"),
    ("NiI2", "13462-90-3", "I2Ni", "[Ni+2].[I-].[I-]", "[Ni+2].[I-]"),
    ("CuOAc", "598-54-9", "C2H3CuO2", "CC(=O)O[Cu]", "CC(=O)[O-].[Cu+2]"),
    ("Cu(acac)2", "13395-16-9", "C10H14CuO4",
     "CC1=CC(C)=O->[Cu]2(<-O=C(C)C=C(C)O2)O1",
     "[CH2-]C(=O)CC(C)=O.[CH2-]C(=O)CC(C)=O.[Cu+2]"),
    ("NiCl2(dme)", "29046-78-4", "C4H10Cl2NiO2",
     "CO1->[Ni](Cl)(Cl)<-O(C)CC1", "Cl[Ni]Cl"),
    ("[Cu(MeCN)4]OTf", "58452-28-1", "C9H12CuF3N4O3S",
     "CC#N->[Cu+](<-N#CC)(<-N#CC)<-N#CC.O=S(=O)([O-])C(F)(F)F",
     "CC#N->[Cu+](<-N#CC)(<-N#CC)<-N#CC.F[B-](F)(F)F"),
    ("iPrMgCl", "1068-55-9", "C3H7ClMg", "CC(C)[Mg]Cl", "CC(C)[Mg]Cl.[Li+].[Cl-]"),
])
def test_two_drawings_do_not_license_a_different_composition(
    library: ReagentLibrary, name: str, cas: str, formula: str, alternate: str, wrong: str,
) -> None:
    report = library.lookup(name, cas=cas, smiles=alternate)
    assert report.status == "resolved" and report.substance.cas == cas
    assert report.substance.sources
    for drawing in (alternate, report.substance.smiles):
        mol = Chem.MolFromSmiles(drawing)
        assert Chem.GetFormalCharge(mol) == 0 and CalcMolFormula(mol) == formula
    conflict = library.lookup(name, cas=cas, smiles=wrong)
    assert not conflict.substance and conflict.status == "conflict"


@pytest.mark.parametrize("ligand,cas,formula", [
    ("RuPhos", "1445085-77-7", "C43H56NO5PPdS"),
    ("SPhos", "1445085-82-4", "C39H48NO5PPdS"),
    ("P(tBu)3", "1445086-17-8", "C25H40NO3PPdS"),
    ("PCy3", "1445086-12-3", "C31H46NO3PPdS"),
    ("DavePhos", "1445085-87-9", "C39H49N2O3PPdS"),
])
def test_palladacycle_contains_the_named_donor_once(
    library: ReagentLibrary, ligand: str, cas: str, formula: str,
) -> None:
    catalyst = library.lookup(ligand + " Pd G3")
    free = library.lookup(ligand)
    assert free.status == catalyst.status == "resolved" and catalyst.substance.cas == cas
    bound = ligand_observation(catalyst, free)
    assert bound.status == "bound" and bound.bound_ligand_id == free.substance.substance_id
    assert "BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION" in catalyst.warnings
    graph = Chem.MolFromSmiles(catalyst.substance.smiles)
    assert CalcMolFormula(graph) == formula and Chem.GetFormalCharge(graph) == 0
    components = Chem.GetMolFrags(graph, asMols=True)
    donor = Chem.MolFromSmiles(free.substance.smiles)
    assert sum(Chem.MolToSmiles(m) == Chem.MolToSmiles(donor) for m in components) == 1
    assert library.lookup(ligand, smiles=catalyst.substance.smiles).status == "conflict"


def test_gold_solution_loading_is_not_an_identity_or_a_solute_molarity(
    library: ReagentLibrary,
) -> None:
    solution = library.lookup("Hydrogentetrachloroaurate(III),solution,Au40-w/w")
    acid = library.lookup("HAuCl4")
    salt = library.lookup("AuCl3")
    assert solution.status == "review" and not solution.substance
    assert solution.reported_form.concentration == "40% w/w Au"
    assert [c.substance_id for c in solution.reported_form.components] == [
        "cas:16903-35-8", "cas:7732-18-5",
    ]
    assert not acid.reported_form and not salt.reported_form
    assert acid.substance.cas == "16903-35-8" and salt.substance.cas == "13453-07-1"
    assert library.lookup("HAuCl4", smiles=salt.substance.smiles).status == "conflict"
    assert library.lookup("AuCl3", smiles=acid.substance.smiles).status == "conflict"


def test_hydration_number_and_solution_concentration_can_remain_open(
    library: ReagentLibrary,
) -> None:
    for cas in ("14898-67-0", "123333-88-0"):
        hydrated = library.lookup(cas)
        assert hydrated.reported_form.kind == "hydrate" and not hydrated.substance.smiles
        assert hydrated.reported_form.components[1].substance_id == "cas:7732-18-5"
    solution = library.lookup("Sodium bis(trimethylsilyl)amide solution", cas="1070-89-9")
    assert solution.status == "review" and not solution.substance
    assert not solution.reported_form.concentration
    assert not solution.reported_form.components[1].substance_id
    assert solution.reported_form.component_claims[0].value == "1070-89-9"


@pytest.mark.parametrize("name,formula,role", [
    ("IPrCuCl", "C27H36ClCuN2", "metal_catalyst"),
    ("IPrAgCl", "C27H36AgClN2", "ligand_precursor"),
    ("IPr·HBF4", "C27H37BF4N2", "ligand_precursor"),
    ("IPr", "C27H36N2", "ligand"),
    ("IMesCuCl", "C21H24ClCuN2", "metal_catalyst"),
    ("[BMIM][BF4]", "C8H15BF4N2", "solvent"),
])
def test_free_donor_precursor_and_complex(
    library: ReagentLibrary, name: str, formula: str, role: str,
) -> None:
    item = library.lookup(name).substance
    assert item.possible_roles == (role,)
    assert CalcMolFormula(Chem.MolFromSmiles(item.smiles)) == formula
    if name != "IPr":
        assert library.lookup("IPr", smiles=item.smiles).status == "conflict"


def test_missing_phosphorus_stereochemistry_and_extra_carbene_proton_conflict(
    library: ReagentLibrary,
) -> None:
    dipamp = library.lookup("(R,R)-DIPAMP").substance
    mol = Chem.MolFromSmiles(dipamp.smiles)
    stereo = Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)
    assert [cip for _, cip in stereo] == ["R", "R"]
    assert library.lookup(
        cas=dipamp.cas, smiles=Chem.MolToSmiles(mol, isomericSmiles=False)
    ).status == "conflict"
    wrong = "CC(C)c1cccc(C(C)C)c1N1C=CN(c2c(C(C)C)cccc2C(C)C)C1[Cu]Cl"
    assert library.lookup("IPrCuCl", smiles=wrong).status == "conflict"


def test_ligand_position_and_charge_cannot_be_ignored(library: ReagentLibrary) -> None:
    a = library.lookup("4,4'-Dicyano-2,2'-bipyridine").substance
    b = library.lookup("2,2'-Bipyridine-5,5'-dicarbonitrile").substance
    assert a.cas == "67491-43-4" and b.cas == "1802-29-5"
    assert library.lookup(cas=a.cas, smiles=b.smiles).status == "conflict"
    chloride = library.lookup("139143-09-2").substance
    assert chloride.possible_roles == ("ligand_precursor",)
    assert library.lookup(cas=chloride.cas, smiles="CC(C)n1cc[n+](C(C)C)c1").status == "conflict"
