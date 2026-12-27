"""Commercial ligand identities and exact graph regressions."""

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from condition_registry import get_registry
from reagent_poc.library import ReagentLibrary


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize(
    ("name", "cas", "formula", "key"),
    [
        ("APhos", "932710-63-9", "C16H28NP", "IQTHEAQKKVAXGV-UHFFFAOYSA-N"),
        ("AlPhos", "1805783-60-1", "C52H67F4OP", "ALWIRDZSIXWCBO-UHFFFAOYSA-N"),
        ("BippyPhos", "894086-00-1", "C32H35N4P", "PTXJGGGNGMPMBG-UHFFFAOYSA-N"),
        ("MorDalPhos", "1237588-12-3", "C30H42NOP", "CCBRRSUORFMQCZ-UHFFFAOYSA-N"),
        ("AdBrettPhos", "1160861-59-5", "C43H61O2P", "NMGHOZQCYNKWBG-UHFFFAOYSA-N"),
        ("GPhos", "2489243-29-8", "C35H53O2P", "JKLUIDIKASJZCK-UHFFFAOYSA-N"),
        ("JackiePhos", "1160861-60-8", "C39H37F12O2P", "KYTUFIMHJNRPLC-UHFFFAOYSA-N"),
        ("TrixiePhos", "255836-67-0", "C28H31P", "QGBQGMHXBSLYLZ-UHFFFAOYSA-N"),
        ("TIBP", "331465-71-5", "C18H39N4P", "WFHPXSHLCFHEIA-UHFFFAOYSA-N"),
        ("cBridP", "742103-27-1", "C24H33P", "QMLPJDVGNRHGJQ-UHFFFAOYSA-N"),
        ("meCgPhos", "97739-46-3", "C16H21O3P", "AVVSJWUWBATQBX-UHFFFAOYSA-N"),
    ],
)
def test_registry_ligand_graph_matches_catalog_identity(
    library: ReagentLibrary, name: str, cas: str, formula: str, key: str
) -> None:
    report = library.lookup(name)
    assert report.status == "resolved"
    ligand = report.substance
    assert ligand.substance_id == "cas:" + cas and ligand.sources
    assert "ligand" in ligand.possible_roles
    mol = Chem.MolFromSmiles(ligand.smiles)
    assert len(Chem.GetMolFrags(mol)) == 1
    assert Chem.GetFormalCharge(mol) == 0
    assert rdMolDescriptors.CalcMolFormula(mol) == formula
    assert Chem.MolToInchiKey(mol) == key

    alternate = Chem.MolToSmiles(mol, kekuleSmiles=True, canonical=False)
    resolved = get_registry().resolve_identifier(alternate, identifier_type="smiles")
    assert resolved.substance.substance_id == ligand.substance_id
    combined = library.lookup(name, cas=cas, smiles=alternate)
    assert combined.status == "resolved" and combined.substance == ligand


def test_free_amphos_alias_requires_the_correct_graph(library: ReagentLibrary) -> None:
    graph = "CN(C)C1=CC=C(C=C1)P(C(C)(C)C)C(C)(C)C"
    ligand = library.lookup("AmPhos", smiles=graph)
    assert ligand.substance == library.lookup("APhos").substance
    assert ligand.substance.cas == "932710-63-9"
    for other in ("AlPhos", "AmPhos Pd(crotyl)Cl"):
        mismatch = library.lookup(other, smiles=graph)
        assert mismatch.status == "conflict" and mismatch.substance is None


def test_planar_stereochemistry_is_not_inferred_from_ferrocene_fragments(
    library: ReagentLibrary,
) -> None:
    ligand = library.lookup("Josiphos SL-J009-1", cas="158923-11-6")
    assert ligand.status == "resolved"
    assert ligand.substance.sources and not ligand.substance.smiles
