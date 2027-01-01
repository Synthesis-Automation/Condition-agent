"""High-use graph collisions, study-specific labels, and repeated source claims."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from condition_registry import IdentityResolver, make_name_decision
from reagent_poc.library import ROCHE_SCOPE, ReagentLibrary


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize(
    ("graph", "cas", "excluded"),
    [
        ("Cl", "7647-01-0", "1150112-46-1"),
        ("C1COCCO1", "123-91-1", "17647-74-4"),
        ("CC(=O)O", "64-19-7", "116-09-6"),
        ("CCOCC", "60-29-7", "2679-89-2"),
        ("C1COCCN1", "110-91-8", "138048-80-3"),
        ("Cl[Sn]Cl", "7772-99-8", "10025-69-1"),
        ("O=C([O-])[O-].[Cs+].[Cs+]", "534-17-8", "29703-01-3"),
        ("CNCCNC", "110-70-3", "5752-40-9"),
        ("CN(C)C", "75-50-3", "593-81-7"),
        ("[HH]", "1333-74-0", "13587-16-1"),
        ("C=O", "50-00-0", "30525-89-4"),
    ],
)
def test_graph_and_wrong_cas_conflict(
    library: ReagentLibrary, graph: str, cas: str, excluded: str
) -> None:
    result = library.lookup(smiles=graph)
    assert result.status == "resolved"
    assert result.substance.cas == cas and result.substance.sources
    conflict = library.lookup(smiles=graph, cas=excluded)
    assert conflict.status == "conflict" and conflict.substance is None


@pytest.mark.parametrize(
    ("label", "cas"),
    [
        ("NMI", "616-47-7"),
        ("QPhos", "312959-24-3"),
        ("IPr", "244187-81-3"),
        ("CH2Cl2", "75-09-2"),
        ("SOCl2", "7719-09-7"),
    ],
)
def test_corrected_alias_has_specific_evidence(
    library: ReagentLibrary, label: str, cas: str
) -> None:
    report = library.lookup(label)
    assert report.substance.cas == cas and report.substance.sources
    assert report.identity.substance_id == library.lookup(cas).identity.substance_id


def test_source_definitions_require_exact_scope_and_preserve_contradictions(
    library: ReagentLibrary,
) -> None:
    assert library.lookup("HOPO").status == "unresolved"
    assert library.lookup("hopo", scope=ROCHE_SCOPE).substance is None
    local = library.lookup("HOPO", scope=ROCHE_SCOPE)
    assert local.substance.cas == "13161-30-3"
    assert not local.identity.decisions
    claim = local.identity.claims[-1]
    assert claim.kind == "source_name" and claim.matched_as == ROCHE_SCOPE
    assert library.lookup("HOPO", scope=ROCHE_SCOPE, smiles="CCO").status == "conflict"
    veto = make_name_decision(
        scope=ROCHE_SCOPE,
        label="HOPO",
        verdict="reject",
        substance_id=local.identity.substance_id,
        reviewer="fixture",
        reviewed_on="2026-01-01",
        evidence="conflicting notebook",
    )
    rejected = ReagentLibrary(decisions=(veto,)).lookup("HOPO", scope=ROCHE_SCOPE)
    assert not rejected.substance and "REJECTED_MATCH" in rejected.identity.warnings
    with pytest.raises(ValueError, match="Unknown registry ID"):
        IdentityResolver(source_names={("fixture", "X"): "missing"})
    with pytest.raises(ValueError, match="scope"):
        IdentityResolver(source_names={("", "X"): "cas:64-17-5"})


def test_dichlorinated_donor_is_neither_salt_nor_precatalyst(
    library: ReagentLibrary,
) -> None:
    assert library.lookup("IPENT Cl").substance is None
    donor = library.lookup("IPENT Cl", scope=ROCHE_SCOPE)
    assert donor.substance.substance_id == "material:ipent-cl"
    assert not donor.substance.cas
    mol = Chem.MolFromSmiles(donor.substance.smiles)
    assert CalcMolFormula(mol) == "C35H50Cl2N2"
    assert len(Chem.GetMolFrags(mol)) == 1
    assert all(a.GetDegree() == 1 for a in mol.GetAtoms() if a.GetSymbol() == "Cl")
    assert (
        library.lookup("IPENT Cl", scope=ROCHE_SCOPE, cas="1157867-61-2").status
        == "conflict"
    )
    precursor = library.lookup("Pd-PEPPSI-IPent Cl o-picoline")
    assert precursor.identity.substance_id != donor.identity.substance_id
    assert precursor.bound_forms[0].ligand_id == donor.identity.substance_id
    assert not library.lookup("AlphosPd)2cod").substance
    local = library.lookup("AlphosPd)2cod", scope=ROCHE_SCOPE)
    assert local.bound_forms[0].ligand_id == "cas:1805783-60-1"
    assert library.lookup("BINAP", scope=ROCHE_SCOPE).status == "ambiguous"


def test_whole_salt_and_formulation_remain_distinct(library: ReagentLibrary) -> None:
    for graph in ("[Na+]", "[Cl-]", "CC(=O)O[BH-](OC(C)=O)OC(C)=O"):
        fragment = library.lookup(smiles=graph)
        assert (
            not fragment.substance
            and "CHARGED_FRAGMENT_CHECK_WHOLE_FORM" in fragment.warnings
        )
    assert (
        library.lookup(smiles="CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]").substance.cas
        == "56553-60-7"
    )
    assert (
        library.lookup(smiles="O=S(Cl)Cl").identity.substance_id == "registry-row:27309"
    )
    assert library.lookup("registry-row:27245").substance.smiles is None
    assert library.lookup("paraformaldehyde", smiles="C=O").status == "conflict"
