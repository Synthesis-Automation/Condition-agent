"""Local stereochemical consistency checks independent of reaction catalogs."""

import pytest
from rdkit import Chem

from reactive_taxonomy.chemistry import stereo_retention
from reactive_taxonomy.chemistry.stereo_retention import (
    StereoRetentionWarning,
    alkene_retention_warnings,
    retention_warnings,
)


def _mols(side: str) -> tuple[Chem.Mol, ...]:
    mol = Chem.MolFromSmiles(side)
    assert mol is not None
    return Chem.GetMolFrags(mol, asMols=True)


def _check(left: str, right: str) -> tuple[StereoRetentionWarning, ...]:
    return retention_warnings(_mols(left), _mols(right))


def test_reordered_smiles_use_relative_ligand_order() -> None:
    reactant = "C[C@H](F)Cl"
    assert not _check(reactant, "Cl[C@@H](F)C")
    hit, = _check(reactant, "Cl[C@H](F)C")
    assert hit.reactant == hit.product == (0, 1)
    assert hit.basis == "inferred_conserved_neighbors"


def test_priority_change_does_not_decide_inversion() -> None:
    # Br replacement at a different carbon reverses two CIP priorities.
    assert not _check("CC[C@H](CCl)CBr.O", "CC[C@H](CCl)CO")
    for i, inputs in enumerate(("CC[C@H](CCl)CBr.O", "O.CC[C@H](CCl)CBr")):
        hit, = _check(inputs, "CC[C@@H](CCl)CO")
        assert hit.reactant == (i, 2)
        assert hit.product == (0, 2)


def test_epoxide_opening_only_challenges_retained_oxygen() -> None:
    # A tethered alcohol displaces one epoxide bond. The methyl-bearing
    # center retains the original oxygen and all three carbon ligands.
    start = "C[C@]1(CC)O[C@@H]1CCCO"
    assert not _check(start, "C[C@](CC)(O)[C@H]1CCCO1")
    hit, = _check(start, "C[C@@](CC)(O)[C@H]1CCCO1")
    assert hit.reactant == hit.product == (0, 1)


def test_remote_symmetry_and_truncated_embeddings(monkeypatch: pytest.MonkeyPatch) -> None:
    before = "C[C@H](O)c1ccccc1"
    after = "C[C@@H](O)c1ccccc1"
    # Both phenyl embeddings agree on the ipso carbon and the stereocenter.
    hit, = _check(before, after)
    assert hit.reactant == hit.product == (0, 1)
    monkeypatch.setattr(stereo_retention, "_MAX_EMBEDDINGS", 1)
    assert not _check(before, after)


@pytest.mark.parametrize(("before", "after"), [
    ("C[C@H](Br)CC.O", "C[C@@H](O)CC"),          # reacting carbon
    ("C[C@H](Cl)CC.Cl", "C[C@@H](Cl)CC"),       # indistinguishable Cl source
    ("C[C@H](F)Cl.C[C@H](F)Cl", "C[C@@H](F)Cl"),  # competing origins
    ("[13CH3][C@H](F)Cl", "C[C@@H](F)Cl"),      # isotope mismatch
    ("C[C@H](F)Cl", "CC(F)Cl"),                 # no product assignment
    ("CC(F)Cl", "C[C@@H](F)Cl"),                # no reactant assignment
    ("C[C@H](O)Br |&1:1|", "C[C@@H](O)Br"),     # enhanced stereo
    ("C[C@H](F)Cl", "C[C@@H](F)Cl.O"),          # multi-product inference
])
def test_substitution_or_uncertain_frame_is_silent(before: str, after: str) -> None:
    assert not _check(before, after)


def test_complete_and_partial_maps_and_coordinate_reordering() -> None:
    before = _mols("[CH3:1][C@H:2]([F:3])[CH2:4][Br:5]")
    after = _mols("[Br:5][CH2:4][C@H:2]([F:3])[CH3:1]")
    mapping = {(0, i): (0, j) for i, j in enumerate((4, 2, 3, 1, 0))}
    hit, = retention_warnings(before, after, correspondence=mapping)
    assert hit.basis == "validated_atom_mapping"
    assert hit.reactant == (0, 1)
    assert hit.product == (0, 2)
    assert not retention_warnings(before, after)  # maps require caller validation
    assert not retention_warnings(before, after, correspondence={(0, 1): (0, 2)})
    duplicate = {**mapping, (0, 4): (0, 1)}
    assert not retention_warnings(before, after, correspondence=duplicate)


def test_mapping_identifies_exchange_of_same_element() -> None:
    before = _mols("[CH3:1][C@H:2]([Cl:3])[CH2:4][CH3:5].[Cl-:6]")
    after = _mols("[CH3:1][C@@H:2]([Cl:6])[CH2:4][CH3:5]")
    mapping = {(0, i): (0, i) for i in (0, 1, 3, 4)}
    mapping[(1, 0)] = (0, 2)
    assert not retention_warnings(before, after, correspondence=mapping)


def test_atom_maps_cannot_create_a_chiral_carbon() -> None:
    before = _mols("[CH3:1][C@H:2]([F:3])[CH3:4]")
    after = _mols("[CH3:1][C@@H:2]([F:3])[CH3:4]")
    mapping = {(0, i): (0, i) for i in range(4)}
    assert not retention_warnings(before, after, correspondence=mapping)


@pytest.mark.parametrize(("before", "after", "centers"), [
    ("CC[C@H](N=[N+]=[N-])C", "CC[C@H](N)C", (2, 2)),
    ("O=C(OC)C[C@H](F)C", "O=C(O)C[C@H](F)C", (5, 4)),
])
def test_terminal_loss_preserves_intact_frame(
    before: str, after: str, centers: tuple[int, int],
) -> None:
    assert not _check(before, after)
    hit, = _check(before, after.replace("@", "@@"))
    assert (hit.reactant[1], hit.product[1]) == centers
    assert f"reactant atom {centers[0]}" in hit.message
    assert f"product atom {centers[1]}" in hit.message


def test_terminal_loss_does_not_assert_exchanged_or_ambiguous_neighbors() -> None:
    assert not _check("C[C@](F)(Cl)Br", "C[C@@H](F)Cl")
    assert not _check("C[C@H](F)CC[C@@H](F)C", "C[C@@H](F)CC")
    assert not _check("[13CH3][C@H](F)CCCl", "C[C@@H](F)CC")


def _alkene(left: str, right: str) -> tuple[StereoRetentionWarning, ...]:
    return alkene_retention_warnings(_mols(left), _mols(right))


def test_alkene_reversing_writing_order_and_reordering_ligands() -> None:
    assert not _alkene("F/C=C/CCC", "CCC/C=C/F")
    assert not _alkene("Br/C(Cl)=C(/F)I", r"Cl/C(Br)=C(\F)I")
    hit, = _alkene("Br/C(Cl)=C(/F)I", "Cl/C(Br)=C(/F)I")
    assert hit.basis == "inferred_conserved_neighbors"
    assert hit.reactant == hit.product == (0, 1)
    assert "reactant C=C atoms 1–3" in hit.message and "product atoms 1–3" in hit.message


def test_alkene_orientation_uses_stereo_atoms_even_if_priority_changes() -> None:
    # Replacing a distant Br with OH switches the higher priority side chain.
    before = "ClC/C(CBr)=C/F.O"
    assert not _alkene(before, "ClC/C(CO)=C/F")
    hit, = _alkene(before, r"ClC/C(CO)=C\F")
    assert hit.reactant == hit.product == (0, 2)


def test_symmetric_endpoints_agree_on_same_reversed_bond() -> None:
    assert not _alkene("C/C=C/C", "C/C=C/C")
    hit, = _alkene("C/C=C/C", r"C/C=C\C")
    assert "1–2" in hit.message


def test_terminal_loss_preserves_distal_alkene_frame() -> None:
    assert not _alkene("F/C=C/CCBr", "F/C=C/CC")
    hit, = _alkene("F/C=C/CCBr", r"F/C=C\CC")
    assert hit.reactant == hit.product == (0, 1)


@pytest.mark.parametrize(("before", "after"), [
    ("C/C=C/Cl", "CC=CCl"),              # unassigned product
    ("CC=CCl", "C/C=C/Cl"),              # unassigned reactant
    ("C/C=C/Cl", "CCCCl"),               # reduction
    ("C/C=C/Cl.Br", r"C/C=C\Br"),         # different ligand
    ("C/C=C/Cl.Cl", r"C/C=C\Cl"),         # ambiguous same-element replacement
    ("C/C=C/Cl.C/C=C/Cl", r"C/C=C\Cl"),   # incomplete provenance
    ("C/C=N/O", r"C/C=N\O"),              # imine
    ("C/C=C/Cl", r"C/C=C\Cl.O"),          # more than one product
])
def test_alkene_unsupported_frames_are_silent(before: str, after: str) -> None:
    assert not _alkene(before, after)


def test_alkene_explicit_reordered_mapping_and_same_element_substitution() -> None:
    before = _mols("[CH3:1]/[CH:2]=[CH:3]/[Cl:4].[Cl-:5]")
    after = _mols(r"[Cl:4]/[CH:3]=[CH:2]\[CH3:1]")
    mapping = {(0, i): (0, 3 - i) for i in range(4)}
    hit, = alkene_retention_warnings(before, after, correspondence=mapping)
    assert hit.basis == "validated_atom_mapping"
    assert hit.reactant == (0, 2) and hit.product == (0, 1)
    assert not alkene_retention_warnings(before, after)
    mapping.pop((0, 3))
    assert not alkene_retention_warnings(before, after, correspondence=mapping)
    after = _mols(r"[Cl:5]/[CH:3]=[CH:2]\[CH3:1]")
    mapping[(1, 0)] = (0, 0)
    assert not alkene_retention_warnings(before, after, correspondence=mapping)
