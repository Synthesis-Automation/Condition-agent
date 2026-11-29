"""Supplied atom maps can disagree with a complete independently conserved skeleton."""

from dataclasses import asdict

import pytest

from reactive_taxonomy import featurize_reaction
from reactive_taxonomy.chemistry.mapping_agreement import assess_mapping_agreement
from reactive_taxonomy.fragment_search import project_fragment_evidence
from reactive_taxonomy.observation_serialization import restore_reaction_observation


ALCOHOL = "[CH3:1][CH2:2][OH:3]"
OXIDATION = f"{ALCOHOL}>>[CH3:1][CH:2]=[O:3]"
SWAP = "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]"


def test_inequivalent_carbon_swap_keeps_disagreeing_candidates_for_review():
    observed = featurize_reaction(SWAP)
    agreement = observed.observation.mapping_agreement
    assert agreement.status == "conflicting"
    assert agreement.reason == "supplied_assignment_changes_conserved_skeleton"
    assert observed.evidence_quality == "conflicting_edit_evidence"
    assert "SUPPLIED_MAP_CENTER_CONFLICT" in observed.warnings
    assert observed.reaction_core is None and observed.reaction_signature is None
    assert observed.partial_product_transformation is None and not observed.observation.edits
    supplied, independent = observed.observation.evidence_candidates
    assert supplied.provider == "supplied_atom_mapping"
    assert independent.provider == agreement.method
    assert len(supplied.edits) > len(independent.edits) > 0
    assert restore_reaction_observation(asdict(observed.observation)) == observed.observation

    # A historical positive projection cannot restore the disputed fragment center.
    legacy = {"input_reaction_smiles": SWAP, "evidence_quality": "validated_atom_mapping", "valid": True}
    product, = project_fragment_evidence(SWAP, legacy)
    assert product["evidence_status"] == "unresolved" and not product["changes"]
    assert "SUPPLIED_MAP_CENTER_CONFLICT" in product["warnings"]


@pytest.mark.parametrize("reaction", [
    OXIDATION,
    "[OH:66][CH2:8][CH3:29]>>[O:66]=[CH:8][CH3:29]",
    "[CH3:1][CH:2]([OH:3])[CH3:4]>>[CH3:4][C:2](=[O:3])[CH3:1]",
])
def test_corroborates_physical_assignment_through_reordering_and_symmetry(reaction):
    result = featurize_reaction(reaction)
    assert result.observation.mapping_agreement.status == "corroborated"
    assert result.evidence_quality == "validated_atom_mapping" and result.reaction_signature


@pytest.mark.parametrize(("reaction", "reason"), [
    ("[CH2:1]=[CH:2][CH2:3][CH3:4]>>[CH3:1][CH2:2][CH:3]=[CH2:4]", "distinct_map_free_assignments"),
    ("[CH2:1]=[CH:2][CH2:3][OH:4]>>[CH3:3][CH:2]=[CH:1][OH:4]", "supplied_bond_edits_at_least_as_parsimonious"),
    ("[CH3:1][Br:2].[NH3:3]>>[CH3:1][NH2:3]", "requires_one_complete_conserved_scaffold"),
    ("[CH3:1]CO>>[CH3:1]C=O", "partial_atom_mapping"),
])
def test_inconclusive_agreement_records_reason_without_asserting_conflict(reaction, reason):
    result = assess_mapping_agreement(reaction)
    assert result.status == "inconclusive" and result.reason == reason


def test_unchanged_isotope_identity_and_map_uniqueness_are_required():
    isotope = assess_mapping_agreement("[13CH3:1][OH:2]>>[CH2:1]=[O:2]")
    duplicate = assess_mapping_agreement("[CH3:1][OH:1]>>[CH2:1]=[O:2]")
    assert (isotope.status, isotope.reason) == ("conflicting", "mapped_nucleus_differs")
    assert (duplicate.status, duplicate.reason) == ("conflicting", "duplicate_atom_maps")
    assert assess_mapping_agreement("CCO>>CC=O") is None
