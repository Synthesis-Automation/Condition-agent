"""A broad ester substitution operator needs evidence for an alkane C–H donor."""

import pytest

from core_retrosynthesis.external_proposal_assessment import (
    ExternalRetrosynthesisProposal,
    assess_external_retrosynthesis_proposal,
)
from core_retrosynthesis.generic_library import build_generic_library
from core_retrosynthesis.generic_search import disconnect_generic_target_detailed
from core_retrosynthesis.forward_assessment import build_forward_library_from_generic
from reactive_taxonomy.chemistry.acyl_donors import alkane_acyl_donors


PHENYL = "[c:4]1[cH:5][cH:6][cH:10][cH:11][cH:12]1"
ESTER = "CCO[C:2](=[O:3])" + PHENYL
KETONE = "[CH3:1][C:2](=[O:3])" + PHENYL
METHANE = f"{ESTER}.[CH4:1]>>{KETONE}"
NITRILE = f"{ESTER}.[CH3:1][C:13]#[N:14]>>[N:14]#[C:13][CH2:1][C:2](=[O:3]){PHENYL}"


@pytest.mark.parametrize("with_matching_source", [False, True])
def test_search_and_step_assessment_require_a_matching_donor_witness(with_matching_source):
    # The optional methane witness exercises the evidence path on synthetic data.
    sources = [("nitrile", NITRILE)]
    if with_matching_source:
        sources.append(("matching", METHANE))
    library = build_generic_library([
        {"reaction_id": key, "reference_id": key, "reaction_smiles": smiles} for key, smiles in sources
    ], levels=("L0",), admission_mode="data_driven")
    candidates, diagnostics = disconnect_generic_target_detailed("CC(=O)c1ccccc1", library)
    assert diagnostics.unsupported_acyl_donor_count == int(not with_matching_source)
    assert [c.precedent_reaction_ids for c in candidates] == ([("matching",)] if with_matching_source else [])

    proposal = ExternalRetrosynthesisProposal(
        target_smiles="CC(=O)c1ccccc1", precursor_smiles="CCOC(=O)c1ccccc1.C",
        mapped_reaction_smiles=METHANE.replace("CCO[", "[CH3:90][CH2:91][O:92]["),
    )
    assessment = assess_external_retrosynthesis_proposal(proposal, library)
    gates = {g.gate_id: g for g in assessment.gates}
    assert gates["operator_support"].status == "pass"
    if with_matching_source:
        assert assessment.admission_eligible
        assert [p.reaction_id for p in assessment.precedent_matches] == ["matching"]
        assert gates["reaction_compatibility"].status == "pass"
    else:
        assert not assessment.admission_eligible
        assert gates["precedent_support"].status == "unresolved"
        assert gates["reaction_compatibility"].status == "warn"
        assert "ACYL_DONOR_PRECEDENT_REQUIRED" in gates["reaction_compatibility"].warnings
        forward = assess_external_retrosynthesis_proposal(
            proposal, library, forward_library=build_forward_library_from_generic(library),
        )
        assert forward.strongest_evidence_tier == "forward_reproduced"
        assert not forward.admission_eligible


@pytest.mark.parametrize("reaction", [
    NITRILE,
    f"{ESTER}.[Li][CH3:1]>>{KETONE}",
    f"{ESTER}.[CH3-:1].[Li+]>>{KETONE}",
    f"{ESTER}.[CH4:99].[Li][CH3:1]>>{KETONE}",  # Methane is a spectator.
    METHANE.replace("CCO[", "Cl["),  # Different acyl donor.
    METHANE.replace("[CH4:1]", "[CH3:1]"),  # Radical donor.
    METHANE.replace("[CH4:1]", "[CH4:19]"),  # No correspondence to the ketone methyl.
])
def test_risk_is_specific_to_an_alkane_supplying_the_acylating_carbon(reaction):
    assert not alkane_acyl_donors(reaction)


def test_donor_descriptor_is_invariant_to_map_numbers_and_component_order():
    donor = alkane_acyl_donors(METHANE)
    assert donor == frozenset({"[CH4:1]"})
    assert alkane_acyl_donors(f"[CH4:1].{ESTER}>>{KETONE}".replace(":1]", ":17]")) == donor
