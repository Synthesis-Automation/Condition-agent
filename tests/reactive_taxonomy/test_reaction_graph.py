"""Input-coordinate, correspondence and ambiguity contracts for reaction graphs."""

from dataclasses import FrozenInstanceError, replace
import json

import pytest
from rdkit import Chem

from reactive_taxonomy import reaction_graph
from reactive_taxonomy.reaction_graph import (
    ReactionGraph,
    build_reaction_graph,
    reaction_graph_from_analysis,
)
from reactive_taxonomy.step_precedent_context import context_from_reaction_analysis


D03 = "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
MAPPED = (
    "[CH3:1][C@H:2]([Cl:3])[CH2:4][CH3:5].[OH:6]>>"
    "[CH3:1][C@@H:2]([OH:6])[CH2:4][CH3:5]"
)
DOUBLE_AMINATION = "Brc1ccc(Br)cc1.CC(N)=O>>CC(=O)Nc1ccc(NC(C)=O)cc1"


def test_reuse_verified_edit_evidence_without_reanalysis(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = []
    featurize = reaction_graph.featurize_reaction

    def observe(smiles: str):
        calls.append(featurize(smiles))
        return calls[-1]

    monkeypatch.setattr(reaction_graph, "featurize_reaction", observe)
    graph = build_reaction_graph(D03)
    analysis, = calls
    context = context_from_reaction_analysis(analysis)
    assert graph == reaction_graph_from_analysis(replace(analysis, interpretation=None))
    assert graph.status == "resolved"
    assert graph.definition_version == context.definition_version
    assert sorted(p.anchor for p in graph.partners) == [p.edit_anchor for p in context.partners]
    assert [p.atom_indices for p in graph.partners] == [(8,), (0,)]
    assert [p.smiles for p in graph.partners] == D03.split(">>")[0].split(".")
    assert "INFERRED_GLOBAL_ATOM_CORRESPONDENCE" in graph.warnings
    formed, = (e for e in graph.edits if e.edit_type == "formed")
    assert formed.evidence == analysis.observation.evidence_quality
    assert formed.confidence == analysis.observation.evidence_confidence
    product = graph.products[0].mol()
    a, b = formed.product_atom_1, formed.product_atom_2
    assert {a.atom_index, b.atom_index} == {8, 9}
    assert product.GetBondBetweenAtoms(a.atom_index, b.atom_index) is not None
    for before, after in ((formed.atom_1, a), (formed.atom_2, b)):
        assert before.element == after.element
        assert before.side == "reactant" and after.side == "product"
        assert before.atom_map_number is after.atom_map_number is None
        assert before.atom_index in graph.partners[before.component_index].atom_indices
    broken, = (e for e in graph.edits if e.edit_type == "broken")
    assert broken.atom_2.element == "Br" and broken.product_atom_2 is None
    assert ReactionGraph.from_dict(json.loads(json.dumps(graph.to_dict()))) == graph
    assert len(calls) == 1


def test_original_indices_stereochemistry_maps_and_fresh_molecules() -> None:
    graph = build_reaction_graph(MAPPED)
    assert graph.status == "resolved"
    partner = graph.partners[0]
    original = partner.mol()
    original.GetAtomWithIdx(1).SetAtomMapNum(99)
    original.GetAtomWithIdx(1).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for component in (partner, graph.reactants[0]):
        mol = component.mol()
        assert [a.GetAtomMapNum() for a in mol.GetAtoms()] == [1, 2, 3, 4, 5]
        assert mol.GetAtomWithIdx(1).GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    product = graph.products[0].mol()
    assert product.GetAtomWithIdx(1).GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW
    formed, = (e for e in graph.edits if e.edit_type == "formed")
    assert formed.atom_2.component_index == 1 and formed.atom_2.atom_index == 0
    assert formed.product_atom_2.component_index == 0 and formed.product_atom_2.atom_index == 2
    assert formed.atom_2.atom_map_number == formed.product_atom_2.atom_map_number == 6
    with pytest.raises(FrozenInstanceError):
        setattr(partner, "anchor", "changed")
    assert ReactionGraph.from_dict(json.loads(json.dumps(graph.to_dict()))) == graph


def test_partner_alignment_ignores_order_map_numbers_and_spectators() -> None:
    source = build_reaction_graph("CCBr.CN.[Na+]>>CCNC")
    query = build_reaction_graph("[Na+].NC.BrCC>>CNCC")
    assert [c.smiles for c in query.reactants] == ["[Na+]", "NC", "BrCC"]
    assert [p.component_index for p in query.partners] == [1, 2]
    assert [source.partner_for(p) for p in query.partners] == list(reversed(source.partners))
    assert source.partner_for(build_reaction_graph(D03).partners[0]) is None
    mapped = build_reaction_graph(MAPPED)
    renumbered = build_reaction_graph(MAPPED.replace(":6]", ":60]"))
    assert renumbered.partner_for(mapped.partners[1]) == renumbered.partners[1]


def test_indistinguishable_anchors_on_either_side_remain_unaligned() -> None:
    query = build_reaction_graph(DOUBLE_AMINATION)
    assert "INFERRED_REACTANT_MULTIPLICITY" in query.warnings
    assert query.reactants[2].inferred_copy_of_component_index == 1
    assert query.partners[2].inferred_copy_of_component_index == 1
    assert query.partners[0].atom_indices == (1, 4)
    assert [p.unique_anchor for p in query.partners] == [True, False, False]
    assert sum(e.edit_type == "formed" for e in query.edits) == 2
    single = build_reaction_graph(D03)
    assert query.partners[1].anchor == single.partners[1].anchor
    restored = ReactionGraph.from_dict(json.loads(json.dumps(query.to_dict())))
    assert restored == query
    assert single.partner_for(restored.partners[1]) is None
    assert restored.partner_for(single.partners[1]) is None
    assert restored.partner_for(query.partners[0]) == query.partners[0]


def test_unknown_family_with_verified_order_and_hydrogen_changes() -> None:
    analysis = reaction_graph.featurize_reaction("[CH2:1]=[CH2:2]>>[CH3:1][CH3:2]")
    assert analysis.named_family is None
    graph = reaction_graph_from_analysis(analysis)
    assert graph.status == "resolved"
    assert graph.partners[0].atom_indices == (0, 1)
    order, = (e for e in graph.edits if e.edit_type == "order_changed")
    assert (order.old_order, order.new_order) == ("DOUBLE", "SINGLE")
    hydrogen = [e for e in graph.edits if e.edit_type == "hydrogen_change"]
    assert {e.product_atom_1.atom_map_number for e in hydrogen} == {1, 2}
    assert all(e.atom_2 is None and e.product_atom_2 is None for e in hydrogen)


@pytest.mark.parametrize(("reaction", "warning"), [
    ("invalid", "INVALID_REACTION_FORMAT"),
    ("CC>>CCC", "UNACCOUNTED_PRODUCT_HEAVY_ATOMS"),
    ("[CH3:1][Br:2].[NH3:1]>>[CH3:1][NH2:1]", "DUPLICATE_ATOM_MAP:reactant:1"),
    ("[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]", "SUPPLIED_MAP_CENTER_CONFLICT"),
    ("O=C1CCCCC1.Cl.NNc1ccc(F)cc1>>Fc1ccc2[nH]c3c(c2c1)CCCC3", "AMBIGUOUS_SCAFFOLD_CORRESPONDENCE:2"),
])
def test_unresolved_reactions_never_supply_partners_or_edits(reaction: str, warning: str) -> None:
    graph = build_reaction_graph(reaction)
    assert graph.status == "unresolved" and warning in graph.warnings
    assert graph.partners == graph.edits == ()
    assert ReactionGraph.from_dict(json.loads(json.dumps(graph.to_dict()))) == graph


def test_core_conflict_prevents_alignment_despite_verified_accounting() -> None:
    analysis = reaction_graph.featurize_reaction(D03)
    core = replace(analysis.reaction_core, warnings=("MAPPED_OPERATOR_CONFLICT",))
    graph = reaction_graph_from_analysis(replace(analysis, reaction_core=core))
    assert graph.status == "unresolved" and graph.partners == graph.edits == ()
    assert "MAPPED_OPERATOR_CONFLICT" in graph.warnings


def test_incompatible_versions_and_missing_atom_references_are_rejected() -> None:
    data = build_reaction_graph(D03).to_dict()
    for version in ("definition_version", "schema_version"):
        with pytest.raises(ValueError, match="version"):
            ReactionGraph.from_dict({**data, version: "obsolete"})
    data["edits"][0]["atom_1"] = -1
    with pytest.raises(ValueError, match="atom reference"):
        ReactionGraph.from_dict(data)
