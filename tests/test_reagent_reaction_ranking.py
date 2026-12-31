"""Graph, ranking and source assertions for catalyst and reagent proposals."""

from dataclasses import replace
from pathlib import Path
import json

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from condition_registry import get_registry
from condition_registry.screening import coupling_motif
from condition_registry.similarity import substance_profile
from condition_recommender.hte_selection import PanelCandidate, select_alternatives
from condition_recommender.reagent_analogs import (
    Analogue,
    acid_amine_coupling,
    edit_context,
    rank_analogues,
    rank_general_uses,
)
from reactive_taxonomy.reaction_graph import build_reaction_graph
from reagent_poc import ReagentLibrary, hte_options, ligand_observation

AMIDE = "CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1"


def test_bound_ligands_do_not_add_free_reagent_or_release_incomplete_graph():
    library = ReagentLibrary()
    for sid, name, precursor in [
        ("cas:1798782-15-6", "tBuBrettPhos", "Pd(allyl)OTf"),
        ("cas:1651823-59-4", "CataCXiumA", "Pd G3"),
        ("cas:1702311-34-9", "JosiphosSL-J009-1", "Pd G3"),
    ]:
        catalyst = library.lookup(sid, scope="roche-v2.1")
        ligand = library.lookup(name, scope="roche-v2.1")
        match = ligand_observation(catalyst, ligand)
        assert match.status == "bound"
        assert match.bound_ligand_id == ligand.substance.substance_id != sid
        assert catalyst.bound_forms[0].precursor == precursor
        assert "BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION" in catalyst.warnings
        assert ligand_observation(catalyst, library.lookup("XPhos")).status == "conflict"
        if name == "JosiphosSL-J009-1":
            assert "INCOMPLETE_REGISTRY_GRAPH" in catalyst.warnings
            assert hte_options(catalyst, library) is None


def test_context_tracks_departing_atom_and_is_invariant_to_order():
    graph = build_reaction_graph(AMIDE)
    query = edit_context(graph)
    assert acid_amine_coupling(graph)
    assert query == edit_context(
        build_reaction_graph("NCc1ccccc1.CC(O)=O>>CC(=O)NCc1ccccc1")
    )
    for other in ("CC(=O)Cl", "CC(=O)OC"):
        changed = build_reaction_graph(AMIDE.replace("CC(=O)O", other))
        assert not acid_amine_coupling(changed)
        assert query.signature != edit_context(changed).signature
    with pytest.raises(ValueError, match="Conflicting"):
        edit_context(replace(graph, warnings=("SUPPLIED_MAP_CENTER_CONFLICT",)))
    with pytest.raises(ValueError, match="verify"):
        edit_context(replace(graph, status="unresolved"))


@pytest.mark.parametrize(
    "reaction,accepted",
    [
        ("CC(=O)O.CNC>>CC(=O)N(C)C", True),
        ("O=CO.NCC>>O=CNCC", True),
        ("CC(=O)O.N=C>>CC(=O)N=C", False),
        ("NC(=O)O.NCC>>NC(=O)NCC", False),
        ("CC(=O)O.NC(=O)C>>CC(=O)NC(=O)C", False),
    ],
)
def test_activator_transfer_requires_acid_and_amine(reaction, accepted):
    graph = build_reaction_graph(reaction)
    assert graph.status == "resolved"
    assert acid_amine_coupling(graph) is accepted


def test_parent_votes_are_order_invariant_and_exact_reaction_has_precedence():
    q = edit_context(build_reaction_graph(AMIDE))
    first = Analogue(
        "a",
        "reagent",
        "lab",
        "full",
        "r1",
        "study1",
        q.signature,
        "other",
        frozenset(q.features),
    )
    second = replace(first, sid="b", oid="r2", reaction=q.reaction)
    rows = [
        first,
        replace(first, oid="r3"),
        second,
        replace(first, oid="r4", parent="study2"),
        replace(second, sid="rejected", signature="different"),
    ]
    result = rank_analogues(q, rows)
    assert result == rank_analogues(q, reversed(rows))
    assert [(r.sid, r.parents, r.exact_parents) for r in result] == [
        ("b", 1, 1),
        ("a", 2, 0),
    ]
    assert not rank_analogues(q, [])


def test_general_use_requires_actual_source_groups_and_breaks_ties_by_id():
    assert rank_general_uses({"d": 0, "c": 2, "b": 2, "a": 1}) == ("b", "c", "a")


def test_frequency_exhausts_supported_uses_before_falling_back():
    pool = (
        PanelCandidate("rare", "CCC", candidate_wells=1),
        PanelCandidate("common", "CCCC", candidate_wells=20),
        PanelCandidate("unseen", "CO"),
    )
    result = select_alternatives("CCO", pool, budget=4, objective="frequency")
    assert [(p.substance_id, p.strategy) for p in result] == [
        ("common", "frequent"),
        ("rare", "frequent"),
        ("unseen", "nearest"),
    ]


def test_cross_motif_scope_excludes_other_activators():
    assert (
        coupling_motif(substance_profile("CCN=C=NCC", "condensation_agent"))
        == "carbodiimide"
    )
    assert not coupling_motif(substance_profile("CCOC(=O)Cl", "condensation_agent"))


@pytest.mark.parametrize(
    "sid, formula",
    [
        ["cas:1798782-15-6", "C35H54F3O5PPdS"],
        ["cas:879689-28-8", "C42H37ClOP2Pd"],
        ["cas:1798781-99-3", "C30H42ClO2PPd"],
        ["cas:1798782-02-1", "C37H56ClPPd"],
        ["cas:1798782-25-8", "C33H50F3O3PPdS"],
        ["material:dimeihept-cl-pd-cinnamyl-cl", "C60H91Cl3N2Pd"],
        ["material:pd-alphos-cod", "C112H146F8O2P2Pd2"],
        ["cas:2703751-81-7", "C27H44ClPPd"],
        ["cas:1798781-96-0", "C34H50ClO2PPd"],
        ["cas:1798782-11-2", "C40H60F3O5PPdS"],
        ["material:pd-peppsi-ipent-cl-2-methylpyridine", "C41H57Cl4N3Pd"],
        ["cas:2151915-22-7", "C57H45NO3P2PdS"],
        ["cas:1317-39-1", "Cu2O"],
        ["cas:3031171-47-5", "C50H65BrF3O2PPd"],
        ["cas:1445086-28-1", "C47H41FeNO3P2PdS"],
        ["cas:1651823-59-4", "C37H52NO3PPdS"],
        ["material:pd-peppsi-ihept-cl-3-chloropyridine", "C48H70Cl5N3Pd"],
    ],
)
def test_complete_catalysts_are_balanced_unique_and_sourced(sid, formula):
    registry = get_registry()
    graph = registry.resolve_id(sid).substance.smiles
    mol = Chem.MolFromSmiles(graph)
    assert CalcMolFormula(mol) == formula and Chem.GetFormalCharge(mol) == 0
    assert (
        registry.resolve_identifier(
            Chem.MolToSmiles(mol), identifier_type="smiles"
        ).substance.substance_id
        == sid
    )
    evidence = (
        Path("reagent_poc/identity_evidence.v1.jsonl").read_text("utf8").splitlines()
    )
    assert any(
        r["substance_id"] == sid and r["sources"] for r in map(json.loads, evidence)
    )
