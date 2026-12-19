"""Reusable requirements preserve the existing edit-aligned comparison contract."""

from dataclasses import FrozenInstanceError, replace

import pytest

from reactive_taxonomy import step_precedent_context as context


D03 = "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
ANILINE = D03.replace("Nc1ccccn1", "Nc1ccccc1")


def test_missing_feature_is_bound_to_the_corresponding_partner() -> None:
    query = context.build_step_context(D03)
    comparison = context.compare_step_contexts(
        query, context.build_step_context(ANILINE)
    )
    features = context.step_context_requirements(D03)
    assert tuple(item.key for item in features) == query.requirements
    assert {item.definition_version for item in features} == {query.definition_version}
    assert len({item.query_id for item in features}) == 1
    assert all(item.confirmed for item in features)

    missing = [item for item in features if item.key in comparison.missing]
    assert [(item.kind, item.distance_to_edit) for item in missing] == [
        ("heteroaryl_nitrogen", None),
        ("heteroaryl_nitrogen", 2),
    ]
    assert {item.precursor_smiles for item in missing} == {"Nc1ccccn1"}
    assert all(item.partner.startswith("N[") for item in missing)
    (pair,) = (item for item in features if item.other_kind is not None)
    assert pair.key in comparison.covered
    assert (pair.kind, pair.other_kind, pair.distance_to_other) == (
        "aryl_halide(Cl)",
        "nitrile",
        3,
    )
    assert pair.distance_to_edit is None
    assert context.StepContextRequirement(**pair.to_dict()) == pair
    with pytest.raises(FrozenInstanceError):
        setattr(pair, "confirmed", False)


def test_material_order_atom_traversal_and_maps_do_not_change_requirements() -> None:
    mapped = (
        "[CH3:1][O:2][C:3](=[O:4])[c:5]1[cH:6][cH:7][c:8]([Br:9])[cH:10][cH:11]1."
        "[CH3:12][NH2:13]>>"
        "[CH3:1][O:2][C:3](=[O:4])[c:5]1[cH:6][cH:7][c:8]([NH:13][CH3:12])[cH:10][cH:11]1"
    )
    reordered = "NC.COC(=O)c1ccc(Br)cc1>>COC(=O)c1ccc(NC)cc1"
    items = context.step_context_requirements(mapped)
    assert items == context.step_context_requirements(reordered)
    (far,) = (item for item in items if item.distance_to_edit_over is not None)
    assert far.kind == "ester" and far.distance_to_edit_over == 3
    assert far.distance_to_edit is None


def test_query_identity_preserves_stereo_on_the_other_partner() -> None:
    rxn = "Brc1ccc(F)cc1.N[C@H](C)CC>>N(c1ccc(F)cc1)[C@H](C)CC"
    first = context.step_context_requirements(rxn)[0]
    opposite = context.step_context_requirements(rxn.replace("@H", "@@H"))[0]
    assert first.key == opposite.key
    assert first.precursor_smiles == opposite.precursor_smiles
    assert first.query_id != opposite.query_id


def test_duplicated_feature_multiplicity_and_uncertain_retention(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rxn = "Brc1c(F)cccc1F.CN>>CNc1c(F)cccc1F"
    features = context.step_context_requirements(rxn)
    adjacent = [item for item in features if item.distance_to_edit == 1]
    assert [item.occurrence for item in adjacent] == [1, 2]
    assert len({item.key for item in features}) == len(features)

    analysis = context.featurize_reaction(rxn)
    core = analysis.reaction_core
    uncertain = replace(
        core,
        remote_subgraphs=tuple(
            replace(group, continuity="unresolved") for group in core.remote_subgraphs
        ),
    )
    monkeypatch.setattr(
        context,
        "featurize_reaction",
        lambda _: replace(analysis, reaction_core=uncertain),
    )
    changed = context.step_context_requirements(rxn)
    assert changed == tuple(replace(feature, confirmed=False) for feature in features)
    query = context.build_step_context(rxn)
    assert context.compare_step_contexts(query, query).unresolved == query.requirements


def test_numbered_anchors_do_not_resolve_ambiguous_alignment() -> None:
    left = "[Br:1][c:2]1[cH:3][cH:4][cH:5][cH:6][c:7]1[OH:8]"
    right = "[Br:9][c:10]1[cH:11][cH:12][cH:13][cH:14][cH:15]1"
    product = (
        "[OH:8][c:7]1[cH:6][cH:5][cH:4][cH:3][c:2]1-"
        "[c:10]1[cH:11][cH:12][cH:13][cH:14][cH:15]1"
    )
    rxn = f"{left}.{right}>>{product}"
    features = context.step_context_requirements(rxn)
    assert features == context.step_context_requirements(f"{right}.{left}>>{product}")
    assert features and all(item.partner.endswith(("#1", "#2")) for item in features)
    comparison = context.compare_step_contexts(
        context.build_step_context(rxn),
        context.build_step_context(rxn.replace("[OH:8]", "[F:8]")),
    )
    assert "AMBIGUOUS_PARTNER_ALIGNMENT" in comparison.warnings
    assert tuple(item.key for item in features) == comparison.unresolved


def test_invalid_mapping_and_no_tracked_features_have_no_requirements() -> None:
    assert (
        context.step_context_requirements("[CH3:1][Br:2].[NH3:1]>>[CH3:1][NH2:1]") == ()
    )
    assert context.step_context_requirements("BrCC.CN>>CCNC") == ()
