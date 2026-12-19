"""Verify bond fates in the bounded fragment search over existing indexed evidence."""

from pathlib import Path

import pytest

from condition_recommender.fragment_index import build_fragment_index
from condition_recommender.fragment_search import search_fragment_precedents
from tests.condition_recommender.test_fragment_precedent_search import write_records


def _index(tmp_path: Path, reactions: list[str]) -> Path:
    source, index = tmp_path / "source.jsonl", tmp_path / "index.sqlite"
    write_records(source, reactions)
    build_fragment_index(source, index)
    return index


def test_reactant_bond_fate_is_checked_before_limit(tmp_path: Path) -> None:
    index = _index(tmp_path, [
        # A mapped substitution at chloride leaves the bromide intact.
        "[Br:1][CH2:2][CH2:3][Cl:4].[NH3:5]>>[NH2:5][CH2:3][CH2:2][Br:1]",
        "CCBr.N>>CCN",
        "[Br:1][CH2:2][CH3:3].[NH3:5]>>[NH2:5][CH2:2][CH3:3]",
    ])
    options = dict(query="CCBr", target_smiles="CCCBr", search_side="reactant")
    broken = search_fragment_precedents(index, **options, required_broken_bond=[2, 1], limit=1)
    assert broken["bond_focus"]["counts"] == {
        "broken": 1, "not_broken": 1, "unresolved": 1, "ambiguous": 0,
    }
    hit, = broken["hits"]
    assert hit["observation_id"] == "obs-2" and hit["bond_evidence"] == "broken"
    witness = hit["matches"][0]["focus_bond_witness"]
    assert witness["atom_maps"] == [1, 2]
    assert witness["observation_scope"] == "main_product_projection"
    assert witness["product_positions"] == [None, (0, 1)]
    assert hit["relationships"] == ["reported_use"]

    intact = search_fragment_precedents(index, **options, required_preserved_bond=[1, 2])
    assert intact["bond_focus"]["required_fate"] == "preserved"
    assert [h["bond_evidence"] for h in intact["hits"]] == ["preserved", "unresolved"]
    confirmed, unknown = intact["hits"]
    assert confirmed["observation_id"] == "obs-0" and confirmed["focus_match_indices"] == [0]
    edge = confirmed["matches"][0]["focus_bond_witness"]
    assert edge["before"] == edge["after"] == "SINGLE"
    assert edge["reactant_positions"] == [(0, 0), (0, 1)]
    assert edge["product_positions"] == [(0, 3), (0, 2)]
    assert unknown["matches"][0]["focus_bond_witness"] is None
    assert unknown["focus_match_indices"] == [] and "BOND_FATE_UNRESOLVED" in unknown["warnings"]


def test_product_preservation_is_not_formation_or_order_change(tmp_path: Path) -> None:
    index = _index(tmp_path, [
        "[CH3:1][CH2:2][OH:3].[CH3:4][Br:5]>>[CH3:1][CH2:2][O:3][CH3:4]",
        "[CH3:1][CH2:2][Br:5].[OH:3][CH3:4]>>[CH3:1][CH2:2][O:3][CH3:4]",
        "[CH3:1][CH:2]=[O:3]>>[CH3:1][CH2:2][OH:3]",
    ])
    result = search_fragment_precedents(
        index, "CCO", target_smiles="CCO", required_preserved_bond=[1, 2],
    )
    assert result["bond_focus"]["counts"] == {
        "preserved": 1, "not_preserved": 2, "unresolved": 0, "ambiguous": 0,
    }
    assert result["hits"][0]["observation_id"] == "obs-0"


def test_preservation_keeps_ambiguous_embeddings_separate(tmp_path: Path) -> None:
    index = _index(tmp_path, ["[CH3:1][Br:2].[OH:3][CH3:4]>>[CH3:1][O:3][CH3:4]"])
    result = search_fragment_precedents(
        index, "COC", target_smiles="COC", required_preserved_bond=[0, 1],
    )
    hit, = result["hits"]
    assert hit["bond_evidence"] == "ambiguous" and "BOND_FATE_AMBIGUOUS" in hit["warnings"]
    assert result["bond_focus"]["target_site_ambiguous"]
    assert len(hit["matches"]) == 2
    aligned, = hit["focus_match_indices"]
    assert hit["matches"][aligned]["focus_bond_witness"]["atom_maps"] == [3, 4]
    assert hit["matches"][1 - aligned]["focus_bond_witness"]["kind"] == "formed"


@pytest.mark.parametrize("kwargs, message", [
    ({"required_broken_bond": [0, 1]}, "required_broken_bond"),
    ({"required_preserved_bond": [0, 1], "search_side": "either"}, "required_preserved_bond"),
    ({"required_preserved_bond": [0, 2]}, "required_preserved_bond"),
    ({"required_preserved_bond": [0, 1], "required_formed_bond": [1, 2]}, "only one"),
])
def test_invalid_fate_fails_before_loading_index(tmp_path: Path, kwargs: dict, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        search_fragment_precedents(tmp_path / "missing", "CCO", target_smiles="CCO", **kwargs)
