"""Verify bond fates in the bounded fragment search over existing indexed evidence."""

from pathlib import Path
import sqlite3

import pytest

from condition_recommender.fragment_index import build_fragment_index, pack, unpack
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


def test_breakage_requires_a_specific_bond_witness_and_a_retained_endpoint(tmp_path: Path) -> None:
    index = _index(tmp_path, [
        "[CH3:1][Br:2].[OH-:3]>>[CH3:1][OH:3].[Br-:2]",
        "[CH3:1][Br:2].[CH3:3][OH:4]>>[CH2:3]=[O:4]",
        "[CH3:1][Br:2].[OH-:3]>>[CH3:1][OH:3]",
    ])
    with sqlite3.connect(index) as db:
        # A map alone cannot replace a missing validated breakage witness.
        evidence = unpack(db.execute(
            "SELECT evidence FROM links WHERE observation_id='obs-2' AND side='product'",
        ).fetchone()[0])
        evidence["changes"] = [c for c in evidence["changes"] if c["kind"] != "broken"]
        db.execute("UPDATE links SET evidence=? WHERE observation_id='obs-2' AND side='product'",
                   (pack(evidence),))
    result = search_fragment_precedents(
        index, "CBr", target_smiles="CBr", search_side="reactant", required_broken_bond=[0, 1],
    )
    assert result["bond_focus"]["counts"] == {
        "broken": 1, "not_broken": 0, "unresolved": 2, "ambiguous": 0,
    }
    hit = result["hits"][0]
    assert hit["observation_id"] == "obs-0"
    witness = hit["matches"][0]["focus_bond_witness"]
    assert witness["observation_scope"] == "observed_product"
    assert witness["product_positions"] == [(0, 0), (1, 0)]


def test_truncated_source_alignments_cannot_establish_fate(tmp_path: Path, monkeypatch) -> None:
    import condition_recommender.fragment_search as search

    index = _index(tmp_path, [
        "[Br:1][CH2:2][CH2:3][Br:4].[NH3:5]>>[NH2:5][CH2:3][CH2:2][Br:1]",
    ])
    options = dict(query="CBr", target_smiles="CBr", search_side="reactant", required_broken_bond=[0, 1])
    complete = search_fragment_precedents(index, **options)
    assert not complete["bond_focus"]["target_site_ambiguous"]
    assert complete["hits"][0]["bond_evidence"] == "ambiguous"
    policy = search.fragment_search_policy()
    monkeypatch.setattr(search, "fragment_search_policy", lambda: {**policy, "max_embeddings": 1})
    capped = search_fragment_precedents(index, **options)
    assert capped["search_status"] == "partial" and capped["stop_reason"] == "embedding_limit"
    assert capped["hits"][0]["bond_evidence"] == "unresolved"
    assert capped["hits"][0]["focus_match_indices"] == []


def test_legacy_mapping_conflict_is_unresolved_on_the_reactant_side(tmp_path: Path) -> None:
    index = _index(tmp_path, [
        "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]",
    ])
    with sqlite3.connect(index) as db:
        db.execute("UPDATE links SET evidence=? WHERE side='product'",
                   (pack({"evidence_status": "validated_supplied_mapping"}),))
    result = search_fragment_precedents(
        index, "CCCO", target_smiles="CCCO", search_side="reactant", required_preserved_bond=[0, 1],
    )
    hit, = result["hits"]
    assert hit["bond_evidence"] == "unresolved"
    assert "SUPPLIED_MAP_CENTER_CONFLICT" in hit["warnings"]
    assert hit["matches"][0]["focus_bond_witness"] is None


@pytest.mark.parametrize("kwargs, message", [
    ({"required_broken_bond": [0, 1]}, "required_broken_bond"),
    ({"required_preserved_bond": [0, 1], "search_side": "either"}, "required_preserved_bond"),
    ({"required_preserved_bond": [0, 2]}, "required_preserved_bond"),
    ({"required_preserved_bond": [0, 1], "required_formed_bond": [1, 2]}, "only one"),
])
def test_invalid_fate_fails_before_loading_index(tmp_path: Path, kwargs: dict, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        search_fragment_precedents(tmp_path / "missing", "CCO", target_smiles="CCO", **kwargs)
