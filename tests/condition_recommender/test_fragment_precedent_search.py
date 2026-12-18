"""Canonical discovery indexing, evidence joins, breadth, and deterministic search."""

from dataclasses import asdict
import json
from pathlib import Path
import sqlite3

import pytest
from rdkit import Chem

from reactive_taxonomy import featurize_reaction
from reactive_taxonomy.fragment_search import compile_fragment_query, fragment_embeddings
from condition_recommender.corpus_io import canonical_source_files, file_sha256
from condition_recommender.fragment_index import build_fragment_index, open_fragment_index
from condition_recommender.fragment_search import search_fragment_precedents
from condition_recommender.scaffold_constructions import find_scaffold_constructions


REACTIONS = [
    "[CH3:1][Br:2].[OH:3][CH3:4]>>[CH3:1][O:3][CH3:4]",
    "[CH3:1][O:3][CH3:4].[CH3:5][OH:6]>>[CH3:1][O:3][CH3:4].[CH2:5]=[O:6]",
    "CCBr.CO>>CCOC",
    "c1ccccc1>>Cc1ccccc1",
    "c1ccccc1>>c1ccc2ccccc2c1",
]


def test_long_structure_strings_are_not_replaced_by_procedure_chunks(tmp_path):
    chain = "".join(f"[CH2:{i}]" for i in range(4, 48)) + "[CH3:48]"
    reaction = f"[CH3:1][Br:2].[NH2:3]{chain}>>[CH3:1][NH:3]{chain}"
    assert len(reaction) > 300
    source, output = tmp_path / "records.jsonl", tmp_path / "fragments.sqlite"
    write_records(source, [reaction])
    build_fragment_index(source, output)
    hit = search_fragment_precedents(output, "CN")["hits"][0]
    assert hit["record"]["reaction_smiles"] == reaction
    assert isinstance(hit["record"]["reaction_smiles"], str)


def write_records(path: Path, reactions: list[str] = REACTIONS) -> None:
    rows = [{"observation_id": f"obs-{i}", "reaction_id": "rxn-shared" if i < 2 else f"rxn-{i}",
             "reference_id": f"ref-{i}", "reaction_smiles": r, "admission_tier": "review",
             "admission_reasons": ["conditions_unresolved"],
             "reaction_observation": asdict(featurize_reaction(r).observation)}
            for i, r in enumerate(reactions)]
    path.write_text("\n".join(json.dumps(r) for r in rows) + "\n", "utf-8")


@pytest.fixture
def index(tmp_path):
    source = tmp_path / "records.jsonl"
    write_records(source)
    procedures = tmp_path / "procedures.jsonl"
    procedures.write_text("\n".join(json.dumps(r) for r in [
        {"observation_id": "obs-0", "reaction_id": "rxn-shared", "text": "First observation. " * 200},
        {"observation_id": "obs-1", "reaction_id": "rxn-shared", "text": "WRONG OBSERVATION"},
        {"reaction_id": "rxn-shared", "text": "Unassigned reaction procedure"},
    ]), "utf-8")
    output = tmp_path / "fragment.sqlite"
    build_fragment_index(source, output, procedure_catalog=procedures)
    return output


def test_focused_search_preserves_site_and_context_before_limiting(tmp_path):
    source, output = tmp_path / "records.jsonl", tmp_path / "fragments.sqlite"
    write_records(source, [
        # Same product from the opposite ether disconnection.
        "[CH3:1][CH2:2][OH:3].[CH3:4][Br:5]>>[CH3:1][CH2:2][O:3][CH3:4]",
        "CCBr.CO>>CCOC",
        # Desired bond, without the required carbon chain.
        REACTIONS[0],
        # Desired bond and context, with a different peripheral substituent.
        "[F:6][CH2:1][CH2:2][Br:5].[OH:3][CH3:4]>>[F:6][CH2:1][CH2:2][O:3][CH3:4]",
    ])
    build_fragment_index(source, output)
    options = dict(query="CCOC", target_smiles="ClCCOC", required_formed_bond=[2, 1])
    result = search_fragment_precedents(output, **options, limit=1)
    assert result["bond_focus"]["counts"] == {
        "formed": 1, "not_formed": 1, "unresolved": 1, "ambiguous": 0,
    }
    assert not result["bond_focus"]["target_site_ambiguous"]
    hit, = result["hits"]
    assert hit["observation_id"] == "obs-3" and hit["bond_evidence"] == "formed"
    assert hit["focus_match_indices"] == [0]
    assert hit["admission_tier"] == "review"
    complete = search_fragment_precedents(output, **options)
    assert [h["bond_evidence"] for h in complete["hits"]] == ["formed", "unresolved"]
    assert complete["hits"][1]["focus_match_indices"] == []
    assert complete["bond_focus"] == result["bond_focus"]
    assert "bond_focus" not in search_fragment_precedents(output, "CCOC")


def test_bond_focus_keeps_symmetric_alignments_and_unresolved_maps(index):
    result = search_fragment_precedents(
        index, "COC", target_smiles="CCOC", required_formed_bond=[0, 1],
    )
    assert result["bond_focus"]["target_bond_options"] == [[1, 2], [2, 3]]
    assert result["bond_focus"]["target_site_ambiguous"]
    assert result["bond_focus"]["counts"] == {
        "formed": 0, "ambiguous": 1, "unresolved": 1, "not_formed": 1,
    }
    first, second = result["hits"]
    assert first["bond_evidence"] == "ambiguous"
    assert len(first["matches"]) == 2 and len(first["focus_match_indices"]) == 1
    assert second["bond_evidence"] == "unresolved"
    assert first["procedures"][0]["link_scope"] == "exact_observation"


@pytest.mark.parametrize("pair", [[], [0], [1, 1], [0, 2], [-1, 0], [1, 3], [True, 0], "01"])
def test_invalid_bond_focus_is_not_a_no_hit_result(pair, tmp_path):
    with pytest.raises(ValueError, match="required_formed_bond"):
        search_fragment_precedents(tmp_path / "missing", "CCO", target_smiles="CCO",
                                   required_formed_bond=pair)


@pytest.mark.parametrize("options", [{}, {"search_side": "either", "target_smiles": "CCO"},
                                     {"query_format": "smarts", "target_smiles": "CCO"}])
def test_focused_search_requires_target_and_product_smiles(options, tmp_path):
    with pytest.raises(ValueError, match="required_formed_bond"):
        search_fragment_precedents(tmp_path / "missing", "CCO", required_formed_bond=[1, 2], **options)


def test_search_review_records_with_distinct_evidence_and_exact_procedure_join(index):
    result = search_fragment_precedents(index, "COC")
    assert result["search_status"] == "complete"
    assert result["counts"]["products"] == {"value": 2, "precision": "exact"}
    hit = result["hits"][0]
    assert hit["observation_id"] == "obs-0"
    assert "constructed" in hit["relationships"]
    assert hit["admission_tier"] == "review"
    assert len(hit["procedures"]) == 2
    assert hit["procedure_match_scope"] == "exact_observation"
    assert "WRONG OBSERVATION" not in json.dumps(hit)
    text = hit["procedures"][0]["record"]["text"]
    assert "".join(chunk["text"] for chunk in text["chunks"]) == "First observation. " * 200
    assert result["relationship_groups"]["carried_through"]["value"] == 1


def test_scaffold_distinguishes_construction_from_retention_and_occurrence(index):
    result = find_scaffold_constructions(index, "COCC", "COC")
    assert result["target_smiles"] == "CCOC"
    assert result["relationship_counts"]["carried_through"] == 1
    assert result["relationship_counts"]["unresolved"] == 1
    hit, = result["constructions"]
    assert hit["observation_id"] == "obs-0" and hit["reference_id"] == "ref-0"
    assert hit["reactants_smiles"] == "CBr.CO" and hit["product_smiles"] == "COC"
    assert hit["product_bonds"] == [[0, 1]]
    assert hit["target_bond_options"] == [[[1, 2]], [[2, 3]]]
    assert not hit["exact_target_component"]
    assert hit["admission_tier"] == "review" and hit["reported_yield_pct"] is None
    assert "procedures" not in hit


def test_scaffold_groups_symmetry_and_keeps_simultaneous_bonds_together(tmp_path):
    source, output = tmp_path / "rows.jsonl", tmp_path / "fragments.sqlite"
    first = "[CH2:1]([Br:4])[CH2:2][NH2:3]>>[CH2:1]1[CH2:2][NH:3]1"
    second = "[CH2:1]([Br:4])[CH2:2][Br:5].[NH3:3]>>[CH2:1]1[CH2:2][NH:3]1"
    write_records(source, [first] * 12 + [second])
    build_fragment_index(source, output)
    result = find_scaffold_constructions(output, "CC1CN1", "C1CN1")
    one, two = result["constructions"]
    assert one["known_reference_count"] == one["observation_count"] == 12
    assert one["target_bond_options"] == [[[1, 3]], [[2, 3]]]
    assert two["target_bond_options"] == [[[1, 3], [2, 3]]]
    assert two["product_bonds"] == [[0, 2], [1, 2]]
    short = find_scaffold_constructions(output, "CC1CN1", "C1CN1", limit=1)
    assert short["constructions"] == [one] and short["resolved_pattern_count"] == 2


def test_scaffold_prefers_exact_product_and_projects_canonical_atom_positions(tmp_path):
    source, output = tmp_path / "rows.jsonl", tmp_path / "fragments.sqlite"
    write_records(source, [REACTIONS[0], "[CH3:1][Br:2].[OH:3][CH2:4][CH3:5]>>[CH3:1][O:3][CH2:4][CH3:5]"])
    rows = [json.loads(row) for row in source.read_text("utf-8").splitlines()]
    rows[1].update(reference_identity={"patent_number": "TEST-123"}, yield_pct=0.0)
    source.write_text("".join(json.dumps(row) + "\n" for row in rows), "utf-8")
    build_fragment_index(source, output)
    hit, = find_scaffold_constructions(output, "COCC", "COC")["constructions"]
    assert hit["exact_target_component"] and hit["product_smiles"] == "CCOC"
    assert hit["product_bonds"] == [[2, 3]] and hit["observation_count"] == 2
    assert hit["citation"] == "TEST-123" and hit["reported_yield_pct"] == 0.0
    hit, = find_scaffold_constructions(output, "COCC", "COC", analogues_only=True)["constructions"]
    assert hit["observation_id"] == "obs-0" and not hit["exact_target_component"]


def test_scaffold_rejects_mismatch_and_nonqueries_before_index_access():
    for query in ("CC.C", "C", "CCC", "C1CC1"):
        with pytest.raises(ValueError):
            find_scaffold_constructions("absent.sqlite", "COC", query)
    with pytest.raises(ValueError, match="limit"):
        find_scaffold_constructions("absent.sqlite", "COC", "CO", limit=True)


def test_scaffold_absence_and_boundary_changes_do_not_claim_formation(index, tmp_path):
    for target, query in [("P(=O)(O)O", "P(=O)(O)O"), ("Cc1ccccc1", "c1ccccc1")]:
        result = find_scaffold_constructions(index, target, query)
        assert result["search_status"] == "complete" and not result["constructions"]
        assert result["warnings"]
    source, output = tmp_path / "rows.jsonl", tmp_path / "fragments.sqlite"
    write_records(source, [
        "[CH3:1]Br.[OH:3][CH3:4]>>[CH3:1][O:3][CH3:4]",
        "[CH3:1][CH2:2][Br:3].[OH:4][CH3:5]>>[CH3:1][CH2:2][O:4][CH3:5]",
    ])
    build_fragment_index(source, output)
    uncertain = find_scaffold_constructions(output, "COC", "COC")
    assert uncertain["relationship_counts"]["constructed"] == 2
    assert uncertain["relationship_counts"]["unresolved"] == 1
    assert [row["observation_id"] for row in uncertain["constructions"]] == ["obs-1"]
    boundary = find_scaffold_constructions(output, "CCOC", "CC")
    assert boundary["relationship_counts"]["boundary_changed"] == 1
    assert not boundary["constructions"]


@pytest.mark.parametrize("query,format,topology", [
    ("COC", "smiles", "preserve_rings"), ("c1ccccc1", "smiles", "preserve_rings"),
    ("[#6]-[O,N]", "smarts", "subgraph"), ("*~*", "smarts", "subgraph"),
])
def test_screened_hits_equal_exhaustive_graph_search(index, query, format, topology):
    compiled = compile_fragment_query(query, format, topology)
    with sqlite3.connect(index) as db:
        expected = {s for (s,) in db.execute("SELECT smiles FROM products p WHERE EXISTS "
                                            "(SELECT 1 FROM links l WHERE l.product_id=p.id AND l.side='product')")
                    if fragment_embeddings(compiled, Chem.MolFromSmiles(s))[0]}
    result = search_fragment_precedents(index, query, format, topology, limit=10)
    actual = {m["product_smiles"] for h in result["hits"] for m in h["matches"]}
    assert expected == actual


def test_zero_hits_is_distinct_from_missing_or_stale_index(index, tmp_path):
    assert search_fragment_precedents(index, "P(=O)(O)O")["counts"]["products"]["value"] == 0
    with pytest.raises(FileNotFoundError):
        search_fragment_precedents(tmp_path / "missing.sqlite", "CO")
    with sqlite3.connect(index) as db:
        metadata = json.loads(db.execute("SELECT payload FROM metadata").fetchone()[0])
        metadata["rdkit_version"] = "incompatible"
        db.execute("UPDATE metadata SET payload=?", (json.dumps(metadata),))
    with pytest.raises(ValueError, match="incompatible"):
        open_fragment_index(index)


def test_historical_disputed_map_keeps_exact_occurrence_and_drops_its_edit_claim(tmp_path):
    from condition_recommender.fragment_index import pack
    from condition_recommender.fragment_search import lookup_exact_product

    source, output = tmp_path / "rows.jsonl", tmp_path / "fragments.sqlite"
    swapped = "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]"
    write_records(source, [swapped])
    build_fragment_index(source, output)
    with sqlite3.connect(output) as db:
        db.execute("UPDATE links SET evidence=? WHERE side='product'", (pack({
            "evidence_status": "validated_supplied_mapping",
            "changes": [{"kind": "formed", "product_atoms": [0, 1]}],
        }),))
    hit, = search_fragment_precedents(output, "CCC=O")["hits"]
    assert hit["relationships"] == ["unresolved"] and not hit["matches"][0]["witnesses"]
    assert "SUPPLIED_MAP_CENTER_CONFLICT" in hit["warnings"]
    scaffold = find_scaffold_constructions(output, "CCC=O", "CCC=O")
    assert scaffold["constructions"] == []
    assert scaffold["relationship_counts"]["unresolved"] == 1
    assert lookup_exact_product(output, "CCC=O")["precedents"][0]["observation_id"] == hit["observation_id"]


def test_starting_material_search_is_labeled_and_does_not_claim_construction(index):
    assert search_fragment_precedents(index, "CCBr")["hits"] == []
    result = search_fragment_precedents(index, "CCBr", search_side="reactant")
    hit = result["hits"][0]
    assert hit["matched_sides"] == ["reactant"]
    match = hit["matches"][0]
    assert match["matched_side"] == "reactant"
    assert match["match_extent"] == "whole_molecule"
    assert match["relationships"] == ["reported_use"]
    assert "query_to_original_product_atoms" not in match
    assert match["side_label"] == "Reported as starting material"
    partial = search_fragment_precedents(index, "CBr", search_side="reactant")
    partial_hit = next(h for h in partial["hits"] if h["observation_id"] == "obs-2")
    assert partial_hit["matches"][0]["match_extent"] == "substructure"


def test_same_compound_on_both_sides_preserves_occurrences(index):
    result = search_fragment_precedents(index, "COC", search_side="either")
    hit = next(h for h in result["hits"] if h["observation_id"] == "obs-1")
    assert set(hit["matched_sides"]) == {"product", "reactant"}
    assert {m["matched_side"] for m in hit["matches"]} == {"product", "reactant"}
    assert result["counts"]["occurrences"]["value"] > result["counts"]["observations"]["value"]


def test_agents_are_not_indexed_as_starting_materials(tmp_path):
    source, output = tmp_path / "rows.jsonl", tmp_path / "index.sqlite"
    write_records(source, ["CCBr>P(=O)(O)O>CCO"])
    build_fragment_index(source, output)
    assert search_fragment_precedents(output, "P(=O)(O)O", search_side="either")["hits"] == []


def test_target_mismatch_fails_before_opening_index(monkeypatch):
    import condition_recommender.fragment_search as search

    monkeypatch.setattr(search, "open_fragment_index", lambda *_: pytest.fail("Index opened"))
    with pytest.raises(ValueError, match="does not match target_smiles"):
        search.search_fragment_precedents("unused.sqlite", "C1CCCCC1", target_smiles="c1ccccc1")


def test_validated_target_is_retained_even_with_zero_corpus_hits(index):
    result = search_fragment_precedents(index, "P(=O)(O)O", target_smiles="P(=O)(O)O")
    assert result["target_validation"]["matches_target"] is True
    assert result["target_validation"]["query_id"] == result["query"]["query_id"]
    assert result["counts"]["products"] == {"value": 0, "precision": "exact"}


def test_broad_query_reports_lower_bound_without_arbitrary_top_list(index, monkeypatch):
    import condition_recommender.fragment_search as search
    policy = search.fragment_search_policy()
    monkeypatch.setattr(search, "fragment_search_policy", lambda: {**policy, "max_matched_products": 1})
    result = search.search_fragment_precedents(index, "C", topology="subgraph")
    assert result["search_status"] == "too_broad"
    assert result["counts"]["products"] == {"value": 2, "precision": "at_least"}
    assert result["hits"] == [] and result["refinement_hints"]
    sampled = find_scaffold_constructions(index, "CCOC", "COC")
    assert sampled["search_status"] == "too_broad" and sampled["warnings"]
    assert sampled["constructions"][0]["observation_id"] == "obs-0"


_ETHERS = [
    REACTIONS[0],
    "[CH3:1][Br:2].[OH:3][CH2:4][CH3:5]>>[CH3:1][O:3][CH2:4][CH3:5]",
    "[CH3:1][Br:2].[OH:3][CH2:4][CH2:5][CH3:6]>>[CH3:1][O:3][CH2:4][CH2:5][CH3:6]",
]


@pytest.fixture
def one_product_pages(tmp_path, monkeypatch):
    """Keep normal graph checks and exercise an interior batch boundary."""
    import condition_recommender.fragment_search as search

    policy = search.fragment_search_policy()
    monkeypatch.setattr(search, "fragment_search_policy", lambda: {**policy, "max_matched_products": 1})

    def build(reactions):
        source, output = tmp_path / "rows.jsonl", tmp_path / "fragments.sqlite"
        write_records(source, reactions)
        build_fragment_index(source, output)
        return output

    return build


@pytest.mark.parametrize("products", [1, 2, 3])
def test_internal_window_resumes_at_first_unconsumed_product(one_product_pages, products):
    from condition_recommender.fragment_search import FragmentSearchSession

    path = one_product_pages(_ETHERS[:products])
    with FragmentSearchSession(path) as session:
        result = find_scaffold_constructions(
            path, "CCCCOC", "COC", limit=1, analogues_only=True, _session=session, _additional_page=True,
        )
        assert session.library_loads == 1
        assert not session.candidates
        # A normal call in the same session must still use its original scope.
        original = find_scaffold_constructions(path, "CCCCOC", "COC", limit=1, _session=session)
        assert "pages" not in original and original["returned_count"] == 1
        assert "_mapped_reaction" not in original["constructions"][0]
        assert original["constructions"][0]["observation_id"] == "obs-0"
    expected = min(products, 2)
    assert result["returned_count"] == len(result["pages"]) == expected
    assert result["relationship_counts"]["constructed"] == expected
    assert result["resolved_pattern_count"] == 1
    for i, card in enumerate(result["constructions"]):
        assert card["observation_id"] == f"obs-{i}" and card["page"] == i + 1
        assert card["_mapped_reaction"] == _ETHERS[i] and card["_product_component_index"] == 0
        assert result["pages"][i]["matched_product_count"] == 1
    assert result["search_status"] == ("complete" if products <= 2 else "too_broad")
    assert result["stop_reason"] == (None if products <= 2 else "confirmed_product_limit")


def test_single_observation_counts_once_across_distinct_page_products(one_product_pages):
    reaction = (
        "[CH3:1][Br:2].[OH:3][CH3:4].[CH3:5][I:6].[OH:7][CH2:8][CH3:9]"
        ">>[CH3:1][O:3][CH3:4].[CH3:5][O:7][CH2:8][CH3:9]"
    )
    result = find_scaffold_constructions(one_product_pages([reaction]), "CCCCOC", "COC", _additional_page=True)
    assert result["relationship_counts"]["constructed"] == 1
    assert {c["observation_id"] for c in result["constructions"]} == {"obs-0"}
    assert [c["_product_component_index"] for c in result["constructions"]] == [0, 1]


def test_second_page_deadline_does_not_discard_first_page(one_product_pages, monkeypatch):
    import condition_recommender.fragment_search as search
    import condition_recommender.scaffold_constructions as scaffold

    now = 0

    def tick(event):
        nonlocal now
        if event["stage"] == "additional_fragment_page":
            now = 9
        elif now and event["stage"] == "query_validated":
            now = 11

    monkeypatch.setattr(search, "monotonic", lambda: now)
    monkeypatch.setattr(scaffold, "monotonic", lambda: now)
    result = find_scaffold_constructions(
        one_product_pages(_ETHERS), "CCCCOC", "COC", timeout_seconds=10, _additional_page=True, progress=tick,
    )
    assert result["search_status"] == "partial" and result["stop_reason"] == "deadline"
    assert [p["stop_reason"] for p in result["pages"]] == ["confirmed_product_limit", "deadline"]
    assert [c["observation_id"] for c in result["constructions"]] == ["obs-0"]


def test_observation_limit_is_partial(index, monkeypatch):
    import condition_recommender.fragment_search as search
    policy = search.fragment_search_policy()
    monkeypatch.setattr(search, "fragment_search_policy", lambda: {**policy, "max_observations": 1})
    result = search.search_fragment_precedents(index, "COC")
    assert result["search_status"] == "partial"
    assert result["ranking_scope"] == "examined_subset"
    assert result["stop_reason"] == "observation_limit"
    assert result["counts"]["observations"]["precision"] == "at_least"


def test_prefix_pilot_and_atomic_failure_are_explicit(tmp_path):
    source, output = tmp_path / "records.jsonl", tmp_path / "index.sqlite"
    write_records(source)
    manifest = build_fragment_index(source, output, max_records=1)
    assert manifest["source_scope"] == "prefix_pilot" and not manifest["source_coverage_complete"]
    original = output.read_bytes()
    source.write_text('{"observation_id":"ok","reaction_smiles":"CC>>CC"}\n{bad', "utf-8")
    with pytest.raises(ValueError):
        build_fragment_index(source, output)
    assert output.read_bytes() == original


def test_strict_manifest_checks_missing_incomplete_and_corrupt_shards(tmp_path):
    shard = tmp_path / "rows.jsonl"
    write_records(shard)
    path = tmp_path / "shard_manifest.json"
    data = {"artifact_type": "generic_sharded_conversion", "shards": [
        {"status": "complete", "output_path": shard.name, "output_sha256": file_sha256(shard)}]}
    path.write_text(json.dumps(data), "utf-8")
    assert canonical_source_files(path, strict=True) == (shard.resolve(),)
    data["shards"][0]["status"] = "partial"
    path.write_text(json.dumps(data), "utf-8")
    with pytest.raises(ValueError, match="Incomplete"):
        canonical_source_files(path, strict=True)
    data["shards"][0]["status"] = "complete"
    data["shards"][0]["output_sha256"] = "wrong"
    path.write_text(json.dumps(data), "utf-8")
    with pytest.raises(ValueError, match="checksum"):
        canonical_source_files(path, strict=True)


def test_multiple_product_copies_keep_constructed_and_retained_embeddings(tmp_path):
    source, output = tmp_path / "records.jsonl", tmp_path / "index.sqlite"
    write_records(source, ["[CH3:1][Br:2].[OH:3][CH3:4].[CH3:5][O:6][CH3:7]>>[CH3:1][O:3][CH3:4].[CH3:5][O:6][CH3:7]"])
    build_fragment_index(source, output)
    result = search_fragment_precedents(output, "COC")
    assert result["counts"]["observations"]["value"] == 1
    assert result["relationship_groups"]["constructed"]["value"] == 1
    assert result["relationship_groups"]["carried_through"]["value"] == 1
    assert {m["product_component_index"] for m in result["hits"][0]["matches"]} == {0, 1}


def test_missing_reaction_id_never_joins_an_unassigned_procedure(tmp_path):
    source, output, catalog = tmp_path / "rows.jsonl", tmp_path / "index.sqlite", tmp_path / "procedures.jsonl"
    source.write_text(json.dumps({"observation_id": "known-observation", "reaction_id": "",
                                  "reaction_smiles": "CCBr.O>>CCO"}), "utf-8")
    catalog.write_text(json.dumps({"reaction_id": "", "text": "UNRELATED PROCEDURE"}), "utf-8")
    build_fragment_index(source, output, procedure_catalog=catalog)
    result = search_fragment_precedents(output, "CCO")
    assert result["hits"][0]["procedures"] == []
    assert result["hits"][0]["procedure_match_scope"] is None
