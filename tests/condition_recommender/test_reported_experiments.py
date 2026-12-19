"""Observation-level reporting preserves graph, stage, assay and lookup scope."""

import json
import sqlite3
from contextlib import closing

import pytest

from condition_recommender.fragment_index import build_fragment_index
from condition_recommender.conversion.references import publication_url
from condition_recommender.processed_catalog import ProcessedCatalog, build_processed_catalog
from condition_recommender.reported_experiments import inspect_reported_observation, lookup_reported_experiments


REACTION = "O.CCBr>>CCO"


def source_record(obs_id, *, reaction=REACTION, outcomes=(), conditions=None):
    return {
        "observation_id": obs_id, "reaction_id": "shared-reaction", "reaction_smiles": reaction,
        "reference_id": "ref", "reference_identity": {"raw_reference": "Original experiment"},
        "source_dataset": "literature_reaction_dataset", "index_eligibility": "review",
        "source": {
            "raw_fields": {"source_observation": {
                "observation_id": obs_id, "reaction": {"reaction_smiles": reaction},
                "source": {"source_record_id": obs_id}, "outcomes": outcomes,
                "conditions": conditions or {}, "raw_fields": {"notes": "Source note at " + obs_id},
            }},
        },
        "yield_pct": 99, "outcome_status": "usable",
    }


def catalog(tmp_path, rows):
    path = tmp_path / "source.jsonl"
    path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf8")
    database = tmp_path / "experiments.sqlite"
    build_processed_catalog(path, database, include_local_cores=False)
    return database


def assay(raw, target="CCO"):
    return {"outcome_type": "reported_product_yield_pct", "unit": "percent", "raw_value": str(raw),
            "value": raw if isinstance(raw, (float, int)) else None, "source_field": "assay",
            "metadata": {"product_smiles": target, "measurement_basis": "isolated"}}


def material(key, stage=1):
    return {"component_key": key, "introduced_in_stage": stage, "source_role_hint": "reagent",
            "identifiers": [{"identifier_type": "name", "value": key, "source_field": "material"}]}


def test_exact_membership_requires_consistent_graph_identity_and_assay():
    row = source_record("x", outcomes=[assay(70, "CCCl"), assay(0)])
    result = inspect_reported_observation(row, {}, reaction_smiles="CCBr.O>CC>OCC")
    assert result.yield_pct == 0 and result.observation_id == "x"
    with pytest.raises(ValueError, match="exact materials"):
        inspect_reported_observation(row, {}, reaction_smiles="CCCl.O>>CCO")
    row["source"]["raw_fields"]["source_observation"]["observation_id"] = "y"
    with pytest.raises(ValueError, match="exact materials"):
        inspect_reported_observation(row, {}, reaction_smiles=REACTION)


def test_source_occurrences_survive_rank_exclusion_and_preserve_target_specific_assays(tmp_path):
    values = {"zero": ([assay(87, "CCCl"), assay(0)], "measured", 0),
              "trace": ([assay("trace")], "trace", None),
              "contradiction": ([assay(10), assay(90)], "unusable", None),
              "unknown": ([], "unreported", None)}
    db = catalog(tmp_path, [source_record(k, outcomes=rows) for k, (rows, _, _) in values.items()])
    result = lookup_reported_experiments("[CH3:2]CBr.O>CC>CCO", db)
    assert result.status == "found" and result.lookup_complete and not result.truncated
    assert len(result.records) == 4
    for record in result.records:
        rows, status, yield_pct = values[record.observation_id]
        assert (record.outcome_status, record.yield_pct) == (status, yield_pct)
        assert record.reported_outcomes == tuple(rows)
        assert record.source_notes == "Source note at " + record.observation_id
        assert record.reference["raw_reference"] == "Original experiment"
        assert record.source_locator["source_record_id"] == record.observation_id
    assert "isolated" in next(r for r in result.records if r.observation_id == "zero").measurement_bases
    capped = lookup_reported_experiments(REACTION, db, limit=2)
    assert capped.status == "found" and capped.truncated and not capped.lookup_complete and len(capped.records) == 2


def test_exact_lookup_checks_all_partners_stereo_and_occurrences(tmp_path):
    stereo = "CC(=O)CCl>>C[C@H](O)CCl"
    db = catalog(tmp_path, [source_record("mapped"), source_record("stereo", reaction=stereo)])
    assert lookup_reported_experiments(stereo, db).records[0].observation_id == "stereo"
    for query in (stereo.replace("@", "@@"), stereo.replace("[C@H]", "C"), "CCBr>>CCO", "O.O.CCBr>>CCO"):
        found = lookup_reported_experiments(query, db)
        assert found.status == "not_found" and found.lookup_complete and not found.records
    assert lookup_reported_experiments("CCBr>>", db).status == "invalid_query"
    assert lookup_reported_experiments(REACTION, tmp_path / "missing.sqlite").status == "unavailable"
    with pytest.raises(ValueError, match="limit"):
        lookup_reported_experiments(REACTION, db, limit=0)


def test_enhanced_stereo_lookup_verifies_source_materials_and_assays(tmp_path):
    absolute = "C[C@H](F)Cl"
    racemate, relative = absolute + " |&1:1|", absolute + " |o1:1|"
    def step(product):
        return f"CC>>{product}"

    richer = source_record("original-and", reaction=step(absolute),
                           outcomes=[assay(98, absolute), assay(19, racemate)])
    richer["source"]["raw_fields"]["source_observation"]["reaction"]["source_labels"] = {
        "products": [{"smiles": racemate}]}
    conflict = source_record("conflicting-groups", reaction=step(relative))
    conflict["source"]["raw_fields"]["source_observation"]["raw_fields"]["product_smiles"] = racemate
    rows = [richer, conflict, source_record("absolute", reaction=step(absolute)),
            source_record("relative-or", reaction=step(relative)),
            source_record("extra-product", reaction=step(absolute + ".O |&1:1|"))]
    db = catalog(tmp_path, rows)
    for product, expected in ((absolute, "absolute"), (racemate, "original-and"), (relative, "relative-or")):
        found = lookup_reported_experiments(step(product), db)
        assert [r.observation_id for r in found.records] == [expected]
        if product == racemate:
            assert found.records[0].yield_pct == 19 and "NONMATCHING_MEASUREMENT_PRODUCT" in found.records[0].warnings
            assert found.records[0].reaction_smiles == step(racemate)
        if product != absolute:
            assert not found.lookup_complete and "enhanced_stereo_partial" in found.scope
    with_extra = lookup_reported_experiments(step("O." + absolute + " |&1:2|"), db)
    assert [r.observation_id for r in with_extra.records] == ["extra-product"]
    assert lookup_reported_experiments(step(absolute + " |&1:99|"), db).status == "invalid_query"
    assert lookup_reported_experiments(step(racemate.replace("@", "@@")), db).status == "incomplete"


def test_multistage_source_preserves_explicit_and_unassigned_fields(tmp_path):
    flat = source_record("flat", conditions={
        "declared_stage_count": 6, "components": [material("base")],
        "stages": [{"stage_index": 1, "component_keys": ["base"], "temperature_c": 0,
                    "provenance": {"source": "top_level_columns"}}],
    })
    staged = source_record("documented", conditions={
        "declared_stage_count": 6, "procedure_text": "Two documented additions.",
        "declared_absences": ["ligand"],
        "components": [material("catalyst"), material("solvent"), material("base", 4)],
        "stages": [{"stage_index": 2, "component_keys": ["catalyst"], "time_h": 0.5,
                    "source_text": "Stage 2. Charge catalyst.", "provenance": {"illumination": "white LEDs"}}],
    })
    db = catalog(tmp_path, [flat, staged])
    by_id = {r.observation_id: r for r in lookup_reported_experiments(REACTION, db).records}
    flat = by_id["flat"]
    assert flat.declared_stage_count == 6 and flat.stages == ()
    assert flat.components[0].stage_index is None and flat.unassigned_conditions == {"temperature_c": 0}
    assert {"stage_details", "ingredient_stage_assignments", "procedure"} <= set(flat.missing_fields)
    staged = by_id["documented"]
    assert staged.procedure_text == "Two documented additions."
    assert staged.declared_absences == ("ligand",) and staged.stages[0]["illumination"] == "white LEDs"
    assert {c.name: c.stage_index for c in staged.components} == {"base": 4, "catalyst": 2, "solvent": None}
    assert "stage_details" in staged.missing_fields and "time_h" not in staged.missing_fields


def test_mismatched_original_never_attaches_another_runs_conditions_or_outcome(tmp_path):
    good = source_record("good", outcomes=[assay(42)])
    wrong = source_record("bad", outcomes=[assay(90)])
    wrong["source"]["raw_fields"]["source_observation"]["reaction"]["reaction_smiles"] = "CCBr>>CCC"
    different_run = source_record("different-run")
    different_run["source"]["raw_fields"]["source_observation"]["observation_id"] = "other"
    db = catalog(tmp_path, [good, wrong, different_run])
    result = lookup_reported_experiments(REACTION, db)
    assert [r.observation_id for r in result.records] == ["good"] and not result.lookup_complete


def test_legacy_records_with_only_recipe_fields_dont_invent_stages_or_assay_attribution(tmp_path):
    legacy = source_record("legacy")
    legacy["source"] = {"stages": "2"}
    legacy["resolved_recipe"] = {"solvents": [{"raw_identifier": "water", "source_role_hint": "solvent"}],
                                 "stages": [{"stage_index": 1, "temperature_c": 35}]}
    single_assay = {**legacy, "source_dataset": "single_assay_dataset", "observation_id": "historical"}
    db = catalog(tmp_path, [legacy, single_assay])
    results = {r.observation_id: r for r in lookup_reported_experiments(REACTION, db).records}
    legacy = results["legacy"]
    assert legacy.stages == () and legacy.components[0].stage_index is None
    assert legacy.unassigned_conditions == {"temperature_c": 35} and legacy.declared_stage_count == 2
    assert legacy.yield_pct is None and legacy.outcome_status == "unreported"
    assert results["historical"].yield_pct == 99


def test_individual_ions_do_not_acquire_registry_counterions_or_metal_labels(tmp_path):
    row = source_record("split")
    components = [
        {"raw_identifier": raw, "identifier_type": "smiles", "canonical_name": name}
        for raw, name in (("[BH4-]", "lithium borohydride"), ("[Na+]", "sodium metal"),
                          ("[Na+].[BH4-]", "sodium borohydride"), ("CO", "methanol"))
    ]
    row["source"] = {"condition_component_inputs": components}
    db = catalog(tmp_path, [row])
    item, = lookup_reported_experiments(REACTION, db).records
    assert [c.name for c in item.components] == ["[BH4-]", "[Na+]", "sodium borohydride", "methanol"]
    assert [c.name_basis for c in item.components] == ["raw_identifier"] * 2 + ["registry"] * 2
    assert "CHARGED_COMPONENT_REGISTRY_NAME_WITHHELD" in item.warnings


def test_source_named_ion_keeps_its_label(tmp_path):
    row = source_record("named")
    row["source"] = {"condition_component_inputs": [{
        "raw_identifier": "[Li+]", "canonical_name": "Lithium metal",
        "provenance": {"source_identifier_type": "smiles",
                       "source_identifiers": [{"identifier_type": "name", "value": "lithium ion"}]},
    }]}
    item, = lookup_reported_experiments(REACTION, catalog(tmp_path, [row])).records
    component, = item.components
    assert (component.name, component.name_basis, component.raw_identifier) == ("lithium ion", "source", "[Li+]")
    assert "CHARGED_COMPONENT_REGISTRY_NAME_WITHHELD" not in item.warnings


def test_legacy_common_product_scan_is_independent_of_display_limit(tmp_path):
    source = tmp_path / "source.jsonl"
    # Five earlier observations of the same product use different precursors.
    rows = [source_record(str(i), reaction="O.CCCl>>CCO") for i in range(5)]
    db = catalog(tmp_path, [*rows, source_record("exact", outcomes=[assay(71)])])
    with closing(sqlite3.connect(db)) as connection:
        metadata = json.loads(connection.execute("SELECT payload FROM metadata").fetchone()[0])
        metadata["schema_version"] = "processed_evidence_catalog.v2"
        connection.execute("UPDATE metadata SET payload=?", (json.dumps(metadata),))
        connection.execute("DROP TABLE experiment_lookup")
        connection.commit()
    fragment = tmp_path / "fragment.sqlite"
    build_fragment_index(source, fragment, evidence_catalog=db)
    direct = ProcessedCatalog(db).experiment_candidates(REACTION, fragment_index=fragment, limit=1)
    assert not direct.records and direct.truncated and not direct.lookup_complete
    report = lookup_reported_experiments(REACTION, db, fragment_index=fragment, limit=1)
    assert report.lookup_complete and not report.truncated and report.candidates_examined == 6
    assert [(r.observation_id, r.yield_pct) for r in report.records] == [("exact", 71)]


@pytest.mark.parametrize("reaction", [
    "O.CCBr>>CCO trailing name", "O.CCBr>>CCO\nfoo", "O.CCBr>O..N>CCO", "O.CCBr>* >CCO",
    "O.CCBr>>CC*", "O.CCBr>>CCO |$a;b;c$|", "O.CCBr>O>CC~O", "O.CCBr.>>CCO", None,
])
def test_ambiguous_or_malformed_input_cannot_be_a_lookup_miss(reaction):
    result = lookup_reported_experiments(reaction, None)
    assert result.status == "invalid_query" and not result.lookup_complete


def test_direct_mapping_conflict_keeps_outcome_but_withholds_transfer(tmp_path):
    reaction = "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]"
    row = source_record("conflict", reaction=reaction, outcomes=[assay(0, "CCC=O")])
    row.update(admission_tier="review", admission_reasons=["ambiguous_mapping"])
    row["reference_identity"] = {"reference_id": "ref", "patent_number": "US05888941"}
    db = catalog(tmp_path, [row])
    result = lookup_reported_experiments(reaction, db)
    assert result.schema_version == "reported_experiments.v2"
    assert "SUPPLIED_MAPPING_CONFLICT" in result.query_warnings
    observation, = result.records
    assert observation.source_transfer_blocked
    assert {"SOURCE_EVIDENCE_REQUIRES_REVIEW", "SUPPLIED_MAPPING_CONFLICT"} <= set(observation.warnings)
    assert observation.admission_tier == "review" and observation.admission_reasons == ("ambiguous_mapping",)
    assert observation.source_url == "https://patents.google.com/patent/US5888941A/en"
    assert observation.yield_pct == 0 and observation.outcome_status == "measured"
    plain = lookup_reported_experiments("CCCO>>CCC=O", db)
    assert plain.records == result.records and not plain.query_warnings


def test_publication_links_preserve_kind_and_escape_identifier():
    assert publication_url(doi="10.5555/a?b#c") == "https://doi.org/10.5555/a%3Fb%23c"
    assert publication_url(patent_number="US06441006B2") == "https://patents.google.com/patent/US6441006B2/en"
    assert publication_url(patent_number="EP0012345A1") == "https://patents.google.com/patent/EP0012345A1/en"
    for bad in ("US7000000", "US7000000B2/extra", "US", "javascript:alert(1)"):
        assert publication_url(patent_number=bad) is None
    assert publication_url(doi="https://invalid.test/") is None


def test_conflicting_reference_never_borrows_a_publication(tmp_path):
    first, second, third = (source_record(name) for name in ("first", "second", "third"))
    first["reference_identity"] = {"reference_id": "ref", "doi": "10.1234/first"}
    second["reference_identity"] = {"reference_id": "ref", "doi": "10.1234/other"}
    third["reference_identity"] = {"reference_id": "different", "doi": "10.1234/first"}
    db = catalog(tmp_path, [first, second, third])
    ok, *conflicts = lookup_reported_experiments(REACTION, db).records
    assert ok.source_url == "https://doi.org/10.1234/first"
    assert len(conflicts) == 2
    for row in conflicts:
        assert not row.reference and row.source_url is None
        assert "CONFLICTING_REFERENCE_IDENTITY" in row.warnings


@pytest.mark.parametrize("corruption", ["missing", "payload", "link", "identity"])
def test_legacy_damaged_candidate_can_never_prove_absence(tmp_path, corruption):
    db = catalog(tmp_path, [source_record("exact")])
    with closing(sqlite3.connect(db)) as conn:
        metadata = json.loads(conn.execute("SELECT payload FROM metadata").fetchone()[0])
        metadata["schema_version"] = "processed_evidence_catalog.v2"
        conn.execute("UPDATE metadata SET payload=?", (json.dumps(metadata),))
        conn.commit()
    fragment = tmp_path / "fragment.sqlite"
    build_fragment_index(tmp_path / "source.jsonl", fragment, evidence_catalog=db)
    with closing(sqlite3.connect(fragment)) as conn:
        conn.execute({
            "missing": "DELETE FROM observations",
            "payload": "UPDATE observations SET payload=x'00'",
            "link": "UPDATE observations SET reference_id='wrong'",
            "identity": "UPDATE observations SET reaction_id='wrong'",
        }[corruption])
        conn.commit()
    result = lookup_reported_experiments(REACTION, db, fragment_index=fragment)
    assert result.status == "incomplete" and not result.lookup_complete and not result.records


def test_legacy_absent_optional_ids_survive_both_null_and_empty_encodings(tmp_path):
    records = [source_record(name) for name in ("absent", "null", "empty")]
    for key in ("reference_id", "reaction_id"):
        records[0].pop(key)
        records[1][key] = None
        records[2][key] = ""
    for row in records:
        row.pop("reference_identity")
    db = catalog(tmp_path, records)
    with closing(sqlite3.connect(db)) as conn:
        metadata = json.loads(conn.execute("SELECT payload FROM metadata").fetchone()[0])
        metadata["schema_version"] = "processed_evidence_catalog.v2"
        conn.execute("UPDATE metadata SET payload=?", (json.dumps(metadata),))
        conn.commit()
    fragment = tmp_path / "fragment.sqlite"
    build_fragment_index(tmp_path / "source.jsonl", fragment, evidence_catalog=db)
    result = lookup_reported_experiments(REACTION, db, fragment_index=fragment)
    assert result.lookup_complete
    assert {row.observation_id for row in result.records} == {"absent", "null", "empty"}
    assert all(not row.source_url for row in result.records)


def test_hydrated_observation_id_must_match_the_index(tmp_path):
    db = catalog(tmp_path, [source_record("first"), source_record("other")])
    with closing(sqlite3.connect(db)) as conn:
        conn.execute("UPDATE observations SET payload=(SELECT payload FROM observations WHERE id='other') "
                     "WHERE id='first'")
        conn.commit()
    lookup = lookup_reported_experiments(REACTION, db)
    assert lookup.status == "unavailable" and not lookup.records
