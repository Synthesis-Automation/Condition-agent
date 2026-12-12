"""Compact route authoring preserves topology, provenance and publication gates."""

from copy import deepcopy
import base64
import json
import xml.etree.ElementTree as ET

import pytest

from app.web_api.scientific_presentation import present_conversation
from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.adapters.step_selection import SCHEMA_VERSION
from chem_coworker.scientific_workspace.answers.answer_contracts import ScientificAnswer
from chem_coworker.scientific_workspace.core.store import InvestigationStore


@pytest.fixture
def workspace(tmp_path):
    root = tmp_path / "investigation"
    InvestigationStore.create(root, objective="Compact route transport", baseline={})
    attempt = root / "turns" / "attempt"
    attempt.mkdir(parents=True)
    return ScientificWorkspace(root), attempt / "answer-draft.json"


def proposal():
    return {"target_smiles": "CC(=O)O", "routes": [{"steps": [
        {"reaction_smiles": "OCC>>CC=O"},
        {"reaction_smiles": "O=CC>>CC(=O)O"},
    ]}]}


def test_minimal_route_finalizes_without_review_or_scientific_calls_and_draws_svg(workspace):
    w, path = workspace
    request = proposal()
    original = deepcopy(request)
    draft = w.route_answer(request)
    receipt = w.finalize_answer(path, draft)
    assert receipt["answer_file"] == "answer-draft.json"
    assert request == original
    assert not w.store.events()
    saved = json.loads(path.read_text("utf-8"))
    answer = ScientificAnswer.model_validate(saved)
    assert len(answer.molecules) == 3
    assert answer.steps[1].after_step_ids == [answer.steps[0].id]
    assert answer.steps[1].reactant_ids == answer.steps[0].product_ids
    assert all(step.basis == "proposed" and not step.conditions for step in answer.steps)
    assert all(step.rationale is None and not step.literature_reactions for step in answer.steps)
    assert not answer.claims and not answer.sources
    view = present_conversation({"id": "a" * 32, "turns": [{"question": "Q", "answer": saved}]})
    structured = view["turns"][0]["structured_presentation"]
    assert structured["routes"][0]["drawing_status"] == "linear_scheme"
    assert structured["steps"][0]["reaction_smiles"] == "CCO>>CC=O"
    svg = ET.fromstring(base64.b64decode(structured["routes"][0]["image_url"].split(",", 1)[1]))
    assert svg.tag.endswith("svg")


@pytest.mark.parametrize("limit,isolation,status,total", [
    (4, None, "isolation_unassessed", None), (3, None, "over_limit", None),
    (4, 0, "within_limit", 4), (4, 1, "over_limit", 5),
])
def test_operation_budget_counts_branches_and_separate_final_isolation(workspace, limit, isolation, status, total):
    w, _ = workspace
    draft = w.route_answer({"target_smiles": "CCN", "operation_limit": limit,
                            "routes": [{"final_isolation_operations": isolation, "steps": [
                                {"reaction_smiles": "CCO>>CCBr", "operation_count": 2},
                                {"reaction_smiles": "[NH4+]>>N"},
                                {"reaction_smiles": "CCBr.N>>CCN"},
                            ]}]})
    counts = w.answer_preflight(draft)["route_operations"]["r1"]
    assert counts == {"reaction_operations": 4, "longest_reaction_branch": 3,
                      "final_isolation_operations": isolation, "total_operations": total,
                      "operation_limit": limit, "budget_status": status}
    turn = {"answer": draft, "question": "Routes"}
    view = present_conversation({"id": "a" * 32, "turns": [turn]})["turns"][0]["structured_presentation"]
    assert view["routes"][0]["operation_counts"] == counts


def test_literature_metadata_and_cautions_are_reused_without_source_drawings(workspace):
    w, path = workspace
    source = w.capture_source("Example 7: reported on an analogue, not the proposed target.",
                              url="https://example.org/paper", title="Paper", locator="Example 7")
    support = {"ref": source.artifact_ref, "locator": "Example 7", "note": "Different substrate."}
    request = proposal()
    for step in request["routes"][0]["steps"]:
        step.update(conditions="Proposed screening conditions", support=[support])
    draft = w.route_answer(request)
    w.finalize_answer(path, draft)
    saved = json.loads(path.read_text("utf-8"))
    assert len(saved["sources"]) == 1
    assert saved["sources"][0]["url"] == "https://example.org/paper"
    assert saved["sources"][0]["title"] == "Paper"
    assert saved["evidence_refs"] == [source.artifact_ref]
    assert saved["steps"][0]["conditions"][0]["basis"] == "proposed"
    assert saved["steps"][0]["limitations"] == ["Example 7: Different substrate."]
    assert not saved["steps"][0]["literature_reactions"]
    assert [event.kind for event in w.store.events()] == ["literature_source"]


def test_published_a4_keeps_condition_dependent_analogue_outcomes_on_the_source_substrates(workspace):
    w, path = workspace
    # Condensed fixture for Soni et al., pp. 1853 and 1855, on the published A4 transformation.
    source = w.capture_source(
        "KI/phosphoric acid at 110 °C gave quantitative 2-pyridone from 2-methoxypyridine. "
        "Compound A gave 40–50% B with some decomposition under NaI/acetic acid or "
        "KI/phosphoric acid at 110 °C. A gave 97% B with LiCl/pTSA in DMF at 120 °C.",
        url="https://doi.org/10.1080/00397911.2010.493262", title="Soni et al.", locator="pp. 1853–1855",
    )
    target = "CN(C)c1ncnc2c(=O)n(-c3ncccc3F)ccc12"
    lactam = "CN(C)c1ncnc2c(=O)[nH]ccc12"
    support = [
        {"ref": source.artifact_ref, "locator": "p. 1853", "analogue": {
            "substrate": "2-methoxypyridine", "conditions": "KI/phosphoric acid, 110 °C",
            "outcome": "Quantitative yield of 2-pyridone"}},
        {"ref": source.artifact_ref, "locator": "p. 1853", "analogue": {
            "substrate": "Compound A", "conditions": "NaI/acetic acid or KI/phosphoric acid, 110 °C",
            "outcome": "40–50% yield of B with some decomposition"}},
        {"ref": source.artifact_ref, "locator": "p. 1855", "analogue": {
            "substrate": "Compound A", "conditions": "LiCl/pTSA, DMF, 120 °C", "outcome": "97% yield of B"},
         "note": "Retention of the proposed substrate's C4 dimethylamino group remains untested."},
    ]
    request = {"target_smiles": target, "routes": [{"steps": [
        {"reaction_smiles": f"COc1nccc2c(N(C)C)ncnc12>>{lactam}", "support": support},
        {"reaction_smiles": f"{lactam}.Fc1cccnc1Br>>{target}"},
    ]}]}
    w.finalize_answer(path, w.route_answer(request))
    saved = json.loads(path.read_text("utf-8"))
    view = present_conversation({"id": "a" * 32, "turns": [{"question": "Q", "answer": saved}]})
    first, second = view["turns"][0]["structured_presentation"]["steps"]
    assert first["basis"] == "proposed" and not first["conditions"] and first["yield_info"] is None
    assert first["source_ids"] == ["source1", "source2"]
    assert [(s["artifact_ref"], s["locator"]) for s in saved["sources"]] == [
        (source.artifact_ref, "p. 1853"), (source.artifact_ref, "p. 1855"),
    ]
    assert len(first["limitations"]) == 3
    for note, item in zip(first["limitations"], support):
        assert all(value in note for value in item["analogue"].values())
        assert f"Soni et al., {item['locator']}" in note
    assert support[-1]["note"] in first["limitations"][-1]
    assert not second["limitations"] and not second["source_ids"]
    experiments = saved["steps"][0]["analogue_experiments"]
    assert experiments == [
        {**entry["analogue"], "source_id": key, "locator": entry["locator"], "transfer_gap": entry.get("note", "")}
        for key, entry in zip(("source1", "source1", "source2"), support, strict=True)
    ]
    assert saved["steps"][1]["analogue_experiments"] == []


def test_analogue_experiment_preserves_gap_and_requires_a_step_scoped_citation(workspace):
    w, _ = workspace
    source = w.capture_source("A different alcohol gave aldehyde.", url="https://example.org/analogue",
                              title="Alcohol oxidation", locator="Experiment 2")
    request = proposal()
    request["routes"][0]["steps"][0]["support"] = [{
        "ref": source.artifact_ref, "locator": "Experiment 2", "note": "Additional observation.",
        "analogue": {"substrate": "A different alcohol", "outcome": "Aldehyde observed",
                     "transfer_gap": "Substitution differs."},
    }]
    draft = w.route_answer(request)
    step = draft["steps"][0]
    experiment, = step["analogue_experiments"]
    assert experiment["transfer_gap"] == "Substitution differs." and experiment["conditions"] == ""
    assert "Substitution differs." in step["limitations"][0] and "Additional observation." in step["limitations"][0]
    for change in ({"source_id": "unrelated"}, {"locator": "Experiment 1"}):
        wrong = deepcopy(draft)
        wrong["steps"][0]["analogue_experiments"][0].update(change)
        with pytest.raises(ValueError, match="matching locator"):
            ScientificAnswer.model_validate(wrong)
    for change in ({"source_ids": []}, {"basis": "reported"},
                   {"yield_info": {"basis": "reported", "source_ids": ["source1"], "text": "85%", "limitations": []}}):
        wrong = deepcopy(draft)
        wrong["steps"][0].update(change)
        with pytest.raises(ValueError, match="analogue"):
            ScientificAnswer.model_validate(wrong)
    # Historical v2 drafts only carried source notes in limitations.
    del step["analogue_experiments"]
    assert ScientificAnswer.model_validate(draft).steps[0].analogue_experiments == []


@pytest.mark.parametrize("fields", [{"basis": "reported"}, {"conditions": "As published", "conditions_basis": "reported"}])
def test_analogue_alone_cannot_report_target_experiment(workspace, fields):
    w, _ = workspace
    source = w.capture_source("A different alcohol gave aldehyde.", url="https://example.org/analogue",
                              title="Alcohol oxidation", locator="Experiment 2")
    support = {"ref": source.artifact_ref, "locator": "Experiment 2",
               "analogue": {"substrate": "A different alcohol", "outcome": "Aldehyde observed"}}
    request = proposal()
    step = request["routes"][0]["steps"][0]
    step.update(support=[support], **fields)
    with pytest.raises(ValueError, match="require"):
        w.route_answer(request)


def test_route_local_branches_and_explicit_ambiguous_dependencies(workspace):
    w, _ = workspace
    request = {"target_smiles": "CCN", "routes": [{"steps": [
        {"reaction_smiles": "CCO>>CC=O"}, {"reaction_smiles": "[NH4+]>>N"},
        {"reaction_smiles": "CC=O.N>>CCN"},
    ]}, {"steps": [{"reaction_smiles": "CC=O.N>>CCN"}]}]}
    draft = w.route_answer(request)
    assert draft["steps"][2]["after_step_ids"] == ["r1_s1", "r1_s2"]
    assert draft["steps"][3]["after_step_ids"] == []
    request["routes"][0]["steps"].insert(1, {"reaction_smiles": "CC(O)O>>CC=O"})
    with pytest.raises(ValueError, match="Ambiguous intermediate"):
        w.route_answer(request)
    request["routes"][0]["steps"][-1]["after_steps"] = [2, 3]
    assert w.route_answer(request)["steps"][3]["after_step_ids"] == ["r1_s2", "r1_s3"]


def test_stereo_and_component_multiplicity_are_preserved(workspace):
    w, _ = workspace
    request = {"target_smiles": "CCN", "routes": [{"steps": [
        {"reaction_smiles": "CCO>>C[C@H](O)Cl"},
        {"reaction_smiles": "C[C@@H](O)Cl.N.N>>CCN"},
    ]}]}
    draft = w.route_answer(request)
    assert draft["steps"][1]["after_step_ids"] == []
    assert len(draft["steps"][1]["reactant_ids"]) == 3
    assert draft["steps"][1]["reactant_ids"][-1] == draft["steps"][1]["reactant_ids"][-2]


@pytest.mark.parametrize("step", [
    {"reaction_smiles": "CCO>N>CC=O"},
    {"reaction_smiles": "CCO>>"},
    {"reaction_smiles": "C1>>CC=O"},
    {"reaction_smiles": "CCO..N>>CC=O"},
    {"reaction_smiles": "CCO>>CC=O", "after_steps": [1]},
    {"reaction_smiles": "CCO>>CC=O", "basis": "reported"},
    {"reaction_smiles": "CCO>>CC=O", "conditions": "Reported", "conditions_basis": "reported"},
    {"reaction_smiles": "CCO>>CC=O", "invented_field": "reject"},
])
def test_invalid_input_or_unsupported_reported_claim_is_not_repaired(workspace, step):
    w, path = workspace
    with pytest.raises(ValueError):
        w.route_answer({"target_smiles": "CC=O", "routes": [{"steps": [step]}]})
    assert not path.exists() and not w.store.events()


def test_incomplete_route_remains_incomplete(workspace):
    w, _ = workspace
    request = proposal()
    request["routes"][0]["steps"].pop()
    draft = w.route_answer(request)
    view = present_conversation({"id": "a" * 32, "turns": [{"question": "Q", "answer": draft}]})
    assert view["turns"][0]["structured_presentation"]["routes"][0]["unreached_target_ids"]


def test_trans_chroman_route_keeps_racemate_through_publication_and_depiction(workspace):
    from rdkit import Chem
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
    from reactive_taxonomy.chemistry.molecule_components import canonical_material_side

    w, path = workspace
    absolute = "Brc1ccc2c(c1)[C@@H]1CN(Cc3ccccc3)C[C@H]1CO2"
    racemates = [
        "COC(=O)[C@@H]1CN(Cc2ccccc2)C[C@H]1c1cc(Br)ccc1OC |&1:4,15|",
        "COc1ccc(Br)cc1[C@@H]1CN(Cc2ccccc2)C[C@H]1CO |&1:9,20|",
        "OC[C@@H]1CN(Cc2ccccc2)C[C@H]1c1cc(Br)ccc1O |&1:2,13|",
        absolute + " |&1:7,18|",
    ]
    steps = [{"reaction_smiles": f"{left}>>{right}"} for left, right in zip(racemates, [*racemates[1:], absolute])]
    # A saved check of the pure trans enantiomer is not evidence for resolving its racemate.
    w.store.append("call", {"operation": "inspect_step_precedents", "execution_status": "completed",
                            "result": {"schema_version": SCHEMA_VERSION,
                                       "selection": {"precursor_smiles": absolute, "target_smiles": absolute},
                                       "precedents": [{"reaction_id": "different-material"}]}})
    draft = w.route_answer({"target_smiles": absolute, "routes": [{"steps": steps}]})
    w.finalize_answer(path, draft)
    view = present_conversation({"id": "a" * 32, "turns": [{"question": "Q", "answer": json.loads(path.read_text("utf-8"))}]})
    structured = view["turns"][0]["structured_presentation"]
    molecules = {m["smiles"]: m for m in structured["molecules"]}
    for material in racemates:
        card = molecules[canonical_material_side(material)]
        assert len(list(EnumerateStereoisomers(Chem.MolFromSmiles(card["smiles"])))) == 2
        assert b"stereoGroup" in base64.b64decode(card["image_url"].split(",")[1])
    resolution = structured["steps"][-1]
    assert resolution["reactant_ids"] != resolution["product_ids"] and not resolution["precedent_refs"]
    assert len(molecules) == 5 and molecules[absolute]["id"] in structured["target_molecule_ids"]
    assert structured["routes"][0]["drawing_status"] == "linear_scheme"
    assert b"stereoGroup" in base64.b64decode(resolution["image_url"].split(",")[1])


def test_saved_inspections_attach_and_exact_step_publication_rules_still_apply(workspace):
    w, path = workspace
    inspection = w.store.append("call", {
        "operation": "inspect_step_precedents", "execution_status": "completed",
        "result": {"schema_version": SCHEMA_VERSION,
                   "selection": {"precursor_smiles": "CCO", "target_smiles": "CC=O"},
                   "precedents": [{"reaction_id": "fixture"}]},
    })
    request = {"target_smiles": "CC=O", "routes": [{"steps": [{"reaction_smiles": "OCC>>O=CC"}]}]}
    before_events = w.store.events()
    automatic = w.route_answer(request)
    assert automatic["steps"][0]["precedent_refs"] == [inspection.artifact_ref]
    w.finalize_answer(path, automatic)
    assert w.store.events() == before_events
    request["routes"][0]["steps"][0]["support"] = [{"ref": inspection.artifact_ref, "locator": "result.precedents"}]
    draft = w.route_answer(request)
    assert draft["steps"][0]["precedent_refs"] == [inspection.artifact_ref]
    w.finalize_answer(path, draft)
    before = path.read_bytes()
    request["routes"][0]["steps"][0]["reaction_smiles"] = "CCO>>CC(=O)O"
    with pytest.raises(ValueError, match="does not match"):
        w.finalize_answer(path, w.route_answer(request))
    assert path.read_bytes() == before


@pytest.mark.parametrize("left,right", [("CCO", "CC(=O)O"), ("C[C@H](O)Cl", "CC=O")])
def test_unrelated_inspections_are_not_attached(workspace, left, right):
    w, _ = workspace
    w.store.append("call", {"operation": "inspect_step_precedents", "execution_status": "completed",
        "result": {"schema_version": SCHEMA_VERSION, "selection": {
            "precursor_smiles": left, "target_smiles": right}, "precedents": [{"reaction_id": "fixture"}]}})
    request = {"target_smiles": "CC=O", "routes": [{"steps": [{"reaction_smiles": "CCO>>CC=O"}]}]}
    assert w.route_answer(request)["steps"][0]["precedent_refs"] == []


def test_reported_steps_reuse_inspections_without_replacing_literature_support(workspace):
    w, path = workspace
    passage = "Example 1: ethanol was oxidized to acetaldehyde at 20 °C in 52% yield."
    source = w.capture_source(passage,
                              url="https://example.org/experiment", title="Fixture experiment", locator="Example 1")
    excerpt = w.record_source_excerpt(source.artifact_ref, excerpt=passage, locator="Example 1",
                                      reaction_smiles="CCO>>CC=O")
    inspection = w.store.append("call", {"operation": "inspect_step_precedents", "execution_status": "completed",
        "result": {"schema_version": SCHEMA_VERSION, "selection": {
            "precursor_smiles": "CCO", "target_smiles": "CC=O"}, "precedents": [{"reaction_id": "fixture"}]}})
    draft = w.route_answer({"target_smiles": "CC=O", "routes": [{"steps": [{
        "reaction_smiles": "OCC>>O=CC", "basis": "reported", "conditions": "20 °C",
        "conditions_basis": "reported", "yield_info": "52% yield", "yield_basis": "reported",
        "support": [{"ref": excerpt.artifact_ref, "locator": "Example 1"}],
    }]}]})
    step = draft["steps"][0]
    assert step["basis"] == "reported"
    assert step["precedent_refs"] == [inspection.artifact_ref]
    assert step["conditions"][0]["source_ids"] == ["source1"]
    assert draft["sources"][0]["artifact_ref"] == excerpt.artifact_ref
    assert step["yield_info"]["text"] == "52% yield"
    w.finalize_answer(path, draft)


@pytest.mark.parametrize("wrong_claim", ["80 degrees Celsius", "80 °C", "4% yield"])
def test_reported_route_fields_require_the_value_in_the_step_passage(workspace, wrong_claim):
    w, path = workspace
    passage = "Example 1: ethanol was oxidized. Temperature was not reported. Isolated yield: 84% yield."
    source = w.capture_source(passage + " Example 2: unrelated material, 80 °C.",
                              url="https://example.org/experiments")
    excerpt = w.record_source_excerpt(source.artifact_ref, excerpt=passage, locator="Example 1",
                                      reaction_smiles="CCO>>CC=O")
    step = {"reaction_smiles": "CCO>>CC=O", "conditions": wrong_claim, "conditions_basis": "reported",
            "support": [{"ref": excerpt.artifact_ref, "locator": "Example 1"}]}
    request = {"target_smiles": "CC=O", "routes": [{"steps": [step]}]}
    with pytest.raises(ValueError, match="exact experiment/stage"):
        w.route_answer(request)
    step["conditions_basis"] = "proposed"
    draft = w.route_answer(request)
    w.finalize_answer(path, draft)
    draft["steps"][0]["conditions"][0]["basis"] = "reported"
    with pytest.raises(ValueError, match="exact experiment/stage"):
        w.finalize_answer(path, draft)


@pytest.mark.parametrize("change", ["analogue", "stage", "mixed_experiments"])
def test_scoped_report_preserves_substrate_stage_and_experiment_identity(workspace, change):
    w, _ = workspace
    text = "Screen A: 60 °C. Screen B: 50% isolated yield."
    source = w.capture_source(text, url="https://example.org/screen")
    reaction = "CCCO>>CCC=O" if change == "analogue" else "CCO>>CC=O"
    first = w.record_source_excerpt(source.artifact_ref, excerpt="Screen A: 60 °C.", locator="Screen A",
                                    reaction_smiles=reaction)
    second = w.record_source_excerpt(source.artifact_ref, excerpt="Screen B: 50% isolated yield.", locator="Screen B",
                                     reaction_smiles=reaction)
    step = {"reaction_smiles": "CCO>>CC=O", "conditions": "60 °C", "conditions_basis": "reported",
            "support": [{"ref": first.artifact_ref, "locator": "Workup" if change == "stage" else "Screen A"}]}
    if change == "mixed_experiments":
        step.update(yield_info="50% isolated yield", yield_basis="reported")
        step["support"].append({"ref": second.artifact_ref, "locator": "Screen B"})
    with pytest.raises(ValueError, match="experiment"):
        w.route_answer({"target_smiles": "CC=O", "routes": [{"steps": [step]}]})


@pytest.mark.parametrize("passage,clip,claim,field,valid", [
    ("The assay measured 80% conversion.", "80% conversion", "80%", "yield_info", False),
    ("The compound showed 80% purity.", "80% purity", "80%", "yield_info", False),
    ("Conversion was 80%, isolated yield was 50%.", "80%, isolated yield was 50%", "80%", "yield_info", False),
    ("Conversion was 80%, isolated yield was 50%.", "isolated yield was 50%", "50%", "yield_info", True),
    ("The mixture was not heated to 80 °C.", "heated to 80 °C", "80 °C", "conditions", False),
    ("Reagent A was omitted.", "Reagent A", "Reagent A", "conditions", False),
    ("The mixture was heated to 80 °C.", "heated to 80 °C", "80 °C", "conditions", True),
])
def test_scoped_source_fields_retain_measurement_and_negation(workspace, passage, clip, claim, field, valid):
    w, output = workspace
    source = w.capture_source(passage, url="https://example.org/fixture")
    excerpt = w.record_source_excerpt(source.artifact_ref, excerpt=clip, reaction_smiles="CCO>>CC=O", locator="E1")
    basis_field = "yield_basis" if field == "yield_info" else "conditions_basis"
    step = {"reaction_smiles": "CCO>>CC=O", field: claim, basis_field: "reported",
            "support": [{"ref": excerpt.artifact_ref, "locator": "E1"}]}
    req = {"target_smiles": "CC=O", "routes": [{"steps": [step]}]}
    if valid:
        w.finalize_answer(output, w.route_answer(req))
    else:
        with pytest.raises(ValueError, match="exact experiment/stage"):
            w.route_answer(req)


def test_exact_deposited_observation_supports_only_its_stage_and_target_yield(workspace):
    w, path = workspace
    def outcome(product, value):
        return {"outcome_type": "reported_product_yield_pct", "value": value, "unit": "%",
                "raw_value": str(value), "metadata": {"product_smiles": product}}
    raw = {"reaction": {"reaction_smiles": "CCO>>CC=O"}, "conditions": {
        "stages": [{"stage_index": 1, "temperature_c": 25.0}]},
        "outcomes": [outcome("CC(=O)O", 90), outcome("CC=O", 0)]}
    record = {"observation_id": "obs-1", "source": {"raw_fields": {"source_observation": raw}}}
    event = w.store.append("call", {"operation": "get_observations", "execution_status": "completed",
                                    "result": {"records": [record]}})
    step = {"reaction_smiles": "CCO>>CC=O", "conditions": "25 °C", "conditions_basis": "reported",
            "yield_info": "0%", "yield_basis": "reported",
            "support": [{"ref": event.artifact_ref, "locator": "obs-1/stage/1"}]}
    request = {"target_smiles": "CC=O", "routes": [{"steps": [step]}]}
    w.finalize_answer(path, w.route_answer(request))
    step["yield_info"] = "90%"
    with pytest.raises(ValueError, match="Reported yield_info"):
        w.route_answer(request)


def test_automatic_inspection_does_not_enable_reported_claims(workspace):
    w, _ = workspace
    w.store.append("call", {"operation": "inspect_step_precedents", "execution_status": "completed",
        "result": {"schema_version": SCHEMA_VERSION, "selection": {
            "precursor_smiles": "CCO", "target_smiles": "CC=O"}, "precedents": [{"reaction_id": "fixture"}]}})
    for fields in ({"basis": "reported"}, {"conditions": "Invented", "conditions_basis": "reported"}):
        with pytest.raises(ValueError):
            w.route_answer({"target_smiles": "CC=O", "routes": [{"steps": [
                {"reaction_smiles": "CCO>>CC=O", **fields}]}]})


def test_failed_scientific_source_cannot_become_route_support(workspace):
    w, _ = workspace
    failure = w.store.append("call", {"operation": "analyze_molecule", "execution_status": "error"})
    request = proposal()
    request["routes"][0]["steps"][0]["support"] = [{"ref": failure.artifact_ref, "locator": "result"}]
    with pytest.raises(ValueError, match="completed recorded"):
        w.route_answer(request)


def test_route_input_help_is_available_without_loading_full_answer_schema(workspace):
    w, _ = workspace
    help_entries = w.help(["route_answer", "inspect_artifact"])
    assert help_entries[0]["input_schema"]["properties"]["schema_version"]["const"] == "route_answer_input.v1"
    assert "inspect_artifact" in help_entries[1]["example"]
