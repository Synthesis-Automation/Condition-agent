"""Offline coverage, review evidence and changes in a frozen material catalog."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path

import pytest

from reagent_poc.breadth import POLICY, BreadthPolicy, build_breadth
from reagent_poc.enrich import CatalogStore, export_breadth
from reagent_poc.pipeline import compile_catalog
from reagent_poc.references import MFCD_SCHEMA, SCHEMA, load_references
from reagent_poc.role_coverage import build_role_coverage
from reagent_poc.workbench import ReviewBoard


def _row(
    label: str, uses: int = 1, parents: int = 1, field: str = "reagent", **ids: str
) -> dict:
    if label:
        ids["name"] = label
    return {
        "scope": "test", "corpus": "test", "role": field,
        "occurrences": uses, "parents": parents, "examples": ["a:1"],
        "identifiers": [{"identifier_type": k, "value": v} for k, v in ids.items()],
    }


def _board(root: Path, *rows: dict) -> ReviewBoard:
    scopes = {r["scope"] for r in rows}
    demand = {
        "schema_version": "reagent_demand.v1",
        "sources": {
            s: {"occurrences": sum(r["occurrences"] for r in rows if r["scope"] == s)}
            for s in sorted(scopes)
        },
        "rows": list(rows),
    }
    return CatalogStore(root).publish(compile_catalog(demand, portfolio=root / "absent"))


def _ref(**values: str) -> dict:
    return {
        "schema_version": SCHEMA, "source": "fixture", "record_id": "one",
        "url": "https://example.org/one", "as_of": "2025-08-03",
        "query_cas": "64-17-5", "name": "Ethanol", "smiles": "OCC", "formula": "C2H6O",
        **values,
    }


def _write(path: Path, *records: dict) -> Path:
    path.write_text("".join(json.dumps(r) + "\n" for r in records), encoding="utf-8")
    return path


def _mdl(code: str, **values: str) -> dict:
    record = _ref(schema_version=MFCD_SCHEMA, query_mfcd=code, **values)
    record.pop("query_cas")
    return record


def test_role_diagnostic_keeps_whole_identities_and_reports_competing_roles(
    tmp_path: Path,
) -> None:
    board = _board(
        tmp_path,
        _row("", 14, cas="121-44-8"),
        _row("", 11, cas="121-44-8", field="Base"),
        _row("", 7, cas="564483-18-7", field="catalyst"),
        _row("", 2, cas="148893-10-1", field="Coupling Reagent"),
        _row("", 1, cas="7440-06-4", field="catalyst"),
        _row("unknown input", 3, field="reagent"),
        _row("", 9, cas="121-44-8", field="solvent"),
    )
    initial = build_breadth(board)
    assert "role_coverage" not in initial
    result = build_breadth(board, roles=True)
    check = result.pop("role_coverage")
    assert result == initial
    assert check["schema_version"] == "reagent_role_coverage.v1"
    assert check["source_field"] == "reported_input"
    assert check["definition_id"] and check["vocabulary_id"]
    assert len(check["definitions_sha256"]) == 64
    assert check["all"]["uses"] == {
        "eligible": 38, "complete": 34, "assigned": 13, "sole_supported": 2,
        "selected_by_hint": 11, "ambiguous": 14, "conflicting": 7,
    }
    assert check["all"]["groups"] == {
        "eligible": 6, "complete": 4, "assigned": 2, "sole_supported": 1,
        "selected_by_hint": 1, "ambiguous": 1, "conflicting": 1,
    }
    generic, base, ligand, coupling = check["decisions"]
    assert generic["substance_id"] == base["substance_id"] == "cas:121-44-8"
    assert generic["status"] == "ambiguous" and generic["primary_role"] is None
    assert generic["warnings"] == ["MULTIPLE_POSSIBLE_ROLES"]
    assert {r["role_id"] for r in generic["possible_roles"]} == {"base", "solvent"}
    assert base["status"] == "selected_by_hint" and base["primary_role"] == "base"
    assert "source_role_hint_match" in base["possible_roles"][0]["evidence"]
    assert ligand["status"] == "conflicting" and ligand["primary_role"] is None
    assert ligand["warnings"] == ["SOURCE_ROLE_CONFLICT"]
    assert ligand["possible_roles"][0]["role_id"] == "ligand"
    assert coupling["hint"] == "coupling_reagent"
    assert coupling["primary_role"] == "condensation_agent"
    assert coupling["primary_confidence"] == coupling["possible_roles"][0]["confidence"]
    assert sum(r["uses"]["eligible"] for r in check["fields"]) == 38
    assert json.loads(json.dumps(check)) == check


def test_role_coverage_includes_rare_inputs_but_never_promotes_a_partial_claim(
    tmp_path: Path,
) -> None:
    board = _board(
        tmp_path, _row("", 200, cas="64-17-5"),
        _row("", 1, cas="121-44-8"),
        _row("unverified local name", 3, cas="121-44-8"),
        _row("", 1, cas="7440-06-4", field="catalyst"),
    )
    result = build_breadth(board, roles=True)
    assert result["core"]["complete"] == 200
    choices = result["role_coverage"]
    assert choices["all"]["uses"]["eligible"] == 205
    assert choices["all"]["uses"]["complete"] == 201
    assert choices["all"]["uses"]["ambiguous"] == 1
    assert choices["decisions"][-1]["identifiers"] == [
        {"identifier_type": "cas", "value": "121-44-8"}
    ]
    assert choices["fields"][0]["groups"]["eligible"] == 1
    assert choices["fields"][0]["groups"]["complete"] == 0
    replay = build_breadth(board, previous=result, roles=True)
    assert replay["role_coverage"] == choices
    assert replay["changes"]["unchanged"] == ["cas:7440-06-4"]


def test_role_diagnostic_never_uses_an_unresolved_id_or_stale_capability() -> None:
    group = {
        "group_id": "input", "field": "base", "roles": ["base"], "gap": "",
        "scope": "test", "corpus": "test",
    }
    for sid in ("cas:121-44-8", "unresolved"):
        with pytest.raises(ValueError, match="Role evidence differs"):
            build_role_coverage([{**group, "substance_id": sid}])


def test_role_only_export_can_have_no_eligible_claims(tmp_path: Path) -> None:
    board = _board(tmp_path, _row("", 1, cas="64-17-5", field="solvent"))
    path = tmp_path / "empty.json"
    result = export_breadth(board, output=path, roles=True)
    assert "record_roles" not in result
    data = json.loads(path.read_text(encoding="utf-8"))["role_coverage"]
    assert data["decisions"] == data["fields"] == []
    assert result["role_coverage"] == data["all"]
    assert not any(data["all"]["uses"].values())


def test_mixed_reference_keys_retain_conflicts_and_unregistered_codes(tmp_path: Path) -> None:
    # Pyridine and piperazine differ by one nitrogen atom and by bond orders.
    code = "MFCD00011732"
    unknown = "MFCD99999999"
    pyridine = dict(name="Pyridine", smiles="c1ccncc1", formula="C5H5N")
    path = _write(
        tmp_path / "mixed.jsonl", _ref(query_cas="110-86-1", **pyridine),
        _mdl(code, **pyridine), _mdl(unknown, **pyridine),
        _mdl(code, record_id="two", name="Piperazine", smiles="N1CCNCC1", formula="C4H10N2"),
    )
    refs = load_references(path)
    assert refs[unknown][0]["comparison"] == "check_mfcd"
    assert [ref["comparison"] for ref in refs[code]] == ["agrees", "different_mfcd"]
    assert refs[code][-1]["registered_id"] == "cas:110-86-1"
    assert refs[code][-1]["graph_id"] == "cas:110-85-0"
    board = _board(
        tmp_path, _row("Pyridine", 4, mfcd=code.lower()), _row("Pyridine", 2, mfcd=unknown),
        _row("Pyridine", 3, mfcd="MFCD00005953"),
    )
    initial = build_breadth(board)
    report = build_breadth(board, references=path, previous=initial)
    assert report["all"] == initial["all"]
    assert report["all"]["complete"] == 4
    assert report["reference_audit"]["complete_uses_to_check"] == 4
    assert len(report["reference_audit"]["checks"][0]["references"]) == 3
    assert len(report["changes"]["changed"]) == 1
    conflict, unconfirmed = (t["groups"][0] for t in report["tasks"])
    assert conflict["status"] == "conflict" and not conflict["references"]
    assert unconfirmed["status"] == "review" and not unconfirmed["substance_id"]
    assert unconfirmed["references"] == refs[unknown]
    assert unconfirmed["unconfirmed"] == ["mfcd"]


@pytest.mark.parametrize("patch", [
    {"query_mfcd": "mfcd00011732"}, {"query_mfcd": "MFCD1234567"},
    {"query_mfcd": "MFCD0001173０"}, {"query_cas": "110-86-1"},
    {"schema_version": SCHEMA}, {"schema_version": []},
    {"url": "https://example.org:invalid/"}, {"url": "https://example.org:0/"},
])
def test_mdl_reference_requires_one_typed_key(tmp_path: Path, patch: dict) -> None:
    path = _write(tmp_path / "invalid.jsonl", dict(_mdl("MFCD00011732"), **patch))
    with pytest.raises(ValueError, match="invalid reference"):
        load_references(path)


def test_select_each_field_with_ties_and_repeated_parents(tmp_path: Path) -> None:
    report = build_breadth(_board(
        tmp_path, _row("a_test", 80), *(_row(f"b_test_{i}", 5) for i in range(4)),
        _row("c_test", 900, 1, "ligand"), _row("d_test", 60, 9, "ligand"),
        _row("used_ten", 40, 10, "ligand"), _row("water", 2, 1, "Solvent"),
        _row("e_test", 4, 1, "Unspecified"), _row("f_test", 3, 1, ""),
    ))
    assert report["all"]["groups"] == 8
    assert report["all"]["uses"] == 1100
    assert report["core"]["uses"] == 1040
    assert report["core"]["groups"] == 7
    assert report["excluded_uses"] == {"solvent": 2, "unspecified": 7}
    assert [r["cutoff"] for r in report["fields"]] == [900, 5]
    assert report["task_counts"] == {"identity": 7}
    assert {t["groups"][0]["label"] for t in report["tasks"]} == {
        "a_test", "b_test_0", "b_test_1", "b_test_2", "b_test_3", "c_test", "used_ten"
    }


def test_group_only_resolved_whole_ids_and_keep_forms_separate(tmp_path: Path) -> None:
    board = _board(
        tmp_path, _row("Platinum", 10, cas="7440-06-4"),
        _row("", 10, 1, "catalyst", cas="7440-06-4"),
        _row("", 10, cas="158923-11-6"), _row("", 10, cas="9012-76-4"),
        _row("Pd/C", 10), _row("EtOH", 10),
    )
    report = build_breadth(board)
    assert report["all"] == {
        "groups": 6, "uses": 60, "resolved": 50, "graph": 30, "complete": 10,
        "form_evidence": 20, "form_only": 10,
        "form_component_uses": 0, "form_conflict_uses": 0,
    }
    assert report["task_counts"] == dict(identity=1, role=1, structure=1, structure_and_role=1)
    first = report["tasks"][0]
    assert first["task_id"] == "cas:7440-06-4"
    assert first["uses"] == 20
    assert len(first["groups"]) == 2
    forms = [g for t in report["tasks"] for g in t["groups"] if g.get("reported_form")]
    assert {g["reported_form"]["kind"] for g in forms} == {"supported_catalyst", "polymer"}
    assert all("candidate_only" not in g for g in forms)


def test_source_form_evidence_cannot_become_whole_material_credit(tmp_path: Path) -> None:
    def solution(code: str, uses: int) -> dict:
        return dict(
            _row("NaOH(aq.)", uses, mfcd=code),
            scope="expanded-conditions", corpus="hitea",
        )

    board = _board(
        tmp_path, solution("MFCD00003548", 5), solution("MFCD00010960", 3),
        _row("NaOH(aq.)", 2, mfcd="MFCD00003548"),
    )
    report = build_breadth(board)
    assert report["all"] == {
        "groups": 3, "uses": 10, "resolved": 0, "graph": 0, "complete": 0,
        "form_evidence": 8, "form_only": 8,
        "form_component_uses": 5, "form_conflict_uses": 3,
    }
    assert report["task_counts"] == {"identity": 3}
    confirmed, conflict, unrelated = [task["groups"][0] for task in report["tasks"]]
    assert confirmed["status"] == "review" and "candidate_only" not in confirmed
    assert conflict["status"] == "conflict" and "candidate_only" not in conflict
    assert "reported_form" not in unrelated
    assert build_breadth(board, previous=report)["changes"]["unchanged"] == [
        task["task_id"] for task in report["tasks"]
    ]


def test_shared_graph_retains_other_stereoisomers_outside_demand(tmp_path: Path) -> None:
    board = _board(tmp_path, _row("", 14, cas="98327-87-8"))
    ref = _ref(query_cas="76189-55-4", name="(R)-BINAP", smiles="", formula="C44H32P2")
    path = _write(tmp_path / "axial.jsonl", ref)
    report = build_breadth(board, references=path)
    task, = report["tasks"]
    group, = task["groups"]
    assert group["graph_status"] == "ambiguous_graph"
    assert not group["references"] and not report["reference_audit"]["groups"]
    assert report["all"]["resolved"] == 14 and not report["all"]["graph"]
    rivals = {v["cas"]: v for v in group["shared_graph"]}
    assert set(rivals) == {"76189-55-4", "76189-56-5"}
    assert all(v["primary_graph"] for v in rivals.values())
    assert not rivals["76189-56-5"]["references"]
    assert rivals["76189-55-4"]["references"][0]["comparison"] == "missing_graph"
    _write(path, dict(ref, as_of="2025-08-05"))
    replay = build_breadth(board, references=path, previous=report)
    assert replay["changes"]["unchanged"] == [task["task_id"]]
    changed = build_breadth(board, previous=report)
    assert changed["changes"]["changed"] == [task["task_id"]]
    group["shared_graph"] = [{"references": [None]}]
    with pytest.raises(ValueError, match="previous task"):
        build_breadth(board, references=path, previous=report)


def test_partial_pair_safe_leads_exclude_conflicts_and_fragments(tmp_path: Path) -> None:
    board = _board(
        tmp_path, _row("unverified_1", smiles="CCO"),
        _row("EtOH", smiles="CO"), _row("unverified_2", smiles="[K+]"),
        _row("unverified_3", smiles="O=C([O-])[O-]"),
        _row("unverified_4", unsupported="CCO"),
    )
    report = build_breadth(board)
    assert report["all"]["resolved"] == 0
    assert report["candidate_groups"] == 1
    groups = {g["label"]: g for t in report["tasks"] for g in t["groups"]}
    hit = groups["unverified_1"]
    assert hit["status"] == "review"
    assert hit["candidate_only"] == "cas:64-17-5"
    assert hit["supported_by"] == ["smiles"]
    assert hit["unconfirmed"] == ["name"]
    assert not hit["substance_id"] and not hit["roles"]
    assert groups["EtOH"]["status"] == "conflict"


def test_reference_search_returns_every_hit_with_no_promotion(tmp_path: Path) -> None:
    records = [
        _ref(record_id="a"), _ref(record_id="b", smiles="CCO", formula="CH4"),
        _ref(record_id="c", smiles="CO", formula="CH4O"),
        _ref(record_id="d", smiles="CCO broken"), _ref(record_id="e", smiles=""),
        _ref(record_id="f", smiles="[Na+]", formula=""), _ref(record_id="g", smiles="*", formula=""),
        _ref(query_cas="67-56-1", record_id="a"),
    ]
    path = _write(tmp_path / "references.jsonl", *reversed(records))
    hits = load_references(path)
    assert [r["comparison"] for r in hits["64-17-5"]] == [
        "agrees", "formula_mismatch", "different_cas", "invalid_graph",
        "missing_graph", "incomplete_graph", "incomplete_graph",
    ]
    assert hits["64-17-5"][0]["graph_id"] == "cas:64-17-5"
    assert hits["67-56-1"][0]["comparison"] == "different_cas"
    board = _board(tmp_path, _row("unsupported_name", cas="64-17-5"))
    report = build_breadth(board, references=path)
    assert report["with_reference"] == 1
    group = report["tasks"][0]["groups"][0]
    assert group["references"] == hits["64-17-5"]
    assert group["status"] == "review"
    assert report["all"]["resolved"] == 0
    assert CatalogStore(tmp_path).current().revision == board.revision
    assert group["candidate_only"] == "cas:64-17-5"


def test_reference_audit_retains_adverse_results_for_complete_groups(tmp_path: Path) -> None:
    board = _board(tmp_path, _row("EtOH"), _row("", 2, field="catalyst", cas="64-17-5"))
    path = _write(tmp_path / "search.jsonl", _ref())
    matched = build_breadth(board, references=path)
    assert matched["reference_audit"]["distinct_results"] == {"agrees": 1}
    assert not matched["reference_audit"]["checks"]
    _write(path, _ref(), _ref(record_id="two", smiles="CO", formula="CH4O"))
    report = build_breadth(board, references=path, previous=matched)
    audit = report["reference_audit"]
    assert audit["distinct_results"] == {"agrees": 1, "different_cas": 1}
    assert audit["graph_differences"] == {"atom_counts": 1}
    assert audit["complete_groups_to_check"] == 2 and audit["complete_uses_to_check"] == 3
    assert {g["field"] for g in audit["checks"]} == {"reagent", "catalyst"}
    assert report["all"]["complete"] == 3 and not report["tasks"]
    assert report["all"] == matched["all"]


@pytest.mark.parametrize("number,reference,excess_registry,excess_reference,kind", [
    ("64-17-5", "COC", {}, {}, "same_composition_different_graph"),
    ("64-17-5", "OCC.O", {}, {"H": 2, "O": 1}, "atom_counts"),
    ("64-17-5", "CCO[2H]", {"H": 1}, {"2H": 1}, "atom_counts"),
    ("64-17-5", "[13CH3]CO", {"C": 1}, {"13C": 1}, "atom_counts"),
    ("7647-14-5", "[Cl-]", {"Na": 1}, {}, "atom_counts"),
    ("7647-14-5", "[Na+].[Cl]", {}, {}, "charge"),
])
def test_reference_differences_count_all_components_and_isotopes(
    tmp_path: Path, number: str, reference: str, excess_registry: dict, excess_reference: dict,
    kind: str,
) -> None:
    record = _ref(query_cas=number, smiles=reference, formula="")
    result = load_references(_write(tmp_path / "compare.jsonl", record))[number][0]
    diff = result["graph_difference"]
    assert diff["kind"] == kind and diff["registry_id"] == f"cas:{number}"
    assert diff["excess_in_registry"] == excess_registry
    assert diff["excess_in_reference"] == excess_reference
    if diff["reference_charge"]:
        assert result["comparison"] == "incomplete_graph"
    assert result["comparison"] != "agrees"


def test_identical_graph_does_not_create_difference(tmp_path: Path) -> None:
    record = _ref(smiles="OCC")
    result = load_references(_write(tmp_path / "same.jsonl", record))["64-17-5"][0]
    assert result["comparison"] == "agrees" and "graph_difference" not in result


@pytest.mark.parametrize("record", [
    {"url": "http://example.org/a"}, {"url": "https://u@host"},
    {"query_cas": "64-17-6"}, {"schema_version": "v0"}, {"as_of": "2023-02-29"},
    {"other": "a"}, {"name": " "}, {"record_id": 1}, {"smiles": None},
])
def test_bad_references_fail_closed(tmp_path: Path, record: dict) -> None:
    path = _write(tmp_path / "bad.jsonl", _ref(), _ref(**record))
    with pytest.raises(ValueError, match=":2 invalid reference"):
        load_references(path)


@pytest.mark.parametrize("cas,formula,smiles", [
    ("7647-01-0", "ClH", "Cl"), ("16940-66-2", "BH4Na", "[Na+].[BH4-]"),
    ("16853-85-3", "AlH4Li", "[AlH4-].[Li+]"),
])
def test_element_order_does_not_change_composition(
    tmp_path: Path, cas: str, formula: str, smiles: str,
) -> None:
    path = _write(tmp_path / "simple.jsonl", _ref(query_cas=cas, smiles=smiles, formula=formula))
    result = load_references(path)[cas][0]
    assert result["comparison"] == "agrees"
    assert result["formula"] == formula


@pytest.mark.parametrize("formula", [
    "H2Cl", "ClH.Na", "ClH+", "ClH2O", "Cl(H)", "DCl", "ClH0", "ClHH",
])
def test_extra_or_unsupported_formula_terms_stay_on_hold(tmp_path: Path, formula: str) -> None:
    record = _ref(query_cas="7647-01-0", smiles="Cl", formula=formula)
    path = _write(tmp_path / "check.jsonl", record)
    assert load_references(path)["7647-01-0"][0]["comparison"] == "formula_mismatch"


def test_deduplicate_by_query_provider_and_record_id(tmp_path: Path) -> None:
    path = _write(tmp_path / "duplicate.jsonl", _ref(), _ref(smiles="CC"))
    with pytest.raises(ValueError, match="Repeated"):
        load_references(path)


def test_replay_prioritises_changed_evidence_over_counts_or_dates(tmp_path: Path) -> None:
    first = _board(tmp_path, _row("unsupported", cas="64-17-5"), _row("will_disappear"))
    path = _write(tmp_path / "search.jsonl", _ref())
    initial = build_breadth(first, references=path)
    assert len(initial["changes"]["new"]) == 2
    latest = _board(tmp_path, _row("unsupported", 2, 2, cas="64-17-5"), _row("new_claim"))
    _write(path, _ref(as_of="2025-08-04"))
    replay = build_breadth(latest, previous=initial, references=path)
    assert {k: len(v) for k, v in replay["changes"].items()} == {
        "new": 1, "changed": 0, "unchanged": 1, "left_queue": 1,
    }
    _write(path, _ref(smiles="CO", formula="CH4O"))
    changed = build_breadth(latest, previous=replay, references=path)
    assert changed["changes"]["changed"] == replay["changes"]["unchanged"]
    assert not changed["changes"]["new"] and not changed["changes"]["left_queue"]
    assert replay["reference_sha256"] != changed["reference_sha256"]
    assert latest.revision == changed["catalog_revision"]


def test_replay_rejects_malformed_fingerprints_and_preserves_input(tmp_path: Path) -> None:
    board = _board(tmp_path, _row("claim"))
    path = tmp_path / "report.json"
    assert export_breadth(board, output=path)["changes"]["new"] == 1
    with pytest.raises(ValueError, match="new report"):
        export_breadth(board, output=path)
    with pytest.raises(ValueError, match="JSON"):
        export_breadth(board, output=tmp_path / "invalid.csv")
    assert export_breadth(board, output=path, previous=path)["changes"]["unchanged"] == 1
    prior = json.loads(path.read_text(encoding="utf-8"))
    task = prior["tasks"][0]
    for tasks in ([task, task], [dict(task, fingerprint="invalid")], [dict(task, groups=[None])]):
        with pytest.raises(ValueError, match="previous task"):
            build_breadth(board, previous=dict(prior, tasks=tasks))
    edited = deepcopy(prior)
    edited["tasks"][0]["groups"][0]["identifiers"][0]["value"] = "changed"
    _write(path, edited)
    before = path.read_bytes()
    with pytest.raises(ValueError, match="previous task"):
        export_breadth(board, output=path, previous=path)
    assert path.read_bytes() == before


@pytest.mark.parametrize("patch", [
    {"schema_version": "earlier"}, {"target_percent": 0}, {"target_percent": 101},
    {"minimum_parents": True}, {"extra": 1}, {"excluded_fields": ["solvent", "solvent"]},
])
def test_policy_is_versioned_and_bounded(tmp_path: Path, patch: dict) -> None:
    data = json.loads(POLICY.read_text(encoding="utf-8"))
    path = _write(tmp_path / "invalid.json", {**data, **patch})
    with pytest.raises(ValueError, match="policy"):
        BreadthPolicy.load(path)
