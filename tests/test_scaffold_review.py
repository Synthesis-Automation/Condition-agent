"""Tests for independently adjudicated paired development proposals."""

import csv
import json

import pytest

from examples.ai_native.scaffold_review import score_review, write_review


def _trials(root, statuses):
    cases = []
    for i, pair in enumerate(statuses):
        case = f"S{i}"
        cases.append({"case_id": case, "target_smiles": "CC", "core_smiles": "C"})
        for arm, status in zip(("baseline", "assisted"), pair):
            folder = root / "trials" / case / arm
            folder.mkdir(parents=True)
            answer = f"{arm} arm via mcp__rxn__find_scaffold_constructions\r\nC.C>>CC and US123"
            outcome = {
                "status": status, "seconds": 2, "answer": answer if status == "delivered" else "late",
            }
            (folder / "outcome.json").write_text(json.dumps(outcome), encoding="utf-8")
    return cases


def _read_form(root):
    with (root / "review/form.csv").open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _save_form(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def test_packet_masking_and_pending_decisions(tmp_path):
    cases = _trials(tmp_path, [("delivered", "delivered"), ("timed_out", "delivered")])
    write_review(tmp_path, cases)
    review = tmp_path / "review"
    assert {file.name for file in review.iterdir()} == {"answers.md", "form.csv"}
    packet = (review / "answers.md").read_text("utf-8")
    assert packet.count("C.C>>CC and US123") == 3
    for label in ("baseline", "assisted", "mcp__", "find_scaffold_constructions", "late"):
        assert label not in packet
    assert len(score_review(tmp_path)["remaining_answers"]) == 3
    with pytest.raises(FileExistsError):
        write_review(tmp_path, cases)


def test_matched_effect_counts_failed_delivery_and_withholds_unknown(tmp_path):
    cases = _trials(tmp_path, [
        ("delivered", "delivered"), ("delivered", "delivered"),
        ("error", "delivered"), ("timed_out", "error"),
    ])
    write_review(tmp_path, cases)
    key = json.loads((tmp_path / "review_key.json").read_text("utf-8"))
    rows = _read_form(tmp_path)
    for row in rows:
        row.update(willing_to_try="yes", source_verified="yes", critical_misattribution="no",
                   source_locator="example 1", reason="reviewed")
        if row["case_id"] == "S1":
            left = key["assignments"][1]["left"]
            if (row["side"] == "left") == (left == "baseline"):
                row["critical_misattribution"] = "yes"
        if row["case_id"] == "S2":
            row["source_verified"] = "unknown"
    form = tmp_path / "independent.csv"
    _save_form(form, rows)
    report = score_review(tmp_path, form)
    assert report["status"] == "pending_review"
    assert report["effect_per_100"] is None and report["pairs"] is None
    rows[-1]["source_verified"] = "yes"
    _save_form(form, rows)
    report = score_review(tmp_path, form)
    assert report["status"] == "complete"
    assert report["assigned_pairs"] == 4
    assert report["delivered"] == {"baseline": 2, "assisted": 3}
    assert report["pairs"] == {"both": 1, "neither": 1, "assisted_only": 2, "baseline_only": 0}
    assert report["effect_per_100"] == 50
    assert score_review(tmp_path)["status"] == "pending_review"


@pytest.mark.parametrize("defect", ["missing", "duplicate", "changed", "drift", "typo", "no_source"])
def test_malformed_reviews_never_score(tmp_path, defect):
    cases = _trials(tmp_path, [("delivered", "delivered")])
    write_review(tmp_path, cases)
    rows = _read_form(tmp_path)
    if defect == "duplicate":
        rows.append(rows[0])
    elif defect == "missing":
        rows.pop()
    elif defect == "changed":
        (tmp_path / "review/answers.md").write_text("different", encoding="utf-8")
    elif defect == "drift":
        outcome = tmp_path / "trials/S0/assisted/outcome.json"
        outcome.write_text(outcome.read_text("utf-8").replace("US123", "US456"), encoding="utf-8")
    elif defect == "typo":
        rows[0]["source_verified"] = "yes?"
    else:
        rows[0].update(willing_to_try="yes", source_verified="yes", critical_misattribution="no",
                       reason="reviewed")
    form = tmp_path / "invalid.csv"
    _save_form(form, rows)
    with pytest.raises(ValueError):
        score_review(tmp_path, form)


def test_unknown_outcome_status_cannot_be_absorbed_as_failed_delivery(tmp_path):
    cases = _trials(tmp_path, [("delivered", "unknown")])
    with pytest.raises(ValueError):
        write_review(tmp_path, cases)
    assert not (tmp_path / "review").exists()


def test_no_deliveries_cannot_generate_an_effect(tmp_path):
    cases = _trials(tmp_path, [("timed_out", "error")])
    write_review(tmp_path, cases)
    report = score_review(tmp_path)
    assert report["status"] == "no_deliveries"
    assert report["assigned_pairs"] == 1
    assert report["effect_per_100"] is None
