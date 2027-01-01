import csv
import json

from condition_registry.coverage import analyze_coverage


def test_coverage_uses_the_same_field_preferences_as_recipes(tmp_path) -> None:
    source = tmp_path / "capabilities.csv"
    source.write_text(
        "reaction_id,catalyst_cas,reagent_cas\n"
        "ptc,1643-19-2,74-88-4\n"
        "precursor,250285-32-6,1941-30-6\n"
        "additive,12125-02-9,1643-19-2\n",
        encoding="utf-8",
    )
    report = analyze_coverage({"test": source}, tmp_path / "out")
    assert report["unique_identifier_source_pairs"] == 6
    assert report["category_counts"]["resolved"] == 3
    assert report["category_counts"]["multiple_roles"] == 2
    assert report["category_counts"]["role_conflict"] == 1
    with (tmp_path / "out" / "role_conflicts.csv").open(encoding="utf-8-sig") as file:
        assert [row["identifier"] for row in csv.DictReader(file)] == ["12125-02-9"]


def test_dataset_coverage_routes_identity_and_role_categories(tmp_path) -> None:
    source = tmp_path / "source.csv"
    rows = [{
        "reaction_id": "r1",
        "catalyst_cas": "14221-01-3, 584-08-7",
        "reagent_cas": "496-15-1, 999999-99-4",
        "solvent_cas": "7732-18-5, 7732-18-4",
    }]
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report = analyze_coverage({"test_family": source}, tmp_path / "out")
    assert report["source_rows"] == 1
    assert report["unique_identifier_source_pairs"] == 6
    assert report["category_counts"] == {
        "resolved": 2,
        "multiple_roles": 0,
        "unassigned_role": 1,
        "role_conflict": 1,
        "missing_substance": 1,
        "invalid_identifier": 1,
    }
    assert json.loads((tmp_path / "out" / "coverage_report.json").read_text()) == report
    for filename in (
        "resolved.csv", "ambiguous_roles.csv", "unassigned_roles.csv",
        "role_conflicts.csv", "missing_substances.csv", "invalid_identifiers.csv",
    ):
        assert (tmp_path / "out" / filename).exists()
