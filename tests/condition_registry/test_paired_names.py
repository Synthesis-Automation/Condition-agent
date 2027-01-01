"""Source-specific corroboration may explain a name only with exact graph evidence."""

from dataclasses import replace
import json
from pathlib import Path

import pytest

from condition_registry import IdentityResolver, get_paired_names, get_registry, make_name_decision
from condition_registry.identity import PAIRED_NAMES, load_paired_names


SCOPE = "expanded-conditions/cbyd"


def test_every_packaged_spelling_requires_the_whole_drawing() -> None:
    rules = get_paired_names()
    resolver = IdentityResolver(paired_names=rules)
    for rule in rules:
        label, scope = rule.label, rule.scope
        primary = get_registry().resolve_id(rule.substance_id).substance.smiles
        graph = rule.alternate_smiles or primary
        found = resolver.resolve(label, scope=scope, smiles=graph)
        assert found.status == "resolved" and found.substance_id == rule.substance_id
        assert found.paired_name == rule
        assert [c.kind for c in found.claims] == ["name", "smiles", "source_name"]
        assert not resolver.resolve(label, scope=scope).substance_id
        assert not resolver.resolve(label, scope="other", smiles=graph).substance_id
        assert not IdentityResolver().resolve(label, scope=scope, smiles=graph).substance_id
        if rule.alternate_smiles:
            assert not resolver.resolve(label, scope=scope, smiles=primary).paired_name
            assert not resolver.resolve(label, scope=scope, smiles=primary).substance_id


def test_paired_alternate_must_be_a_unique_registered_drawing_of_that_target() -> None:
    rule = next(row for row in get_paired_names() if row.alternate_smiles)
    graph = rule.alternate_smiles
    primary = get_registry().resolve_id(rule.substance_id).substance.smiles
    for bad in (primary, "CCO", "[Na+]", "invalid drawing", graph + ".O"):
        with pytest.raises(ValueError, match="Stale"):
            IdentityResolver(paired_names=[replace(rule, alternate_smiles=bad)])
    for bad in (" ", 0, False):
        with pytest.raises(ValueError, match="trimmed"):
            replace(rule, alternate_smiles=bad)
    resolver = IdentityResolver(paired_names=[rule])
    assert resolver.resolve(rule.label, scope=rule.scope, smiles=graph).paired_name == rule
    clash = resolver.resolve(rule.label, scope=rule.scope, smiles=graph, cas="64-17-5")
    assert clash.status == "conflict" and not clash.substance_id


def test_withdrawal_invalid_graph_and_other_claims_take_precedence() -> None:
    rules = get_paired_names()
    resolver = IdentityResolver(paired_names=rules)
    agreement = resolver.resolve("DMS", scope=SCOPE, smiles="S(C)C")
    assert agreement.substance_id == "cas:75-18-3"
    for unsupported in ("CCO", "CSC.Cl", "COS(=O)(=O)OC", "C[34S]C"):
        miss = resolver.resolve("DMS", scope=SCOPE, smiles=unsupported)
        assert not miss.substance_id and not miss.paired_name
    assert not resolver.resolve("dms", scope=SCOPE, smiles="CSC").substance_id
    clash = resolver.resolve("DMS", scope=SCOPE, smiles="CSC", cas="64-17-5")
    assert clash.status == "conflict" and not clash.substance_id
    assert resolver.resolve("DMS", scope=SCOPE, smiles="CSC broken").status == "invalid_identifier"
    veto = make_name_decision(
        scope=SCOPE, label="DMS", substance_id="cas:75-18-3", verdict="reject",
        evidence="test", reviewer="fixture", reviewed_on="2025-01-02",
    )
    rejected = IdentityResolver([veto], paired_names=rules).resolve(
        "DMS", scope=SCOPE, smiles="CSC"
    )
    assert not rejected.substance_id and "REJECTED_MATCH" in rejected.warnings


def test_no_stale_target_or_duplicate_rule_can_supply_evidence() -> None:
    rule = get_paired_names()[0]
    with pytest.raises(ValueError, match="Stale"):
        IdentityResolver(paired_names=[replace(rule, target_hash="f" * 64)])
    with pytest.raises(ValueError, match="repeated"):
        IdentityResolver(paired_names=[rule, rule])
    with pytest.raises(ValueError, match="repeated"):
        IdentityResolver(paired_names=[rule], source_names={(rule.scope, rule.label): rule.substance_id})
    with pytest.raises(ValueError, match="source"):
        replace(rule, source="http://example.org")
    with pytest.raises(ValueError, match="trimmed"):
        replace(rule, label=" ")


@pytest.mark.parametrize("patch", [
    {"schema_version": "v0"}, {"names": []}, {"extra": 1}, {"names": [{"wrong": "field"}]},
])
def test_bad_definition_schema_is_rejected(tmp_path: Path, patch: dict) -> None:
    value = json.loads(PAIRED_NAMES.read_text(encoding="utf-8"))
    path = tmp_path / "pair.json"
    path.write_text(json.dumps({**value, **patch}), encoding="utf-8")
    with pytest.raises(ValueError):
        load_paired_names(path)


def test_packaged_registry_audit_checks_both_sets_of_links(monkeypatch: pytest.MonkeyPatch) -> None:
    from condition_registry.validation import validate_registry

    def broken() -> None:
        raise ValueError("Invalid reference")

    monkeypatch.setattr("condition_registry.material_forms.load_material_forms", broken)
    monkeypatch.setattr("condition_registry.identity.load_paired_names", broken)
    report = validate_registry()
    assert report["has_errors"] and report["issue_rows"] == 0
    assert report["issue_counts"] == {"INVALID_MATERIAL_FORMS": 1, "INVALID_PAIRED_NAMES": 1}
