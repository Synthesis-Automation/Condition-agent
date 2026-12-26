"""Co-reported identifiers and explicit, scope-bound review decisions."""

import json
from dataclasses import asdict, replace
from pathlib import Path

import pytest

from condition_registry import (
    IdentityResolver,
    make_name_decision,
    read_name_decisions,
    resolve_substance,
)


def _decision(**kwargs):
    values = dict(
        scope="plate-v1",
        label="L1",
        substance_id="cas:564483-18-7",
        reviewer="test curator",
        reviewed_on="2026-12-26",
        evidence="plate legend, row A",
        verdict="accept",
    )
    return make_name_decision(**{**values, **kwargs})


def test_independent_identifier_channels():
    resolve = IdentityResolver().resolve
    ethanol = resolve(" EtOH ", cas="64-17-5", smiles="OCC")
    assert ethanol.substance_id == "cas:64-17-5"
    assert ethanol.claims[0].value == " EtOH "
    assert len(ethanol.claims) == 3
    for bad in (
        resolve("EtOH", cas="108-88-3"),
        resolve("EtOH", smiles="CC"),
        resolve("EtOH", smiles="CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"),
    ):
        assert bad.status == "conflict" and not bad.substance_id
    assert resolve("EtOH", cas="64-17-6").status == "invalid_identifier"
    assert resolve("EtOH", smiles="not-a-graph").status == "invalid_identifier"
    assert resolve("L_unknown", cas="64-17-5").status == "review"
    assert resolve("BINAP").status == "ambiguous"
    assert resolve("BINAP", cas="76189-55-4").substance_id == "cas:76189-55-4"
    assert resolve_substance(name="EtOH", cas="108-88-3").status == "conflict"
    assert resolve_substance(name="EtOH", cas="64-17-5").substance.cas == "64-17-5"
    for bad in ("CCO invalid", "CCO CO", "CCO\nCO"):
        assert resolve(smiles=bad).status == "invalid_identifier"


def test_scope_and_claim_conflicts(tmp_path: Path):
    row = _decision()
    file = tmp_path / "reviews.jsonl"
    file.write_text(json.dumps(asdict(row)), "utf-8")
    resolver = IdentityResolver(read_name_decisions(file))
    result = resolver.resolve("L1", scope="plate-v1")
    assert result.substance_id == row.substance_id
    assert result.decisions == (row,)
    assert resolver.resolve("L1", scope="plate-v2").status == "unresolved"
    assert resolver.resolve("l1", scope="plate-v1").status == "unresolved"
    assert resolver.resolve("L1", scope="plate-v1", cas="64-17-5").status == "conflict"
    bad = IdentityResolver([_decision(label="EtOH")])
    assert bad.resolve("EtOH", scope="plate-v1").status == "conflict"
    stale = IdentityResolver([replace(row, target_hash="other")])
    assert stale.resolve("L1", scope="plate-v1").warnings == ("STALE_NAME_DECISION",)
    with pytest.raises(ValueError, match="Conflicting"):
        IdentityResolver([row, _decision(verdict="reject")])
    with pytest.raises(ValueError):
        _decision(evidence="")
    file.write_text("{}", "utf-8")
    with pytest.raises(ValueError, match="invalid decision"):
        read_name_decisions(file)


def test_rejection_removes_only_that_sources_spelling_lead():
    resolver = IdentityResolver([_decision(label="X-Phos", verdict="reject")])
    assert resolver.resolve("X-Phos").suggestions == ("cas:564483-18-7",)
    result = resolver.resolve("X-Phos", scope="plate-v1")
    assert result.status == "unresolved"
    assert not result.suggestions and not result.substance_id


def test_name_lookup_defers_graph_work_and_keeps_shared_graphs(monkeypatch):
    from condition_registry import ConditionRegistry, resolver
    from condition_registry.loader import record_to_substance

    calls = []
    normalize = resolver.normalize_identifier

    def observe(text, kind):
        if kind == "smiles":
            calls.append(text)
        return normalize(text, kind)

    monkeypatch.setattr(resolver, "normalize_identifier", observe)
    registry = ConditionRegistry(
        substances=(
            record_to_substance({"id": "a", "name": "Material A", "smiles": "OCC"}, 1),
            record_to_substance({"id": "b", "name": "Material B", "smiles": "CCO"}, 2),
        )
    )
    assert registry.resolve(name="Material A").substance.substance_id == "a"
    assert not calls
    for query in ("CCO", "C(C)O"):
        match = registry.resolve_identifier(query, identifier_type="smiles")
        assert match.status == "ambiguous" and match.candidates == ("a", "b")
    assert calls.count("OCC") == 1
