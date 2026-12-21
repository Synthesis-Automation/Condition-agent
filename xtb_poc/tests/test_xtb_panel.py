"""Synthetic controls for site attribution and the product-blind export."""

from contextlib import nullcontext
from dataclasses import replace
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from reactive_taxonomy.reaction_graph import build_reaction_graph
from xtb_poc.checks import panel


_SUBSTRATE = "Brc1cccnc1Br"
_BORON = "OB(O)c1ccccc1"
_ALPHA = "Brc1cccnc1-c1ccccc1"
_BETA = "Brc1ncccc1-c1ccccc1"


@pytest.mark.parametrize(
    ("reaction", "index", "stratum"),
    [
        (f"{_BORON}.{_SUBSTRATE}>>{_ALPHA}", 6, "C-C (C-B cleavage)"),
        (f"Brc1ncccc1Br.{_BORON}>>{_ALPHA}", 6, "C-C (C-B cleavage)"),
        (f"{_SUBSTRATE}.{_BORON}>>{_BETA}", 1, "C-C (C-B cleavage)"),
        (f"{_SUBSTRATE}.CN>>CNc1ncccc1Br", 6, "C-N"),
        (f"{_SUBSTRATE}.c1cc[nH]c1>>Brc1cccnc1-n1cccc1", 6, "C-N"),
        (f"{_SUBSTRATE}.CO>>COc1ncccc1Br", 6, "C-O"),
        (f"{_SUBSTRATE}.CS>>CSc1ncccc1Br", 6, "C-S"),
    ],
)
def test_site_in_canonical_substrate(reaction: str, index: int, stratum: str) -> None:
    """Reactant order and input numbering cannot determine the assigned site."""
    graph = build_reaction_graph(reaction)
    assert panel._identify(graph) == (_SUBSTRATE, index, stratum)


@pytest.mark.parametrize(
    ("reaction", "reason"),
    [
        ("Brc1ccc(Br)cc1.CN>>CNc1ccc(Br)cc1", "equivalent_sites"),
        (f"{_SUBSTRATE}.CN.CN>>CNc1ncccc1NC", "other_edits"),
    ],
)
def test_ambiguous_or_multiple_edits(reaction: str, reason: str) -> None:
    """An equivalent bromide or two substitutions cannot supply a binary outcome."""
    with pytest.raises(panel._Exclude, match=reason):
        panel._identify(build_reaction_graph(reaction))


def test_contradictory_graph_and_product() -> None:
    """Exact reconstruction must agree with the reported editing site."""
    graph = build_reaction_graph(f"{_BORON}.{_SUBSTRATE}>>{_ALPHA}")
    wrong = replace(graph.products[0], smiles=_BETA)
    with pytest.raises(panel._Exclude, match="reconstruction_disagreement"):
        panel._identify(replace(graph, products=(wrong,)))


def _outcome(value: float | None) -> dict:
    return {"outcome_type": "reported_yield_pct", "unit": "percent", "value": value}


def test_review_low_missing_and_conflicting_outcomes() -> None:
    """Retain contradictions even when one observation is a low positive yield."""
    with pytest.raises(panel._Exclude, match="missing_yield"):
        panel._yield([_outcome(None)])
    with pytest.raises(panel._Exclude, match="inconsistent_yield"):
        panel._yield([_outcome(95), _outcome(50)])
    with pytest.raises(panel._Exclude, match="zero_yield"):
        panel._yield([_outcome(0)])
    low = dict(smiles=_SUBSTRATE, carbon_index=1, yield_pct=2)
    high = dict(smiles=_SUBSTRATE, carbon_index=6, yield_pct=90)
    labels, review = panel._group([low])
    assert not labels and review[0]["reason"] == "low_yield"
    labels, review = panel._group([high, high, low])
    assert not labels and [r["reason"] for r in review] == ["conflicting_sites"] * 3


def test_blind_export(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Deduplicate reports and keep all source and product fields out of inputs."""
    reaction = f"{_SUBSTRATE}.CN>>CNc1ncccc1Br"
    rows = [
        SimpleNamespace(
            reference="test citation",
            ref=ref,
            observation_id=ref,
            stage_count=1,
            reaction_smiles=reaction,
            graph=build_reaction_graph(reaction),
            raw={"conditions": {"components": []}, "outcomes": [_outcome(80)]},
        )
        for ref in ("a", "b")
    ]

    class _Selection:
        def __and__(self, _other: object) -> list:
            return rows

    stub = SimpleNamespace(
        metadata={}, reactions=lambda **kw: _Selection(), substructure=lambda *args, **kw: None
    )
    monkeypatch.setattr(panel, "Database", lambda _: nullcontext(stub))
    summary = panel.extract(tmp_path / "fake", tmp_path)
    assert summary["unique_substrates"] == 1 and summary["retained_rows"] == 2
    inputs = json.loads((tmp_path / "inputs.jsonl").read_text())
    key = json.loads((tmp_path / "labels.jsonl").read_text())
    assert inputs == {"id": key["id"], "smiles": _SUBSTRATE}
    assert key["refs"] == ["a", "b"] and key["carbon_index"] == 6
