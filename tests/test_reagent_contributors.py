"""Panel policy, provenance and negative controls for reactant-side evidence."""

from dataclasses import replace
import json
from pathlib import Path
from unittest.mock import PropertyMock, patch

import pytest

from precedent_poc import Observation
from reactive_taxonomy.reaction_graph import build_reaction_graph
from reagent_poc.contributors import _candidates, _classify, _panel

_MAPPED = "[CH3:1]I.[NH2:2][CH3:3]>>[CH3:1][NH:2][CH3:3]"


def test_default_panel_deduplicates_possible_roles() -> None:
    items = _candidates(_panel()["roles"], ())
    ids = {x.substance_id for x in items}
    assert len(items) == len(ids)
    assert {"cas:74-88-4", "cas:75-36-5", "cas:74-89-5"} <= ids


@pytest.mark.parametrize("changes", [
    {"schema_version": "v0"}, {"roles": []}, {"roles": ["invalid"]},
    {"roles": ["nitrogen_source", "nitrogen_source"]}, {"roles": [{}]},
    {"new": True},
])
def test_bad_definition_is_rejected(tmp_path: Path, changes: dict) -> None:
    path = tmp_path / "panel.json"
    path.write_text(json.dumps({**_panel(), **changes}), encoding="utf-8")
    with pytest.raises(ValueError, match="panel"):
        _panel(path)


@pytest.mark.parametrize(("problem", "expected"), [
    ("warning", "conflict"), ("copy", "inferred_copy"), ("map", "inconsistent_endpoints"),
    ("bond", "inconsistent_endpoints"), ("anchor", "no_eligible_formed_bond"),
    ("isotope", "inconsistent_endpoints"), ("pooled", "multistage"),
])
def test_inconsistent_endpoint_evidence_cannot_add_a_contribution(
    problem: str, expected: str,
) -> None:
    graph = build_reaction_graph(_MAPPED)
    first, second = graph.reactants
    if problem == "warning":
        graph = replace(graph, warnings=("SUPPLIED_MAP_CENTER_CONFLICT",))
    elif problem == "copy":
        extra = replace(first, inferred_copy_of_component_index=0, component_index=2)
        graph = replace(graph, reactants=(first, second, extra))
    elif problem in {"map", "isotope"}:
        product, = graph.products
        new = "[13CH3:1]" if problem == "isotope" else "[CH3:8]"
        changed = replace(product, smiles=product.smiles.replace("[CH3:1]", new))
        graph = replace(graph, products=(changed,))
    elif problem == "bond":
        edits = tuple(
            replace(e, new_order="DOUBLE") if e.edit_type == "formed" else e
            for e in graph.edits
        )
        graph = replace(graph, edits=edits)
    elif problem == "anchor":
        graph = replace(graph, partners=tuple(p for p in graph.partners if p.component_index != 1))
    row = Observation(None, 1, "test", "lab", "", _MAPPED, (), "accepted", (), "resolved")
    raw = {
        "source": {"corpus_id": "lab"}, "observation_id": "test",
        "conditions": {"components": []},
        "warnings": ["UNSTRUCTURED_MULTISTAGE_CONDITIONS"] if problem == "pooled" else [],
    }
    with (
        patch.object(Observation, "raw", new_callable=PropertyMock, return_value=raw),
        patch.object(Observation, "graph", new_callable=PropertyMock, return_value=graph),
    ):
        result = _classify("full", row, {}, "cas:74-88-4", "CI")
    assert result.status == expected and not result.bonds
