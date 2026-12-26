"""Check salt candidates against complete patent-route source observations."""

from copy import deepcopy
import json
from pathlib import Path

import pytest
from rdkit import Chem

from condition_recommender.ingestion.route_release import _step_observation
from reagent_poc.salts import assess_observation


_CARBONATE = "O=C([O-])[O-]"
_K = "[K+]"
_POTASSIUM_CARBONATE = (_CARBONATE, _K, _K)


def _route(*agents: str, conflicting: bool = False) -> dict:
    """Use the ingestion adapter and JSON shape without any local patent files."""
    reaction = f"[CH3:1][Br:2].[OH-:3]>{'.'.join(agents)}>[CH3:1][OH:3]"
    row = _step_observation(
        source=Path("synthetic.jsonl.gz"),
        source_hash="a" * 64,
        source_id="example_step",
        reaction=reaction,
        line=1,
        route_id="example_1",
        subtree_id="subtree_1",
        entry={"_id": "example_step", "reaction_smiles": reaction},
        occurrences=1,
        conflicting=conflicting,
    )
    return json.loads(json.dumps(row.to_dict()))


def _assert_held(row: dict) -> None:
    context = assess_observation(row)
    assert context is not None
    assert context.status == "held"
    assert context.substance_id is None
    assert context.reason.strip()


@pytest.mark.parametrize(
    ("agents", "ions", "positions"),
    [
        (_POTASSIUM_CARBONATE, _POTASSIUM_CARBONATE, (1, 2, 3)),
        (("CC#N", _K, _K, _CARBONATE), (_K, _K, _CARBONATE), (2, 3, 4)),
        ((_K, "CC#N", _CARBONATE, _K), (_K, _CARBONATE, _K), (1, 3, 4)),
    ],
)
def test_carbonate_preserves_ion_order_and_source_positions(
    agents: tuple[str, ...], ions: tuple[str, ...], positions: tuple[int, ...]
) -> None:
    row = _route(*agents)
    original = deepcopy(row)
    context = assess_observation(row)
    assert context is not None
    assert context.status == "candidate"
    assert context.substance_id == "cas:584-08-7"
    assert context.name.casefold() == "potassium carbonate"
    assert context.ions == ions
    assert context.positions == positions
    assert Chem.CanonSmiles(context.smiles) == Chem.CanonSmiles(".".join(ions))
    assert row == original


@pytest.mark.parametrize("agents", [(), ("CC#N",), ("C[N+](=O)[O-]",)])
def test_only_net_charged_middle_fragments_trigger_context(
    agents: tuple[str, ...],
) -> None:
    # Every fixture has a charged reactant. It cannot supply a missing counterion.
    assert assess_observation(_route(*agents)) is None


@pytest.mark.parametrize(
    ("corpus", "adapter"),
    [
        ("uspto_condition_reactions_cleaned", "uspto_condition_csv.v1"),
        ("cbyd", "cbyd_release.v1"),
        ("hitea", "hitea_approved_csv.v1"),
    ],
)
def test_other_sources_cannot_opt_in_by_matching_agent_layout(
    corpus: str, adapter: str
) -> None:
    row = _route(*_POTASSIUM_CARBONATE)
    row["source"].update(corpus_id=corpus, adapter_id=adapter)
    assert assess_observation(row) is None


@pytest.mark.parametrize(
    "agents",
    [
        ("[Na+]",),
        (_K, _CARBONATE),
        (*_POTASSIUM_CARBONATE, "[Na+]", "[Cl-]"),
        (*_POTASSIUM_CARBONATE, *_POTASSIUM_CARBONATE),
    ],
    ids=["isolated-ion", "missing-potassium", "two-salts", "two-formula-units"],
)
def test_incomplete_or_multiple_salts_are_held(agents: tuple[str, ...]) -> None:
    _assert_held(_route(*agents))


def test_conflicting_source_variants_are_held() -> None:
    _assert_held(_route(*_POTASSIUM_CARBONATE, conflicting=True))


@pytest.mark.parametrize("raw", [True, False], ids=["raw", "source-label"])
@pytest.mark.parametrize("missing", [True, False], ids=["missing", "contradictory"])
def test_both_original_reaction_strings_must_agree(raw: bool, missing: bool) -> None:
    row = _route(*_POTASSIUM_CARBONATE)
    if raw:
        parent, field = row["raw_fields"], "reaction_smiles"
    else:
        parent, field = row["reaction"]["source_labels"], "source_reaction_smiles"
    if missing:
        del parent[field]
    else:
        parent[field] = parent[field].replace(_K, "[Na+]")
    _assert_held(row)


def test_matching_source_strings_must_also_match_the_agent_claims() -> None:
    row = _route(*_POTASSIUM_CARBONATE)
    row["conditions"]["components"][0]["identifiers"][0]["value"] = "O=S([O-])[O-]"
    _assert_held(row)


def test_different_transformation_cannot_borrow_the_middle_field() -> None:
    row = _route(*_POTASSIUM_CARBONATE)
    row["reaction"]["reaction_smiles"] = "C=C>>CC"
    _assert_held(row)


@pytest.mark.parametrize("fragment", ["C1CC", "*"])
def test_unknown_fragment_cannot_be_ignored_as_neutral(fragment: str) -> None:
    _assert_held(_route(fragment, *_POTASSIUM_CARBONATE))


@pytest.mark.parametrize(
    ("evidence", "status", "reason"),
    [
        ("corroborated", "candidate", "matching_whole_slot"),
        ("conflict", "held", "conflicting_partition"),
    ],
)
def test_parallel_evidence_is_scoped_to_one_observation(
    evidence: str, status: str, reason: str
) -> None:
    row = _route(*_POTASSIUM_CARBONATE)
    witness = ["conflict", "unrelated-record"]
    baseline = assess_observation(row)
    assert assess_observation(row, witnesses={"other": witness}) == baseline
    context = assess_observation(
        row, witnesses={row["observation_id"]: [evidence, "matching-record"]}
    )
    assert context is not None
    assert context.status == status
    assert context.reason == reason
    assert context.witness_id == "matching-record"
    assert context.substance_id == ("cas:584-08-7" if status == "candidate" else None)


def test_whole_slot_witness_cannot_supply_a_missing_ion() -> None:
    row = _route(_K, _CARBONATE)
    context = assess_observation(
        row, witnesses={row["observation_id"]: ["corroborated", "whole-slot"]}
    )
    assert context is not None
    assert context.status == "held"
    assert context.substance_id is None
    assert context.ions == (_K, _CARBONATE)


@pytest.mark.parametrize(
    ("path", "replacement"),
    [
        (("stages",), []),
        (("stages", 0, "stage_index"), 2),
        (("stages", 0, "provenance", "source"), "separate_fields"),
        (("stages", 0, "component_keys"), ["agent_1", "agent_2"]),
        (("components", 2, "introduced_in_stage"), 2),
        (("components", 2, "provenance", "source_position"), 2),
        (("components", 2, "provenance", "source_declared_role"), "reactant"),
        (("components", 2, "source_slot"), "reagent2"),
        (("components", 2, "identifiers", 0, "source_field"), "reagent2"),
        (("components", 2, "source_role_hint"), "reactant"),
    ],
    ids=[
        "missing-stage",
        "wrong-stage-index",
        "wrong-stage-provenance",
        "omitted-stage-member",
        "wrong-introduction",
        "duplicate-position",
        "contradictory-declared-role",
        "wrong-source-slot",
        "wrong-identifier-field",
        "contradictory-role",
    ],
)
def test_stage_and_component_provenance_must_be_consistent(
    path: tuple[str | int, ...], replacement: object
) -> None:
    row = _route(*_POTASSIUM_CARBONATE)
    target = row["conditions"]
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = replacement
    _assert_held(row)
