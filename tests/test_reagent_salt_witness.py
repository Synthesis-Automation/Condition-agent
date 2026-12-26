"""A shared patent number alone cannot establish the partition of a salt."""

from __future__ import annotations

import pytest

from reagent_poc.salt_witness import SaltWitnesses


_IONS = ("[Na+]", "[OH-]")
_NONE = ("none", "")


def _expanded(
    ref: str = "witness",
    *,
    reaction: str = "CCO>>CC=O",
    salt: str = "[OH-].[Na+]",
    **slots: str,
) -> dict:
    fields = {"solvent1": "C1COCCO1", "reagent1": "Cl", "reagent2": salt, **slots}
    components = [
        {
            "source_slot": key,
            "identifiers": [
                {"identifier_type": "smiles", "source_field": key, "value": value}
            ],
        }
        for key, value in fields.items()
        if value
    ]
    return {
        "observation_id": ref,
        "ingestion_status": "accepted",
        "source": {
            "adapter_id": "uspto_condition_csv.v1",
            "source_groups": {"patent_id": "US123"},
        },
        "raw_fields": {"canonical_rxn": reaction, "source": "US123", **fields},
        "conditions": {"components": components},
    }


def _route(
    middle: str = "Cl.[Na+].O1CCOCC1.[OH-]",
    left: str = "[OH:3][CH2:2][CH3:1]",
    right: str = "[O:3]=[CH:2][CH3:1]",
) -> dict:
    return {
        "source": {
            "adapter_id": "higher_level_route_source.v1",
            "source_groups": {"patent_id": "US123"},
        },
        "raw_fields": {"reaction_smiles": f"{left}>{middle}>{right}"},
    }


def test_graph_match_preserves_all_agents_and_ignores_map_numbering() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded("b"))
    witnesses.observe(_expanded("a", salt="[Na+:7].[OH-:3]"))
    assert witnesses.match(_route(), _IONS) == ("corroborated", "a")
    assert witnesses.match(_route(), ("[OH-:3]", "[Na+:77]")) == ("corroborated", "a")
    assert witnesses.match(_route(), ("[OH-]",)) == _NONE
    assert witnesses.match(_route(), ("[Na+]", "[Cl-]")) == _NONE
    assert witnesses.match(_route(), (*_IONS, "Cl")) == _NONE
    assert witnesses.match(_route(), ("[Na+].[OH-]",)) == _NONE


def test_only_the_same_patent_and_source_adapters_can_witness() -> None:
    witnesses = SaltWitnesses()
    wrong = _expanded()
    wrong["source"]["adapter_id"] = "other"
    witnesses.observe(wrong)
    assert witnesses.match(_route(), _IONS) == _NONE
    witnesses.observe(_expanded())
    route = _route()
    route["source"]["source_groups"]["patent_id"] = "US123A"
    assert witnesses.match(route, _IONS) == _NONE
    route["source"]["source_groups"].clear()
    assert witnesses.match(route, _IONS) == _NONE
    route = _route()
    route["source"]["adapter_id"] = "uspto_condition_csv.v1"
    assert witnesses.match(route, _IONS) == _NONE


def test_unaccepted_or_misattributed_expanded_rows_cannot_witness() -> None:
    witnesses = SaltWitnesses()
    review = _expanded()
    review["ingestion_status"] = "review"
    mismatch = _expanded()
    mismatch["raw_fields"]["source"] = "US999"
    missing = _expanded()
    del missing["raw_fields"]["source"]
    for row in (review, mismatch, missing):
        witnesses.observe(row)
    assert witnesses.match(_route(), _IONS) == _NONE


@pytest.mark.parametrize(
    "route",
    [
        _route("Cl.[Na+].[OH-]"),  # Absent neutral solvent.
        _route("Cl.Cl.[Na+].[OH-].C1COCCO1"),
        _route("Cl.[Na+].[OH-].C1COCCO1.[Na+].[OH-]"),
        _route("Cl.[Na+].[OH-].C1COCCO1.[Cl-].[K+]"),
        _route(left="CCO.CCO"),
        _route(left="[13CH3]CO"),
        _route(left="CC[O-]"),
        _route(left="not-a-graph"),
        _route(right="CC(=O)O"),
        _route(right="CC=O trailing-name"),
        _route(right=""),
    ],
)
def test_no_matching_by_subset_or_partial_side(route: dict) -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded())
    assert witnesses.match(route, _IONS) == _NONE


def test_stereo_and_dative_bonds_survive_reaction_splitting() -> None:
    witnesses = SaltWitnesses()
    left = "N->[Cu+2].C[C@H](F)Cl"
    witnesses.observe(_expanded(reaction=left + ">>CC=O"))
    assert witnesses.match(_route(left=left), _IONS) == ("corroborated", "witness")
    assert witnesses.match(_route(left=left.replace("@", "@@")), _IONS) == _NONE


def test_identical_placeholders_are_not_exact_reaction_graphs() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded(reaction="*CCO>>CC=O"))
    assert witnesses.match(_route(left="*CCO"), _IONS) == _NONE


def test_carbonate_requires_two_identical_counterions_in_one_slot() -> None:
    witnesses = SaltWitnesses()
    salt = "[K+].O=C([O-])[O-].[K+]"
    witnesses.observe(_expanded(salt=salt))
    ions = ("[K+]", "[K+]", "[O-]C(=O)[O-]")
    route = _route("Cl.C1COCCO1." + salt)
    assert witnesses.match(route, ions) == ("corroborated", "witness")
    assert witnesses.match(route, ions[1:]) == _NONE


@pytest.mark.parametrize(
    "salt",
    [
        "[Na+].[OH-].[Na+].[OH-]",
        "[Na+].[OH-].[Na+]",
        "[K+].[Na+].O=C([O-])[O-]",
        "[Na+].[Na+]",
    ],
)
def test_complete_slot_does_not_authorize_nonminimal_or_mixed_salts(salt: str) -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded(salt=salt))
    route = _route("Cl.C1COCCO1." + salt)
    assert witnesses.match(route, tuple(salt.split("."))) == _NONE


@pytest.mark.parametrize("reverse", [True, False])
def test_conflicting_partition_overrides_any_number_of_matching_witnesses(
    reverse: bool,
) -> None:
    witnesses = SaltWitnesses()
    entries = [
        _expanded("a"),
        _expanded("b"),
        _expanded("split", salt="[OH-]", solvent2="[Na+]"),
    ]
    for row in reversed(entries) if reverse else entries:
        witnesses.observe(row)
    assert witnesses.match(_route(), _IONS) == ("conflict", "split")


def test_neutral_in_salt_slot_and_disagreeing_typed_claim_are_conflicts() -> None:
    mixed = _expanded("mixed", salt="[OH-].[Na+].Cl", reagent1="")
    broken = _expanded("broken")
    broken["conditions"]["components"][-1]["identifiers"][0]["value"] = "[OH-]"
    for row in (mixed, broken):
        witnesses = SaltWitnesses()
        witnesses.observe(row)
        assert witnesses.match(_route(), _IONS) == ("conflict", row["observation_id"])


def test_conflict_requires_an_exact_reaction_too() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded("good"))
    witnesses.observe(
        _expanded("other", reaction="CCC>>CC=O", salt="[OH-]", solvent2="[Na+]")
    )
    assert witnesses.match(_route(), _IONS) == ("corroborated", "good")
