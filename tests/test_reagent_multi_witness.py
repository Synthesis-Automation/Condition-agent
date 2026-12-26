"""Mixed-ion recovery must reproduce the source's whole slots without pairing."""

import pytest

from reagent_poc.salt_witness import SaltWitnesses
from tests.test_reagent_salt_witness import _expanded, _route


_IONS = ("[Na+]", "[Cl-]", "[K+]", "[OH-]")
_MIDDLE = "[OH-].O1CCOCC1.[Na+].[K+].[Cl-]"
_GROUPS = (("[Cl-]", "[Na+]"), ("[K+]", "[OH-]"))
_NONE = ("none", "", ())


def _two_salts(ref: str, **kwargs: str) -> dict:
    return _expanded(ref, salt="[K+].[OH-]", reagent1="[Na+].[Cl-]", **kwargs)


def test_unanimous_mixed_slots_are_invariant_to_maps_order_and_role_labels() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_two_salts("b"))
    witnesses.observe(
        _expanded(
            "a",
            salt="[Cl-:2].[Na+:1]",
            reagent1="",
            catalyst1="[OH-:4].[K+:3]",
        )
    )
    route = _route(_MIDDLE.replace("[K+]", "[K+:72]"))
    assert witnesses.partition(route, tuple(reversed(_IONS))) == (
        "matched",
        "a",
        _GROUPS,
    )
    assert witnesses.match(route, _IONS) == ("none", "")
    assert witnesses.match(route, ("[K+]", "[OH-]")) == ("none", "")


def test_neutrals_repeated_ions_and_singleton_slots_remain_in_place() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(
        _expanded(
            salt="[Ca+2].[Cl-].[Cl-].O.O",
            reagent1="[K+]",
            solvent2="[OH-]",
        )
    )
    ions = ("[Cl-]", "[Ca+2]", "[K+]", "[Cl-]", "[OH-]")
    route = _route("O.[Cl-].[K+].C1COCCO1.O.[Cl-].[Ca+2].[OH-]")
    assert witnesses.partition(route, ions) == (
        "matched",
        "witness",
        (("O", "O", "[Ca+2]", "[Cl-]", "[Cl-]"), ("[K+]",), ("[OH-]",)),
    )
    assert witnesses.partition(route, ions[1:]) == _NONE


def test_repeated_whole_slots_are_not_deduplicated() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_two_salts("repeat", catalyst1="[Cl-].[Na+]"))
    route = _route(_MIDDLE + ".[Cl-].[Na+]")
    assert witnesses.partition(route, _IONS + ("[Cl-]", "[Na+]")) == (
        "matched",
        "repeat",
        (_GROUPS[0], *_GROUPS),
    )


@pytest.mark.parametrize(
    "ions",
    [
        ("[Ca+2]", "[Cl-]", "[K+]"),
        ("[Cl-]", "[Br-]", "[I-]"),
    ],
)
def test_unbalanced_slots_are_source_evidence_only(ions: tuple[str, ...]) -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded(salt=".".join(ions[:2]), reagent1=ions[2]))
    route = _route("C1COCCO1." + ".".join(ions))
    expected = tuple(sorted((tuple(sorted(ions[:2])), ions[2:])))
    assert witnesses.partition(route, ions) == ("matched", "witness", expected)


@pytest.mark.parametrize(
    "ions",
    [
        ("[Na+]", "[OH-]"),
        ("[Na+]", "[OH-]", "[Na+]", "[OH-]"),
        ("[Ca+2]", "[Cl-]", "[Cl-]"),
        ("[Na+]", "[Na+:42]", "[Cl-]"),
    ],
)
def test_counts_or_maps_cannot_create_a_third_ion_species(
    ions: tuple[str, ...],
) -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_expanded(salt=".".join(ions), reagent1=""))
    assert witnesses.partition(_route("C1COCCO1." + ".".join(ions)), ions) == _NONE


@pytest.mark.parametrize("reverse", [True, False])
def test_different_partitions_conflict_in_either_order(reverse: bool) -> None:
    witnesses = SaltWitnesses()
    entries = [
        _two_salts("a"),
        _expanded("b", reagent1="[Na+].[OH-]", salt="[K+].[Cl-]"),
    ]
    for row in reversed(entries) if reverse else entries:
        witnesses.observe(row)
    assert witnesses.partition(_route(_MIDDLE), _IONS) == ("conflict", "a", ())


def test_moving_a_neutral_into_a_charged_slot_changes_the_partition() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_two_salts("a"))
    witnesses.observe(
        _expanded("b", reagent1="[Na+].[Cl-].C1COCCO1", salt="[K+].[OH-]", solvent1="")
    )
    assert witnesses.partition(_route(_MIDDLE), _IONS)[::2] == ("conflict", ())


def test_invalid_component_claim_wins_over_matching_witness() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_two_salts("a"))
    broken = _two_salts("b")
    broken["conditions"]["components"][0]["identifiers"][0]["value"] = "O"
    witnesses.observe(broken)
    assert witnesses.partition(_route(_MIDDLE), _IONS) == ("conflict", "b", ())


def test_same_patent_reaction_and_complete_agent_multiset_are_required() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_two_salts("a"))
    other = _route(_MIDDLE)
    other["source"]["source_groups"]["patent_id"] = "US999"
    assert witnesses.partition(other, _IONS) == _NONE
    for row in (
        _route(_MIDDLE, left="CCC"),
        _route(_MIDDLE, right="CCC"),
        _route(_MIDDLE + ".O"),
        _route(_MIDDLE + ".[K+]"),
        _route(".".join(_IONS)),
    ):
        assert witnesses.partition(row, _IONS) == _NONE
    for ions in (_IONS[1:], _IONS + ("O",), _IONS + _IONS, ("[Cl-].[K+]", *_IONS)):
        assert witnesses.partition(_route(_MIDDLE), ions) == _NONE


def test_agent_stereochemistry_is_not_erased() -> None:
    witnesses = SaltWitnesses()
    witnesses.observe(_two_salts("a", solvent2="C[C@@H](F)Cl"))
    match = _route(_MIDDLE + ".C[C@@H](F)Cl")
    mirror = _route(_MIDDLE + ".C[C@H](F)Cl")
    assert witnesses.partition(match, _IONS) == ("matched", "a", _GROUPS)
    assert witnesses.partition(mirror, _IONS) == _NONE
