"""Source partitions are evidence for the original record only."""

from collections import Counter
from copy import deepcopy
from pathlib import Path

import pytest

from condition_registry.ionic_groups import (
    binary_salt_candidate,
    intact_ionic_candidate,
)
from precedent_poc.web.search import _salt_evidence
from reagent_poc.enrich import CatalogStore
from reagent_poc.mixed_ions import mixed_ion_report
from reagent_poc.pipeline import compile_catalog
from reagent_poc.salt_demand import IonContexts
from reagent_poc.salts import SCOPE, assess_observation
from reagent_poc.workbench import ReviewBoard
from tests.test_reagent_salt_context import _route
from tests.test_reagent_salt_recovery import _row, _sources
from tests.test_reagent_salt_witness import _expanded


_CARBONATE = "[K+].[K+].O=C([O-])[O-]"
_KOH = "[OH-].[K+]"
_NAOH = "[Na+].[OH-]"
_LAH = "[Al+3].[H-].[H-].[H-].[H-].[Li+]"


def _sample(
    slots: tuple[str, ...], *, another: bool = False, conflict: bool = False
) -> tuple[dict, list[dict]]:
    ions = ".".join(slots).split(".")
    route = _route(*ions)
    route["source"]["source_groups"]["patent_id"] = "US123"
    left, _, right = route["raw_fields"]["reaction_smiles"].split(">")
    ctx = IonContexts()
    a, b, c = (*slots, "", "")[:3]
    witness = _expanded(reaction=left + ">>" + right, salt=a, reagent1=b, solvent1=c)
    ctx.observe("expanded-conditions", witness)
    if conflict:
        other = _expanded(
            reaction=left + ">>" + right,
            ref="other",
            salt=".".join(slots),
            reagent1="",
            solvent1="",
        )
        ctx.observe("expanded-conditions", other)
    routes = [route]
    if another:
        second = deepcopy(route)
        second["observation_id"] = "different-patent"
        second["source"]["source_groups"]["patent_id"] = "US999"
        routes.append(second)
    for row in routes:
        ctx.observe(SCOPE, row)
    rows = [_row(x, len(routes)) for x in dict.fromkeys(ions)]
    rows.extend(_row(slot, 1, "expanded-conditions") for slot in slots)
    return dict(
        schema_version="reagent_demand.v1",
        sources=_sources(),
        rows=rows,
        ion_contexts=ctx.export(_sources()),
    ), routes


def _compile(data: dict, tmp_path: Path) -> tuple[ReviewBoard, dict]:
    result = compile_catalog(data, portfolio=tmp_path / "absent")
    board = CatalogStore(tmp_path).publish(result)
    report = board.coverage()["salt_recovery"]
    assert report["fragment_uses"] == report["candidate_uses"] + sum(
        report["held_uses"].values()
    )
    return board, report


def test_repeated_shared_ions_are_counted_once_and_never_transferred(
    tmp_path: Path,
) -> None:
    data, (matched, other) = _sample((_KOH, _CARBONATE), another=True)
    board, report = _compile(data, tmp_path)
    assert report["candidate_observations"] == report["corroborated_observations"] == 1
    assert report["candidate_uses"] == 3 and report["fragment_uses"] == 6
    assert report["held_uses"] == {"multiple_ion_species": 3}
    mixed = report["mixed_ions"]
    assert mixed["corroborated_uses"] == 3 and mixed["whole_graph_uses"] == 0
    assert mixed["observations"] == 2
    assert mixed["unmatched_count"] == 1
    assert mixed["unmatched_preview"] == [
        dict(
            ions=sorted((_KOH + "." + _CARBONATE).split(".")),
            observations=1,
            fragment_uses=3,
            examples=[other["observation_id"]],
        )
    ]
    (pattern,) = mixed["groups"]
    assert len(pattern["source_slots"]) == 2
    assert pattern["witness_examples"] == [
        dict(route_id=matched["observation_id"], witness_id="witness")
    ]
    context = board.salt_context(matched)
    assert context.status == "partitioned" and not context.substance_id
    assert context.ions.count("[K+]") == 3 and context.positions == (1, 2, 3, 4, 5)
    assert {g.substance_id for g in context.slots} == {"cas:584-08-7", "cas:1310-58-3"}
    assert Counter(x for g in context.slots for x in g.smiles.split(".")) == Counter(
        context.ions
    )
    assert board.salt_context(other).status == "held"
    assert assess_observation(matched).status == "held"
    assert _salt_evidence(matched, tmp_path)["salt_context"]["slots"][0]["substance_id"]
    assert all(
        not x["substance_id"] for x in board.snapshot["rows"] if x["scope"] == SCOPE
    )
    modified = deepcopy(matched)
    modified["source"]["source_groups"]["patent_id"] = "US999"
    assert board.salt_context(modified).reason == "source_mismatch"


def test_whole_graph_support_is_distinct_from_a_matched_patent(tmp_path: Path) -> None:
    data, (matched, other) = _sample((_LAH,), another=True)
    board, report = _compile(data, tmp_path)
    mixed = report["mixed_ions"]
    assert report["candidate_uses"] == 6
    assert report["candidate_observations"] == 2
    assert report["corroborated_observations"] == 1
    assert mixed["whole_graph_uses"] == mixed["corroborated_uses"] == 3
    assert not mixed["unmatched_preview"]
    assert board.salt_context(matched).reason == "matching_whole_slot"
    inferred = board.salt_context(other)
    assert inferred.substance_id == "cas:16853-85-3"
    assert inferred.reason == "intact_graph_only" and not inferred.witness_id
    assert binary_salt_candidate(tuple(_LAH.split("."))).substance_id is None
    assert (
        intact_ionic_candidate(tuple(_LAH.split("."))).substance_id
        == inferred.substance_id
    )
    data["rows"].pop()
    board, report = _compile(data, tmp_path)
    assert board.salt_context(other).status == "held"
    assert report["candidate_observations"] == 1


@pytest.mark.parametrize(
    "slots",
    [
        (_CARBONATE, "[Na+]", "[OH-]"),
        (_CARBONATE, _NAOH + ".O"),
        (_CARBONATE, _NAOH + "." + _NAOH),
        (_CARBONATE, "[Na+].[2H-]"),
        (_CARBONATE, "[Na+].CC(=O)[O-].[K+]"),
    ],
)
def test_one_supported_slot_cannot_authorize_an_incomplete_partition(
    slots: tuple[str, ...],
    tmp_path: Path,
) -> None:
    data, (route,) = _sample(slots)
    board, report = _compile(data, tmp_path)
    assert not report["candidate_uses"]
    assert report["held_uses"] == {"unsupported_source_slots": report["fragment_uses"]}
    assert not report["mixed_ions"]["unmatched_preview"]
    context = board.salt_context(route)
    assert context.status == "held" and context.witness_id == "witness"
    assert context.reason == "unsupported_source_slots"
    assert not context.slots and not context.substance_id


def test_competing_partitions_do_not_select_an_arbitrary_order(tmp_path: Path) -> None:
    data, (route,) = _sample((_CARBONATE, _NAOH), conflict=True)
    board, report = _compile(data, tmp_path)
    assert not report["candidate_uses"]
    assert report["held_uses"] == {"conflicting_partition": 4}
    assert board.salt_context(route).reason == "conflicting_partition"


def test_split_source_fields_block_transfer_of_an_intact_graph(tmp_path: Path) -> None:
    data, (matched, other) = _sample(("[Li+]", _LAH.rsplit(".", 1)[0]), another=True)
    data["rows"].append(_row(_LAH, 10, "expanded-conditions"))
    board, report = _compile(data, tmp_path)
    assert board.salt_context(matched).reason == "unsupported_source_slots"
    assert board.salt_context(other).reason == "multiple_ion_species"
    assert not report["candidate_uses"]
    assert report["mixed_ions"]["unmatched_count"] == 1


def test_unmatched_preview_ranks_by_uses_and_keeps_all_counts() -> None:
    groups = [
        dict(
            ions=["[Cl-]", "[Na+]", "[K+]"] + ["[OH-]"] * n,
            observations=n,
            issue="",
            partitions=[],
            examples=[str(n)],
        )
        for n in range(1, 23)
    ]
    # Three retained uses per observation versus two in the other groups.
    groups[15]["ions"][2] = "[Li+]"
    retained = Counter(("[Cl-]", "[Na+]", "[Li+]"))
    contexts = dict(groups=groups, partitions={})
    mixed = mixed_ion_report(contexts, [], retained)
    assert mixed["unmatched_count"] == 22
    preview = mixed["unmatched_preview"]
    assert len(preview) == 20
    assert [r["examples"] for r in preview[:2]] == [["16"], ["22"]]
    assert mixed["fragment_uses"] == 2 * sum(range(1, 23)) + 16
    assert mixed["held_uses"]["multiple_ion_species"] == mixed["fragment_uses"]
    groups.reverse()
    assert mixed_ion_report(contexts, [], retained) == mixed


def test_retention_cutoff_does_not_change_the_matching_partition(
    tmp_path: Path,
) -> None:
    data, (route,) = _sample((_CARBONATE, _NAOH))
    data["rows"] = data["rows"][:1]
    board, report = _compile(data, tmp_path)
    assert report["candidate_uses"] == report["fragment_uses"] == 1
    assert len(board.salt_context(route).slots) == 2


@pytest.mark.parametrize(
    "change", ["duplicate", "missing", "extra", "count", "version", "counterion"]
)
def test_partition_integrity_is_checked_before_publication(
    change: str, tmp_path: Path
) -> None:
    data, (route,) = _sample((_CARBONATE, _NAOH))
    ctx = data["ion_contexts"]
    ref = route["observation_id"]
    parts = ctx["partitions"]
    if change == "duplicate":
        ctx["groups"][0]["partitions"].append(ref)
    elif change == "missing":
        del parts[ref]
    elif change == "extra":
        parts["bogus"] = parts[ref]
    elif change == "count":
        ctx["groups"][0]["observations"] = 0
    elif change == "version":
        ctx["partition_version"] = "stale"
    elif change == "counterion":
        parts[ref]["slots"][0][0] = "[Br-]"
    with pytest.raises(ValueError):
        _compile(data, tmp_path)
