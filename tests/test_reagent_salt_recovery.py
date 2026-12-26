"""Audit source-level salt support without promoting any fragment to an identity."""

from copy import deepcopy
from pathlib import Path

import pytest

from condition_registry.ionic_groups import binary_salt_candidate
from precedent_poc.web.search import _salt_evidence
from reagent_poc.enrich import CatalogStore
from reagent_poc.pipeline import compile_catalog, digest, reported_digest
from reagent_poc.salt_demand import IonContexts
from reagent_poc.salts import CORPUS, SCOPE
from tests.test_reagent_salt_context import _route, _POTASSIUM_CARBONATE
from tests.test_reagent_salt_witness import _expanded


def _sources() -> dict:
    return {s: dict(sha256=s, occurrences=100) for s in ("expanded-conditions", SCOPE)}


def _row(graph: str, count: int, scope: str = SCOPE) -> dict:
    return {
        "scope": scope,
        "corpus": CORPUS if scope == SCOPE else "uspto_condition_reactions_cleaned",
        "role": "",
        "occurrences": count,
        "parents": count,
        "examples": ["fixture"],
        "identifiers": [{"identifier_type": "smiles", "value": graph}],
    }


def _sample(*, conflict: bool = False) -> tuple[dict, dict]:
    route = _route(*_POTASSIUM_CARBONATE)
    route["source"]["source_groups"]["patent_id"] = "US123"
    witness = _expanded(
        reaction="OC(=O)O>>CC",
        solvent1="",
        reagent1="",
        salt=".".join(_POTASSIUM_CARBONATE),
    )
    left, _, right = route["raw_fields"]["reaction_smiles"].split(">")
    witness["raw_fields"]["canonical_rxn"] = left + ">>" + right
    contexts = IonContexts()
    contexts.observe("expanded-conditions", witness)
    if conflict:
        alternative = deepcopy(witness)
        alternative["observation_id"] = "inconsistent"
        alternative["conditions"]["components"].clear()
        contexts.observe("expanded-conditions", alternative)
    contexts.observe(SCOPE, route)
    # This second observation has the same potassium and carbonate plus a
    # low-frequency ion. Dropping that ion at the review cutoff would bias results.
    other = _route(*_POTASSIUM_CARBONATE, "[Cl-]")
    other["observation_id"] = "other"
    contexts.observe(SCOPE, other)
    rows = [
        _row("[K+]", 2),
        _row("O=C([O-])[O-]", 2),
        _row(".".join(_POTASSIUM_CARBONATE), 1, "expanded-conditions"),
    ]
    return dict(
        schema_version="reagent_demand.v1",
        sources=_sources(),
        rows=rows,
        ion_contexts=contexts.export(_sources()),
    ), route


def test_recovery_is_separate_from_original_coverage_and_ranking(
    tmp_path: Path,
) -> None:
    data, route = _sample()
    original = {k: v for k, v in data.items() if k != "ion_contexts"}
    assert reported_digest(data) == digest(original)
    previous = compile_catalog(original, portfolio=tmp_path / "absent")
    result = compile_catalog(data, portfolio=tmp_path / "absent")
    assert result["rows"] == previous["rows"]
    assert result["ranked"] == previous["ranked"]
    assert result["panel"] == previous["panel"]
    board = CatalogStore(tmp_path).publish(result)
    coverage = board.coverage()
    report = coverage["salt_recovery"]
    assert report["fragment_uses"] == 4
    assert report["candidate_uses"] == 2
    assert report["candidate_observations"] == report["corroborated_observations"] == 1
    assert report["held_uses"] == {"multiple_ion_species": 2}
    assert sum(f["resolved"] for f in coverage["fields"]) == 1
    (salt,) = report["candidates"]
    assert salt["substance_id"] == "cas:584-08-7"
    assert salt["intact_uses"] == 1
    assert salt["ions"].count("[K+]") == 2
    assert salt["witness_examples"] == [
        dict(route_id=route["observation_id"], witness_id="witness")
    ]
    context = _salt_evidence(route, tmp_path)["salt_context"]
    assert context["witness_id"] == "witness" and context["status"] == "candidate"
    assert board.library.lookup(smiles="[K+]").substance is None


def test_conflicting_witness_holds_the_entire_field(tmp_path: Path) -> None:
    data, route = _sample(conflict=True)
    board = CatalogStore(tmp_path).publish(
        compile_catalog(data, portfolio=tmp_path / "absent")
    )
    report = board.coverage()["salt_recovery"]
    assert not report["candidates"] and not report["candidate_uses"]
    assert report["held_uses"]["conflicting_partition"] == 2
    context = _salt_evidence(route, tmp_path)["salt_context"]
    assert context["reason"] == "conflicting_partition" and not context["substance_id"]
    assert context["witness_id"] == "inconsistent"


def test_recovery_rejects_stale_or_inflated_evidence(tmp_path: Path) -> None:
    data, _ = _sample()
    data["sources"][SCOPE]["sha256"] = "different"
    with pytest.raises(ValueError, match="snapshots"):
        compile_catalog(data, portfolio=tmp_path / "absent")
    data, _ = _sample()
    data["ion_contexts"]["groups"][0]["observations"] += 1
    with pytest.raises(ValueError, match="exceeds"):
        compile_catalog(data, portfolio=tmp_path / "absent")
    data, _ = _sample()
    data["ion_contexts"]["matches"].clear()
    with pytest.raises(ValueError, match="witness"):
        compile_catalog(data, portfolio=tmp_path / "absent")


@pytest.mark.parametrize(
    ("ions", "sid"),
    [
        (("[Cl-]", "[Na+]"), "cas:7647-14-5"),
        (("[NH4+]", "O=C[O-]"), "cas:540-69-2"),
        (("C[Si](C)(C)[N-][Si](C)(C)C", "[Li+]"), "cas:4039-32-1"),
        (("[Pd+2]", "[OH-]", "[OH-]"), "cas:12135-22-7"),
        (("[Mn+4]", "[O-2]", "[O-2]"), "cas:1313-13-9"),
        (("[Zn+2]", "CC(=O)[O-]", "CC(=O)[O-]"), "cas:557-34-6"),
        (("[Ag+]", "O=C([O-])C(F)(F)F"), "cas:2966-50-9"),
        (("[Rh+2]", "CC(=O)[O-]", "CC(=O)[O-]"), None),
        (("[Mo](=O)(=O)([O-])[O-]", "[Na+]", "[Na+]"), None),
        (("Cc1ccc(S(=O)(=O)[O-])cc1", "c1cc[nH+]cc1"), "cas:24057-28-1"),
        (("[Cl-]", "[Na+]", "[K+]", "[OH-]"), None),
        (("[2H-]", "[Na+]"), None),
        (("[Na+]", "[OH-]", "O"), None),
    ],
)
def test_exact_binary_graph_gate(ions: tuple[str, ...], sid: str | None) -> None:
    assert binary_salt_candidate(ions).substance_id == sid
