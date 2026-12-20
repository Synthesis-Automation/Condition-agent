"""Exercise additive evidence, scratch handoff and independent source preferences."""

import json
from pathlib import Path
import runpy
from threading import Event

import pytest
from pydantic import ValidationError

from chem_coworker.scientific_workspace.runtime.agent_runtime import AgentResult
from precedent_poc import Database
from precedent_poc.tests.test_web_search import _AMINE, _snapshot
from precedent_poc.web import agent as pilot
from precedent_poc.web.agent import Turn
from precedent_poc.web.evidence import Evidence, collect


@pytest.fixture(scope="module")
def sample(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return _snapshot(
        tmp_path_factory.mktemp("evidence"),
        [("earlier", _AMINE, 1), ("extra", _AMINE, 2), ("next", _AMINE, None)],
    )


@pytest.fixture
def refs(sample: Path) -> list[str]:
    with Database(sample) as db:
        return [db.get(key).ref for key in ("earlier", "extra", "next")]


def test_followup_notes_survive_new_python_processes_without_replacing(
    sample: Path, refs: list[str], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(pilot, "_WINDOWS", False)
    first, other, new = refs
    why = "Different amine <b>literal</b>\n' ); print('untrusted')"
    turn = Turn.model_validate(
        dict(question="Compare", evidence=[dict(id="earlier", ref=first)])
    )
    prompt = pilot._prepare(tmp_path, sample, turn)
    assert first not in prompt and "Earlier sources in Python: 1." in prompt
    with Database(sample) as db:
        saved = Evidence(db, tmp_path.resolve())
        assert list(saved) == [first] and saved[first] == []
        saved.keep(other, why, complements=first)
        saved.keep(other, why, complements=first)
        again = Evidence(db, tmp_path.resolve())
        assert list(again) == [first, other]
        assert again[other] == [dict(why=why, complements=first)]
        again.keep(new, "Closer substrate", replaces=first)
        assert list(again) == refs and not again[first]
        assert again[new] == [dict(why="Closer substrate", replaces=first)]
        assert db.get(first).observation_id == "earlier"
        records, bad = collect(db, tmp_path.resolve(), {first})
        assert not bad and [r["id"] for r in records] == ["extra", "next"]
    assert why not in (tmp_path / "access.py").read_text("utf-8")


def test_preference_and_reasons_stay_out_of_prompt_and_code(
    sample: Path, refs: list[str], tmp_path: Path
) -> None:
    first, other, new = refs
    note = "untrusted provenance"
    turn = Turn.model_validate(
        dict(
            question="Check",
            evidence=[
                dict(ref=first, id="earlier"),
                dict(ref=other, id="extra", links=[dict(why=note, complements=first)]),
                dict(
                    ref=new,
                    id="next",
                    links=[dict(why=note, replaces=first, preferred=True)],
                ),
            ],
        )
    )
    prompt = pilot._prepare(tmp_path, sample, turn)
    assert not any(key in prompt for key in [first, other, new, note])
    assert note not in (tmp_path / "access.py").read_text("utf-8")
    helper = runpy.run_path(str(tmp_path / "access.py"))
    with helper["db"] as db:
        evidence = helper["evidence"]
        assert [db.get(ref).observation_id for ref in evidence] == [
            "earlier",
            "extra",
            "next",
        ]
        assert evidence[new] == [dict(why=note, replaces=first, preferred=True)]
        assert evidence[other] == [dict(why=note, complements=first)]


def test_invalid_or_unrelated_discoveries_never_hide_a_valid_lead(
    sample: Path, refs: list[str], tmp_path: Path
) -> None:
    first, other, new = refs
    folder = tmp_path.resolve()
    (folder / "earlier.json").write_text("{}", encoding="utf-8")
    with Database(sample) as db:
        saved = Evidence(db, folder)
        saved.keep(first, "one-stage lead")
        for kwargs in (
            dict(ref=first, why="own", replaces=first),
            dict(ref=other, why="unseen", complements=new),
            dict(ref=other, why="mixed", complements=first, replaces=first),
            dict(ref=other, why=" "),
            dict(ref=other, why="a" * 401),
            dict(ref="r9.1111111111", why="stale"),
            dict(ref="next", why="raw ID"),
        ):
            with pytest.raises(ValueError):
                saved.keep(**kwargs)
        with (folder / "discoveries.jsonl").open("a", encoding="utf-8") as file:
            file.write("not json\n")
            file.write(
                json.dumps(dict(ref=new, why="forged", preferred=True, replaces=first))
                + "\n"
            )
            file.write(
                json.dumps(dict(ref=other, why="actual", complements=first)) + "\n"
            )
        rows, invalid = collect(db, folder, set())
        assert invalid and [r["ref"] for r in rows] == [first, other]
        assert "preferred" not in rows[1]
        (folder / "discoveries.jsonl").write_bytes(b"x" * 200_000)
        assert collect(db, folder, set()) == ([], True)


def test_validate_earlier_links_and_identity(
    sample: Path, refs: list[str], tmp_path: Path
) -> None:
    first, other, new = refs
    one = dict(id="earlier", ref=first)
    second = dict(id="extra", ref=other)
    third = dict(id="next", ref=new)
    prefer = dict(why="reported", replaces=first, preferred=True)
    for entries in (
        [one, one],
        [one, dict(second, id="earlier")],
        [dict(one, links=[prefer])],
        [dict(second, links=[prefer])],
        [one, dict(second, links=[prefer]), dict(third, links=[prefer])],
        [dict(one, links=[dict(prefer, replaces=other)]), dict(second, links=[prefer])],
        [
            one,
            dict(
                second, links=[dict(why="partial", complements=first, preferred=True)]
            ),
        ],
    ):
        with pytest.raises(ValidationError):
            Turn.model_validate(dict(question="Q", evidence=entries))
    for bad in [dict(one, id="next"), dict(one, ref="r9.0000000000")]:
        with pytest.raises(ValueError, match="sample"):
            pilot._prepare(
                tmp_path,
                sample,
                Turn.model_validate(dict(question="Q", evidence=[bad])),
            )
    assert not list(tmp_path.iterdir())


def test_complete_turn_collects_only_validated_notes(
    sample: Path, refs: list[str], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    first, other, new = refs
    folders = []

    def offline(self, **kwargs):
        scratch = kwargs["execution_directory"]
        folders.append(scratch)
        helper = runpy.run_path(str(scratch / "access.py"))
        with helper["db"]:
            helper["evidence"].keep(other, "extra", complements=first)
            helper["evidence"].keep(new, "candidate", replaces=first)
        return AgentResult({"answer_markdown": "Cite " + first}, "id", {})

    agent = object.__new__(pilot.Agent)
    agent._path = sample
    monkeypatch.setattr(agent, "validate", lambda turn: None)
    agent._runtime = type(
        "Offline", (), {"for_turn": lambda self, **kw: self, "_run_turn": offline}
    )()
    turn = Turn.model_validate(
        dict(question="Q", evidence=[dict(ref=first, id="earlier")])
    )
    result = agent.run(turn, tmp_path, Event(), lambda _: None)
    assert result.answer == "Cite " + first and not result.warning
    assert result.additions == [
        dict(ref=other, id="extra", why="extra", complements=first),
        dict(ref=new, id="next", why="candidate", replaces=first),
    ]
    assert len(folders) == 1 and not folders[0].exists()
