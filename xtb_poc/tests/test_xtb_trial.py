"""Verify that blind packets, scoring and the local report preserve evidence."""

import hashlib
import json
from dataclasses import asdict
from pathlib import Path

import pytest

from xtb_poc import aryl_bromides, picks
from xtb_poc.checks import review, trial
from xtb_poc.sites import PROTOCOL


def _write(path: Path, rows: list[dict]) -> str:
    path.write_text("".join(json.dumps(r) + "\n" for r in rows), "utf-8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _mini_panel(run: Path) -> None:
    inputs = []
    predictions = []
    labels = []
    for i, smiles in enumerate(["Brc1cc(Br)ccn1", "Brc1cnc(Br)c(C)c1", "Brc1cccnc1Br"]):
        key = str(i) * 16
        sites = aryl_bromides(smiles)
        inputs.append(dict(id=key, smiles=smiles))
        observations = [
            dict(
                reference="shared" if i < 2 else "unique",
                stratum=trial._PRIMARY,
                ref=f"r{i}",
                yield_pct=75,
            )
        ]
        labels.append(
            dict(
                id=key,
                smiles=smiles,
                carbon_index=sites[0].carbon,
                observations=observations,
                stratum=trial._PRIMARY,
                refs=[f"r{i}"],
            )
        )
        predictions.append(
            dict(id=key, status="no xTB", sites=list(map(asdict, sites)), picks=picks(sites))
        )
    folder = run / "panel"
    folder.mkdir()
    hashes = {
        name: _write(folder / name, rows)
        for name, rows in (("inputs.jsonl", inputs), ("labels.jsonl", labels))
    }
    (folder / "summary.json").write_text(json.dumps({"sha256": hashes}))
    manifest = dict(
        protocol=PROTOCOL,
        seed=42,
        input_sha256=hashes["inputs.jsonl"],
        predictions_sha256=_write(run / "predictions.jsonl", predictions),
    )
    (run / "manifest.json").write_text(json.dumps(manifest))


def test_packet_split_and_rendering(tmp_path: Path) -> None:
    """Same-source records are suppressed even when their substrate differs."""
    _mini_panel(tmp_path)
    all_test = []
    for reverse, name in [(False, "trial"), (True, "reverse")]:
        trial.prepare(tmp_path, reverse)
        root = tmp_path / name
        for arm in trial._ARMS:
            folder = root / arm
            queries = trial._read(folder / "queries.jsonl")
            assert all(set(r) == {"id", "smiles"} for r in queries)
            if arm == "rdkit":
                all_test.extend(r["id"] for r in queries)
                assert not (folder / "examples.jsonl").exists()
            else:
                examples = trial._read(folder / "examples.jsonl")
                assert [e["refs"] for e in examples] == ([] if reverse else [["r2"]])
            answers = [
                dict(
                    id=r["id"],
                    carbon_index=aryl_bromides(r["smiles"])[0].carbon,
                    confidence="low",
                    reason="<test>",
                )
                for r in queries
            ]
            _write(folder / "answers.jsonl", answers)
        assert trial.score(tmp_path, reverse)["matched"]["rdkit"] == len(queries)
    assert len(set(all_test)) == len(all_test) == 3
    html = review.render(tmp_path).read_text("utf-8")
    assert html.count("<article ") == 3 and "&lt;test&gt;" in html
    (tmp_path / "predictions.jsonl").write_text((tmp_path / "predictions.jsonl").read_text() + " ")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        review.render(tmp_path)


def test_reject_foreign_answer(tmp_path: Path) -> None:
    _mini_panel(tmp_path)
    trial.prepare(tmp_path)
    path = tmp_path / "trial/rdkit/answers.jsonl"
    for bad in [0, True, 1.0]:
        _write(path, [dict(id="0" * 16, carbon_index=bad, confidence="high", reason="bad index")])
        with pytest.raises(ValueError, match="Bad answer"):
            trial.score(tmp_path)
    _write(path, [dict(id="unknown")])
    with pytest.raises(ValueError, match="answer IDs"):
        trial.score(tmp_path)
