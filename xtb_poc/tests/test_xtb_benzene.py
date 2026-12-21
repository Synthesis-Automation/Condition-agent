"""Verify that the paper locants survive ring traversal and drawing."""

import json
from pathlib import Path

import pytest
from rdkit import Chem

from xtb_poc import aryl_bromides
from xtb_poc.checks.benzene import _EXAMPLES, _agents, _locants, prepare


def test_paper_sites() -> None:
    """Five anisoles and five styrenes include a measured tie and varied distal sites."""
    assert len(_EXAMPLES) == 10
    for name, smiles, other, observed, ratio in _EXAMPLES:
        locants = _locants(smiles, other)
        assert [locants[s.carbon] for s in aryl_bromides(smiles)] == [2, other]
        assert observed in (None, 2, other)
        if ratio == "1 to 1":
            assert observed is None
        if name.startswith("9"):
            assert observed == other


def test_canonical_query_to_paper(tmp_path: Path) -> None:
    """Canonical traversals may visit the distal bromide first."""
    data = []
    queries = []
    answers = []
    for name, smiles, other, observed, _ in _EXAMPLES:
        canonical = Chem.CanonSmiles(smiles)
        mol = Chem.MolFromSmiles(canonical)
        # Locate C1 by the bond to the alkene in the five styrenes.
        if not name.startswith("9"):
            continue
        ipso = next(
            a.GetIdx()
            for a in mol.GetAtoms()
            if a.GetIsAromatic()
            and any(n.GetAtomicNum() == 6 and not n.GetIsAromatic() for n in a.GetNeighbors())
        )
        sites = aryl_bromides(canonical)
        distal = next(s.carbon for s in sites if not mol.GetBondBetweenAtoms(ipso, s.carbon))
        data.append(dict(smiles=smiles, other=other, observed=observed))
        queries.append(dict(id=name, smiles=canonical))
        answers.append(dict(id=name, carbon_index=distal))
    for arm in ("rdkit", "precedents", "quantum"):
        root = tmp_path / arm
        root.mkdir()
        for name, rows in (("queries", queries), ("answers", answers)):
            (root / f"{name}.jsonl").write_text("\n".join(map(json.dumps, rows)), "utf-8")
    assert list(_agents(tmp_path, data).values()) == [5, 5, 5]


def test_external_packets(tmp_path: Path) -> None:
    """Provide no product fields, preserve the control and reject exact overlaps."""
    panel = tmp_path / "panel"
    panel.mkdir()
    row = dict(
        id="1",
        smiles="Brc1cc(Br)ccn1",
        stratum="C-C (C-B cleavage)",
        carbon_index=1,
        observations=[],
    )
    labels = panel / "labels.jsonl"
    labels.write_text(json.dumps(row))
    out = tmp_path / "blind"
    prepare(tmp_path, out)
    queries = (out / "rdkit/queries.jsonl").read_text()
    assert not (out / "rdkit/examples.jsonl").exists()
    assert queries == (out / "quantum/queries.jsonl").read_text()
    assert len(queries.splitlines()) == 10
    assert all(set(json.loads(q)) == {"id", "smiles"} for q in queries.splitlines())
    row["smiles"] = Chem.CanonSmiles(_EXAMPLES[0][1])
    labels.write_text(json.dumps(row))
    with pytest.raises(ValueError, match="Query substrate"):
        prepare(tmp_path, tmp_path / "leaky")
