"""Site preservation, parser guards and a small real-engine smoke test."""

import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

import pytest
from rdkit import Chem

from xtb_poc import CalculationError, aryl_bromides, calculate, compare, picks
from xtb_poc import engine
from xtb_poc.__main__ import main
from xtb_poc.checks.predict import predict

PYRIDINE = "Brc1cc(Br)ccn1"


def test_rdkit_site_and_controls() -> None:
    """Include heteroaryl bromides while excluding benzyl bromides."""
    sites = aryl_bromides(PYRIDINE)
    assert [(s.carbon, s.bromine) for s in sites] == [(1, 0), (3, 4)]
    assert picks(sites) == dict(
        gasteiger=1, xtb_charge=None, f_plus=None, wbo=None, ortho_count=None
    )
    assert not aryl_bromides("BrCc1ccccc1")
    one = aryl_bromides("Brc1c(C)cccc1OC")
    assert one[0].ortho_count == 2
    assert all(p is None for p in picks(one).values())


def test_symmetric_atoms_stay_tied_despite_noise_or_maps() -> None:
    """A map label or a particular embedding cannot break graph symmetry."""
    a, b = aryl_bromides("Br[c:201]1cc[c:313](Br)cc1")
    assert a.symmetry_class == b.symmetry_class
    assert not any(
        p is not None
        for p in picks(
            (
                replace(a, xtb_charge=0.1, wbo=0.85),
                replace(b, xtb_charge=0.2, wbo=0.95),
            )
        ).values()
    )


def test_independent_hypotheses_and_numerical_abstention() -> None:
    a, b = aryl_bromides(PYRIDINE)
    sites = (
        replace(a, xtb_charge=0.1, f_plus=0.080, wbo=1.0),
        replace(b, xtb_charge=0.2, f_plus=0.079, wbo=1.1),
    )
    assert picks(sites) == picks(sites[::-1])
    assert picks(sites) == dict(gasteiger=1, xtb_charge=3, f_plus=None, wbo=1, ortho_count=None)


@pytest.mark.parametrize("invalid", ["", "c1c", "Br.[Na+]", "[CH3]", "C[NH3+]", "[Pd]"])
def test_scope(invalid: str) -> None:
    with pytest.raises(ValueError):
        aryl_bromides(invalid)


def test_parser_and_reference_guards() -> None:
    table = "Fukui functions:\n  #    f(+)    f(-)    f(0)\n 1Br .7 .5 .6\n 2C .3 .5 .4\n\n"
    assert engine._fukui(table, ["Br", "C"])[1] == (0.3, 0.5, 0.4)
    for bad in (
        "",
        table.replace("2C", "1C"),
        table.replace("2C", "2N"),
        table.replace(".7", "NaN"),
        table.replace(".7", ".2"),
        table.split(" 2C")[0],
    ):
        with pytest.raises(CalculationError):
            engine._fukui(bad, ["Br", "C"])


def test_input_atom_order_preserved() -> None:
    """Noncanonical input still exposes caller indices, including stereocentres."""
    s = "N[C@@H](C)c1c(Br)cc[c:44](Br)n1"
    geom = engine._geometry(s, 42)
    assert Chem.MolToSmiles(Chem.RemoveHs(geom)) == Chem.CanonSmiles(s)
    for original in Chem.MolFromSmiles(s).GetAtoms():
        found = geom.GetAtomWithIdx(original.GetIdx())
        assert found.GetSymbol() == original.GetSymbol()
        assert found.GetAtomMapNum() == original.GetAtomMapNum()


def test_missing_executable_and_raw_directory_guard(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("XTB_EXE", str(tmp_path / "does_not_exist"))
    with pytest.raises(CalculationError, match="XTB_EXE"):
        calculate(PYRIDINE)
    with pytest.raises(FileExistsError):
        calculate(PYRIDINE, save=tmp_path)
    with pytest.raises(ValueError):
        calculate(PYRIDINE, seed=-1)


def test_quarantine_changed_connectivity(tmp_path: Path) -> None:
    mol = engine._geometry(PYRIDINE, 42)
    mol.GetConformer().SetAtomPosition(0, (25, 25, 25))
    Chem.MolToXYZFile(mol, str(tmp_path / "xtbopt.xyz"))
    with pytest.raises(CalculationError, match="connectivity"):
        engine._optimized(tmp_path, mol)


def test_block_product_leakage(tmp_path: Path) -> None:
    path = tmp_path / "labels.jsonl"
    path.write_text(json.dumps(dict(id="0" * 16, smiles=PYRIDINE, carbon_index=1)))
    with pytest.raises(ValueError, match="SMILES only"):
        predict(path, tmp_path)


def test_real_optimization(tmp_path: Path) -> None:
    """Optional when xTB is not installed. Exercise both neutral and Fukui outputs."""
    try:
        engine.executable()
    except CalculationError:
        pytest.skip("Install xTB for the real-engine smoke test.")
    folder = tmp_path / "raw"
    c = calculate(PYRIDINE, save=folder)
    assert (folder / "opt.log").is_file() and (folder / "fukui.log").is_file()
    assert len(c.atoms) == 11 and abs(sum(a.charge for a in c.atoms)) < 1e-5
    assert 1.7 < c.bond(0, 1).angstrom < 2.1 and c.bond(1, 0) == c.bond(0, 1)
    with pytest.raises(KeyError):
        c.bond(0, 4)
    first, second = compare(c)
    assert first.xtb_charge > second.xtb_charge and first.f_plus < second.f_plus
    alt = calculate("n1[c:12](Br)c[c:14](Br)cc1")
    assert [a.map_number for a in alt.atoms if a.map_number] == [12, 14]
    assert [s.xtb_charge for s in compare(alt)] == pytest.approx(
        [s.xtb_charge for s in compare(c)], abs=0.0002
    )
    json.dumps(asdict(c), allow_nan=False)


def test_real_cli_two_starts(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Keep both geometries and expose any changed decisions in the JSON record."""
    try:
        engine.executable()
    except CalculationError:
        pytest.skip("Install xTB for the real-engine CLI test.")
    folder = tmp_path / "aldehyde"
    monkeypatch.setattr(
        sys,
        "argv",
        ["xtb_poc", "O=Cc1cc(Br)ccc1Br", "--check-seed", "123", "--save", str(folder), "--json"],
    )
    main()
    result = json.loads(capsys.readouterr().out)
    assert result == json.loads((folder / "result.json").read_text("utf-8"))
    assert result["calculation"]["seed"] == 42 and result["check"]["calculation"]["seed"] == 123
    assert (folder / "check/xtbopt.xyz").exists()
    assert "<svg" in (folder / "sites.svg").read_text("utf-8")
    assert set(result["changed_rules"]) == {
        key for key in result["picks"] if result["picks"][key] != result["check"]["picks"][key]
    }


def test_repeat_seed_must_differ(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(sys, "argv", ["xtb_poc", PYRIDINE, "--check-seed", "42"])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 2
