"""Compare aromatic C-Br sites using independent substrate-only descriptors."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from . import Calculation, CalculationError, Site, aryl_bromides, calculate, compare, picks
from .sites import PROTOCOL


def _diagram(smiles: str, sites: tuple[Site, ...]) -> str:
    mol = Chem.MolFromSmiles(smiles)
    colors = {}
    for site in sites:
        for i in (site.carbon, site.bromine):
            mol.GetAtomWithIdx(i).SetProp("atomNote", str(i))
        colors[site.carbon] = (0.55, 0.87, 0.85)
        colors[site.bromine] = (1.0, 0.83, 0.51)
    draw = rdMolDraw2D.MolDraw2DSVG(600, 360)
    draw.DrawMolecule(mol, highlightAtoms=list(colors), highlightAtomColors=colors)
    draw.FinishDrawing()
    return draw.GetDrawingText()


def _record(calc: Calculation) -> dict:
    sites = compare(calc)
    return dict(calculation=asdict(calc), sites=list(map(asdict, sites)), picks=picks(sites))


def _preview(calc: Calculation) -> None:
    sites = compare(calc)
    choices = picks(sites)
    print(f"{calc.method}  |  xTB {calc.xtb_version}  |  seed {calc.seed}")
    print("C    Br    Gasteiger    xTB charge      f(+)       WBO    ortho")
    for s in sites:
        g = "missing" if s.gasteiger is None else f"{s.gasteiger:.6f}"
        print(
            f"{s.carbon:<5}{s.bromine:<5}{g:>10} {s.xtb_charge:>13.6f} {s.f_plus:>9.3f} "
            f"{s.wbo:>9.5f} {s.ortho_count:>7}"
        )
    if len(sites) > 1:
        print("Carbon picks by rule (null means no pick)")
        print(json.dumps(choices))
        if len({s.symmetry_class for s in sites}) < len(sites):
            print("Symmetry-equivalent sites cannot be distinguished by the molecular graph.")
        if len(set(choices.values()) - {None}) > 1:
            print("Rules disagree. Check the partner, conditions and competing pathways.")


def main() -> None:
    """Emit a compact preview or a machine-readable record."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("smiles", help="One neutral substrate, with no product or conditions.")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--check-seed", type=int, help="Also optimize another starting geometry.")
    parser.add_argument("--json", action="store_true", help="Include all atoms and bonds.")
    parser.add_argument("--save", type=Path, help="New folder for logs, result.json and sites.svg.")
    args = parser.parse_args()
    try:
        if args.check_seed is not None and (
            args.check_seed == args.seed or not 0 <= args.check_seed <= 2**31 - 1
        ):
            parser.error("Choose a different nonnegative 32-bit signed seed for the second start.")
        sites = aryl_bromides(args.smiles)
        if not sites:
            parser.error("No aromatic C-Br bond. Use calculate() for other molecules.")
        calc = calculate(args.smiles, seed=args.seed, save=args.save)
        notice = (
            "Independent hypotheses only. RDKit indices start at zero. "
            "No catalyst, partner or solvent modeled."
        )
        result = dict(protocol=PROTOCOL, **_record(calc), notice=notice)
        check = None
        if args.check_seed is not None:
            folder = args.save / "check" if args.save else None
            check = calculate(args.smiles, seed=args.check_seed, save=folder)
            result["check"] = _record(check)
            result["changed_rules"] = [
                key
                for key, index in result["picks"].items()
                if index != result["check"]["picks"][key]
            ]
        if args.save:
            (args.save / "sites.svg").write_text(_diagram(args.smiles, sites), "utf-8")
            (args.save / "result.json").write_text(
                json.dumps(result, indent=2, allow_nan=False), "utf-8"
            )
    except (CalculationError, ValueError, OSError) as exc:
        parser.error(str(exc))
    if args.json:
        print(json.dumps(result, allow_nan=False))
        return
    _preview(calc)
    if check:
        _preview(check)
        if result["changed_rules"]:
            print("Sensitive to starting geometry: " + ", ".join(result["changed_rules"]))
        else:
            print("No changes between these two starts. Other conformations may exist.")
    print(notice)


if __name__ == "__main__":
    main()
