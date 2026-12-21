"""Local GFN2-xTB calculation on one isolated, closed-shell organic molecule."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdDetermineBonds

_LOCAL = Path(__file__).parent / ".runtime" / "stage" / "bin" / "xtb.exe"


class CalculationError(RuntimeError):
    """The executable, geometry or electronic result could not be verified."""


@dataclass(frozen=True)
class Atom:
    """Zero-based RDKit index. Added H atoms follow the input atoms."""

    index: int
    symbol: str
    map_number: int
    xyz: tuple[float, float, float]
    charge: float
    f_plus: float
    f_minus: float
    f_zero: float


@dataclass(frozen=True)
class Bond:
    """An input graph edge and its optimized length and Wiberg bond order."""

    i: int
    j: int
    angstrom: float
    wbo: float


@dataclass(frozen=True)
class Calculation:
    """One optimized geometry and its atom and bond descriptors."""

    smiles: str
    atoms: tuple[Atom, ...]
    bonds: tuple[Bond, ...]
    energy_hartree: float
    xtb_version: str
    binary_sha256: str
    seed: int
    rdkit_version: str = rdBase.rdkitVersion
    method: str = "GFN2-xTB, neutral closed shell, gas phase"
    schema: str = "xtb-poc/1"

    def __repr__(self) -> str:
        return (
            f"Calculation({self.smiles!r}, atoms={len(self.atoms)}, "
            f"bonds={len(self.bonds)}, xtb={self.xtb_version!r}, seed={self.seed})"
        )

    def bond(self, i: int, j: int) -> Bond:
        """Look up a graph edge in either direction."""
        for bond in self.bonds:
            if (i, j) in ((bond.i, bond.j), (bond.j, bond.i)):
                return bond
        raise KeyError((i, j))


def _molecule(smiles: str) -> Chem.Mol:
    options = Chem.SmilesParserParams()
    options.parseName = False
    mol = Chem.MolFromSmiles(smiles, options)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Expected one connected molecule in SMILES.")
    if Chem.GetFormalCharge(mol) or any(
        a.GetNumRadicalElectrons()
        or a.GetSymbol()
        not in {"C", "N", "O", "P", "B", "Si", "S", "Se", "H", "F", "Cl", "Br", "I"}
        for a in mol.GetAtoms()
    ):
        raise ValueError("Expected a neutral closed-shell main-group substrate.")
    return mol


def _geometry(smiles: str, seed: int) -> Chem.Mol:
    # Canonicalize before embedding so traversal and map labels don't select a pose.
    original = _molecule(smiles)
    plain = Chem.Mol(original)
    for atom in plain.GetAtoms():
        atom.SetAtomMapNum(0)
    canonical = Chem.MolFromSmiles(Chem.MolToSmiles(plain))
    order = json.loads(plain.GetProp("_smilesAtomOutputOrder"))
    if canonical is None or canonical.GetNumAtoms() != original.GetNumAtoms():
        raise CalculationError("Canonicalization changed the number of input atoms.")
    embedded = Chem.AddHs(canonical)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 1
    if AllChem.EmbedMolecule(embedded, params) < 0:
        raise CalculationError("ETKDGv3 could not embed the molecule.")
    # Renumber the complete geometry (including H), keeping H after input atoms.
    inverse = sorted(range(len(order)), key=order.__getitem__)
    mol = Chem.RenumberAtoms(embedded, inverse + list(range(len(order), embedded.GetNumAtoms())))
    for atom in original.GetAtoms():
        other = mol.GetAtomWithIdx(atom.GetIdx())
        if atom.GetAtomicNum() != other.GetAtomicNum():
            raise CalculationError("Atom order changed during embedding.")
        other.SetAtomMapNum(atom.GetAtomMapNum())
    return mol


def executable() -> Path:
    """Prefer an explicit XTB_EXE, then the private Windows install, then PATH."""
    override = os.getenv("XTB_EXE")
    path = (
        Path(override)
        if override
        else _LOCAL
        if _LOCAL.is_file()
        else Path(shutil.which("xtb") or "")
    )
    if not path.is_file():
        raise CalculationError(
            "Set XTB_EXE to the xTB executable or run python -m xtb_poc.setup_windows."
        )
    return path.resolve()


@lru_cache(maxsize=4)
def _digest(path: Path, mtime_ns: int) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run(exe: Path, work: Path, xyz: str, flag: str, log_name: str) -> str:
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    share = exe.parent.parent / "share" / "xtb"
    if share.is_dir():
        env["XTBPATH"] = str(share)
    args = [str(exe), xyz, "--gfn", "2", flag, "--chrg", "0", "--uhf", "0", "--norestart"]
    try:
        with (work / log_name).open("wb") as stream:
            process = subprocess.run(
                args,
                cwd=work,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=stream,
                stderr=subprocess.STDOUT,
                timeout=120,
                check=False,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise CalculationError(f"xTB {flag} failed: {exc}") from exc
    log = (work / log_name).read_text(encoding="utf-8", errors="replace")
    if (
        process.returncode
        or "normal termination of xtb" not in log.lower()
        or re.search(r"NOT CONVERGED|FAILED TO CONVERGE|SCC NOT CONVERG", log, re.I)
    ):
        raise CalculationError(f"xTB {flag} failed or did not converge. Inspect {log_name}.")
    return log


def _fukui(log: str, symbols: list[str]) -> list[tuple[float, float, float]]:
    """Validate all one-based atom references before converting to RDKit indices."""
    header = re.search(r"(?m)^[ \t]*#[ \t]+f\(\+\)\s+f\(-\)\s+f\(0\)[ \t]*\r?\n", log)
    if not header:
        raise CalculationError("Missing xTB Fukui table.")
    values = []
    for line in log[header.end() :].splitlines():
        if not line.strip():
            break
        match = re.fullmatch(r"\s*(\d+)\s*([A-Za-z]+)\s+(\S+)\s+(\S+)\s+(\S+)\s*", line)
        i = len(values)
        if (
            not match
            or i >= len(symbols)
            or int(match[1]) != i + 1
            or match[2].lower() != symbols[i].lower()
        ):
            raise CalculationError("Fukui rows disagree with the input atoms.")
        values.append((float(match[3]), float(match[4]), float(match[5])))
    if len(values) != len(symbols) or any(
        not math.isfinite(sum(column)) or abs(sum(column) - 1) > 0.00051 * len(symbols)
        for column in zip(*values)
    ):
        raise CalculationError("Incomplete or non-normalized Fukui values.")
    return values


def _edges(mol: Chem.Mol) -> set[tuple[int, int]]:
    result = set()
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        result.add((min(i, j), max(i, j)))
    return result


def _optimized(work: Path, mol: Chem.Mol) -> Chem.Mol:
    xyz = Chem.MolFromXYZFile(str(work / "xtbopt.xyz"))
    if xyz is None or [a.GetSymbol() for a in xyz.GetAtoms()] != [
        a.GetSymbol() for a in mol.GetAtoms()
    ]:
        raise CalculationError("Unexpected atoms in optimized geometry.")
    if not all(math.isfinite(x) for row in xyz.GetConformer().GetPositions() for x in row):
        raise CalculationError("Invalid optimized coordinates.")
    rdDetermineBonds.DetermineConnectivity(xyz)
    if _edges(xyz) != _edges(mol):
        raise CalculationError("Optimized connectivity disagrees with input. Inspect geometry.")
    return xyz


def _compute(smiles: str, seed: int, work: Path) -> Calculation:
    exe = executable()
    mol = _geometry(smiles, seed)
    Chem.MolToXYZFile(mol, str(work / "initial.xyz"), precision=10)
    opt = _run(exe, work, "initial.xyz", "--opt", "opt.log")
    if "GEOMETRY OPTIMIZATION CONVERGED" not in opt or not (work / ".xtboptok").exists():
        raise CalculationError("Geometry did not converge.")
    version = re.search(r"xtb version\s+(\S+)", opt)
    energy = re.search(r"\|\s+TOTAL ENERGY\s+(\S+) Eh", opt)
    if not version or not energy or not math.isfinite(float(energy[1])):
        raise CalculationError("Missing version or energy in xTB output.")
    xyz = _optimized(work, mol)
    conf = xyz.GetConformer()
    charges = list(map(float, (work / "charges").read_text().split()))
    if (
        len(charges) != mol.GetNumAtoms()
        or not math.isfinite(sum(charges))
        or abs(sum(charges)) > 1e-4
    ):
        raise CalculationError("Invalid neutral-state charges.")
    orders = {}
    for line in (work / "wbo").read_text().splitlines():
        left, right, order = line.split()
        i, j = sorted((int(left) - 1, int(right) - 1))
        if not 0 <= i < j < len(charges) or not math.isfinite(float(order)):
            raise CalculationError("Unexpected Wiberg bond order.")
        orders[i, j] = float(order)
    bonds = tuple(
        Bond(i, j, conf.GetAtomPosition(i).Distance(conf.GetAtomPosition(j)), orders[i, j])
        for i, j in sorted(_edges(mol))
    )
    # --vfukui rewrites the charges and wbo files. Preserve the optimized neutral ones.
    for name in ("charges", "wbo"):
        (work / name).rename(work / f"opt.{name}")
    log = _run(exe, work, "xtbopt.xyz", "--vfukui", "fukui.log")
    fukui = _fukui(log, [a.GetSymbol() for a in mol.GetAtoms()])
    atoms = tuple(
        Atom(
            i,
            atom.GetSymbol(),
            atom.GetAtomMapNum(),
            tuple(conf.GetAtomPosition(i)),
            charges[i],
            *fukui[i],
        )
        for i, atom in enumerate(mol.GetAtoms())
    )
    return Calculation(
        smiles,
        atoms,
        bonds,
        float(energy[1]),
        version[1],
        _digest(exe, exe.stat().st_mtime_ns),
        seed,
    )


def calculate(smiles: str, *, seed: int = 42, save: Path | None = None) -> Calculation:
    """Run in isolation. Pass a new directory to retain inputs, coordinates and raw logs."""
    if not 0 <= seed <= 2**31 - 1:
        raise ValueError("Use a nonnegative 32-bit signed seed.")
    _molecule(smiles)
    if save is not None:
        save = Path(save)
        save.mkdir(parents=True, exist_ok=False)
    try:
        if save is not None:
            return _compute(smiles, seed, save.resolve())
        with TemporaryDirectory(prefix="xtb_poc_") as folder:
            return _compute(smiles, seed, Path(folder))
    except CalculationError:
        raise
    except (KeyError, OSError, ValueError, RuntimeError) as exc:
        raise CalculationError(f"Could not verify xTB output: {exc}") from exc
