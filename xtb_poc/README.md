# Which aryl bromide might react?

This pilot adds local GFN2-xTB calculations to RDKit. Give it one molecule.
Compare two C–Br bonds, inspect a neighboring atom or write a different test in
Python. No product, reaction class, online service or database is required.
It runs separately from the condition recommender and Precedent Lab.

## Try it

Use the repository Python environment with RDKit. On Windows x64, run
`python -m xtb_poc.setup_windows` once for a private, checksum-verified
[xTB 6.8.0 binary](https://github.com/grimme-lab/xtb/releases/tag/v6.8.0).
The pilot also accepts an absolute executable path in `XTB_EXE` or
`xtb` on PATH. The explicit variable takes precedence over the private
installation. No network access is needed during calculations.

```powershell
python -m xtb_poc 'Brc1cc(Br)ccn1'
python -m xtb_poc 'Brc1cc(Br)ccn1' --json
python -m xtb_poc 'O=Cc1cc(Br)ccc1Br' --check-seed 123 --save xtb_poc/data/aldehyde
```

```python
from xtb_poc import aryl_bromides, calculate, compare, picks

smiles = "Brc1cc(Br)ccn1"
print(aryl_bromides(smiles))      # RDKit alone
calc = calculate(smiles)         # one local optimization and a Fukui calculation
sites = compare(calc)
for site in sites:
    print(site.carbon, site.bromine, site.xtb_charge, site.f_plus, site.wbo)
print(picks(sites))              # separate hypotheses, no consensus rule
print(calc.atoms[1])             # position in angstrom, charge and f+, f−, f0
print(calc.bond(1, 0))           # length and Wiberg bond order
```

Indices start at zero in `Chem.MolFromSmiles(smiles)`. For this particular
2,4-dibromopyridine input, carbon indices 1 and 3 correspond to ring positions
2 and 4. Atom map numbers are separate. Added hydrogens come last.
The general `calculate` call also works on molecules without bromine.
Pass `seed=123` to try another starting geometry. Pass `save=Path(...)`
with a new folder to keep the starting and optimized XYZ, raw logs, charges
and bond orders. Use `dataclasses.asdict(calc)` for JSON export.
The CLI also writes an indexed `sites.svg` and `result.json` in that folder.
`--check-seed` adds a second calculation and lists changed rules. Two
starts can reach the same geometry. Neither supplies a conformer population.

## Interpreting a comparison

Each entry in `picks` gives the carbon index selected by one exploratory
rule. Charge rules pick the more positive ipso carbon. Other rules pick the
larger carbon f+, smaller C–Br Wiberg order, or fewer neighboring ring
atoms with a third heavy neighbor. A missing value, equivalent leading
sites or a numerical tie gives `None`. See `checks/protocol.json` for the
numerical tolerances. The fields remain available even when rules disagree.

A partial charge differs from an electrostatic potential. The condensed
[Fukui indices](https://xtb-docs.readthedocs.io/en/latest/sp.html#fukui-index)
describe relative electronic response within a molecule. Bond order is
dimensionless. None of these is an oxidative addition barrier or a probability.
The single ETKDGv3 start (default seed 42) and gas phase optimization omit
solvent, partner, catalyst, ligand and speciation. Check stereochemistry and
plausible conformers separately. The pilot accepts one neutral, closed-shell
main-group molecule. It rejects salts, radicals and unsupported elements.
Invalid inputs raise `ValueError`. Calculation or verification failures
raise `CalculationError`. Missing Gasteiger parameters can leave a charge
unavailable even when xTB succeeds.

<!-- End of tool guide -->

## What did the pilot find?

[Inspect the local results and every source](../results/ai_native/xtb_sites_20261221/review.html),
[check the ten dibromobenzenes](../results/ai_native/xtb_sites_20261221/benzene/review.html)
or [read the study and reproduction guide](STUDY.md). For an example,
search the review for `5f329ff5bfac0e92` and expand **Agent answers**.

On 52 substrates with two aromatic bromides, an agent with RDKit and selected
precedents matched **47 reported Pd C–C products** in each of two runs.
Adding xTB gave **51 and 48**. Only two substrates had both bromides on the
same all-carbon ring. This pilot gives limited evidence about ordinary
dibromobenzenes. The benefit across different rings also varied by run.

A separate [published series](https://doi.org/10.1039/C5OB00717H) made that
limitation concrete. Of nine dibromobenzenes with a reported preference,
the agent given RDKit, examples and xTB matched **two**. It favored coupling
next to the alkene on all five styrenes. The reported preference was the
other site in every one. Use the tool to examine hypotheses and look for
similar reaction conditions before drawing conclusions about site selectivity.

The simple rule of choosing the more positive xTB carbon matched 42 of 52.
Precedents, catalyst effects and steric differences remain important.
When the two sites look alike, inspect the atom-level values, test another
starting geometry and search for the specific partner and catalyst system.

## Reuse the evidence

For example, find the charge at each brominated carbon and at each immediate
ring neighbor. This requires no new electronic calculation after `calc` above.

```python
from rdkit import Chem

mol = Chem.MolFromSmiles(calc.smiles)
for site in compare(calc):
    ipso = mol.GetAtomWithIdx(site.carbon)
    nearby = [a.GetIdx() for a in ipso.GetNeighbors() if a.GetIdx() != site.bromine]
    print(site.carbon, site.xtb_charge, {i: calc.atoms[i].charge for i in nearby})
```

Only the study scripts in `checks/` use the local reaction library, registry
and Jinja2 renderer. Neither the engine nor the site comparison imports them.
Run `pytest -q xtb_poc/tests` separately from the repository suite, which
discovers only `tests/`. Real-engine tests skip when xTB is unavailable.
