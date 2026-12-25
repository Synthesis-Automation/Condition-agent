# Reagent PoC · Pd ligands

Given a ligand from a precedent, find its structural neighbors and the exact
precatalysts that Roche compared on the same plate. The Python API and JSON CLI
work independently of the production recommender.

## Try XPhos

From the repository root, use a Python environment with the repository's
chemistry dependencies, RDKit and PyArrow. Fetch the pinned 0.8 MB source once.
Subsequent calls read the local file.

```powershell
python -m reagent_poc fetch
python -m reagent_poc neighbors XPhos
python -m reagent_poc contexts XPhos
python -m reagent_poc compare XPhos --partners ArBr 'ArB(OH)2'
python -m reagent_poc compare XPhos --reaction Suzuki-Miyaura --partners ArBr 'ArB(OH)2' --form 'Pd(crotyl)Cl'
```

Run `panel` to list ligands, registry IDs, precatalyst forms and available
supplier records. Add `--evidence` to a comparison to see every matched
well, LC area and reported background. `--source PATH` before the subcommand
selects a different location for the same verified snapshot.
With only partner labels, `compare` discovers the anchor's source contexts
and returns a list with a separate report for each. Specifying `--reaction`
returns a single report.

### Read the comparison in Python

```python
from reagent_poc import compare_ligands

report = compare_ligands(
    "XPhos",
    reaction="Suzuki-Miyaura",
    partners=("ArBr", "ArB(OH)2"),
    form="Pd(crotyl)Cl",
)
for pair in report.comparisons:
    print(pair.candidate, pair.plates, pair.matched_groups, pair.plate_median_absolute_delta)

sphos = next(pair for pair in report.comparisons if pair.candidate == "SPhos")
print(sphos.evidence[0])       # experiment, plate, both sets of wells and their areas
print(sphos.candidate_product) # catalog listing for SPhos Pd(crotyl)Cl
```

This slice has 2,048 source rows. Of those, 676 contain a supported crotyl
chloride precatalyst and 166 contain the XPhos control. The table shows direct
comparisons for three alternatives. Counts refer to matched backgrounds. An
individual well may serve as the control for several alternatives.

| Alternative | Free-ligand Tanimoto | Matched backgrounds | Plates | Higher / lower / tied vs XPhos | Median absolute difference¹ |
| --- | ---: | ---: | ---: | --- | ---: |
| SPhos | 0.543 | 74 | 11 | 37 / 33 / 4 | 7.22 |
| P(tBu)3 | 0.071 | 66 | 10 | 34 / 26 / 6 | 9.02 |
| RuPhos | 0.574 | 4 | 1 | 0 / 4 / 0 | 1.29 |

¹ In reduced LC area points. The median across plates gives each plate equal
weight. The absolute difference measures how far apart the two results were.
A small signed difference can also arise when large positive and negative
differences cancel. The report includes each material's absolute response.

For example, Roche experiment `ELN032036-099`, plate 1, reports 84.50 in
XPhos well A6 and 33.19 in SPhos well A7. Together with the 37 comparisons
favoring SPhos, this shows why both wells can be informative for a new
substrate. The exact commercial complexes are listed as
[Johnson Matthey Pd-170](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-170)
and [Pd-172](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-172).

## How the two views work

- **Chemical structure.** The seed panel contains 13 ligands. Eleven have a
  free-ligand structure in the current condition registry. Each is compared
  using a chiral 2,048-bit Morgan fingerprint of radius 2 and Tanimoto
  similarity. Missing comparisons appear as JSON `null`. AmPhos and QPhos
  still contribute matched wells. The score measures 2D structural overlap.
  Steric and electronic descriptors are candidates for a future pilot.
- **Observed behavior.** Discover contexts from source reaction and functional
  group labels with `contexts`. The query accepts either partner order.
  Within an experiment and plate, match the exact reported partner labels,
  Pd precursor form, base, primary and secondary/tertiary solvents, additive,
  coupling reagent and operating text. A null value matches only another null
  and remains visible in the evidence. The public data omit exact substrate
  structures, and matching available fields leaves concentrations, loadings
  and other unreported details uncertain.
- **Measurement.** Take the median area of replicate wells for each ligand
  within each matched background. The signed difference is candidate minus
  anchor. Count higher/lower/tied backgrounds, then summarize each plate's
  median signed and absolute differences across plates. Show counts of both
  plates and distinct ELNs. Zero is a measurement. Empty comparisons mean
  that the query found no directly matched evidence within the panel.
- **Identity and coverage.** A well is eligible only when its exact Roche
  catalyst and ligand labels agree with a versioned entry. The `Ligand`
  field describes the bound ligand on these entries. It does not establish
  a separate free-ligand addition. Mixed catalysts, conflicting labels and
  unmapped forms stay outside the comparison. Each form is summarized
  separately when `--form` is omitted. The 21 mapped precatalysts occur in
  11,798 of 72,142 upstream rows. All 11,798 also have the same ligand label
  in the corresponding local CSV row. The five supplier listings refer to
  specific precatalysts. Lab stock is unknown.

## Sources and extension

The pinned [Roche v2.1 Parquet](https://github.com/georg-wuitschik-Roche/zScore-App/blob/2cec293e65bbfc0b3c6a1be4784eb7dc6fca6ee6/frontend/public/data/v2.1.parquet)
retains experiment, plate, well and the source endpoint `AREA_TOTAL_REDUCED`.
The local `datasets/weak_label/v2.1.csv` omits well identifiers and differs
on some ligand labels. The pilot uses upstream records throughout. Study
design and measurement details appear in the [Roche paper](https://doi.org/10.1021/acscentsci.5c02031).

To extend the pilot, add a resolved free-ligand ID and the observed,
unambiguous precursor labels to [the panel](pd_ligands.v1.json), bump its
version and replay the matching tests. Reaction contexts come directly from
the selected rows. No named ligand-family assignment is required.

The next validation question is whether these views select better small
panels on new experiments. Hold out entire ELNs, hide their outcomes before
selection, and compare a fixed well budget against structural neighbors alone
and common ligands alone. Only score alternatives actually measured in the
held-out experiment.
