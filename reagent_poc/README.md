# Reagent and catalyst library

Resolve a reported chemical, check supplier products and identify substitutions
that keep a precursor form fixed. Use the same library to review a batch of ELN
names or explore a Pd ligand screen. The Python API and JSON CLI work offline
from the repository root with RDKit and PyArrow installed. The Roche audit,
well comparisons and demand extraction use the separate dataset.

Use **HTE designer → Reaction precedents** to find alternatives for a
complete reaction. The [reaction panel guide](REACTION_PANELS.md) covers
the local build, catalyst structures, original examples and benchmark limits.
For a Roche solvent screen, **Frequency** prioritizes the most tested options.

The [v0.12 coverage audit](COMPLETE_AUDIT.md) measures all 49,720 identifier
groups, separates identity from structure coverage, and gives the number of
references with alternatives and matched evidence in each new role.

The [organic synthesis coverage study](BREADTH.md) compares Roche and the
four role-labelled precedent datasets after the latest registry expansion.
It explains how to rebuild a local review queue, inspect conflicting drawings
and check which tasks changed. In **Review**, compare identity, whole graph and
possible role coverage by field. In **Identify**, check the material form and
any bound ligand before treating components as separate additions.
Use [the role check](BREADTH.md#check-role-choices) to see which reported
uses still have competing functions or disagree with a source field.

## Check reported uses for a material

The [reactant audit](BREADTH.md#check-contributing-reactants) finds a
material that contributes an atom to a newly formed bond even when the
condition fields omit its ID. It separates source maps from inferred
correspondence and shows the original observations. It leaves recipes
and reported condition coverage unchanged.

In **Identify**, open **Reported uses in Precedent Lab**. Optionally enter
one exact reactant SMILES. The same check is available under **Compare details**
for a proposed alternative. Read the original components, reaction, outcome
type, warnings and observation ID before transferring an experimental result.
The [local workbench build](EXPANSION.md#rebuild-locally) supplies the identities.

```powershell
python -m reagent_poc precedents XPhos --limit 2
python -m reagent_poc precedents HATU --reactant 'NCc1ccccc1'
```

## Design a one-factor HTE panel

Open **HTE designer** in the Precedent Lab sidebar and identify
**XPhos Pd(crotyl)Cl** as the reference material. Set a well budget including the reference.
Choose **Balanced** for a mix of close, matched and diverse candidates.
Choose **Performance** to prioritize historical LC area gains or
**Exploration** for structural diversity. The designer keeps the precursor
fixed for a precatalyst. Review supplier evidence, exclude unwanted entries
and download the proposed tests as CSV.

Open **Reaction context** to restrict the Roche evidence to the two reacting
groups in a reaction SMILES. You can also choose a reported partner pair
directly and keep a catalyst–ligand system fixed in a base or solvent screen.
The source reports functional groups without the full substrate structures.
Use **Compare with all Roche data** to check how filtering changes the
selected materials and the number of supporting experiments.

```powershell
python -m reagent_poc hte-contexts THF --reaction-smiles 'Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1'
python -m reagent_poc hte 'XPhos Pd(crotyl)Cl' --budget 8 --sourcing linked
python -m reagent_poc hte THF --published --objective performance --sourcing supported --budget 8 --csv thf-review.csv
```

The [HTE guide](HTE.md) covers reaction context, objectives, fallbacks and limitations.
Review reaction compatibility before using a proposal in the lab.

## Find alternatives for a supported role

Open **Reagent library → Identify** in Precedent Lab, look up `XPhos`, `K2CO3` or
`THF` and choose **Find alternatives**. Compare by structure, potential donor
environments, calculated properties, usage context or measured LC area.
Each ordering uses a single kind of evidence. **Compare details** shows the
calculations, support and source wells. The [comparison guide](SIMILARITY.md)
covers the methods, data gaps and examples.

```powershell
python -m reagent_poc neighbors HATU --role condensation_agent
python -m reagent_poc neighbors PIDA --role oxidant
python -m reagent_poc hte '18-Crown-6' --role additive --budget 3
python -m reagent_poc neighbors XPhos --role ligand --limit 4
python -m reagent_poc neighbors K2CO3 --sort properties --linked-only
python -m reagent_poc neighbors THF --sort outcome --minimum-experiments 5
```

## Review commercial coverage in Precedent Lab

Open [Coverage](http://127.0.0.1:8017/#coverage) to inspect the 300-material
panel and the source fields. Open [Identity gaps](http://127.0.0.1:8017/#gaps)
to review the most frequent unresolved chemicals, or
[pending products](http://127.0.0.1:8017/#proposals) for supplier checks.
The [identity coverage report](FREQUENT_IDENTITIES.md) explains the counts,
source-specific aliases and the remaining uncertainties.

Open **Supplier checks** on Coverage to inspect the pending panel materials
in order of Roche field use. Choose **Compare supplier and registry** to
see the drawings, source identifiers, form and any discrepancies.
The [verification guide](SUPPLIER_CHECKS.md) covers the evidence import,
review rules and the v0.7 measurements.

The [patent salt audit](SALT_RECOVERY.md) shows how to inspect a possible
whole salt behind separated ions. Open **Coverage → Inferred salt candidates**
to see which candidates have a matching whole reagent in USPTO-Condition.
**Mixed ion fields** separates exact reaction matches from complete graphs
seen elsewhere. Only the matching reaction can support multiple materials.
**Structures held for review** explains cases where the source grouping
is clear but the commercial identity is uncertain. An intact graph lookup
returns the same evidence in `source_review` when available.
Rerun extraction and the build once to include original field relationships.
Identity resolution, supplier structure matches, proposed listings and exact
commercial forms have separate counts.

From the repository root, prepare the local data once with the following commands.
The [v0.2 guide](EXPANSION.md) covers the inputs, scoring, update process
and limitations. Skip extraction when only the product proposals have changed.

```powershell
python -m reagent_poc.demand
python -m reagent_poc.enrich build
python -m reagent_poc.enrich coverage
python -m reagent_poc.enrich queue --kind gaps --limit 5
python -m reagent_poc lookup XantPhos --published
python -m precedent_poc.web --port 8017
```

Precedent Lab uses the current local review results. Pass `--published` to
lookup, neighbors, hte, search, products, batch or audit for the same decisions in the CLI.
Omit it to use the versioned base library in isolation.

## Look up a precedent

```powershell
python -m reagent_poc lookup XPhos --stock
python -m reagent_poc lookup 'XPhos Pd(crotyl)Cl'
python -m reagent_poc lookup Pd-170 --supplier 'Johnson Matthey'
python -m reagent_poc lookup 'rac-BINAP Pd G3' --ligand BINAP
python -m reagent_poc lookup 'Octanoic acid, TMEDA' --scope roche-v2.1
python -m reagent_poc lookup EtOH --cas 64-17-5 --smiles CCO
python -m reagent_poc lookup --mfcd MFCD00012453
python -m reagent_poc lookup HOPO --scope roche-v2.1
```

Free XPhos has two TCI listings, a conventional ligand and a capsule. The
crotyl chloride query returns JM Pd-170 and four other registered complexes
with the same precursor form. These are candidates for a controlled ligand
change. Check reaction compatibility and supplier evidence for each. An
already bound ligand does not imply a second addition.

Use the literal name, a registry ID, a CAS number, an MDL number (`MFCD` and
eight digits) or an explicit `--smiles`. Keep co-reported identifiers together.
Batch JSON and Python lookups accept the same `mfcd` field.
Use `--supplier` only with a product code. `CO` as a chemical name and `CO` as
SMILES represent different materials. Supplying disagreeing identifiers
returns the conflicting claims without choosing one.

## Find candidates

```powershell
python -m reagent_poc search Phos --role ligand --limit 8 --stock
python -m reagent_poc search --role base --limit 10 --offset 0
python -m reagent_poc products --form complex
python -m reagent_poc products --supplier TCI
```

`search` browses names and aliases across the registry. A possible role
describes a substance's capabilities. Reaction-specific roles still depend on
the reported chemistry. `products` searches supplier listings, including
compositions and held records. Neither command assigns identities based on
partial strings.

### Reading the evidence

- **Chemical identity** comes from `identity.substance_id` and `substance`.
  Inspect `identity.claims`, `identity.decisions`, warnings and `alternatives`
  when the selected ID is empty. Spelling suggestions require review.
- **Supplier evidence** appears in `listings`. A `linked` listing has a matching
  name and CAS. `active_ingredient` identifies the chemical within a solution
  or capsule. `composition_only` preserves mixtures, supported products and kits.
  Leave `conflict`, `cas_only` and `unlinked` entries open. A chemical may be
  resolved while a product link remains disputed.
- **Stock** is optional. `--stock` checks the local list and dated supplier
  index by exact structure. A missing or ambiguous graph leaves stock unchecked.
  A match says nothing about current quantities, the exact pack or live supply.
- **Roche labels** use `--scope roche-v2.1` for explicit controls, missing values
  and top-level comma-space lists. Check `components` for each material.
  Ratios and premixing remain unknown. `--ligand` interprets a co-reported
  ligand within this one observation.

## Use from an agent

Construct the library once for repeated queries. Use `dataclasses.asdict` for
JSON, or pass one JSON object per line to `batch requests.jsonl` or `batch -`.
Each request accepts the keyword arguments of `lookup`. Output order preserves
input order and duplicate requests.

```python
from reagent_poc import ReagentLibrary, ligand_observation

db = ReagentLibrary()
anchor = db.lookup("Pd-170", supplier="Johnson Matthey")
for form in anchor.same_precursor:
    record = db.lookup(form.substance_id)
    print(form.ligand, [(e.product.code, e.status) for e in record.listings])

obs = ligand_observation(db.lookup("rac-BINAP Pd G3"), db.lookup("BINAP"))
assert obs.bound_ligand_id == "cas:98327-87-8"
assert db.lookup("BINAP").status == "ambiguous"
```

### Reuse a reviewed name

Suppose a specific plate legend identifies L1 as XPhos. The following example
records that decision for one version of that legend. Supply the actual
evidence and reviewer when curating data.

```powershell
$reviews = 'results/reagent_poc/example-decisions.jsonl'
python -m reagent_poc record accept L1 cas:564483-18-7 --scope demo-plate-v1 --reviewer 'Example curator' --evidence 'Example legend, row A' --reviews $reviews
python -m reagent_poc lookup L1 --scope demo-plate-v1 --reviews $reviews
```

The same file works with `ReagentLibrary(reviews=Path(...))`. The literal is
case-sensitive within its scope. Use `record reject` to suppress a bad
suggestion. Conflicting decisions are refused and a changed target definition
reopens the decision. For a corrected legend, use a new versioned scope. Review
universal aliases through [condition_registry](../condition_registry/README.md).

## Refresh products and audit names

The [product snapshot](products.v1.json) contains 37 dated records across
four suppliers. Of these, 27 have identity links, two cover active ingredients,
three describe compositions and five have conflicting evidence. The
[source notes](identity_evidence.v1.jsonl) cover this pilot's registry edits.
Supply a complete snapshot of the same schema with `--catalog PATH`.
Keep supplier codes, the reported form, evidence URL and observation date.
Include a separate `active` among `components` for capsules and solutions.

```powershell
python -m reagent_poc changes reagent_poc/products.v1.json reagent_poc/products.v1.json
python -m reagent_poc fetch
python -m reagent_poc audit --output results/reagent_poc/roche-audit.json
```

Replace the second path in `changes` with the next snapshot. An unchanged
snapshot returns an empty list. Date-only refreshes and row order are ignored.
The audit counts occurrences separately for six Roche fields. Its JSON
includes all source labels, candidate IDs, product conflicts and co-reported
ligand evidence. Filter `rows` on `priority` and `needs_review` for the first
review batch. See [the name resolution results](NAME_RESOLUTION.md) and
[commercial coverage plan](PLAN.md) for the development baseline and limits.

## Inspect one Pd screen context

Fetch the pinned Roche source once. Subsequent calls read the local file.

```powershell
python -m reagent_poc fetch
python -m reagent_poc contexts XPhos
python -m reagent_poc compare XPhos --partners ArBr 'ArB(OH)2'
python -m reagent_poc compare XPhos --reaction Suzuki-Miyaura --partners ArBr 'ArB(OH)2' --form 'Pd(crotyl)Cl'
```

Use `neighbors` for registry-wide discovery. For the smaller Pd panel,
run `panel` to list ligands, registry IDs, precatalyst forms and available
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
| ----------- | -------------------: | ------------------: | -----: | ------------------------------ | ---------------------------: |
| SPhos       |                0.543 |                  74 |     11 | 37 / 33 / 4                    |                         7.22 |
| P(tBu)3     |                0.071 |                  66 |     10 | 34 / 26 / 6                    |                         9.02 |
| RuPhos      |                0.574 |                   4 |      1 | 0 / 4 / 0                      |                         1.29 |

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

- **Chemical structure.** All 13 ligands in the seed panel have a
  free-ligand structure in the current condition registry. Each is compared
  using a chiral 2,048-bit Morgan fingerprint of radius 2 and Tanimoto
  similarity. The verified [AmPhos structure](https://www.sigmaaldrich.com/US/en/product/aldrich/677264)
  gives a score of 0.094 against XPhos. The panel uses [ferrocenyl QPhos](https://www.sigmaaldrich.com/US/en/product/aldrich/675784)
  (CAS 312959-24-3). The general registry name points to an
  [unrelated salt](https://pubchem.ncbi.nlm.nih.gov/compound/2734245) and
  remains flagged. The score measures 2D structural overlap.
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
  in the corresponding local CSV row. Comparisons attach a supplier product
  only for a unique linked listing. Use `lookup` to see held claims separately.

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
