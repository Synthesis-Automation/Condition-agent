# Designing a one-factor HTE panel

Use the v0.9 designer to choose alternatives for a ligand, base or primary
solvent. One reference and up to 95 alternatives share a total well budget.
Keep every other condition fixed. Each row is a proposal for chemist review.
The tool does not specify amounts, create a robot procedure, check stock or
verify compatibility with a particular reaction.

## Try a Pd screen

1. Open **Reagents → Identify** in Precedent Lab. Look up **XPhos Pd(crotyl)Cl**
   and select **Design HTE panel**. Starting from the free ligand **XPhos**
   and selecting **Pd(crotyl)Cl** gives the same set of complexes.
2. Keep the eight-well budget and select **Linked products only**.
   The current local catalog gives four wells including the reference.
3. Open **Evidence** to see dated products, matching Roche plates, the
   reference and candidate wells, and the unchanged background. A picture
   labeled **Ligand only** depicts the comparison graph. The row names the
   whole complex to evaluate.
4. Choose **Exclude** on a candidate to regenerate the proposal. Restore it
   to reconsider the candidate. Changing the role or precursor clears the
   exclusions. **Download CSV** exports only the current proposed rows.
   With chat enabled, **Add to chat draft** prepares an editable question.

| Well | Test material | Linked supplier code | Selection reason |
| --- | --- | --- | --- |
| 1 | XPhos Pd(crotyl)Cl | Johnson Matthey Pd-170 | Reference |
| 2 | RuPhos Pd(crotyl)Cl | Johnson Matthey Pd-171 | Closest available ligand graph, Tanimoto 0.574 |
| 3 | SPhos Pd(crotyl)Cl | Johnson Matthey Pd-172 | 307 matched backgrounds across 46 ELNs for this precursor |
| 4 | QPhos Pd(crotyl)Cl | Johnson Matthey Pd-152 | Largest minimum distance to earlier picks, 0.875 |

The remaining four wells stay open. The designer never switches precursor,
adds a second free ligand, silently relaxes the supplier filter or fills the
budget with repeats. Well numbers show selection order. A chemist can reserve
additional wells for blanks and replicates by reducing the design budget.

## CLI and Python

```powershell
python -m reagent_poc hte 'XPhos Pd(crotyl)Cl' --sourcing linked --budget 8
python -m reagent_poc hte XPhos --precursor 'Pd(crotyl)Cl' --exclude SPhos
python -m reagent_poc hte XPhos --published --sourcing supported --csv xphos-review.csv
python -m reagent_poc hte K2CO3 --role base --budget 4
python -m reagent_poc hte THF --role solvent --minimum-experiments 5 --budget 8
```

The existing `panel` subcommand still lists the small Pd seed catalog.
`hte` emits JSON. The optional CSV path must be a new file.
Use `--published` to include the active local decisions, pending proposals
and supplier checks. The [build guide](EXPANSION.md) covers publication.
Use `--no-screen` for structural selection only. An absent or failed
Roche checksum also leaves structural selection available with a warning.
Repeat `--exclude` to exclude multiple resolved substances.

```python
from reagent_poc import SimilarityEngine, design_panel, panel_csv
from reagent_poc.enrich import CatalogStore

engine = SimilarityEngine(board=CatalogStore().current())
plan = design_panel("XPhos", engine=engine, role="ligand", budget=8,
                    precursor="Pd(crotyl)Cl", sourcing="linked")
print(plan.warnings)
for well in plan.wells:
    print(well.number, well.material.name, well.strategy, well.reason)
review_csv = panel_csv(plan)
```

The read-only chat helper `reagents.design_panel(...)` uses the session library.
Resolve a scoped label or supplier code first and pass its confirmed substance ID.
The helper accepts no filesystem, stock or publication settings.

`POST /api/reagents/lookup` returns `hte_options` for a usable reference.
The session-protected `POST /api/reagents/hte` accepts a JSON request such as

```json
{
  "query": "cas:564483-18-7",
  "role": "ligand",
  "budget": 8,
  "precursor": "Pd(crotyl)Cl",
  "sourcing": "linked",
  "minimum_experiments": 3,
  "exclude": []
}
```

The `reagent_hte.v1` response includes the original query and identity, role,
actual precursor, budget, exclusions, evidence versions, warnings and ordered
wells. The web service also supplies `csv`, `svg` and `svg_kind`.
`well.material` is the proposed input. `well.ligand` describes a bound ligand
only. `eligible` counts alternatives after hard filters and before removing
redundant fingerprints. `unfilled` counts unused budget. Each exclusion count
records the first filter that ruled out an alternative in the candidate pool.

## Selection rules

**Resolve and filter first.** The registry must support the requested role.
For a multi-role reference such as TMEDA, choose the role explicitly.
The [molecular checks](../condition_registry/screening.py) require a usable,
unambiguous graph for the varied ingredient and exclude isotope labels.
The reference and candidates must meet the same rules.

- **Ligands** preserve the number and immediate neighbor elements of trivalent
  phosphorus centers. This admits SPhos and tBuXPhos for XPhos without a
  hand-maintained family. Other ligands use the types and counts of potential
  donor sites. A mapped complex requires an exact precursor and unique
  whole-material ID. Missing whole-complex drawings are disclosed. Disputed
  mappings and incomplete graphs are withheld.
- **Bases** stay within the neutral or ionic form. Neutral bases require a
  potential basic nitrogen and the same hydrogen-bond donor class. Ionic bases
  preserve anion charge, charged-site environment, cation count and hydration.
  K2CO3 admits Li, Na and Cs carbonates in the current snapshot.
- **Solvents** preserve the presence or absence of hydrogen-bond donors.
  Acid and base co-roles, acid and anhydride motifs and basic nitrogen sites
  are excluded. This guards against proposing trifluoroacetic acid for THF.

**Apply sourcing to alternatives.** `all` allows sourcing gaps and displays
the available evidence. `supported` requires either an exact linked product
or an independently corroborated proposal still awaiting review. `linked`
requires a linked whole product. An active ingredient in a solution or capsule
does not satisfy that requirement. A free ligand listing cannot establish
a complex listing. The reference stays visible with a warning if it falls
short of the requested sourcing level.

**Fill the budget.** The [versioned selector](../condition_recommender/definitions/hte_selection.v1.json)
cycles through the following strategies and skips unsupported slots.

| Strategy | Decision |
| --- | --- |
| Close | Highest remaining chiral Morgan Tanimoto to the reference, with an exploratory floor of 0.20 |
| Matched | Most distinct matched ELNs, then most paired backgrounds, using a default minimum of three ELNs |
| Diverse | Maximize the minimum fingerprint distance to all earlier selections, including the reference |

Distance is one minus Tanimoto. Exact links, then corroborated proposals,
break strategy ties before stable substance ID. Identical fingerprints cannot
occupy two wells. The minimum ELN count applies only to matched picks.
A close or diverse pick may have fewer experiments. The observed response
does not determine selection. Similar responses can include shared failures.

The [Roche matching rules](SIMILARITY.md) require the same experiment,
plate, explicit readout and background. Ligand support is additionally
restricted to the selected precursor, including the reported well counts
and example rows. Free-ligand proposals have no matched outcomes because
the index describes bound ligands. Missing readout labels exclude 20,779
of the 20,782 zero-area wells. This selection bias limits interpretation.

## Development audit

The local catalog audit exercised all three sourcing policies for each of
220 eligible reference and role combinations. The 660 panels passed checks
for distinct selections, exact precursor and supplier links, support thresholds,
pairwise fingerprint distances, CSV agreement and budget accounting.
The counts below refer to references with **at least one eligible alternative**
and a budget of eight. Each denominator is an eligible reference count.

| Axis | References | All | Linked or corroborated | Linked only |
| --- | ---: | ---: | ---: | ---: |
| Free ligand | 81 | 71 | 57 | 47 |
| Preformed complex | 29 | 23 | 17 | 17 |
| Base | 51 | 46 | 25 | 17 |
| Primary solvent | 59 | 59 | 59 | 44 |

No linked-only panel filled all eight wells with distinct materials. Allowing
corroborated proposals filled eight wells for 48 free-ligand and 44 solvent
references. These counts describe the local catalog. Live availability and
experimental success remain unknown.

The [review holds](graph_checks.v1.json) apply to the exact disputed registry
records. The [CAS entry for 52364-71-3](https://echa.europa.eu/substance-information/-/substanceinfo/100.052.597)
and its graph describe a carbonitrile, while the
[MeO-BIPHEP ligand](https://onlinelibrary.wiley.com/doi/abs/10.1002/hlca.19910740215)
is a diphosphine. Holding this record removed one free-ligand reference that
had no eligible alternatives. The [2-methylpiperidine listing](https://www.sigmaaldrich.com/US/en/product/aldrich/m72803)
also conflicts with the nitrogen-free registry drawing for CAS 109-05-7.
That drawing already failed the base check. Neither record is used to
suggest alternatives or infer the user's intended structure.

## Four-well retrospective check

How often do four choices include the best measured LC peak area among
eligible materials already tested on a Roche plate? For solvents, 207 of
536 backgrounds with at least five measured choices retained at least five
eligible choices. These came from 56 experiments.

| Selection after the common reference | Included a best result | Mean shortfall in LC area points | Mean pairwise distance |
| --- | ---: | ---: | ---: |
| Close, matched, diverse | 82.8% | 0.88 | 0.939 |
| Three most frequent | 87.4% | 0.69 | 0.929 |
| Three closest structures | 69.5% | 1.95 | 0.909 |

The replay held out entire experiments in five folds. For each fold it
recomputed well frequencies and paired evidence from the other four folds.
All methods used the same tested choices, the same chemistry filters and
the most frequent eligible reference in the training data. After selection,
replicates were summarized by median LC area and ties for best counted as
hits. The table averages backgrounds within each experiment, then weights
experiments equally. Pairwise distance averages all six pairs in a panel.

Frequency recovered a best measured result most often. The mixed strategy
gave the greatest mean structural diversity. Only five base experiments and
one ligand experiment qualified, so those comparisons are inconclusive.
This development check uses known tested menus and inherits the missing
readout bias above. It cannot establish prospective performance, product
yield or transfer to a new reaction.
