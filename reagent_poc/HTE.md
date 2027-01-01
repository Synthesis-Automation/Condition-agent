# Designing a one-factor HTE panel

Choose a ligand, base, primary solvent, coupling reagent, additive, acid,
oxidant or reductant as the variable. One reference and up to 95 alternatives
share a total well budget.
Keep every other condition fixed. Each row is a proposal for chemist review.
The tool does not specify amounts, create a robot procedure, check stock or
verify compatibility with a particular reaction.

Choose [Reaction precedents](REACTION_PANELS.md) to retrieve original
reports for a bond change across four Precedent Lab corpora. This separate
mode requires a complete reaction SMILES. The Roche filters, readouts and
selection rules below apply to the four ordinary panel objectives.

## Additional roles in v0.12

Use `condensation_agent` for coupling reagents. These and additives have
dedicated Roche fields. The designer matches every other background field
and readout label. Acids, oxidants and reductants have no dedicated field.
For these roles the designer uses structure alone, even with the performance
objective. [Measured support](COMPLETE_AUDIT.md) is limited. Inspect **Reported
uses in Precedent Lab** separately to check exact substrate examples.

## Restrict evidence to a reaction

1. In Precedent Lab, open **HTE designer** in the sidebar. Use **THF**
   as the reference and open **Reaction context**.
2. Paste `Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1` and select
   **Apply SMILES**. The edited sites map to an aryl bromide and an aryl
   boronic acid. Review **Reaction graph diagnostics** for the evidence and
   any warnings. The graph filter accepts matching pairs in either order.
3. Optionally select the reported **Suzuki-Miyaura** entry for **ArBr**
   and **ArB(OH)2**. If you have only source labels, you can start here.
   The menu lists pairs observed in the local screen for the selected role.
4. For a base or solvent, optionally choose a reported catalyst and ligand
   combination. For a preformed complex the precursor is already fixed and
   the bound ligand varies. Separate free-ligand dosing has no Roche data.
5. Expand **Compare with all Roche data** to see both panels in selection
   order with the number of matched experiments for each alternative. The
   objective, budget, exclusions, precursor, sourcing filter and minimum
   experiment count stay fixed. CSV and chat draft use the selected context.
   **Clear context** restores pooled evidence. Changing role or precursor
   resets the context.

For example, use the published catalog, **THF**, **Performance**, four
wells, **Linked or corroborated**, and a minimum of three experiments.
The first well is THF in all three panels.

| Evidence used | Well 2 | Well 3 | Well 4 |
| --- | --- | --- | --- |
| All Roche data | 1,4-Dioxane | Anisole | Toluene |
| Suzuki-Miyaura, ArBr + ArB(OH)2 | Isopropyl acetate | Toluene | 1,4-Dioxane |
| Same pair with dtbpfPdCl2 and dtbpf | Acetonitrile | Toluene | Anisole |

The reported pair has 2,008 solvent wells including 246 with THF. Fixing
the catalyst system leaves 244 wells including 27 with THF. In that last
panel, anisole is a frequency pick with **zero** matched experiments against
THF. The [held-out comparison](#effect-of-filtering-the-same-test-menus)
explains why pooling remains the default.

### What a graph match means

The [graph projection](../condition_recommender/hte_context.py) requires a
verified single intermolecular event, one formed bond and two identifiable
reacting sites. It uses the [taxonomy crosswalk](../reactive_taxonomy/definitions/source_label_crosswalk.v1.json)
to compare exact handle signatures and recorded environment qualifiers such
as α-branching. An untouched halogen elsewhere in a molecule cannot stand in
for the reacting site. A name cannot override a conflicting structure.
Ambiguous edits, unverified mappings and unsupported sites need review.

Roche supplies partner labels without complete substrate graphs. Even a
matching pair cannot establish identical substrates or the same mechanism.
A graph alone may match multiple source annotations. Selecting a source pair
as well requires agreement with the graph. The optional fixed system uses
the two labels together as reported. An empty ligand field means unreported,
while the literal source marker `No Ligand` stays distinct. These label
filters do not confer an identity or supplier approval.

For example, `Brc1ccccc1.CCN>>CCNc1ccccc1` matches the ArBr and RNH2
pair under both Buchwald-Hartwig and CN-Coupling. Changing ethylamine to
isopropylamine in `Brc1ccccc1.CC(C)N>>CC(C)Nc1ccccc1` selects the
α-branched RNH2 label instead. A heteroaryl chloride in
`Clc1ccccn1.CCN>>CCNc1ccccn1` lacks an exact partner mapping. The tool
declines to substitute the ArCl group.

In the raw Roche v2.1 data, 58,682 of 72,142 wells have exact crosswalk
entries for both partner labels. This is an upper bound before verifying a
query graph, role, material and readout. Another 8,668 wells have at least
one unresolved label, 4,600 have only family-level information for at least
one partner with the other label resolved, and 192 lack both partner labels.
Where present, reported labels can still be selected directly for review.

Both usage and outcome evidence are restricted **before ranking**. Counts in
the menu are indexed wells for the role, including wells with incomplete
readouts. The second count is the subset using the reference. The counts
cover all indexed materials before the commercial filter. Paired outcomes
still require an unchanged ordered background within one experiment, plate
and explicit readout. A filter cannot join otherwise unmatched wells.
If the selected scope lacks evidence, the software keeps that gap visible.
With zero reference wells it may use local frequency. With zero compatible
wells only structural choices remain. An unknown explicit pair or system
raises an error. The original pooled behavior remains available by omitting
all context arguments.

## Choose an objective

| Objective | When to use it | Selection |
| --- | --- | --- |
| **Balanced** (default) | Start a first screen | Alternate between a close structure, an experimentally matched option and a diverse structure. Skip unavailable strategies. |
| **Performance** | Follow up historical improvements over a reference | Rank positive matched LC area changes first. Then use Roche well counts, then structural similarity. Each fallback has its own label. |
| **Frequency** | Use options common in Roche screens | Rank by observed well count in the selected context, then use structural proximity for remaining places. |
| **Exploration** | Cover more structural space | At each step choose the alternative farthest from its nearest earlier pick, including the reference. |

Switching objectives keeps the budget, exclusions, precursor and supplier
filter. Try **THF** with four wells to see the differences. With a small
eligible pool two objectives can choose the same materials in a different
order. The objective affects selection after all chemistry and sourcing
filters pass.

**Performance** refers to historical LC area. The data do not establish which
condition will give the highest yield in a new reaction. Inspect the signed
change and experiment count on each card. A frequently used alternative may
have a negative measured change. For free ligands and unavailable Roche data,
this mode can only suggest structurally similar alternatives.

For example, choose **THF**, **Linked or corroborated**, four wells and the
default minimum of three experiments. The local catalog gives these first
three alternatives after THF.

| Objective | Well 2 | Well 3 | Well 4 |
| --- | --- | --- | --- |
| Balanced | 1,4-Dioxane | Acetonitrile | Anisole |
| Performance | 1,4-Dioxane | Anisole | Toluene |
| Exploration | Toluene | Isopropyl acetate | Dimethyl sulfoxide |

In Performance, the first two alternatives had positive historical medians
of +0.66 and +0.28 LC area points, respectively. Toluene entered on frequency
despite a median change of −0.91 points. A supplier proposal still needs
review even if Roche reported many measurements.

## Try a Pd screen

1. Open **Reagent library → Identify** in Precedent Lab. Look up **XPhos Pd(crotyl)Cl**
   and select **Design HTE panel**. Starting from the free ligand **XPhos**
   and selecting **Pd(crotyl)Cl** gives the same set of complexes.
2. Keep **Balanced** and the eight-well budget. Select **Linked products only**.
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
$rxn = 'Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1'
python -m reagent_poc hte-contexts THF --reaction-smiles $rxn
python -m reagent_poc hte THF --reaction-smiles $rxn --reaction Suzuki-Miyaura --partners ArBr 'ArB(OH)2' --catalyst dtbpfPdCl2 --ligand dtbpf --objective performance --budget 4
python -m reagent_poc hte 'XPhos Pd(crotyl)Cl' --sourcing linked --budget 8
python -m reagent_poc hte XPhos --precursor 'Pd(crotyl)Cl' --exclude SPhos
python -m reagent_poc hte XPhos --published --sourcing supported --csv xphos-review.csv
python -m reagent_poc hte K2CO3 --role base --budget 4
python -m reagent_poc hte THF --objective performance --minimum-experiments 5 --budget 4
python -m reagent_poc hte THF --objective frequency --budget 4
python -m reagent_poc hte THF --objective exploration --budget 4
```

The existing `panel` subcommand still lists the small Pd seed catalog.
`hte` emits JSON. The optional CSV path must be a new file.
Use `--published` to include the active local decisions, pending proposals
and supplier checks. The [build guide](EXPANSION.md) covers publication.
Use `--no-screen` for structural selection only. An absent or failed
Roche checksum also leaves structural selection available with a warning.
Repeat `--exclude` to exclude multiple resolved substances.

```python
from reagent_poc import SimilarityEngine, design_panel, panel_contexts, panel_csv
from reagent_poc.enrich import CatalogStore

engine = SimilarityEngine(board=CatalogStore().current())
rxn = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
menu = panel_contexts("XPhos Pd(crotyl)Cl", engine=engine, reaction_smiles=rxn)
for choice in menu.choices:
    print(choice.reaction, choice.partners, choice.reference_wells)
plan = design_panel("XPhos", engine=engine, role="ligand", budget=8, objective="balanced",
                    precursor="Pd(crotyl)Cl", sourcing="linked", reaction_smiles=rxn)
print(plan.warnings)
for well in plan.wells:
    print(well.number, well.material.name, well.strategy, well.reason)
review_csv = panel_csv(plan)
```

The read-only chat helpers `reagents.panel_contexts(...)` and
`reagents.design_panel(...)` use the session library.
Resolve a scoped label or supplier code first and pass its confirmed substance ID.
The helper accepts no filesystem, stock or publication settings.

`POST /api/reagents/hte-contexts` accepts `query`, optional `role`, `precursor`
and `reaction_smiles` (up to 4096 characters). Read `available`, `reason`,
`handles` and `choices`. To select one reported pair, copy `reaction` and
`partners` from the same returned choice. To restrict the background further,
copy `catalyst` and `ligand` from one of that choice's `systems`. Supply the
same reaction SMILES to both requests if the graph should constrain the panel.

`POST /api/reagents/lookup` returns `hte_options.objectives` for a usable
reference. Use `balanced`, `performance`, `frequency` or `exploration` in the same
`objective` argument in Python, in chat or in the web request.
The session-protected `POST /api/reagents/hte` accepts a JSON request such as

```json
{
  "query": "cas:564483-18-7",
  "role": "ligand",
  "budget": 8,
  "objective": "performance",
  "reaction_smiles": "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
  "reaction": "Suzuki-Miyaura",
  "partners": ["ArBr", "ArB(OH)2"],
  "precursor": "Pd(crotyl)Cl",
  "sourcing": "linked",
  "minimum_experiments": 3,
  "exclude": []
}
```

The `reagent_hte.v1` response includes the original query and identity, role,
actual precursor, objective, budget, exclusions, evidence versions, warnings
and ordered wells. `context` is null for pooled selection. Otherwise it records
the request, graph evidence if supplied, matching source pairs, well counts
and reference counts. The web service also supplies `csv`, `svg` and `svg_kind`.
CSV rows include the objective, actual strategy, Roche candidate well count,
paired plate count, signed median change and review notes. Missing evidence
stays blank.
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
uses the strategies below. Balanced cycles through the first three.
Exploration repeats Diverse. Performance exhausts Higher LC area, then
Frequent use, then Nearest structure. Frequency uses the last two strategies.

| Strategy | Decision |
| --- | --- |
| Close | Highest remaining chiral Morgan Tanimoto to the reference, with an exploratory floor of 0.20 |
| Matched | Most distinct matched ELNs, then most paired backgrounds, using a default minimum of three ELNs |
| Diverse | Maximize the minimum fingerprint distance to all earlier selections, including the reference |
| Higher LC area | Largest positive median LC area change versus the reference, with at least the requested number of matched ELNs. Break ties by more ELNs and then more backgrounds. |
| Frequent use | Most remaining Roche wells for this role and form, including wells with no explicit readout. Requires at least one well. |
| Nearest structure | Highest remaining structural similarity with no minimum threshold |

Distance is one minus Tanimoto. Exact links, then corroborated proposals,
break strategy ties before stable substance ID. Identical fingerprints cannot
occupy two wells. The minimum experiment count applies only to Matched and
Higher LC area. It defaults to three distinct ELNs. A small positive median
can pass this test. The threshold is a support count, with no test of
statistical significance.

For Higher LC area, take the median of replicate wells for each material
in a matched background, subtract the reference from the candidate, then
take the median change within each plate and finally across plates. Only
this strategy ranks by signed outcome. Matched counts co-measurements and
can include shared failures. Frequent use and Nearest structure keep their
own labels when a comparison is absent or has too few experiments.

The [Roche matching rules](SIMILARITY.md) require the same experiment,
plate, explicit readout and background. Ligand support is additionally
restricted to the selected precursor, including the reported well counts
and example rows. Free-ligand proposals have no matched outcomes because
the index describes bound ligands. Missing readout labels exclude 20,779
of the 20,782 zero-area wells. This selection bias limits interpretation.

## Development audit

The context audit checked 220 reference and role combinations, including
81 free ligands with no Roche evidence. We independently rebuilt the index
for 114 subsets of the raw source rows and compared the resulting 262
panels with the filtered index. Their selections and evidence agreed.
All 12 previously exported example panels retained their unfiltered results.

The local catalog audit exercised three objectives and three sourcing policies
for each of 220 eligible reference and role combinations. The 1,980 panels passed checks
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

With all supplier statuses allowed, **Performance** found at least one
eligible positive matched change for 14 of 29 complex references, 18 of 51
base references and 32 of 59 solvent references. For all 81 free-ligand
references, the Roche data could support no free-ligand outcome comparisons.

These historical results used [review holds](graph_checks.v1.json) on the
disputed registry records. The [CAS entry for 52364-71-3](https://echa.europa.eu/substance-information/-/substanceinfo/100.052.597)
and its graph describe a carbonitrile, while the
[MeO-BIPHEP ligand](https://onlinelibrary.wiley.com/doi/abs/10.1002/hlca.19910740215)
is a diphosphine. Holding this record removed one free-ligand reference that
had no eligible alternatives. The [2-methylpiperidine listing](https://www.sigmaaldrich.com/US/en/product/aldrich/m72803)
also conflicted with the nitrogen-free registry drawing for CAS 109-05-7.
That drawing already failed the base check.

The [later registry review](BREADTH.md) corrected the 2-methylpiperidine
graph and retained the carbonitrile under its own name, without a ligand
role. MeO-BIPHEP stereoisomers remain separate identities awaiting adequate
axial stereochemistry. The historical benchmark above has not been rerun
as an independent evaluation.

## Four-well retrospective check

How often do four choices include the best measured LC peak area among
eligible materials already tested on a Roche plate? For solvents, 207 of
536 backgrounds with at least five measured choices retained at least five
eligible choices. These came from 56 experiments.

| Selection after the common reference | Included a best result | Beat reference | Mean shortfall in LC area points | Mean pairwise distance |
| --- | ---: | ---: | ---: | ---: |
| Balanced | 82.8% | 68.6% | 0.88 | 0.939 |
| Performance | 82.6% | 66.9% | 1.10 | 0.938 |
| Exploration | 74.2% | 66.3% | 1.56 | 0.958 |
| Frequency (three most frequent) | 87.4% | 68.7% | 0.69 | 0.929 |
| Three closest structures | 69.5% | 61.9% | 1.95 | 0.909 |

The replay held out entire experiments in five folds. For each fold it
recomputed well frequencies and paired evidence from the other four folds.
All methods used the same tested choices, the same chemistry filters and
the most frequent eligible reference in the training data. After selection,
replicates were summarized by median LC area and ties for best counted as
hits. The reference itself achieved a best result 28.6% of the time.
**Beat reference** requires at least one of the three alternatives to have
a strictly higher measured LC area than the reference. The table averages
backgrounds within each experiment, then weights
experiments equally. Pairwise distance averages all six pairs in a panel.

The Balanced selections reproduced the previous version's choices, order
and distances for all 227 eligible backgrounds across roles. In the 207
solvent backgrounds, 348 of the 621 Performance alternatives had a supported
positive change. The remaining 273 used frequency. Frequency alone recovered
a best measured result most often. Exploration gave the greatest mean
structural diversity. Comparing the best selected area averaged within
each experiment, Performance beat Balanced in 7 experiments, tied in 38
and fell short in 11. Only five base experiments and one ligand experiment
qualified, so those comparisons are inconclusive.
This development check uses known tested menus and inherits the missing
readout bias above. It cannot establish prospective performance, product
yield or transfer to a new reaction.

## Effect of filtering the same test menus

We repeated the five-fold check using the reported reaction and partner
labels as inputs. Each comparison kept the same four-well budget, reference
and tested alternatives. A filter qualified only when the training folds
contained that choice. Of the 207 solvent backgrounds, 136 had a known
pair and 42 also had a known catalyst and ligand combination. Each row
compares the two methods on exactly the same backgrounds, weighting each
experiment equally. A hit means the panel included a best measured LC area.

| Filter | Objective | Backgrounds | Experiments | Pooled hit rate | Filtered hit rate |
| --- | --- | ---: | ---: | ---: | ---: |
| Reaction and partner pair | Performance | 136 | 35 | 81.5% | 75.6% |
| Reaction and partner pair | Balanced | 136 | 35 | 79.3% | 71.6% |
| Pair plus catalyst and ligand | Performance | 42 | 15 | 88.5% | 73.1% |
| Pair plus catalyst and ligand | Balanced | 42 | 15 | 85.0% | 63.3% |

Filtering by pair changed the Performance selections in 117 of the 136
backgrounds. Only 11 panels had a positive matched change backed by at
least three training experiments. Of 408 alternatives, 348 were chosen
by frequency and 49 by structure. With the catalyst system fixed, no
alternative met the three-experiment improvement criterion. Exploration
kept the same choices throughout.

Use the filter to inspect relevant evidence and check how much support
remains. In this replay it reduced recovery of a best measured result.
Only two base experiments and one ligand experiment had eligible pair
comparisons. The data lack complete substrate structures, so the replay
cannot test how well a graph-derived match transfers to a new substrate.
