# Common reagents, catalysts and ligands

**Development results, 1 January 2027.** Across Roche and four role-labelled
precedent corpora, the expanded catalog covers 89.5% of reported non-solvent
uses and 82.5% of records with at least one such identifier. The common set
reaches 92.8% of uses. The main gaps are catalyst systems, incompletely
specified materials and the long tail of individual names or structures.

## What a pass means

1. **Identity.** All supplied identifiers support a single whole material
   after applying the current workbench decisions.
2. **Graph.** The material has a usable whole graph. The workbench states
   `matched`, `no_match` and `missing_index` all pass. They distinguish
   supplier evidence, which is a separate question. Missing, disputed,
   incomplete and shared graphs do not pass.
3. **Possible role.** The same material has at least one function in
   [the registry](../condition_registry/definitions/roles.v2.json).
   A reaction-specific assignment requires additional evidence.

A record passes when every **reported** eligible field and identifier set
passes. The metric cannot credit or detect an unreported addition. It does
not measure recipe feasibility, mechanism, exact product availability or
whether a proposed condition would work in a new reaction.

## Measured change

The comparison uses identical source and panel hashes with no workbench
approvals on either side. The [earlier audit](COMPLETE_AUDIT.md) covers a
different scope and remains a historical record.

| Check | Before | Now | Change |
| --- | ---: | ---: | ---: |
| One identity | 1,268,438 (89.5%) | 1,302,015 (91.8%) | +33,577 |
| Usable graph | 1,203,081 (84.9%) | 1,284,069 (90.6%) | +80,988 |
| Graph and possible role | 1,081,739 (76.3%) | 1,268,560 (89.5%) | +186,821 |

The unit is one occurrence of a distinct source field and identifier set in
a record. Source groups preserve the full set of identifiers and its scope.
Of 18,387 groups accounting for 1,417,650 uses, 3,679 pass today, up from
1,602. Many rare groups remain open. The coverage of frequent materials
raises the overall use rate well above the group rate.

| Source | Eligible records | Before | Now | Change | Now, equal parent weight |
| --- | ---: | ---: | ---: | ---: | ---: |
| Roche | 69,950 | 33,767 (48.3%) | 53,625 (76.7%) | +19,858 | 76.9% |
| Literature | 242,923 | 121,685 (50.1%) | 180,855 (74.4%) | +59,170 | 84.6% |
| USPTO-Condition | 343,249 | 295,938 (86.2%) | 331,056 (96.4%) | +35,118 | 97.1% |
| CbyD | 50,535 | 17,962 (35.5%) | 35,931 (71.1%) | +17,969 | 70.5% |
| HiTEA | 38,357 | 6,077 (15.8%) | 13,303 (34.7%) | +7,226 | 30.4% |
| All | 745,014 | 475,429 (63.8%) | 614,770 (82.5%) | +139,341 | — |

The record replay read 72,142 Roche wells and 694,611 unique precedent
observations. The duplicate literature partition of 257,499 observations was
counted once. Of these 766,753 records, 21,739 had no eligible reported
identifier. The workbench's 939,136 solvent uses and 4,185,770 unspecified
route uses are outside this comparison. A route input is not automatically
a reagent. Reactants that contribute atoms to a product require separate
reaction evidence. Equal parent weight first averages within each ELN,
literature reference, patent, route or notebook and then across parents.

## Field coverage

Each percentage uses the full field denominator. The final column shows
distinct groups passing all three checks. Only CbyD reports a separate
ligand field among the four precedent corpora. An apparent ligand failure
in another corpus may fall under catalyst or reagent instead.

| Source | Reported field | Uses | Before, all 3 | Identity | Graph | All 3 now | Groups passing |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Roche | Additive | 18,088 | 65.4% | 86.8% | 83.5% | 14,964 (82.7%) | 79/192 |
| Roche | Base | 61,978 | 92.2% | 96.8% | 96.7% | 59,872 (96.6%) | 62/149 |
| Roche | Catalyst | 56,600 | 66.3% | 91.1% | 86.0% | 48,629 (85.9%) | 106/236 |
| Roche | Coupling Reagent | 7,164 | 77.4% | 98.2% | 97.8% | 6,804 (95.0%) | 31/39 |
| Roche | Ligand | 54,763 | 74.9% | 95.9% | 89.8% | 49,105 (89.7%) | 96/153 |
| Literature | Catalyst | 212,977 | 60.7% | 81.1% | 77.4% | 159,415 (74.9%) | 875/6,408 |
| Literature | Reagent | 361,530 | 79.7% | 97.9% | 97.1% | 344,015 (95.2%) | 749/2,668 |
| USPTO-Condition | Catalyst | 57,635 | 89.8% | 98.2% | 98.2% | 55,157 (95.7%) | 42/53 |
| USPTO-Condition | Reagent | 425,903 | 90.0% | 97.8% | 97.8% | 416,180 (97.7%) | 207/233 |
| CbyD | Catalyst | 13,575 | 41.1% | 65.5% | 65.0% | 8,774 (64.6%) | 219/1,330 |
| CbyD | Ligand | 2,569 | 44.8% | 91.4% | 90.7% | 2,325 (90.5%) | 122/293 |
| CbyD | Reagent | 65,861 | 50.2% | 83.9% | 83.7% | 54,371 (82.6%) | 817/5,248 |
| HiTEA | Catalyst | 43,624 | 50.6% | 58.8% | 58.6% | 25,551 (58.6%) | 139/800 |
| HiTEA | Reagent | 35,383 | 39.7% | 66.2% | 66.2% | 23,398 (66.1%) | 135/585 |

Roche reaches 179,374 of 198,593 uses (90.3%). The four precedent corpora
together reach 1,089,186 of 1,219,057 uses (89.3%). By field the latter
cover 94.3% of reagent uses, 75.9% of catalyst uses and 90.5% of reported
ligand uses. In eight of the fourteen fields, fewer than 90% of all uses
pass the three checks. For 81,463 passing uses, no possible role overlaps
the field's hint preferences. Field hints are broad. Only independent
assessment of reaction context can measure role correctness.

For a stricter check, we held each resolved ID fixed and ran the
[contextual role resolver](../condition_registry/contextual_roles.py) with
the field hint and no additional preferences. Requiring a single compatible
primary role for each input gives 1,014,638 passing uses (71.6%) and
418,214 complete records (56.1%). Of the uses that passed the original
three checks, 172,459 retain multiple candidates and 81,463 disagree with
the field hint. The two groups are disjoint. A single candidate can still
be incorrect. This replay leaves the catalog and recommendations unchanged.

Catalyst fields account for 86,885 of the 149,090 open uses.
Literature has 39,685 unresolved catalyst uses and 13,205 with a known
identity but an outstanding graph or role check. HiTEA has 4,696 conflicting
and 2,887 invalid catalyst claims. More aliases alone cannot adjudicate
inconsistent evidence.

## What was curated

Of the first 100 tasks, 49 of 50 role reviews, 15 of 20 graph or
material-form reviews and 6 of 30 identity reviews pass. The 70 closed
development tasks account for 105,637 additional passing uses and 82,183
additional complete records when applied alone. The 30 remaining cases
retain reasons and evidence. The larger registry expansion accounts for the
total change shown above, including the starter tasks.

- [Registry evidence](identity_evidence.v1.jsonl) accompanies all 1,304
  changed identities. The registry now contains 27,684 entries, with 146
  additions and 1,158 edits. Primary graph changes include 195 additions,
  430 replacements and 71 withdrawals. No previous identity was deleted.
  Five groups switched identity. They cover 174 free phosphine uses
  formerly assigned to a palladium complex and 31 uses of stereospecific
  SEGPHOS derivatives.
- [Role definitions](../condition_registry/definitions/roles.v2.json)
  cover 35 functions, up from 11. The catalog has 2,959 identities with
  functions, including 317 possible ligands, 26 ligand precursors, 1,904
  possible metal catalysts and 16 possible phase-transfer catalysts.
  Those counts overlap. A generic reagent field leaves TBAB ambiguous
  between an additive and a phase-transfer catalyst. Dataset coverage
  uses the same field preferences as the recipe resolver. A substance
  listed solely as an additive conflicts with the catalyst field.
  In a separate reaction-index check, 490 of 746 identities
  with new possible functions appeared in at least two source parents.
  Co-occurrence does not establish a mechanism.
- [Paired spellings](../condition_registry/definitions/paired_names.v1.json)
  cover 37 CbyD labels and 22 labels in one ORD experiment. These
  source-specific rules require exact spelling, scope and corroborating
  graph, including agreement with any other identifiers. Changes to the
  target identity or a pinned graph trigger validation.
  For example, a matching structure can distinguish the intended butyl
  isomer for `BuLi`. The spelling alone cannot make that distinction.
- [Material forms](../condition_registry/definitions/material_forms.v1.json)
  record 113 preparations, mixtures and solids, including unknown details.
  Across all fields in scope, 15,659 uses have form evidence. Of those,
  10,263 lack a resolved whole material and 6,318 have a corroborated
  constituent. The corresponding counts in the common set are 15,190,
  9,888 and 6,168. These counts overlap. A sodium hydroxide identifier
  can support a solute without specifying concentration. A palladium
  fragment cannot establish a support, metal loading or wetness.
- [Catalyst relationships](pd_ligands.v1.json) connect 31 donors to 62
  bound forms. Check the [Roche supporting information](https://doi.org/10.1021/acscentsci.5c02031.s003)
  and individual product evidence. A reported ligand already bound to the
  selected complex is not an instruction to add a second equivalent.
  Ambiguous stereochemistry and source conflicts stay visible through the
  [graph checks](graph_checks.v1.json).

## Gains and withdrawals

In the five-source replay, 188,777 uses gained all three checks and
1,956 lost them. At record level, 141,121 gained complete coverage
and 1,780 lost it. The net gain was 139,341 complete records.

| Reason for withdrawal | Uses |
| --- | ---: |
| TBTU with O-linked drawings, including 986 patent and 14 CbyD uses | 1,000 |
| Aqueous ammonia represented as a fixed ion pair | 818 |
| Unqualified amyl nitrite with no graph to select an isomer | 80 |
| Ferric sulfate or phosphotungstic acid with variable hydration | 47 |
| RuPhos Pd G1 with inconsistent solvate information | 10 |
| Karstedt catalyst solution of unspecified composition | 1 |

[Bachem](https://shop.bachem.com/product/4013268/) and
[Sigma](https://www.sigmaaldrich.com/US/en/product/sial/12806)
identify TBTU as the N-linked N-oxide. The [other connectivity](https://pubchem.ncbi.nlm.nih.gov/compound/2733207)
requires review even though the formulas agree. For amyl nitrite the
[linear ester](https://webbook.nist.gov/cgi/cbook.cgi?ID=463-04-7&cMS=on)
and the [branched ester](https://www.tcichemicals.com/US/en/p/I0089)
have distinct structures. A reported drawing can select the appropriate
isomer. For [aqueous ammonia](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/262/340/221228pis.pdf#page=1)
the material description preserves the solute and water without inventing
a concentration. A [current RuPhos solvate](https://www.sigmaaldrich.com/US/en/product/aldrich/707589)
has an explicit 1:1 composition under a separate CAS.

Separately, 81 further graph uses lost credit after form and stereo checks.
An additional 140 Roche uses of BSA now retain competing identifiers.
Those uses already lacked a unique whole structure.

All 1,294 distinct passing material IDs have a recorded reason and source.
Of these, 408 rely on one PubChem link, 192 have one other link and 694
have several links. A link count cannot establish source independence.
For the final 277 checks, 194 CAS queries returned a single matching
structure. Nine of those drawings still required correction or withdrawal
after checking the material description. Across all 277 entries, 25
compositions and 11 other drawings changed, five fixed graphs were
withdrawn, and 24 sets of possible roles changed. Role and graph changes
can overlap.

We examined 165 net-charged primary drawings in use. Of these, 156
now have complete, charge-balanced graphs representing 3,950 uses.
Nine remain without a usable structure. Of 678 charged entries with
possible roles in the pre-challenge snapshot, 100 appeared in the
audit. The other 578 remain excluded from usable graph matches in
the workbench. A formula unit of a salt or solid describes composition.
It cannot certify crystal phase, purity, concentration or loading.

## External checks and limitations

The 192 selected chemistry probes improved from 94 to 180 passes across
32 areas. This includes 106 of 108 reagents, 42 of 48 catalysts and 32 of
36 ligands. The [Thieme abbreviations](https://www.thieme.de/statics/dokumente/thieme/final/de/dokumente/zw_synthesis/CFZ-Abbreviation-List-2014.pdf)
on pages 3 through 5 yielded 115 direct identity matches in 132 entries,
up from 78. The two CAS records associated with IBX still require review.

In 42,158 records across 47 small files from a [fixed ORD snapshot](https://huggingface.co/datasets/open-reaction-database/ord-data/tree/6eab1584f228ef2a814c6a63569cb6c842cea2cb),
reagent identity matches increased from 31,525 to 36,729 of 45,418 uses
and catalyst identity matches from 27,730 to 33,640 of 52,697. ORD can
include [ligands and catalyst components](https://docs.open-reaction-database.org/en/latest/guides/catalysts.html)
under catalyst. A separate coupling screen improved from zero to 13,812 of
25,256 catalyst uses when requiring name and structure together. This
covers 27 of 171 distinct pairs, including 17 of 21 G4 pairs. All these
checks used development data. They cannot establish generalization.

### Two further development panels

- In the [Pd, Ni and Cu C–N study](https://doi.org/10.1021/jacs.6c05959),
  the [ORD file](https://huggingface.co/datasets/open-reaction-database/ord-data/blob/6eab1584f228ef2a814c6a63569cb6c842cea2cb/data/80/ord_dataset-805ad863feef48579d95d86a728035f4.parquet)
  includes 214 material codes and two empty controls. Raw bundles with
  unsupported CUSTOM identifiers yield zero complete records. After
  verifying that each code maps consistently to one set of claims, a
  separate diagnostic treats the code as provenance. It still requires
  the name, SMILES and any CAS together. Complete records increased
  from 1,090 to 26,924 of 50,688. The final count includes 13 of 17 base
  codes, 22 of 33 catalyst codes and 140 of 164 ligand codes. The
  [ORD data license](https://github.com/open-reaction-database/ord-data)
  is CC BY-SA 4.0.
- The [amide-coupling study](https://doi.org/10.1039/D5SC03364K)
  and its [public conditions](https://github.com/aichemeco/amide_coupling/blob/fa29d551e732c22186a158b536d0579cf40cc03a/data/all_HTE_with_condition.csv)
  contain 96 condition IDs but 95 distinct condition strings. This check
  includes the solvent. Coverage rose from 31 to 74 of 95 strings and
  from 14,987 to 36,986 of 47,015 wells. The main result withholds one
  missing activator, three ambiguously grouped drawings, isomer conflicts,
  unspecified stereochemistry and a salt versus phenol discrepancy.

We inspected and curated failures on both panels. They provide no
untouched estimate of accuracy.

### Reference sensitivity

The offline comparison examined 4,001 returned records from 3,925 CAS
and 248 MFCD queries to [PubChem](https://pubchem.ncbi.nlm.nih.gov/).
It flagged 174 otherwise passing groups across 105 identities and 56,599 uses.
Differences include implicit hydrogen counts, formal charge and alternative
coordination or stereochemical drawings. These are review signals. A
reference may itself depict a different material.

| Sensitivity check | Uses | Records |
| --- | ---: | ---: |
| Current catalog | 1,268,560 (89.5%) | 614,770 (82.5%) |
| Withhold the flagged groups | 1,211,961 (85.5%) | 572,510 (76.8%) |
| Withhold every use of a flagged identity | 1,176,478 (83.0%) | 538,514 (72.3%) |
| Exclude known field and role disagreements | 1,187,097 (83.7%) | 547,277 (73.5%) |
| Withhold flagged identities and exclude field disagreements | 1,097,299 (77.4%) | 477,886 (64.1%) |

The sensitivity rows each start from the published catalog. These scenarios
measure dependence on the flagged entries or on broad role definitions.
They are not precision estimates. The 300-material supplier panel remains
fixed. Graph matches rose from 181 to 187, including the loss of one
match after correcting TBTU. Linked records remain 25 and proposals
remain 220. The measures overlap and do not establish live stock.

## Repeat the audit locally

Use the [workbench build instructions](EXPANSION.md#rebuild-locally) when
installing the local sources. After changing registry definitions, publish
a new local workbench and rebuild the [reaction index](REACTION_PANELS.md).
Keep the original panel and demand snapshot when comparing registry edits.

```powershell
python -m reagent_poc.enrich build
python -m reagent_poc.reaction_index
python -m reagent_poc.enrich coverage
```

With a current workbench, export a read-only review queue. These commands
run from the repository root. Choose new output paths for archived runs.

```powershell
$review = 'results/ai_native/reagent_review'
python -m reagent_poc.enrich breadth --output "$review/first.json"
python -m reagent_poc.enrich breadth --previous "$review/first.json" --output "$review/replay.json"
```

The [policy](breadth.v1.json) orders groups by uses separately in each
scope, corpus and field, takes the first 90% of uses including all cutoff
ties, then adds every group with at least ten source parents. The resulting
core contains 4,271 groups and 1,352,140 uses. It includes 1,254,528 passing
uses, up from 1,075,875. Reported field totals include rare uses as well.
Supplemental supplier-panel rows, control markers, missing identifiers,
solvents and untyped inputs do not enter the core.

Inspect `tasks` for identity, graph, role or combined gaps. One resolved
identity can group several source claims into one task. An unresolved
identifier set stays scoped to its original source and field.
`candidate_only` records a single lead plus unsupported evidence. This
more restrictive check excludes conflicts, material forms and additional
warnings. It found 114 groups covering 3,482 uses after expansion.
`workbench_id` locates the original review task.

### Optional offline evidence

The [reference loader](references.py) accepts UTF-8 JSON Lines from an
authorized local snapshot. Provide one object per returned record. Every
field is a string. A CAS example follows the exact schema below.

```json
{"schema_version":"reagent_reference.v1","source":"PubChem","record_id":"8000","url":"https://pubchem.ncbi.nlm.nih.gov/compound/8000","as_of":"2026-12-31","query_cas":"109-63-7","name":"Boron trifluoride etherate","smiles":"B(F)(F)F.CCOCC","formula":"C4H10BF3O"}
```

For an MDL query, use `reagent_mfcd_reference.v1` and replace `query_cas`
with `query_mfcd` using `MFCD` followed by eight digits. Keep competing
hits. Each query, source and record ID combination must be unique.
The date is the observation date. Use the actual reference structure
and formula, or an empty string if missing. Never substitute a registry
drawing for the returned drawing. No live search runs in the library.

```powershell
python -m reagent_poc.enrich breadth --references "$review/references.jsonl" --output "$review/checked.json"
python -m reagent_poc.enrich breadth --references "$review/references.jsonl" --previous "$review/checked.json" --output "$review/checked-replay.json"
```

Compare `reference_audit.checks` for otherwise passing claims, as well as
`tasks[].groups[].references` for open cases. A graph difference preserves
the compared formulas, charges and excess atoms when available. Resolve
differences with the [review process](EXPANSION.md#how-to-review).
The exported file contains private source identifiers. Keep it local.

### Whole-record replay

Use `--records` to read local Roche wells and original precedent
observations. Supply a directory after the option to select a different
precedent data root. The default is `precedent_poc/data`. This operation
takes longer than an aggregate export. It requires the complete published
demand and matching source snapshots.

```powershell
python -m reagent_poc.enrich breadth --records --output "$review/records.json"
```

The optional `record_coverage` object includes totals, per-corpus results,
the equally weighted mean of parent completion rates and task priorities.
A source observation or well with no eligible identifiers is excluded from
the completion denominator. Original rows are scanned in the same order as
demand extraction, stopping at the last relevant scope. A duplicate
observation, repeated mention or multiple fields blocked by the same task
cannot inflate that task's opportunity.

- `single_task` counts observations for which exactly one selected task
  blocks completion. The priorities list orders tasks by this count
  (`additional_if_resolved`) and then by records affected. Join on
  `task_id` for evidence. It is an upper bound if only that task's
  selected groups change. Some tasks should remain unresolved.
- `multiple_tasks` counts observations that need several selected tasks
  together. `outside_core` counts those with a gap outside the selected
  groups, even if a selected group is also missing. These two categories
  and `single_task` partition incomplete observations.
- Include `--references` to measure coverage after withholding flagged
  groups or all uses of flagged identities. Without a reference feed,
  neither scenario removes any matches.

On the frozen sources, 73,901 incomplete observations have just one blocking
task, 8,543 have several selected tasks and 47,800 include a gap outside the
common set. These groups account for all 130,244 incomplete observations.
The CLI reproduced the separate record audit for every corpus, both
reference scenarios and all 1,868 individual task counts.

### Check role choices

Use `--roles` for the [role audit](role_coverage.py). Add `--records` to
count wells and observations where each eligible input has a single
compatible role. Both flags are optional. The diagnostic leaves material
IDs, task fingerprints, workbench decisions and recipes unchanged.

```powershell
$review = 'results/ai_native/reagent_review'
python -m reagent_poc.enrich breadth --roles --output "$review/roles.json"
python -m reagent_poc.enrich breadth --roles --records --output "$review/roles-records.json"
```

In `role_coverage`, `all` and `fields` count eligible groups and uses.
The decisions cover every passing group, including those outside the
common set. The registry resolver receives the resolved substance ID and
the field as a normalized hint. No second column preference or reaction
preference is supplied. The output preserves the reported identifiers,
scope, example IDs, candidate roles, rule evidence and warnings. Scores
are rule confidences and have no calibration against human judgments.

| Decision | Meaning | Uses |
| --- | --- | ---: |
| `sole_supported` | One registered function, no disagreement with the hint | 991,446 |
| `selected_by_hint` | The hint selects one of several registered functions | 23,192 |
| `ambiguous` | Several functions remain possible | 172,459 |
| `conflicting` | No registered function matches the hint preference | 81,463 |

The first two rows make up `assigned`. A generic reagent hint gives no
preference. Triethylamine therefore retains base and solvent as candidates
in a generic field. The base hint selects base. A ligand alone in a
catalyst field can conflict with the hint while retaining a valid identity.

With both flags, `record_coverage.role_counts` and the corresponding
per-corpus counts partition complete records into `assigned`,
`ambiguous_only`, `conflicting_only` and `ambiguous_and_conflicting`.
Two overlapping subsets of `assigned` are also reported. `sole_supported`
requires one registered function per input. The second subset,
`assigned_without_flagged_identities`, excludes every use of a material
flagged in the optional reference check. Without `--references`, this
second count equals `assigned`.

### Check contributing reactants

The condition fields omit some inputs whose atoms enter the product.
The [contributor audit](contributors.py) searches the full and expanded
condition snapshots using exact, stereo-aware reactant components. Supply
one or several registry IDs, or omit `--substance-id` to scan the
[default panel](contributors.v1.json) of 17 possible functions.

```powershell
$review = 'results/ai_native/reagent_review'
python -m reagent_poc.enrich contributors --substance-id cas:74-88-4 --output "$review/methyl-iodide.json"
python -m reagent_poc.enrich contributors --output "$review/contributors.json"
```

The audit keeps neutral, connected primary structures with at least two
heavy atoms and a unique graph match. It excludes pooled stages, inferred
stoichiometric copies, conflicts and unresolved graphs. A new bond must
join partners from distinct reactants and retain both endpoints in one
product. The audit checks element, isotope, atom maps and product bond
order. Examples include the original observation ID, mapped or inferred
correspondence, confidence, graph warnings and both pairs of atoms.

Of 198 registry candidates, 140 qualified for this search. Across 86,353
observations with a matching component, 52,897 material–observation pairs
had a retained bond and no resolved condition entry for that material.
Of those pairs, 48,247 had matching supplied maps for both endpoints of
every counted bond and 4,650 used inferred or mixed correspondence.
Another 8,434 pairs had both a retained bond and a resolved condition ID.
A record can include several materials and occur in both sets. The audit
counts a material only once per observation, even across snapshots.

Maps support correspondence, and other warnings can still apply.
`quality_review` overlaps the evidence counts. `mapped_without_quality_review`
counts mapped pairs without the graph's reaction-core review flag. Of the
52,897 pairs with no resolved condition entry, 47,172 passed this stricter
check. Other warnings such as partial mapping can still apply.
An unresolved field can still describe the material, and a matching
reactant could be a substrate. These results assign no step-specific
function, add no ingredients and give no extra condition-coverage credit.

### Compare revisions

Changing the frequency, parent count, example or observation date alone
does not change the evidence fingerprint of an otherwise identical task.
Changes to group membership or underlying chemical evidence can reopen
review. A task in `left_queue` may have merged into a different task or
fallen outside the selected set. Check the original group before counting
a success. Compare runs with the same reference input to isolate catalog
changes.

The development queue fell from 2,932 tasks to 1,868. The new queue has
1,604 identity gaps, 161 role gaps, 57 graph gaps and 46 missing both
graph and role. Replaying the same reference snapshot gave 1,868 unchanged
tasks with no additions, departures or altered evidence.

The catalog comparison used revision prefixes `70728ab6d22f946d…` and
`60e60aa9bd9b43bd…`, demand digest `8e1ce62fe94fc622…`, panel digest
`ee17a59b5613288c…` and RDKit 2026.03.4. The whole-record and
equal-parent figures come from replaying the source observations. Marginal
counts alone cannot show which gaps occur in the same record.

## Release boundary

Use [the project plan](PLAN.md) for independent chemistry review, exact
product verification and release targets. The development decisions and
screening panels cannot replace a blind check of newly sampled links,
adjudication or the untouched evaluation. Retain uncertainty about
stereochemistry, mixtures and bound ligands throughout that process.
