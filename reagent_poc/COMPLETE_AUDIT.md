# Reagent coverage and screening audit, 30 December 2026

This is the frozen v0.12 baseline. See [reaction panels](REACTION_PANELS.md)
for the catalyst update and the repeated Roche comparison.

**The registry resolves 4,912,382 of 6,542,556 uses (75.08%).** The previous
registry resolved 4,885,772 on the same uncapped extraction. The gain of
26,610 uses covers 118 additional groups. No previously resolved use lost
its identity. Three patent occurrences changed from a hydrate to anhydrous
cerium(III) chloride because the complete input was `Cl[Ce](Cl)Cl`.

## What the percentages mean

A use counts one observation with the same corpus, reported field and exact
set of typed identifiers. A group collects all uses of that combination.
Multiple labels can identify the same chemical. A single reaction can
contribute multiple uses. Resolution requires a single whole material.
Component lists and possible ion groupings remain separate. These figures
measure coverage. Accuracy still requires independent review.

We scanned the six named Roche fields across 72,142 wells in 595 ELNs,
excluding blank, control and explicit missing values. We kept 257,499
literature observations, 437,112 additional expanded observations and
1,414,143 route steps. We removed 257,499 repeated observation IDs from
the expanded database. Different IDs can still represent related reports.
The original preview omitted 41,383 groups representing 98,602 uses.

## Coverage by reported field

**Before** and **now** use identical denominators. **Graph** counts uses
with a unique, balanced registry structure after graph holds. The source
field alone cannot establish the role of a substance. In particular, the
patent route agent field combines roles and may contain disconnected ions.

| Source | Field | Uses | Before | Now | Graph | Groups resolved |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Roche v2.1 | Additive | 18,088 | 87.97% | 87.97% | 75.51% | 95 / 192 |
| Roche v2.1 | Base | 61,978 | 96.76% | 96.76% | 95.79% | 65 / 149 |
| Roche v2.1 | Catalyst | 56,600 | 84.87% | 84.87% | 43.99% | 101 / 236 |
| Roche v2.1 | Coupling reagent | 7,164 | 98.16% | 98.16% | 93.10% | 37 / 39 |
| Roche v2.1 | Ligand | 54,763 | 92.75% | 92.75% | 76.16% | 103 / 153 |
| Roche v2.1 | Solvent | 71,533 | 99.89% | 99.89% | 97.04% | 65 / 68 |
| Literature | Catalyst | 212,977 | 80.61% | 80.61% | 68.90% | 1,411 / 6,408 |
| Literature | Reagent | 361,530 | 97.86% | 97.86% | 91.64% | 1,476 / 2,668 |
| Literature | Solvent | 363,244 | 99.81% | 99.81% | 98.57% | 344 / 446 |
| USPTO-Condition | Catalyst | 57,635 | 92.67% | 95.70% | 95.70% | 40 / 53 |
| USPTO-Condition | Reagent | 425,903 | 97.20% | 97.30% | 97.30% | 198 / 233 |
| USPTO-Condition | Solvent | 406,122 | 99.46% | 99.46% | 99.46% | 74 / 86 |
| CbyD | Catalyst | 13,575 | 30.42% | 52.58% | 51.88% | 101 / 1,330 |
| CbyD | Ligand | 2,569 | 46.94% | 47.53% | 46.67% | 65 / 293 |
| CbyD | Reagent | 65,861 | 53.90% | 66.19% | 65.90% | 511 / 5,248 |
| CbyD | Solvent | 59,017 | 92.77% | 92.77% | 92.41% | 138 / 428 |
| HiTEA | Catalyst | 43,624 | 36.10% | 50.83% | 50.69% | 74 / 800 |
| HiTEA | Reagent | 35,383 | 47.13% | 49.57% | 46.19% | 46 / 585 |
| HiTEA | Solvent | 39,220 | 85.37% | 85.37% | 84.86% | 35 / 94 |
| Patent routes | Unspecified | 4,185,770 | 64.78% | 64.93% | 64.93% | 4,088 / 30,211 |

Roche resolves 253,197 of 270,126 uses (93.73%) and 466 of 837 groups.
Together, the four role-labelled precedent corpora resolve 1,941,416 of
2,086,660 uses (93.04%). Common labels account for much of this result.
Across all sources, 9,067 of 49,720 groups resolve. Usable structures
cover 4,820,969 uses (73.69%) and 8,023 groups. Replaying the original
registry and graph checks on the same groups gave 4,787,920 uses (73.18%).
The gain of 33,049 includes previously resolved materials with repaired
structures. We changed 80 registry entries, including 32 primary structures.

Across the four precedent datasets with explicit fields, 829,311 of
888,677 reagent uses (93.32%) and 256,156 of 327,811 catalyst uses
(78.14%) resolve. These totals exclude solvents, separate ligand fields,
Roche wells and patent route agents with unspecified roles.

The [identity evidence](identity_evidence.v1.jsonl) records the individual
sources. Examples include intact metal dimers, ligand identifiers, explicit
counterions and common abbreviations supported by a matching graph.
Conflicting structures, incompletely specified supported catalysts and
ambiguous stereochemistry remain review items. For example, the same MDL
code MFCD00011184 appears for [anhydrous platinum oxide](https://assets.thermofisher.com/chem-specs-pdf/retrievePdf?rootSku=040402&sku=040402.03)
and a [hydrate](https://www.merckmillipore.com/MC/en/product/mm/807346).
The code alone cannot distinguish them.

## What the five new roles can screen

The audit iterated the registry one role at a time, excluding held entries
and mapped precatalysts. It applied the designer's reference checks and
requested a balanced panel of up to 96 wells with all sourcing options.
Each column counts reference materials in that role. A reference may
qualify in more than one role. The last two columns require at least one
selected alternative with that many matched Roche experiments.

| Role | Candidates | Eligible references | With alternatives | ≥1 experiment | ≥3 experiments |
| --- | ---: | ---: | ---: | ---: | ---: |
| Coupling reagent | 37 | 9 | 7 | 2 | 0 |
| Oxidant | 19 | 7 | 5 | 0 | 0 |
| Reductant | 14 | 4 | 2 | 0 | 0 |
| Acid | 9 | 6 | 6 | 0 | 0 |
| Additive | 63 | 22 | 20 | 5 | 2 |

Only coupling reagents and additives have dedicated Roche fields among
these roles. The paired evidence holds the other fields and readout label
fixed. Missing labels exclude many zero-area measurements. Treat these
panels as proposals for review. The screens do not predict a yield or
establish interchangeability.

## Source records and reproducibility

Follow the [rebuild instructions](EXPANSION.md#rebuild-locally) without a
preview limit. On **Coverage**, expand **Identity and structure by corpus**.
The complete demand digest and original 300-material panel are pinned in
[the benchmark](commercial_panel.v1.json). That panel has 25 exact product
links, 181 supplier graph matches and 220 pending product proposals. The
categories overlap and do not establish stock availability.

Use `python -m reagent_poc precedents XPhos --limit 3` or open **Reported
uses in Precedent Lab** in a lookup or alternative. Optionally pass
`--reactant` with one exact reactant SMILES. The query checks the source
snapshot hash, reported field and complete typed component. It inspects
up to 200 indexed candidates per corpus in source order and flags
truncation. Results retain original references, conditions, outcome types,
graph status and warnings. These are individual, unpaired observations.
The designer keeps the reported yields separate from Roche LC areas.
