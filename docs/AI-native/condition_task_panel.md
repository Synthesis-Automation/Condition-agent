# Can a short agent request find five useful condition systems?

20 December 2026 · Development evaluation

**The agents found five distinct systems with local literature support in
3 of 20 attempts.** Two successes came from the same Suzuki target. The
third came from a C–N coupling where none of the five reports matched either
full nearby-group pattern. A useful answer may contain only one or two
well-supported options.

The [ten hypothetical reactions and their checks](condition_task_panel.json)
were defined before looking at the corpus. None had the same product as
the 20 earlier development questions checked. They include six C–N
challenges, two amidations and two Suzuki couplings. Exact lookups
completed with no identical reaction in the connected catalogue.

## What changed when an agent selected the reports?

The [earlier pilot](compact_interface_pilot.md) compared two interfaces.
This study kept the compact Python interface and chemistry unchanged.
We compared the agents with taking the first five indexed reports,
without filtering or reranking. We scored that fixed list twice per target
to match the two agent attempts. Counts below sum the number of systems
within each list. The same system can count again in another session.

| Across 20 attempts | First five | Agent choices |
|---|---:|---:|
| Reports inspected in the final lists | 100 | 78 |
| Reports meeting the local chemistry and source criteria | 62 | 52 |
| Distinct identifiable systems supported by those reports | 26 | 41 |
| Systems with fully resolved ingredients and no known conflict | 12 | 30 |
| Systems matching at least one additional local pattern | 14 | 24 |
| Systems matching both additional local patterns | 4 | 2 |
| Sessions with at least one qualifying system | 16 | 17 |
| Sessions with five qualifying systems | 0 | 3 |

Agents found more qualifying systems in 10 comparisons, tied in eight
and found fewer in two. All 78 citations linked to their original reports.
Every cited observation also occurred in the corresponding fixed search.
Agents cited fewer reports while covering more identifiable systems.
Among the 17 completed comparisons, both methods selected
52 locally matching reports. The first five contained 23 with an unclear
key system. The agents selected nine such reports. After also combining
repeats, this left 21 distinct systems for the first five and 41 for agents.

Three sessions timed out after 210 seconds. A4 and C3 timed out on the
second attempt and S4 on the first. They count as zero. They had completed
both search and source review. Across all sessions the workspace recorded
52 completed scientific calls and no failed scientific calls. Shell or
answer delivery can still fail. The agents ran up to five at once on a
shared host, so elapsed times include contention.

## Where the evidence was available

The first three numeric columns count **individual reports** in a fixed
search of 512 candidates per target. The last three count **distinct
identifiable systems** with local support in each final list. A dash
means a timeout. The detailed patterns vary by question and do not test
every substituent, reaction condition or stereocenter.

| Task | Local | Either detail | Both details | First five | Run 1 | Run 2 |
|---|---:|---:|---:|---:|---:|---:|
| C1 · Hindered chloroarene and aniline | 118 | 15 | 1 | 1 | 1 | 1 |
| C2 · Chloropyrimidine, retained Br and alcohol | 56 | 7 | 1 | 1 | 1 | 1 |
| C3 · Pyridyl bromide and free aminophenol | 15 | 0 | 0 | 0 | 2 | — |
| C4 · Aryl iodide and Boc-piperazine | 15 | 9 | 0 | 1 | 2 | 2 |
| C5 · Aryl bromide and chiral amino alcohol | 140 | 0 | 0 | 3 | 5 | 3 |
| C6 · Exocyclic amination of an unprotected aminopyrazole | 56 | 0 | 0 | 0 | 1 | 1 |
| A3 · Hydroxyethylpiperazine amidation | 283 | 18 | 0 | 1 | 3 | 3 |
| A4 · Boc-valine and a chiral amino alcohol | 505 | 220 | 3 | 3 | 3 | — |
| S3 · Bromobenzonitrile and an arylboronic acid | 353 | 42 | 0 | 1 | 5 | 5 |
| S4 · Hindered aryl chloride and a pyridyl boronate | 68 | 24 | 0 | 2 | — | 2 |

Across the six C–N searches, 400 of 3,072 entries met the local criteria.
Only 31 matched either additional pattern, and two matched both. These
are counts within capped searches. C3 and C6 returned exactly the same 512
observation IDs in different orders, giving 4,608 distinct observation IDs
across the ten pools. The local filters retained different records.

### Why the strict count fell

Only C1, C2 and A4 had any matches on both detailed patterns.

- **C1** had one such report at position 12. Both agents identified it.
  The catalyst precursor was named, but a second key ingredient appeared
  only as a CAS number. Article titles suggested ligand or catalyst classes
  in this case. The ingredient lists could not independently verify the
  three more specific assignments across the first answer. We kept the raw
  identifiers and marked those assignments unverified.
- **C2** had one such report in first position. Only the first agent
  cited it. The second returned the same broad base-only category with
  weaker evidence for the nearby groups. The presence of base and solvent
  alone cannot establish the reaction mechanism.
- **A4** had three such reports. The first agent retained the HATU example
  at position 1. The second session timed out. A separate EDC example at
  position 100 matched both patterns but differed in substrate structure.
  Stereochemical transfer remains unverified.

The first five and agents each cited four reports matching both patterns
across the 20 comparisons. Two agent citations were the unresolved C1
report. Counting only identifiable systems therefore favored the first five.

## What we learned by opening the sources

After freezing the results, we checked three specific cases. The following
observations supplement the offline study. They do not change its scores.

**C1 · A ligand can be recovered from the original experiment.**
The two agents selected the same hindered chloroarene example. Its recorded
second key ingredient was `2565981-07-7`. In the [supporting information from
Wilders and colleagues](https://doi.org/10.1021/acscatal.0c04280.s003),
compound 13 on page S35 uses Pd₂(dba)₃ and ligand 4o. Page S52 identifies
4o as AlisonPhos. The procedure gives 84% isolated yield. The dataset gives
90% with an unspecified basis. Keep both observations separate. This verifies
the ligand for this procedure. The paper alone does not establish a general
CAS alias or explain the yield difference.

**C2 · The chloride belongs to the amine salt.**
The corresponding [patent, Example 413, Step A](https://patents.google.com/patent/US9434743B2/en)
uses pyrrolidinol hydrochloride with DIPEA in ethanol. The extra `Cl` in the
ingredient list is consistent with the salt. The cited substrate has an
additional pyrimidine methyl group. Palladium appears in the subsequent step.

**C5 · A similar entry belongs to workup.**
An additional product search with explicit NH and OH constraints found
a report outside the original 512. The mapped C–N formation and amino
alcohol pattern matched. The electrophile has a nitro group and the
nucleophile is a diol. [Reference Example 104, Step 1](https://patents.google.com/patent/US20130225548A1/en)
places aqueous hydrochloric acid after the reaction with DIPEA in ethanol.
The intact recipe screen returned unknown and its capability check was
uncovered. The record helps interpret the source chemistry and cannot
establish that this activation transfers to C5.

### Can a narrower search recover missing local detail?

We followed up on C3, C5 and C6 because no eligible report in their
original pools met either additional pattern. We used the existing
precise molecule, bond change and substructure lookups in the
[precedent library](precedent_library.md). Exact component pages were
limited to 20 results and fragment pages to 10. Several pages were
truncated and one C5 query was too broad.

The first C3 bond search found three broad local matches. All three
contained an ether where the target has a free phenol. Requiring an
explicit OH removed those examples. The C5 example above was the only
additional detailed match found in these focused checks. No detailed C6
match emerged from the inspected pages. None of these bounded results
establishes full-corpus absence.

**Design implication.** Keep the short goal and the existing Python entry
points. The next comparison should test whether a small, optional source
excerpt for a selected ingredient helps the agent verify its identity,
stage and role. Track incorrect assignments and extra tokens alongside
the number of distinct systems. Preserve the underlying identifier and
the supporting source when the evidence is incomplete.

## What the counts mean

Each fresh session received a reaction, the same short goal, the offline
Python entry point, a citation format and the time budget. No search order,
motif checks or grouping rules were provided to the agents.

> Recommend up to five chemically diverse, literature-supported condition
> systems for this reaction. Prioritize the reaction center and nearby
> functional groups. Explain important uncertainties. Give fewer when warranted.

The assessment required distinct aligned partners, a verified formed bond,
precursor patterns at the edited atoms and a product pattern at the two
retained endpoints of that same bond. Each additional context requires
both its precursor and product patterns. Unresolved alignments earned no
credit. C6 specifically requires the depicted pyrazole tautomer in its
detailed check. Related tautomers can be missed.

The source had to link to a recorded reference with no transfer block,
known hard conflict, low-yield exclusion or nonpositive measured yield.
Missing measurements remained unknown. Two separate model reviews saw
ingredient records stripped of rank, query and structural score. One
grouped 84 distinct ingredient records. Another checked 70 distinct
agent claims against the reported ingredients. Neither review established
amounts, operating conditions, source text accuracy or experimental success.

Different catalyst precursors or ligand sets and different amide activators
counted separately. Base, solvent, additive and solvate changes alone
did not create another group. A reported base-only C–N substitution could
count once. A base-only record could not identify an amide activator or
Suzuki catalyst. Ingredient groupings are provisional, particularly for
unresolved identifiers and possible ligand roles.

Seven cases delivered both answers. Across those pairs the agents shared
14 of 20 qualifying systems in the per-case unions and 18 of 48 cited
observations. The 17 completed sessions recorded 277,447 uncached input
plus output tokens, or 0.148 qualifying systems per 1,000 such tokens.
Including cached input gives 4,068,639 tokens. The three timed-out sessions
had no usage counters. These numbers exclude those costs.

The results describe a small, deliberately challenging panel of hypothetical
targets. They provide no target yields, independent chemist review or
untouched release evaluation.

The local investigation in `results/ai_native/broad_interface_20261220/`
includes `report.html` for interactive structure and source review,
`sources.csv` for the submitted and reference lists, and the scripts,
session receipts, grouped decisions and audit files. Only synthetic task
definitions and aggregate findings belong in the repository.
