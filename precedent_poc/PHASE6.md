# Phase 6 · Finding and citing close precedents

[Compare the searches](../results/ai_native/phase6_20261221/review.html) · [Try the Python example](README.md#inspect-one-experiment) · [Study protocol](../results/ai_native/phase6_20261221/PROTOCOL.md)

**Keep the faster planner and the optional record view. Leave the default agent prompt unchanged.** Agents used the short record and more often disclosed pooled stages. They gained two supported choices across 16 shortlists and matched exactly the same number of systems on both nearby features. This pilot gives little evidence of a consistent improvement in selection.

## What the agents found

Each interface had 16 searches on eight transfer targets, with space for five choices per search. A distinct system earns a slot once per search. Both nearby features must occur at the same observed edit. The denominators for proximity reflect the available literature after limiting each shortlist to five.

| Measure | A · Existing fields | B · Compact view available |
| --- | ---: | ---: |
| Supported first choices | 16/16 | 15/16 |
| Supported proposals before grouping | 55/80 | 56/80 |
| Distinct supported choices | 46/80 | 48/80 |
| Also matching at least one nearby feature | 44/70 | 45/70 |
| Matching both nearby features | 20/30 | 20/30 |
| Shortlists with five supported systems | 0/16 | 1/16 |
| Choices backed by only one title in the target pool | 1 | 0 |

Across each set of eight questions, A produced 23 and 23 distinct supported choices. B produced 23 and 25. B improved on three of 16 paired searches, tied on eleven and declined on two. Only the [dipeptide ester](../results/ai_native/phase6_20261221/review.html#D-B2) improved in both passes. The [pyridylmethyl benzamide](../results/ai_native/phase6_20261221/review.html#F-B2) declined twice. The number of target–system pairs recovered in both repeats was 21 out of 25 unique pairs for A and 21 out of 27 for B.

| Reaction set | Distinct A → B | At least one feature A → B | Both A → B |
| --- | ---: | ---: | ---: |
| Aryl C–N, eight searches per interface | 22 → 23 | 20 → 20 | 6 → 7 |
| Suzuki, four per interface | 12 → 12 | 12 → 12 | 8 → 7 |
| Amide, four per interface | 12 → 13 | 12 → 13 | 6 → 6 |

Restricting evidence to registry-backed identities gave 44 versus 46 distinct choices, with 18 of 28 joint matches each. Requiring at least two titles per group gave 45 versus 48 distinct choices, with 12 versus 11 joint matches. [All 32 searches](../results/ai_native/phase6_20261221/analysis/full/runs.csv) · [Paired changes](../results/ai_native/phase6_20261221/analysis/full/changes.csv) · [Sensitivity](../results/ai_native/phase6_20261221/analysis/full/sensitivity_pooled.csv)

## Where evidence was lost

The agents filled all 160 positions. Every primary citation resolved to a local record with a source. The frozen criteria excluded 12 outside the local probe, 21 with multiple stages inside the probe, 14 with ambiguous ingredients or incomplete principal systems and two with stereochemical or isotope discrepancies. The masked check accepted all 93 unique eligible claim cards, corresponding to 111 proposals. Seventeen repeated a principal group already on the same shortlist. This left **94 distinct supported choices**.

* **Source selection.** In 18 of 32 searches the command log contained qualifying references for five or more distinct groups. Only one shortlist reached five. Across all searches the logged references could fill 133 slots after capping each list at five. This is a retrospective count. A printed reference does not show that the agent read it or could resolve its chemistry.
* **Stage uncertainty.** A separate reading found 30 multistage picks, including nine already excluded by the structural probe. A explicitly mentioned multiple stages for 7 of 13. Five more mentioned sequencing or uncertain roles. B explicitly mentioned multiple stages for all 17. These examples remain leads for article review. The one unsupported first choice was a two-stage Suzuki record, flagged by the agent.
* **Complementary evidence.** The score uses one primary citation per choice. Twelve proposals gave 14 additional short references. The review displays these records separately. It also compares the chosen record with an alternative matching more nearby features in ten cases across the 32 searches.

[Logged opportunities](../results/ai_native/phase6_20261221/analysis/full/proximity.csv) · [Stage review](../results/ai_native/phase6_20261221/analysis/full/stage_review.csv) · [All claims](../results/ai_native/phase6_20261221/analysis/full/evidence.csv)

### Two examples worth inspecting

**[Suzuki, target 9](../results/ai_native/phase6_20261221/review.html#9-B2-compare).** Of 18 qualifying records matching both nearby features, 17 were Pd/PPh₃ and one was Pd/dppf. All four searches selected Pd/dppf with the exact aminopyridyl bromide and a different boronic acid, `r151094.9f50a69b19` (*J. Med. Chem.* 2018, 61, 3114–3125). None printed the other reference, `r223329.0407bb71c0` (*J. Med. Chem.* 2017, 60, 10056–10070). It matches both the aminopyridine substitution pattern and para methoxy group but adds an ethyl substituent on the electrophile. Neither example tests the target’s ortho fluorine. The two sources support different parts of the proposed transfer.

**[Chiral benzylic amination, target 5](../results/ai_native/phase6_20261221/review.html#5-A1-compare).** All four searches chose the same nickel/bipyridine group first. Three cited the exact chiral amine with a para-CF₃ aryl bromide, `r48462.45e51ab6ef`. One cited the para-OCF₃ aryl bromide with a related benzylic amine, `r226912.25112fa109`. Both examples come from *Angew. Chem. Int. Ed.* 2021, 60, 21536–21542. The latter meets both selected motifs. The former preserves the exact amine, and both A answers also described the other experiment. The motif score captures only part of the transfer argument.

## Interface use and cost

All 16 B searches printed a complete compact record and source context. All also printed ingredient names, and 11 went back to raw data. All 163 compact displays counted once per reference per search contained only CAS-shaped component IDs. The display complements the optional name lookup. No search needed to print the entire matching pool.

| Total for 16 searches | A | B |
| --- | ---: | ---: |
| Logged command output characters | 386,516 | 367,724 |
| Input tokens excluding cached input | 214,036 | 199,892 |
| Output tokens | 34,763 | 35,495 |
| Commands | 121 | 127 |
| Median elapsed seconds per search | 134 | 146 |

The logged output was 4.9% shorter with B. Counts include one newline between command outputs. The independent [usage audit](../results/ai_native/phase6_20261221/usage/REPORT.md) omits those separators. Token counts are reported by the runtime. One A search recovered from a Python syntax error. All 32 searches finished on the first attempt.

## What changed

**Refining an existing selection.** A small selection can be checked directly against the observed edits. The pilot now does this for up to 512 rows or 2% of the snapshot, whichever is larger. Larger selections still use the molecular index. Both paths apply the same site, product and bond checks. There is no result cap or extra argument.

**Reading one source.** Printing `row.conditions` gives the sample reference, declared stage count, component IDs, citation and warnings on one line. `row.conditions.context` gives the source title, annotations and notes on demand. IDs remain grouped by component. The pilot leaves ambiguous identities and reagent roles open for review. The underlying data, graph rules, production ranking and browser sample are unchanged.

The display was checked against all 257,499 literature observations and the separate 50,000-row mixed pilot. Among 14,942 matching literature records, median length was 145 characters for the line, 379 for a tuple of reference key, stages, ingredient labels and full reference, and 6,438 for the compact JSON source payload. These displays include different amounts of information. [Measurements](../results/ai_native/phase6_20261221/fidelity.json)

## Search performance

The old and new paths returned exactly the same ordered results on 146 paired calls, including boundary checks. Each cell below sums wall-clock medians over the indicated queries. The timings use a warm library on a shared machine.

| Library | 47 refinements before | After | Including 8 broad queries before | After |
| --- | ---: | ---: | ---: | ---: |
| 100,000 | 50.80 s | 26.05 s | 87.44 s | 65.24 s |
| 257,499 | 143.41 s | 67.45 s | 250.09 s | 177.01 s |

On the full library, 22 of the 35 refinements that changed paths were faster and 13 were slower. A C–N refinement over 1,065 observations fell from 7.38 to 0.74 seconds. A selective amide query rose from 1.45 to 4.00 seconds. The cost estimate uses selection size and cannot anticipate the selectivity of every pattern. [Methods](../results/ai_native/phase6_20261221/planner/README.md) · [Per-query results](../results/ai_native/phase6_20261221/planner/timings.csv)

## Study design

The [eight new questions](../results/ai_native/phase6_20261221/rubric.md) cover four aryl C–N bonds, two Suzuki couplings and two amides from a free acid and an amine. They reuse the populated structural neighborhoods from [Phase 5](PHASE5.md). None has an exact product or input pair in the library. All sessions used the same 257,499 records, new planner, model, tools and time budget. **A** had the existing fields. **B** also had the optional view and a brief usage hint. Each target had two fresh searches per interface with reversed assignment order on the second pass. Agents received no scoring feedback, group definitions or web results.

The [reference check](../results/ai_native/phase6_20261221/availability/README.md) compared all 32 result sets and their ordered atom positions with an independent graph scan. All agreed. Of 257,499 reactions, 181,458 had resolved graphs. Unresolved records remain outside this structural comparison. A qualifying source needs the observed edit, both contributing partners, product continuity, one reported stage, a citation and identifiable principal chemistry. A masked model check compares proposed defining ingredients to the record. A group counts once per target and search. Minor base or solvent changes generally stay together. Yield, time and temperature can be missing.

| Requirement on the cited example | Available target–system pairs | Targets with at least five | Slots per eight searches, capped at five each |
| --- | ---: | ---: | ---: |
| Local reacting sites | 147 | 8 | 40 |
| Also matches either nearby feature | 62 | 5 | 35 |
| Matches both nearby features on the same edit | 16 | 1 | 15 |

The reference reuses the Phase 5 identity audit. It includes some assignments informed by source context. Of the 147 target–system pairs, 64 have only one normalized article title. Source counts measure distinct titles within each target and group. [Target-level coverage](../results/ai_native/phase6_20261221/availability/full/summary.csv)

## Decision and limits

Keep the small interface. The next comparison should test whether retaining a second, complementary citation per system helps distinguish a strong lead from a weak transfer. Use the existing Python collections and compare against a single primary citation at the same output budget. Count groups once and keep pooled stages visible for source review.

This development study uses eight deliberately chosen targets, two draws, one model, a brief hint in B, and mostly positive local literature records. These observations cannot isolate the effect of the hint, establish statistical reliability or validate experimental success. The masked review concerns principal ingredients. Full article verification, independent chemist review and untouched evaluation remain open. No web evidence was added. [Reproduction and local artifacts](../results/ai_native/phase6_20261221/RUN.md)
