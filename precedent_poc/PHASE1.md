# Phase 1 · Which condition systems did the agents find?

21 December 2026 · [Interactive review](../results/ai_native/phase1_20261221/review.html) · [System ledger](../results/ai_native/phase1_20261221/systems.csv) · [All reviewed records](../results/ai_native/phase1_20261221/records.csv) · [Local protocol](../results/ai_native/phase1_20261221/PROTOCOL.md)

**The agents filled all 16 available shortlist positions with distinct, locally supported systems, yet identified only 24 of 55 reference systems before ranking.** A list of five can look complete while leaving other plausible catalyst systems unexplored. Two questions had no qualifying precedent in the sample.

## Where did evidence drop out?

We froze six new questions in familiar reaction environments, the original 100,000-observation literature sample `11c796d8c6f3` and the local eligibility rules. Each fresh agent chose its own search strategy and saved an evidence inventory before ranking up to five systems. Two independent AI reviewers classified the single-stage matches without access to the answers. We reconciled and sealed the reference before scoring.

| Requested transformation | Local rows | Single stage | Qualified rows | Reference systems | Identified | Shortlisted systems |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A · Dichloropyrimidine, C4 amination | 38 | 36 | 31 | 1 | 1 | 1 |
| B · Same inputs, C2 amination | 2 | 0 | 0 | 0 | 0 | 0 |
| C · Aryl bromide and 4-aminobenzonitrile | 254 | 198 | 156 | 26 | 7 | 5 |
| D · Bromochloropyridine and 4-carbamoylphenylboronic acid | 339 | 279 | 245 | 18 | 8 | 5 |
| E · 6-Chloronicotinic acid and a phenolic amine | 99 | 38 | 35 | 10 | 8 | 5 |
| F · 2,6-Difluorobenzoic acid and 4-aminophenol | 0 | 0 | 0 | 0 | 0 | 0 |
| **Sum across targets** | **732** | **551** | **467** | **55** | **24** | **16** |

- **Retrieval.** A separate traversal of all stored graphs using uncapped RDKit embeddings agreed with the public searches on all 732 observation IDs and 741 oriented bond matches. The agents’ own site searches also returned at least one qualifying row for every reference system in replay. A row inside a Python selection establishes access only.
- **Discovery.** Of 30 inventory entries, 28 had qualifying primary evidence. Grouping by target and principal chemistry left 24 of 55 systems (44%). Agents identified 12 of 33 systems supported by a single citation string and 12 of 22 with multiple citations. These counts describe the saved inventories. Agents sometimes deliberately set aside distant analogues.
- **Selection.** All 19 submitted primary entries passed the local site, source, ingredient and step checks. Four C4 formulations count as one direct substitution under the fixed rule. The per-target limit is the smaller of five and the reference count, giving 16 possible distinct choices in total. Both unanswerable cases were left empty. Recall for each empty reference set is undefined.
- **Proximity.** Only one of the 467 qualifying records met all extra nearby-feature checks for its question. The C4 answer cited it as additional evidence. None of the six exact target products was indexed. Reference coverage measures local support and cannot establish the best ranking or predict experimental success.

## Why the distinction matters

**C–N coupling.** For C, the supported copper oxide example `r81148.30d21296da` retains chlorine on the exact aryl bromide. The Pd/BINAP example `r94793.98c65e0f47` uses the exact cyanoaniline with a different bromide. Keep the two citations separate. No qualifying record tested both features together.

**Suzuki coupling.** In D, Pd/PPh₃ and Pd/dppf account for 202 of 245 qualifying observations. The first agent narrowed its search to unfused rings, reducing the available groups from 18 to 12, and identified eight. Its Pd/PPh₃ citation `r9078.d27f373df1` retained chloride with Br in the other position. The repeat found `r25844.4f27d7c1c5`, which matches the target positions on a more substituted ring. This strengthens the site evidence for an existing system. Neither example tests the target primary amide.

**Amide formation.** Both inventories included a BOP example with an unexplained missing methyl group. We excluded it. Two other BOP records passed, including `r14472.783ccf0911`. Their fused ring limits transfer. Neither inventory identified TBTU with qualifying evidence. On F the acid subset contained 20 observations, including nine unresolved graphs. No listed reactant was a primary aniline in those rows.

## How stable were the choices?

As a separate exploratory check, we repeated the three questions with more than five reference systems. A fresh agent had the same question and access, without feedback. We selected this comparison after inspecting the first Suzuki submission. Original scores were preserved.

| Target | First inventory | Repeat inventory | Union | Shared supported shortlist systems |
| --- | ---: | ---: | ---: | ---: |
| C · Aryl C–N | 7 | 20 | 20 of 26 | 4 |
| D · Suzuki | 8 | 11 | 11 of 18 | 4 |
| E · Amide | 8 | 8 | 8 of 10 | 5 |
| **Total** | **23** | **39** | **39 of 54** | **13** |

Repeating the searches added 16 supported systems to the combined inventories at additional cost. The C–N agents chose the same first four systems in order. Across repeats 14 of 15 primary entries passed. In D the local record `r45952.cd7123737c` supplied a catalyst identifier and a title mentioning P(t-Bu)₃. Its metal identity remained unresolved under the frozen rules. A [previous paper check](HARD_CONDITIONS.md#two-checks-against-the-papers) illustrates why this is worth following up separately. This small comparison cannot estimate a typical improvement from a second search.

## How robust is the reference?

The two reviewers agreed on eligibility for 544 of 551 records. The seven disagreements involved four procedures permitting a boronate ester, two uncertain catalyst assignments and the BOP structure discrepancy. We held all seven out. We also excluded five solvent-only C4 rows and grouped simple Pd salts with unspecified ligand together. A missing ligand field cannot establish ligand-free catalysis.

The review accepts explicit local systems and flags contextual identities supported by a specific title and ingredient ID. It permits extra transformations when the required site is established. Excluding contextual assignments, reviewer-only identities, unspecified ligands, flagged extra transformations and inferred copies left 41 reference systems, 22 identified and 15 distinct shortlisted. This sensitivity check does not change the original scores.

The [input audit](../results/ai_native/phase1_20261221/inputs/REPORT.md) found no supplied reactant SMILES missing from the left side in any of the 100,000 observations. Among 12,187 single-product rows with atom shortages, 12,113 had condition identifiers. All 45,897 occurrences were CAS fields. A reagent might supply atoms, but its identifier alone cannot establish that role. The snapshot stayed unchanged. [Graph retries](HARD_CONDITIONS.md#can-we-recover-unresolved-graphs) remain outside this benchmark.

## What to improve next

Keep the public Python interface small. The most useful follow-up is to test whether retaining a second search’s **better site evidence** and **additional systems** separately improves the closest citations. Preserve the first ranking and its supporting records. Evaluate both the number of distinct systems and coverage of the specific competing site or nearby group. Avoid rewarding a larger inventory by itself.

The [local files](../results/ai_native/phase1_20261221/RUN.md) include all nine searches, reviewer decisions, timings, evidence and replay checks. First-run agents reported about 26–47 seconds to initial support on the four qualifying questions. Complete runs took 116–266 seconds with approximately 7–20 Python invocations. Token accounting was unavailable. The runs used RDKit 2026.03.4 and no external source access. The panel was chosen for known variation in local coverage. It is a development study with inferred atom correspondence, pending independent human review and experimental verification.
