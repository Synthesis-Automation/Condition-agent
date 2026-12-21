# Phase 4 · Keeping experiments and choosing when to search again

21 December 2026 · [Compare ten reactions](../results/ai_native/phase4_20261221/review.html) · [Study protocol](../results/ai_native/phase4_20261221/PROTOCOL.md) · [Run notes and reproduction](../results/ai_native/phase4_20261221/RUN.md)

**Start with one combined search. Keep the underlying experiments available for follow-up.** On ten new reactions, a single longer search of the local sample and public literature retained the most distinct supported systems. All three workflows found a supported first choice on every target. Only three of the longer searches could substantiate five distinct choices.

The pilot measures literature support. The agents, reviewers and scoring rules cannot establish experimental performance. The ten reactions were development cases. Independent human review and the untouched evaluation remain open.

## What changed in Python

[Experiments](experiments.py) keeps a local observation or a reader's transcription of one published example under a stable reference. The reference opens the full record. A group can accumulate references without combining their conditions or yields. The same paper can supply several experiments, and two reports can describe the same experiment. Identity across reports remains a review decision.

The [Python example](README.md#keep-individual-experiments) shows how to reopen a collection and inspect the graph and original conditions. In a Precedent Lab Python turn, `evidence.experiments()` builds a fresh collection from the retained local references. The browser continues to persist local citations and notes. Public transcriptions and groups can be saved in a persistent Python workspace. The pilot adds no ranking rules or web endpoints.

In a [size check](../results/ai_native/phase4_20261221/size.json), both 512 and 5,000 local records produced the same five-row preview of 1,288 characters. Saving and reopening preserved all 5,000 rows, including 1,445 unresolved graphs. The local memory increase for 5,000 detached records was about 129 MiB on this run. For broad exploration, filter the database selection first.

## 4A · Blind replay of 94 previous proposals

We shuffled the 18 paired inventories from [Phase 3](PHASE3.md), hid the earlier rankings and reviews, and asked fresh agents to group all cards, pick representatives and flag conflicts. Each compact card kept proposed conditions separate from the searcher's local and public evidence summaries. A private lookup restored every original citation. After ranking, the review separated multi-experiment claims, retained context-only references and saved the resulting collection. The model did not receive these later annotations.

| Replay check | Result |
|---|---:|
| Same-system pairs grouped together | 41 of 42 |
| Different-system pairs kept separate | 497 of 497 |
| Citation links recovered across the 94 proposals | 113 of 113 |
| Supported selections on the representative card alone | 57 |
| Supported systems including retained reports for that system | 58 of 59 possible |
| First choices backed by an exact transformation | 14 of 18 |

The sole split involved two Pd/P(t-Bu)₃ implementations. Both readings of Scheme 144 distinguished the bromide branch from the iodide branch. Both appearances of the phenylhydrazine procedure conflict were flagged. The nickel solvate discrepancy was flagged when both names appeared. Other summaries omitted the local identity, leaving the discrepancy invisible to the ranker. Full source access still matters.

Total prompt length fell from 150,523 to 97,320 characters. Reported input tokens fell from 212,064 to 202,818, including 149,760 cached tokens in each run. Output tokens fell from 10,816 to 5,903. The task and answer format also changed. These measurements do not isolate the effect of compression. [Pairwise audit](../results/ai_native/phase4_20261221/replay_pairs.csv) · [Selection audit](../results/ai_native/phase4_20261221/replay_summary.csv)

## 4B · Prospective comparison on ten new reactions

Each workflow had a requested budget of 250 seconds per target and identical total timeout limits. A spent the budget on one combined search. B used two independent 100-second searches and a 50-second ranking session. C reused B's first search, then could stop or spend the second search on a specific gap before ranking. **All ten first searches requested a follow-up.** C therefore tested targeted searching. The study could not assess a stopping rule. Actual times differed.

| Workflow | Listed | Distinct | Supported | Exact | Exact first | Five supported | Median time per target |
|---|---:|---:|---:|---:|---:|---:|---:|
| Initial short search shared by B and C | 41 | 37 | 26 | 12 | 8/10 | 0/10 | 146 s |
| A · One longer search | 49 | 45 | **33** | **16** | 8/10 | 3/10 | 253 s |
| B · Two independent searches | 45 | 42 | 30 | 14 | 8/10 | 2/10 | 302 s |
| C · Targeted follow-up | 45 | 41 | 29 | 15 | 8/10 | 1/10 | 304 s |

Listed counts every proposal. Distinct, supported and exact each count a system once per target. Each qualifying experiment must identify the principal system and match the reacting site and partner classes in the [structural rubric](../results/ai_native/phase4_20261221/rubric.md). Exact additionally requires the proposed inputs and product connectivity. Check temperature, time, yield and catalyst loading against the specific example before transferring a recipe. The totals include analogues and can differ from a chemist's preferences.

| Reaction | Initial | A | B | C |
|---|---:|---:|---:|---:|
| Pyridyl morpholine retaining bromide | 1 | 1 | 1 | 1 |
| Aryl chloride with 2-aminopyridine | 1 | 1 | 1 | 1 |
| Monoarylation of unprotected piperazine | 3 | 5 | 5 | 4 |
| N-arylation of 4-aminophenol | 1 | 2 | 1 | 1 |
| Suzuki coupling retaining bromide | 4 | 4 | 5 | 5 |
| 2-Bromopyridine with o-tolylboronic acid | 2 | 5 | 3 | 2 |
| Transfer of a 3-pyridyl group | 4 | 5 | 4 | 4 |
| 4-Fluorobenzoic acid with morpholine | 3 | 3 | 3 | 4 |
| Boc-glycine with benzylamine | 4 | 4 | 4 | 4 |
| 4-Chlorobenzoic acid with 2-aminopyridine | 3 | 3 | 3 | 3 |

A led B on three targets, tied on six and trailed on one. B and C each added four supported systems to the initial search. C dropped one supported polymer-bound copper system on the piperazine target. Both B and C improved the count on only three targets each. The differences are too small to establish a general winner. [Results by target](../results/ai_native/phase4_20261221/summary.csv) · [Source contributions](../results/ai_native/phase4_20261221/sources_by_system.csv)

## 4C · What was scientifically useful

- **A targeted follow-up can correct the evidence for an existing choice.** In the [3-pyridyl coupling study](https://www.lookchem.com/FreePDFArticle_127406-55-7_6457034.htm), the requested boronic acid gave 74% and the boroxin gave 86%. Keeping the entries separate strengthened the exact support for Pd(PPh₃)₄ without increasing the system count.
- **A follow-up can add a genuine alternative.** For the fluorobenzamide, [Verma et al., Tables 1 and 3](https://www.lookchem.com/FreePDFArticle/99931-94-9.htm) link CDI activation to morpholine addition. For the other amide, [patent Example 14](https://patents.google.com/patent/US20160335827A1/en) starts with a preformed acid chloride. It cannot verify the proposed oxalyl chloride activation.
- **A shared source can contain very different results.** For Boc-glycine and benzylamine, [Table 1, entries 2, 10 and 12](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/slct.202506605) gives 94% and 5% for different loadings of titanium isopropoxide, and 99% for a different titanium complex. A publication identifier alone loses the distinction.
- **The local sample contributed useful alternatives.** Among A's 33 supported systems, seven had qualifying evidence only from the local sample, twenty only from public search and six from both. The [independent structural scan](../results/ai_native/phase4_20261221/structural/README.md) agreed with all 40 index probes. All three exact one-stage local records described the same principal catalyst on one target. Across all searches the review found 43 distinct target–system pairs, 19 exact. This pooled inventory is an audit of what was found.

Two independent model readings of the first-choice recipes, blinded to the ranking, sources and workflow, both rated 8/10 A choices and 9/10 B and C choices defensible first screens. All three first choices for the 2-aminopyridine amide had an exact precedent, yet both readers flagged the absence of added base. A screen-risk opinion can differ from the documented result. [Blind assessments](../results/ai_native/phase4_20261221/blind.json)

## Grouping and the next design decision

In the 20 new paired inventories, the agent kept 367 of 367 different-system pairs separate and grouped 52 of 94 same-system pairs. Forty of the 42 splits came from a single direct substitution. The agent treated base, heating and solvent changes as distinct. The remaining two involved EDC additives. These pair counts overlap and give extra weight to crowded groups.

We ran an [exploratory one-sentence clarification](../results/ai_native/phase4_20261221/RECHECK.md) on all 38 old and new inventories. It reduced splits on the new inventories from 42 to two, but introduced a false merge of oxalyl chloride and thionyl chloride in each cohort. New-inventory support went from 59 to 58, and supported first choices from 20 to 19. One extra draw per inventory cannot separate the effect of the wording from model variation. We left the default instructions unchanged. [Comparison](../results/ai_native/phase4_20261221/clarify_summary.csv)

**Keep the evidence interface small.** Use the longer combined search as the working default for future trials. Investigate specific uncertainties when they affect a decision. Show alternative procedures under the same tentative system, retain conflicting observations, and allow fewer than five suggestions. The next comparison should test a real choice to stop against a measured cost for continuing, with new targets and no review labels in the prompt.
