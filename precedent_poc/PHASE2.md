# Phase 2 · What changed with access to local records and the web?

21 December 2026 · [Compare the 48 runs](../results/ai_native/phase2_20261221/review.html) · [Run scores](../results/ai_native/phase2_20261221/summary.csv) · [158 choices](../results/ai_native/phase2_20261221/choices.csv) · [Frozen protocol](../results/ai_native/phase2_20261221/PROTOCOL.md)

**Keep both evidence sources available. Preserve a web search that starts independently of the local results.** Combining the sources produced the most first choices with qualifying evidence. Web alone produced more exact matches. On the aryl C–N reaction, the two searches found entirely different supported systems. No single answer supplied five qualifying systems.

## What the agents delivered

We used six new target products, two fresh sessions per target and four access settings. All agents could use their own knowledge and Python with RDKit. The same question asked for up to five distinct systems, the closest supporting literature, selectivity and evidence gaps. We retained the original ranks. The primary outcome was a qualifying example supplied for the **first choice**.

| Evidence access | First supported | First exact | All supported / proposed | Blind first-choice mean / 2 | Both readers scored 2 | Median time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A · Model only | 0/12 by design | 0/12 | 0/38 | 1.83 | 10/12 | 49 s |
| B · Local | 5/12 | 0/12 | 13/44 | 1.75 | 8/12 | 136 s |
| C · Web | 10/12 | 9/12 | 22/37 | 1.58 | 8/12 | 175 s |
| D · Local + web | 12/12 | 8/12 | 26/39 | 1.25 | 3/12 | 199 s |

- **Proposal quality.** The model alone often proposed a defensible screen. Other arms independently supplied evidence for the same target and principal system in 9 of its 12 first choices, including seven exact transformations. Those checks leave the original scores unchanged. The operating details may differ.
- **Evidence quality.** All 12 first choices in D qualified through a public source. Four also qualified locally. Across all ranks in D, 12 qualified locally and 21 publicly, with seven overlapping. Five choices qualified only locally. Some papers supplied the underlying local records, so two channels can represent a single experiment.
- **Repeatability.** The first system repeated on five of six questions in each of A, B and D, and three in C. Across the six paired targets, D improved first-choice support over C twice and tied four times. It gained an exact first choice on C2 amination and lost exact matches on aryl amination. Its average blind rating fell on three targets and tied on three.
- **Practicality.** Seven first choices in C and three in D had both qualifying evidence and two scores of 2. This exploratory intersection can penalize published but unfamiliar chemistry. For example, both readers doubted the unassisted C2 substitution in hot toluene. [Compound 33, step 1](https://patents.google.com/patent/EP4153582B1/en) reports 20.9% of the named C2 product. The stated mass spectrum alone cannot resolve the regioisomer. A condition can produce some desired material and still be a poor first screen.

## What each reaction revealed

The middle columns count **distinct supported systems across both repeats** for each target, collapsing changes of solvent, base and catalyst precursor. The last column counts systems after combining C and D across all four searches. These are inventories before any five-choice limit.

| Target | Local single-stage site matches | B | C | D | C ∪ D |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 · 2,4-Dichloropyrimidine + Boc-piperazine, C4 | 36 | 1 | 2 | 1 | 2 |
| 2 · Same inputs, C2 | 0 | 0 | 1 | 1 | 1 |
| 3 · 1-Bromo-4-chlorobenzene + p-anisidine | 198 | 4 | 4 | 5 | 9 |
| 4 · 5-Bromo-2-chloropyridine + 4-methoxyphenylboronic acid | 279 | 2 | 2 | 2 | 3 |
| 5 · Nicotinic acid + ethanolamine, N-acylation | 38 | 0 | 4 | 4 | 5 |
| 6 · 2,6-Dichlorobenzoic acid + sulfanilamide, aniline acylation | 349 | 1 | 1 | 3 | 3 |
| **Sum across targets** | **900** | **8** | **14** | **16** | **23** |

**Regioselectivity changes the answer.** For C4, [EP4071147B1, preparation 35](https://patents.google.com/patent/EP4071147B1/en) reports 83% isolated. For C2, [AU2008311727A1, example 77(1)](https://patentimages.storage.googleapis.com/00/f1/d9/f4affea9a099f7/AU2008311727A1.pdf#page=152) reports 6% and [example 74(1)](https://patentimages.storage.googleapis.com/00/f1/d9/f4affea9a099f7/AU2008311727A1.pdf#page=148) reports 40% for C4 under the same stated conditions. Separate preparations cannot establish a product ratio. The attractive 62% procedure in [example 15](https://patents.google.com/patent/AU2008311727A2/en) starts from a tertiary N-methylated amine. It received partial credit only. We also withheld support for a [disputed C2 assignment in example 72](https://patents.google.com/patent/US8981084B2/en).

**The largest divergence was aryl C–N coupling.** Each C run found three exact systems. [Mehdi-Zodeh, Table 4.2](https://theses.ncl.ac.uk/jspui/bitstream/10443/2169/1/Mehdi-Zodeh%2C%20H.%2013.pdf#page=146) reports Pd with rac-BINAP and rac-Me₂-CATPHOS. [Altman et al., Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2582381/) and [the supporting information](https://ndownloader.figshare.com/files/4628395#page=9) establish CuI with pyrrole-2-carboxylic acid. D found five other systems across its repeats, all analogues. Its first choice in both runs used CuI/L5. The [verified example](https://ndownloader.figshare.com/files/54890056#page=8) retains p-anisidine but has para CF₃ in place of Cl. The observations are consistent with different search paths. They cannot establish why the agents diverged.

**Local evidence was sometimes available but poorly cited.** A separate [local check](../results/ai_native/phase2_20261221/misses/report.md) found a qualifying example for five of B's seven unsupported first choices. Both Suzuki answers cited a pinacol boronate. A local phenylboronic acid example retained the correct chloride. Both hydroxyethyl amide answers cited a pyridone acid. Another HATU record had the required nicotinic acid environment but lacked the amino alcohol. One Pd/PCy₃ answer cited double arylation despite a qualifying single arylation elsewhere. These later analogues support the principal systems only. A less exact acid match can still be useful evidence for retention of the free OH.

**A large local pool can leave the key risk open.** No submitted hindered-amide precedent combined both ortho chlorines and the free primary sulfonamide. [Pillaiyar et al., procedure B and 7v/7w](https://orbi.uliege.be/bitstream/2268/312532/1/pillaiyar-et-al-2023-development-of-ligands-for-the-super-conserved-orphan-g-protein-coupled-receptor-gpr27-with-1_Author.pdf) support T3P with both ortho chlorines but an N-substituted sulfonamide. Compound 4c in the same paper supports free sulfanilamide with a different acid. Keep these observations separate.

## A low-cost change to test next

Save the first answer and its citations. Let a fresh session search public literature independently. Compare the two evidence lists in Python by target and principal chemistry. Keep both citations when one better matches the site and another addresses the competing functional group. Let the agent rank the compact union, explicitly separating support for making the product from confidence in the first screen.

We tested the inventory part retrospectively. Two web searches retained 14 distinct target–system pairs across the panel and two combined searches retained 16. The four possible pairings of one web search and one combined search retained **18–20**, including 7–8 on aryl C–N. After capping each target at five, the mixed pair could supply at most **15–18** choices. These [pairings](../results/ai_native/phase2_20261221/pairs.csv) reuse the same runs, with unequal runtime. No agent ranked the merged lists. Test the ranking on fresh targets with a matched total budget before changing the interface.

## How to interpret the evidence

- The [local audit](../results/ai_native/phase2_20261221/structural/README.md) agreed with all 24 indexed probes on record IDs and bond endpoints. The broad local tests covered 1,719 records and 1,730 oriented sites in the frozen 100,000-observation sample `11c796d8c6f3`. No indexable row contained an exact product or both exact starting materials. Four single-stage rows matched both extra features, all for C4. We checked Boc-piperazine and O–CH₃ explicitly where the frozen patterns allowed a broader substituent. The local site counts were unchanged. Unresolved graphs remain unknown.
- A qualifying example needed the requested site, partner classes and defining system in a single traceable transformation. Local evidence required one declared stage and a resolved intercomponent edit. Its atom correspondence is inferred. Public evidence required an accessible procedure, table or scheme in the cited work, including its supporting information. We checked 76 local references across 32 records and 69 public citations. Of these, 25 local and 43 public checks qualified. Public support spanned 20 works after grouping duplicate disclosures. A related example or unverified claim may still be useful as a lead.
- Exact means the reported transformation with the requested input pair. [CDI and TCDI examples](https://patents.google.com/patent/CN117486792A/en) isolated the hydroxyethyl amide hydrochloride. We retained those as exact bond constructions. Excluding salt isolates and the C2 toluene assignment with mass-only characterization reduces first-choice support to 9/12 for C and 10/12 for D. Exact first choices fall to 8/12 and 6/12, respectively.
- Two model reviewers independently scored 155 shuffled, deduplicated recipe cards with sources, rationale, arm and rank hidden. A score of 2 means a defensible first screen, 1 means a major unresolved risk and 0 means implausible. Three lower-rank cards had an insufficient-detail rating. Of 152 jointly numeric cards, 141 agreed and 11 differed by one point. All first choices were scored. A separate review found all 48 answers acknowledged both a target-specific risk and limits of evidence. Acknowledgment alone says little about calibration.
- The CLI requested `gpt-6.3-astra` at medium effort in fresh sessions with a 150-second working target, 245-second watchdog and approximate 1,000-word answer limit. Two timeouts added 491 seconds of session time. Both succeeded on one retry. Counting only first attempts gives 10/12 for C and 11/12 for D. See [run notes and costs](../results/ai_native/phase2_20261221/RUN.md) for access checks and token usage.
- The panel is small and deliberately varied. Two questions share reactants and the two repeats share a target. Live web coverage is open-ended, elapsed time and token use differed and the reviewers were AI models. This is a development study of evidence and proposed transfer. Experimental effectiveness and independent human review remain open.
