# Phase 3 · Does merging two searches improve the shortlist?

21 December 2026 · [Compare the ranked lists](../results/ai_native/phase3_20261221/review.html) · [Results by target](../results/ai_native/phase3_20261221/summary.csv) · [Citation review](../results/ai_native/phase3_20261221/links.csv) · [Frozen protocol](../results/ai_native/phase3_20261221/PROTOCOL.md)

**Preserve discoveries, and use a second search selectively.** A separate web search plus a combined search produced 20 supported choices across six targets. Two combined searches produced 19. The one extra choice came from the chloronicotinamide target. In every one of the 18 comparisons, the merged list matched the number of supported systems in the better input list. Which input was better only became clear after verification.

## Results

A local search could use the frozen literature sample. A web search could inspect public sources. A combined search could use both. Each pair went to a fresh ranking session that selected up to five systems from the supplied cards. No new searches or recipe edits were allowed during ranking.

| Two searches, then one ranking | Supported / listed | Exact transformations retained | First supported | First exact | Both blind readers scored first choice 2 | Median session time summed per target |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Local + web | 19/26 | 12 | 6/6 | 5/6 | 4/6 | 408 s |
| Web + combined | **20/27** | 12 | 6/6 | 5/6 | 4/6 | 451 s |
| Two combined | 19/26 | 9 | 6/6 | 4/6 | 5/6 | 455 s |

Each pair had the same allocated time. Actual usage varied. The median for a single web search was 198 seconds. Its six original lists already contained 19 supported choices, 12 exact transformations and five exact first choices. It supplied every first choice in both strategies that used it. The comparison reuses those same six web sessions. It cannot establish that the web will perform this well on new chemistry.

**The ranking step usually preserved what was available.** The three strategies had 24, 28 and 23 distinct supported target–system pairs before ranking. Applying the five-per-target cap reduced those ceilings to 19, 21 and 19. The final lists retained 58 of 59 possible supported positions. One supported HBTU analogue was lost on the dihydroxy amide. A broader search can therefore add real choices without increasing the number of supported final positions.

| Requested product | Local + web | Web + combined | Two combined |
| --- | ---: | ---: | ---: |
| 4-Morpholinobenzonitrile | 5 / 8 | 5 / 9 | 5 / 6 |
| N-(4-Chlorophenyl)-2-methylaniline | 5 / 7 | 5 / 8 | 5 / 8 |
| C2 amination of 2,4-dichloropyrimidine with 1-methylpiperazine | 1 / 1 | 1 / 1 | 1 / 1 |
| 2-Chloro-5-(4-methylphenyl)pyridine | 1 / 1 | 2 / 2 | 2 / 2 |
| N-Benzyl-6-chloronicotinamide | 4 / 4 | 4 / 4 | 3 / 3 |
| 2-Hydroxy-N-(4-hydroxyphenyl)benzamide | 3 / 3 | 3 / 4 | 3 / 3 |

Each cell gives supported systems retained / supported systems supplied across the two input lists. Only the first two targets filled five supported places. Counts group minor variations in solvent, base and catalyst precursor. A distinct catalyst, ligand or activation chemistry can earn a separate place.

## What the sources added

- **An exact precedent can change the first choice.** The independent web search found the hindered diarylamine in [Table 3, entry 4 of the cobalt study](https://mdpi-res.com/d_attachment/catalysts/catalysts-10-01315/article_deploy/catalysts-10-01315-v2.pdf#page=7), reported at 61%. Both merged lists that included it put the supported cobalt/BINAP system first. The two combined searches favored Pd/BINAP by analogy. Both blind readers rated the cobalt proposal a higher-risk screen. The paper’s general procedure also has inconsistent BINAP mass and molar loading. Keep the specific reaction, uncertainty and proposed recipe visible together.
- **An exact transformation can be a poor selectivity precedent.** For C2 amination, [Abdou, Scheme 3 and compounds 15/16](https://journals.sagepub.com/doi/pdf/10.3184/030823406780199686#page=3) reports 85% combined yield and a 5:1 ratio favoring C4. The requested C2 product was the minor component. All three lists ranked the same direct system first. A [C5-silylation strategy](https://pstorage-acs-6854636.s3.amazonaws.com/4955041/ol6b00799_si_001.pdf#page=16) remained a route alternative because installation from the specified parent was unverified.
- **A publication can resolve one question and raise another.** The [AC nickel paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7783731/) distinguishes 79% NMR yield from 58% isolated yield. Its nickel bromide complex uses dimethoxyethane. The local identifier [312696-09-6](https://www.tcichemicals.com/HK/en/p/N1049) corresponds to diglyme. Preserve that discrepancy and count the same underlying experiment once.
- **A useful citation may be filed under another system.** [Scheme 144](https://theses.univ-orleans.fr/public/2022ORLE1049_va.pdf#page=173) uses Pd(PPh₃)₄ with the bromide and a P(t-Bu)₃ catalyst with the iodide. Two rankers linked the second card to the first system because its text explicitly identified the separate bromide branch. Grouping by the card heading alone would have lost useful evidence. The two procedures cannot be interchanged.
- **Local records added specific alternatives.** The combined search supplied the supported Pd–dppf analogue for the Suzuki target. The web search supplied the [CDI example](https://patents.google.com/patent/US4555519A/en) that raised chloronicotinamide coverage from three to four. For the dihydroxy amide, the omitted local HBTU example preserves the acid-side phenol, but its aniline lacks the competing OH. It remains an analogy.

## Did retaining more citations help?

We reviewed 40 links to extra cards. Twenty repeated the underlying evidence, nine added context, six supplied complementary examples, four exposed or repeated a discrepancy and one added access to the underlying paper. These are links across overlapping lists. The count of qualifying systems stayed at 58 when scoring only the selected cards. Each selected card could already carry both a local and a public citation.

We also ran an [exploratory comparison](../results/ai_native/phase3_20261221/interleave.csv) on the same inputs. We alternated cards from the two searches in both orders and kept the first occurrence of each system up to five. Across the 18 lists, this retained 53 or 55 supported choices out of 79. The model selected 58. When we kept every citation attached to a selected system, the alternating lists reached **57 or 58**. Keeping the evidence together recovered most of the difference. This check relied on manual grouping and evaluated support for a system. It cannot determine whether two recipes are interchangeable or which one to try first.

The most useful change for the next trial is to **retain separate evidence for each reported experiment within a source**. Keep the source, locator and original conditions together. Let the agent distinguish additional support, complementary chemistry and conflicting details. Show a short summary by default and expand the record on demand. A second search is worth testing when the first leaves a concrete gap, such as a missing ligand identity, the wrong competing site or insufficient alternatives. Evaluate that choice prospectively against a single search with matched total time. The present study did not test a stopping rule.

## Study limits and checks

We ran 24 fresh searches and 18 fresh ranking sessions for six new products relative to [Phase 1](PHASE1.md) and [Phase 2](PHASE2.md). Six additional search attempts timed out, adding 1,475 seconds of session time. The table excludes those failed attempts. The original arms had identical allotted budgets, with different actual durations and token use. The three workflows share input runs. One target accounts for the lead in breadth.

The [independent structural audit](../results/ai_native/phase3_20261221/structural/README.md) agreed with all 24 index probes on the 100,000-observation sample `11c796d8c6f3`. It found 2,110 records with matching sites and 1,217 with a single declared stage. Only the morpholine target had exact records, five in total. Inferred correspondence and uncertain catalyst identities limit what counts as local support.

Reviewers checked 60 local references and 53 public citations against the site, partner classes, step and principal chemistry. The [run notes](../results/ai_native/phase3_20261221/RUN.md) describe the source checks, timing, sensitivity tests and blinded assessments. The reviewers were AI models. This study measures reported evidence and proposed transfer. Experimental effectiveness and independent human review remain open.
