# How much scope can the reaction core establish?

29 December 2026 · Development study · [Open the offline evidence viewer](../results/ai_native/scope_study_20261229/index.html) · [Methods and rerun](README.md) · [Original plan](PLAN.md)

**Keep the reaction core as the structural index. Attach the measurements that distinguish one substrate environment from another.** A compact rule can propose a bond change. Its evidence should show which side varied, which partner and recipe stayed fixed, what actually happened, and whether that result transferred to another context. These data support warnings and evidence retrieval. They do not justify a universal rejection rule.

## 1. How much scope evidence is available?

The local catalog contains 2,054,437 observations. I required a reference series, a fully resolved recorded recipe, verified chemistry and a trusted core. This left 177,416 records. Of these, 125,190 shared a reference, series and full recipe with a different reaction string. The USPTO subset had no records passing this entire intersection. The catalog HiTEA subset had no reference series. Neither finding measures the intrinsic quality of those sources.

The existing core gave 94,345 usable single joins. Most had a separate core quality review flag. An independent RDKit edit replay reconstructed exactly one matching product for **85,969**. Replays outside the supported chemistry (5,424), unresolved (2,472) or ambiguous (480) were excluded. Replay verifies the encoded graph change. It cannot certify the source, experimental success, or a mechanism.

| After replay | Literature | Original route steps |
|---|---:|---:|
| Observations in matched series | 72,380 | 8,193 |
| Distinct reference IDs | 9,493 | 1,876 |
| Distinct reference series IDs | 11,879 | 2,163 |
| Fixed-partner series with at least two substrates | 21,989 | 2,851 |
| With at least three measured substrates | 11,071 | 0 |
| Paired comparisons with measured yields | 261,233 | 0 |
| With a single recognized small graph change and measured yields | 14,876 | 0 |

One paper can supply multiple series and one observation can support several comparisons. Pair counts are correlated. Only **one** of the 11,071 literature series had time and temperature on all its measured members. No numeric yield was zero in the eligible literature subset. These are candidates for substrate-scope review. The true count of experiments under identical protocols cannot be established from the metadata.

## 2. Can we recover the intended comparisons?

Yes. The catalog search recovered **five** fixed-partner comparisons of ethyl bromide with benzyl bromide, across four reference IDs. The earlier smaller sample missed this overlap.

| Fixed partner | Ethyl bromide | Benzyl bromide |
|---|---:|---:|
| 7-Hydroxycoumarin | 88% | 87% |
| 7-Hydroxy-4-methylcoumarin | 85% | 84% |
| 7-Hydroxy-4-methoxycoumarin | 95% | 90% |
| Phthalimide | 75% | 97% |
| 2-Mercaptophenol, at sulfur | 85% | 83% |

The first two rows share a paper and listed recipe of potassium carbonate, tetrabutylammonium bromide, potassium iodide and acetone. The other rows have their own recipes. These examples support both electrophiles in these particular contexts. They cannot establish general transfer from benzylic to unactivated alkyl sites. This query compares whole substrate swaps, separately from the one-atom subset.

## 3. Which environmental features mattered?

The curated C–N file had 25,256 rows. After excluding 2,422 with unidentified additive identity, 1,054 incomplete recipes and 244 unresolved targets, 21,536 remained. There were 9,585 recorded zeros and 3,673 positive yields below 10%. Repeats collapsed to 21,335 cells, eight with a spread of ≥20 points, which were excluded from outcome comparisons. Zero means the numeric value in the local file. The file cannot reliably distinguish assay limits, analytical failure, competing products or absent conversion.

For each fixed Merck partner I learned how often yield reached 20% with and without each binary graph feature. I ranked the features by absolute median difference on half the scaffolds, then measured them on the other half. This exploratory screen requires ten examples per group per partner and at least two partners. The two strongest aryl features in discovery, a five-membered ring and an adjacent aromatic N, lacked enough validation examples. **A large effect with no independent coverage stays unresolved.**

The next feature was a carbon directly next to the reacting aryl site with at least three heavy-atom neighbours. It includes substituted positions and fused ring junctions. Its median difference was −27.9 percentage points in discovery and −40.1 in validation, with the same direction for all eight amines. Validation hit counts were **85/600 with the feature and 406/764 without it**. The 85 hits are counterexamples to a hard exclusion.

For a comparable cross-source check, I restricted the aryl side to bromides, compared at fixed amine and recipe and gave each distinct swap equal weight. The difference was −39.3 points on Merck validation (7,125 swaps), −14.1 on Roche (79) and −0.5 on JNJ (117). Dreher 2016 had one swap. The external screens use different substrates and protocols. This is a local association, with possible confounding by the rest of the molecule. No single feature was established as chemically necessary.

## 4. Do partner and recipe change the scope?

Two single-atom comparisons illustrate why a template needs conditional evidence. The offline viewer includes every matched row for these examples.

* **Partner dependence** — Replace one aromatic CH with N in a brominated heteroarene, holding the listed cphos-pd-g4, LiOTMS and DMSO recipe fixed. With one amine, yield went from 43.56% to 16.305%. With another it went from 9.305% to 31.975%. See Merck CSV rows 22180–22181 and 21129–21130.
* **Recipe dependence** — For 3-chloropyridine versus 3-bromopyridine with p-toluidine, yield went from 49.1% to 13.6% under XPhos and P2Et, but from 43.9% to 94.9% under t-BuBrettPhos and MTBD. Both listed DMSO. See Dreher Doyle rows 22668–22669 and 22892–22893. Several components changed together. Across that screen Cl to Br improved 58 of 60 paired readings on five distinct aryl structures. The reversal survives even that strong average trend.

### Mask a combination and inspect its two partners separately

I hid each measured combination, including all its repeats. With the same source and listed recipe, I checked whether each partner reached the selected cutoff with other molecules. Each table entry is the number of hidden outcomes reaching 20% divided by the number selected.

| Screen | Other tests on both axes | Each succeeded ≥1 time | Each succeeded ≥3 times | Each succeeded in >half its tests |
|---|---:|---:|---:|---:|
| Merck | 1,467/4,087 | 1,371/2,223 | 946/1,196 | 104/108 |
| JNJ | 1,829/3,414 | 1,740/1,981 | 1,723/1,959 | 1,664/1,698 |
| Roche | 524/1,068 | 251/350 | 2/2 | 143/174 |

In Merck, 334 of the 2,223 combinations with separate positive evidence were recorded as zero, and 518 more were positive but below 20%. Requiring three prior successes per side raised the hit rate from 61.7% to 79.1% while losing 425 successful combinations. A majority requirement reached 96.3% but retained only 104 of 1,467 hits. Use this evidence to prioritize review. Missing combinations remain unknown. The viewer also tests 10% and 30% cutoffs. This is interpolation among known partners.

## 5. Does scope learning improve difficult predictions?

The Merck benchmark withheld each variable molecule, then each scaffold, across every fixed partner in the corresponding panel. The two directions were trained separately. Values below are mean absolute yield errors in percentage points, lower is better.

| Withheld | Partner median | Nearest | Five nearest | Learned fingerprints | Shared graph effects | Partner-specific graph effects |
|---|---:|---:|---:|---:|---:|---:|
| Aryl molecule | 18.32 | 19.51 | 17.90 | **14.53** | 15.62 | 15.54 |
| Aryl scaffold | 18.20 | 20.10 | 17.80 | **14.71** | 15.39 | 15.54 |
| Amine molecule | 15.86 | 18.40 | 15.80 | 15.61 | 15.23 | **14.88** |
| Amine scaffold | 15.97 | 19.12 | 16.16 | 15.82 | 15.31 | **14.99** |

On unseen amine scaffolds the partner-specific model improved over shared effects by 0.32 points (paired scaffold bootstrap interval 0.11 to 0.51). On aryl scaffolds it was 0.15 points worse (improvement interval −0.32 to 0.14). Measured reversals exist, yet modeling all partner interactions gives only a small average benefit here.

**Cross-source stress test.** Both molecules were absent from the Merck training screen. A separately fitted shared-environment model ranked 52.8% of 565 aryl swaps and 57.9% of 475 amine swaps correctly. Five-neighbour transfer reached 58.3% and 50.8%. This test uses observed differences ≥20 points and one vote per swap. Restricting to immediate environments with ≥5 training structures improved aryl accuracy to 68.2% on 238 swaps. Only 21 amine swaps qualified, at 42.9%. No robust general gate emerged.

**Cross-paper stress test.** For 5,967 comparisons in 1,964 references, the same small structural change was available from a different reference and different partner, with the same edit pattern and partner atom type. Transferring its median yield shift gave 6.60 points mean error versus 5.50 for assuming no change. Even requiring a matching recipe gave 6.70 versus 4.96 on 842 comparisons. Of 219 actual large shifts, only ten were flagged with the correct direction and magnitude class. These published positive examples provide poor negative supervision.

## Decision

Use the graph to retrieve a compact set of exact, traceable contrasts. Show the closest comparison and a counterexample where available. Annotate unresolved coverage, condition changes, recorded zeros and replicate disagreement separately. Keep the executable template library and production ranking unchanged. The next decisive validation would use independent, condition-complete screens containing deliberate boundary examples, measured failures and competing outcomes for several bond changes. This study did not evaluate a live agent, web retrieval, route quality or laboratory success.
