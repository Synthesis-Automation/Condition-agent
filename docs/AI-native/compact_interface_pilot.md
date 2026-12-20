# A small Python interface for scientific investigations

20 December 2026 · Development pilot

The agent receives the question and decides how to explore the evidence.
Keep results in Python, print a few rows, and open a report by its displayed
ID. The [workspace overview](readme.md#start-with-one-question) has three
executable starting examples.

## What changed

| Need | Default | On demand |
|---|---|---|
| Discover a tool | `w.help()` lists conditions, precedents and materials | `w.help(name)` for a workspace method or operation, `help(obj.method)` for a returned object |
| Inspect an indexed search | `pool.preview()` shows common level and context once per page | `pool.preview(columns=["level", "context", "reaction_smiles"])` |
| Inspect a condition | `row.brief()` returns source IDs, ingredients with stage indices, source outcome, screen and flags | `row.brief(detailed=True)` returns the previous detailed dictionary |
| Work with structures | `row.lead.reaction_smiles` | `row.lead.graph` and its partner molecules, or the original report on `row.observation` |
| Compare reports | `page.preview()` shows local row and source labels for long corpus IDs | `page.get(id)` or explicit `observation_id` and `reference_id` columns |
| Cite a condition | Retain the review reference and original row ID | `q.evidence(review.artifact_ref, row_ids)` reloads the cited records |

Scripts reading `reaction_smiles`, `recipe_id`, `source_url`, full warning
codes, context lists, stages or operating gaps from the old `brief()`
dictionary should pass `detailed=True`. The table views are for people
and agents. Use typed objects or `row.fields()` for data processing.
Filtering can renumber a search. Short source labels apply within that
selection only. Never cite a short label across searches.

The audit checked named help for 39 workspace methods and 60 recorded
operations in Python and the console. It inventoried 19 CLI commands and
139 public method and property declarations in the workspace's top-level
modules, including the workspace methods. Discovery checks do not execute
the operations. Nested input schemas and advanced methods remain available
when requested. No new scientific operation, ranking rule or chemical
identity was added.

## Fixed outputs

Mean printed tokens on identical saved inputs, estimated with `o200k_base`.
The condition measurements cover four original 512-result reviews. The
library measurements cover four ten-row pages from two other lookups.

| View | Earlier | Compact |
|---|---:|---:|
| Three starting examples | 318 | 239 |
| Ten indexed leads | 284 | 229 |
| Ten reviewed conditions | 401 | 381 |
| First reviewed condition via `brief()` | 1,075 | 269 |
| Ten precedent matches or observations | 969 | 188 |
| Ten ingredient inventory entries | 286 | 286 |

The workspace instructions fell from 3,288 to 1,772 tokens. With the
same workspace, catalogue, question and environment, one application
prompt fell from 7,497 to 5,981 tokens. The standalone agent trials
below use a separate prompt and do not measure that saving.

## Fresh agents with the same short goal

> Recommend up to five chemically diverse, literature-supported condition
> systems for this reaction. Prioritize the reaction center and nearby
> functional groups. Explain important uncertainties. Give fewer when warranted.

Each session also received the reaction SMILES, local Python entry point,
offline boundary, citation format and 210-second deadline. There was no
prescribed search depth, grouping algorithm or order of operations. The
two sets of four runs used fresh sessions on the same development cases,
first the earlier interface, then the compact one. Model request, corpus
fingerprints, environment and chemistry definitions matched.

Each cell below counts distinct systems with a local citation. The number
in parentheses additionally requires fully resolved ingredients and a
no-known-conflict screen.

| Target | Earlier | Compact |
|---|---:|---:|
| N1 · piperidine C–N | 1 (0) | 2 (1) |
| A1 · aminopyridine amidation | 1 (1) | 3 (1) |
| A2 · hindered aniline amidation | 4 (1) | 5 (5) |
| S2 · bipyridine Suzuki | 4 (4) | 3 (3) |
| **Total** | **10 (6)** | **13 (10)** |

All 39 submitted row IDs linked to the saved review and original sources.
Each qualifying report matched the diagnostic motif at the edited atom,
the product motif and the other reacting handle. The stronger check for
both detailed local environments returned zero in both arms. Unreported
outcomes remained unknown. The broad count includes tentative identities.
The audit combined changes of solvent or base, EDC co-reagent variants
and solvates of the same catalyst. It kept different Pd precursors and
ligand systems separate. Judgments were made manually using the recorded
ingredients, independently of any proposed target yield.

| Pooled measure across four tasks | Earlier | Compact |
|---|---:|---:|
| Returned rows | 20 | 19 |
| Failed scientific calls | 2 | 0 |
| Input + output tokens including cached input | 1,159,321 | 862,111 |
| Uncached input + output tokens | 79,481 | 65,903 |
| Distinct local systems per 1,000 tokens including cache | 0.0086 | 0.0151 |
| Distinct local systems per 1,000 tokens excluding cache | 0.126 | 0.197 |

Token totals come from runtime counters. Cached inputs include repeated
context. Neither measure is a billing estimate. The two failed calls
requested more than 512 candidates. S2 used 500 candidates before and
512 after. The other submitted reviews used 512. The agents chose their own
searches, so the task-level changes cannot be attributed solely to the
interface. A single run per version on four reused cases cannot establish
reliability. The S2 result decreased and the average elapsed time did not
improve. A resolved source is still insufficient to validate transfer.

## Did the search contain better matches?

After scoring the answers, I applied the same checks to every row in
the eight saved reviews. The table counts eligible individual reports
that matched the broad local criteria. Several reports can describe the
same condition system.

| Target | Earlier review | Compact review |
|---|---:|---:|
| N1 | 96 / 512 | 96 / 512 |
| A1 | 27 / 512 | 27 / 512 |
| A2 | 332 / 512 | 332 / 512 |
| S2 | 268 / 500 | 274 / 512 |

No candidate in these reviews matched all seven structural patterns.
This limits what either agent could cite for both detailed environments.
The reviews overlap and the searches were capped, so full-corpus coverage
remains unknown.

All four earlier S2 matches were still available. The earlier agent cited
two Pd(dppf)Cl₂ reports. The later agent kept the example that retained
the methyl ester but coupled a pyridyl partner, missing the specified
phenyl product motif. The example that matched this motif was still
available as row 68 in the later review. The one-system drop therefore
reflects which example the agent cited and what the evaluation rewarded.
It gives no evidence that the search lost that catalyst system.

Local scripts, manifests, per-case results, source IDs and verification are
under `results/ai_native/small_interface_20261220/`. The case data
remain local. No independent review, release evaluation or laboratory
testing is implied.
