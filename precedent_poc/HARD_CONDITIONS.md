# How many distinct conditions have close literature support?

21 December 2026 · [Illustrated review](../results/ai_native/hard_conditions_20261221/review.html) · [Decision table](../results/ai_native/hard_conditions_20261221/decisions.csv) · [Pilot interface](README.md)

**Only one of six targets had five distinct systems supported by local,
single-stage primary records.** Even there, no local example tested the
free primary amide on the incoming aniline. For a demanding target, ask
for *up to* five systems and give the agent room to return a shorter list.

The 100,000-observation literature snapshot (`11c796d8c6f3`) contained
no indexed exact product for any of the six hypothetical questions. Each
agent searched independently using the Python pilot, without the evaluation
queries or a prescribed search path. The shortlists are transfer hypotheses.
The study measured the evidence available for each proposal. It cannot
determine experimental success or failure.

## Results

| Target | Proposals | Local primary | Local and step supported | Distinct | With original supporting citations | After second search |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A · Pyrimidine C4 amination | 4 | 3 | 3 | 1 | 1 | 1 |
| B · Same inputs, C2 amination | 3 | 0 | 0 | 0 | 0 | 1 |
| C · Aniline versus primary amide | 5 | 5 | 5 | 5 | 5 | 5 |
| D · Bromochloropyridine Suzuki coupling | 5 | 2 | 2 | 2 | 3 | 3 |
| E · Nicotinic acid and tyramine | 5 | 2 | 0 | 0 | 1 | 1 |
| F · 2,6-Difluorobenzoic acid and sulfanilamide | 3 | 0 | 0 | 0 | 1 | 2 |
| **Total across targets** | **25** | **12** | **10** | **8** | **11** | **13** |

Each local primary citation must match both precursor motifs and the new
product bond at the same resolved intercomponent edit. An example can
pass this test while lacking an important nearby feature. All 25 primary
references and claimed raw ingredient identifiers were present in the
sample. Nineteen had one declared stage. For the other six we could not
establish which step used the claimed conditions from the source row.

Two AI reviewers saw the 25 candidates in different random orders,
without ranks, agent explanations or graph scores. They agreed with the
graph check on all 25 local judgments and with each other on step support.
All primary records used inferred atom correspondence.

Group counts are per target. The key distinction is the principal catalyst
and ligand or activation chemistry. For the same pyrimidine substitution,
carbonate, triethylamine and DIPEA variants counted together. Both
triphenylphosphine palladium precursors counted in the same ligand group.
A separate count keeps chemically useful variants available for review.

The last two columns measure the **evidence retained for a system**.
A supplementary record can support the catalyst class even if its base,
solvent or substrates differ. A single record must itself establish both
the local match and the step. We excluded one HATU citation that allowed
alternative coupling reagents. Never combine conditions from multiple
sources into a supposedly reported recipe.

A second agent searched B, D, E and F because fewer than half their primary
citations qualified. Of eight new citations four passed the local and
single-stage checks. Two additional groups gained support, one each in B
and F. These are additions to the review pool. The original ranks stay
unchanged. This follow-up was exploratory, with no randomized comparison.

## What the counts conceal

- **A and B.** The same inputs, 2,4-dichloropyrimidine and
  4-hydroxypiperidine, give opposite retrieval problems. Four single-stage
  records from two publications matched a local C4 edit, retained the other
  chloride and kept a free ring alcohol. They used substituted or fused
  pyrimidines. There were zero comparable C2 records. One new C2 analogue
  retained an alcohol, but C4 already carried an anilino group. The result
  does not establish C2 selectivity on the parent dichloride.
- **C.** Five systems formed diarylamines, but none demonstrated the full
  competition between the aniline and primary amide. A separate Pd/BINAP
  example supports the exact amine with a different electrophile and base.
- **D.** Of 349 single-stage local records, 150 listed `14221-01-3`
  (Pd(PPh₃)₄). Only three of the 349 met the target chlorine-position
  constraint. One of those three listed that identifier. This is a literal
  identifier count. Synonyms and repeated publications can affect frequency.
- **E.** One EDC/HOBt record supports tyramine and another supports
  nicotinic acid with the same listed ingredients. An apparent closer
  match used a pyridone. Requiring a neutral, unprotonated pyridine-type
  nitrogen removed it. No primary qualification changed.
- **F.** There were 987 local benzoic-acid/aniline matches. None had
  both ortho fluorines on the acid, and none had the required para primary
  sulfonamide on the incoming aniline. A new T3P comparison changes both
  halogen identity and sulfonamide substitution.

## Two checks against the papers

These checks followed the offline assessment and did not change its scores.

In `r8009.ffd7e48aaa`, the 90% belongs to the **C4** product of
2-methylpiperidine, although both isomers share a reaction row.
[Shet et al., supporting information](https://doi.org/10.1021/acs.joc.3c01003.s001),
pages S3 and S5, identify the procedure and product 3a. The 5% for C2
comes from the product-specific database field and remains independently
unverified.

In `r45952.cd7123737c` the catalyst is recorded as `1071965-73-5`.
[Timsina et al., supporting information](https://doi.org/10.1021/acscatal.3c01582.s001),
pages 10, 17 and 27, identify Cat-1b and show 2k at 94% with the chloride
retained. The [supplier entry](https://www.tcichemicals.com/AT/en/p/B7081)
identifies the same preformed palladium complex. The reported donor is
difluorophenylboronic acid. Transfer to the target nitrile remains untested.

## Search correction

RDKit's extra match callback also runs inside recursive SMARTS. Those
subqueries have their own atom order. Applying outer site indices there
could remove valid hits, accept compounds excluded by a negated pattern,
or raise an index error. Recursive searches now constrain only the outer
query atoms, using a copy of the compiled SMARTS. The public interface
and sample are unchanged.

Five of 24 new queries missed records before the fix. For example, a ring
alcohol query returned zero of four C4 records and a pyridine carboxylic
acid query returned zero of 510 broader matches. The corrected queries
matched all record IDs and oriented endpoints from independent RDKit
embedding enumeration on stored graph edits. The 24 older searches
also reproduced their archived IDs. The six agents' original scripts
replayed with identical results before and after the change. The fix
improved affected queries. Its effect on future agent choices is unmeasured.

## What to evaluate next

The increase from eight to thirteen counts distinct systems with evidence
available for review. It leaves two questions open. How many qualifying
systems could the agents have found in this snapshot? How often would
they choose those systems for the final shortlist?

The [Phase 1 follow-up](PHASE1.md) uses six new questions and a fixed
local reference set to separate coverage gaps from retrieval and selection
errors. A [later comparison](../docs/AI-native/AA_AI_Native_Scientific_Software_Design_Principles_Expanded.md#then-compare-access-to-evidence) would give fresh agents
access to model knowledge alone, then local records, then web search and
papers. The two paper checks above were made after scoring and provide
no comparison between those three settings.

## Can we recover unresolved graphs?

The [local audit](../results/ai_native/graph_resolution_20261221/REPORT.md)
found 26,617 distinct reaction strings among 29,435 unresolved observations.
For 304 strings that hit the component matching limit, we retried with
64 candidates per component instead of 32. The existing graph checks
resolved 181 strings covering 184 observations. All carried review warnings.
Only two matched a local query, both for D with two declared stages.

Separately, 817 multi-product observations had a reference, one declared
stage and a positive yield linked to a product for which we could identify
a new bond between reactants. These are review leads. The original graphs
remain unresolved. None of the derived matches met the extra requirements
on both partners for any of the six targets. Neither test changed the index
or the scores above.

## Reproduction and limits

The [local investigation](../results/ai_native/hard_conditions_20261221/PROTOCOL.md)
contains the panel, scripts, records, reviewer decisions and archived
workspace. These local corpus artifacts are excluded from Git. Run the
offline regressions without the corpus with
`python -m pytest -q precedent_poc/tests/test_recursive_sites.py`.

This is a development study. Unresolved graphs and incomplete stage data
leave coverage gaps. A missing match
cannot establish experimental failure. The AI reviewers do not satisfy
independent chemist review or untouched evaluation release gates.
