# Reviewing conditions from a saved precedent search

Use this workflow when you want to understand which experimental reports
support a proposed condition set. A graph match, an observed outcome and a
compatibility check answer different questions. Keep each one attached to the
same source observation.

For the shortest path, use `w.help("conditions")`. After checking the
local environment, [export a few source reports](#export-evidence-by-review-row-id).
The grouping and DataFrame examples are optional.

## Run one bounded search

[Create a fresh scientific investigation](readme.md#start-an-investigation)
using the processed dataset manifest. A search needs the condition and shared
core indexes. Source review also needs the evidence catalog from that release.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

w = ScientificWorkspace("results/ai_native/my_investigation")
rx = "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
q = w.conditions(rx)
pool = q.search(candidate_limit=128)
print(pool.artifact_ref)
print(pool.preview(limit=3))
print(pool.query_graph_origin, pool.query_graph.status)
for partner in pool.query_graph.partners:
    print(partner.smiles, partner.atom_indices, partner.anchor)
```

Record `pool.artifact_ref`. In another script, `q.resume(search_ref)` restores
the original search for the same submitted reaction, before any local
filtering. It uses the saved hits and does not search the indexes again.
To reproduce a filter, save the predicate or script with the investigation.
When exact mapping was recovered, `pool.mapping_recovery` describes its
source. Use positions from `pool.query_graph` in that case. Its reactants can
be in a different order from the original `q.graph`.

## Test a motif at the reacting site

The proposed C–N coupling uses 2-aminopyridine. A ring nitrogen on the other
partner cannot establish that the reacting amine has the relevant environment.

```python
amine, = (p for p in pool.query_graph.partners if p.smiles == "Nc1ccccn1")
motif = "[NH2;X3;+0]-c1cccc[n;+0]1"
split = pool.at_site(amine, motif, atom=0)
print(len(split.matched), len(split.absent), len(split.unresolved))
```

`atom` is the zero-based **SMARTS atom index** that must coincide with an
edited atom on the corresponding source reactant. The three subsets preserve
the original order and search receipt. An ambiguous partner or unavailable
correspondence remains unresolved. A match does not establish that a group
survived the reaction. Inspect the product and remaining context requirements
for that question. Use `pool.where(*features)` and custom RDKit filters for
additional constraints.

## Check the intact recipes together

```python
batch = q.review(pool)
review = batch.for_leads(split.matched)
print(review.artifact_ref)
print(review.preview())

if review.rows:
    first = next(iter(review))
    print(first.brief())
    print(first.lead.reaction_smiles)
```

The short dictionary keeps the original observation and reference IDs, ingredient
and stage pairs, outcome, screen and caution flags. Use `row.brief(detailed=True)`
for the previous full dictionary, including `reaction_smiles`, `recipe_id`,
`source_url`, context lists, stages, operating gaps and warning codes. For
programmatic filters use `row.fields()`. The original citation, measurements
and procedure stay available on `row.observation` when a report is attached.

With a full batch, `batch.for_leads(split.matched)` reuses the recorded
reviews in the selected pool order. It requires the same search and rejects
any lead outside the current review. Use the same approach on `split.absent`
or `split.unresolved` when inspecting counterevidence. To review only a
specific subset in the first place, pass it directly to `q.review(...)`.

Pass a whole pool, a filtered pool, one lead or an ordered list of distinct
leads from one search. The CLI operation `review_condition_leads` takes
`source_ref` and optional zero-based `positions` in the saved hit list.
Omitting positions reviews the entire recorded pool. An empty list selects
zero hits. The review does not change recommendation scores or the search
limit. `q.resume_review(review_ref)` restores the selection and source checks.

- **Source attribution** checks observation, reaction and reference IDs,
  directed input and product structures, recipe identity and target outcome.
  Missing, blocked and contradictory links retain a reason. No recipe check is
  assigned where the link cannot support it. Use the complete saved receipt
  for a conflict. The mismatched report is withheld from the Python row.
- **Outcome** belongs to the source substrate. Inspect the assay basis, zero
  and trace outcomes, low-yield exclusions and alternative products. An
  unreported yield stays unknown. Repeated observations or shared references
  can describe the same experiment.
- **Compatibility** applies existing deterministic rules to the complete
  indexed recipe against the submitted target. Read `status`, `hard_conflicts`,
  `unresolved_requirements` and `coverage`. A `no_known_conflict` screen can
  have `not_covered` capability status. A linked report can be adverse. The
  screen does not validate multi-stage order or predict selectivity.
- **Operating conditions** stay attached to their own observation. Check
  `row.observation.report.stages`, `unassigned_conditions`, missing quantities
  and procedures. Keep separately reported ions distinct. Use
  [`w.materials().check_recipe(row.observation)`](materials.md) for a separate
  sourcing check when needed.

## Explore a large review locally

Keep the full result in Python even when a search has 512 candidates. By
default `preview()` shows ten rows in the selected order. A screen marked
`unknown`, `not_checked` or `CONFLICT` needs inspection. A dash in the flags
column means there are no additional row flags beyond the shared header.
Page notes apply only to the displayed rows. Counts of blocks or conflicts
cover the selection. A common search level or context appears once above
the default lead table. Ask for `columns=["level", "context"]` to see both
on every row.
`+2 raw` means two CAS or SMILES occurrences need expansion. Use
`review.get(id).fields()["raw_identifiers"]` for the full list. An ellipsis
marks clipped text. Never copy a clipped structure or name into a new query.

The one-based IDs select rows within this review, including after filtering,
grouping and reopening the same review. `offset` is zero-based in the current
selection. `S1` and similar labels group matching references within this
review. Use the full reference and observation IDs for citations. A new review
or a filtered search pool has its own numbering. Keep the parent artifact
reference when saving a selection.

```python
print(review.counts(lambda row: row.screen))
print(review.preview(columns=["source", "ingredients", "measurement_bases"], limit=5))
blocked = review.filter(lambda row: row.source_transfer_blocked)
print(blocked.summary()["link_counts"])
```

### Export evidence by review row ID

Have the agent select original review row IDs and explain the chemical
match, differences and decision. A separate read can attach literal source
fields without asking the agent to reproduce names or long identifiers.

```python
# Illustrate the API with two visible rows. Choose the actual shortlist on evidence.
ids = [r.row_id for r in review.rows[:2]]
if ids:
    shortlist = review.select(ids)
    print(shortlist.preview())
    packet = q.evidence(review.artifact_ref, ids)
    first = packet["records"][0]
    print(first["observation_id"], first["reference_id"], first["citation"])
```

```powershell
python -m chem_coworker.scientific_workspace condition-evidence $workspace $reviewRef 11 2
```

`review.select(ids)` restricts selection to the current view. The export
reopens the original review from its reference and accepts 1–10 distinct
original IDs in the requested order. Save the review reference and selected
IDs together. Reopening a filtered selection requires its IDs or predicate.
No new search or compatibility assessment occurs.

The `condition_evidence.v1` packet is for programmatic attachment. Keep the
full packet local when reasoning over a short preview. It preserves reported
ingredient order, raw identifiers, stage membership, quantities, citation,
source outcome, match gaps and the separate target screen. Missing or
contradictory attribution withholds the report. An attached source may
still be blocked for transfer or conflict with the target. A citation in
the corpus does not establish that the agent read the original paper.

## Optional tools for larger selections

### Compare groups of reports

Start with `review.groups(key)` when the same system keeps appearing.
The grouping key is your hypothesis. This example uses only resolved
catalysts and ligands for a C–N investigation.

```python
# Look beyond a frequently reported recipe without discarding the original review.
def catalyst_and_ligand(row):
    fields = row.fields()
    if (row.link_status != "linked" or fields["condition_status"] != "resolved_complete"
            or fields["other_components"] or not fields["catalysts"]):
        return None
    return fields["catalysts"], fields["ligands"]

systems = review.groups(catalyst_and_ligand)
print(systems.preview(grouped_only=True, limit=5))
if systems.ungrouped_count:
    print(systems.ungrouped().preview(limit=3))
```

Check unassigned materials, solvent, base, outcomes and stages in the full
reports. `systems.get(group_id)` opens the whole group with original review
IDs. Each `None` key leaves that row separate. For dictionary access or
first-row sampling see the [interface audit](workspace_discovery.md#when-method-names-overlap).

### Inspect literal ingredients and tentative groups

For a request for alternatives, first narrow the review to the reacting
site, the nearby functional groups and the other partner's handle. Start
with the best supported report. Look for a different catalyst, ligand or
activation method among comparably relevant reports. A change of solvent
alone may add little. Explain what makes each alternative worth comparing.

If the relevant reports fit on one page, compare them directly. Open the
inventory when one method dominates the page or an ingredient is hard to
identify. After widening a search, check for new terms before reusing a
label scheme. Always rebuild the term ID mapping for the new selection.

An ingredient inventory keeps source spellings, registry labels and raw
identifiers distinct. Its key is the exact combination of displayed name,
name basis, identifier type and raw identifier. Two occurrences can have
the same name and different IDs. Inspect each term before assigning labels.

```python
terms = review.ingredients()
print(terms.preview(named_only=True, limit=20))
print(terms.preview(raw_only=True, limit=3))
if terms:
    term = terms.get(1)
    print(term.members.preview(limit=2))
    occurrence = term.occurrences[0]
    print(occurrence.row_id, occurrence.component_index, occurrence.component)
```

`named_only` shows source or registry display names. `raw_only` shows terms
with just a raw identifier. Omit both to see the combined inventory. Each
filter keeps the same term IDs and reports how many terms are hidden and
how many review rows lack a matching term. A report can appear in both views.

`rows` counts reports containing a term. `occurrences` counts every appearance,
including repetitions and multiple stages. The component index is zero-based
in the original report. `refs` counts distinct nonempty recorded reference
IDs. Multiple reports may come from one paper, and separate references do
not establish independent experiments. The inventory includes only attached components.
Keep rows without a report visible through the original review.

```python
# Literal markers for this particular C–N exploration.
labels = {t.term_id: t.name for t in terms if t.name in {"Xantphos", "XPhos", "BINAP(+/-)"}}
if labels:
    groups = terms.groups(labels)
    print(groups.preview(grouped_only=True, columns=[
        "key", "n", "measured_ids", "unreported_ids", "adverse_ids",
    ]))
    selected = next(group for group in groups if group.key is not None)
    print(selected.fields()["measured_ids"])
    print(groups.get(selected.group_id).preview(limit=3))
    print(groups.ungrouped().preview(limit=3))

# Alternatively use any exact function of a reviewed row.
sources = review.groups(lambda row: row.lead.reference_id or None)
print(sources.preview(limit=5))
```

The label map belongs to this inventory. Equal labels make a tentative
grouping for inspection only. A row containing two labels stays in a
distinct combination group. Inspect the remaining ingredients before
treating any two recipes as equivalent. Repeated terms do not multiply a
row's contribution. `grouped_only=True` hides the individually retained
unmatched rows and discloses their count. Check `groups.ungrouped()` for
unrecognised abbreviations, raw identifiers and contrary evidence. If no
labels are useful, inspect the original subset directly.

The preview displays up to three IDs in each ID column and indicates any
additional count. `selected.fields()` returns the complete tuples.
`measured_ids` includes measured zero yields and can include reports blocked
for transfer. `unreported_ids` identifies attached outcomes marked unreported.
`adverse_ids` follows the index's low or trace yield exclusions and can
overlap the measured set. Never infer failure from a missing yield. Inspect
the whole report, stages, unresolved roles and compatibility before drawing
a conclusion. If no second approach is supported, say what is missing.

Group and term IDs start at one in each local view.
Only the **review row ID** identifies a record for export.

### Use a custom table

Use `review.to_dataframe()` if pandas is available. The table keeps repeated
reported identifiers, reference IDs, reaction SMILES, registry substance IDs,
roles and confidence, recipe buckets and screening status. For a narrower
table, pass column names. Keep the DataFrame local.

```python
frame = review.to_dataframe(["source", "ingredients", "raw_identifiers",
                             "substance_ids", "roles", "other_components"])
print(frame.shape)
```

Reported components follow source order. The registry groups resolved
components by role and can merge duplicates. Never zip the two lists by
position. Inspect `row.observation.report.components` for original identifiers,
stages and amounts, and `row.observation.recipe` for assignments and provenance.
Use `review.summary()` for selection counts and parent search limits.

## Previous development checks

### Evidence export

In two six-case development runs, all 35 selected review IDs expanded to
the recorded sources, including the original ingredient order and amounts.
The median agent answer fell from 1,379 tokens in the previous compact
pilot to 327 and 347 tokens. The full evidence packets were assembled
locally after selection. Sending every packet back to the model could
erase that saving.

On the same six questions, five prior runs selected a measured, resolved
and screened local analogue when scored by observation ID. The first run
with row IDs did so on four questions. A follow-up using the adviser's
guidance on split evidence did so on five. All three groups selected a
local analogue on every question. None demonstrated the full local
requirements of both partners. See the separate development results in
`results/ai_native/review_tools_20261220/REPORT.md`.

### What to filter before grouping

On six saved reviews of 512 observations, the original first ten rows per
target included only 14 of the 173 local matches. Across those targets, 100
target–reference pairs contained a local match. Keeping just the first row
from each reference before checking the reaction center missed 11 of those
pairs. Filter by the reacting partner and local environment first. Keep
the other members of each group available for checking contradictory evidence.

The conservative catalyst and ligand key above, with an analogous condensation
agent key for amidation, applied to only 488 of 3,072 rows. Of those, 21
were local matches. Treat a missing group key as a reason to inspect the
original components. It says little about relevance.

For example, the three saved automatic recommendations for a 3-pyridyl
Suzuki coupling all used Pd(PPh3)4. A separate local review found 34
matches for the diagnostic donor and the other reacting handle. Fifteen
had enough registry information for this grouping rule. Six used the
Pd(PPh3)4 label and six used the dppf-PdCl2 label. Keep the 19 ungrouped
reports available for inspection. None of the 34 covered all the local
requirements of both partners.

The literal ingredient inventory found seven labels of each kind across
all 34 reports. The extra examples illustrate why an unresolved component
elsewhere in a recipe should not hide a useful catalyst lead. Recheck
each original report before interpreting its complete formulation.

### What changed when agents used the inventory

Twelve fresh runs compared the same alternatives request with and without
extra instructions on the same six development questions. The instructions
increased inventory use from 0/6 to 6/6. Both arms cited a local analogue
in 6/6 and a measured, resolved and screened one in 5/6. Neither matched
the full environment on both partners. Of four questions with at least two
distinct ingredient markers, the control found two or more on two questions
and the advised arm on three. The difference disappeared when raw identifiers
were excluded. Median command output grew from about 7,864 to 12,012 tokens.

The 128-candidate labels left 60 of 173 local matches ungrouped when
reapplied at 512, including 19 of 81 that passed the stricter source check.
Use groups to explore a crowded selection and reopen the unmatched rows.
For C–N couplings, say whether the alternative preserves the challenging
amine, the electrophile environment or both. An analogue that changes the
amine can still help assess a competing leaving group.

See `results/ai_native/diversity_20261220/REPORT.md` for the local study,
including the definition of distinct markers and the limits of this pilot.

### Output measurements

In the earlier audit of the first ten observations in each saved review,
the median printed size was 426 tokens with `preview()` and 8,133 with ten
detailed records, now available via `brief(detailed=True)`. Both sizes use
`o200k_base` estimates. The full audit
checked all row handles, reported ingredient occurrences and raw identifiers.

Six new agent sessions tested the initial compact interface on the earlier
128-candidate questions described below. The median printed command output
fell from 9,921 to about 7,430 tokens. Two sessions printed more, and one
Suzuki case accounted for most of the overall reduction. All six sessions
again cited a local match. Four met the strict measured-lead check, compared
with three in the prior runs. No submission demonstrated both partners'
full local contexts. These repeated development cases cannot establish
improved chemical accuracy. The final display adds more explicit assay and
coverage cautions. The local study is recorded in
`results/ai_native/compact_trials_20261220/REPORT.md`.

## Compare evidence when no single report answers the question

The closest substrate can have an unknown yield. Keep it alongside a measured
comparison that shares the diagnostic group at the edited atom and the other
reacting handle. Inspect low, zero and trace outcomes separately. For example,
an aminopyridine coupling with an ortho nitrile and an aminopyridine coupling
with a measured yield on a simpler electrophile support different claims.
Neither establishes selectivity in the presence of a competing chloride.
Keep the observation ID and reference ID from `row.brief()` with the readable
citation. Name the missing features of each analogue before proposing transfer.

For an actual proposal, call `assess_proposed_recipe` with its components,
known operating fields and the review evidence. Compare the resolved substance
IDs, role assignments and stages with the source. The same substances can
produce a different recipe ID if an unassigned role is interpreted or an
empty stage is omitted. Preserve both records and label proposed roles.

If the best analogue omits a critical feature, inspect the unresolved set,
change one explicit constraint or run a wider search up to 512 candidates.
Each new search gets its own receipt. Keep the failed or inconclusive result
visible. If the evidence still falls short, explain the missing experiment.
Use `recommend_conditions` for the canonical ranked suggestions and compare
their supporting reports separately.

## What changed in the six-target pilot

On 20 December 2026, paired local agent runs tested two C–N couplings, two
amidations and two Suzuki couplings. Each run had 180 seconds, one search of
128 candidates, a specified local chemistry question and up to three cited
observations. The ordered search results were identical across versions for
each target. Timeouts counted as misses.

| Measure | Original | With search recovery, site matching and batch review |
|---|---:|---:|
| Completed in time | 4/6 | 6/6 |
| Cited the diagnostic partner motif and the other reacting handle | 4/6 | 6/6 |
| Also supplied a measured, screened lead with a literal source match | 3/6 | 3/6 |
| Matched the required context on both partners | 0/6 | 0/6 |
| Median elapsed time | 170 s | 133 s |

The strict measured-lead check required a positive product-specific outcome,
resolved components, a traceable source and a saved assessment without a
known conflict. An abbreviated citation failed the literal check despite
pointing to the same observation. Separately accepting the verified citation
raised the revised result to 4/6. A lead could earn credit even when the
agent correctly described a transfer gap and withheld a recommendation.

The original pools contained 46 local matches in total. Widening each search
to 512 yielded 173, including a low-yield analogue for a challenging amide.
None established both partner contexts. Treat measured yield, applicability
of the rules and operational completeness as separate review questions.

These are exploratory results from one run per version and target. Three
cases informed development. The interface instructions also changed. The
study did not test experimental outcomes or satisfy the independent review
and untouched evaluation gates. Local reports, diagrams, prompts and audit
scripts are in `results/ai_native/condition_runs_20261220/` on the study
machine. Start with `REPORT.md` and `structures.html`.
