# Reviewing conditions from a saved precedent search

Use this workflow when you want to understand which experimental reports
support a proposed condition set. A graph match, an observed outcome and a
compatibility check answer different questions. Keep each one attached to the
same source observation.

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
print(pool.artifact_ref, pool.candidate_count, pool.candidate_truncated)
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
review = q.review(split.matched)
print(review.artifact_ref, review.summary())

for row in review:
    screen = row.compatibility or {}
    print(row.lead.observation_id, row.link_status, row.lead.outcome,
          screen.get("status"), screen.get("coverage", {}).get("capability_status"))

if review.rows:
    first = review.rows[0]
    print(first.brief())
    if first.observation and first.observation.report:
        print(first.observation.source, first.observation.outcomes)
        print(first.observation.report.components, first.observation.procedure)
```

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
