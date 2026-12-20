# Condition investigation adviser v9

This is an optional menu. Follow the user's chemistry question. Use only
the checks that could change the decision.

## Find a comparable report

Identify the intended bond edit, chemical forms, stereochemistry, competing
sites and constraints. For a forward reaction given as reactants>>products,
start with the relevant local evidence.

```python
q = w.conditions(reaction_smiles)
pool = q.search()
review = q.review(pool)
print(review.preview())
```

Check `pool.candidate_truncated`. For the local environment, choose a partner
from `pool.query_graph.partners` and use `split = pool.at_site(partner, smarts, atom=0)`.
The selected SMARTS atom must be at the edit. Inspect `review.for_leads(split.matched)`
and keep absent and unresolved cases distinct. Verify product retention and
the other reacting partner. Use local predicates for custom RDKit checks.
For a specific analogue inspect `q.compare(analogue_smiles)`. Keep confirmed
missing features separate from unresolved ones.

## Choose evidence

For a few relevant rows, compare the reports directly. Expand a displayed
review ID with `row = review.get(id)`, then inspect `row.brief()` and
`row.observation`. Use `row.fields()["raw_identifiers"]` for hidden identifiers.
If a single recipe dominates, the optional
`w.task_guide('conditions_alternatives')` covers ingredient comparisons.

A close structural match may lack a yield. Look separately for measured
evidence with the same local motif and reacting handle. Explain which
features each report lacks. Keep zero, low and trace outcomes, transfer
blocks and contradictory observations visible. Check assay basis and
rule coverage even when there is no known conflict.

Use `q.evidence(review.artifact_ref, row_ids)` for literal citations and
complete reports from 1–10 original review IDs. Keep the observation and
reference IDs. Reopen using `q.resume(search_ref)` or `q.resume_review(review_ref)`.
For sourcing use `w.materials().check_recipe(row.observation)` on a linked
report. Local listings and supplier snapshots leave availability open.

Use `recommend_conditions` for canonical ranked suggestions. Check the actual
proposed recipe with `assess_proposed_recipe`. Compare substance IDs, roles
and stages with the source. Never combine observations into one reported
recipe. For a screening panel consult `w.task_guide('conditions_screening')`
for the separate limits of weak-label evidence.

## Evidence distinctions

Compare intact observed recipes, including component identities, roles, amounts,
activation, addition order, solvent, temperature, time, atmosphere, workup and isolation.
Combining ingredients from different experiments creates a proposal. Preserve missing
fields, registry ambiguity, structural differences, compatibility warnings and retrieval
fallback scope. An unassigned reaction-level procedure is not an exact observation link.

An adaptation remains proposed after normalization or compatibility assessment.
Compatibility status, unresolved requirements and hard conflicts matter; a Boolean
alone does not settle transfer. Alignment is not atom mapping or a selectivity prediction.
Ranking and historical yield do not predict this target's yield or experimental success.
Use captured primary-source evidence when indexed records cannot establish a claim.

## Stopping criteria

Stop when the user can assess a supported complete recipe and its transfer risks,
or when further evidence is unavailable. An unchanged recipe, useful alternatives,
or insufficient evidence can all be valid outcomes. Identify unresolved fields and
the next useful check. Shared answer and presentation instructions own publication
requirements and formatting.
