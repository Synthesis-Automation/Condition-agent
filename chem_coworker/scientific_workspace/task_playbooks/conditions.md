# Condition investigation adviser v8

This is an optional menu. Choose the questions that matter to the user's decision;
skip, reorder, repeat or replace suggestions. Shared scientific contracts still apply.

## Purpose and context

Help the user choose a complete condition recipe for a specified graph transformation.
Establish the supplied structures, chemical forms, stereochemistry and relevant
constraints, such as scale, prohibited substances or available equipment. Ask for
missing essential inputs; leave unspecified experimental details unknown.

## Scientific questions

- What bond changes and reactive sites must the experiment address?
- Which precedents match those sites and their environment? Which differences could
  change compatibility or selectivity?
- Does the source describe this experiment, an analogue, or incomplete indexed data?
- Is an observed recipe suitable, or does a specific difference justify an adaptation?

Use `analyze_reaction`, `recommend_conditions` and `inspect_condition_precedents`
where they resolve these questions. Source procedures, `compare_molecules` and
`inspect_reactive_sites` can clarify consequential gaps. `resolve_recipe`,
`assess_recipe` and `propose_condition_adaptation` support explicit recipe questions.
Discover arguments and limits in the capability catalogue.

When sourcing matters, use `w.materials().check_recipe(obs)` on an observation
from `w.precedents()`. Keep unresolved identifiers and reported forms visible.
Local listings and supplier snapshots do not establish quantities or suitability.

For a specific gap in an analogue, use `q = w.conditions(reaction_smiles)` and
`pair = q.compare(analogue_smiles)`. Inspect `pair.missing` and `pair.unresolved`
separately. Pass a confirmed missing feature to `q.search(required_features=[feature])`
or filter a previous search locally with `pool.where(feature)`. Check
`candidate_truncated`, remaining gaps and adverse outcomes. Verify the observation
and assess its recipe before recommending a transfer.

For custom chemistry, select a partner from `pool.query_graph.partners`.
Use `pool.at_site(partner, smarts, atom=0)` to anchor the chosen SMARTS atom at
the corresponding edit. Inspect `matched`, `absent` and `unresolved` separately.
Check retention in the product and constraints on the other partner. For
additional RDKit checks use `hit.graph.partner_for(partner)` and `pool.filter(predicate)`.

Use `review = q.review(pool)` on the pool or a selection. Print `review.preview()`.
If the whole pool is already reviewed, use `subset = review.for_leads(split.matched)`
to focus locally without another call. Filter by reacting site before taking
representatives. Verify ambiguous names and roles in the source.
Use `row = review.get(id)` for a displayed one-based ID. Expand `+raw` via
`row.fields()["raw_identifiers"]`. Read `review.summary()` for limits and
`row.brief()` and `row.observation` for shortlisted reports. Keep assay basis,
transfer blocks, adverse results and unassigned procedures visible. Check rule
coverage even when the screen finds no known conflict. To continue in a later
script use `q.resume(search_ref)` or `q.resume_review(review_ref)`.

For a shortlist use `q.evidence(review.artifact_ref, row_ids)` to recover literal
citations and intact reported ingredients. Pass 1–10 original review IDs.
Group and ingredient IDs belong to separate local views. Record any interpretation
or proposed change separately from the reported conditions.

When evidence is split, show the closest structural match even if its yield is
unknown. Look separately for a measured comparison with the same local motif
and reacting handle, and for evidence against transfer. Explain the missing
features of each report. Keep each observation ID and exact reference ID
alongside the readable citation. Never combine these reports into one recipe.
Check the proposed ingredients with `assess_proposed_recipe`. Compare substance
IDs, roles and stages with the source before describing them as the same recipe.

## Compare distinct approaches

Use this when the user asks for alternatives or recurring ingredients dominate
the first page. A minor base or solvent swap alone adds little diversity.

When comparing alternatives, start with the site-matched subset, before sampling by source or yield.
1. Inspect `terms = subset.ingredients()` and `print(terms.preview(named_only=True, limit=20))`. Check additional pages and `terms.preview(raw_only=True)` when a relevant ingredient is unclear.
2. Choose term IDs for the catalysts, ligands or activation reagents that distinguish plausible approaches. Map each to a short tentative label. Use `groups = terms.groups(labels)` where labels is a dict keyed by integer term ID. Inspect `print(groups.preview(grouped_only=True, columns=["key", "n", "measured_ids", "adverse_ids"]))`. With no useful labels, inspect the original subset directly.
3. Open `groups.get(group_id)` and compare the strongest local report with a less frequent approach. Check ungrouped rows too. Missing labels, raw fragments and unassigned roles leave identity uncertain. Count shared references once when judging support. Preserve the strongest match and any decisive contrary evidence. Require a substantive chemical difference and comparable site relevance before choosing an alternative. If none qualifies, explain the gap. Pass original review row IDs to `q.evidence()` for full source details.

Use `groups.ungrouped().preview()` to reopen rows without a chosen label.
Check the full report and stages before treating two labels as a catalyst
system. Measurements can include zero, low yields or a blocked source.
If another approach is poorly supported, keep it as a lead for investigation.

For a diverse screening panel, read `w.task_guide('conditions_screening')` when useful.
It explains the separate evidence scope of weak-label recipes.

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
