Saved answer contract and handoff:

For synthesis routes, spend the investigation on route generation and precedent
inspection. The answer needs only route SVGs, reaction SMILES and precedent support.
Use w.route_answer to assemble IDs, shared intermediates,
citations and scientific_answer.v2, and draws the SVGs. Do not write SVG, a custom
builder or diagnostic-panel text. A short summary may explain the preferred route,
its shared bottleneck and why an alternative changes that risk; do not duplicate
the full route in prose. Step-by-step rationales remain optional.

```python
draft = w.route_answer({
    'target_smiles': target_smiles,
    'summary': 'Preferred proposal and its main unresolved bottleneck.',
    'routes': [{'title': 'Top pick', 'steps': [
        {'reaction_smiles': reactants + '>>' + product,
         'support': [{'ref': saved_ref, 'locator': 'Example 1'}]}
    ]}]
})
check = w.answer_preflight(draft)
print(check.get('pending_inspections'), check.get('route_operations'), check.get('error'))
print(check.get('route_selection'))
```

Run this preflight immediately after selecting the routes, using the proposed steps
before writing detailed support notes. Review pending inspections using their
saved refs or supplied operation arguments. Rebuild the draft with the reviewed
evidence, preflight the final scope and call w.finalize_answer(draft_path, draft).
If a total operation ceiling applies, set operation_limit on the proposal.
Use operation_count on a step that bundles several preparative operations.
Set final_isolation_operations on each route for additional final stereoisomer
separation (0 for explicitly unnecessary, omit if unresolved). Count each operation once.
With competing routes, cite the matching comparison_ref and explain the evidence
for their defining constructions next to the route preference.

Steps default to proposed. Keep missing support missing. Do not invent structures,
conditions, source identities or yields. Use reported basis only for the actual
inspected experiment. Preserve material gaps or conflicts in limitations, briefly;
use route/global limitations for a shared unresolved preparation or supply gap.
The application displays saved admission failures without agent-authored diagnostics.
If a later candidate addresses an unresolved step, reuse its assessment_proposal
(including saved_candidate) in an explicit step reassessment or route revision.
Inspecting a precedent alone does not update an earlier assessment. Retain remaining
experimental and stereochemical gaps; do not invent a mapping to clear a warning.

Support refs must be saved captured literature/excerpts or completed scientific
calls. Capture exact inspected passages with w.capture_source or
w.capture_source_file; a bare URL is insufficient. Titles and URLs come from the
saved source. A support note can explain a substrate difference. For an inspected
analogue, add `'analogue': {'substrate': ..., 'conditions': ..., 'outcome': ...}`
to the support item. Use one item per experiment, reusing the reference as needed.
Include decomposition, low conversion or competing products on relevant analogues
alongside favorable examples. Keep each outcome with its source substrate and
condition set. Omit unknown conditions and quote yields only when reported.
Previously recorded nonempty inspections
attach to proposed steps with exactly matching structures including stereo. Explicit
support refs remain authoritative; recipe checks attach only when supplied. If local support
exists, publication still requires a matching
nonempty inspect_step_precedents inspection. Reuse saved matching evidence.

Put steps in synthetic order. Unique exact intermediate links are automatic;
after_steps optionally names earlier one-based positions for ambiguous producers.
Missing steps remain gaps. No feasibility or atom correspondence is inferred.

Conditions are optional: omit them unless requested or already useful to the route.
For a reported transformation with inspected conditions relevant to feasibility,
put them in the step's conditions field with conditions_basis='reported' and cite
the exact experiment. Record the procedure or table row with
`w.record_source_excerpt(source_ref, excerpt=passage, locator='Example 1, reaction', reaction_smiles=rxn)`.
Cite that excerpt using the same locator and quote the field from it. Use
`yield_info` and `yield_basis='reported'` for a value the passage labels as yield.
Retain negation in a quoted condition. Keep purity, selectivity and conversion
under the source observations with their reported measurement names. Locate a separate
screening well or preparative stage explicitly. The excerpt's assignment to
the molecular graphs is the reader's interpretation. Keep analogue conditions
in the analogue observation.
For an indexed source experiment, request `source` from `get_observations` and
cite the returned observation using `<observation_id>/stage/<stage_index>` as its
locator. Each reported field must agree with the deposited stage or target yield.
When recommending a concrete recipe, assess_proposed_recipe checks its actual
components and operating conditions; attach that saved ref in support and retain
unresolved coverage. Structural analogues alone do not validate a recipe. Source
conditions and yields belong to their source experiments, not to the proposed target.
No separate rationale, five-area self-review, literature reconstruction or full
procedure is required. Do not run scientific tools merely to populate answer fields.

Use w.help('route_answer') only if needed. Do not read answer-schema.json at startup.
Other tasks can use w.answer_template(answer_markdown). Finalize once to
the exact runtime-provided answer-draft.json path and return only the handoff receipt.
On validation failure, fix the indicated fields using saved evidence; do not weaken
validators or rewrite evidence.
