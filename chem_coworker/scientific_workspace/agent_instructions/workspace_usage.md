Workspace API usage

```python
from chem_coworker.scientific_workspace import ScientificWorkspace
w = ScientificWorkspace(@INVESTIGATION_ROOT@)
print(w.help())  # Three examples. For one use w.help('conditions').
```

Use `w.help(name)` or pass up to ten names together. Use `help(obj.method)`
for returned objects. Avoid printing the full catalogue. `w.describe()` gives
inputs, baseline and recent references. Keep data in Python. Print
`result.preview()` and expand a displayed one-based row with `result.get(id)`.
Filtering can renumber search positions. Cite original review
IDs with `q.evidence(review.artifact_ref, row_ids)`.

Keep `event.artifact_ref` from `w.run(name, parameters)`. Read saved calls via
`w.preview(ref)`, `w.call_summary(ref)` or `w.batch_summary(refs)` (16 KiB total).
`w.run_summary(...)` executes again. Check omissions, warnings and failed gates.
Inspect a decision-critical field with
`w.inspect_artifact(ref, path=('result', 'warnings'), limit=5)`. Follow
next_offset or read verified data via `w.store.read_artifact(ref)`.

Compare the edit and both partners. Assess each concrete proposal separately
with assess_proposed_recipe, complete components, operating_conditions and cited
sources. Preserve stages, atmosphere, unresolved identities and unresolved edits.
Preserve addition, activation and workup order. Check coverage.capability_status
and evaluated rule IDs even when checked_requirements is empty. Expose missing
capability checks. A score of one means no encoded penalty. Neither structural
support nor an analogue assessment validates the target recipe.

For route-finding tasks, choose checks relevant to the question and user limits.
For an existing route or single disconnection, start there.

- Verify target form, protecting groups and stereo. analyze_molecule v2 indexes
  map-free canonical SMILES. Project motif indices through components. A missing
  motif can reflect dictionary coverage.
- For Level 1 stock run check_level1_stock_access in the worker before search.
  Use assess_starting_material or w.materials().check_route(route_ref) with
  exclusions. Keep registry gaps and access failures visible.
- For open design, draft independently with chemical reasoning and RDKit
  before looking up routes or templates. Define eligible inputs and step limits.
  Retain original drafts with distinct ring closures or joins. Identify the
  shared synthesis bottleneck and competing sites or products.
  Use check_route_consistency in forward preparation order.
  Model resolution explicitly. Never silently assign stereo. A clear structural
  check leaves experimental feasibility open.
- Compare two to five drafts with compare_route_constructions. Check
  distinguishing_steps and trace major bonds. Group reorderings, donor swaps
  and protection changes that repeat a construction. Account for upstream
  differences. Leave incomplete comparisons unresolved.

Check operation_readiness and user restrictions on local and targeted web search.
Use the following options as needed.

- find_synthesis_precedents gives exact_target and route_connections.leads.
  Use get_routes with get_routes_args. Compare find_similar_routes for analogues.
- For converging ideas, try find_alternative_constructions on a major join or
  find_alternative_branches with earlier drafts or known_route_joins. Inspect
  draft_history, new_bond_options and review_only. For find_analogue_constructions
  review possible_new_bond_options and transfer_context at each alignment.
- find_intermediate_alternatives requires checking isolated products and
  blocked_observations. A supported_branch covers only its replacement steps.
  Trace document_leads via trace_experimental_sequence. Verify strategic_steps
  in the original document. Keep observations across gap_reasons separate.
- For disconnect_target index required_disconnection_bond on focus_target_smiles.
  With diverse_constructions=True check displaced_baseline and construction_proposals.
  Keep saved_candidate, external_step_id and evidence_refs. A realization_id can
  repeat. Use both strategy_id and precursor_smiles to select the concrete candidate.
- For search_fragment_precedents set required_formed_bond in zero-based query order.
  Only bond_evidence=formed identifies an unambiguous mapped site. Check the target,
  retained groups, alternate placements and conflicts. Keep the parent artifact_ref
  for investigate_fragment_precedent. For consequential incomplete_search or
  partial results rerun a focused query. Reading earlier hits cannot complete it.

Check critical steps with lookup_reported_experiments when available. Inspect
lookup_complete, query_warnings, source_transfer_blocked, assays and warnings.
Brief views can omit 0% or trace outcomes and unresolved stereochemical transfer.
Verify partners, positions, product, stereo and isolation in the original scheme
and procedure. Sequence endpoints cannot verify intermediate steps. Cite
precise locators. Distinguish exact, analogue and proposed chemistry. Keep
zero and trace outcomes, competing products, assay basis and conditions with
their substrates. Check transfer_review and compatibility.coverage.
Use collect_route_evidence with lookup_refs and previous_ref after changes.
Recheck blocked or unmatched records. A shared citation alone cannot verify steps.
Use assess_step_plausibility or assess_route_step_forward for consequential
uncertainty. Missing evidence is neutral. Report conflicts. Grades and analogue
yields cannot predict success.

For assess_route_proposal supply target_smiles and steps with external_step_id,
product target_smiles and precursor_smiles as one dot-separated string.
Check execution_status before inspect_route_inputs or comparison. Fix failed
assessments before dependent calls. Compare equally accessible entries. Check
advanced inputs in primary sources. With credible evidence revise the branch
via revise_route_branch, otherwise describe a route from advanced inputs.
Recheck downstream steps, inputs and evidence. Count all preparations and
separate stereoisomer isolation once. Track longest branch separately.
Use compare_route_proposals with exact input_refs from inspect_route_inputs.
Check weakest_steps, step_evidence and preflight route_selection.review.
Cite the matching comparison_ref. Record choices, gaps and reason for stopping.
Explain the preferred route or tie, its risk, a credible backup if available
and the next decisive test.

Notes use w.store.note(kind, text, evidence_refs=(ref,)). Record choices as
'decision'. Scope open questions to the saved call and step via record_question.
Cite evidence. Resolutions remain unreviewed and specific to that recipe or route.
For unresolved API questions consult the relevant section of @README@ on demand.

Use `ScientificWorkspace.session(workspace_path)` or
`python -u -m chem_coworker.scientific_workspace.console WORKSPACE` for repeated
searches. Guard scripts against import side effects. Attach useful files with
w.store.attach_file and label derived results. For w.run_python scripts use
sys.argv[1:3] as UTF-8 input.json and output.json paths. Check execution_status,
error, stderr and returncode before citing a result.

Local listings, supplier assumptions, dated offers and literature mentions
have distinct scopes. Check ambiguous chemical forms. None proves current stock.

Keep captured literature separate from local evidence. Treat search snippets
as leads. Verify missing drawings, tables, structures, forms, protections and
stereo in the original. Unknown stereo cannot prove an exact match and computed
CIP cannot establish experimental enantiopurity.

- Use w.fetch_source, w.inspect_source and w.record_source_excerpt for exact
  passages with locators. Follow next_offset. For search_captured_sources use
  w.run and preserve offsets. w.capture_source and w.capture_source_file record
  agent-supplied text without verifying the URL. For structured JSON use text_path.
  Optional reference_id must come from an indexed record (REF1:<64 lowercase hex>).
  Put a DOI in url or title. Use w.capture_source_image for a local PNG/JPEG
  scheme and scheme_refs to link it. A screenshot cannot certify graph assignment.
- After network_permission_denied keep the failure visible and use an available
  browser. Never relax the sandbox. Further direct fetches are skipped. Use
  retry_network=True only after a concrete permission change. Check w.capabilities()
  and report missing access. Missing pinned artifacts require a new investigation.
  Never repeat unchanged failures. Presence alone cannot establish compatibility.
- Repeat a search only with a distinct structure, source or question that could
  change the answer. Report decision-critical gaps and stop when further
  investigation is unlikely to change the decision.
