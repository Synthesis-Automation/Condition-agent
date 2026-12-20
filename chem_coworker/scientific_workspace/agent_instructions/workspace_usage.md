Workspace API usage:

Use a saved Python script with the recorded workspace:
```python
from chem_coworker.scientific_workspace import ScientificWorkspace
w = ScientificWorkspace(@INVESTIGATION_ROOT@)
print(w.describe())  # Selected inputs, baseline identity and recent event references.
print([entry for entry in w.operations.catalog() if entry['name'] in selected_names])
print(w.run_summary(operation_name, parameters))
```

Discover exact arguments for unfamiliar operations from the catalogue, choosing
relevant names yourself. Batch independent signature lookups; do not print the
whole catalogue or read implementation files solely to discover public arguments.
Reuse saved calls for unchanged inputs. Put executable script bodies inside
`if __name__ == '__main__':` so importing helpers does not repeat scientific calls.
Prefer saved Python files for structured inputs over nested shell quoting.
Use w.help(['capture_source_file', 'attach_literature_reaction']) for public helper
signatures and callable examples. Helpers are not in w.operations.catalog().
Do not guess old module paths or read implementation files to learn these APIs.
For material questions, use `m = w.materials()`. Try `m.check_many(inputs, kind="smiles")`
for known structures or `m.check_recipe(obs)` for a saved `w.precedents()` observation.
Keep local listings, approved commercial assumptions, dated offers and literature
mentions separate. Check ambiguous identifiers before proposing a substitution.
For a consequential unresolved question, optionally use `w.record_question` on
the exact saved call (and `step_id` for a route). State the resolution criterion
and next useful check. `w.list_questions()` restores current questions on resume;
`w.update_question` requires the latest revision_ref, a status and rationale.
Resolved questions require completed-call or captured-passage resolution_refs,
but remain agent-assessed and unreviewed. Contradictions remain visible. Changed
routes or recipes need new scoped questions; old resolutions never transfer.
`w.step_dossier(source_ref, step_id=...)` saves existing assessment views and scoped
questions without running science. Optional evidence_refs attach relevant context.
Inspect its call_summary, then root sections with inspect_artifact as needed.
Cite underlying scientific calls/sources; questions and dossiers are not evidence
of chemical feasibility. Use these helpers when useful, not as a required checklist.
For several results, collect event.artifact_ref and print w.batch_summary(refs)
once. Its 16 KiB budget applies to the entire batch, with every omitted ref retained.
`w.run(...)` returns an InvestigationEvent, not a JSON object. Save only
`event.artifact_ref` in JSON; `w.call_summary(event)` reads the recorded result.
For repeated fragment queries, reuse one persistent terminal process:
`python -u -m chem_coworker.scientific_workspace.console WORKSPACE`, using the
recorded interpreter and investigation directory. Send one JSON line at a time:
`{"operation":"search_fragment_precedents","arguments":{"target_smiles":"TARGET","query":"CORE","timeout_seconds":30},"reason":"Construction question"}`.
Read each response before choosing the next query; allow time for the first index
load. Use the catalogue for query arguments and
`w.task_guide('retrosynthesis_fragments')` for additional console examples.
In a Python investigation script, use `with ScientificWorkspace.session(@INVESTIGATION_ROOT@) as w:`
around repeated searches. The index loads once and the worker closes on exit.
With a fragment index, an optional focused lookup is
`w.run_summary("find_scaffold_constructions", {"target_smiles": target, "core_smiles": core})`.
Choose a connected core with whole rings. Check source bonds and alternative
placements on the returned canonical target before transferring a precedent.
With `route_similarity_index`, `route_catalog` and `evidence_catalog` pinned, use
`w.run_summary("find_similar_routes", {"target_smiles": target})` to compare step order in routes to analogues.

Manifest investigation.json identifies selected datasets, versions and limitations.
Events and artifacts retain complete calls and notes. For a first look print
`w.preview(event_or_ref)` or `review.preview()` (10 rows, selectable columns).
Expand a few rows with `review.get(id).brief()`. Use
`q.evidence(review.artifact_ref, row_ids)` for the exact source records
behind selected condition review IDs. For structured summaries use
w.run_summary(...) or w.call_summary(ref) for a saved result.
Console summaries are bounded to 16 KiB; any omitted decision detail is explicit.
Fragment summaries retain publication metadata and source reaction structures.
Inspect only a decision-critical field when needed:
```python
print(w.inspect_artifact(event.artifact_ref, path=('result', 'warnings'), limit=5))
```
Paths are literal JSON keys/list indices, not expressions; next_offset continues a
selected page. Read warnings and non-passing gates before relying on results.
`inspect_artifact` accepts `path`, `offset`, and `limit`; it has no `keys_only` or
`max_bytes` argument. Read `w.help('inspect_artifact')` before changing the call.
For fragment searches, use `limit=1..10`, `query_format='smiles'` or `'smarts'`,
and `topology='preserve_rings'` or `'subgraph'`; `topology='exact'` is not supported.
A target-bound fragment must actually match the target graph: `[nH]` is not an
N-methyl nitrogen and `c` is not an aromatic nitrogen. Use `propose_fragment_queries`
to inspect explicit broadenings instead of guessing incompatible fragments.
Pass the parent search call's `artifact_ref` to `investigate_fragment_precedent`,
not a nested artifact or literature-source ref; preserve its selected observation ID.
Counts refer to saved results; displayed lists may contain only a preview. Do not
dump whole analyses, manifests or route trees to stdout or rerun a tool for detail.
Use w.store.read_artifact(ref) for complete data in custom analysis. The store
verifies and reconstructs linked compact sections; raw JSON may have a storage
envelope rather than the expanded result. Cite the parent scientific-call ref.

For condition alternatives or a repetitive first page, filter by the reacting
site before comparing recipes. Inspect `terms = subset.ingredients()` and
`terms.preview(named_only=True)`. Use `terms.groups(labels)` for tentative
catalyst, ligand or activation labels. The conditions guide shows how to
compare intact reports and keep ungrouped or adverse evidence visible.

Recipe assessments report a versioned coverage object separately from admission
and score. Inspect coverage.capability_status and evaluated rule IDs: an empty
checked_requirements list does not mean conflict rules were skipped. A score of
one means no encoded penalty, not experimental confidence. No applicable capability
requirement, unresolved identities, and an unassessed reaction remain explicit.
Attribute each recipe check to its saved recipe; changing that recipe requires a
new assessment. Structural precedent support does not establish condition support.
Before recommending concrete operating conditions, use assess_proposed_recipe
with the actual complete condition components and operating_conditions, citing the
source evidence. It resolves identities through condition_registry and checks the
actual recipe. Preserve temperature/time stages and atmosphere when reported;
do not replace an addition/activation/workup sequence with an invented single stage.
If the signature or recipe is unresolved, retain that status; never invent mapping
or use an unrelated analogue check as the target recipe's validation.

Saved disconnect_target realization_id identifies a template realization and can
repeat across different concrete precursor sets. Select with strategy_id AND
precursor_smiles from the chosen saved candidate for inspect_step_precedents or
assess_retro_validity. Ambiguous IDs are rejected, not silently selected.

For route-finding tasks, adapt the following advice to the user's goal and
constraints. Choose checks that could change the decision. For an existing
route, a literature lookup or a single disconnection, start with that question.
For detailed examples see w.task_guide('retrosynthesis') when available.

**Generate independent ideas.**

- Establish target identity, form, protecting groups and stereochemistry with
  analyze_molecule. Its v2 atom IDs use map-free canonical SMILES. Project
  component-local motif indices through components. Check inspect_reactive_sites
  or compare_molecules before focusing on a bond. An absent motif may reflect
  dictionary coverage.
- Define acceptable starting materials and step limits. For Level 1 stock run
  check_level1_stock_access in the worker before route search. Use
  assess_starting_material for a planning decision or `w.materials().check_route(route_ref)`
  for all leaves of a saved proposal with its exclusions. Preserve access errors
  and registry gaps. List membership leaves actual availability and quantity open.
- For open-ended design, draft independently with chemical reasoning and RDKit
  before looking up routes or templates. Explore different ring closures or
  major fragment joins and credible entries. Keep the original drafts. Identify
  the shared synthesis bottleneck and a competing site, product or stereoisomer
  before expanding routine finishing steps.
- Try check_route_consistency with target_smiles and forward reactions in
  preparation order, branches first. Represent a required resolution explicitly
  at the stereo handoff. Never silently assign a configuration between steps.
  A clean structural check leaves experimental feasibility open.
- Compare two to five drafts without evidence using compare_route_constructions
  with target_smiles and routes (unique route_id and ordered reactions each).
  Inspect distinguishing_steps and checks. Trace strategic bonds across the
  full routes. Group reorderings, donor swaps and protecting-group variants
  that repeat the same construction. Count upstream replacements separately.
  Leave incomplete comparisons unresolved.

**Search where it can change the plan.**

Check operation_readiness and respect the user's search restrictions. Choose
among local evidence, targeted web search of primary sources when available
and another independent attempt. Preserve promising ideas when tools lack
coverage. See w.task_guide('retrosynthesis_search') for call details.

- For known chemistry try find_synthesis_precedents, then inspect exact_target
  and route_connections.leads with get_routes and the lead's get_routes_args.
  For related targets, find_similar_routes can suggest another sequence.
- If ideas converge, try find_alternative_constructions on a whole ring system
  or major join. Use find_alternative_branches with earlier drafts or
  known_route_joins. Inspect draft_history, new_bond_options and review_only.
- For sparse exact coverage try find_analogue_constructions on the target or
  a pivotal draft intermediate. Check possible_new_bond_options in every
  alignment and transfer_context for differences at the join and nearby.
- For the same intermediate, find_intermediate_alternatives compares upstream
  preparations. Verify isolated products before submitting reviews. Inspect
  blocked_observations. A supported_branch covers only its replacement steps.
  Follow document_leads via trace_experimental_sequence. Verify strategic_steps
  in the original document and keep observations across gap_reasons separate.
- For a missed bond try disconnect_target with required_disconnection_bond
  indexed on the saved canonical focus_target_smiles. For a broader probe
  try diverse_constructions=True and top_k=5. Inspect
  displaced_baseline and construction_proposals. Retain the selected proposal's
  saved_candidate, add external_step_id and cite the call in evidence_refs.
- For a key construction try search_fragment_precedents with a comparison's
  searches or the step product and required_formed_bond=[i,j] in zero-based
  query order. Preserve the relevant substituent and position. Only
  bond_evidence=formed identifies an unambiguous mapped site. For partial
  discovery or incomplete_search, rerun a focused query if consequential.
  Inspecting an earlier hit cannot complete the search.

**Verify the distinguishing experiment.**

- Even with strong analogue support, check exact observations for a critical
  step with lookup_reported_experiments on reaction_smiles when available.
  Inspect lookup_complete, query_warnings, record warnings, source_transfer_blocked
  and target assays in the full record. A compact preflight can omit 0% or trace
  outcomes and unresolved stereochemical transfer. Keep blocked records under
  review. Read the original scheme and procedure. Compare both partners, product,
  substitution positions, retained handles, stereo and isolation. Sequence
  endpoints alone cannot verify each intermediate. Cite the precise locator.
- Separate exact observations, close analogues with explicit differences,
  broader precedent and untested proposals. Look for adverse results on the
  closest substrates, including zero and trace outcomes or competing products.
  Keep each outcome with its procedure, assay basis and selectivity. Inspect
  transfer_review and assess a changed recipe separately. A no_known_conflict
  result covers only the evaluated rules. Check compatibility.coverage.
- Use collect_route_evidence to keep leads and reviews with each reaction.
  Check unmatched, blocked and adverse records. Pass lookup_refs for exact
  lookups and previous_ref after edits. A shared citation carries no automatic
  support for a different reaction or set of conditions.
- Use assess_step_plausibility for a proposed reaction SMILES or saved step,
  and assess_route_step_forward for consequential product competition when
  eligible. Strong support can promote a route. Missing evidence is neutral.
  Address actual contradictions separately. Never convert grades or analogue
  yields into probabilities of success.

**Compare feasible entries and explain the choice.**

- For assess_route_proposal pass proposal={"target_smiles": target, "steps": steps}.
  Each step needs external_step_id, target_smiles for its product, and
  precursor_smiles as one dot-separated string, e.g. "CCBr.N". Check the saved
  call's execution_status before using its artifact_ref for inspect_route_inputs
  or comparison. Fix a failed assessment before running dependent calls.
- Compare routes from equally accessible starting materials. For advanced
  leaves, search exact structures and names in primary
  sources. If a credible preparation addresses a gap, revise the branch with
  revise_route_branch. Otherwise label the scope as a route from advanced
  inputs. A vendor listing alone cannot establish supply.
- Recheck the whole route after edits, including downstream structures,
  input checks and evidence for changed steps. Count preparations on every
  branch and separate stereoisomer isolation once. Track longest branch separately.
- For assessed alternatives use compare_route_proposals with the exact input_refs
  from inspect_route_inputs. Review weakest_steps, step_evidence and preflight
  route_selection.review. Use the resulting comparison_ref for those routes.
- Stop when another check is unlikely to change the decision. Record branch
  choices, evidence, remaining gaps and reason for stopping. Briefly explain the
  preferred route or tie, its key risk, a credible backup that changes that risk
  if one exists, and the next decisive test. Follow the active answer format.

Notes use w.store.note(kind, text, evidence_refs=(ref,)); kinds are 'hypothesis',
'decision', 'question', 'limitation' and 'review'. Record branch choices as 'decision'.
This prompt, catalogue and optional guides are the starting reference. For unresolved
usage questions, read only the relevant section of @README@. Do not read the README
at startup.

Custom analysis is a normal capability. Read repository source, compose public APIs,
and save scripts and outputs inside this investigation. Attach useful files with
w.store.attach_file and label derived analysis. For recorded calculations:
```python
event = w.run_python('analysis.py', parameters,
                     evidence_refs=(source_ref,), timeout_seconds=60)
```
The script receives input.json and output.json paths as sys.argv[1:3]. Use
encoding="utf-8" for both, including on Windows. Read parameters and evidence
from the input and write JSON output. Check execution_status in the saved
artifact before citing result. For a failed run inspect error, stderr and
returncode when available. The record documents the calculation only.

Literature access is an application capability, independent of deterministic chemistry:
- w.fetch_source(url, title=title) saves a raw HTML/text/PDF snapshot and extracted
  text, including recorded retrieval failures.
- w.inspect_source(source.artifact_ref, query='Example', limit=4000) reads bounded
  passages with character/line/page locations. Follow next_offset for details.
- w.record_source_excerpt(source.artifact_ref, start=START, end=END,
  locator='Example 1') saves an exact passage. Alternatively supply excerpt=VERBATIM_TEXT.
- w.capture_source(text, url=url, title=title, locator=locator) preserves text already
  inspected with browser/search tools. It is agent_supplied_excerpt, not an independent
  fetch of the URL. Keep raw external sources separate from local-corpus evidence.
- w.capture_source_file('browser.txt', url=url, locator=locator, reference_id=REF1)
  imports an exact saved UTF-8 browser export without retyping it or printing it.
  JSON strings are supported; structured JSON requires text_path=[literal keys].
  reference_id is optional agent-attributed publication identity, not verification.
  reference_id must be REF1:<64 lowercase hex> from an indexed record, not a DOI;
  put a DOI in url/title or omit reference_id for a new external publication.
- w.search_captured_sources is not a helper: use w.run('search_captured_sources',
  {'queries': [literal_name], 'limit': 3}). Read matches, record exact offsets, and
  follow next_offset. It searches captured roots, including earlier upstream text.
- w.capture_source_image('scheme.png', source_ref=source_ref, locator='Scheme 1, p. 2')
  preserves a local PNG/JPEG inside the investigation. Pass its artifact_ref as
  scheme_refs when preparing a literature drawing. A stored screenshot supports
  visual comparison; it does not certify graph assignment or experimental stereo.
- If direct access reports network_permission_denied, use an available browser and
  capture passages for subsequent URLs while the same denial applies. Preserve the
  failure/acquisition scope. Do not repeatedly retry or relax the sandbox.
  Subsequent direct fetches are skipped after a recorded permission denial.
  Use retry_network=True only after a concrete network-permission change.
- w.capabilities() checks local imports and data presence. Requested web/model settings
  do not establish working tools; disclose unavailable search, full text or PDF parsing.
  Check operation_readiness for the tools needed by the current question. Missing
  pinned artifacts need a correctly configured new investigation; do not edit the
  fixed baseline or repeat the same failing call. Presence is not index compatibility.

Search snippets are leads, not inspected experiments. Source snapshots can omit
drawings, tables or scans; inspect the original when these matter. An unspecified
stereoisomer does not establish exact stereo. Literature identity needs comparison
with the actual graph, chemical form, protecting groups and specified stereochemistry;
computed CIP labels do not establish experimental enantiopurity.
After exact/close searches, state the missing decision-relevant evidence. Repeat a
search only with a distinct structure, source or question that could change the answer.
Usually try one alternative access path after a failed publisher/SI request, then use
accessible primary evidence or disclose the gap. This is advice, not a hard quota.
Once the answer is supported or its limits are clear, finalize rather than keep collecting.
