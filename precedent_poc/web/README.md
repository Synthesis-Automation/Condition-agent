# Precedent Lab

A local workspace for inspecting reactions, testing condition recommendations
and reviewing proposed routes. The application opens pilot databases read-only.
It runs separately from the production recommender and scientific chat.

## Start

Use the repository's Python environment with RDKit and the dependencies
in [requirements-web.txt](../../requirements-web.txt). From the repository
root, run one of these commands, then open
[http://127.0.0.1:8017](http://127.0.0.1:8017). Stop the server with Ctrl+C.

```powershell
python -m precedent_poc.web
python -m precedent_poc.web --no-agent
```

See [Choose a dataset](../README.md#choose-a-dataset) for startup commands
for the literature samples, expanded conditions, and patent route steps.
The dataset button displays the active row count, version, and sample
checksum. Select the snapshot at startup with `--database`. Use a separate
`--port` for each instance you want to keep open.

If you need to create a snapshot, see the
[pilot build instructions](../README.md#rebuild-or-check) or the
[intermediate dataset builders](../README.md#intermediate-datasets).
A snapshot built with incompatible chemistry or RDKit must be rebuilt.

## Start a chat

[New chat](http://127.0.0.1:8017/#chat) opens a single conversation. Type a
question or paste SMILES. To get started, select **Find conditions**,
**Plan a synthesis** or **Optimize a reaction** below the input. Each
shortcut appends an editable request to the draft. Edit or remove it
before you send. Continue with any follow-up in the same conversation.
The agent receives your question without a task prefix. Earlier messages
in saved chats retain their original task instructions.

Paste a single SMILES on its own line. Use **Shift+Enter** for a new line
and **Enter** to send. For example, try the following.

```text
Ic1ccccc1.N1CCCCC1>>c1ccc(N2CCCCC2)cc1
Which reported conditions have the closest partners?
```

The first structure in a chat can be attached after an earlier question.
The local preview uses RDKit. If a short value is ambiguous, use the
`SMILES:` prefix or click **Structure**. The editor accepts either kind of
structure in the same field. **Use structure** attaches it without a model
call. Sending only a structure uses the conditions prompt for a reaction
or the retrosynthesis prompt for a compound. Each chat keeps one target.
Changing it through **Edit structure** starts a separate chat and preserves
the original history.

## Work with tools

Open the sidebar to **Search precedents**, look up a material in the
**Reagent library** or start a screen in the [HTE designer](http://127.0.0.1:8017/#hte).
The tool opens beside the current chat on wide screens. Expand the panel
for more room. On smaller screens the tool temporarily covers the chat.
Close it to return to your draft. Opening the library over a source record
keeps the original source available underneath. **Add to chat draft** on a
source in the active sample inserts its reference in an editable question.

**Shortlist** in the header holds bookmarks, notes and retained evidence for
this chat. The search filters and shortlist stay with the chat when you switch
conversations. Choose **More examples** under a new chat for sample prompts,
reaction searches and compounds. **Model and sources** beside Send controls the model, thinking
level and optional joint library access. **Web search** resets after each send.
With `--no-agent`, submit a structure to start a local search. Precedent
search, saved sources, reagent lookup and HTE design all work without a model.

## Identify reagents and compare alternatives

Open the [Reagent library](http://127.0.0.1:8017/#reagents) or click an ingredient in
a source record or a two-source comparison. Closing the library returns to
that record. The library works locally with `--no-agent` and uses the
[reagent PoC](../../reagent_poc/README.md) independently of the selected
precedent database.

- **Identify** accepts a name, abbreviation, registry ID, CAS number or
  MDL number such as `MFCD00012453`.
  Expand **More identifiers and source** for explicit SMILES, additional
  CAS and MDL evidence, supplier codes, co-reported ligands or Roche v2.1 scope.
  The lookup endpoint accepts `mfcd` alone or with other identifiers.
  Try `BINAP` to see why some names need review. In **Identity evidence**,
  choose **Filter precedents** to prefill the current search with one exact
  recorded identifier. Check the spelling and other filters before submitting.
- **Registry** searches partial names and aliases and filters by possible
  role. Check the role in the experiment before transferring a condition.
- **Products** browses the dated supplier snapshot by supplier, form or role.
  Select a supplier code to check its identity. An active ingredient link
  covers only the chemical in a formulation. **Check stock** separately
  checks offline structure matches. Live availability and quantity remain unknown.
- **Reported uses in Precedent Lab** checks the original condition components
  across local corpora. Enter one optional exact reactant SMILES. With a
  published catalog, `POST /api/reagents/precedents` and
  `reagents.reported_uses(query, reactant=smiles, limit=3)` return the same
  per-corpus examples. Inspect sample limits and source warnings. Reported
  yields stay separate from paired Roche measurements.
- **Find alternatives** on a resolved material with a supported role compares that
  substance with other registry entries in the same role. Change **Order by**
  to explore molecular structures, local donor environments, calculated
  properties, Roche usage or matched LC areas. Open **Compare details**
  for calculations, experiment counts and example wells. The default outcome
  filter requires three experiments. **Linked products only** excludes
  proposals, ingredient-only matches and unverified graph leads.
  See [comparison methods and limitations](../../reagent_poc/SIMILARITY.md).
- **HTE designer** in the sidebar opens directly to reference selection.
  Identify the reference before choosing alternatives. You can also use
  **Design HTE panel** from a supported lookup or its alternatives.
  Vary a ligand, base, primary solvent, coupling reagent, additive, acid,
  oxidant or reductant. The last three have structural selection only.
  Set the total well budget including the reference. A preformed complex locks the precursor.
  Choose a name under **Proposed materials** to jump to the corresponding
  well and inspect the evidence behind the selection.
  **Balanced** mixes close, matched and diverse candidates. **Performance**
  uses historical LC area gains first, falling back to well frequency and
  then structural similarity. **Exploration** maximizes structural diversity.
  Changing the objective keeps the current exclusions. The API accepts
  `objective` values `balanced` (default), `performance` or `exploration`.
  Open **Reaction context** and choose a reported pair or paste a reaction
  into **Reaction SMILES** and select **Apply SMILES**. With **THF**, try
  `Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1`. Select a reported pair
  to see the optional catalyst and ligand filter for bases and solvents.
  The read-only `POST /api/reagents/hte-contexts` and chat helper
  `reagents.panel_contexts(...)` supply the same choices. An empty match
  leaves structural options available. **Compare with all Roche data**
  requests an unfiltered panel on demand, keeping all other settings fixed.
  The selected context still applies to the CSV and draft. **Clear context**
  restores all data.
  Review the evidence behind each well, exclude or restore candidates,
  and download the current proposal as a CSV. Open the
  [HTE guide](../../reagent_poc/HTE.md) for the selection rules, supplier
  filters and limitations. The chat helper offers `reagents.design_panel(...)`.
- **Reaction precedents** in the HTE objective list requires the
  [local reaction index](../../reagent_poc/REACTION_PANELS.md).
  Enter a reaction SMILES including its product and select **Find supported
  alternatives**. Inspect each cited observation before exporting CSV.
  The same proposal is available through `reagents.reaction_panel(...)` or
  `POST /api/reagents/reaction-panel`. The **Frequency** objective uses Roche
  well counts and can run without this index.
- **Compare ligands** opens the Pd panel for a supported free ligand or
  complex. Try `XPhos Pd(crotyl)Cl`, select the Suzuki-Miyaura context with
  `ArB(OH)2` and `ArBr`, then open **Matched wells** under SPhos. The
  structural scores compare free ligands. The Roche comparisons hold
  precursor form and reported background fixed within a plate. Each row
  summarizes all matched backgrounds and shows up to three examples.
  The measured response is reduced LC peak area. The source omits exact
  substrate structures. Use `python -m reagent_poc fetch` once if the
  verified screen is missing. Structure comparisons work without that file.
- [**Coverage**](http://127.0.0.1:8017/#coverage) shows exact product links,
  pending proposals and supplier structure matches on the fixed panel. Select
  a role to see its materials. **Source field report** shows identity outcomes
  by source, with distinct identifier groups and occurrence counts.
  **Supplier checks** ranks the pending panel by Roche field uses across
  aliases. Select a status and open **Compare supplier and registry** to
  inspect the original identifiers, drawings and listing date. The lookup
  API supplies `supplier_checks`, the queue includes `supplier_check` and
  `roche_uses`, and coverage includes `supplier_verification`.
  The agent can inspect `reagents.supplier_checks(substance_id)`.
  See the [verification guide](../../reagent_poc/SUPPLIER_CHECKS.md).
  **Inferred salt candidates** reports possible whole salts from patent-route
  ions, with matching USPTO-Condition references where available. Under
  **Structure and evidence**, use **Compare pair** to inspect both sets of
  original fields, or **Patent route** to open an individual example.
  **Mixed ion fields** separates matching reactions, whole graphs seen in
  other records and incomplete fields. Open each material separately.
  **Frequent ungrouped ion lists** shows the top 20 unresolved lists by
  ion uses with original patent examples for review.
  Each read uses the source snapshot recorded in the coverage report.
  **Structures held for review** shows structural discrepancies, evidence
  links and examples. The lookup and record views show the same rationale.
  The coverage API includes an optional `salt_recovery` report. The evidence
  API supplies `salt_context` when a patent record contains charged fragments.
  See `salt_recovery.mixed_ions` for counts. A `partitioned` context lists
  the inferred materials in `slots` and cites the matching `witness_id`.
  The optional `source_review` on lookups and salt contexts describes a
  hold. The `source_reviews` list in coverage is a subset of held uses.
  See [salt recovery](../../reagent_poc/SALT_RECOVERY.md) for interpretation.
- [**Identity gaps**](http://127.0.0.1:8017/#gaps) lists unresolved identities
  in order of reported use. Choose a source or field to focus the queue.
  Searching by a review title such as `O-linked HATU` also finds entries
  that contain only a structure. The original identifiers remain visible.
  The queue endpoint accepts `kind="gaps"`. Charged fragments and product-only
  tasks remain available in the broader review queue.
- [**Review**](http://127.0.0.1:8017/#review) filters names, conflicts,
  identifiers and [pending product proposals](http://127.0.0.1:8017/#proposals).
  Check the source, then accept, correct or reject with your name and evidence.
  To change a previous decision, filter by decision state and open **Revise
  decision**. The history remains local. **Research in chat** prepares a draft
  for inspection. You choose whether to send it.

See the [local build and review guide](../../reagent_poc/EXPANSION.md) for
required snapshots. Without the build, the base library still works.

With the agent enabled, **Add to chat draft** appends an editable question
to the current chat. You decide when to send it. Select a CAS number labeled
`CAS 564483-18-7` or `cas:564483-18-7` in an answer to check it locally.
The agent can consult the local registry, catalog and Roche data
via `from access import reagents`. The helper omits private stock checks. Supplier links and Roche
well references stay separate from saved precedent citations.

The local session token protects every POST under `/api/reagents/`.
`lookup`, `search`, `products`, `neighbors`, `hte-contexts`, `hte`, `ligand`, `compare`, `coverage` and `queue`
are read-only. Only `decide` appends to the local review ledger. Stale
submissions receive HTTP 409. No endpoint accepts custom file paths or
modifies precedent databases, registry definitions or supplier snapshots.

## Try retrosynthesis

1. Choose **Plan a synthesis → Structure** or [open that editor directly](http://127.0.0.1:8017/#retro).
   Adjust the port if needed. Pick an **Example** from the
   [27 archived products](../../examples/retro_target_list_20261218/targets.csv)
   or paste one product SMILES. Check the preview and click **Use structure**.
   The original stereo specification is preserved. For example, W04 leaves
   a stereocenter unspecified. Entering a specific isomer changes the query.
2. The product view counts records with an exact product component and
   links up to five per available library. Open each source to see which
   step was reported. A match can concern a late modification only.
3. In your draft, edit the suggested request or ask for alternatives, pivotal
   evidence and unresolved steps. **Expanded conditions + patent routes**
   defaults on for attached compounds when both snapshots
   are installed. A manual choice persists in that chat. It
   gives the agent access to both libraries alongside the active database.
   The agent chooses its searches. **Web search** allows public
   web searches for the next message only. Queries may leave this computer.
   Leave it off for confidential material.
4. Route cards show numbered forward steps, proposed conditions, intermediate
   dependencies and the final target comparison. Click a drawing to enlarge
   it. Expand a step to copy its reaction SMILES. Review unresolved stereo,
   missing inputs, feasibility, selectivity and evidence separately. A clean
   structural check does not establish that the chemistry works.
5. **Export** saves the conversation, library checksums for joint turns,
   pasted steps and machine-readable route checks in JSON.

For local review without a model, use **Check a pasted route** and then
**Draw and check**. For example, try product `CC(=O)O` and these illustrative
forward steps. The text after the vertical bar is an annotation.

```text
## Route 1
CCO>>CC=O | oxidation
CC=O>>CC(=O)O | oxidation
```

Use another `##` heading to start an independent alternative. Enter up to
48 steps total with up to 12,000 characters per reaction. The checker uses
`reactive_taxonomy` to compare complete intermediates and the final product.
For unmapped chiral steps, the separate stereo assessment can return
`unresolved`. Incomplete correspondence can hide stereochemical changes.

The server discovers `precedent_poc/data/expanded-conditions/precedents.sqlite`
and `precedent_poc/data/patent-routes/precedents.sqlite` at startup. Joint
turns provide Python handles `expanded` and `patents` from `access`. Named
citations such as `patents:r123.0123456789` open against the corresponding
snapshot after a checksum check. Manual filters, comparison, bookmarks and
retained evidence use the active database and its unprefixed references.

The local API accepts `{smiles}` at `POST /api/product` and
`{product, text, pasted}` at `POST /api/routes`. Agent answers can use
one fenced Markdown block tagged `route` per alternative. `POST /api/turn`
accepts a `product` in place of reaction `smiles`, an optional
`live_literature` boolean and an optional `libraries` object containing
both checksums from `GET /api/workspace`. For named records, provide
`library` and its `sha256` with `refs` at `POST /api/evidence`.

## Try a condition search

1. Choose **More examples → C35** in a new chat to open the piperidine example
   in **Search precedents**. The structures
   are drawn from the supplied molecules. Open the target for its SMILES
   and graph edits. The examples include 12 reactions.
2. On these paired C–N questions, **Same N context** compares whether the
   reacting nitrogen was already attached to a carbonyl carbon. **Broader
   site** omits that constraint. On the full library, C35 returns 41 and
   63 records respectively. C38 (2-pyrrolidone) returns 1 and 61. Try
   **Single stage only** separately. A stage count cannot establish which
   ingredients belong to a particular step.
3. **Filters** edits the site query, observed bonds, exact molecules,
   substructure, original ingredient identifier or reference. Combine
   conditions to narrow the results. Use the recent searches selector to
   restore a query, or paste a short reference or full ID under **Open a
   citation**. Up to eight observations are shown at a time in database order.
   The first site search can take several seconds while the local index loads.
   **View query** shows copyable Python for the current search and page.
   It prints `row.conditions` with optional lines for `row.ingredient_names`
   and `row.conditions.context`. The latter includes available source
   annotations, title and notes.
   When a site is set, **Check site coverage** in that dialog counts every
   record after the other filters, including records off the current page.
   Bond filters already exclude unresolved graphs. Clear them to measure
   that gap. This optional scan can take several seconds.
4. Open any result to inspect the publication, structures, original
   identifiers, outcomes and available step evidence. A site search highlights
   the matched atoms and new product bond. Positions are zero-based within
   each component. Inferred input copies are labelled and left off the drawing.
   [Read the evidence and limitations](../SITE_EVIDENCE.md). Bookmark records
   into **Shortlist** and annotate them. They survive search changes.
5. In the chat, try asking for up to five distinct catalyst
   systems supported by close examples. The question suggestions are
   editable. Nothing is sent until you submit. References in the response
   open their original records. The answer expands the first 20 verified
   citations inline. Finding a citation does not
   validate a claim, identity, assignment or predicted outcome.
6. Use **… → Start a fresh run** to repeat the same target and filters
   without earlier messages, evidence, notes or pins. **Export** downloads JSON
   containing the snapshot identity, reaction, search settings, recent
   search history, conversation, retained references and explanations,
   preferences and full source details for pinned records.
   Keep the full observation IDs when comparing snapshots.

For your own question use **New chat → Find conditions → Structure** or
[open the editor](http://127.0.0.1:8017/#conditions). Paste
`reactants>>products` or `reactants>agents>products`. A resolved graph
can seed one unambiguous element pair per edit kind. Review these broad
filters before interpreting a match. If the graph is unresolved, you can
set filters manually. A target can have up to 24 components, 256 atoms
and 12,000 characters. Editing the structure starts a separate investigation.

**Same reactants and products** shows up to five resolved records from the
active sample before filters. The comparison uses all components on both
sides, including multiplicity and specified stereochemistry. It ignores
component order, atom map numbers and the middle agent field. These links
appear below the target in the chat. Open a record to check the original ingredients,
stages, publication and warnings. Multiple records can describe one system.
Use **Copy local link** to reopen a source on this server with the same sample.

## Compare two sources

Results show stage count, short reference, ingredient names where resolved
and a citation. **Original IDs** expands the identifiers grouped by component.
Multiple IDs on one line belong to one component. An unresolved ID can
still appear in the ingredient list. Open the source for annotations,
warnings, full identifiers and notes.

1. Select **Compare** on one record. Choose a second from search results,
   bookmarks, agent citations or retained evidence. You can change pages,
   filters and panels between selections. Each search result keeps its own
   site highlights.
2. Click **Compare** at the bottom of the panel or above the message box to inspect the two
   reactions and conditions. Expand **Target reaction** for context and
   **Original IDs** to check aliases. **Open source** shows the original
   record. Use **Back to comparison** to return. **Copy comparison link**
   reopens the two sources on this snapshot without the target, searches
   or notes. It leaves the current pair untouched.
3. Click a reference in the bar to remove it. Selections are temporary and
   stay in their investigation until reload. They do not change bookmarks,
   evidence preferences, exports or agent prompts. Bookmark a record to
   keep it.

The comparison preserves the reported records. It makes no automatic
judgment about whether two condition systems are equivalent or which is
more relevant. Check stage attribution before transferring ingredients.

## Keep discoveries across searches

Ask a follow-up in the same investigation. For example, “Does another paper
cover the nearby ester? Keep any useful comparisons.” Open **Review retained
evidence** under the answer or **Shortlist → Evidence across answers**.
The workspace checks citations when each answer finishes, including while
you view another investigation. A record appears once with its answer
numbers. A new source never removes an earlier one.

- **Complements** identifies a source that adds a specific observation or
  caution. Read each record separately before drawing conclusions about a recipe.
- **Proposed replacement** identifies a source the agent considers stronger
  for a particular claim. Read the explanation and click either reference to
  inspect the original record. **Prefer this source** records a choice for
  subsequent turns. **Undo preference** reverses it. Both records remain.
- Citations without a comparison stay unclassified. Bookmarks and their
  private notes remain under your control. No comparison changes a bookmark.

The agent still uses the same database. Its temporary Python workspace
also provides one mapping whose keys are earlier short references. Explanations
and preferences are available on demand, even after the messages leave the
prompt. A bare citation has an empty list of explanations.

```python
from access import db, evidence

for ref in list(evidence)[:3]:
    print(ref, db.get(ref).ingredient_names, evidence[ref])

# Optional examples with previously inspected refs
# evidence.keep(new, "Observed a different site of reaction.")
# evidence.keep(new, "Same ester, different amine.", complements=old)
# evidence.keep(new, "Both partners and the product match.", replaces=old)
```

In Python, `book = evidence.experiments()` makes a fresh
[collection](../README.md#keep-individual-experiments) of the retained local
observations. Use `book.preview(3)` or `book[ref].graph` to inspect them.
Earlier annotations stay in `evidence[ref]`. The browser retains local
citations and notes across successful turns. A book's temporary groups and
any public reports added in Python stay in that session unless explicitly
saved in a persistent Python workspace.

Only successful turns contribute. Each turn can save 20 additional notes
of up to 400 characters each. Use an earlier retained reference or a source
already saved in the current turn for the comparison. The app checks up to
5,000 distinct short references per answer and accepts up to 5,000 sources
and 5,000 notes per follow-up. Larger submissions fail explicitly. Nothing
is silently evicted to fit the chat history or the 20-bookmark limit.

The local API accepts optional `evidence` on `POST /api/turn`. Each item carries
`ref`, full observation `id` and optional `links`. The server validates both
identifiers against its open snapshot. Completed poll responses include
`sources`, `unresolved`, `additions` and `warning`. The export also records
which answers referenced each source. Older browser sessions recover
citations from their saved assistant messages.

## Local history and model access

- History, drafts and notes are in the browser's local storage, scoped to
  the origin and sample checksum. Prefer one active browser tab. Removing
  an investigation from the browser leaves exports and server logs intact.
- The server binds to loopback. Keep it local. It has no user accounts.
  Search and export work without a model login. The optional agent uses
  the installed native Codex CLI, local model catalog and your configured
  provider. A visible model can still fail authentication or lack provider
  support. With no compatible CLI, use local search or configure
  `SCIENTIFIC_CODEX_PATH` before restarting.
- Each send starts an ephemeral Codex turn. It receives the question,
  target SMILES, up to five matching structure references if available,
  current filters, up to 20 bookmarked references and
  excerpts of the last 12 messages (up to 6,000 characters each). The
  full retained list stays in Python. Your bookmark notes stay in the
  browser and export. The agent can run Python with
  RDKit and the pilot in a temporary working directory. Data the agent
  reads may reach the model provider. Use only material you may share.
- The CLI runs with its workspace-write sandbox. Web search defaults off
  and inherited MCP servers stay disabled. Those settings do not guarantee isolation of
  file reads or network access. Use `--no-agent` for strictly local review.
  One job can run at a time. Stop requests signal the worker. Local prompts,
  activity and answers are stored in the ignored
  `precedent_poc/data/web/runs/<job>/pilot/turn/` directory.
- On Windows a published SQLite file can retain permissions that prevent
  the sandbox from reading it. Each agent turn uses a separate copy in
  its temporary folder for each distinct selected database. Allow about
  11.2 GB for expanded conditions and patent routes together, plus any
  separate active sample (about 1.49 GB for the full literature library).
  The server
  checks the file size, metadata and row count before starting Codex.
  The helper opens that copy read-only. The server removes it when the
  turn finishes, fails or is cancelled. Original permissions stay intact.
- This is a development interface over published and other stored
  observations. Model suggestions and partial analogues require scientific
  review. The pilot has no experimental validation.

## Tests

```powershell
python -m pytest -q precedent_poc/tests
node precedent_poc/tests/web_chat.cjs
node precedent_poc/tests/web_navigation.cjs
node precedent_poc/tests/web_smoke.cjs
node precedent_poc/tests/web_compare.cjs
node precedent_poc/tests/web_reagents.cjs
node precedent_poc/tests/web_neighbors.cjs
node precedent_poc/tests/web_hte.cjs
node precedent_poc/tests/web_review.cjs
node precedent_poc/tests/web_evidence.cjs
node precedent_poc/tests/web_retro.cjs
```

The browser smoke test uses the project's installed Playwright dependency
under `web/reaction_recommender`, Chrome and a running server. It uses
a clean headless browser profile and intercepts all model submissions.
Run the browser checks against a server started with the updated Python code.
For example, set `$env:PILOT_PORT = '8018'` if you kept the old 8017 instance
open and started the new server on 8018. Set `PILOT_BROWSER` to
`msedge` to use Edge. No frontend build is required to use the workspace.

On Windows, exercise the native Codex sandbox with a local read and note save
and no model request using the following PowerShell commands.

```powershell
$env:PILOT_CHECK_SANDBOX = '1'
python -m pytest -q precedent_poc/tests/test_web_agent.py
Remove-Item Env:PILOT_CHECK_SANDBOX
```
