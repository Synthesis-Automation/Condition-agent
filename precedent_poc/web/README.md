# Precedent Lab

A local workspace for inspecting the pilot database and testing the agent
on the same snapshot. The application opens the existing database read-only.
It runs separately from the production recommender and scientific chat.

## Start

Use the repository's Python environment with RDKit and the dependencies
in [requirements-web.txt](../../requirements-web.txt). From the repository
root, run one of these commands, then open
[http://127.0.0.1:8017](http://127.0.0.1:8017). Stop the server with Ctrl+C.

```powershell
python -m precedent_poc.web
python -m precedent_poc.web --no-agent
python -m precedent_poc.web --database precedent_poc/data/precedents.sqlite --port 8017
python -m precedent_poc.web --database precedent_poc/data/scale/precedents.sqlite
```

The default server opens the [full literature library](../README.md#full-literature-library)
at `precedent_poc/data/full/precedents.sqlite` (257,499 observations).
If absent, it tries `precedent_poc/data/scale/precedents.sqlite` (100,000
literature records) followed by the mixed 50,000-row snapshot.
An explicit `--database` takes precedence. If none exists, see the
[pilot build instructions](../README.md). A snapshot built with incompatible
chemistry or RDKit must be rebuilt. The dataset button shows the active
row count, version and sample checksum.

The last command reopens the 100k sample. To see earlier investigations,
use the same browser profile, host, port and snapshot as before. You can
keep the 100k server on port 8017 and run `python -m precedent_poc.web --port 8018`
for a separate full-library workspace. Short references belong to one
snapshot. Use the permanent observation ID for cross-sample lookup.

## Try a condition search

1. **Precedents** starts with the C35 piperidine example. The structures
   are drawn from the supplied molecules. Open the target for its SMILES
   and graph edits. The sidebar has 12 example reactions.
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
5. On the **Agent** tab, try asking for up to five distinct catalyst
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

For your own question use **New investigation → Add reaction**. Paste
`reactants>>products` or `reactants>agents>products`. A resolved graph
can seed one unambiguous element pair per edit kind. Review these broad
filters before interpreting a match. If the graph is unresolved, you can
set filters manually. A target can have up to 24 components, 256 atoms
and 12,000 characters. Editing the structure starts a separate investigation.

**Same reactants and products** shows up to five resolved records from the
active sample before filters. The comparison uses all components on both
sides, including multiplicity and specified stereochemistry. It ignores
component order, atom map numbers and the middle agent field. These links
also appear on the Agent tab. Open a record to check the original ingredients,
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
   filters and tabs between selections. Each search result keeps its own
   site highlights.
2. Click **Compare** in the bar above the message box to inspect the two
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
- The CLI runs with its workspace-write sandbox. Web search and inherited
  MCP servers are disabled. Those settings do not guarantee isolation of
  file reads or network access. Use `--no-agent` for strictly local review.
  One job can run at a time. Stop requests signal the worker. Local prompts,
  activity and answers are stored in the ignored
  `precedent_poc/data/web/runs/<job>/pilot/turn/` directory.
- On Windows a published SQLite file can retain permissions that prevent
  the sandbox from reading it. Each agent turn uses a separate copy in
  its temporary folder (about 1.49 GB for the full library or 601 MB for
  the 100k sample). The server
  checks the file size, metadata and row count before starting Codex.
  The helper opens that copy read-only. The server removes it when the
  turn finishes, fails or is cancelled. Original permissions stay intact.
- This is a development interface over published and other stored
  observations. Model suggestions and partial analogues require scientific
  review. The pilot has no experimental validation.

## Tests

```powershell
python -m pytest -q precedent_poc/tests
node precedent_poc/tests/web_smoke.cjs
node precedent_poc/tests/web_compare.cjs
node precedent_poc/tests/web_evidence.cjs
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
