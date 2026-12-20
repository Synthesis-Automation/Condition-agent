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
```

By default the server prefers `precedent_poc/data/scale/precedents.sqlite`
(100,000 literature observations) and falls back to the mixed 50,000-row
snapshot when that file is absent. If neither exists, see the
[pilot build instructions](../README.md). A snapshot built with incompatible
chemistry or RDKit must be rebuilt. The dataset button shows the active
row count, version and sample checksum.

## Try a condition search

1. **Precedents** starts with the C35 piperidine example. The structures
   are drawn from the supplied molecules. Open the target for its SMILES
   and graph edits. The sidebar has 12 example reactions.
2. On these paired C–N questions, **Same N context** compares whether the
   reacting nitrogen was already attached to a carbonyl carbon. **Broader
   site** omits that constraint. On the 100k snapshot, C35 returns 17 and
   26 records respectively. C38 (2-pyrrolidone) returns 1 and 29. Try
   **Single stage only** separately. A stage count cannot establish which
   ingredients belong to a particular step.
3. **Filters** edits the site query, observed bonds, exact molecules,
   substructure, original ingredient identifier or reference. Combine
   conditions to narrow the results. Use the recent searches selector to
   restore a query, or paste a short reference or full ID under **Open a
   citation**. Up to eight observations are shown at a time in database order.
   The first site search can take several seconds while the local index loads.
   **View query** shows copyable Python for the current search and page.
4. Open any result to inspect the publication, structures, original
   identifiers, outcomes and available step evidence. Bookmark records
   into **Shortlist** and annotate them. They survive search changes.
5. On the **Agent** tab, try asking for up to five distinct catalyst
   systems supported by close examples. The question suggestions are
   editable. Nothing is sent until you submit. References in the response
   open their original records. Up to 20 distinct short references per
   answer are checked against this snapshot. Finding a citation does not
   validate a claim, identity, assignment or predicted outcome.
6. Use **… → Start a fresh run** to repeat the same target and filters
   without earlier messages, notes or pins. **Export** downloads JSON
   containing the snapshot identity, reaction, search settings, recent
   search history, conversation and full source details for pinned records.
   Keep the full observation IDs when comparing snapshots.

For your own question use **New investigation → Add reaction**. Paste
`reactants>>products` or `reactants>agents>products`. A resolved graph
can seed one unambiguous element pair per edit kind. Review these broad
filters before interpreting a match. If the graph is unresolved, you can
set filters manually. A target can have up to 24 components, 256 atoms
and 12,000 characters. Editing the structure starts a separate investigation.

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
  target SMILES, current filters, up to 20 bookmarked references and
  excerpts of the last 12 messages (up to 6,000 characters each). Your
  notes stay in the browser and export. The agent can run Python with
  RDKit and the pilot in a temporary working directory. Data the agent
  reads may reach the model provider. Use only material you may share.
- The CLI runs with its workspace-write sandbox. Web search and inherited
  MCP servers are disabled. Those settings do not guarantee isolation of
  file reads or network access. Use `--no-agent` for strictly local review.
  One job can run at a time. Stop requests signal the worker. Local prompts,
  activity and answers are stored in the ignored
  `precedent_poc/data/web/runs/<job>/pilot/turn/` directory.
- This is a development interface over published and other stored
  observations. Model suggestions and partial analogues require scientific
  review. The pilot has no experimental validation.

## Tests

```powershell
python -m pytest -q precedent_poc/tests
node precedent_poc/tests/web_smoke.cjs
```

The browser smoke test uses the project's installed Playwright dependency
under `web/reaction_recommender`, Chrome and a running server. It uses
a clean headless browser profile and intercepts all model submissions.
Set `PILOT_PORT` if you chose a different port. Set `PILOT_BROWSER` to
`msedge` to use Edge. No frontend build is required to use the workspace.
