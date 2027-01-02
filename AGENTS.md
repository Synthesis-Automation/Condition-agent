# Condition-agent

Follow the [AI-Native Scientific Software design principles](docs/AI-native/AA_AI_Native_Scientific_Software_Design_Principles.md).
The scientist sets the question, constraints, and criteria for success. The agent
chooses methods and revises its approach as evidence accumulates. The software
provides predictable, inspectable, reproducible scientific operations.

## Build tools agents can combine

- Before adding an API, try combining existing operations in Python. Add a
  reusable operation when a gap recurs. Keep workflows optional and their
  individual steps accessible.
- Give each operation a simple entry point, a short example, and explicit
  defaults, units, assumptions, and limits. Keep scientific rules in the
  package that owns them and application code thin.
- Return structured objects that other Python code can inspect and reuse.
  For a reaction match, expose the source experiment, matched atoms, and
  bond edits. Offer a small preview and lookup by ID for large results.
- Use RDKit for molecular operations and compile SMARTS through
  `reactive_taxonomy.chemistry.smarts_cache`.

## Preserve the evidence

- Ground chemistry in molecular graphs. Reaction names are optional annotations.
  Keep observations, interpretations, and proposals distinct.
- Preserve conflicting evidence and uncertainty. Distinguish invalid inputs,
  missing data, no matches, and a reported negative experimental outcome.
- For investigations, use the [scientific workspace](docs/AI-native/readme.md).
  Save inputs, versions, parameters, scripts, and supporting records under
  `results/ai_native/` so another scientist can check the conclusion. Keep
  local data, generated results, and secrets out of Git.

## Verify changes

- Test small positive, negative, and ambiguous cases before scaling up.
  Add regression tests for changed behavior and explain any snapshot changes.
- For code changes, run `pytest -q` and affected package tests outside `tests/`.
- Keep development pilots separate from independent chemistry review and
  evaluation on untouched data.

Can an agent use these tools to answer an unexpected question and leave
enough evidence for another scientist to verify the answer?
