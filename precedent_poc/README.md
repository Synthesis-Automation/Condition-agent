# Precedent pilot

For retrosynthesis, [trace the bonds formed inside a product core](RETROSYNTHESIS.md).
The example uses the existing database and RDKit. It also shows how to spot
a core that was already present in the starting material.

The [Phase 6 study](PHASE6.md) tests faster refinements and a
[one-line condition record](#inspect-one-experiment) on the full library.
[Compare 32 searches on eight new reactions](../results/ai_native/phase6_20261221/review.html)
with their citations and missed alternatives.

The [Phase 5 library study](PHASE5.md) compares 10,000, 35,000, 100,000
and 257,499 literature observations on 16 targets. [Inspect the recommendations,
citations and missed alternatives](../results/ai_native/phase5_20261221/review.html)
or [open the full library](#choose-a-dataset).

The [Phase 4 study](PHASE4.md) checks evidence retention on 94 earlier proposals
and compares single, repeated and targeted searches on ten new reactions.
[Inspect the sources and decisions](../results/ai_native/phase4_20261221/review.html)
or [keep your own experiments in Python](#keep-individual-experiments).

The [Phase 3 ranking study](PHASE3.md) compares three ways of pairing
independent searches on six new targets. [Inspect the merged shortlists](../results/ai_native/phase3_20261221/review.html)
to see which examples were kept, omitted or repeated.

The [Phase 2 evidence comparison](PHASE2.md) covers 48 fresh runs with
model knowledge alone, local precedents, live web search or both sources.
[Compare the conditions and citations side by side](../results/ai_native/phase2_20261221/review.html)
to see which choices have direct support and where transfer remains uncertain.

The [Phase 1 benchmark](PHASE1.md) follows 55 supported systems from
the frozen local reference through agent discovery and ranking.
[Inspect the reactions and citations](../results/ai_native/phase1_20261221/review.html)
or compare the independent repeat searches.

The [six difficult condition searches](HARD_CONDITIONS.md) show how to read
site-specific evidence, compare distinct catalyst systems and preserve
useful leads when no exact product is available.

## Test in the browser

From the repository root, start [Precedent Lab](web/README.md) with
`python -m precedent_poc.web` and open [127.0.0.1:8017](http://127.0.0.1:8017).
Use `--no-agent` for local search and source review without Codex.
To start with a specific snapshot, see [Choose a dataset](#choose-a-dataset).

Start a **New chat** and ask a question. Optional prompts for **Find
conditions**, **Plan a synthesis** and **Optimize a reaction** insert
editable text in the [same input](web/README.md#start-a-chat). Open
**Search precedents**, **Reagent library** or **HTE designer** from the
sidebar to work alongside the conversation. **Shortlist** in the header
holds saved sources for this chat.
Paste a reaction or compound SMILES on its own line and add a question
on another line. **Structure** opens the shared editor and example list.
Only sending a message starts a model call.

For [retrosynthesis tests](web/README.md#try-retrosynthesis), select a
target under **Structure** and click **Use structure**. Ask for routes
or check pasted steps locally. **Web search** is optional for each message.

Try **More examples → C35**. Choose **Compare** on two sources, then **Compare** at the
bottom of the panel. Switch site queries between selections to inspect different
local environments. **Original IDs** shows the identifiers of each component.
In the chat, choose a question or write your own.
After a follow-up, open **Shortlist → Evidence across answers** to compare
all retained sources. The [follow-up study](ACCUMULATION.md) shows what
changed in three fresh searches and a replay of earlier investigations.

## Choose a dataset

Run the command for your dataset from the repository root. Open
`http://127.0.0.1:<port>` using the port in the command. These commands use
existing SQLite snapshots.

```powershell
# Expanded conditions · 694,611 observations
python -m precedent_poc.web --database precedent_poc/data/expanded-conditions/precedents.sqlite --port 8019

# Patent route steps · 1,414,143 observations
python -m precedent_poc.web --database precedent_poc/data/patent-routes/precedents.sqlite --port 8020

# Full RDF literature library · 257,499 observations
python -m precedent_poc.web --database precedent_poc/data/full/precedents.sqlite --port 8018

# RDF literature sample · 100,000 observations
python -m precedent_poc.web --database precedent_poc/data/scale/precedents.sqlite --port 8017

# Original mixed pilot · 50,000 observations
python -m precedent_poc.web --database precedent_poc/data/precedents.sqlite --port 8021

# RDF literature samples · 35,000 or 10,000 observations
python -m precedent_poc.web --database precedent_poc/data/lit35/precedents.sqlite --port 8022
python -m precedent_poc.web --database precedent_poc/data/lit10/precedents.sqlite --port 8023
```

Without `--database`, the server opens the full literature library if present.
It then falls back to the 100,000-observation literature sample and the
50,000-observation mixed pilot, in that order.

The dataset button in the sidebar opens details for the active snapshot.
Dataset selection happens at server startup. To switch on the same port,
stop the server with Ctrl+C and restart it with the desired `--database`.
To keep multiple datasets open, run each command in its own terminal with a
different port.

To recover saved investigations, use the same browser profile, host, port,
and snapshot as before. Short references belong to one snapshot. Save
`row.observation_id` for cross-snapshot lookup.

## Full literature library

In Python, pass the path to the same read-only interface.

```python
from pathlib import Path
from precedent_poc import Database

with Database(Path("precedent_poc/data/full/precedents.sqlite")) as db:
    hits = db.reactions(formed_bond="C-N", broken_bond="C-Br")
    print(len(hits), hits.preview(3, compact=True))
```

To rebuild with the original local literature intermediate and verify every
prefix, use the [study commands](PHASE5.md#rebuild-and-check).

## Intermediate datasets

The expanded condition snapshot combines the full RDF literature baseline, all
39,546 HiTEA screening observations, all 343,249 cleaned USPTO condition observations, and
54,317 CbyD steps selected by the local structural disposition ledger. HiTEA
stores UV-area outcomes in `row.raw["outcomes"]`. CbyD preserves reported
outcomes and route references. The patent-route snapshot contains all
1,414,143 original USPTO route-step observations for separate search-scale tests.
Rows retain their source observations, including missing fields and warnings.

See [Choose a dataset](#choose-a-dataset) for the web launch commands. To
rebuild either snapshot from the local intermediate data, run its builder.

```powershell
python -m precedent_poc.checks.intermediate expanded-conditions --workers 6
python -m precedent_poc.checks.intermediate patent-routes --workers 6
```

Both builders freeze checksummed samples, resume cached graph analysis, and
publish only completed SQLite snapshots. In Python, filter each experiment by its
source when comparing evidence.

```python
from pathlib import Path
from precedent_poc import Database

with Database(Path("precedent_poc/data/expanded-conditions/precedents.sqlite")) as db:
    screening = db.reactions(source="hitea", formed_bond="C-N")
    reported = db.reactions(source="cbyd", formed_bond="C-N")
    patents = db.reactions(source="uspto_condition_reactions_cleaned", formed_bond="C-N")
```

## Python workspace

Open [the local database](data/precedents.sqlite) from a Python session in the
repository root. Run the code with the same environment as this repository.
The pilot needs RDKit, SQLite with JSON support, and the repository's
`reactive_taxonomy`. See the [evidence retention and reacting nitrogen study](RETENTION.md),
the [second-search comparison](REFINE.md),
the [35k versus 100k literature study](SCALE.md),
the [second-citation study](CITATIONS.md),
the [paired C–N trials](PAIRED.md), the
[site-query results and source reviews](FOLLOWUP.md) and the [original pilot](REPORT.md).

## Start with three calls

```python
from precedent_poc import Database

with Database() as db:
    cn = db.reactions(formed_bond="C-N", broken_bond="C-Br")
    hits = cn & db.substructure("Brc1ccccc1", side="reactant")
    print(hits)                   # only the count
    print(hits.preview(2, compact=True))  # short refs in this sample
    if hits:
        row = db.get(hits[0].ref)
        print(row.observation_id)  # full ID for exported evidence
        print(row.graph_status, row.ingredients)
        print(row.ingredient_names)  # optional local registry lookup
        print(row.reference)
```

Short refs work across Python sessions on the same snapshot. They bind the
row number to the sample checksum and observation ID. A changed sample needs
fresh refs. Keep the full ID when sharing evidence or comparing databases.

### Inspect one experiment

Keep the selection in Python. Print a few records, then open the source
context of an interesting example. This reference uses the full library.

```python
from pathlib import Path
from precedent_poc import Database

with Database(Path("precedent_poc/data/full/precedents.sqlite")) as db:
    row = db.get("r119289.7363a70f1f")
    print(row.conditions)          # ref, stages, component IDs, citation, warnings
    print(row.conditions.context)  # title, source annotations and notes
```

In this example, the source describes a silica-supported catalyst and a
packed-bed reactor. Those details matter when assessing transfer. Use
`row.conditions.ids` for one tuple of source identifiers per component.
The display joins IDs within a component with `/` and separates components
with `+`. A `?` flags a missing count or identifier. All listed components
are included, even on pooled records. Source annotations can be ambiguous.
Use `row.ingredient_names` for optional registry labels and `row.raw` for
identifier types, stage details and outcomes.

### Keep individual experiments

Use the database to search and filter. Keep only the observations you want to
compare in an [Experiments](experiments.py) collection. Its keys are short
references. Each value carries the source, locator and original evidence.

```python
from pathlib import Path
from precedent_poc import Database
from precedent_poc.experiments import Experiments

sample = Path("precedent_poc/data/scale/precedents.sqlite")
path = Path("results/ai_native/experiment_notes.json")
path.parent.mkdir(parents=True, exist_ok=True)
with Database(sample) as db:
    book = Experiments.load(path, db) if path.exists() else Experiments()
    ref = book.local(db, "r28996.7a90e12a1f")  # this 100k sample
    print(book.preview(3))
    print(book[ref].reaction, book[ref].center)
    print(book[ref].raw["conditions"])
    book.assign("Pd with PPh3", ref)
    book.save(path)
```

For a paper, call `book.report(source=url, locator=entry, evidence=observed)`
once per example. Optional fields are `reaction`, `center`, `conditions` and
`uncertainty`. Leave unknowns blank. Keep proposed changes in your own notes.
An identical transcription returns the same reference. A second reading can
have a different reference even when it describes the same experiment.

`book.assign(label, *refs)` adds to a tentative group. Inspect `book.groups`
or retrieve any full record with `book[ref]`. Group membership never transfers
conditions, outcomes or support between experiments. Preview uses registry
names where unambiguous. The local record keeps original labels and the graph.
Saved books contain public transcriptions and checked pointers to local records.
Reopening local evidence needs the same snapshot. Keep books under
`results/ai_native/` with the rest of the private investigation.

### Search by reacting site

For the [larger literature-only sample](data/scale/review.html), pass its
path explicitly. The default database still opens the mixed 50,000 rows.

```python
from pathlib import Path
from precedent_poc import Database

with Database(Path("precedent_poc/data/scale/precedents.sqlite")) as db:
    rows = db.reactions(formed_bond="C-N")
    hits = rows.at_site("[c:1]Cl.[NH2:2]c>>[c:1]-[NH:2]c")
    print(len(hits), hits.preview(3, compact=True))
```

Always give `db.substructure()` a side, either `side="reactant"` or
`side="product"`. The bromide could be elsewhere on the molecule. To constrain both reacting
atoms and the product bond together, use one mapped SMARTS query.

```python
with Database() as db:
    records = db.reactions(source="literature_reaction_dataset")
    found = records.at_site("[c:1]Br.[NH2:2]c>>[c:1]-[NH:2]c")
    print(len(found), found.preview(1))
```

Each reactant motif marks one atom. The two labels must be directly bonded in
the product motif. These labels belong to the query. The database uses the
record's graph to check the same newly formed bond in either orientation.
This operation covers intercomponent bond formation. It requires a resolved
graph and retained product endpoints. Combine nearby constraints in one query.
Two separate searches can match different edits in a multistep record.
Use [matched atoms and coverage](SITE_EVIDENCE.md) to check which atom reacted
or how much of a selection could be examined. These are optional inspections.
For a complementary precedent, constrain the feature you need. A product
`[NH:2]` requires one hydrogen on nitrogen. A product `[N:2]` leaves its
hydrogen count open. See the [C16 example](CITATIONS.md#which-pairs-failed-and-why).

For custom local features, pass an edit endpoint from the same observation to
`row.atom()`. It returns an RDKit atom in its original component. An endpoint
without a retained product correspondence can be absent.

```python
with Database() as db:
    row = db.reactions(formed_bond="C-N")[0]
    edit = next(e for e in row.graph.edits if e.edit_type == "formed"
                and e.atom_2 and {e.atom_1.element, e.atom_2.element} == {"C", "N"})
    ref = next(x for x in (edit.atom_1, edit.atom_2) if x.element == "C")
    print([a.GetSymbol() for a in row.atom(ref).GetNeighbors()])
```

## Keep large results in Python

```python
from collections import Counter
from precedent_poc import Database

with Database() as db:
    hits = db.substructure("c1ccccc1", side="reactant")
    counts = Counter(label for row in hits[:5000] for label in row.ingredients)
    print(len(hits), len(counts))
```

| Call or field                                                | Meaning                                                                                                                                                      |
| ------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `db.reactions()`                                           | All observations in reproducible sample order. Keyword filters intersect. No ranking or implicit result limit.                                               |
| `reactant=`, `product=`                                  | Exact single component SMILES, map-free, stereo and isotopes retained.                                                                                       |
| `formed_bond=`, `broken_bond=`                           | Unordered element pair such as `"C-N"` on a resolved graph. No bond order or site constraint.                                                              |
| `ingredient=`, `reference=`, `source=`                 | One recorded ingredient identifier, full citation string, or corpus ID. Case-sensitive. Ingredient whitespace is trimmed.                                    |
| `db.substructure(smarts, side="reactant")`                 | Required keyword `side` accepts `"reactant"` or `"product"`. Matches one component with RDKit chirality checks enabled.                                |
| `hits.at_site(smarts)`                                     | Match two reactant motifs and their retained product bond together.                                                                                          |
| `hits.site_matches(smarts)`                                | Iterate matching bonds with the observation, original edit, and both endpoint pairs in reactant query order.                                                 |
| `row.retained_bonds()`                                      | Inspect each new intercomponent bond once in graph edit order, including both retained product endpoints. Check the edit evidence and graph warnings. |
| `hits.site_coverage(smarts)`                               | Partition the current selection into `matched`, `unmatched`, `unresolved` and `out_of_scope`. Each remains a Python selection.                       |
| `hits[:k]`, `a & b`, `hits.filter(fn)`                 | Slice, intersect selections from this open database, or run ordinary Python.                                                                                 |
| `hits.preview(k)`                                          | Up to 20 display rows. The default is five. Set `compact=True` to replace `id` with `ref`. Ellipses indicate shortened text.                           |
| `db.get(row.ref)`, `db.get(row.observation_id)`          | Retrieve one observation by short sample reference or full stable ID.                                                                                        |
| `row.stage_count`                                          | Declared stage count or `None` if unknown. The preview shows this as `stages`. Multiple stages can pool reagents from different steps.                   |
| `row.ingredients`, `row.reference`                       | One display label per identified source component and the full reference when present.                                                                       |
| `row.ingredient_names`                                     | Optional readable labels using the installed `condition_registry`. Only a single CAS or SMILES with an unambiguous, warning-free resolution is relabelled. |
| `row.reaction_smiles`, `row.reactants`, `row.products` | Input string and fresh RDKit molecules in graph order, including any inferred copies identified in the graph.                                                |
| `row.graph`                                                | Typed edits, mapped or inferred correspondence, partner anchors, component indices and warnings.                                                             |
| `row.raw`                                                  | Fresh complete intermediate record. Inspect `["conditions"]`, `["outcomes"]`, `["source"]` or `["raw_fields"]` when needed.                          |

Selections hold integer keys locally. Iteration fetches up to 256 compact rows
per batch. The first SMARTS search loads the local RDKit library. Keep the
database open for related queries. Each instance remembers up to 16 recent
SMARTS and their matching molecule IDs across both sides. Entries above
256 KiB bypass the cache and still return every hit. Closing the database
releases the cache. Raw records
and full graphs load on request. Use selections inside the open database.
Only open trusted locally built database files.

### Reading uncertain evidence

- `ingestion_status` describes the source row. `graph_status` describes
  reconstruction. A resolved graph can still have inferred correspondence,
  incomplete conditions or an uncertain outcome. Read `row.graph.warnings`.
- `missing_sides` lists sides excluded from component lookup because the
  complete side could not be represented as concrete materials. An unresolved
  graph remains available by ID, literal fields and any indexable side.
- The sample keeps repeated screens and incomplete reports.
  A blank label, zero outcome, absent reference and unrecorded stage are
  different observations. Reference strings are not deduplicated publications.
- Ingredient labels can be CAS numbers, names or SMILES. All supplied component
  identifiers are searchable. Display names depend on the current registry
  and leave the search keys unchanged. One exact spelling can miss aliases. When identity
  matters, use the existing optional registry on the **typed** original values.

```python
from condition_registry import resolve_identifier

with Database() as db:
    example = db.reactions(ingredient="14221-01-3")[0]
    for component in example.raw["conditions"]["components"]:
        for item in component["identifiers"]:
            result = resolve_identifier(item["value"], identifier_type=item["identifier_type"])
            print(item["value"], result.status,
                  result.substance.canonical_name if result.substance else result.candidates)
```

Keep unresolved or conflicting identifiers visible. Component roles, stages and
experimental success require separate evidence. This pilot supplies observations.
It does not aggregate recipes, select a top five or route a production query.

## Rebuild or check

Run from the repository root in an environment with the local source files.
The ready database does not need the intermediate files, cache or production
release for queries. The sample and database are generated locally and ignored
by Git. Keep them private.

```powershell
python -m precedent_poc.sample
python -m precedent_poc.build --workers 4
python -m pytest -q precedent_poc/tests
```

To build the separate literature sample and compare it with the original
pilot, keep the first database and run the following in order. The panel
tests only local structure and evidence availability. Agent judgments are
recorded separately in the [scale study](SCALE.md).

```powershell
python -m precedent_poc.checks.scale panel
python -m precedent_poc.checks.scale build --workers 5
python -m precedent_poc.checks.scale_integrity
python -m precedent_poc.checks.scale_retrieval small
python -m precedent_poc.checks.scale_retrieval large
```

- `sample.py` selects 35,000 literature, 10,000 USPTO and 5,000 HiTEA
  observations by seeded ID hash from intermediate JSONL. It refuses to replace
  a different sample. The manifest records source paths, versions and hashes.
- `graphs.py` checkpoints one graph per exact input reaction string. The builder
  reuses compatible work and publishes the database after integrity checks.
  When upgrading chemistry or RDKit, preserve the old data folder separately
  and build a fresh snapshot. Old chemistry caches are rejected.
- `database.py` is the read-only interface. The chemistry remains in
  `reactive_taxonomy`. No application, recommendation pipeline or production
  index is imported for retrieval.

Optional evaluations are isolated under `checks/`. The comparison and archive
require the active processed release. The site check can run without a baseline
when the comparison files are absent.

```powershell
python -m precedent_poc.checks.baseline
python -m precedent_poc.checks.audit
python -m precedent_poc.checks.site_check
python -m precedent_poc.checks.partner_check
python -m precedent_poc.checks.record
```

The local `data/` folder holds the sample, graph cache, database, comparison,
aggregate reports, per-observation hit IDs and the scientific workspace archive.
The pilot is a development experiment. A production change still requires the
repository's independent chemistry review and untouched evaluation.
