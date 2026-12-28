# Which single-step disconnection has the closest experimental support?

The [compact template and site scope study](SCOPE.md) extends this benchmark
with duplicate consolidation, transfer checks and a separate replication panel.

[Study plan](PLAN.md) · [Results and limitations](RESULTS.md) ·
[Study dashboard](../results/ai_native/retro_poc_single_20261228/index.html) ·
[Review the literature and patent cases](../results/ai_native/retro_poc_single_20261228/main/review.html) ·
[Review the Chemistry by Design replay](../results/ai_native/retro_poc_single_20261228/hard/review.html)

This development pilot asks whether inspecting the source reactions behind
an executable template helps **select** precursors. It reuses the existing
`core_retrosynthesis` graph search, release catalogs and forward checks.
Production search order, release data and Precedent Lab stay unchanged.
Run commands from the repository root in the project Python environment.
The review pages and source data are local artifacts.

## Inspect one template

```powershell
$tid = 'GRT3:022314d5f1dede31fa7e27815e97b240565d1902aa5c64122c922deda30af732'
python -m retro_poc support $tid --limit 3
```

This command reads the **active release**. Its support database must be
beside `operator_library_v3.json.gz`. The preview is ordered by reaction ID.
Use `--training $run` for the bindings in a specific study. The reader never
falls back to the full database if a requested subset is missing.

```python
from retro_poc import TemplateSupport

template_id = "GRT3:022314d5f1dede31fa7e27815e97b240565d1902aa5c64122c922deda30af732"
db = TemplateSupport()
links = db.links(template_id)
for record in db.records(template_id):
    print(record.reaction_id, record.status, record.citation, record.outcomes)
    if record.observation_id:
        raw = db.catalog.observation(record.observation_id)
```

The build may use an observation key for a missing publication. Check
`reference_id` and the citation before counting references. Multiple rows
can describe the same substrates under different conditions, including
unsuccessful measurements. Missing IDs and collisions stay unresolved.

## Try a target on the training subset

```powershell
$run = 'results/ai_native/retro_poc_single_20261228/main'
python -m retro_poc suggest $run 'CC(=O)Nc1ccc(Cl)cc1'
```

The example is a positive control with an exact observation. The JSON
includes the original position, validation, input counts, linked and
comparable observations, the best structural match and its reported outcome.
Use `same_structures` to distinguish a match to the contributing structures
from an analogue. Any change in conditions, selectivity or material form
requires a separate check. One reported match does not establish a yield
for the query. A score of one can occur for different molecules with
the same fingerprint.

For a proposed ring closure in particular, inspect `count_mismatch`. The
same template can apply to a connected precursor even when all its
examples use two separate molecules. The tool flags such a transfer and
preserves the original slot without a paired comparison.

## Reproduce the main study

Use a **new folder**. A complete local release needs the literature and
USPTO operator shards, their manifests and admission ledgers, plus the
matched evidence catalog. The training fold uses the historical
configuration pinned in those manifests. The evaluation uses the current
graph checks. Generated data remain under ignored `results/ai_native/`.

```powershell
$study = 'results/ai_native/my_retro_study'
python -m chem_coworker.scientific_workspace init $study --objective 'Evaluate single-step selection' --artifacts examples/ai_native/artifacts.local.example.json
$run = "$study/main"
python -m retro_poc prepare $run
python -m retro_poc audit $run
python -m retro_poc generate $run --workers 4
python -m retro_poc compare $run
python -m retro_poc report $run
```

Generation can resume with the same configuration. It runs on product
structures only. The assay audit and generation are independent after
preparation. Keep the study inputs unchanged. Rebuild in a new directory
after changing source data, chemistry definitions or search code. Check
the study artifacts before interpreting a comparison.

| File | Purpose |
|---|---|
| `inputs.json`, `freeze.json` | Selected shards, sample rules, exclusions and hashes |
| `support.sqlite3`, `evidence.json` | Training-only links and contributing structures |
| `assays.json`, `assay_audit.json` | Source IDs, measurement types, transfer flags and citation text |
| `targets.json`, `cases.json`, `search.json` | Frozen targets, reported labels, original candidate lists and search cost |
| `comparison.json`, `summary.json` | Zero-based candidate permutations, one-based reported ranks, evidence and paired tests |
| `review.html` | Offline molecule drawings for changed first choices and component-count mismatches |

The supplementary CbyD replay uses an existing local validation study,
its original top ten and its separately verified production support.
Run `python -m retro_poc compare <replay-folder> --replay` only with its
audited `cases.json`, `evidence_mapped.json` and `mapping_audit.json`.
Keep the datasets separate. Loading the global release or searching
`precedent_poc` during the main benchmark could reveal held-out examples.

## Can an earlier example change what enters the list?

The additional search is exploratory. For each template, it can append
one training example when its product is more similar to the target than
all stored representatives. It requires the original full mapped context
from the training shards. Rows that required reconstruction in the main
study are excluded from this extra pool. A closer example may affect
retrieval, precursor scoring, context and witness checks. Both searches
use the same graph engine, limits and product queries.

```powershell
python -m retro_poc expand $run --workers 4
python -m retro_poc expanded-results $run
```

In `expanded/summary.json`, `original` is the frozen reference order,
`late` reorders only that list, `early` changes the examples available
during search, and `both` applies the late sort to that new list.

## Masked review

`python -m retro_poc packets $run` writes two randomized choice packets.
Each reviewer should receive only their own packet and the same instructions.
Choose one lowercase option per case. Write a JSON mapping such as
`{"Q01":"a","Q02":"c"}` in `reviewers/answers_A.json` or
`reviewers/answers_B.json`. Run `python -m retro_poc grade $run`.
The key and the other review must remain hidden until both are complete.
This small exercise conditions on the reported answer being available.
Use it to study decision changes, separate from the benchmark on all targets.

On the 320-target panel, `packets $run --repeat` prepares three further
blocks of up to 23 cases per source after the initial 12 per source.
Use fresh reviewers for each block. Once their files are in the matching
`repeat_1`, `repeat_2` and `repeat_3` directories, run
`python -m retro_poc grade $run --repeat`. This checks for repeated
targets and reports the follow-up separately.

Run `python -m pytest -q tests/retro_poc` for the offline controls.
