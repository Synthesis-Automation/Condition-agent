# Design Principles for AI-Native Scientific Software

*An expanded guide for scientific software developers, with examples from RDKit, reaction precedents, retrosynthesis, and ChemRoboX.*

> **Let the agent direct the investigation. Make each scientific operation predictable, inspectable, and reproducible.**

A chemist asks whether an oxygen substituent near an aryl bromide affects a reaction. A screening program might return a list of matching molecules. Then the chemist asks a harder question. *In a molecule with two C–Br bonds, which one has oxygen nearby, and which one reacted?*

The second question exposes a design choice. If the software preserves the matched atoms, the agent can investigate individual reaction sites. If it returns only a yes/no label for each molecule, the agent has to reconstruct the evidence or ask a developer for a new feature.

**AI-native scientific software gives an agent the means to ask the next question.** A useful package can support investigations its developers never anticipated.

## 1. Who controls the investigation?

A capable agent can write code, compare methods, design controls, and revise a hypothesis. The developer defines what an operation means, what evidence it returns, and which constraints it enforces.

| Responsibility         | Who owns it                       | Example                                                                                                         |
| ---------------------- | --------------------------------- | --------------------------------------------------------------------------------------------------------------- |
| Scientific objective   | Scientist                         | Define the outcome, acceptance criteria, resource budget, and scope of authorized work.                         |
| Investigation strategy | Agent, under scientific oversight | Choose a structural query, test counterexamples, and decide which observation would distinguish two hypotheses. |
| Computational methods  | Scientific package                | Define matching semantics, expose parameters, and return the evidence behind each result.                       |
| Physical execution     | Validated laboratory controller   | Check resources, enforce operating limits, verify actions, and record deviations.                               |

A proven workflow can save time. Its individual scientific operations should remain accessible so the agent can examine assumptions, replace a method, or pursue an unexpected observation. Mandatory safety procedures remain in force regardless of the route the agent chooses.

## 2. Eight foundational characteristics illustrated by RDKit

RDKit predates modern AI agents. It makes chemistry programmable in a language that both agents and human scientists can use.

| Characteristic                   | What it enables                                               | RDKit example                                                                                         |
| -------------------------------- | ------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------- |
| **Simple entry point**     | Start with one known case and obtain a useful result quickly. | `Chem.MolFromSmiles("CCO")` creates a molecule for immediate inspection.                            |
| **Meaningful objects**     | Express questions in scientific terms.                        | Molecules contain atoms, bonds, and conformers that can be examined individually.                     |
| **Composability**          | Combine small operations to answer a new question.            | Find a C–Br bond, inspect neighboring atoms, then measure distances in selected conformers.          |
| **Inspectability**         | Trace a conclusion to the evidence that produced it.          | `GetSubstructMatches()` returns the indices of matched atoms in query order.                        |
| **Programmability**        | Invent a descriptor or algorithm during the investigation.    | Use Python dictionaries and sets to group structural matches by reaction site.                        |
| **Fast feedback**          | Detect a bad assumption before scaling up.                    | Test a SMARTS pattern on ortho and para isomers before searching 10,000 structures.                   |
| **Familiar conventions**   | Reuse existing programming knowledge and examples.            | Use Python functions, iteration, indexing, and standard chemical representations such as SMILES.      |
| **Deterministic behavior** | Compare results after deliberately changing one factor.       | Repeat a graph query on the same molecular representation with the same options and software version. |

These properties reinforce one another. A fast yes/no search is useful. A fast search that also exposes matched atom indices lets the investigator build a new analysis without modifying the search engine.

## 3. Eleven additional characteristics for scientific APIs

The following properties are design goals for a new package. They also provide a way to evaluate where an existing package needs better interfaces or documentation.

### 3.1 Give the investigator room to change methods

| Characteristic                           | Design implication                                                                                          | Practical test                                                                                       |
| ---------------------------------------- | ----------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------- |
| **Orthogonality**                  | Keep independent choices separate. Reading a result should have no unrelated side effects.                  | Can the agent change a scoring function without regenerating conformers or repeating an experiment?  |
| **Multiple levels of abstraction** | Offer convenient workflows and access to their component operations.                                        | Can the agent use a standard conformer workflow, then replace only its ranking step?                 |
| **Discoverability**                | Expose signatures, available methods, parameter definitions, units, and short examples at the point of use. | Can a new agent find out how stereochemistry is handled without reading the implementation?          |
| **Interoperability**               | Support standard formats and preserve identity when data moves between tools.                               | After an export and reimport, can the agent verify charge, stereochemistry, and atom correspondence? |

Orthogonality and composability address different questions. Composability asks whether operations fit together. Orthogonality asks whether one operation can change without disturbing the others.

### 3.2 Make results understandable and open to challenge

| Characteristic                            | Design implication                                                                                 | Practical test                                                                                                  |
| ----------------------------------------- | -------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------- |
| **Explicit scientific assumptions** | Document defaults, units, approximations, and limits of applicability.                             | Does a reported similarity score identify the fingerprint, metric, and preprocessing choices?                   |
| **Informative failure**             | Distinguish invalid inputs, missing evidence, unsupported operations, and valid negative findings. | Can the agent tell that a structure failed to parse rather than concluding that it contained no matches?        |
| **Minimal hidden state**            | Expose mutations, active settings, and dependencies on prior operations.                           | Can the agent tell whether standardization changed the original molecule or returned a copy?                    |
| **Machine-readable output**         | Return structured values with identifiers, units, status, and links to supporting evidence.        | Can a script compare 1,000 results without parsing prose or reading plots?                                      |
| **Provenance**                      | Link each derived result to its inputs, transformations, versions, and raw records.                | Can a reviewer trace one recovery value to the original sample, balance reading, and assay record?              |
| **Independent verification**        | Preserve enough evidence to challenge a result through another method.                             | Can the investigator check a SMARTS query by traversing the molecular graph or reviewing hand-labeled controls? |

A repeat calculation can expose instability. An independent check can expose a shared misconception. Both are useful, and they answer different questions.

### 3.3 Make the cost of exploration visible

**Resource awareness** lets the agent judge which experiment is worth doing next. Expose relevant estimates before execution and actual consumption afterwards. A computational package might report the number of conformers, expected runtime, and memory use. A laboratory API might report sample consumption, instrument time, available positions, and shared temperature control.

Consider a choice between reanalyzing stored images and repeating a crystallization. An agent that knows the images exist, can inspect their quality, and knows how much sample remains can choose intelligently. The software should make those facts easy to obtain.

**Keep large results in Python.** A count and a short preview can be enough to decide what to inspect next. In the [precedent pilot](../../precedent_poc/ACCUMULATION.md#what-goes-into-the-prompt), increasing the collection from zero to 5,000 earlier citations added three characters to a fixed prompt. Only the count changed. The agent could still retrieve any record by ID. Recent messages and results the agent prints still consume context.

## 4. Worked RDKit example — inventing a site-level descriptor

Suppose a collection contains substituted bromobenzenes, including compounds with several bromines. The investigator wants to count how many of the two ortho positions next to **each C–Br bond** bear a directly attached oxygen.

The distinction between molecules and sites matters. One molecule can contain a C–Br site with an ortho oxygen and a second site without one. It can also contain one bromine flanked by two oxygen substituents.

Run the examples from the repository root. This project compiles SMARTS through its [shared cache](../../reactive_taxonomy/chemistry/smarts_cache.py). Treat the returned RDKit query molecules as read-only.

```python
from rdkit import Chem
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

SITE = "[Br]-[c]"
NEAR_OXYGEN = "[Br]-[c]:[c]-[O]"

def ortho_oxygen_sites(smiles: str) -> dict[tuple[int, int], set[tuple[int, int]]]:
    """Map each C–Br site to the ortho carbon and oxygen pairs beside it."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")

    # Start with every site so that sites with zero hits are retained.
    site = compile_smarts(SITE, validate=True)
    near_oxygen = compile_smarts(NEAR_OXYGEN, validate=True)
    evidence = {pair: set() for pair in mol.GetSubstructMatches(site)}
    for br, ipso, ortho, oxygen in mol.GetSubstructMatches(near_oxygen):
        evidence[(br, ipso)].add((ortho, oxygen))
    return evidence

def counts(smiles: str) -> list[int]:
    """Summarize the sites for comparison with the controls."""
    return sorted(len(hits) for hits in ortho_oxygen_sites(smiles).values())

assert counts("COc1ccccc1Br") == [1]        # ortho
assert counts("COc1ccc(Br)cc1") == [0]      # para
assert counts("COc1cccc(OC)c1Br") == [2]    # both ortho positions
assert counts("COc1c(Br)cc(Br)cc1") == [0, 1]
assert counts("COc1ccccc1") == []           # no C-Br site
```

The most consequential line initializes every site before searching for oxygen. It preserves the difference between **no C–Br bond** (`[]`) and **a C–Br bond with no ortho oxygen** (`[0]`). Losing that distinction could bias the comparison group.

For the dibromide `COc1c(Br)cc(Br)cc1`, the function returns the following evidence. Indices start at zero.

| C–Br site (Br, ipso carbon) | Matched pair (ortho carbon, oxygen) | Count |
| ---------------------------- | ----------------------------------- | ----: |
| `(4, 3)`                   | `(2, 1)`                          |     1 |
| `(7, 6)`                   | None                                |     0 |

A molecule-level screen would classify this compound as a hit. A site-level comparison puts one bond in each group. To establish which bond reacted, the agent still needs product evidence and a reliable mapping between reactant and product atoms. Local atom indices alone do not survive arbitrary renumbering.

**Scope of the descriptor.** This example assumes a collection of simple substituted bromobenzenes. The SMARTS pattern tests local connectivity and does not enforce that collection boundary. Extend the controls before applying it to fused rings or heteroarenes. A nearby oxygen is a structural observation. Whether it coordinates a metal, changes steric accessibility, or affects selectivity remains an experimental question.

### Which nitrogen formed both bonds?

In a vinylpyridazine annulation, the same amine nitrogen bonds to an aromatic carbon and the terminal vinyl carbon. Intersecting two lists of matching reactions only establishes that each record contains both edits. In this [synthetic control](../../precedent_poc/tests/test_site_matches.py), methylamine and ethylamine each form one C–N bond. Both nitrogens have atom index zero within their respective components. Both queries below match, yet the product has no new ring.

```text
C=Cc1cc(Cl)nnc1Cl.NC.NCC>>CNCCc1cc(Cl)nnc1NCC
```

The [pilot](../../precedent_poc/README.md) exposes the observation, the matched edit and its endpoints. Both queries put nitrogen first. The map labels orient each query independently. To check for a shared nitrogen, compare the actual atom references on both sides within the same observation.

```python
from precedent_poc import Database, Selection

aryl = "[NH2:1].[c:2]Cl>>[N:1][c:2]"
vinyl = "[NH2:1].[CH2:2]=C>>[N:1][CH2:2]"

def nitrogen_sites(rows: Selection, smarts: str) -> set[tuple]:
    """Keep the original nitrogen and its corresponding product atom."""
    return {
        (m.observation.observation_id, m.reactant_atoms[0], m.product_atoms[0])
        for m in rows.site_matches(smarts)
    }

with Database("precedent_poc/data/scale/precedents.sqlite") as db:
    rows = db.reactions(reactant="C=Cc1cc(Cl)nnc1Cl")
    shared = nitrogen_sites(rows, aryl) & nitrogen_sites(rows, vinyl)
    print(len(shared))  # 7 on the 100,000-observation literature sample
    coverage = rows.site_coverage(aryl)
    print(coverage.total, len(coverage.unresolved))  # 7 0
```

The shared nitrogen is one check. The agent can inspect `m.edit`, examine neighbors with `m.observation.atom(m.reactant_atoms[0])`, and check the product ring, bond order changes and mapping warnings. This leaves local descriptors open to the investigator.

**Report what could be checked.** The optional coverage audit separates matched, unmatched, unresolved and out-of-scope observations within the current selection. This operation checks newly formed bonds joining distinct reactants with both endpoints retained. An intramolecular closure alone falls outside its scope.

All seven selected records had resolved graphs. Across the [whole sample](../../precedent_poc/RETENTION.md), 29,435 observations shared 26,617 distinct reaction strings with unresolved graphs. To measure that gap, start before filtering by bond edits. An invalid query, a checked site with no match, an unknown yield and a reported unsuccessful experiment each warrant a different conclusion. An empty literature search alone cannot establish experimental failure.

## 5. Determinism, reproducibility, and scientific validity

Determinism is particularly useful in an adaptive investigation. When the agent changes one parameter, it needs to know which part of the result can reasonably be attributed to that change.

Consider two molecules with opposite configurations at one stereocenter.

```python
from rdkit import Chem

mol = Chem.MolFromSmiles("C[C@H](F)Cl")
query = Chem.MolFromSmiles("C[C@@H](F)Cl")

assert mol.HasSubstructMatch(query)
assert not mol.HasSubstructMatch(query, useChirality=True)

unspecified = Chem.MolFromSmiles("CC(F)Cl")
assert mol.HasSubstructMatch(unspecified, useChirality=True)
assert not unspecified.HasSubstructMatch(mol, useChirality=True)
```

Both answers are reproducible. RDKit ignores stereochemistry in the default substructure search. The first call is appropriate for a connectivity screen. The second distinguishes these two specified configurations. A further control is necessary if the dataset contains unspecified stereocenters, because an unspecified query can still match a specified center when chirality matching is enabled.

A scientific API should support three distinct checks.

| Question                                | What the software should preserve                                                                                                                |
| --------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------ |
| Can I repeat the computation?           | Inputs, representation, parameters, dependencies, and software versions. For stochastic methods, include the random seed and execution settings. |
| Is the result robust?                   | Alternative seeds, sensitivity to assumptions, measurement uncertainty, and independent repeats.                                                 |
| Does it answer the scientific question? | Definitions, positive and negative controls, independent evidence, and known limitations.                                                        |

For conformer generation, a fixed seed helps reproduce a particular search. Varying the seed helps assess whether the conclusion depends on the conformers sampled. For physical experiments, reproducibility means agreement within justified uncertainty. A controller can reproduce a procedure while the observed outcome still varies.

### What does a precedent support?

In the [annulation comparison](../../precedent_poc/ACCUMULATION.md#three-fresh-searches-on-the-100k-literature-sample), the 81% example supported both bond formations. The 95% example supported substitution alone. The extra bond made the first source more relevant to ring closure. Keep three questions separate.

| Question                     | Evidence to preserve                                                                                                                          |
| ---------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------- |
| What did the source report?  | Original structures, ingredient names and identifiers, step assignments, outcome and citation. Preserve missing fields and ambiguous aliases. |
| What does the graph support? | Both C–N bonds, the alkene change and the retained substituents. Identify inferred atom correspondence and any conflicts.                    |
| What might transfer?         | Explain which conditions could apply to a new substrate, which nearby groups differ and what remains untested.                                |

A second source can add evidence for ester tolerance while giving weaker support for the reacting amine. In [Precedent Lab](../../precedent_poc/web/README.md#keep-discoveries-across-searches), the agent can explain this with `evidence.keep(new, why, complements=old)`. A stronger source can instead be proposed with `replaces=old`. Both records remain available. Combining ingredients from separate papers creates a new proposal.

In [24 archived follow-ups](../../precedent_poc/ACCUMULATION.md#how-much-evidence-could-an-edit-discard), keeping earlier sources left 45 supported choices available across attempts, compared with 39 after accepting all edits. This measures evidence available for review. It does not establish better final selections or experimental outcomes.

### What can the agent learn beyond the local dataset?

In the [six-target study](../../precedent_poc/HARD_CONDITIONS.md#what-the-counts-conceal), two questions used the same starting materials, 2,4-dichloropyrimidine and 4-hydroxypiperidine. Four single-stage records from two papers showed C4 substitution on analogues while preserving the other chloride and a free ring alcohol. No comparable C2 example emerged. A useful question for a wider search is **which conditions favor C2 substitution while C4–Cl is still present?**

| Resource                          | What it contributes                                                                                                      | What to keep                                                                                                 |
| --------------------------------- | ------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------ |
| Local precedent database          | Search both reacting partners, compare nearby groups and inspect competing products with Python and RDKit.               | Snapshot, record ID, matched edit, original conditions and uncertainties.                                    |
| Web search and primary literature | Locate examples outside the snapshot or check a pooled record against a scheme, procedure or supporting information.     | DOI or URL, page or example number, and the precise claim the source supports. A search snippet is a lead.   |
| Model knowledge                   | Suggest alternative activation chemistry, recognize a selectivity risk or propose a search term that the database lacks. | The hypothesis, its rationale and what would confirm or weaken it. A remembered citation needs verification. |

A paper showing C2 substitution **after** replacement of C4–Cl supports C2 reactivity. It leaves the competition between the two chlorides unresolved. If the same experiment appears in the database and the paper, link the two records and count one experiment.

The [local Python interface](../../precedent_poc/README.md#keep-large-results-in-python) can stay small. The agent can combine `db.reactions()`, `db.substructure()`, `hits.at_site()`, `hits.site_matches()`, `hits.site_coverage()` and `db.get()` with custom RDKit analysis. Let the agent decide when to consult ordinary web search or a paper reader. Leave large results in Python. Show the chemist **what was reported, what might transfer and what remains uncertain**, with a source for each reported observation. The same evidence can inform a retrosynthetic disconnection or a feasibility assessment.

## 6. How much guidance should an agent receive?

**Make scientific knowledge easy to obtain. Give the agent discretion over how to use it.** A detailed method description can increase autonomy because it tells the investigator when to depart from a default.

| Provide in depth                                                                          | Offer as reusable options                                                                    | Enforce independently                                                                                        |
| ----------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------ |
| Scientific definitions, assumptions, examples, failure modes, and measurement uncertainty | Starting workflows, search strategies, optimization algorithms, and suggested decision trees | Access permissions, approved operating limits, mandatory procedures, resource ceilings, and record integrity |

A useful instruction explains that a block has one temperature controller shared by all vials. That fact lets the agent design a feasible comparison. A rule requiring every recrystallization study to screen solvents in a fixed order would settle a scientific decision before the agent sees the evidence.

### What the Freehand study contributes

In one controlled comparison on Agents’ Last Exam, the Freehand authors restored the Codex prompt and specialized tools together. With the same model, the mean score fell from 67.5% to 63.7% and estimated cost rose from $2.06 to $3.44 per task. The [score comparison in Appendix G](https://arxiv.org/html/2612.02442v2) had an unadjusted *p* of 0.016 and a Holm-adjusted *p* of 0.064 across four tests. Three less capable models performed better with their usual harnesses on a separate terminal benchmark.

The experiment changed prompts and tools together. It cannot isolate the effect of either one, and it did not test chemistry APIs. The useful engineering question is narrower. **Which decisions benefit from a preset, and which improve when the agent can use evidence from the current task?** Test both configurations on representative scientific problems.

In the [pilot comparison](../../precedent_poc/SITE_EVIDENCE.md#development-checks), agents examined where nitrogen attached to 2,4-dichloropyrimidine and whether 4-aminophenol gained a carbonyl substituent on nitrogen or oxygen. Both the short brief and the brief with a suggested procedure led to the same correct record assignments. One agent used a single query covering both possible atoms. For these tasks the extra procedure was optional. Two questions provide little evidence about performance on other tasks.

## 7. Documentation is part of the interface

RDKit's public examples help an investigator recognize familiar patterns and adapt them. Prior exposure during model training may contribute to this fluency, although the size of that contribution is difficult to establish. Developers can directly improve what an unfamiliar agent discovers at runtime.

For each important operation, publish a small executable example, one counterexample, and the expected output. Put consequential defaults next to the function signature or in its docstring. Link longer explanations, reference data, and validation tests so the agent can retrieve them when relevant.

For example, documentation for a substructure search should show a positive match, a valid negative match, an invalid input, and a stereochemical edge case. Those examples can double as regression tests when a package changes. They also let the agent check whether its own interpretation agrees with the installed version.

## 8. Applying the principles to retrosynthesis

A route planner can offer a high-level search while exposing each proposed disconnection, the matched atoms, the supporting precedent, and the ranking criteria. This lets the agent investigate a weak step without rerunning the entire search.

Return to the dibromide in Section 4. A reaction template might match both C–Br sites. The investigator needs to know whether the proposed transformation occurs at the desired site. The API should let the agent retrieve site-specific precedents, inspect mapped products, compare substrate differences, and flag unresolved selectivity.

A template match establishes that a structural rule applies. A precedent records a reported outcome for a particular substrate. The mapping relates the recorded structures and may be inferred. A selectivity prediction for a new substrate remains a hypothesis. Keeping these evidence types separate makes templates useful even when the agent chooses a different search strategy.

The [precursor example](../../precedent_poc/checks/retro_evidence.py) traces a particular product bond back to the reported reactants. Check each material separately, preserving its exact form and the source of each match. A [supplier listing or local stock-list entry](materials.md#read-the-evidence-by-source) leaves current availability and usable quantity to be confirmed. A missing index leaves the lookup unresolved.

## 9. Applying the principles to ChemRoboX

In a programmable laboratory, sample identity plays a role similar to atom identity in molecular software. After a separation, an investigator may want to follow either fraction. A proposed ChemRoboX planning API could express filtration as a single operation.

```python
# Illustrative plan construction. No hardware commands are issued.
cake, liquor = plan.filter()
plan.dry(cake, method="dry-v1")
plan.weigh(cake)
plan.assay(cake, method="mass-fraction-v1")
plan.measure_volume(liquor)
plan.assay(liquor, method="concentration-v1")
```

Both fractions retain a link to their parent vial. The agent can calculate recovery, inspect material left in solution, and investigate unaccounted losses. The procedure can evolve without changing the filtration implementation.

### How an observation changes the next experiment

In this **synthetic recrystallization example**, the goal is at least 98% target by mass in the dry cake and at least 75% recovery. Each vial starts with 20 mg of feed at 90% assay, or 18 mg of target.

| Run            | Solvent delivered | Dry cake | Cake assay | Target in mother liquor | Target recovery |
| -------------- | ----------------: | -------: | ---------: | ----------------------: | --------------: |
| Initial screen |           499 µL |  12.0 mg |      99.0% |                 5.40 mg |           66.0% |
| Repeat control |           501 µL |  12.2 mg |      99.0% |                 5.28 mg |           67.1% |
| Lower volume   |           399 µL |  14.4 mg |      98.5% |                 3.00 mg |           78.8% |

All three vials looked clear when warm and showed particles after cooling. The images alone offered little basis for choosing among them.

In the initial screen, the cake contained 12.0 × 0.990 = 11.88 mg of target. Dividing by 18 mg gives 66.0% recovery. The measured mother liquor contained another 5.40 mg, leaving 0.72 mg unaccounted for. The agent therefore tested whether using less solvent would improve recovery while preserving the cake assay.

The lower-volume trial exceeded the repeat control by 11.7 percentage points in recovery and met the assay target. This is a reason to repeat the comparison with vial positions exchanged. A single pair cannot establish a robust optimum.

**A different observation should be able to change the decision.** If the mother liquor had contained very little target and the mass balance still showed a large deficit, checking transfer losses or the assay would deserve priority. A hard-coded rule to reduce solvent whenever recovery is low would miss that distinction.

The controller and the agent have different feedback responsibilities. Within a run, OpenWoRX should verify delivery and reconcile uncertain actions before any retry. Between runs, the agent should use the measured record to propose a new comparison. Keeping these responsibilities separate allows the scientific strategy to evolve while physical operations remain controlled.

## 10. How to evaluate an AI-native scientific package

Give an agent a task that the developers did not use when designing the API. For ChemRoboX, ask whether the timing of visible particle formation predicts later filterability. Supply time-stamped images, filtration measurements, and run metadata. Let the agent choose its analysis and reserve independent runs for evaluation.

Review the investigation against five questions.

1. **Discovery.** Could the agent find the relevant observations, units, and limitations without private instructions from the developer?
2. **Extension.** Could it define a new measurement, such as time to persistent particle appearance, using the existing interface?
3. **Error detection.** Did it distinguish a missing image from a clear vial and an incomplete filtration record from a slow filtration?
4. **Verification.** Could another scientist trace the conclusion to the source records, reproduce the analysis, and test it on held-out runs?
5. **Efficiency.** How much sample, computation, instrument time, developer intervention, and human supervision did the investigation require?

Compare the same model and data with a prescribed workflow and with open access to the underlying operations. Score scientific correctness and the quality of the evidence first. A less expensive investigation that quietly drops failed observations is a poor result.

For [condition recommendation](AA_AI_Native_Condition_Recommendation_Interface.md), vary the guidance while keeping the tools, model, data and budget fixed. Have reviewers blind to the guidance assess the complete transformation, both reacting partners, assignment of conditions to the step, and whether the papers provide independent evidence. Count distinct supported catalyst, ligand or activation systems separately from citations and minor solvent variants. When the request allows up to five systems, one well-supported choice may be the right answer. In the [secondary citation study](../../precedent_poc/CITATIONS.md), six extra citations added useful context without increasing the number of supported systems.

### First measure discovery on a fixed dataset

**How much of the available evidence did the agent find and use?** A shortlist of two systems could exhaust the available support or miss several strong alternatives. Diagnose the difference before expanding the corpus.

| Question                                       | How to investigate a miss                                                                                                                                 |
| ---------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Does the snapshot contain qualifying evidence? | Check the original records independently. Keep unresolved cases separate from verified nonmatches.                                                        |
| Did processing preserve it?                    | Check for missing components, unresolved atom correspondence or ambiguous ingredient identities in the converted records.                                 |
| Can the tools retrieve it?                     | Compare indexed results with direct graph traversal by record ID and bond endpoints. Check the index and query semantics for each discrepancy.            |
| Did the agent discover it?                     | Track which records the agent identified as relevant and why. A Python selection of 5,000 rows tells us only how many records were returned.              |
| Did it reach the shortlist?                    | Compare the evidence examined with the original ranked choices. Look for useful alternatives displaced by repetitive conditions or unsupported transfers. |

The [recursive SMARTS correction](../../precedent_poc/HARD_CONDITIONS.md#search-correction) illustrates why the distinction matters. One query missed 510 records. Correcting it restored those hits, yet the six agents’ saved searches produced identical selections. A retrieval fix and an improvement in recommendations require separate tests.

A [targeted graph retry](../../precedent_poc/HARD_CONDITIONS.md#can-we-recover-unresolved-graphs) resolved 184 more observations in an offline test. Only two matched the six local queries and both pooled two stages. Keep the original benchmark fixed and measure how many additional systems survive source and step review.

For a local benchmark, freeze the snapshot, targets and eligibility rules. Include rare catalysts among common variants, competing sites, nearby groups, uncertain identities, pooled stages and cases with no qualifying evidence. Have independent reviewers establish the supported systems per target before seeing the agents’ answers. Let agents choose their own search strategy.

- **Discovery recall.** Measure the fraction of reference systems the agent identified with qualifying evidence before limiting the answer to five. Finding two of two gives 100% recall. Finding two of eight gives 25%. If the reference set is incomplete, report recovery of known examples and review new discoveries separately.
- **Evidence precision.** Of the final choices the agent described as literature-backed, what fraction passed source, site and step review?
- **Diversity.** Count distinct supported catalyst and ligand combinations or activation methods in the final list. Group minor variations within each target.
- **Uncertainty.** When no evidence qualifies, score whether the agent explained the gap, distinguished hypotheses from observations and avoided unsupported claims. Leave ratios with zero denominators undefined.
- **Efficiency.** Record time to the first verified example, total elapsed time, tool calls and tokens.

The [Phase 1 development benchmark](../../precedent_poc/PHASE1.md) applied this design to six new questions on the 100,000-observation snapshot. A separate graph traversal agreed with every indexed site match. On replay, the agents’ site selections contained examples of all 55 reference systems counted across targets. The agents identified 24 with qualifying citations before ranking. Their shortlists contained 16 distinct supported choices, the maximum under the five-per-question limit. Two questions had no qualifying evidence.

On the aryl C–N question, two independent runs identified seven and twenty systems yet shared the same first four choices. This makes discovery breadth and the relevance of the retained citations worth measuring separately. Only one qualifying record in the entire panel matched all of the extra local features checked for its target. The study used AI reviewers and measured support in recorded analogues.

### Then compare access to evidence

The [Phase 2 comparison](../../precedent_poc/PHASE2.md) used six new target products, two fresh sessions per target and four access settings. Each session requested the same model and reasoning effort with Python, RDKit, a common question, time target and answer limit. Measure actual usage because the evidence channels have different costs.

| Arm | Evidence access                    | Question                                                                    |
| --- | ---------------------------------- | --------------------------------------------------------------------------- |
| A   | Model knowledge alone              | Which proposals can the model generate unaided?                             |
| B   | A plus the frozen local database   | Which proposals gain structural support, and which change after inspection? |
| C   | A plus web search and paper access | Which examples does an independent literature search find?                  |
| D   | A plus both sources                | Which gaps close when the agent can inspect both records and publications?  |

Blind reviewers to the arm when judging chemical plausibility. Separately verify cited claims and distinguish evidence supplied by the agent from evidence reviewers locate later. Track newly verified examples, duplicate publications, remaining gaps and cost. Web coverage is open-ended, so use the fixed local reference set only for local recall. None of these measures establishes experimental success.

The combined arm supplied qualifying evidence for 12 of 12 first choices, compared with 10 for web alone and five for local alone. All 12 combined first choices qualified through a public source. Four also qualified locally. Web alone found nine exact first choices and the combined arm found eight. The model-only arm had no citation channel. Other arms independently supported the same principal system for nine of its twelve first choices.

For aryl amination, the two web runs found three exact systems that neither combined run cited. The combined runs found five different supported analogues between them. Preserve earlier evidence so that an independent search can contribute alternatives.

### Test whether an extra search changes the decision

The [Phase 3 ranking study](../../precedent_poc/PHASE3.md) used six fresh products and the same allocated time for each pair of searches followed by a ranking pass. Local plus web retained 19 supported systems, web plus combined retained 20 and two combined searches retained 19. All 18 ranked lists matched the supported count of the stronger input for that target. The stronger input was identifiable only after review. Actual costs varied.

Preserve the source and specific experiment behind each observation. A single paper can describe different catalysts for the bromide and iodide, while two patent numbers can reproduce one procedure. Keep identifiers in Python, show the agent a short description and allow inspection of the original evidence. Of 40 extra links selected by rankers, 20 repeated existing evidence. Other links exposed conflicting precursor identities or supported transfer under a different condition.

An exploratory check alternated two lists in both orders, keeping the first appearance of each manually grouped system. It retained 53 or 55 supported choices across 18 lists. Keeping all the evidence attached to each selected system raised that to 57 or 58, compared with 58 for the agent. This supports a simple implementation boundary. Python can keep every citation once a group is known. The agent can judge whether a particular experiment backs a particular recipe.

The [Phase 4 study](../../precedent_poc/PHASE4.md) tested this boundary. In a blind replay on 94 previous proposals, agents grouped 41 of 42 same-system pairs and kept all 497 different-system pairs separate. The [experiment collection](../../precedent_poc/README.md#keep-individual-experiments) retained all 113 citation links. References identify local observations or individual transcriptions. Whether two sources report the same experiment remains a scientific judgment. Keep the specific locator and uncertainty available when the short summary omits a critical detail.

On ten new targets, one longer combined search retained 33 supported systems, two independent searches retained 30, and a targeted follow-up retained 29. Each had the same allocated time, with different actual costs. All first searches requested a follow-up, so the trial could not establish when to stop. A targeted search sometimes clarified a source even when it added no new system.

The new inventories exposed a grouping problem concentrated in one direct substitution. Rewording one sentence reduced repeated variants but also merged two distinct activation reagents. Keep groups editable and observations separate. Use one combined search as a starting point and test follow-up value against the cost of continuing. No wet-lab outcome or human review is implied.

Use recurring, reproducible misses to decide what to change. Fix a faulty matcher, improve access to a buried observation or test a clearer way to present uncertainty. Add a new operation only when existing primitives repeatedly fall short, then retest on fresh questions.

**The design test**

Can the agent answer a question the developers never anticipated, using the existing interface, and leave enough evidence for another scientist to check the conclusion?

## References and scope

- [RDKit — Getting Started with the RDKit in Python](https://www.rdkit.org/docs/GettingStartedInPython.html). Molecular objects, substructure matching, stereochemistry, and conformer generation. The original RDKit examples were tested with RDKit 2026.09.3. The local pilot uses RDKit 2026.03.4 and literature sample `11c796d8c6f3`.
- [Zeng et al., *Freehand: The Bitter Lesson Comes to Agent Harnesses*, arXiv:2612.02442v2](https://arxiv.org/abs/2612.02442v2). Section 5.2 and Appendix G provide the comparison and its statistical context.
- The ChemRoboX interface is a design proposal. Its numerical example uses illustrative measurements and calibrated mass fractions. It makes no claim about installed hardware capabilities or actual experimental performance.
