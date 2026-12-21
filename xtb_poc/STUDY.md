# Does xTB help an agent choose between two aryl bromides?

[Interactive study](../results/ai_native/xtb_sites_20261221/review.html) ·
[Protocol](checks/protocol.json) ·
[Local scores](../results/ai_native/xtb_sites_20261221/metrics.json)

**Use xTB as an optional check when plausible sites compete.** An agent with
precedents already did well on same-ring examples. Two runs gave different
estimates of the extra value of xTB. A charge-only rule was less reliable
than either agent with access to precedents. A separate series of ordinary
dibromobenzenes showed poor transfer.

## What happened with two bromides on one benzene?

The local Pd panel contained only two such cases. For a more direct test,
I examined all ten substrates from Schemes 3 and 4 of
[Zhao, Young and Beaudry](https://doi.org/10.1039/C5OB00717H).
[Inspect the structures, measured preferences and individual answers](../results/ai_native/xtb_sites_20261221/benzene/review.html).
None of the ten exact substrates appeared among the 97 local queries.
This was a separate, retrospective stress test chosen after the local study.
The source was visible during transcription. Three fresh agent sessions
received canonical SMILES and the reported reaction context without products,
ratios or a citation. The two example-assisted sessions received the same
52 local Pd coupling examples. The agents had to pick one carbon per case.

| Reported major site matched | Dibromoanisoles | Dibromostyrenes | Total |
|---|---:|---:|---:|
| Agent with RDKit | 3/4 | 1/5 | 4/9 |
| Agent with RDKit and examples | 3/4 | 0/5 | 3/9 |
| Agent with RDKit, examples and xTB | 2/4 | 0/5 | 2/9 |

The 1:1 mixture for 6d has no unique preferred site and was excluded.
The 1:1.2 ratio for 6e counts as a narrow preference. At seed 42, the xTB
charge rule matched 3 of 8 decisions with one abstention on 6b. Gasteiger
charge matched 5 of 9 and f+ matched 6 of 9.

In the five styrenes, the xTB-assisted agent consistently chose the bromide
next to the alkene. The paper reports the opposite preference and proposes
that alkene coordination slows oxidative addition at the adjacent bond
(Scheme 5). A calculation on the free substrate omits that interaction.
The observations come from one series and do not establish that adding
xTB generally harms performance.

## Agent comparison

Each answer selected one of two inequivalent aromatic carbons bonded to Br.
A match means the carbon was substituted in the reported product. The
reaction records do not establish which bond reacted faster or the ratio
of regioisomers. A top-two list would always include the answer.

| Inputs available to the agent | Initial | Fresh repeat | Same ring, initial / repeat | Different rings, initial / repeat |
|---|---:|---:|---:|---:|
| RDKit | 46/52 | 48/52 | 37/39 · 38/39 | 9/13 · 10/13 |
| RDKit and examples | 47/52 | 47/52 | 39/39 · 38/39 | 8/13 · 9/13 |
| RDKit, examples and xTB | 51/52 | 48/52 | 39/39 · 39/39 | 12/13 · 9/13 |

Relative to the agent with examples, the xTB arm gained four matches and
lost none in the initial comparison. It gained three and lost two on
repeat. The same 52 molecules appear in both runs. The repeat tests session
variability. It adds no new chemistry. The ring split is exploratory and
uses RDKit's `AreAtomsInSameRing`. Of the 39 shared rings, 37 contain a
heteroatom. Only two cases directly test a pair of sites on one benzene ring.

The agent study followed the descriptor benchmark. Each of the 12 fresh
sessions received a packet for one half of the 52 substrates, sorted by a
hash of canonical SMILES. The second half exchanged the roles of the test
and example sets. Examples were limited to the other half, removing
observations whose citation text matched any test source in that half.
This left 21 or 23 other substrates, with a reported site and source refs.
The sessions received no query products, conditions, citations or outcome
labels. Agents could write Python scripts. The xTB sessions could also read
the tool guide and call the public API locally. No live literature search
or unrestricted precedent search was part of these runs.

Separation relied on packet instructions and independent contexts in the same
workspace. The agent sessions chose their own methods. Prior exposure to the
literature, closely related chemotypes and session variation can all affect
performance. The experiment cannot isolate a causal xTB improvement.

## Examples worth inspecting

Search by ID in the [review](../results/ai_native/xtb_sites_20261221/review.html).

* **A consistent gain** · `5f329ff5bfac0e92`. The two agents with examples
  alone chose the pyrazole bromide. With xTB both chose the reported site
  on the phenyl ring. Gasteiger and xTB charges ranked the sites in opposite
  orders. The reported yield of 77% belongs to source `r65323.88da2e6dac`.
  [View the annotated example](../results/ai_native/xtb_sites_20261221/agent-example.png).
* **A repeat miss** · `4354faf3e78f3351`. On the second run, the agent with
  xTB selected carbon 1. The source products show substitution at carbon 5.
  The Gasteiger comparison favored 5. All three electronic rules from xTB
  favored 1. Agreement among these descriptors can still be misleading.
* **A geometry-sensitive benzene** · `f3ab15067ed23455`. For
  `O=Cc1cc(Br)ccc1Br`, the O–C–C–C dihedral at indices 0,1,2,8 was near
  0° and 180° in two optimizations. The charge at C8 changed from +0.0929
  to +0.0811 while C4 stayed near +0.084. The charge pick switched from
  8 to 4. The reported product in `r677.1e653f4ff7` retained Br at C4.
  [Two calculations](../results/ai_native/xtb_sites_20261221/aldehyde/result.json).
* **A catalyst-dependent counterexample** · In the
  [published 2,4-dibromopyridine study, Figure 1](https://doi.org/10.1021/jacs.1c05294),
  Pd(OAc)₂/PPh₃ at 1:4 favored C2 whereas 1:1 favored C4. With the substrate
  alone, our charge comparisons select C2 and carbon f+ selects C4.
  No substrate-only score can distinguish those conditions.

## Descriptor check

The [fixed comparison](checks/protocol.json) asks whether higher GFN2-xTB
ipso carbon charge adds information over higher Gasteiger charge. Calculations
read only substrate SMILES and IDs. Predictions were written and hashed
before joining the answer key. Neither approach models the catalyst.
The [oxidative addition work of Lu and colleagues](https://doi.org/10.1039/D2SC00174H)
used electrostatic potentials, sterics and bond strength. Our net partial
charges and Wiberg orders test simpler hypotheses.

| Primary C–C comparison | Matched / decisions | Tied | Missing |
|---|---:|---:|---:|
| RDKit Gasteiger charge | 39/51 | 0 | 1 |
| GFN2-xTB charge | 42/52 | 0 | 0 |
| Larger carbon f+ | 27/49 | 3 | 0 |
| Smaller C–Br Wiberg order | 21/52 | 0 | 0 |
| Fewer occupied ortho positions | 16/26 | 26 | 0 |

On 51 paired decisions the charge rules agreed correctly 33 times and
incorrectly four times. xTB alone matched eight and Gasteiger alone matched
six. The selenium-containing example had no usable Gasteiger charge.
Changing the ETKDGv3 seed from 42 to 123 changed two xTB charge decisions
on the primary panel. Both runs completed on all 97 substrates.

The direction did not generalize to other reactions. On the 23 C–N
substrates with both charge decisions, xTB matched 13 and Gasteiger 16.
The C–O and C–S groups have fewer than 11 substrates each.

## How the key was built

The [panel manifest](../results/ai_native/xtb_sites_20261221/panel/summary.json)
records snapshot identity and exclusions. Of 257,499 local observations,
1,758 were screening candidates. The extractor required one stage, one
reported product, a resolved graph, two inequivalent aromatic C–Br bonds,
one C–Br cleavage and exactly one surviving aromatic bromide. It rebuilt
the putative product at each carbon. Only a unique structure match
consistent with the indexed edits qualified. This checks inferred atom
correspondence against the recorded structures.

The primary group also requires an aromatic C–B cleavage, a new aryl–aryl
bond and a registry-resolved Pd ingredient. These checks do not assign a
catalytic mechanism. Other supported joins were C–N, C–O and C–S.
One substrate with 12 conflicting observations was set aside. The retained
232 observations had reported yields of at least 51%, despite an inclusion
threshold above 5%. Selection favors successfully reported reactions.
Canonical substrates count once. A substrate with both primary and other
evidence enters the primary group. Two mixed secondary substrates remain
separate. The primary panel contains 52 of 97 unique substrates. These are
development results, outside the independent release evaluation.

## Reproduce locally

Run from the repository root with the [pilot environment](README.md).
The benchmark needs the local full precedent snapshot and repository Python
packages. All output stays under `results/ai_native/`. Use a new folder for
each new run. Archive the protocol, inputs, outputs and scripts in the
[scientific workspace](../docs/AI-native/readme.md).

```powershell
$run = 'results/ai_native/xtb_sites_replay'
python -m xtb_poc.checks.panel --out "$run/panel"
python -m xtb_poc.checks.predict --inputs "$run/panel/inputs.jsonl" --out $run --jobs 4
python -m xtb_poc.checks.predict --inputs "$run/panel/inputs.jsonl" --out "$run/seed123" --seed 123 --jobs 3
python -m xtb_poc.checks.review --run $run
python -m xtb_poc.checks.benzene --out "$run/benzene"
```

For the optional agent study, run `python -m xtb_poc.checks.trial prepare --run $run`.
Use `--reverse` for the other half and `--repeat` on each command for new
packets with identical questions. Give a fresh session only its own
`task.txt` and permitted files. The expected output is `answers.jsonl` in
that packet. Replace `prepare` with `score` for each completed group, keeping
the same flags. Rebuild the review. The preparation and scoring scripts
never launch a model. Saved answers and scripts remain local to each session.

The last command checks the ten published benzene substrates separately.
To repeat the corresponding agent comparison, run
`python -m xtb_poc.checks.benzene --prepare $run --out "$run/challenge"`.
Give each session only its allotted packet and tools.
After collecting those three sets of answers, use
`python -m xtb_poc.checks.benzene --out "$run/benzene" --answers "$run/challenge"`
to check the carbon indices and include the comparisons in the report.
