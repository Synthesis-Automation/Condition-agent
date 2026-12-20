# Keeping source evidence across follow-ups

[Try it in Precedent Lab](web/README.md#keep-discoveries-across-searches) ·
[Local structures and answers](../results/ai_native/precedent_accumulation_20261220/review.html) ·
[Replay code](checks/accumulation.py)

A follow-up can change the best-supported recommendation while preserving
every earlier source. The browser keeps each observation once per investigation.
An agent can explain what a second observation adds or propose a replacement.
A user preference records which source to favor. The app never combines their
ingredients or assumes the sources represent distinct condition systems.

## Three fresh searches on the 100k literature sample

| Target | Earlier sources | New sources | Retained | Agent interpretation |
| --- | ---: | ---: | ---: | --- |
| C35 · Piperidine coupling | 5 | 6 | 11 | Six complementary |
| A12 · Ethanolamine amidation | 5 | 4 | 9 | Four complementary |
| Vinylpyridazine annulation | 1 | 1 | 2 | One proposed replacement |

Fresh agents received the generated Python helper, target and follow-up
question without the earlier conversation. C35 and A12 started with the
original five citations each from the [retention study](RETENTION.md). The
annulation started with a deliberately partial substitution example. The
automatic exact-structure lookup was available as in the web app. Each
agent chose its own searches and comparisons.

- C35 added examples with an intact ester and unsubstituted piperidine.
  Some used a bromide in place of the target iodide. Two useful records
  survived through `evidence.keep` even though the answer omitted them.
- A12 added evidence for a free OH after coupling, an example with a low
  reported yield and a competing site of reaction. The individual records
  have different substrates and limitations.
- The annulation agent preferred an exact example with both new C–N bonds
  over an example with a higher reported yield for substitution alone.
  Both remain available for inspection.

We checked the short references and full IDs against snapshot
`11c796d8c6f3`. We replayed the saved responses in a clean browser profile,
selected the proposed preference there and submitted the resulting context to
the Python helper in the native Windows sandbox with chat history removed.
All 22 sources, 11 explanations and the one test preference remained accessible.
The browser used recorded replies in place of new provider requests.

## What goes into the prompt?

With the same question, empty chat history and no bookmarks, we populated
the helper with 0, 512 and 5,000 distinct references from the real sample.
The prompts measured 2,255, 2,257 and 2,258 characters respectively.
Only the digits in the count changed. The 5,000 keys occupied 118,893
bytes in a local file with empty note lists. We checked every key in
Python. These are input sizes for the helper test. Recent chat, exact
structure matches, bookmarks and any output an agent prints still use
model context.

## How much evidence could an edit discard?

The [archived trials](RETENTION.md) tested 12 different targets with two
follow-ups per target. Each arm started independently from the original list.
The numbers below sum the distinct supported groups within each attempt,
using the frozen reviewers’ assignments. The pooled column counts each
starting list twice.

| Supported groups available | Ordinary | Targeted | Pooled |
| --- | ---: | ---: | ---: |
| Original list | 22 | 22 | 44 |
| After applying all edits | 21 | 18 | 39 |
| After holding changes to less certain stage assignments | 22 | 19 | 41 |
| Across the original and revised sources | 23 | 22 | 45 |

Accepting all edits lost six earlier groups across five attempts and gained
one new group. The browser replay retained 136 observation IDs summed over
the 24 attempts, representing 73 unique records. The 45 available groups
measure evidence a reviewer can return to. A future selection still has
to evaluate relevance, step attribution and diversity.

In the separate [50k study](CITATIONS.md), reviewers credited six of 12
optional secondary citations. Four added support to existing choices and
two added context to partial matches. The same proposals had 19 distinct
supported groups before and after including the secondary citations.
The snapshots and study designs differ, so their counts remain separate.

With the ignored local study folders and their original databases, run
`python -B -m precedent_poc.checks.accumulation` from the repository root.
It checks both snapshots and reports aggregate counts for the archived
trials. The two archived readings agreed on the aggregate comparisons.
All cases are development examples. There was no independent expert review,
untouched evaluation or experimental verification. The database, public
retrieval API and production recommender are unchanged.
