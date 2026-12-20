# Comparing reported condition alternatives v1

This optional menu helps when an otherwise relevant selection repeats one
method. For a small set inspect intact reports directly. Decide which
uncertainty an alternative should address before choosing additional rows.

Start from the reviewed subset that matches the reacting site and partner.
For an already reviewed search use `subset = review.for_leads(split.matched)`.
If needed, compare `pool.where(feature)` for a confirmed feature from a
structural comparison, or refine with a Python predicate.

```python
terms = subset.ingredients()
print(terms.preview(named_only=True, limit=20))
```

Inspect hidden raw terms with `terms.preview(raw_only=True)` when the names
leave gaps. Check `terms.get(term_id).occurrences` for the actual components
and stages. Use your judgment to label selected term IDs by catalyst, ligand
or activation reagent. Exact spellings, partial formulas and abbreviations
can mislead. A minor solvent or base swap alone may add little.

If there are useful labels, supply a dictionary of term IDs to short labels.

```python
groups = terms.groups(labels)
print(groups.preview(grouped_only=True, columns=["key", "n", "measured_ids", "adverse_ids"]))
if groups.ungrouped_count:
    print(groups.ungrouped().preview(limit=3))
```

Open `groups.get(group_id)` for all reports. Measurements include zero and
can include blocked sources. Count a shared reference once when assessing
support. A label is tentative and leaves all members intact. Compare the
strongest match, plausible alternatives and contrary evidence. Distinguish
matching one partner from matching both. If no comparable alternative is
supported, say what is missing.

Rebuild the term mapping if the selection changes. Use only review row IDs
with `q.evidence(review.artifact_ref, row_ids)`. Group and ingredient IDs belong
to separate views. Verify original procedures before transferring a recipe.
