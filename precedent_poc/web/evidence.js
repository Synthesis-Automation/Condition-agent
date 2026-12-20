// Derive the collection from completed answers. A later turn never edits an earlier one.
export function retained(item) {
  const sources = new Map();
  let turn = 0;
  for (const entry of item.messages) {
    if (entry.role !== 'assistant') continue;
    turn++;
    for (const source of [...(entry.citations || []), ...(entry.additions || [])]) {
      const { ref, id, why, complements, replaces } = source;
      if (!sources.has(ref)) sources.set(ref, { ref, id, turns: [], links: [] });
      const row = sources.get(ref);
      if (row.id !== id) throw new Error('Conflicting IDs for ' + ref + '. Check the sample.');
      if (row.turns.at(-1) !== turn) row.turns.push(turn);
      if (!why) continue;
      const link = { why };
      if (complements) link.complements = complements;
      if (replaces) {
        link.replaces = replaces;
        const chosen = item.preferences?.[replaces];
        if (chosen?.ref === ref && chosen.why === why) link.preferred = true;
      }
      if (!row.links.some((l) => l.why === why && l.replaces === replaces && l.complements === complements))
        row.links.push(link);
    }
  }
  return [...sources.values()];
}

// A preference compares two observations. It never unpins, hides or merges them.
export function togglePreference(item, ref, link) {
  const choices = (item.preferences ||= {});
  const old = link.replaces;
  if (link.preferred) {
    delete choices[old];
    return;
  }
  const seen = new Set([old]);
  for (let next = ref; next; next = choices[next]?.ref) {
    if (seen.has(next)) throw new Error('Undo the earlier preference before reversing this comparison.');
    seen.add(next);
  }
  choices[old] = { ref, why: link.why };
}
