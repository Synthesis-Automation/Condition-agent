// Compare one resolved ingredient at a time. The server owns eligibility and ranking.
import { el, button, picture } from './ui.js';

export const roleName = r => r === 'condensation_agent' ? 'coupling reagent' : r;
export const graphOnly = r => ['acid', 'oxidant', 'reductant'].includes(r);

const axes = {
  structure: ['Structure', 'Molecular structure', 'Chiral Morgan fingerprint similarity (Tanimoto, radius 2).'],
  donor_similarity: ['Donors', 'Donor environments', 'Exact overlap of potential donor atom environments. Binding sites remain unassigned.'],
  properties: ['Properties', 'Calculated properties', 'Closeness across calculated descriptors for the selected role.'],
  context: ['Context', 'Roche usage context', 'Overlap of reaction, partner and other condition labels in Roche v2.1.'],
  outcome: ['Outcome', 'Roche matched outcomes', 'Similar reduced LC peak areas can reflect two poorly performing wells.'],
};
const hint = text => el('p', 'hint', text);
const warning = text => el('p', 'rg-warning', text);
const score = value => value == null ? '—' : value.toFixed(3);
const number = value => value == null ? '—' : value.toLocaleString('en-US', { maximumFractionDigits: 3 });

function select(name, options, value) {
  const input = el('select');
  input.name = name;
  for (const [key, title] of options) input.append(new Option(title, key));
  input.value = value;
  return input;
}

export function neighborView({ anchor, svg, roles, qualifier, panel }, actions) {
  const node = el('div', 'rg-report');
  const role = select('role', roles.map(r => [r, roleName(r)]), roles[0]);
  if (roles.length > 1) role.add(new Option('Choose role', '', true, true), 0);
  const sort = select('sort', Object.entries(axes).map(([key, [, title]]) => [key, title]),
    anchor.smiles ? 'structure' : 'context');
  const minimum = select('minimum_experiments', [1, 2, 3, 5, 10].map(n => [n, n]), 3);
  const linked = Object.assign(el('input'), { name: 'linked_only', type: 'checkbox' });
  const controls = el('div', 'rg-order',
    roles.length > 1 ? el('label', '', 'Compare as', role) : '',
    el('label', '', 'Order by', sort), el('label', '', 'Min. experiments', minimum),
    el('label', 'check', linked, 'Linked products only'));
  const results = el('div', 'rg-neighbors');
  results.setAttribute('aria-live', 'polite');
  const title = el('div', 'rg-row', el('h2', '', 'Alternatives to ' + anchor.name),
    roles.length === 1 ? el('span', 'tag', roleName(roles[0])) : '');
  node.append(el('div', 'rg-profile rg-anchor', el('div', 'rg-main', title,
    qualifier ? hint(qualifier) : '', controls), svg ? picture(svg, anchor.name) : ''), results);

  function update() {
    const donor = sort.querySelector('[value=donor_similarity]');
    donor.hidden = donor.disabled = role.value !== 'ligand';
    if (donor.disabled && sort.value === donor.value) sort.value = 'structure';
    for (const key of ['context', 'outcome']) {
      const option = sort.querySelector('[value=' + key + ']');
      option.hidden = option.disabled = graphOnly(role.value);
      if (option.disabled && sort.value === option.value) sort.value = 'structure';
    }
    minimum.parentNode.hidden = !role.value || sort.value !== 'outcome';
    sort.disabled = linked.disabled = !role.value;
    if (!role.value) {
      results.replaceChildren(hint('Choose a role to compare ' + anchor.name + ' with materials assigned the same possible role.'));
      return;
    }
    const query = { query: anchor.substance_id, role: role.value, sort: sort.value, linked_only: linked.checked, limit: 10 };
    if (sort.value === 'outcome') query.minimum_experiments = Number(minimum.value);
    actions.renderInto(results, () => actions.request('neighbors', query), data => ranked(data, qualifier, panel, actions));
  }
  controls.onchange = update;
  update();
  return node;
}

function ranked(data, qualifier, panel, actions) {
  const { anchor, role, sort, eligible, scored, neighbors, linked_only, minimum_experiments } = data;
  const counts = neighbors.length + ' shown · ' + scored + ' of ' + eligible + ' candidates scored';
  const heading = el('div', 'rg-row', el('h3', '', counts));
  if (panel?.options.roles.includes(role)) {
    const design = () => actions.visit('hte', {
      ...panel, role, sourcing: linked_only ? 'linked' : 'all',
      minimum: sort === 'outcome' ? minimum_experiments : 3,
    });
    heading.append(button('Design HTE panel', 'grid', design, 'secondary'));
  }
  const result = el('div', 'rg-section', heading, hint(axes[sort][2] +
    ' Higher scores mean closer matches. A dash means unavailable. Check compatibility and stock separately.'),
    ...data.warnings.map(hint), ...anchor.warnings.map(warning));
  if (!neighbors.length) {
    const suggestion = linked_only ? 'Clear the product filter for a broader search.'
      : minimum_experiments > 1 ? 'Try fewer experiments.' : 'Choose another way to order the candidates.';
    result.append(hint('No candidates with this evidence. ' + suggestion));
    return result;
  }
  const names = neighbors.slice(0, 3).map(n => n.name + ' (' + n.substance_id + ')').join(', ');
  const draft = 'Compare ' + anchor.name + ' (' + anchor.substance_id + ') as a ' + role +
    ' with ' + names + ' in the reagent library. Order by ' + axes[sort][1] + '.' +
    (qualifier ? ' ' + qualifier : '') +
    (linked_only ? ' Include only linked supplier products.' : '') +
    (minimum_experiments > 1 ? ' Require at least ' + minimum_experiments + ' matched experiments.' : '') +
    (sort === 'outcome' && minimum_experiments === 1 ? ' Include exploratory comparisons from a single experiment.' : '') +
    ' Cite the supporting evidence and flag compatibility and sourcing gaps before proposing a screen.';
  heading.append(actions.draft(draft, actions));
  for (const candidate of neighbors) result.append(candidateRow(candidate, data, actions));
  return result;
}

function candidateRow(candidate, { anchor, available_sorts, sort, precedents_available }, actions) {
  const { name, substance_id, svg, products, supplier_status, behavior } = candidate;
  const title = button(name, '', () => actions.lookup(substance_id), 'rg-chip');
  const meta = el('div', 'rg-identity', title, hint([candidate.formula, supplier_status].filter(Boolean).join(' · ')));
  const scores = el('div', 'rg-scores');
  for (const key of available_sorts) {
    const metric = el('div', key === sort ? 'rg-selected' : '', hint(axes[key][0]),
      el('strong', '', score(candidate[key])));
    metric.title = axes[key][2];
    scores.append(metric);
  }
  const summary = el('summary', '', 'Compare details');
  if (behavior?.matched_groups) {
    summary.append(el('span', 'hint', ' · ' + behavior.matched_groups + ' matched background' +
      (behavior.matched_groups === 1 ? '' : 's') + ' · ' +
      (behavior.experiments === 1 ? '1 experiment only' : behavior.experiments + ' experiments') +
      (behavior.both_zero_groups ? ' · ' + behavior.both_zero_groups + ' with both zero' : '')));
  }
  const details = el('details', 'rg-neighbor-detail', summary,
    ...candidate.warnings.filter(w => !anchor.warnings.includes(w)).map(warning));
  for (const p of products) details.append(hint(p.supplier + ' · ' + p.code + ' · ' + p.form));
  for (const item of [anchor, candidate]) {
    const donors = item.donor_environments.length ? ' · donor environments ' + item.donor_environments.join(', ') : '';
    details.append(hint([item.name, item.formula, item.form].filter(Boolean).join(' · ') + donors));
  }
  const screenFirst = sort === 'context' || sort === 'outcome';
  if (behavior && screenFirst) details.append(screenEvidence(behavior));
  if (candidate.components.length) details.append(descriptorTable(candidate.components),
    hint('Property similarity averages available scores. A score drops linearly from 1 at equal values to 0 at the listed gap.'));
  if (behavior && !screenFirst) details.append(screenEvidence(behavior));
  if (precedents_available) details.append(actions.precedentExamples(substance_id, actions));
  return el('article', 'rg-item rg-neighbor', el('div', 'rg-thumb', svg ? picture(svg, name) : 'No structure'),
    meta, scores, details);
}

function descriptorTable(components) {
  const headers = ['Calculated property', 'Anchor', 'Match', 'Score'];
  const body = el('tbody');
  for (const c of components) {
    body.append(el('tr', '', el('td', '', [c.label, c.unit].filter(Boolean).join(' · '), hint(c.method + ' · gap ' + c.scale)),
      el('td', '', number(c.left)), el('td', '', number(c.right)), el('td', '', score(c.score))));
  }
  return el('table', 'rg-descriptors', el('thead', '', el('tr', '', ...headers.map(h => el('th', '', h)))), body);
}

export function screenEvidence(b) {
  const box = el('div', 'rg-pair', el('strong', '', 'Roche v2.1'),
    hint('Reference and candidate share ' + b.shared_contexts + ' contexts from ' + b.anchor_contexts +
      ' and ' + b.candidate_contexts + ' respectively (' + b.anchor_wells + ' and ' + b.candidate_wells + ' wells).'));
  if (b.anchor_missing_readout_wells || b.candidate_missing_readout_wells) {
    box.append(hint('Wells excluded from outcome comparisons for missing readout labels · ' +
      b.anchor_missing_readout_wells + ' reference · ' + b.candidate_missing_readout_wells + ' candidate.'));
  }
  if (!b.matched_groups) {
    box.append(hint('No matched backgrounds on the same plate.'));
    return box;
  }
  if (b.experiments === 1) box.append(warning('All matched wells come from one experiment. The comparison has limited support.'));
  if (b.forms.length) box.append(hint('Matched precursor forms · ' + b.forms.join(', ')));
  box.append(hint('Median reduced LC area difference over ' + b.plates + ' plates · ' +
    number(b.plate_median_delta) + ' points (candidate minus reference) · median absolute gap ' +
    number(b.plate_median_absolute_delta) + ' points. Similarity is one minus the absolute gap divided by 100.'),
    hint('Matched examples · ' + b.examples.length + ' shown. The study reports reduced LC peak area. Isolated yields are unavailable.'));
  const wells = list => list.map(w => [w.label, w.catalyst, w.coordinate + ' (' + w.area.toFixed(2) + ')']
    .filter(Boolean).join(' · ')).join(', ');
  for (const pair of b.examples) {
    box.append(el('div', 'rg-pair',
      el('strong', '', pair.experiment + ' · plate ' + pair.plate + (pair.form ? ' · ' + pair.form : '')),
      el('p', '', wells(pair.anchor) + ' → ' + wells(pair.candidate)),
      hint(pair.background.map(([name, value]) => name + ' = ' + (value ?? 'unreported')).join(' · '))));
  }
  return box;
}
