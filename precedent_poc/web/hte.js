// A one-role proposal. The API selects the actual materials and emits the review CSV.
import { $, el, button, picture } from './ui.js';
import { screenEvidence } from './neighbors.js';

const row = (...children) => el('div', 'rg-row', ...children);
const hint = text => el('p', 'hint', text);
const warning = text => el('p', 'rg-warning', text);
const strategy = {
  reference: 'Reference', close: 'Close', matched: 'Matched', diverse: 'Diverse',
  higher_area: 'Higher LC area', frequent: 'Frequent use', nearest: 'Nearest structure',
};
const methods = {
  balanced: 'Mix close structures, candidates with matched measurements and diverse alternatives.',
  performance: 'Historical LC area gains come first. Frequent use and structural similarity are fallback criteria with no proven benefit.',
  exploration: 'Maximize structural diversity by choosing the material farthest from its nearest earlier pick.',
};
const sources = { all: 'All eligible materials', supported: 'Linked or corroborated', linked: 'Linked products only' };

function select(name, choices, value) {
  const input = el('select');
  input.name = name;
  for (const [key, title] of Object.entries(choices)) input.append(new Option(title, key));
  input.value = value;
  return input;
}

export function hteView({ name, options, qualifier, role, sourcing = 'all', minimum = 3 }, actions) {
  const { query, roles, precursors, locked_precursor: locked } = options;
  const axis = select('role', Object.fromEntries(roles.map(r => [r, r])), role || roles[0]);
  if (roles.length > 1 && !role) axis.add(new Option('Choose role', '', true, true), 0);
  const precursor = select('precursor', { '': 'Free ligand', ...Object.fromEntries(precursors.map(p => [p, p])) }, locked);
  const choices = options.objectives.map(key => [key, key[0].toUpperCase() + key.slice(1)]);
  const objective = select('objective', Object.fromEntries(choices), 'balanced');
  const budget = Object.assign(el('input'), { name: 'budget', type: 'number', required: true, min: 1, max: 96, value: 8 });
  const supplier = select('sourcing', sources, sourcing);
  const support = select('minimum_experiments', { 1: 1, 2: 2, 3: 3, 5: 5, 10: 10 }, minimum);
  const threshold = el('label', '', el('span'), support);
  const controls = el('div', 'rg-order rg-hte-controls',
    roles.length > 1 ? el('label', '', 'Vary', axis) : '',
    el('label', '', 'Objective', objective),
    el('label', '', 'Precursor', precursor),
    el('label', '', 'Wells incl. reference', budget),
    el('label', '', 'Supplier evidence for alternatives', supplier),
    threshold);
  const title = row(el('h2', '', 'HTE panel · ' + name),
    roles.length === 1 ? el('span', 'tag', roles[0]) : '',
    locked ? el('strong', 'rg-fixed', 'Fixed precursor · ' + locked) : '');
  const excluded = new Map(), restore = row(), results = el('div', 'rg-hte-results');
  results.setAttribute('aria-live', 'polite');
  const node = el('div', 'rg-section', title, qualifier ? warning(qualifier) : '', controls, restore, results);

  function exclude(material) {
    excluded.set(material.substance_id, material.name);
    update();
  }

  let timer;
  function update(changed) {
    clearTimeout(timer);
    if (changed === axis || changed === precursor) excluded.clear();
    restore.replaceChildren();
    if (excluded.size) {
      restore.append(hint('Excluded'));
      for (const [id, label] of excluded) {
        restore.append(button('Restore ' + label, 'plus', () => { excluded.delete(id); update(); }, 'rg-chip'));
      }
      if (excluded.size > 1) restore.append(button('Restore all', '', () => { excluded.clear(); update(); }, 'secondary'));
    }
    const form = axis.value === 'ligand' ? locked || precursor.value : '';
    precursor.parentNode.hidden = axis.value !== 'ligand' || !!locked || !precursors.length;
    threshold.hidden = !axis.value || objective.value === 'exploration' || (axis.value === 'ligand' && !form);
    threshold.firstChild.textContent = objective.value === 'performance'
      ? 'Min. experiments for LC gains' : 'Min. experiments for matched picks';
    if (!axis.value) {
      results.replaceChildren(hint('Choose which role to vary in the proposed panel.'));
      return;
    }
    if (!budget.validity.valid) {
      results.replaceChildren(warning('Enter a whole number from 1 to 96 wells, including the reference.'));
      return;
    }
    const payload = {
      query, role: axis.value, budget: budget.valueAsNumber, precursor: form, sourcing: supplier.value,
      objective: objective.value, exclude: [...excluded.keys()],
    };
    if (!threshold.hidden) payload.minimum_experiments = Number(support.value);
    const scroll = changed ? 0 : $('reagent-page').scrollTop;
    const run = () => actions.renderInto(results, () => actions.request('hte', payload), data => {
      const report = panel(data, payload, name, qualifier, actions, exclude);
      if (scroll) requestAnimationFrame(() => { if (report.isConnected) $('reagent-page').scrollTop = scroll; });
      return report;
    });
    // Clear the previous export immediately, even while the well count is being typed.
    if (changed === budget) {
      results.replaceChildren();
      timer = setTimeout(run, 250);
    } else run();
  }
  controls.onchange = event => { if (event.target !== budget) update(event.target); };
  budget.oninput = () => update(budget);
  update();
  return node;
}

function download(data) {
  const url = URL.createObjectURL(new Blob([data.csv], { type: 'text/csv;charset=utf-8' }));
  const link = el('a');
  link.href = url;
  link.download = 'hte-' + data.role + '-' + data.objective + '-review.csv';
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

function panel(data, payload, name, qualifier, actions, exclude) {
  const { budget, role, precursor, sourcing, objective, eligible, unfilled, wells } = data;
  const filled = wells.length + ' of ' + budget + ' wells';
  const requirement = objective === 'performance' ? 'higher LC area picks' : 'matched picks';
  const draft = 'Review the proposed ' + role + ' HTE panel for ' + name + ' (' + payload.query + ') in the reagent library. ' +
    'Use the ' + objective + ' objective. ' + methods[objective] + ' ' +
    (qualifier ? qualifier + ' ' : '') +
    (precursor ? 'Keep the ' + precursor + ' precursor fixed and use preformed complexes only. '
      : role === 'ligand' ? 'Use free ligands only. ' : '') +
    filled + ' assigned, including the reference. Supplier filter · ' + sources[sourcing] + '. ' +
    (payload.minimum_experiments ? 'Require ' + payload.minimum_experiments + ' or more experiments for ' + requirement + '. ' : '') +
    'Proposed materials in order · ' + wells.map(w => w.material.substance_id).join(', ') + '. ' +
    (payload.exclude.length ? 'Keep these materials excluded · ' + payload.exclude.join(', ') + '. ' : '') +
    'Check compatibility, supplier evidence and uncertainties. Distinguish reported wells from proposed tests.';
  const summary = row(el('h3', '', filled), hint(eligible + (eligible === 1 ? ' eligible alternative' : ' eligible alternatives')),
    unfilled ? el('span', 'tag rg-caution', unfilled + ' unfilled') : '',
    button('Download CSV', 'download', () => download(data), 'secondary'), actions.draft(draft, actions));
  const result = el('div', 'rg-section', el('p', 'rg-method', methods[objective]), summary);
  const screening = el('details', '', el('summary', '', 'Selection and exclusions'),
    objective === 'performance' ? hint('Rank positive median LC area changes against the reference across matched plates. ' +
      'Then use Roche well counts, followed by structural proximity when no observed alternatives remain.')
      : objective === 'balanced' ? hint('Close picks resemble the reference. Matched picks favor more shared experiments, regardless of outcome. ' +
        'Diverse picks maximize their distance to the nearest earlier selection.') : '',
    hint('Corroborated proposals still need review. Supplier filters apply to alternatives only.'));
  for (const [key, count] of Object.entries(data.exclusions)) {
    if (count) screening.append(hint(count + ' · ' + key.replaceAll('_', ' ')));
  }
  const grid = el('div', 'rg-wells');
  for (const well of wells) grid.append(wellCard(well, actions, exclude));
  result.append(hint(data.warnings.join(' ')), screening, grid);
  return result;
}

function wellCard(well, actions, exclude) {
  const { number, material, ligand, svg_kind, svg, behavior, strategy: kind } = well;
  const title = row(el('strong', 'tag', number + ' · ' + strategy[kind]));
  if (kind !== 'reference') title.append(button('Exclude', 'close', () => exclude(material), 'soft'));
  const inspect = c => button(c.name, '', () => actions.lookup(c.substance_id), 'rg-chip');
  const thumbnail = el('div', 'rg-thumb', svg ? picture(svg, (svg_kind === 'ligand' ? ligand : material).name) : 'No drawing');
  if (svg_kind === 'ligand') thumbnail.append(hint('Ligand only'));
  const listing = material.products[0] || material.corroborated[0];
  const identity = el('div', 'rg-identity', inspect(material),
    ligand ? row(hint('Bound ligand'), inspect(ligand)) : '', hint(material.supplier_status),
    listing ? hint(listing.supplier + ' · ' + listing.code) : '');
  const detail = el('details', '', el('summary', '', 'Evidence',
    behavior?.experiments ? el('span', 'hint', ' · ' + behavior.experiments +
      (behavior.experiments === 1 ? ' matched experiment' : ' matched experiments')) : ''),
    hint(material.substance_id), ...material.warnings.map(warning));
  for (const p of material.products) {
    detail.append(row(actions.source(p.url, p.supplier + ' · ' + p.code + ' ↗'), hint('Linked · ' + p.form + ' · ' + p.as_of)));
  }
  for (const p of material.corroborated) {
    detail.append(row(actions.source(p.source_url, p.supplier + ' · ' + p.code + ' ↗'),
      hint('Corroborated proposal · pending review · ' + p.form + ' · ' + p.as_of)));
  }
  if (well.form_source) detail.append(actions.source(well.form_source, 'Precursor evidence ↗'));
  if (well.structure != null) detail.append(hint((ligand ? 'Ligand structure' : 'Structure') +
    ' similarity to reference · ' + well.structure.toFixed(3)));
  if (well.min_distance != null) detail.append(hint('Minimum distance to earlier picks · ' + well.min_distance.toFixed(3)));
  if (behavior) detail.append(screenEvidence(behavior));
  return el('article', 'rg-item rg-well', title, el('div', 'rg-well-profile', thumbnail, identity),
    el('p', '', well.reason), detail);
}
