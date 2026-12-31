// A one-role proposal. The API selects the actual materials and emits the review CSV.
import { $, el, button, icon, picture } from './ui.js';
import { screenEvidence, roleName, graphOnly } from './neighbors.js';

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
  frequency: 'Prioritize Roche well counts within the selected context. Use structural proximity for remaining slots. Well counts describe historical use.',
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

const pairLabel = c => c.reaction + ' · ' + c.partners.join(' + ');
const systemLabel = c => c.catalyst + ' · ' + (c.ligand || 'ligand unreported');
const counts = c => c.wells + (c.wells === 1 ? ' well' : ' wells') + ' · ' + c.reference_wells + ' with reference';

function contextLabel(c, full = false) {
  return [
    c.reaction_smiles && (full ? 'Reaction SMILES ' + c.reaction_smiles : 'Graph filter'),
    c.reaction && pairLabel(c), c.catalyst && systemLabel(c),
  ].filter(Boolean).join(' · ');
}

// Keep source labels paired exactly as supplied. The server checks graph compatibility.
function reactionContext(query, actions, update) {
  const smiles = Object.assign(el('input'), {
    name: 'reaction_smiles', placeholder: 'Reactants>>product', spellcheck: false, autocomplete: 'off',
  });
  const apply = button('Apply SMILES', 'filter', () => load(smiles.value.trim()), 'secondary');
  const clear = button('Clear context', 'close', () => edit(''), 'secondary');
  const summary = el('summary');
  const menu = el('div', 'rg-source-menu');
  const details = el('details', '', summary,
    el('div', 'rg-order', el('label', '', 'Reaction SMILES (optional)', smiles), apply, clear), menu);
  const notice = hint('');
  const node = el('div', 'rg-hte-context', details, notice);
  let scope, fields = {};

  function edit(value) {
    smiles.value = value;
    fields = {};
    menu.replaceChildren(); // Discard any late response for the old graph.
    if (!value.trim()) load('');
    update(node);
  }

  function load(graph) {
    const request = { ...scope, reaction_smiles: graph };
    actions.renderInto(menu, () => actions.request('hte-contexts', request), data => {
      if (!data.available) return hint(data.reason);
      if (graph) {
        fields = { reaction_smiles: graph };
        update(node);
      }
      if (!data.choices.length) return hint(data.reason);
      const pair = select('reaction', { '': graph ? 'All compatible pairs' : 'All reported pairs' }, '');
      const system = select('system', {}, '');
      const systems = el('label', '', 'Reported catalyst and ligand', system);
      systems.hidden = true;
      data.choices.forEach((c, i) => pair.append(new Option(pairLabel(c) + ' · ' + counts(c), i)));
      pair.onchange = () => {
        const choices = data.choices[pair.value]?.systems || [];
        system.replaceChildren(new Option('All systems', ''));
        choices.forEach((c, i) => system.append(new Option(systemLabel(c) + ' · ' + counts(c), i)));
        systems.hidden = !choices.length;
        selectContext();
      };
      system.onchange = selectContext;
      function selectContext() {
        const match = data.choices[pair.value];
        const chosen = match?.systems[system.value];
        fields = graph ? { reaction_smiles: graph } : {};
        if (match) Object.assign(fields, { reaction: match.reaction, partners: match.partners });
        if (chosen) Object.assign(fields, { catalyst: chosen.catalyst, ligand: chosen.ligand });
        update(node);
      }
      return el('div', 'rg-order', el('label', '', 'Reported reaction and partners', pair), systems);
    });
  }

  details.ontoggle = () => {
    if (details.open && !menu.childElementCount && !smiles.value.trim()) load('');
  };
  smiles.oninput = () => edit(smiles.value);
  smiles.onkeydown = event => { if (event.key === 'Enter') apply.click(); };

  function read(role, precursor) {
    if (scope?.role !== role || scope.precursor !== precursor) {
      notice.textContent = smiles.value || fields.reaction ? 'Reaction context cleared after a role or precursor change.' : '';
      details.open = false;
      details.hidden = !role || graphOnly(role) || (role === 'ligand' && !precursor);
      menu.replaceChildren();
      fields = {};
      smiles.value = '';
      scope = { query, role, precursor };
    } else notice.textContent = '';
    const pending = smiles.value.trim() !== (fields.reaction_smiles || '');
    apply.disabled = !pending;
    clear.hidden = !pending && !fields.reaction && !fields.reaction_smiles;
    summary.textContent = 'Reaction context · ' + (pending ? 'Apply SMILES' : contextLabel(fields) || 'All reported pairs');
    return pending ? null : fields;
  }
  return { node, read };
}

export function hteView({ name, options, qualifier, precedents, role, sourcing = 'all', minimum = 3 }, actions) {
  const { query, roles, precursors, locked_precursor: locked } = options;
  const axis = select('role', Object.fromEntries(roles.map(r => [r, roleName(r)])), role || roles[0]);
  if (roles.length > 1 && !role) axis.add(new Option('Choose role', '', true, true), 0);
  const precursor = select('precursor', { '': 'Free ligand', ...Object.fromEntries(precursors.map(p => [p, p])) }, locked);
  const choices = options.objectives.map(key => [key, key[0].toUpperCase() + key.slice(1)]);
  if (precedents) choices.push(['precedents', 'Reaction precedents']);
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
    roles.length === 1 ? el('span', 'tag', roleName(roles[0])) : '',
    locked ? el('strong', 'rg-fixed', 'Fixed precursor · ' + locked) : '');
  const excluded = new Map(), restore = row(), results = el('div', 'rg-hte-results');
  results.setAttribute('aria-live', 'polite');
  const context = reactionContext(query, actions, update);
  const reaction = Object.assign(el('input'), {
    name: 'precedent_reaction', placeholder: 'Reactants>>product', spellcheck: false, maxLength: 4096,
  });
  const apply = button('Find supported alternatives', 'filter', () => update(apply), 'secondary');
  const fallback = Object.assign(el('input'), { name: 'frequency_fallback', type: 'checkbox' });
  fallback.onchange = () => update(fallback);
  const transfer = el('div', 'rg-section', hint('Search verified bond changes in literature, USPTO-Condition, CbyD and HiTEA.'),
    el('label', 'check', fallback, 'Fill open wells by general use when reaction matches run out'),
    el('div', 'rg-order', el('label', '', 'Reaction SMILES', reaction), apply));
  reaction.oninput = () => update(reaction);
  reaction.onkeydown = event => { if (event.key === 'Enter') apply.click(); };
  let submitted = '';
  const node = el('div', 'rg-section', title, qualifier ? warning(qualifier) : '', controls, context.node, transfer, restore, results);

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
    const byReaction = objective.value === 'precedents';
    context.node.hidden = byReaction;
    transfer.hidden = !byReaction;
    const filter = context.read(axis.value, form);
    if (changed === objective && byReaction && !reaction.value) reaction.value = filter?.reaction_smiles || '';
    if (changed === apply) submitted = reaction.value.trim();
    precursor.parentNode.hidden = axis.value !== 'ligand' || !!locked || !precursors.length;
    threshold.hidden = byReaction || !axis.value || graphOnly(axis.value) || ['exploration', 'frequency'].includes(objective.value) || (axis.value === 'ligand' && !form);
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
    if (byReaction) {
      apply.disabled = !reaction.value.trim();
      if (!submitted || reaction.value.trim() !== submitted) {
        results.replaceChildren(hint('Enter a complete reaction and choose Find supported alternatives.'));
        return;
      }
      const params = { query, role: axis.value, reaction_smiles: submitted, precursor: form,
        frequency_fallback: fallback.checked,
        budget: budget.valueAsNumber, sourcing: supplier.value, exclude: [...excluded.keys()] };
      const run = () => actions.renderInto(results, () => actions.request('reaction-panel', params),
        data => precedentPanel(data, actions, exclude));
      if (changed === budget) {
        results.replaceChildren();
        timer = setTimeout(run, 250);
      } else run();
      return;
    }
    if (!filter) {
      results.replaceChildren(hint('Apply SMILES or clear the reaction context to refresh this panel.'));
      return;
    }
    const payload = {
      query, role: axis.value, budget: budget.valueAsNumber, precursor: form, sourcing: supplier.value,
      objective: objective.value, exclude: [...excluded.keys()], ...filter,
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

function precedentPanel(data, actions, exclude) {
  const view = el('section', 'rg-section',
    row(el('h3', '', data.wells.length + ' of ' + data.budget + ' wells'),
      button('Download CSV', 'download', () => download({ ...data, objective: 'precedents' }), 'secondary')),
    hint('Exact reactions first, then source groups with similar sites, then similarity-weighted support. Each source group gets one vote.'),
    el('details', '', el('summary', '', 'Matched bond changes and graph checks'),
      ...data.context.anchors.map(a => el('p', 'mono', a)), ...data.context.warnings.map(warning),
      ...Object.entries(data.exclusions).map(([k, n]) => hint(n + ' · ' + k.replaceAll('_', ' ')))));
  for (const well of data.wells) {
    const m = well.material;
    const title = row(el('strong', '', well.number === 1 ? '1 · Reference' : 'Well ' + well.number),
      button(m.name, '', () => actions.lookup(m.substance_id), 'rg-chip'));
    if (well.number > 1) title.append(button('Exclude', 'close', () => exclude(m), 'secondary'));
    const block = el('article', 'rg-item', title,
      hint([m.cas, m.supplier_status, well.motif.replaceAll('_', ' ')].filter(Boolean).join(' · ')),
      hint(well.parents + ' source groups · ' + well.exact_parents + ' exact · ' +
        well.near_parents + ' with local similarity ≥ ' + data.near_threshold.toFixed(2)),
      ...m.warnings.map(warning));
    if (well.cross_motif) block.append(warning('Different activation chemistry. Review the full recipe.'));
    if (well.general_parents) block.append(warning('General use only · ' + well.general_parents +
      ' source groups for other reactions. No matching reaction precedent.'));
    const examples = well.general_example ? [{ reported: well.general_example }] : well.examples;
    for (const ex of examples) {
      const r = ex.reported;
      const outcome = r.outcomes.map(o => [o.outcome_type, o.value ?? o.raw_value, o.unit].filter(x => x != null).join(' ')).join(' · ');
      const record = el('details', '', el('summary', '',
        well.general_example ? 'Example from other chemistry' :
          ex.corpus.replaceAll('_', ' ') + ' · ' + (ex.exact_reaction ? 'Exact reaction' : 'Local similarity ' + ex.similarity.toFixed(2))),
        hint(r.reference || r.source_record_id), el('p', 'mono', r.reaction_smiles),
        hint('Reported components · ' + r.conditions.components.map(c =>
          c.identifiers.map(i => i.value).join(' / ') || 'unknown').join(' + ')),
        hint(outcome || 'No reported outcome'), ...r.warnings.map(warning),
        el('p', 'mono', r.observation_id),
        el('details', '', el('summary', '', 'Original conditions and outcomes'),
          el('p', 'mono', JSON.stringify({ conditions: r.conditions, outcomes: r.outcomes }, null, 2))));
      block.append(record);
    }
    view.append(block);
  }
  view.append(...data.warnings.map(warning));
  return view;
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

function pooledComparison(data, payload, actions) {
  const body = el('div', 'rg-section');
  const details = el('details', 'rg-pooled', el('summary', '', 'Compare with all Roche data'), body);
  const pooled = { ...payload };
  for (const key of ['reaction_smiles', 'reaction', 'partners', 'catalyst', 'ligand']) delete pooled[key];
  details.ontoggle = () => {
    if (!details.open) return body.replaceChildren();
    actions.renderInto(body, () => actions.request('hte', pooled), other => {
      const keys = ['query', 'role', 'precursor', 'objective', 'budget', 'sourcing', 'minimum_experiments',
        'catalog_revision', 'registry_version', 'product_version', 'reviews_version', 'source_sha256',
        'schema_version', 'selection_version', 'profile_version', 'screening_version', 'rdkit_version'];
      if (other.context || keys.some(k => data[k] !== other[k]) ||
          JSON.stringify(data.exclude) !== JSON.stringify(other.exclude)) {
        return warning('The data or settings changed. Refresh the panel before comparing.');
      }
      const cell = well => {
        if (!well) return el('td', '', hint('Unfilled'));
        const n = well.behavior?.experiments;
        const support = well.number === 1 ? 'Reference' : n == null ? 'No data' : n + (n === 1 ? ' ELN' : ' ELNs');
        return el('td', '', row(well.material.name, hint(support)));
      };
      const rows = el('tbody');
      for (let i = 0; i < Math.max(data.wells.length, other.wells.length); i++) {
        rows.append(el('tr', '', el('th', '', String(i + 1)), cell(data.wells[i]), cell(other.wells[i])));
      }
      return el('div', 'rg-section',
        hint('The broader comparison pools evidence across reactions. Matched ELNs count experiments with the reference. ' +
          'They do not predict performance. The CSV and chat draft keep the selected context.'),
        el('table', '', el('thead', '', el('tr', '', el('th', '', 'Well'),
          el('th', '', 'Selected context'), el('th', '', 'All Roche data'))), rows));
    });
  };
  return details;
}

// Make the selected materials visible together in a narrow workspace. A row
// goes to the existing card so structures and evidence stay in one place.
function proposalList(wells, grid) {
  const heading = row(el('strong', '', 'Proposed materials'));
  const list = el('div', 'rg-proposals', heading);
  const preview = 4;
  for (const [index, well] of wells.entries()) {
    const card = grid.children[index];
    card.tabIndex = -1;
    const jump = button('', '', () => {
      card.focus({ preventScroll: true });
      card.scrollIntoView({ block: 'nearest' });
    }, 'rg-jump');
    jump.append(el('span', 'hint', well.number), el('span', '', well.material.name),
      el('span', 'hint', strategy[well.strategy]), icon('chevron', 14));
    jump.title = 'View details for well ' + well.number;
    jump.hidden = index >= preview;
    list.append(jump);
  }
  if (wells.length > preview) {
    const more = button('Show all ' + wells.length, '', () => {
      const show = more.getAttribute('aria-expanded') === 'false';
      for (const entry of [...list.children].slice(preview + 1)) entry.hidden = !show;
      more.textContent = show ? 'Show first ' + preview : 'Show all ' + wells.length;
      more.setAttribute('aria-expanded', String(show));
    }, 'soft right');
    more.setAttribute('aria-expanded', 'false');
    heading.append(more);
  }
  return list;
}

function panel(data, payload, name, qualifier, actions, exclude) {
  const { budget, role, precursor, sourcing, objective, eligible, unfilled, wells, context } = data;
  const filled = wells.length + ' of ' + budget + ' wells';
  const requirement = objective === 'performance' ? 'higher LC area picks' : 'matched picks';
  const draft = 'Review the proposed ' + role + ' HTE panel for ' + name + ' (' + payload.query + ') in the reagent library. ' +
    'Use the ' + objective + ' objective. ' + methods[objective] + ' ' +
    (context ? 'Limit Roche evidence to ' + contextLabel(context, true) + '. ' : '') +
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
    row(button('Download CSV', 'download', () => download(data), 'secondary'), actions.draft(draft, actions)));
  const result = el('div', 'rg-section', el('p', 'rg-method', methods[objective]), summary);
  if (context) result.append(hint('Roche · ' + context.matched_contexts +
    (context.matched_contexts === 1 ? ' matched context' : ' matched contexts') + ' · ' + counts(context)));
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
  const graph = context?.handles;
  const diagnostics = graph?.warnings || [];
  result.append(hint(data.warnings.filter(w => !diagnostics.includes(w)).join(' ')));
  if (graph) {
    const graphDetails = el('details', '', el('summary', '', 'Reaction graph diagnostics'),
      hint('Evidence · ' + graph.evidence_quality.replaceAll('_', ' ')),
      ...graph.participants.map(p => hint(p.chemist_label + ' · ' + p.canonical_signature)),
      ...diagnostics.map(code => el('div', 'mono', code)));
    if (diagnostics.length) {
      result.append(warning('Review the atom correspondence and reacting sites before using these matches.'));
    }
    result.append(graphDetails);
  }
  if (wells.length > 1) result.append(proposalList(wells, grid));
  result.append(screening);
  if (context) result.append(pooledComparison(data, payload, actions));
  result.append(grid);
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
