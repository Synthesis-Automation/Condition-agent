// Shared resolver, product catalog, Pd panel and local review workspace.
import { $, el, button, picture, components, loading, copyButton } from './ui.js';
import { graphReview, reportedForm, reviewWorkspace, supplierEvidence, supplierLeads } from './review.js';

const label = (value) => value.replaceAll('_', ' ').toLowerCase();
const hint = (text) => el('p', 'hint', text);
const warning = (text) => el('p', 'rg-warning', text);
const row = (...children) => el('div', 'rg-row', ...children);
const section = (title, ...children) => el('section', 'rg-section', el('h3', '', title), ...children);
const fold = (title, ...children) => el('details', '', el('summary', '', title), ...children);
const tag = (text, caution = false) => el('span', caution ? 'tag rg-caution' : 'tag', text);
const roles = (c) => c.possible_roles.map(label).join(', ');
const id = (c) => c.cas ? 'CAS ' + c.cas : c.substance_id;
const chip = (title, fn) => button(title, '', fn, 'rg-chip');
const pageSize = 20;
const score = n => n?.tanimoto == null ? 'unavailable' : n.tanimoto.toFixed(3);
const nameScopes = ['roche-v2.1', 'full', 'expanded-conditions/cbyd', 'expanded-conditions/hitea',
  'expanded-conditions/uspto_condition_reactions_cleaned', 'patent-routes'];

function source(url, title) {
  if (!url?.startsWith('https://')) return el('span', 'hint', url || '');
  const a = el('a', '', title || new URL(url).hostname);
  a.href = url;
  a.target = '_blank';
  a.rel = 'noopener noreferrer';
  return a;
}

// The flattened identifiers and row.ids both follow original component order.
// A display alias may have been enriched. Never use it to create a second claim.
export function ingredientButtons(record, open, library = '', scope = '') {
  const box = el('div', 'source-names rg-row');
  const ref = library ? library + ':' + record.ref : record.ref;
  const raw = record.identifiers.filter(i => String(i.value ?? '').trim());
  let index = 0;
  for (const { name, ids } of components(record)) {
    if (!ids.length) {
      box.append(el('span', 'hint', name));
      continue;
    }
    const claims = raw.slice(index, index + ids.length);
    index += ids.length;
    const params = {}, choices = [];
    ids.forEach((value, i) => {
      const kind = claims[i]?.identifier_type;
      const field = ['smiles', 'cas', 'mfcd'].includes(kind) ? kind : 'query';
      if (params[field] === value) return;
      choices.push({ field, value });
      params[field] = value;
    });
    const repeated = choices.length > Object.keys(params).length;
    const trigger = chip(name, () => open({ ...(repeated ? {} : params), ...(scope ? { scope } : {}) },
      { ref, ids, choices: repeated ? choices : null }));
    trigger.title = 'Look up ' + ids.join(' / ');
    box.append(trigger);
  }
  const salt = record.salt_context;
  if (salt?.status === 'partitioned' && salt.witness_id && salt.slots?.length > 1) {
    const groups = fold('Possible salts · ' + salt.slots.length + ' matching fields',
      hint('The same patent, reaction and agent structures match these complete USPTO-Condition fields. ' +
        'The patent route itself reports separate ions. The materials may belong to different steps or workup.'));
    groups.className = 'rv-salt-ref';
    for (const item of salt.slots) {
      const inspect = () => open({ query: item.substance_id },
        { ref, inferredIons: item.smiles.split('.'), witness: salt.witness_id });
      groups.append(row(chip(item.name, inspect), el('code', 'mono', item.smiles)));
    }
    groups.append(el('code', 'mono', salt.witness_id));
    box.append(groups);
  }
  if (salt?.status === 'held' && salt.witness_id &&
      ['conflicting_partition', 'unsupported_source_slots'].includes(salt.reason)) {
    const held = fold('Ion grouping held for review',
      hint(salt.reason === 'conflicting_partition' ? 'Matching source records disagree about the grouping.'
        : 'At least one source field lacks a complete, verified identity.'),
      el('code', 'mono', salt.witness_id));
    held.className = 'rv-salt-ref';
    box.append(held);
  }
  if (salt?.status === 'held' && salt.source_review) {
    const review = fold('Salt identity held for review', graphReview(salt.source_review, source),
      el('code', 'mono', salt.ions.join(' · ')));
    if (salt.witness_id) review.append(hint('Matching whole field in USPTO-Condition'),
      el('code', 'mono', salt.witness_id));
    review.className = 'rv-salt-ref';
    box.append(review);
  }
  if (salt?.status === 'candidate' && salt.substance_id && salt.ions?.length) {
    const inspect = () => open({ query: salt.substance_id }, { ref, inferredIons: salt.ions, witness: salt.witness_id,
      wholeGraphOnly: salt.reason === 'intact_graph_only' });
    const trigger = button('Inferred salt candidate · ' + (salt.name || salt.substance_id), '', inspect,
      'rg-chip rv-inferred');
    trigger.title = 'Inspect a possible grouping of ' + salt.ions.join(' · ');
    box.append(trigger);
    if (salt.witness_id) {
      const witness = fold('USPTO-Condition match',
        hint('The same patent, reaction and agent structures match a record with the salt in one field.'),
        el('code', 'mono', salt.witness_id));
      witness.className = 'rv-salt-ref';
      box.append(witness);
    }
  }
  if (!box.childElementCount) box.append('No ingredients listed');
  return box;
}

function field(title, control) {
  return el('label', '', title, control);
}
function input(name, placeholder, value = '') {
  return Object.assign(el('input'), { name, placeholder, value, spellcheck: false, autocomplete: 'off' });
}
function select(name, first, choices, value = '') {
  const control = el('select');
  control.name = name;
  control.append(new Option(first, ''));
  for (const choice of choices) control.append(new Option(name === 'scope' ? choice : choice.replaceAll('_', ' '), choice));
  control.value = value;
  return control;
}
function submit(title) {
  const b = button(title, 'search', null, 'primary');
  b.type = 'submit';
  return b;
}
function values(form) {
  return Object.fromEntries([...new FormData(form)].map(([k, v]) => [k, v.trim()]).filter(([, v]) => v));
}

// Each request owns its loading node. Late responses cannot replace newer results.
async function renderInto(container, task, render) {
  const pending = loading('Reading local evidence…');
  container.replaceChildren(pending);
  try {
    const data = await task();
    if (pending.parentNode === container) container.replaceChildren(render(data));
  } catch (error) {
    pending.replaceWith(warning(error.message), button('Retry', '', () => renderInto(container, task, render), 'secondary'));
  }
}

export function reagentLibrary(api, { getDraftAction, filterPrecedents, onOpen, onClose }) {
  const dialog = $('reagent-dialog'), page = $('reagent-page'), back = $('reagent-back');
  const tabs = dialog.querySelectorAll('[data-tool]');
  const close = $('reagent-close');
  const expand = button('', 'expand', () => {
    $('shell').classList.toggle('tool-wide');
    syncWidth();
  }, 'icon rg-expand', 'Expand panel');
  function syncWidth() {
    const wide = !dialog.matches(':modal') && $('shell').classList.contains('tool-wide');
    expand.setAttribute('aria-pressed', String(wide));
    expand.title = wide ? 'Restore panel width' : 'Expand panel';
  }
  close.before(expand);
  const history = [];
  const request = (tool, payload) => api('reagents/' + tool, payload);
  let options;
  function header(tool) {
    const designer = tool === 'hte' || tool === 'designer';
    const title = designer ? 'HTE designer' : 'Reagent library';
    $('reagent-title').textContent = title;
    close.setAttribute('aria-label', 'Close ' + title);
    syncWidth();
    dialog.querySelector('nav').hidden = designer;
    tabs.forEach(b => b.setAttribute('aria-pressed', String(b.dataset.tool === tool)));
    if (!dialog.matches(':modal')) onOpen?.(designer ? 'designer' : tool);
  }
  function show(node, remember = true, scroll = 0) {
    if (remember && page.firstChild) history.push({ node: page.firstChild, scroll: page.scrollTop });
    if (history.length > 12) history.shift();
    back.hidden = !history.length;
    header(node.dataset.tool);
    page.replaceChildren(node);
    page.scrollTop = scroll;
  }
  back.onclick = () => {
    const previous = history.pop();
    show(previous.node, false, previous.scroll);
  };
  close.onclick = () => dialog.close();
  function reset() {
    history.length = 0;
    page.replaceChildren();
    back.hidden = true;
    if (expand.getAttribute('aria-pressed') === 'true') $('shell').classList.remove('tool-wide');
    expand.setAttribute('aria-pressed', 'false');
  }
  dialog.onclose = () => {
    if (dialog.open) return;
    reset();
    onClose?.();
  };

  function visit(tool, params = {}, origin = null) {
    const node = el('div', 'rg-content');
    node.dataset.tool = tool;
    show(node);
    if (tool === 'coverage' || tool === 'review') {
      reviewWorkspace(node, params, actions);
      return;
    }
    if (tool === 'neighbors') {
      renderInto(node, () => import('./neighbors.js'), mod => mod.neighborView(params, actions));
      return;
    }
    if (tool === 'hte') {
      renderInto(node, () => import('./hte.js'), mod => mod.hteView(params, actions));
      return;
    }
    if (tool === 'ligand') {
      renderInto(node, () => request('ligand', { ligand: params.ligand }),
        data => screenView(data, params, actions));
      return;
    }
    if (origin?.choices) {
      node.append(section('Recorded in ' + origin.ref,
        hint('This component has several identifiers of the same type. Choose one to inspect individually.'),
        row(...origin.choices.map(({ field, value }) =>
          chip(value, () => visit('lookup', { ...params, [field]: value }))))));
      return;
    }
    const form = el('form', 'rg-search'), result = el('div', 'rg-results');
    result.setAttribute('aria-live', 'polite');
    node.append(form, result);
    const designer = tool === 'designer', lookup = tool === 'lookup' || designer, products = tool === 'products';
    const term = lookup ? input('query', 'Name, abbreviation, CAS, ID or product code', params.query)
      : input('text', products ? 'Name, code or component' : 'Partial name or alias', params.text);
    const line = row(field(designer ? 'Reference material' : lookup ? 'Material' : 'Search', term));
    if (lookup) {
      if (params.example) {
        const badge = el('span', 'tag rg-example', 'Example');
        term.before(badge);
        form.addEventListener('input', () => badge.remove(), { once: true });
      }
      // Discard the previous report on edit. A pending lookup must never
      // launch a panel or show actions for a different reference.
      form.oninput = () => result.replaceChildren();
      const more = fold('More identifiers and source', el('div', 'rg-fields',
        field('CAS number', input('cas', '64-17-5', params.cas)),
        field('MDL number', input('mfcd', 'MFCD00012453', params.mfcd)),
        field('SMILES', input('smiles', 'CCO', params.smiles)),
        field('Supplier for product code', select('supplier', 'Unspecified', options.suppliers, params.supplier)),
        field('Co-reported ligand', input('ligand', 'Ligand name', params.ligand)),
        field('Name scope', select('scope', 'General',
          [...new Set([...nameScopes, params.scope].filter(Boolean))], params.scope))));
      more.open = !!(params.smiles || params.supplier || params.ligand || params.scope || params.cas || params.mfcd);
      line.append(submit(designer ? 'Start panel' : 'Identify'));
      const names = designer ? ['XPhos Pd(crotyl)Cl', 'XPhos', 'K2CO3', 'THF'] :
        ['XPhos', 'K2CO3', 'EtOH', 'XPhos Pd(crotyl)Cl', 'BINAP', 'Pd/C', 'HATU'];
      const examples = row(el('span', 'hint', 'Try'), ...names.map(query =>
        chip(query, () => visit(tool, { query }))));
      if (designer) {
        form.append(el('h3', '', 'Choose a reference for your screen'),
          hint('Enter a reagent, ligand or preformed complex. The designer varies one factor at a time.'));
      }
      form.append(line, more, examples);
    } else {
      line.append(field('Possible role', select('role', 'Any role', options.roles, params.role)));
      if (products) line.append(
        field('Supplier', select('supplier', 'All suppliers', options.suppliers)),
        field('Form', select('form', 'All forms', options.forms)));
      line.append(submit('Search'));
      form.append(line);
      if (products) form.append(row(button('Browse supplier leads', '',
        () => visit('review', { kind: 'leads', state: '' }), 'rg-chip'),
        hint('Local structure matches are separate from the product catalog.')));
    }
    function run(offset = 0, record = null) {
      const query = values(form);
      if (lookup && !query.query && !query.cas && !query.smiles && !query.mfcd) {
        result.replaceChildren(hint('Enter a material, CAS number, MDL number or SMILES.'));
      } else if (tool === 'search' && !query.text && !query.role) {
        result.replaceChildren(hint('Choose a possible role or enter part of a name to explore the registry.'));
      } else if (lookup) {
        renderInto(result, () => request('lookup', query), data => {
          if (!designer) return reportView(data, query, record, actions);
          // Use the canonical reference, supported roles and locked precursor from
          // the same identity check as the library. Keep the report for Back.
          const context = screenContext(data, query, record);
          const { panel } = context;
          const report = reportView(data, query, record, {
            ...actions, lookup: query => visit('designer', { query }),
          }, context);
          if (panel && !panel.qualifier && node.isConnected && dialog.open) visit('hte', panel);
          else if (!panel && data.substance)
            report.prepend(warning('This material has no supported HTE role. Check its identity or try another reference.'));
          return report;
        });
      } else if (products) {
        renderInto(result, () => Object.keys(query).length ? request(tool, query) : options,
          data => productList(data.listings, actions));
      } else {
        renderInto(result, () => request(tool, { ...query, offset, limit: pageSize }),
          data => registryView(data, actions, offset, run));
      }
      if (node.isConnected) page.scrollTop = 0;
    }
    form.onsubmit = event => { event.preventDefault(); run(); };
    if (!lookup) form.onchange = event => { if (event.target.tagName === 'SELECT') run(); };
    if (!designer || Object.keys(params).length) run(0, origin);
    else term.focus();
  }

  const actions = {
    visit, request, getDraftAction, filterPrecedents, renderInto, source, cautions, draft, precedentExamples,
    async original(library, sha256, ref) {
      const [row] = await api('evidence', { library, sha256, refs: [ref] });
      if (row?.id !== ref) throw new Error('The original ID does not match the requested observation.');
      return row;
    },
    lookup: query => visit('lookup', { query }),
    afterDecision() {
      // Older reports may contain outdated identities or a stale revision.
      history.length = 0;
      back.hidden = true;
      request('products', {}).then(data => { options = data; }).catch(() => {});
    },
  };
  tabs.forEach(b => b.onclick = () => visit(b.dataset.tool));
  return async function open(params = { query: 'XPhos', example: true }, origin, tool = 'lookup') {
    // A source record may already be in the browser's modal layer. Keep its
    // ingredient lookup above that record, but let sidebar tools share the chat.
    const modal = $('modal').matches(':modal');
    if (dialog.open && dialog.matches(':modal') !== modal) dialog.close();
    if (!dialog.open) {
      reset();
      if (modal) dialog.showModal();
      else dialog.show();
    }
    if (options) return visit(tool, params, origin);
    header(tool);
    tabs.forEach(b => b.disabled = true);
    const pending = loading('Opening the reagent library…');
    page.replaceChildren(pending);
    try {
      options = await request('products', {});
    } catch (error) {
      pending.replaceWith(warning(error.message), button('Retry', '', () => open(params, origin, tool), 'secondary'));
      return;
    }
    tabs.forEach(b => b.disabled = false);
    if (!pending.isConnected || !dialog.open) return;
    page.replaceChildren();
    visit(tool, params, origin);
  };
}

function registryView({ hits, has_more }, { lookup }, offset, run) {
  const box = section('Registry matches', hint('Possible roles describe the chemical. Check its role in the experiment.'));
  if (!hits.length) box.append(hint('No matches. Try a shorter name or clear the role filter.'));
  for (const { substance: c, products } of hits) {
    const item = button('', '', () => lookup(c.substance_id), 'rg-hit');
    item.append(el('span', '', el('strong', '', c.name), hint([id(c), roles(c)].filter(Boolean).join(' · '))),
      el('span', 'hint', products.map(([supplier, code]) => supplier + ' ' + code).join(' · ')));
    box.append(item);
  }
  if (offset || has_more) {
    const prev = button('Previous', 'back', () => run(offset - pageSize), 'secondary');
    const next = button('Next', '', () => run(offset + pageSize), 'secondary');
    prev.disabled = !offset;
    next.disabled = !has_more;
    box.append(row(prev, hint((offset + 1) + '–' + (offset + hits.length)), next));
  }
  return box;
}

const links = {
  linked: 'Identity linked', active_ingredient: 'Active ingredient only', composition_only: 'Composition only',
  cas_only: 'CAS only', conflict: 'Conflict', unlinked: 'Unlinked',
};

function productList(listings, { visit }, current = {}) {
  const grid = el('div', 'rg-grid');
  for (const { product: p, status } of listings) {
    const same = p.code === current.query && p.supplier === current.supplier;
    const code = p.supplier + ' · ' + p.code;
    const item = el('article', 'rg-item', row(
      same ? el('strong', '', code) : chip(code, () => visit('lookup', { query: p.code, supplier: p.supplier })),
      tag(links[status] || label(status), status !== 'linked')),
      el('strong', '', p.name), hint([p.form, p.cas && 'CAS ' + p.cas].filter(Boolean).join(' · ')),
      el('p', '', p.details));
    if (p.components.length) item.append(hint('Contains ' + p.components.join(' · ')));
    if (p.conflict) item.append(warning(p.conflict));
    item.append(row(source(p.url, 'Supplier record ↗'), hint(p.as_of),
      p.conflict_url ? source(p.conflict_url, 'Conflicting source ↗') : ''));
    grid.append(item);
  }
  return section('Supplier products · ' + listings.length, listings.length ? grid :
    hint('No products match these filters. Try the registry for broader coverage.'));
}

function draft(text, actions, title = 'Add to chat draft') {
  const add = actions.getDraftAction();
  if (!add) return '';
  const error = el('span', 'error');
  return row(button(title, 'chat', () => {
    try { add(text); } catch (e) { error.textContent = e.message; }
  }, 'secondary'), error);
}

function checkStock(params, actions) {
  const target = el('div', 'rg-stock');
  const check = () => renderInto(target, () => actions.request('lookup', { ...params, stock: true }), data => {
    if (!data.stock) return hint('Stock unchecked. A unique registered structure is required.');
    const result = el('div', '');
    for (const [title, item] of [['Local list', data.stock.local], ['Supplier index', data.stock.supplier_snapshot]]) {
      const text = title + ' · ' + label(item.status) + (item.occurrence_count ? ' × ' + item.occurrence_count : '');
      result.append(item.records.length ? fold(text, ...item.records.map(r =>
        hint(Object.entries(r).map(([k, v]) => k + ' = ' + v).join(' · ')))) : hint(text));
      if (item.error) result.append(warning(item.error));
    }
    result.append(hint('Exact structure matches in offline lists. Current quantity, packaging and availability are unknown.'));
    return result;
  });
  return { target, trigger: button('Check stock', 'database', check, 'secondary') };
}

function identityEvidence(data, origin, actions) {
  const c = data.substance;
  const details = fold('Identity evidence');
  if (c) {
    details.append(el('code', 'mono', c.substance_id));
    if (c.aliases.length) details.append(hint('Also known as ' + c.aliases.join(' · ')));
    if (c.smiles) details.append(el('div', 'mono', c.smiles));
    if (c.sources.length) details.append(row(...c.sources.map(url => source(url))));
    const supplied = data.identity.claims.filter(c => ['name', 'cas', 'smiles', 'mfcd'].includes(c.kind));
    const ids = [...new Set([...(origin?.ids || []), ...supplied.map(c => c.value),
      c.cas, c.name, ...c.aliases, c.smiles].filter(Boolean))];
    const choice = el('select');
    ids.forEach(value => choice.append(new Option(value, value)));
    details.append(
      row(field(origin?.inferredIons ? 'Exact identifier to search' : 'Exact recorded identifier', choice),
        button('Filter precedents', 'filter', () => actions.filterPrecedents(choice.value), 'secondary')),
      hint('Edit the active filters before searching. Only the selected spelling will match.'));
  }
  for (const claim of data.identity.claims)
    details.append(hint([claim.kind, claim.value, label(claim.status), label(claim.matched_as || ''),
      ...claim.candidates].filter(Boolean).join(' · ')));
  if (data.identity.paired_name) {
    const pair = data.identity.paired_name;
    details.append(hint('This source spelling requires the exact structure. ' + pair.reason),
      source(pair.source, 'Reference for the structure ↗'));
  }
  details.append(hint('Registry ' + data.registry_version + ' · ' + data.product_version));
  return details;
}

const cautions = {
  DISPUTED_REGISTRY_IDENTITY: 'Supplier evidence conflicts with this registry name and CAS. The identity is held for review.',
  SUPPLIER_REQUIRED: 'Select the supplier and code below to check this product.',
  PRODUCT_IDENTITY_UNCONFIRMED: 'This listing has no confirmed chemical identity.',
  COMPOSITION_IS_NOT_ONE_SUBSTANCE: 'This product contains multiple materials.',
  PRODUCT_CONFLICT: 'Supplier records disagree. Check the conflicting sources below.',
  RATIO_AND_PREMIX_UNKNOWN: 'The ratio and premixing of the reported components are unknown.',
  CONTRADICTORY_IDENTIFIERS: 'The supplied identifiers point to different substances.',
  UNCORROBORATED_IDENTIFIER: 'At least one identifier could not be verified.',
  BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION: 'A bound ligand does not imply a separate ligand addition.',
  FORM_MATCH_ONLY_COMPATIBILITY_UNTESTED: 'Check reaction compatibility before using another complex with this precursor.',
  FORMULATION_DISTINCT_FROM_ACTIVE_INGREDIENT: 'Check the formulation separately from the active ingredient.',
  REPEATED_OR_UNSUPPORTED_IDENTIFIER: 'The source includes repeated or unsupported identifiers. Check the original record.',
  STRUCTURE_MISMATCH: 'The reported structure differs from the registry structure.',
  CHARGED_FRAGMENT_CHECK_WHOLE_FORM: 'Only a charged fragment is recorded. Confirm the full material and counterions.',
  DIFFERENT_BOUND_LIGANDS: 'Different complexes identify distinct bound ligands for this label. A single alias would merge these forms.',
  INCOMPLETE_REGISTRY_GRAPH: 'The registry structure is incomplete or may lack ions. Drawing and stock checks are paused until the full composition is verified.',
  DISPUTED_REGISTRY_GRAPH: 'The registry structure disagrees with the source identity. Drawing and stock checks are paused until the conflict is resolved.',
};

function screenContext(data, params, origin) {
  const activeOnly = data.substance && params.supplier && data.listings.some(e => e.status === 'active_ingredient');
  const qualifier = origin?.inferredIons ? 'The proposed salt grouping in ' + origin.ref + ' remains unconfirmed.'
    : activeOnly ? 'Compare the active ingredient alone. Check the original formulation separately.' : '';
  const panel = data.hte_options && { options: data.hte_options, name: data.substance.name, qualifier, precedents: data.precedents_available };
  return { activeOnly, qualifier, panel };
}

function precedentExamples(query, actions) {
  const reactant = input('reactant', 'Optional exact reactant SMILES');
  const form = el('form', 'rg-row', field('Reactant', reactant), submit('Find reported uses'));
  const target = el('div', 'rg-report');
  form.onsubmit = event => {
    event.preventDefault();
    const params = { query, reactant: reactant.value.trim() };
    actions.renderInto(target, () => actions.request('precedents', params), data => {
      const view = el('div', 'rg-report', ...data.warnings.map(hint));
      for (const source of data.sources) {
        const block = section(source.corpus.replaceAll('_', ' '));
        if (source.issue) block.append(warning(source.issue));
        else if (!source.examples.length) block.append(hint('No matching examples found in this search.'));
        for (const item of source.examples) {
          const outcomes = item.outcomes.map(o => [label(o.outcome_type || 'reported value'),
            o.value ?? o.raw_value ?? 'unreported', o.unit].filter(v => v != null).join(' '));
          const roles = [...new Set(item.components.map(c => c.source_role_hint || 'unspecified'))];
          const ingredients = item.conditions.components.map(c =>
            c.identifiers.map(i => i.value).join(' / ') || 'unknown').join(' + ');
          block.append(fold(outcomes.join(' · ') || 'No reported outcome',
            hint(item.reference || item.source_record_id),
            hint('Reported field · ' + roles.join(', ') + ' · Graph ' + item.graph_status),
            el('p', 'mono', item.reaction_smiles || 'Reaction structure unavailable'),
            hint('Reported components · ' + ingredients),
            ...item.warnings.map(warning), el('p', 'mono', item.observation_id),
            copyButton(item.observation_id, 'Copy observation ID'),
            fold('Original conditions and outcomes', el('p', 'mono', JSON.stringify({
              conditions: item.conditions, outcomes: item.outcomes,
            }, null, 2)))));
        }
        if (source.truncated) block.append(hint('Showing a sample in source order. Narrow by reactant for more specific examples.'));
        view.append(block);
      }
      return view;
    });
  };
  return fold('Reported uses in Precedent Lab', form, target);
}

function reportView(data, params, origin, actions, context = screenContext(data, params, origin)) {
  const { lookup, visit } = actions;
  const c = data.substance;
  const title = c?.name || params.query || params.cas || params.smiles || params.mfcd;
  const warnings = [...new Set([...data.identity.warnings, ...data.warnings])];
  const held = warnings.some(code => ['INCOMPLETE_REGISTRY_GRAPH', 'DISPUTED_REGISTRY_GRAPH'].includes(code));
  const view = el('div', 'rg-report');
  if (origin?.inferredIons) {
    view.append(warning('Inferred salt candidate for ' + origin.ref + ' · ' + origin.inferredIons.join(' · ') +
      '. The source reports separate ions. The salt identity remains unconfirmed.'));
    if (origin.witness) view.append(hint('Corroborating USPTO-Condition record · ' + origin.witness));
    if (origin.wholeGraphOnly) view.append(hint('The complete graph appears in other records. No matching reaction confirms this grouping.'));
  } else if (origin) view.append(hint('Recorded in ' + origin.ref + ' · ' + origin.ids.join(' / ')));
  const { activeOnly, qualifier, panel } = context;
  const main = el('div', 'rg-main', row(el('h2', '', title),
    tag(activeOnly ? 'Active ingredient only' : label(data.status), activeOnly || data.status !== 'resolved')));
  if (c) {
    main.append(row(el('span', '', id(c)), roles(c) ? hint('Possible roles · ' + roles(c)) : ''));
    if (activeOnly) main.append(hint('The ID, structure and stock check apply only to the active ingredient in this product.'));
  } else if (data.status === 'ambiguous') {
    main.append(hint('Multiple identities fit. Check the candidates before choosing a material.'));
  } else if (data.status === 'unresolved') {
    main.append(hint('No confirmed identity.'), button('Find similar names', 'search',
      () => visit('search', { text: params.query }), 'secondary'));
  }
  const controls = row();
  if (data.similarity_roles?.length) {
    const find = () => visit('neighbors', {
      anchor: c, svg: data.svg, roles: data.similarity_roles, qualifier, panel,
    });
    controls.append(button('Find alternatives', 'branch', find, 'primary'));
  }
  if (panel) controls.append(button('Design HTE panel', 'grid', () => visit('hte', panel), 'secondary'));
  if (data.panel_ligand) {
    const anchor = data.bound_forms.find(f => f.substance_id === c.substance_id);
    const compare = () => visit('ligand', { ligand: data.panel_ligand, form: anchor?.precursor });
    controls.append(button('Compare ligands', 'compare', compare, data.similarity_roles?.length ? 'secondary' : 'primary'));
  }
  if (c) {
    const stock = checkStock(params, actions);
    if (!held) controls.append(stock.trigger);
    controls.append(copyButton(c.substance_id, 'Copy ID'));
    const material = [c.name, c.substance_id, params.supplier && (params.supplier + ' ' + params.query)]
      .filter(Boolean).join(' · ');
    const context = origin?.inferredIons ? ' as an unconfirmed salt candidate for ' + origin.ref
      : origin ? ' from ' + origin.ref : '';
    controls.append(draft('Check ' + material + context +
      ' in the reagent library. Suggest alternatives for an optimization screen and distinguish reported evidence from proposals.', actions));
    main.append(controls, stock.target);
  }
  main.append(identityEvidence(data, origin, actions));
  view.append(el('div', 'rg-profile', main, data.svg && !held ? picture(data.svg, title) : ''));
  if (data.precedents_available) view.append(precedentExamples(c.substance_id, actions));
  if (data.source_review) view.append(graphReview(data.source_review, source));
  if (data.reported_form) view.append(reportedForm(data.reported_form, source));
  for (const key of warnings) {
    if (data.source_review && key === 'SOURCE_GRAPH_REVIEW') continue;
    if (data.reported_form && ['FORM_EVIDENCE_ONLY', 'FORM_COMPONENT_CONFLICT'].includes(key)) continue;
    // These are explained beside their associated products and forms below.
    if (['BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION', 'FORM_MATCH_ONLY_COMPATIBILITY_UNTESTED',
      'FORMULATION_DISTINCT_FROM_ACTIVE_INGREDIENT'].includes(key)) continue;
    view.append(warning(cautions[key] || label(key)));
  }
  for (const record of [c, ...data.alternatives]) {
    if (record?.caution) view.append(el('div', 'rg-warning', record.caution,
      row(...record.sources.map(url => source(url)))));
  }
  const observation = data.ligand_observation;
  if (observation) {
    const text = 'Co-reported ligand ' + observation.ligand + ' · ' + observation.status;
    view.append(row(observation.status === 'bound' ? tag(text) : warning(text),
      observation.bound_ligand_id || '', source(observation.evidence, 'Evidence ↗')));
  }
  if (data.alternatives.length) {
    const list = section('Identities to review');
    for (const item of data.alternatives) list.append(row(
      chip(item.name, () => lookup(item.substance_id)), hint(id(item)),
      data.identity.suggestions.includes(item.substance_id) ? tag('Spelling suggestion', true) : ''));
    view.append(list);
  }
  if (data.components.length) {
    view.append(section('Reported components', row(...data.components.map(part =>
      chip(part.query + ' · ' + label(part.status), () => visit('lookup', { query: part.query, scope: data.scope }))))));
  }
  if (data.bound_forms.length) {
    const forms = data.bound_forms.map(f => {
      if (f.substance_id && f.substance_id === c?.substance_id)
        return chip(f.ligand + ' · bound', () => lookup(f.ligand_id || f.ligand));
      if (!f.substance_id && f.name === params.query) return hint(f.name + ' · reported label only');
      return chip(f.name, () => lookup(f.substance_id || f.name));
    });
    view.append(section('Bound ligand and complexes', row(...forms), hint(cautions.BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION),
      fold('Relationship sources', ...data.bound_forms.map(f => row(f.name, source(f.source))))));
  }
  if (data.same_precursor.length) view.append(section('Same precursor · different ligand',
    row(...data.same_precursor.map(f => chip(f.name, () => lookup(f.substance_id)))),
    hint(cautions.FORM_MATCH_ONLY_COMPATIBILITY_UNTESTED)));
  if (data.listings.length) view.append(productList(data.listings, actions, params));
  else if (c) view.append(hint('No supplier listing in this local catalog.'));
  if (c && data.pending_products?.length) {
    view.append(section('Proposed products · ' + data.pending_products.length,
      hint('These supplier records await review of the exact material and formulation.'),
      ...data.pending_products.map(p => row(source(p.url, p.supplier + ' · ' + p.code + ' ↗'),
        hint(p.name + ' · ' + p.form + ' · ' + p.as_of))),
      ...(data.supplier_checks || []).filter(c => c.source).map(c => supplierEvidence(c, source)),
      row(button('Review proposed products', '', () =>
        visit('review', { kind: 'proposals', text: c.substance_id, state: '' }), 'rg-chip'))));
  }
  if (data.supplier_leads?.length) view.append(supplierLeads(data.supplier_leads, actions));
  return view;
}

function screenView(data, { ligand, form }, actions) {
  const view = el('div', 'rg-screen', el('h2', '', 'Pd ligand comparisons · ' + ligand));
  const neighbors = row();
  for (const n of data.neighbors)
    neighbors.append(chip(n.name + ' · ' + score(n), () => actions.lookup(n.substance_id)));
  view.append(section('Free-ligand structure', hint('Tanimoto similarity to ' + ligand +
    ' using chiral Morgan fingerprints of radius 2. A score requires both structures.'), neighbors));
  const panel = section('Roche v2.1 · paired screens');
  view.append(panel);
  if (!data.contexts.length) {
    panel.append(hint(data.warning || 'No reported contexts for this ligand.'));
    return view;
  }
  const context = select('context', 'Choose a reported context', []);
  data.contexts.forEach(({ reaction, partners, anchor_wells }, i) => {
    context.append(new Option([reaction, partners.join(' + '), anchor_wells + ' wells'].join(' · '), i));
  });
  const precursor = select('form', 'All forms, separately', data.forms, data.forms.includes(form) ? form : '');
  const results = el('div', 'rg-comparison');
  results.setAttribute('aria-live', 'polite');
  const compare = () => {
    const selected = data.contexts[context.value];
    if (!selected) return results.replaceChildren();
    const params = { ligand, reaction: selected.reaction, partners: selected.partners, form: precursor.value };
    renderInto(results, () => actions.request('compare', params), report => pairedResults(report, actions));
  };
  context.onchange = precursor.onchange = compare;
  panel.append(hint('Context counts include all forms of ' + ligand +
    '. The source reports partner classes and reduced LC peak area. Exact substrates and isolated yields are unavailable.'),
    row(field('Reaction and partners', context), field('Precursor', precursor)), results);
  return view;
}

function pairedResults(report, actions) {
  const { ligand, comparisons, context, form_filter } = report;
  const list = el('div', 'rg-pairs', hint(report.context_rows.toLocaleString() + ' context rows · ' +
    report.eligible_panel_wells + ' eligible wells · ' + report.anchor_wells + ' with ' + ligand));
  if (!comparisons.length) {
    list.append(hint('No matched backgrounds for this selection. Try another form or context.'));
    return list;
  }
  list.append(hint('Higher, lower and tied count matching backgrounds on the same plate. Differences are candidate minus ' +
    ligand + ' in reduced LC area points, summarized by the median across plates.'));
  for (const item of comparisons) {
    const neighbor = report.neighbors.find(n => n.substance_id === item.candidate_id);
    const detail = fold('Matched wells · ' + item.evidence.length + ' shown',
      row(...[item.anchor_catalyst, item.candidate_catalyst]
        .map(name => chip(name, () => actions.lookup(name)))),
      hint('Median area across plates · ' + ligand + ' ' + item.plate_median_anchor_area.toFixed(2) +
        ' · ' + item.candidate + ' ' + item.plate_median_candidate_area.toFixed(2)));
    const wells = group => group.map(w => w.coordinate + ' (' + w.area.toFixed(2) + ')').join(', ');
    for (const pair of item.evidence) {
      detail.append(el('div', 'rg-pair',
        el('strong', '', pair.experiment + ' · plate ' + pair.plate),
        el('p', '', ligand + ' ' + wells(pair.anchor) + ' · ' + item.candidate + ' ' + wells(pair.candidate)),
        hint(pair.background.map(([name, value]) => name + ' = ' + (value ?? 'unreported')).join(' · '))));
    }
    const metric = (name, value) => el('span', 'rg-stat', hint(name), el('strong', '', String(value)));
    const block = el('article', 'rg-item', row(chip(item.candidate, () => actions.lookup(item.candidate_id)),
      tag(item.form), hint('Tanimoto ' + score(neighbor)), hint(item.matched_groups + ' backgrounds · ' + item.plates + ' plates · ' +
        item.experiments + ' experiments')),
      el('div', 'rg-metrics',
        metric('Higher', item.candidate_higher), metric('Lower', item.candidate_lower), metric('Tied', item.ties),
        metric('Median Δ', item.plate_median_delta.toFixed(2)),
        metric('Median |Δ|', item.plate_median_absolute_delta.toFixed(2))),
      detail);
    list.append(block);
  }
  list.append(draft('Compare alternatives to ' + ligand + ' using the Roche v2.1 screen for ' +
    context.reaction + ' with ' + context.partners.join(' + ') +
    (form_filter ? ' and ' + form_filter : ', keeping precursor forms separate') +
    '. Cite matched wells and distinguish structural similarity from measured LC area and proposed optimization choices.', actions));
  return list;
}
