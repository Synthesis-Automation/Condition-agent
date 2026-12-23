import {
  $,
  el,
  icon,
  icons,
  button,
  picture,
  modal,
  close,
  empty,
  loading,
  notice,
  copyButton,
  stage,
  compactRecord,
  ingredients,
  identifiers,
  sourceNotes,
  outcomes,
  request,
} from './ui.js';
import { retained, togglePreference } from './evidence.js';

let routes;

const limit = 8;
const compact = matchMedia('(max-width: 1000px)');
const imageCache = new Map();
// A pair is a temporary view. Keep it out of saved notes, exports and model turns.
const comparisons = new WeakMap();
let config,
  storageKey,
  lastSaved,
  current,
  running,
  saved = [],
  offset = 0;
let version = 0,
  queryVersion = 0,
  pinVersion = 0,
  evidenceVersion = 0;
const api = (url, body, method) => request(url, config?.token, body, method);
const example = (id) => config.examples.find((item) => item.id === id);
const defaults = (e) => ({ formed_bond: e.formed_bond, site: e.site });
const activeExample = () => example(current.example);
const pinFor = (ref) => current.pins.find((item) => item.ref === ref);
const noImage = ({ svg, ...data }) => data;
const libraryNames = { expanded: 'Expanded conditions', patents: 'Patent routes' };
const activeLibrary = () => Object.keys(config.libraries).find(
  (key) => config.libraries[key].sha256 === config.dataset.sha256,
);
const targetName = () => current.product ? 'Target product' : 'Target reaction';
const hasBoth = () => !!(config.libraries.expanded && config.libraries.patents);

function read(key) {
  try {
    return JSON.parse(localStorage.getItem(key));
  } catch {
    return null;
  }
}
function write(key, value) {
  try {
    localStorage.setItem(key, JSON.stringify(value));
  } catch {
    notice('Browser storage is full or disabled. Export to keep this investigation.');
  }
}
function save() {
  // A stale tab must not overwrite answers that another tab has already saved.
  try {
    if (localStorage.getItem(storageKey) !== lastSaved) {
      notice('Another tab changed this workspace. Export this copy before reloading.');
      return;
    }
    const state = JSON.stringify({ active: current.id, saved });
    localStorage.setItem(storageKey, state);
    lastSaved = state;
  } catch {
    notice('Browser storage is full or disabled. Export to keep this investigation.');
  }
}
function sidebar(open) {
  $('shell').classList.toggle('open', compact.matches && open);
  $('shell').classList.toggle('minimal', !compact.matches && !open);
  document.querySelector('main').inert = compact.matches && open;
  $('toggle').setAttribute('aria-expanded', String(open));
}
function theme(dark) {
  document.documentElement.classList.toggle('dark', dark);
  $('theme').replaceChildren(icon(dark ? 'sun' : 'moon'), dark ? 'Light mode' : 'Dark mode');
}
function newItem(e = null) {
  const name = e ? e.id + ' · ' + e.family : 'New investigation';
  const i = {
    id: crypto.randomUUID(),
    name,
    example: e?.id || '',
    smiles: e?.smiles || '',
    query: e ? defaults(e) : {},
    previous: [],
    pins: [],
    messages: [],
    tab: e ? 'search' : 'agent',
    draft: '',
    created: new Date().toISOString(),
  };
  saved.unshift(i);
  return i;
}
function choose(e) {
  const i = saved.find((item) => item.example === e.id);
  openItem(i || newItem(e));
}
function navigation() {
  $('crumb').textContent = current.name;
  $('recent').replaceChildren(
    ...saved.map((item) => {
      const b = button(
        el('span', '', item.name),
        item.job ? 'spark' : 'chat',
        () => openItem(item),
        item === current ? 'selected' : '',
        item.name,
      );
      if (item === current) b.setAttribute('aria-current', 'page');
      return b;
    }),
  );
}
function allExamples() {
  const body = modal('Example reactions');
  for (const family of new Set(config.examples.map((e) => e.family))) {
    body.append(el('h3', '', family));
    for (const e of config.examples.filter((item) => item.family === family)) {
      const row = button('', '', () => choose(e), 'example');
      row.append(
        el('span', '', e.id),
        el('span', '', el('b', '', e.title), el('small', '', e.description)),
      );
      body.append(row);
    }
  }
}

async function openItem(i) {
  close();
  $('notice').hidden = true;
  if (compact.matches) sidebar(false);
  current = i;
  const v = ++version;
  queryVersion++;
  pinVersion++;
  evidenceVersion++;
  offset = 0;
  navigation();
  save();
  const e = activeExample();
  $('heading').textContent = e?.title || (i.product ? 'Retrosynthesis' : i.smiles ? 'Target reaction' : 'Start an investigation');
  $('family').hidden = !e;
  $('family').textContent = e?.family || '';
  const structure = i.product || i.smiles;
  $('scheme').hidden = !structure;
  $('target-type').textContent = targetName();
  $('scheme').setAttribute('aria-label', 'Enlarge ' + targetName().toLowerCase());
  $('target-records').hidden = true;
  $('target-records').replaceChildren();
  $('edit').replaceChildren(icon(i.smiles ? 'edit' : 'plus'), i.smiles ? 'Edit reaction' : 'Add reaction');
  $('edit').hidden = !!i.product;
  $('retro').replaceChildren(icon(i.product ? 'edit' : 'molecule'), i.product ? 'Edit product' : 'Retrosynthesis');
  $('both').checked = hasBoth() && (i.both ?? !!i.product);
  $('live').checked = false;
  $('live-note').hidden = true;
  $('question').placeholder = i.product ? 'Ask for routes, alternatives or evidence for a step…' : 'Ask the agent about conditions or compare precedents…';
  routes?.manualRoutes(i, api, save);
  $('question').value = i.draft;
  resizeInput();
  $('results').replaceChildren();
  $('total').textContent = '';
  $('pages').replaceChildren();
  $('feed').scrollTop = 0;
  updateActive();
  updatePins();
  updateComparison();
  selectTab(i.tab);
  if (!structure) return;
  $('molecule').replaceChildren(loading('Drawing target…'));
  try {
    const data = imageCache.get(structure) || (await api(i.product ? 'product' : 'target', { smiles: structure }));
    cacheTarget(data);
    if (version !== v) return;
    $('molecule').replaceChildren(picture(data.svg, structure));
    if (i.product) {
      const links = $('target-records');
      links.hidden = false;
      links.append(el('b', '', 'Exact product'));
      for (const [name, result] of Object.entries(data.products)) {
        const key = name === 'active' ? activeLibrary() : name;
        links.append(el('span', 'hint', (libraryNames[key] || 'Active sample') + ' · ' + result.count),
          ...result.refs.map(ref => button(ref, 'stack', () => inspect(ref, null, null, key))));
      }
      links.append(el('span', 'hint', 'Up to 5 links per library. A product hit may reflect a different step.'));
    }
    if (data.matches?.length) {
      const links = $('target-records');
      links.hidden = false;
      links.append(
        el('b', '', 'Same reactants and products'),
        ...data.matches.map((ref) => button(ref, 'stack', () => inspect(ref))),
        el('span', 'hint', 'Up to 5 records, before filters'),
      );
    }
  } catch (error) {
    if (version === v) $('molecule').textContent = error.message;
  }
}
function cacheTarget(t) {
  if (imageCache.size >= 15) imageCache.delete(imageCache.keys().next().value);
  imageCache.set(t.smiles, t);
}
function showTarget() {
  const d = imageCache.get(current.product || current.smiles),
    e = activeExample();
  if (!d) return;
  const body = modal(targetName(), 'large');
  body.append(picture(d.svg, d.smiles));
  if (e) body.append(el('p', '', e.description));
  const edits = current.product ? 'Product · ' + d.canonical :
    d.status === 'resolved'
      ? 'Formed ' +
        (d.formed.join(', ') || 'none recorded') +
        '  ·  Broken ' +
        (d.broken.join(', ') || 'none recorded')
      : 'Reaction graph unresolved. Use manual filters to explore partial evidence.';
  body.append(
    el('p', 'hint', edits),
    el('pre', '', d.smiles),
    el(
      'div',
      'actions',
      copyButton(d.smiles, 'Copy SMILES'),
      button(current.product ? 'Edit product' : 'Edit reaction', 'edit', () => editTarget(!!current.product), 'soft right'),
    ),
  );
}
function repeat() {
  const i = newItem(activeExample());
  const base = current.name.split(' · Run ')[0].slice(0, 76);
  let number = 2;
  while (saved.some((entry) => entry.name === base + ' · Run ' + number)) number++;
  i.name = base + ' · Run ' + number;
  i.smiles = current.smiles;
  i.product = current.product;
  i.both = current.both;
  i.query = { ...current.query };
  i.tab = config.agent ? 'agent' : 'search';
  openItem(i);
}
function removeFromBrowser() {
  if (current === running) return;
  const body = modal('Remove investigation?', 'small');
  const remove = button(
    'Remove',
    '',
    () => {
      saved = saved.filter((item) => item !== current);
      openItem(saved[0] || newItem());
    },
    'secondary right danger',
  );
  body.append(
    el('p', '', 'Remove “' + current.name + '” and its notes, messages and shortlist from this browser?'),
    el('p', 'hint', 'Local Codex logs and exported files are unchanged.'),
    el('div', 'actions', button('Cancel', '', close), remove),
  );
}
function manage() {
  const body = modal('Manage investigation', 'small');
  const input = el('input');
  input.type = 'text';
  input.value = current.name;
  input.maxLength = 90;
  input.required = true;
  const submit = el('button', 'primary right', 'Save');
  const form = el(
    'form',
    '',
    el('label', '', 'Name', input),
    el('div', 'actions', button('Cancel', '', close), submit),
  );
  form.onsubmit = (evt) => {
    evt.preventDefault();
    if (!input.value.trim()) return;
    current.name = input.value.trim();
    navigation();
    save();
    close();
  };
  body.append(form);
  if (current.product || current.smiles || hasQuery(current.query)) {
    body.append(
      el('h3', '', 'Repeat the test'),
      el('p', 'hint', 'Keep the target and current filters. Start with an empty chat and shortlist.'),
      button('Start a fresh run', 'plus', repeat, 'secondary'),
    );
  }
  const remove = button('Remove from this browser', '', removeFromBrowser, 'danger');
  remove.disabled = current === running;
  body.append(el('div', 'actions', remove));
  input.select();
}
function editTarget(retro = false) {
  const body = modal(retro ? 'Retrosynthesis' : current.smiles ? 'Edit reaction' : 'Add reaction');
  const input = el('textarea', 'mono'),
    error = el('p', 'error'),
    preview = el('div');
  input.rows = 4;
  input.maxLength = 12000;
  input.value = retro ? current.product || '' : current.smiles;
  input.placeholder = retro ? 'Cc1nc2ccc3ccnc(Nc4cccnc4)c3c2s1' : 'Brc1ccccc1.N1CCCCC1>>c1ccc(N2CCCCC2)cc1';
  input.required = true;
  const submit = el('button', 'primary right', retro ? 'Use product' : 'Use reaction');
  const examples = retro ? config.products || [] : [];
  const selectedProduct = () => examples.find(e => e.smiles === input.value.trim());
  const picker = el('select', '', new Option('Paste your own product', ''),
    ...examples.map(e => new Option(e.id + ' · ' + e.scaffold, e.id)));
  picker.value = selectedProduct()?.id || '';
  picker.onchange = () => {
    input.value = examples.find(e => e.id === picker.value)?.smiles || '';
    input.dispatchEvent(new Event('input'));
    if (input.value) check(false);
    else input.focus();
  };
  const hint = retro ? 'Enter a single product, including any required stereochemistry. A new target opens a separate investigation.' : current.smiles
    ? 'Changing the structure starts a new investigation and preserves the current evidence.'
    : 'Use reactants>>products. We can start the search with the observed bond changes.';
  const form = el(
    'form',
    '',
    el('label', '', retro ? 'Product SMILES' : 'Reaction SMILES', input),
    el('p', 'hint', hint),
    error,
    preview,
    el(
      'div',
      'actions',
      button('Preview', 'search', () => check(false), 'secondary'),
      submit,
    ),
  );
  if (examples.length) form.prepend(el('label', '', 'Saved test target', picker));
  body.append(form);
  input.oninput = () => {
    picker.value = selectedProduct()?.id || '';
    preview.replaceChildren();
    error.textContent = '';
  };
  async function check(use) {
    const smiles = input.value.trim();
    if (!smiles) {
      error.textContent = retro ? 'Paste product SMILES first.' : 'Paste reaction SMILES first.';
      return;
    }
    error.textContent = '';
    submit.disabled = true;
    preview.replaceChildren(loading(retro ? 'Checking the product…' : 'Checking the reaction graph…'));
    try {
      const d = imageCache.get(smiles) || (await api(retro ? 'product' : 'target', { smiles }));
      if (retro !== !!d.products) throw new Error(retro ? 'Enter one product SMILES.' : 'Enter a reaction SMILES.');
      if (!body.isConnected || !$('modal').open || smiles !== input.value.trim()) return;
      cacheTarget(d);
      if (!use) {
        preview.replaceChildren(
          picture(d.svg, d.smiles),
          el(
            'p',
            'hint',
            retro ? 'Canonical SMILES · ' + d.canonical : d.status === 'resolved'
              ? 'Formed ' + (d.formed.join(', ') || '—') + '  ·  Broken ' + (d.broken.join(', ') || '—')
              : 'Graph unresolved. Set the search filters manually.',
          ),
        );
        return;
      }
      if ((retro ? current.product : current.smiles) === smiles) {
        close();
        return;
      }
      const i =
        current.product || current.smiles ||
        current.pins.length ||
        current.messages.length ||
        current.job ||
        hasQuery(current.query)
          ? newItem()
          : current;
      if (retro) {
        i.product = smiles;
        const example = selectedProduct();
        i.name = example ? example.id + ' · ' + example.scaffold : 'Retro · ' + smiles.slice(0, 30);
        i.tab = config.agent ? 'agent' : 'search';
        i.query = { product: smiles };
        openItem(i);
        return;
      }
      i.smiles = smiles;
      if (d.formed.length === 1) i.query.formed_bond = d.formed[0];
      if (d.broken.length === 1) i.query.broken_bond = d.broken[0];
      if (i.name === 'New investigation')
        i.name =
          (d.formed.length ? d.formed.join(', ') + ' formation' : 'Reaction') +
          ' · ' +
          smiles.split('>').at(-1).slice(0, 20);
      i.tab = 'search';
      openItem(i);
      if (hasQuery(i.query)) notice('Showing bond matches. Use Filters to refine the reacting sites.');
    } catch (err) {
      preview.replaceChildren();
      error.textContent = err.message;
    } finally {
      submit.disabled = false;
    }
  }
  form.onsubmit = (evt) => {
    evt.preventDefault();
    check(true);
  };
  input.focus();
}

function selectTab(name, review = false) {
  current.tab = name;
  save();
  for (const btn of document.querySelectorAll('[data-view]')) {
    const active = btn.dataset.view === name;
    btn.classList.toggle('selected', active);
    btn.setAttribute('aria-pressed', String(active));
    $(btn.dataset.view + '-view').hidden = !active;
  }
  $('filter').hidden = name !== 'search';
  if (name === 'search') loadPage(offset);
  if (name === 'pins') {
    shortlist();
    showEvidence(current, 0, review);
  }
  if (name === 'agent') conversation();
}

function hasQuery(q) {
  return Object.keys(q).some((k) => k !== 'side' && q[k]);
}
function changeQuery(q) {
  if (hasQuery(current.query) && JSON.stringify(current.query) !== JSON.stringify(q)) {
    current.previous = [current.query, ...current.previous].slice(0, 10);
  }
  current.query = q;
  save();
  close();
  loadPage(0);
}
function tools() {
  const e = activeExample(),
    q = current.query;
  $('scope').hidden = !(e && e.broad !== e.site && [e.broad, e.site].includes(q.site));
  $('specific').setAttribute('aria-pressed', String(e?.site === q.site));
  $('broad').setAttribute('aria-pressed', String(e?.broad === q.site));
  $('single').checked = !!q.single_stage;
  $('query').disabled = true;
  $('query').hidden = !hasQuery(q);
}

function showQuery(code, query) {
  const body = modal('Python query');
  const actions = el(
    'div',
    'actions',
    button('Edit filters', 'filter', showFilters, 'secondary'),
    copyButton(code, 'Copy Python'),
  );
  body.append(
    el(
      'p',
      'hint',
      'Run from the repository root with the pilot environment. The full selection stays in Python.',
    ),
    el('pre', 'mono', code),
    actions,
  );
  if (!query.site || !config.site_evidence) return;
  const output = el('div', '');
  output.setAttribute('aria-live', 'polite');
  body.append(output);
  const audit = button('Check site coverage', '', async () => {
    audit.disabled = true;
    output.replaceChildren(loading('Checking all records after the other filters…'));
    try {
      const counts = await api('coverage', query);
      const fmt = (n) => n.toLocaleString();
      const scope = query.formed_bond || query.broken_bond
        ? ' The bond filters already exclude unresolved graphs.'
        : '';
      output.replaceChildren(
        el('h3', '', 'Site coverage'),
        el('p', '', fmt(counts.total) + ' records after the other filters.' + scope),
        el('p', '', fmt(counts.matched) + ' matched · ' + fmt(counts.unmatched) + ' eligible without a match'),
        el('p', '', fmt(counts.unresolved) + ' unresolved · ' + fmt(counts.out_of_scope) + ' without a retained bond between inputs'),
        el('p', 'hint', 'A missing match gives no evidence that a reaction failed.'),
      );
    } catch (error) {
      output.replaceChildren(el('p', 'warning', error.message));
      audit.disabled = false;
    }
  }, 'secondary');
  actions.prepend(audit);
}

function showFilters() {
  const body = modal('Search precedents');
  body.append($('filters-template').content.cloneNode(true));
  icons(body);
  const form = $('filters'),
    e = activeExample();
  function fill(q) {
    form.reset();
    $('more-filters').open = ['product', 'reactant', 'ingredient', 'substructure', 'reference'].some(
      (k) => q[k],
    );
    for (const [name, val] of Object.entries(q)) {
      if (name === 'single_stage') form.elements[name].checked = val;
      else if (form.elements[name]) form.elements[name].value = val;
    }
  }
  fill(current.query);
  $('clear-filters').onclick = () => fill({});
  $('defaults').hidden = !e;
  $('defaults').onclick = () => fill(defaults(e));
  if (current.previous.length) {
    const history = el('select', '', new Option('Load a previous search…', ''));
    current.previous.forEach((q, index) =>
      history.add(new Option(index + 1 + '. ' + Object.values(q).join(' · ').slice(0, 80), index)),
    );
    history.onchange = () => {
      if (history.value !== '') fill(current.previous[Number(history.value)]);
    };
    form.prepend(el('label', '', 'Search history', history));
  }
  form.onsubmit = (evt) => {
    evt.preventDefault();
    const q = {};
    for (let [name, v] of new FormData(form)) {
      v = v.trim();
      if (!v || (name === 'side' && !q.substructure)) continue;
      if (name.endsWith('_bond')) v = v.replace(/[–—−]/g, '-');
      q[name] = name === 'single_stage' ? true : v;
    }
    if (!hasQuery(q)) {
      form.querySelector('.error').textContent = 'Set at least one filter.';
      return;
    }
    changeQuery(q);
  };
  const lookup = el('input', 'mono');
  lookup.placeholder = 'Short reference or full observation ID';
  lookup.type = 'text';
  lookup.required = true;
  lookup.maxLength = 512;
  lookup.setAttribute('aria-label', 'Observation reference');
  const direct = el(
    'form',
    '',
    el('h3', '', 'Open a citation'),
    el('div', 'flex', lookup, el('button', 'secondary', 'Open')),
  );
  direct.onsubmit = (evt) => {
    evt.preventDefault();
    inspect(lookup.value.trim());
  };
  body.append(direct);
}
async function loadPage(start) {
  const generation = ++queryVersion;
  offset = start;
  tools();
  const results = $('results'),
    count = $('total'),
    pagination = $('pages');
  pagination.replaceChildren();
  count.textContent = '';
  if (!hasQuery(current.query)) {
    results.replaceChildren(
      empty(
        'Choose a search',
        'Use a reaction site, a molecule or a recorded ingredient.',
        button('Set filters', 'filter', showFilters, 'secondary'),
        button('Browse examples', 'grid', allExamples, 'soft'),
      ),
    );
    return;
  }
  results.replaceChildren(loading('Checking the local sample…'));
  try {
    const data = await api('search', { ...current.query, offset: start, limit });
    if (generation !== queryVersion) return;
    count.textContent = data.total.toLocaleString();
    const query = { ...current.query };
    $('query').onclick = () => showQuery(data.python, query);
    $('query').disabled = !data.python;
    results.replaceChildren(...data.rows.map((r) => card(r, false)));
    if (!data.total) {
      results.append(
        empty(
          'No matches',
          'Try fewer constraints or look for a feature on one partner.',
          button('Adjust filters', 'filter', showFilters, 'secondary'),
        ),
      );
    } else {
      const next = start + data.rows.length;
      const go = (n) => {
        loadPage(n);
        $('tabs').scrollIntoView();
      };
      const prev = button('', 'back', () => go(start - limit), 'secondary right', 'Previous page');
      const more = button('', 'chevron', () => go(next), 'secondary', 'Next page');
      prev.disabled = !start;
      more.disabled = next >= data.total;
      pagination.append(
        el('span', '', `${start + 1}–${next} of ${data.total.toLocaleString()} · Database order`),
        prev,
        more,
      );
    }
  } catch (error) {
    if (generation === queryVersion)
      results.replaceChildren(
        empty(
          'Check the search',
          error.message,
          button('Edit filters', 'filter', showFilters, 'secondary'),
        ),
      );
  }
}

function updatePins() {
  $('pin-count').textContent = current.pins.length;
  for (const b of document.querySelectorAll('[data-ref]')) {
    const pinned = !!pinFor(b.dataset.ref);
    b.setAttribute('aria-pressed', String(pinned));
    const label = pinned ? 'Remove from shortlist' : 'Add to shortlist';
    b.setAttribute('aria-label', label);
    b.title = label;
    if (b.classList.contains('primary'))
      b.replaceChildren(icon('bookmark'), pinned ? 'Remove from shortlist' : 'Add to shortlist');
  }
}
function togglePin(row) {
  const item = current;
  const old = pinFor(row.ref);
  if (old) {
    const index = item.pins.indexOf(old);
    item.pins.splice(index, 1);
    notice('Removed from shortlist', () => {
      if (!item.pins.some((p) => p.ref === old.ref) && item.pins.length < 20)
        item.pins.splice(index, 0, old);
      save();
      if (item === current) {
        updatePins();
        if (item.tab === 'pins') shortlist();
      }
    });
  } else {
    if (item.pins.length >= 20) {
      if ($('modal').open) close();
      notice('The shortlist holds up to 20 sources. Remove one before adding another.');
      return;
    }
    item.pins.push({ ref: row.ref, id: row.id, note: '' });
  }
  save();
  updatePins();
  if (item.tab === 'pins') shortlist();
}
function bookmark(row, large = false) {
  const pinned = !!pinFor(row.ref);
  const label = pinned ? 'Remove from shortlist' : 'Add to shortlist';
  const b = button(
    large ? label : '',
    'bookmark',
    () => togglePin(row),
    large ? 'primary right' : 'pin icon',
    label,
  );
  b.dataset.ref = row.ref;
  b.setAttribute('aria-pressed', String(pinned));
  return b;
}

function pair() {
  if (!comparisons.has(current)) comparisons.set(current, new Map());
  return comparisons.get(current);
}
function setCompareState(b) {
  const ref = b.dataset.compareRef;
  const selected = pair().has(ref);
  b.disabled = pair().size === 2 && !selected;
  b.setAttribute('aria-pressed', String(selected));
  b.title = b.disabled ? 'Remove a source to compare another' :
    selected ? 'Remove from comparison' : 'Add to comparison';
  b.setAttribute('aria-label', 'Compare ' + ref);
  b.replaceChildren(icon(selected ? 'check' : 'compare'), 'Compare');
}
function toggleComparison(ref, site) {
  const records = pair();
  if (records.has(ref)) records.delete(ref);
  else if (records.size < 2) records.set(ref, site);
  updateComparison();
}
function compareButton(ref, site) {
  const b = button('', '', () => {
    toggleComparison(ref, site);
    if ($('modal').open) close();
  }, 'choose-source soft');
  b.dataset.compareRef = ref;
  setCompareState(b);
  return b;
}
function updateComparison() {
  const records = pair();
  document.querySelectorAll('[data-compare-ref]').forEach(setCompareState);
  $('compare-bar').hidden = !records.size;
  $('compare-open').disabled = records.size !== 2;
  const refs = $('compare-refs');
  refs.replaceChildren();
  for (const ref of records.keys()) {
    const remove = button(ref, 'close', () => toggleComparison(ref), 'reference', 'Remove ' + ref + ' from comparison');
    refs.append(remove);
  }
  if (records.size === 1) refs.append(el('span', 'hint', 'Choose a second source'));
}

function comparisonPanel(row, site, returnToPair) {
  const panel = el('section', 'source-panel');
  const heading = el('div', 'flex', el('code', 'reference', row.ref), stage(row.stages), bookmark(row));
  const plate = el('div', 'source-plate', picture(row.svg, row.smiles));
  const cautions = el('div', 'source-status');
  if (row.bonds?.length) {
    const info = [row.svg ? 'Highlighted site match' : 'Site match'];
    if (row.graph_warnings.includes('INFERRED_GLOBAL_ATOM_CORRESPONDENCE')) info.push('Inferred atom mapping');
    if (row.bonds.some((bond) => bond.inferred_inputs?.length)) info.push('Inferred copy omitted from drawing');
    cautions.append(el('div', 'hint', info.join(' · ')));
  }
  if (row.status !== 'resolved') cautions.append(el('p', 'warning', 'The reaction graph is unresolved.'));
  if (row.stages !== 1) cautions.append(el('p', 'warning', 'Check which ingredients belong to the reported step.'));
  const publication = el('div', 'publication', el('h3', '', 'Reference'),
    el('p', '', row.citation || row.reference || 'No citation supplied'));
  if (row.title && row.title !== row.citation) publication.append(el('p', 'hint', row.title));
  const context = el('div', 'source-context', sourceNotes(row));
  if (row.outcomes.length) context.append(el('h3', '', 'Reported outcomes'), el('p', '', outcomes(row)));
  panel.append(
    el('div', '', heading, plate),
    cautions,
    el('div', 'source-ingredients',
      el('h3', '', 'Recorded ingredients'),
      el('p', 'source-names', ingredients(row)),
      el('details', 'original-ids', el('summary', '', 'Original IDs'), identifiers(row))),
    publication,
    context,
    el('div', 'actions',
      button('Open source', 'expand', () => inspect(row.ref, site, returnToPair), 'secondary'),
      copyButton(row.ref, 'Copy ref')),
  );
  return panel;
}

async function compareSources(linkedRefs) {
  // Links carry references only. Never associate them with the current target or filters.
  const selected = linkedRefs ? linkedRefs.map((ref) => [ref]) : [...pair()];
  if (selected.length !== 2) return;
  const returnToPair = () => compareSources(linkedRefs);
  const body = modal('Compare sources', 'compare-modal');
  body.append(loading('Opening both observations…'));
  try {
    // Keep each source's original site even after paging or changing filters.
    const refs = selected.map(([ref]) => ref);
    const rows = selected.some(([, site]) => site)
      ? await Promise.all(selected.map(async ([ref, site]) => (await api('evidence', { refs: [ref], site }))[0]))
      : await api('evidence', { refs });
    if (refs.some((ref, i) => rows[i]?.ref !== ref))
      throw new Error('The record does not match the selected reference.');
    if (!body.isConnected || !$('modal').open) return;
    body.replaceChildren();
    const target = !linkedRefs && imageCache.get(current.product || current.smiles);
    const link = copyButton(location.origin + '/#compare=' + refs.join(','), 'Copy comparison link');
    link.title = 'Reopen just these two records on the same local snapshot';
    const tools = el('div', 'pair-tools', link);
    if (target) tools.prepend(el('details', 'compare-target',
      el('summary', '', targetName()), picture(target.svg, target.smiles)));
    body.append(tools);
    body.append(el('div', 'source-pair',
      ...rows.map((row, i) => comparisonPanel(row, selected[i][1], returnToPair))));
  } catch (error) {
    body.replaceChildren(empty('Could not compare these sources', error.message,
      button('Retry', '', returnToPair, 'secondary')));
  }
}

function card(row, notes) {
  const citation = row.title || row.reference || 'No publication supplied';
  const site = notes || !config.site_evidence ? undefined : current.query.site || undefined;
  const open = button('', '', () => inspect(row.ref, site), 'row');
  open.setAttribute('aria-label', 'Inspect ' + row.ref + ' · ' + citation);
  open.title = citation;
  const info = compactRecord(row);
  info.id = (notes ? 'pin-' : 'hit-') + row.ref;
  open.setAttribute('aria-describedby', info.id);
  open.append(el('span', 'mini', picture(row.svg, row.smiles)), info);
  const raw = el('div', 'record-ids', identifiers(row));
  raw.id = info.id + '-ids';
  raw.hidden = true;
  const toggle = button('Original IDs', '', () => {
    raw.hidden = !raw.hidden;
    toggle.setAttribute('aria-expanded', String(!raw.hidden));
  }, 'soft show-ids');
  toggle.setAttribute('aria-expanded', 'false');
  toggle.setAttribute('aria-controls', raw.id);
  toggle.setAttribute('aria-label', 'Original IDs for ' + row.ref);
  const actions = el('div', 'record-tools', bookmark(row), compareButton(row.ref, site), toggle);
  const article = el('article', 'record', open, actions, raw);
  if (notes) {
    const pin = pinFor(row.ref);
    if (!pin) return article;
    const field = el('textarea');
    field.value = pin.note;
    field.maxLength = 2000;
    field.placeholder = 'What does this source support?';
    field.oninput = () => {
      pin.note = field.value;
      save();
    };
    article.append(el('label', 'note', 'Your note', field));
  }
  return article;
}
async function inspect(ref, site, returnToPair, library, checksum) {
  const secondary = library && library !== activeLibrary();
  const body = modal(secondary ? libraryNames[library] + ' · Source record' : 'Source record', 'large');
  body.append(loading('Opening the cited observation…'));
  try {
    if (library && (!config.libraries[library] || (checksum && checksum !== config.libraries[library].sha256)))
      throw new Error('The cited snapshot has changed or is unavailable.');
    const [row] = await api('evidence', { refs: [ref], site, library, sha256: config.libraries[library]?.sha256 });
    const meta = el(
      'div',
      'flex source-meta',
      stage(row.stages),
      el('code', 'reference', row.ref),
      secondary ? el('span', 'hint', 'Companion library · shortlist applies to the active sample') :
        returnToPair ? button('Back to comparison', 'back', returnToPair, 'secondary') : compareButton(row.ref, site),
      secondary ? '' : bookmark(row, true),
    );
    body.replaceChildren(meta, picture(row.svg, row.smiles));
    if (row.bonds?.length) {
      const positions = (pair) => pair.map(([s, c, i]) => s + '[' + c + ', ' + i + ']').join(' – ');
      body.append(el('h3', '', row.bonds.length === 1 ? 'Matched bond' : 'Matched bonds'));
      for (const bond of row.bonds) {
        const evidence = bond.evidence.replaceAll('_', ' ');
        const copy = bond.inferred_inputs?.length
          ? ' · Inferred input omitted from drawing (' + bond.inferred_inputs.join(', ') + ')'
          : '';
        body.append(
          el('p', 'mono', positions(bond.reactants) + ' → ' + positions(bond.products)),
          el('p', 'hint', evidence + copy),
        );
      }
      body.append(el('p', 'hint', 'Each atom is shown as element[component, atom], counting from zero on each side.'));
      if (row.graph_warnings.includes('INFERRED_GLOBAL_ATOM_CORRESPONDENCE'))
        body.append(el('p', 'warning', 'Atom correspondence was inferred from the recorded structures.'));
    }
    if (row.status !== 'resolved') body.append(el('p', 'warning', 'The reaction graph is unresolved.'));
    if (row.stages !== 1)
      body.append(
        el(
          'p',
          'warning',
          'Check step attribution. The recorded ingredients may apply to different stages.',
        ),
      );
    body.append(el('h3', '', 'Recorded ingredients'), el('p', '', ingredients(row)),
      el('details', 'original-ids', el('summary', '', 'Original IDs'), identifiers(row)),
      sourceNotes(row));
    if (row.procedure) body.append(el('h3', '', 'Reported procedure'), el('p', '', row.procedure));
    if (row.outcomes.length) body.append(el('h3', '', 'Reported outcomes'), el('p', '', outcomes(row)));
    body.append(
      el('h3', '', 'Reference'),
      el('p', '', row.reference || row.citation || row.title || 'No reference supplied.'),
    );
    if (row.citation && !row.reference.includes(row.citation)) body.append(el('p', 'hint', row.citation));
    const details = el(
      'details',
      '',
      el('summary', '', 'Identifiers, source fields and warnings'),
      el(
        'pre',
        '',
        JSON.stringify(
          {
            observation_id: row.id,
            source: row.source,
            source_record_id: row.source_record_id,
            reaction_smiles: row.smiles,
            ingestion_status: row.ingestion_status,
            graph: row.status,
            identifiers: row.identifiers,
            annotations: row.annotations,
            outcomes: row.outcomes,
            warnings: row.warnings,
            graph_warnings: row.graph_warnings,
          },
          null,
          2,
        ),
      ),
    );
    body.append(
      details,
      el(
        'div',
        'actions',
        copyButton(secondary ? library + ':' + row.ref : row.ref, 'Copy ref'),
        secondary ? '' : copyButton(location.origin + '/#record=' + row.ref, 'Copy local link'),
        copyButton(row.id, 'Copy full ID'),
        copyButton(row.smiles, 'Copy reaction'),
      ),
    );
  } catch (error) {
    body.replaceChildren(empty('Could not open this record', error.message));
  }
}
async function shortlist() {
  const v = ++pinVersion;
  const view = $('shortlist'),
    refs = current.pins.map((p) => p.ref);
  if (!refs.length) {
    if (current.messages.some((m) => m.role === 'assistant')) {
      view.replaceChildren(el('p', 'hint', 'No bookmarks yet. Use the bookmark icon to shortlist a source.'));
      return;
    }
    view.replaceChildren(
      empty(
        'Your shortlist is empty',
        'Bookmark a record to keep its source and conditions across searches.',
        button('Browse precedents', 'stack', () => selectTab('search'), 'secondary'),
      ),
    );
    return;
  }
  view.replaceChildren(loading('Loading shortlisted evidence…'));
  try {
    const rows = await api('evidence', { refs });
    if (v !== pinVersion) return;
    view.replaceChildren(
      el(
        'p',
        '',
        'Bookmarks are separate from the evidence below. Your notes stay local.',
      ),
      ...rows.map((r) => card(r, true)),
    );
  } catch (err) {
    if (v === pinVersion) view.replaceChildren(empty('Could not load the shortlist', err.message));
  }
}

// Older sessions may have finished while the conversation was hidden.
const citationIds = (sources) => Object.values(sources).map(({ ref, id }) => ({ ref, id }));
async function recoverSources(item) {
  for (const entry of item.messages) {
    if (entry.role !== 'assistant' || (entry.citations && entry.unresolved !== undefined)) continue;
    const data = await api('format', { text: entry.text });
    entry.citations = citationIds(data.sources);
    entry.unresolved = data.unresolved;
    save();
  }
}

function evidenceRow(row, source, refresh, preference) {
  const { ref, turns, links } = source;
  const title = button('', '', () => inspect(ref), 'cite-title');
  title.append(compactRecord(row));
  const article = el('article', 'evidence-row', el('div', 'flex', title, compareButton(ref), bookmark(row)));
  article.dataset.source = ref;
  article.append(el('div', 'hint', (turns.length === 1 ? 'Answer ' : 'Answers ') + turns.join(', ')));
  if (preference) {
    article.append(el('div', 'comparison', 'Preferred alternative ',
      button(preference.ref, '', () => inspect(preference.ref), 'soft reference')));
  }
  for (const link of links) {
    const old = link.complements || link.replaces;
    const detail = el('div', 'comparison');
    if (old) {
      const label = link.complements ? 'Complements' : link.preferred ? 'Preferred over' : 'Proposed replacement for';
      detail.append(el('b', '', label + ' '), button(old, '', () => inspect(old), 'soft reference'));
    }
    detail.append(el('p', '', link.why));
    if (link.replaces) {
      const choose = () => {
        try {
          togglePreference(current, ref, link);
          save();
          refresh();
        } catch (error) {
          notice(error.message);
        }
      };
      detail.append(button(link.preferred ? 'Undo preference' : 'Prefer this source', '', choose, 'secondary prefer'));
    }
    article.append(detail);
  }
  return article;
}

async function showEvidence(item, start = 0, scroll = false) {
  const v = ++evidenceVersion;
  const box = $('evidence');
  box.replaceChildren();
  box.hidden = true;
  try {
    await recoverSources(item);
    if (v !== evidenceVersion) return;
    const all = retained(item);
    const warnings = item.messages.some((m) => m.warning || m.unresolved);
    if (!all.length && !warnings) return;
    box.hidden = false;
    box.append(
      el('h3', '', 'Evidence across answers · ' + all.length),
      el('p', 'hint', 'Several sources can support one condition system. Preferences leave all sources and bookmarks in place.'),
    );
    if (warnings) box.append(el('p', 'warning', 'Some citations or notes could not be verified. See the original answers.'));
    if (!all.length) return;
    const page = all.slice(start, start + limit);
    const rows = await api('evidence', { refs: page.map((s) => s.ref) });
    if (v !== evidenceVersion) return;
    const list = el('div');
    function render() {
      const sources = retained(item).slice(start, start + limit);
      list.replaceChildren(...sources.map((s, j) => {
        if (rows[j]?.id !== s.id || rows[j].ref !== s.ref)
          return el('p', 'warning', 'Could not verify ' + s.ref + ' in this sample.');
        return evidenceRow(rows[j], s, render, item.preferences?.[s.ref]);
      }));
    }
    render();
    box.append(list);
    if (all.length > limit) {
      const pager = el('div', 'actions');
      if (start) pager.append(button('Previous', '', () => showEvidence(item, start - limit, true), 'secondary'));
      pager.append(el('span', 'hint', (start + 1) + '–' + (start + page.length) + ' of ' + all.length));
      if (start + limit < all.length) pager.append(button('Next', '', () => showEvidence(item, start + limit, true), 'secondary'));
      box.append(pager);
    }
    if (scroll) box.scrollIntoView({ block: 'start' });
  } catch (error) {
    if (v !== evidenceVersion) return;
    box.hidden = false;
    box.append(empty('Could not load earlier sources', error.message,
      button('Retry', '', () => showEvidence(item, start), 'secondary')));
  }
}

async function download() {
  const owner = current;
  $('export').disabled = true;
  try {
    await recoverSources(owner);
    const item = structuredClone(owner);
    const { pins, draft, ...investigation } = item;
    const rows = pins.length ? await api('evidence', { refs: pins.map((p) => p.ref) }) : [];
    const data = {
      schema: 'precedent_lab.v1',
      exported: new Date().toISOString(),
      dataset: config.dataset,
      ...investigation,
      ...(item.product ? { route_checks: await routes.routeExport(item, api) } : {}),
      evidence: retained(item),
      shortlist: rows.map((r, n) => ({ ...noImage(r), note: pins[n].note })),
    };
    const url = URL.createObjectURL(
      new Blob([JSON.stringify(data, null, 2)], { type: 'application/json' }),
    );
    const link = el('a');
    link.href = url;
    link.download = 'precedents-' + (item.example || item.id.slice(0, 8)) + '.json';
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  } catch (err) {
    notice(err.message);
  } finally {
    $('export').disabled = false;
  }
}

function setEffort(value = '') {
  const m = config.models.find((c) => c.id === $('model').value);
  const choices = m?.reasoning_efforts || [];
  const label =
    'Thinking' + (m?.default_reasoning_effort ? ' · ' + m.default_reasoning_effort : ' · default');
  $('effort').replaceChildren(
    new Option(label, ''),
    ...choices.map((level) => new Option('Thinking · ' + level, level)),
  );
  $('effort').hidden = !choices.length;
  if (choices.includes(value)) $('effort').value = value;
}
function shareInfo() {
  const box = modal('Agent and workspace', 'small');
  box.append(
    el(
      'p',
      '',
      'Sending a message starts a Codex turn using your local CLI and configured provider. It can run Python in a temporary working directory and read the pilot database.',
    ),
    el(
      'p',
      '',
      'The question, target, filters, up to 20 bookmarks and excerpts from the last 12 messages go into the prompt. Python can access earlier citations, agent explanations and source preferences. Your bookmark notes stay local.',
    ),
    el(
      'p',
      '',
      'Live literature search is off unless selected for this message. Public searches may send queries outside this computer. Inherited MCP servers stay disabled. Only use data you are permitted to share.',
    ),
    el('p', '', hasBoth()
      ? 'Expanded + patents gives the agent both read-only libraries. Manual filters, bookmarks and retained evidence use the active sample. Windows prepares a private copy of each selected file.'
      : 'Only the active sample is available. Install both the expanded conditions and patent routes snapshots to enable joint searches.'),
    el(
      'p',
      'hint',
      'The browser saves investigations locally for this dataset. Turn logs are under precedent_poc/data/web/runs. Agent responses are unverified research suggestions.',
    ),
  );
}
function dataInfo() {
  const box = modal('Local snapshot', 'small');
  box.append(
    el('p', '', config.dataset.rows.toLocaleString() + ' records · RDKit ' + config.dataset.rdkit),
    el(
      'p',
      '',
      'Search reads local observations in database order. Labels may differ from the original identifiers. Open any source to inspect its evidence.',
    ),
    el('p', 'hint', 'Data version · ' + config.dataset.schema),
    el('pre', '', config.dataset.sha256),
    el('p', 'hint', 'This browser keeps notes and history separate for each snapshot.'),
  );
  if (config.agent) box.append(button('Agent and privacy', 'info', shareInfo, 'secondary'));
  else box.append(el('p', 'hint', config.reason));
}
function updateActive() {
  $('active').hidden = !running;
  $('open-job').hidden = current === running;
  $('busy-dot').hidden = !current.job;
  $('send').disabled = !config.agent || !!running || !$('question').value.trim();
  if (running) $('progress').textContent = running.name + ' · ' + (running.progress || 'Starting…');
}
function resizeInput() {
  // Native rows keep the field responsive even with a strict style policy.
  const input = $('question');
  input.rows = 1;
  const baseline = input.clientHeight;
  while (input.rows < 5 && baseline > 0 && input.scrollHeight > input.clientHeight + 3) input.rows++;
}
async function showMessage(node, entry) {
  const { text } = entry;
  const product = current.product;
  try {
    const result = await api('format', { text });
    if (!node.isConnected) return;
    // Only the server's HTML-disabled Markdown renderer can populate markup.
    const template = document.createElement('template');
    template.innerHTML = result.html;
    if (template.content.querySelector('img,svg,style,script,iframe,object,a,form')) return;
    const walker = document.createTreeWalker(template.content, NodeFilter.SHOW_TEXT);
    const nodes = [];
    while (walker.nextNode()) nodes.push(walker.currentNode);
    for (const n of nodes) {
      const chunks = n.data.split(/\b((?:(?:expanded|patents):)?r[1-9]\d{0,17}\.[a-f0-9]{10})\b/g);
      if (chunks.length > 1)
        n.replaceWith(
          ...chunks.map((s, k) => {
            if (k % 2 === 0) return s;
            if (s.includes(':')) {
              const [name, ref] = s.split(':');
              const sha = entry.libraries?.[name];
              return sha ? button(s, '', () => inspect(ref, null, null, name, sha)) :
                el('span', 'caution', s + ' (unverified)');
            }
            if (result.sources[s]) return button(s, '', () => inspect(s), '', 'Inspect ' + s);
            const label = el('span', 'caution', s + ' (unverified)');
            return label;
          }),
        );
    }
    node.replaceChildren(template.content);
    const sources = Object.values(result.sources);
    if (sources.length) {
      const count = sources.length === 1 ? '1 cited record' : sources.length + ' cited records';
      const list = el(
        'details',
        'citations',
        el('summary', '', count + ' in this snapshot'),
        el('p', 'hint', 'Check that each cited record supports the claim and the reported step.'),
      );
      for (const r of sources.slice(0, 20)) {
        const title = button('', '', () => inspect(r.ref), 'cite-title');
        title.append(
          el('span', 'meta', stage(r.stages), el('code', 'reference', r.ref)),
          el('span', 'source', r.reference || 'No publication supplied'),
        );
        list.append(el('div', 'flex', title, compareButton(r.ref), bookmark(r)));
      }
      if (sources.length > 20) list.append(el('p', 'hint', 'Showing 20 here. See the rest in Shortlist.'));
      node.append(list);
    }
    if (result.unresolved)
      node.append(
        el(
          'p',
          'warning',
          'Some references could not be verified. Up to 5,000 distinct references are checked.',
        ),
      );
    if (entry.warning) node.append(el('p', 'warning', entry.warning));
    if (!entry.citations || entry.unresolved === undefined) {
      entry.citations = citationIds(result.sources);
      entry.unresolved = result.unresolved;
      save();
    }
  } catch {
    /* Preserve the original plain message. */
  } finally {
    if (node.isConnected && product && (/>[^\n>]*>/.test(text) || text.includes('```route')))
      routes.displayRoutes(node, product, text, api);
  }
}
function conversation() {
  const view = $('agent-view');
  view.replaceChildren();
  if (!current.messages.length) {
    const prompts = current.product ? [
      'Propose two distinct retrosynthetic routes from simple precursors. Show the key construction in each, check the stereochemistry and cite the strongest experimental evidence. Flag gaps.',
      'Find experiments that construct the core of this product. Which bonds are actually formed in each example?',
    ] : [
      'Find up to five distinct condition systems supported by the closest precedents. Cite the sources and explain any gaps.',
      'Compare the shortlisted sources. Which reagents and catalysts are supported for this step?',
      'Which nearby functional groups could change the choice of conditions?',
    ];
    const intro =
      activeExample()?.description ||
      (current.product ? 'Explore how the target could be made. Inspect the proposed steps and check transferred chemistry.' :
        'Use a reaction above or choose Retrosynthesis to start with just a product.');
    view.append(el('p', '', intro));
    if (config.agent) {
      view.append(el('h3', '', current.product ? 'Ask about the target product' : 'Ask about this reaction'));
      for (const suggestion of prompts)
        view.append(
          button(
            suggestion,
            'spark',
            () => {
              $('question').value = suggestion;
              $('question').dispatchEvent(new Event('input'));
              $('question').focus();
            },
            'suggestion',
          ),
        );
    } else
      view.append(
        empty(
          'Agent unavailable',
          config.reason,
          button('Explore the database', 'stack', () => selectTab('search'), 'secondary'),
        ),
      );
    return;
  }
  for (const entry of current.messages) {
    const item = el('div', 'message ' + entry.role, entry.text);
    view.append(item);
    if (entry.role === 'assistant') showMessage(item, entry);
  }
  const count = retained(current).length;
  if (count) {
    view.append(button('Review retained evidence · ' + count, 'history', () => selectTab('pins', true), 'soft evidence-link'));
  }
  if (current.job) view.append(loading('Waiting for the local agent…'));
}
async function send(evt) {
  evt.preventDefault();
  const question = $('question').value.trim();
  if (!config.agent || running || !question) return;
  const i = current;
  const payload = {
    question,
    smiles: i.smiles,
    search: i.query,
    pins: i.pins.map((p) => p.ref),
    model: $('model').value,
    reasoning_effort: $('effort').value,
    history: i.messages
      .filter((m) => m.role !== 'error')
      .slice(-12)
      .map((m) => ({ role: m.role, text: m.text.slice(0, 6000) })),
  };
  if (routes) {
    payload.product = i.product || '';
    payload.live_literature = $('live').checked;
    payload.libraries = $('both').checked && hasBoth()
      ? { expanded: config.libraries.expanded.sha256, patents: config.libraries.patents.sha256 } : {};
  }
  running = i;
  $('stop').disabled = true;
  updateActive();
  try {
    await recoverSources(i);
    payload.evidence = retained(i).map(({ ref, id, links }) => ({ ref, id, links }));
    const { job } = await api('turn', payload);
    i.job = job;
    i.draft = '';
    if (i.name === 'New investigation') i.name = question.slice(0, 45);
    i.messages.push({
      role: 'user',
      text: question,
      job,
      model: payload.model,
      effort: payload.reasoning_effort,
      live_literature: payload.live_literature,
      libraries: payload.libraries,
      time: new Date().toISOString(),
      pins: payload.pins,
      search: payload.search,
    });
    i.tab = 'agent';
    if (i === current) {
      $('live').checked = false;
      $('live-note').hidden = true;
      $('question').value = '';
      resizeInput();
      selectTab('agent');
      $('feed').scrollTop = $('feed').scrollHeight;
    }
    save();
    navigation();
    updateActive();
    poll(i);
  } catch (err) {
    running = null;
    updateActive();
    notice(err.message);
  } finally {
    $('stop').disabled = false;
  }
}
async function poll(i) {
  let failures = 0;
  while (i.job) {
    try {
      const data = await api('turn/' + i.job);
      failures = 0;
      if (data.status === 'running') {
        i.progress = data.progress;
        updateActive();
      } else {
        const success = data.status === 'complete';
        const entry = {
          role: success ? 'assistant' : 'error',
          text: success ? data.answer : data.progress,
          job: i.job,
        };
        if (success) {
          entry.libraries = i.messages.find(m => m.job === i.job && m.role === 'user')?.libraries;
          if (data.sources) {
            entry.citations = citationIds(data.sources);
            entry.unresolved = data.unresolved;
          }
          entry.additions = data.additions || [];
          entry.warning = data.warning;
        }
        i.messages.push(entry);
        // Keep the plain answer even if an older server cannot format it yet.
        if (success && !data.sources) await recoverSources(i).catch(() => {});
        break;
      }
    } catch (err) {
      if (err.status || ++failures > 4) {
        i.messages.push({ role: 'error', text: err.message, job: i.job });
        break;
      }
      i.progress = 'Reconnecting…';
      updateActive();
    }
    await new Promise((resolve) => setTimeout(resolve, 1250));
  }
  delete i.job;
  delete i.progress;
  running = null;
  save();
  navigation();
  updateActive();
  if (i === current && i.tab === 'agent') {
    conversation();
    $('agent-view').querySelector('.message:last-of-type')?.scrollIntoView({ block: 'start' });
  } else notice('Turn finished in ' + i.name);
  if (i === current && i.tab === 'pins') showEvidence(i);
}
async function stop() {
  const id = running?.job;
  if (!id) return;
  $('stop').disabled = true;
  try {
    await api('turn/' + id, null, 'DELETE');
  } catch (err) {
    notice(err.message);
  } finally {
    $('stop').disabled = false;
  }
}

function connect() {
  $('compare-open').onclick = () => compareSources();
  $('new').onclick = () => openItem(newItem());
  $('manage').onclick = manage;
  $('edit').onclick = () => editTarget();
  $('retro').onclick = () => editTarget(true);
  $('live').onchange = () => { $('live-note').hidden = !$('live').checked; };
  $('both').onchange = () => {
    current.both = $('both').checked;
    save();
  };
  $('scheme').onclick = showTarget;
  $('export').onclick = download;
  $('dataset').onclick = dataInfo;
  $('info').onclick = shareInfo;
  $('all').onclick = allExamples;
  $('toggle').onclick = () => sidebar($('toggle').getAttribute('aria-expanded') !== 'true');
  $('veil').onclick = () => sidebar(false);
  $('theme').onclick = () => {
    const dark = !document.documentElement.classList.contains('dark');
    theme(dark);
    write('pl-dark', dark);
  };
  compact.onchange = () => sidebar(!compact.matches);
  $('close').onclick = close;
  $('modal').onclick = (evt) => {
    if (evt.target !== $('modal')) return;
    const rect = $('modal').getBoundingClientRect();
    if (
      evt.clientX < rect.left ||
      evt.clientX > rect.right ||
      evt.clientY < rect.top ||
      evt.clientY > rect.bottom
    )
      close();
  };
  document.addEventListener('keydown', (evt) => {
    if (evt.key === 'Escape' && compact.matches && !$('modal').open) sidebar(false);
  });
  document.querySelectorAll('[data-view]').forEach((b) => (b.onclick = () => selectTab(b.dataset.view)));
  $('filter').onclick = showFilters;
  $('single').onchange = (evt) => changeQuery({ ...current.query, single_stage: evt.target.checked });
  $('specific').onclick = () => changeQuery({ ...current.query, site: activeExample().site });
  $('broad').onclick = () => changeQuery({ ...current.query, site: activeExample().broad });
  $('question').oninput = () => {
    current.draft = $('question').value;
    save();
    resizeInput();
    updateActive();
  };
  $('question').onkeydown = (evt) => {
    if (evt.key === 'Enter' && !evt.shiftKey && !evt.isComposing) {
      evt.preventDefault();
      $('composer').requestSubmit();
    }
  };
  $('composer').onsubmit = send;
  $('stop').onclick = stop;
  $('open-job').onclick = () => {
    if (running) {
      running.tab = 'agent';
      openItem(running);
    }
  };
  $('model').onchange = () => {
    setEffort();
    write('pl-model', [$('model').value, '']);
  };
  $('effort').onchange = () => write('pl-model', [$('model').value, $('effort').value]);
}

function openLinkedRecord() {
  if (routes && location.hash === '#retro') {
    history.replaceState(null, '', location.pathname + location.search);
    editTarget(true);
    return;
  }
  const params = new URLSearchParams(location.hash.slice(1));
  const refs = params.has('compare') ? params.get('compare').split(',') : [params.get('record')];
  if (params.has('compare') && (refs.length !== 2 || refs[0] === refs[1])) return;
  if (!refs.every((ref) => /^r[1-9]\d{0,17}\.[a-f0-9]{10}$/.test(ref || ''))) return;
  history.replaceState(null, '', location.pathname + location.search);
  if (refs.length === 2) compareSources(refs);
  else inspect(refs[0]);
}

async function start() {
  icons(document);
  sidebar(!compact.matches);
  theme(read('pl-dark'));
  config = await api('workspace');
  storageKey = 'pl-session-v1-' + config.dataset.sha256;
  const state = read(storageKey);
  try {
    lastSaved = localStorage.getItem(storageKey);
  } catch { /* The workspace remains usable without local storage. */ }
  saved = state?.saved || [];
  // An already running server may serve the updated files before its next restart.
  if (config.libraries) routes = await import('./routes.js');
  else {
    config.libraries = {};
    $('retro').hidden = true;
    document.querySelector('.research-options').hidden = true;
  }
  $('both-option').hidden = !hasBoth();
  $('dataset-name').textContent = libraryNames[activeLibrary()] || (config.dataset.literature ? 'Literature library' : 'Pilot sample');
  $('dataset-size').textContent = config.dataset.rows.toLocaleString() + ' records';
  $('connection').classList.add('on');
  $('starters').replaceChildren(
    ...['C35', 'S13', 'A12'].map((id) => {
      const e = example(id);
      return button(el('span', '', e.family), 'molecule', () => choose(e), '', e.family);
    }),
  );
  $('all').append(' (' + config.examples.length + ')');
  $('composer').hidden = !config.agent;
  $('manual').hidden = config.agent;
  if (config.agent) {
    const [model, effort] = read('pl-model') || ['', ''];
    $('model').replaceChildren(...config.models.map((m) => new Option(m.label, m.id)));
    if (config.models.some((m) => m.id === model)) $('model').value = model;
    setEffort(effort);
  } else {
    $('manual').append('Local search only. ', button('Agent settings', 'info', dataInfo, 'soft'));
  }
  $('boot').hidden = true;
  $('workspace').hidden = false;
  connect();
  running = saved.find((item) => item.job);
  const selected = saved.find(item => item.id === state?.active) ||
    newItem(routes && location.hash === '#retro' ? null : config.examples[0]);
  openItem(selected);
  window.addEventListener('hashchange', openLinkedRecord);
  openLinkedRecord();
  if (running) poll(running);
}
start().catch((error) => {
  $('boot').hidden = false;
  $('workspace').hidden = true;
  $('boot').replaceChildren(
    empty(
      'Could not open the workspace',
      error.message,
      button('Try again', '', () => location.reload(), 'secondary'),
    ),
  );
});
