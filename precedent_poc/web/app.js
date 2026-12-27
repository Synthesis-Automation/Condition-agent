import {
  $,
  el,
  icon,
  icons,
  starterPrompts,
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
  identifiers,
  sourceNotes,
  outcomes,
  request,
} from './ui.js';
import { retained, togglePreference } from './evidence.js';
import { displayRoutes, manualRoutes, routeExport } from './routes.js';
import { reagentLibrary, ingredientButtons } from './reagents.js';

const limit = 8;
const compact = matchMedia('(max-width: 1000px)');
const overlay = matchMedia('(max-width: 1130px)');
const imageCache = new Map();
const pendingStructures = new Map();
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
const openReagents = reagentLibrary(api, {
  getDraftAction: () => config.agent ? addToolDraft : null,
  filterPrecedents,
  onOpen: tool => {
    reagentTool = ['designer', 'hte'].includes(tool) ? 'hte-designer' : 'reagents';
    updateTools();
  },
  onClose: () => {
    reagentTool = '';
    updateTools();
    if (!$('modal').open && document.activeElement === document.body)
      ($('evidence-panel').hidden ? $('question') : $('panel-close')).focus({ preventScroll: true });
  },
});
let reagentTool = '';
const example = (id) => config.examples.find((item) => item.id === id);
const defaults = (e) => ({ formed_bond: e.formed_bond, site: e.site });
const activeExample = () => example(current.example);
const pinFor = (ref) => current.pins.find((item) => item.ref === ref);
const noImage = ({ svg, ...data }) => data;
const libraryNames = { expanded: 'Expanded conditions', patents: 'Patent routes' };
const activeLibrary = () => Object.keys(config.libraries).find(
  (key) => config.libraries[key].sha256 === config.dataset.sha256,
);
const reagentScope = (row, library = activeLibrary()) =>
  ({ expanded: 'expanded-conditions/' + row.source, patents: 'patent-routes' })[library] || config.dataset.reagent_scope;
const targetName = () => current.product ? 'Target product' : 'Target reaction';
const hasBoth = () => !!(config.libraries.expanded && config.libraries.patents);
const canAttach = i => !i.product && !i.smiles && !i.job && i !== running;
const isBlank = (i) => !i.messages.length && !i.product && !i.smiles && !i.job &&
  !i.pins.length && !hasQuery(i.query) && !i.previous.length;
const main = document.querySelector('main');
let checking = false;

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
    notice('Browser storage is full or disabled. Export to keep this chat.');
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
    notice('Browser storage is full or disabled. Export to keep this chat.');
  }
}
function sidebar(open) {
  $('shell').classList.toggle('open', compact.matches && open);
  $('shell').classList.toggle('minimal', !compact.matches && !open);
  main.inert = (compact.matches && open) || !$('tool-backdrop').hidden;
  $('toggle').setAttribute('aria-expanded', String(open));
}
function theme(dark) {
  document.documentElement.classList.toggle('dark', dark);
  $('theme').replaceChildren(icon(dark ? 'sun' : 'moon'), dark ? 'Light mode' : 'Dark mode');
}
function newItem(e = null) {
  const name = e ? e.id + ' · ' + e.family : 'New chat';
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
  $('crumb').textContent = current.name === 'New investigation' ? 'New chat' : current.name;
  $('recent').replaceChildren(
    ...saved.filter(item => !isBlank(item) || item.draft || item.name !== 'New chat').map((item) => {
      const title = item.name === 'New chat' && item.draft ? 'Draft · ' + item.draft.slice(0, 45) : item.name;
      const b = button(
        el('span', '', title),
        item.job ? 'spark' : 'chat',
        () => openItem(item),
        item === current ? 'selected' : '',
        title,
      );
      if (item === current) b.setAttribute('aria-current', 'page');
      return b;
    }),
  );
}
function allExamples() {
  const body = modal('Examples');
  if (config.agent) {
    body.append(el('h3', '', 'Add a question to your draft'));
    for (const prompt of [
      'Which alternatives to XPhos have similar structures? Compare their experimental support and supplier references.',
      'Check the reported conditions for the key step of each route. Which steps still need experimental evidence?',
      'Design a four-well solvent screen with THF as the reference. Explain how each alternative was selected.',
    ]) body.append(button(prompt, 'chat', () => {
      close();
      showPanel('agent');
      appendDraft(prompt);
    }, 'suggestion'));
  }
  if (config.products?.length) {
    body.append(el('h3', '', 'Compounds'),
      button('Choose a target (' + config.products.length + ')', 'molecule',
        () => editTarget('', 'retro'), 'secondary'));
  }
  body.append(el('h3', '', 'Reaction searches'));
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
  $('reagent-dialog').close();
  resetWidth();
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
  $('heading').textContent = e?.title || (i.product ? 'Compound' : 'Reaction');
  $('family').hidden = !e;
  $('family').textContent = e?.family || '';
  const structure = i.product || i.smiles;
  document.querySelector('.target-row').hidden = !structure;
  $('scheme').hidden = !structure;
  $('target-type').textContent = targetName();
  $('scheme').setAttribute('aria-label', 'Enlarge ' + targetName().toLowerCase());
  $('target-records').hidden = true;
  $('target-records').replaceChildren();
  $('live').checked = false;
  $('live-note').hidden = true;
  manualRoutes(i, api, save);
  $('question').value = i.draft;
  $('input-error').textContent = '';
  updateComposer();
  previewDraft();
  $('results').replaceChildren();
  $('pins-view').scrollTop = 0;
  $('total').textContent = '';
  $('pages').replaceChildren();
  $('feed').scrollTop = 0;
  updateActive();
  updatePins();
  updateComparison();
  conversation();
  showPanel(i.tab, false, false);
  if (!structure) return;
  $('molecule').replaceChildren(loading('Drawing target…'));
  try {
    const data = await readStructure(structure);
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
      button('Edit structure', 'edit', () => editTarget(), 'soft right'),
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
  const body = modal('Remove chat?', 'small');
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
  const body = modal('Manage chat', 'small');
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
function updateComposer() {
  const prompt = current.product || current.smiles || current.messages.length
    ? 'Ask a question or add instructions…' : 'Ask a chemistry question or paste SMILES…';
  $('question').placeholder = config.agent ? prompt : 'Paste a reaction or compound SMILES';
  $('both').checked = hasBoth() && (current.both ?? !!current.product);
  $('source-note').textContent = $('both').checked
    ? 'The agent can search both libraries and the active sample.'
    : 'Using the active sample only · ' + $('dataset-name').textContent;
  $('attach').title = current.product || current.smiles ? 'Edit structure' : 'Add a reaction or compound';
  $('welcome').textContent = config.agent ? 'What are you working on?' : 'Explore local precedents';
}

function updateLayout() {
  const home = !current.messages.length && !current.product && !current.smiles && !current.job;
  main.classList.toggle('home', home);
  const empty = home && current.tab === 'agent' && isBlank(current);
  $('manage').hidden = empty;
  $('export').hidden = empty;
  resizeInput();
}

async function readStructure(value) {
  if (imageCache.has(value)) return imageCache.get(value);
  // Preview, Use structure and Enter can overlap while the local index loads.
  if (pendingStructures.has(value)) return pendingStructures.get(value);
  const request = api(value.includes('>') ? 'target' : 'product', { smiles: value });
  pendingStructures.set(value, request);
  try {
    const data = await request;
    cacheTarget(data);
    return data;
  } finally {
    pendingStructures.delete(value);
  }
}

// A standalone line can be reviewed as a structure. Never extract arbitrary
// substrings from prose or use a string pattern as evidence of valid chemistry.
function draftStructure(text) {
  if (!canAttach(current)) return null;
  const lines = text.trim().split(/\r?\n/);
  const choices = lines.filter(line => {
    const s = line.trim();
    if (/^SMILES\s*:/i.test(s) || /^\S+>\S*>\S*$/.test(s)) return true;
    if (/^[A-Z]\d+$/i.test(s)) return false; // e.g. W04 or C35
    return /^[A-Za-z0-9@+:\[\]().=#%\\/\-]+$/.test(s) &&
      (/[()[\]@=#]|[a-zA-Z]\d|[A-Z].*[A-Z]/.test(s) || /^[A-Z][a-z]?$/.test(s));
  });
  if (choices.length !== 1) return null;
  const value = choices[0].trim().replace(/^SMILES\s*:\s*/i, '');
  return {
    value,
    explicit: /^SMILES\s*:/i.test(choices[0].trim()) || /[>\[\]()=#]/.test(value),
    question: lines.filter(line => line !== choices[0]).join('\n').trim(),
  };
}

let previewTimer;
function previewDraft() {
  clearTimeout(previewTimer);
  const box = $('detected');
  box.hidden = true;
  box.replaceChildren();
  const candidate = draftStructure($('question').value);
  if (!candidate) return;
  const { value } = candidate;
  const owner = current;
  previewTimer = setTimeout(async () => {
    try {
      const d = await readStructure(value);
      if (current !== owner || draftStructure($('question').value)?.value !== value) return;
      const review = button(d.products ? 'Compound' : 'Reaction', '', () => editTarget(value), 'soft');
      review.prepend(picture(d.svg, value));
      box.replaceChildren(review, button('Use structure', 'check', () => attach(d), 'soft'));
      box.hidden = false;
    } catch {
      // Ordinary text may resemble SMILES. Show errors for explicit structures on submit.
    }
  }, 350);
}

function attach(data, original = data.smiles) {
  const smiles = data.smiles;
  const compound = !!data.products;
  const prior = current;
  const item = canAttach(prior) ? prior : newItem();
  const candidate = draftStructure(prior.draft);
  const match = (compound ? config.products : config.examples)?.find(e => e.smiles === smiles);
  item.both = prior.both;
  item.structureStart = item.messages.length;
  if (candidate && [original, smiles].includes(candidate.value)) item.draft = candidate.question;
  if (hasQuery(item.query)) item.previous = [item.query, ...item.previous].slice(0, 10);
  item.query = {};
  if (compound) {
    item.product = smiles;
    item.query = { product: smiles };
  } else {
    item.smiles = smiles;
    if (match) {
      item.example = match.id;
      item.query = defaults(match);
    } else {
      if (data.formed.length === 1) item.query.formed_bond = data.formed[0];
      if (data.broken.length === 1) item.query.broken_bond = data.broken[0];
    }
  }
  if (['New chat', 'New investigation'].includes(item.name))
    item.name = match ? match.id + ' · ' + (match.family || match.scaffold) :
      (compound ? 'Compound' : 'Reaction') + ' · ' + smiles.split('>').at(-1).slice(0, 35);
  item.tab = config.agent ? 'agent' : 'search';
  const live = $('live').checked && item === prior;
  openItem(item);
  $('live').checked = live;
  $('live-note').hidden = !live;
  if (config.agent) $('question').focus();
}

function editTarget(initial = current.product || current.smiles || '', kind = current.product ? 'retro' : '') {
  const body = modal('Reaction or compound');
  const input = el('textarea', 'mono');
  const error = el('p', 'error');
  const preview = el('div');
  input.rows = 3;
  input.maxLength = 12000;
  input.value = initial;
  input.placeholder = 'CCBr.N>>CCN  or  CC(=O)Oc1ccccc1C(=O)O';
  input.required = true;
  const picker = el('select', '', new Option('Paste your own SMILES', ''));
  const groups = [
    ['Reactions', config.examples], ['Compounds', config.products || []],
  ];
  if (kind === 'retro') groups.reverse();
  for (const [name, items] of groups) {
    if (!items.length) continue;
    const group = el('optgroup');
    group.label = name;
    for (const e of items) group.append(new Option(e.id + ' · ' + (e.title || e.scaffold), e.id));
    picker.append(group);
  }
  const samples = [...config.examples, ...(config.products || [])];
  const submit = el('button', 'primary right', 'Use structure');
  const hint = canAttach(current) ? 'Paste one compound or a complete reaction, including any required stereochemistry.' :
    'Changing the structure starts a new chat and keeps this one in your history.';
  const form = el('form', '', el('label', '', 'Example', picker),
    el('label', '', 'Reaction or compound SMILES', input),
    el('p', 'hint', hint), error, preview,
    el('div', 'actions', button('Cancel', '', close),
      button('Preview', 'search', () => check(false), 'secondary'), submit));
  body.append(form);
  picker.onchange = () => {
    input.value = samples.find(e => e.id === picker.value)?.smiles || '';
    input.dispatchEvent(new Event('input'));
    if (input.value) check(false);
    else input.focus();
  };
  let revision = 0;
  input.oninput = () => {
    revision++;
    submit.disabled = false;
    picker.value = samples.find(e => e.smiles === input.value.trim())?.id || '';
    preview.replaceChildren();
    error.textContent = '';
  };
  async function check(use) {
    const smiles = input.value.trim();
    if (!smiles) {
      error.textContent = 'Enter a reaction or compound SMILES.';
      return;
    }
    const id = ++revision;
    error.textContent = '';
    submit.disabled = true;
    preview.replaceChildren(loading('Checking structure…'));
    try {
      const d = await readStructure(smiles);
      if (id !== revision || !body.isConnected || !$('modal').open) return;
      if (!use) {
        const label = d.products ? 'Compound · ' + d.canonical :
          d.status === 'resolved' ? 'Reaction · Formed ' + (d.formed.join(', ') || '—') +
            ' · Broken ' + (d.broken.join(', ') || '—') : 'Reaction · Bond changes unresolved';
        preview.replaceChildren(picture(d.svg, d.smiles), el('p', 'hint', label));
      } else if ((current.product || current.smiles) === smiles) close();
      else attach(d, initial);
    } catch (err) {
      if (id !== revision) return;
      preview.replaceChildren();
      error.textContent = err.message;
    } finally {
      if (id === revision) submit.disabled = false;
    }
  }
  form.onsubmit = (evt) => {
    evt.preventDefault();
    check(true);
  };
  input.dispatchEvent(new Event('input'));
  if (initial) check(false);
  input.focus();
}

// Search and bookmarks belong to the chat. The reagent tools temporarily
// cover that panel and leave its results, scroll position and filters intact.
function updateTools() {
  const reagent = $('reagent-dialog');
  const usingLibrary = reagent.open && !reagent.matches(':modal');
  const panel = $('evidence-panel');
  panel.hidden = usingLibrary || current.tab === 'agent';
  const floating = overlay.matches && (usingLibrary || !panel.hidden);
  $('tool-backdrop').hidden = !floating;
  main.inert = floating || $('shell').classList.contains('open');
  $('sidebar').inert = floating;
  for (const b of document.querySelectorAll('#tools button, [data-view="pins"]')) {
    const active = usingLibrary ? b.id === reagentTool : b.dataset.view === current.tab;
    b.classList.toggle('selected', active);
    b.setAttribute('aria-expanded', String(active));
    b.setAttribute('aria-pressed', String(active));
  }
  updateLayout();
}

function resetWidth() {
  $('shell').classList.remove('tool-wide');
  $('panel-expand').setAttribute('aria-pressed', 'false');
  $('panel-expand').title = 'Expand panel';
  $('panel-expand').setAttribute('aria-label', 'Expand panel');
}

function showPanel(name, review = false, focus = true) {
  if (compact.matches) sidebar(false);
  $('reagent-dialog').close();
  current.tab = ['search', 'pins'].includes(name) ? name : 'agent';
  const search = current.tab === 'search', pins = current.tab === 'pins';
  $('panel-title').textContent = search ? 'Search precedents' : 'Shortlist';
  $('total').hidden = !search;
  $('search-view').hidden = !search;
  $('pins-view').hidden = !pins;
  if (search || pins) $('evidence-panel').append($('compare-bar'));
  else {
    $('active').before($('compare-bar'));
    resetWidth();
  }
  updateTools();
  if (search && !$('results').childElementCount) loadPage(offset);
  if (pins) {
    shortlist();
    showEvidence(current, 0, review);
  }
  if (focus && !$('modal').open) {
    (search ? $('filter') : pins ? $('panel-close') : $('question')).focus({ preventScroll: true });
  }
  save();
}

function dismissTool() {
  if ($('reagent-dialog').open) $('reagent-dialog').close();
  else if (current.tab !== 'agent') showPanel('agent');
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
  const active = hasQuery(q);
  $('search-intro').hidden = active;
  $('search-examples').hidden = active;
  $('single-option').hidden = !active;
  $('filter').querySelector('span').textContent = active ? 'Filters' : 'Set filters';
  $('scope').hidden = !(e && e.broad !== e.site && [e.broad, e.site].includes(q.site));
  $('specific').setAttribute('aria-pressed', String(e?.site === q.site));
  $('broad').setAttribute('aria-pressed', String(e?.broad === q.site));
  $('single').checked = !!q.single_stage;
  $('query').disabled = true;
  $('query').hidden = !active;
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
  $('search-view').scrollTop = 0;
  tools();
  const results = $('results'),
    count = $('total'),
    pagination = $('pages');
  pagination.replaceChildren();
  count.textContent = '';
  if (!hasQuery(current.query)) {
    results.replaceChildren();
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
        $('results').scrollIntoView();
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
      ingredientButtons(row, openReagents, '', reagentScope(row)),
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
    if (config.agent && !secondary) {
      const error = el('span', 'error');
      meta.append(button('Add to chat draft', 'chat', () => {
        try {
          addToolDraft('Review the reported conditions in ' + row.ref + ' and explain their relevance to my question.');
        } catch (e) {
          error.textContent = e.message;
        }
      }, 'secondary'), error);
    }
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
    body.append(el('h3', '', 'Recorded ingredients'),
      ingredientButtons(row, openReagents, secondary ? library : '', reagentScope(row, library)),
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
        button('Browse precedents', 'stack', () => showPanel('search'), 'secondary'),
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
      ...(item.product ? { route_checks: await routeExport(item, api) } : {}),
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
  $('thinking').hidden = !choices.length;
  if (choices.includes(value)) $('effort').value = value;
}
function shareInfo() {
  const box = modal('Agent and workspace', 'small');
  box.append(
    el(
      'p',
      '',
      'Sending a message starts a Codex turn using your local CLI and configured provider. It can run Python in a temporary working directory and consult the pilot database, reagent library and local Roche screens.',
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
      'The browser saves chats locally for this dataset. Turn logs are under precedent_poc/data/web/runs. Agent responses are unverified research suggestions.',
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
  $('send').disabled = !!running || checking || !$('question').value.trim();
  if (running) $('progress').textContent = running.name + ' · ' + (running.progress || 'Starting…');
}
function resizeInput() {
  // Native rows keep the field responsive even with a strict style policy.
  const input = $('question');
  input.rows = main.classList.contains('home') ? 2 : 1;
  const baseline = input.clientHeight;
  while (input.rows < 5 && baseline > 0 && input.scrollHeight > input.clientHeight + 3) input.rows++;
}
async function showMessage(node, entry, product) {
  const { text } = entry;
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
      const chunks = n.data.split(/\b((?:(?:expanded|patents):)?r[1-9]\d{0,17}\.[a-f0-9]{10}|(?:CAS |CAS: ?|cas:)\d{2,7}-\d{2}-\d)\b/g);
      if (chunks.length > 1)
        n.replaceWith(
          ...chunks.map((s, k) => {
            if (k % 2 === 0) return s;
            // Treat a model-supplied CAS as a lookup request, never as verified evidence.
            if (/^cas/i.test(s)) {
              if (n.parentElement?.closest('pre')) return s;
              const cas = s.replace(/^cas:?\s*/i, '');
              return button(s, '', () => openReagents({ cas }), 'rg-cas', 'Look up CAS ' + cas);
            }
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
      displayRoutes(node, product, text, api);
  }
}
function conversation() {
  const view = $('agent-view');
  view.replaceChildren();
  if (!current.messages.length) {
    if (!current.product && !current.smiles) return;
    const prompts = current.product
      ? [starterPrompts.retro.text, 'Find experiments that construct the core of this product. Which bonds are formed in each example?']
      : [starterPrompts.conditions.text, starterPrompts.optimize.text];
    if (config.agent) {
      view.append(el('h3', '', 'Try asking'));
      for (const suggestion of prompts)
        view.append(
          button(
            suggestion,
            'spark',
            () => appendDraft(suggestion),
            'suggestion',
          ),
        );
    } else
      view.append(
        empty(
          'Agent unavailable',
          config.reason,
          button('Explore the database', 'stack', () => showPanel('search'), 'secondary'),
        ),
      );
    return;
  }
  for (const [index, entry] of current.messages.entries()) {
    const item = el('div', 'message ' + entry.role, entry.text);
    if (entry.role === 'user' && previousTasks[entry.mode])
      item.prepend(el('span', 'message-mode', previousTasks[entry.mode].label));
    view.append(item);
    if (entry.role === 'assistant')
      showMessage(item, entry, index >= (current.structureStart || 0) ? current.product : '');
  }
  const count = retained(current).length;
  if (count) {
    view.append(button('Review retained evidence · ' + count, 'history', () => showPanel('pins', true), 'soft evidence-link'));
  }
  if (current.job) view.append(loading('Waiting for the local agent…'));
}
// Recreate the original instructions only for messages sent with the old presets.
const previousTasks = {
  conditions: { label: 'Conditions', task: 'Reaction condition recommendation' },
  retro: { label: 'Retrosynthesis', task: 'Retrosynthesis' },
};
function historyText(entry) {
  const task = previousTasks[entry.mode]?.task;
  return task ? '[' + task + ']\n' + entry.text : entry.text;
}

async function send(evt) {
  evt.preventDefault();
  let question = $('question').value.trim();
  if (checking || running || !question) return;
  if (question.length > $('question').maxLength) {
    $('input-error').textContent = 'Shorten this message to 20,000 characters.';
    return;
  }
  const candidate = draftStructure(question);
  const owner = current;
  if (candidate) {
    checking = true;
    clearTimeout(previewTimer);
    updateActive();
    try {
      const data = await readStructure(candidate.value);
      if (current !== owner || !canAttach(owner) || question !== $('question').value.trim()) return;
      attach(data);
      question = candidate.question || (data.products ? starterPrompts.retro : starterPrompts.conditions).text;
      if (!config.agent) return;
      $('question').value = current.draft = question;
      save();
    } catch (err) {
      if (current !== owner || question !== $('question').value.trim()) return;
      if (candidate.explicit || err.status !== 422) {
        $('input-error').textContent = err.message;
        return;
      }
    } finally {
      checking = false;
      updateActive();
    }
  }
  if (!config.agent) {
    editTarget(question);
    return;
  }
  const i = current;
  const payload = {
    question,
    smiles: i.smiles,
    product: i.product || '',
    live_literature: $('live').checked,
    libraries: $('both').checked && hasBoth()
      ? { expanded: config.libraries.expanded.sha256, patents: config.libraries.patents.sha256 } : {},
    search: i.query,
    pins: i.pins.map((p) => p.ref),
    model: $('model').value,
    reasoning_effort: $('effort').value,
    history: i.messages
      .filter((m) => m.role !== 'error')
      .slice(-12)
      .map((m) => ({ role: m.role, text: historyText(m).slice(0, 6000) })),
  };
  running = i;
  $('stop').disabled = true;
  updateActive();
  try {
    await recoverSources(i);
    payload.evidence = retained(i).map(({ ref, id, links }) => ({ ref, id, links }));
    const { job } = await api('turn', payload);
    i.job = job;
    if (i.draft.trim() === question) i.draft = '';
    if (['New chat', 'New investigation'].includes(i.name)) i.name = question.slice(0, 45);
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
    if (i === current) {
      $('live').checked = false;
      $('live-note').hidden = true;
      $('detected').hidden = true;
      $('question').value = i.draft;
      updateComposer();
      updateLayout();
      conversation();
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
  if (i === current) {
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

function filterPrecedents(identifier) {
  $('reagent-dialog').close();
  if (current.tab !== 'search') showPanel('search');
  showFilters();
  $('more-filters').open = true;
  const field = $('filters').elements.ingredient;
  field.value = identifier;
  field.focus();
}

function appendDraft(text) {
  const input = $('question');
  const next = [input.value.trimEnd(), text].filter(Boolean).join('\n\n');
  if (next.length > input.maxLength) {
    notice('Shorten the chat draft before adding this request.');
    return;
  }
  input.value = next;
  input.dispatchEvent(new Event('input'));
  input.focus();
}

function addToolDraft(text) {
  if ($('question').value.length + text.length + 2 > $('question').maxLength)
    throw new Error('Shorten the chat draft before adding this question.');
  close();
  showPanel('agent');
  appendDraft(text);
}

function connect() {
  $('compare-open').onclick = () => compareSources();
  $('new').onclick = () => {
    const blank = saved.find(i => isBlank(i) && !i.draft && i.name === 'New chat');
    const i = blank || newItem();
    i.tab = 'agent';
    delete i.both;
    openItem(i);
    $('question').focus();
  };
  $('manage').onclick = manage;
  $('edit').onclick = () => editTarget();
  $('attach').onclick = () => editTarget(draftStructure($('question').value)?.value);
  if (config.agent) {
    for (const [key, prompt] of Object.entries(starterPrompts)) {
      const b = button(prompt.title, prompt.icon, () => appendDraft(prompt.text), 'starter');
      b.dataset.prompt = key;
      b.append(el('small', '', prompt.description));
      $('prompts').append(b);
    }
  } else {
    $('prompt-label').textContent = 'Local tools';
    $('prompts').append(button('Search precedents', 'stack', () => showPanel('search'), 'secondary'));
    $('all').textContent = 'Browse examples';
  }
  $('live').onchange = () => { $('live-note').hidden = !$('live').checked; };
  $('both').onchange = () => {
    current.both = $('both').checked;
    updateComposer();
    save();
  };
  $('scheme').onclick = showTarget;
  $('export').onclick = download;
  $('dataset').onclick = dataInfo;
  $('info').onclick = shareInfo;
  $('all').onclick = allExamples;
  $('search-examples').onclick = allExamples;
  $('reagents').onclick = () => openLibrary('lookup');
  $('hte-designer').onclick = () => openLibrary('designer');
  $('panel-close').onclick = dismissTool;
  $('tool-backdrop').onclick = dismissTool;
  $('panel-expand').onclick = () => {
    const wide = $('shell').classList.toggle('tool-wide');
    $('panel-expand').setAttribute('aria-pressed', String(wide));
    $('panel-expand').title = wide ? 'Restore panel width' : 'Expand panel';
    $('panel-expand').setAttribute('aria-label', $('panel-expand').title);
  };
  overlay.onchange = updateTools;
  new ResizeObserver(resizeInput).observe($('composer'));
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
    if (evt.key !== 'Escape' || evt.defaultPrevented || document.querySelector(':modal, :popover-open')) return;
    if ($('shell').classList.contains('open')) sidebar(false);
    else dismissTool();
  });
  document.querySelectorAll('[data-view]').forEach((b) => (b.onclick = () => showPanel(b.dataset.view)));
  $('filter').onclick = showFilters;
  $('single').onchange = (evt) => changeQuery({ ...current.query, single_stage: evt.target.checked });
  $('specific').onclick = () => changeQuery({ ...current.query, site: activeExample().site });
  $('broad').onclick = () => changeQuery({ ...current.query, site: activeExample().broad });
  $('question').oninput = () => {
    current.draft = $('question').value;
    $('input-error').textContent = '';
    previewDraft();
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

function openLibrary(tool) {
  if (compact.matches) sidebar(false);
  resetWidth();
  openReagents(tool === 'lookup' ? undefined : {}, null, tool);
}

function openLinkedRecord() {
  if (['#reagents', '#hte', '#coverage', '#review', '#proposals', '#gaps'].includes(location.hash)) {
    const tool = location.hash.slice(1);
    history.replaceState(null, '', location.pathname + location.search);
    if (compact.matches) sidebar(false);
    if (tool === 'reagents' || tool === 'hte') openLibrary(tool === 'hte' ? 'designer' : 'lookup');
    else if (tool === 'proposals' || tool === 'gaps') openReagents({ kind: tool }, null, 'review');
    else openReagents({}, null, tool);
    return;
  }
  if (location.hash === '#chat') {
    history.replaceState(null, '', location.pathname + location.search);
    $('new').click();
    return;
  }
  if (['#retro', '#conditions'].includes(location.hash)) {
    const mode = location.hash.slice(1);
    history.replaceState(null, '', location.pathname + location.search);
    if (!isBlank(current) || current.draft) openItem(newItem());
    showPanel('agent');
    if (config.agent) appendDraft(starterPrompts[mode].text);
    editTarget('', mode);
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
  $('both-option').hidden = !hasBoth();
  $('dataset-name').textContent = libraryNames[activeLibrary()] || (config.dataset.literature ? 'Literature library' : 'Pilot sample');
  $('dataset-size').textContent = config.dataset.rows.toLocaleString() + ' records';
  $('connection').classList.add('on');
  document.querySelector('.bottom').hidden = false;
  for (const id of ['settings', 'web-option']) $(id).hidden = !config.agent;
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
  const startMode = ['#chat', '#retro', '#conditions'].includes(location.hash);
  const selected = saved.find(item => startMode
    ? isBlank(item) && !item.draft && item.name === 'New chat'
    : item.id === state?.active) || newItem();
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
