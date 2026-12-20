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
  request,
} from './ui.js';

const limit = 8;
const compact = matchMedia('(max-width: 1000px)');
const imageCache = new Map();
let config,
  storageKey,
  current,
  running,
  saved = [],
  offset = 0;
let version = 0,
  queryVersion = 0,
  pinVersion = 0;
const api = (url, body, method) => request(url, config?.token, body, method);
const example = (id) => config.examples.find((item) => item.id === id);
const defaults = (e) => ({ formed_bond: e.formed_bond, site: e.site });
const activeExample = () => example(current.example);
const pinFor = (ref) => current.pins.find((item) => item.ref === ref);
const noImage = ({ svg, ...data }) => data;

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
  write(storageKey, { active: current.id, saved });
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
  offset = 0;
  navigation();
  save();
  const e = activeExample();
  $('heading').textContent = e?.title || (i.smiles ? 'Target reaction' : 'Start an investigation');
  $('family').hidden = !e;
  $('family').textContent = e?.family || '';
  $('scheme').hidden = !i.smiles;
  $('edit').replaceChildren(icon(i.smiles ? 'edit' : 'plus'), i.smiles ? 'Edit reaction' : 'Add reaction');
  $('question').value = i.draft;
  resizeInput();
  $('results').replaceChildren();
  $('total').textContent = '';
  $('pages').replaceChildren();
  $('feed').scrollTop = 0;
  updateActive();
  updatePins();
  selectTab(i.tab);
  if (!i.smiles) return;
  $('molecule').replaceChildren(loading('Drawing target…'));
  try {
    const data = imageCache.get(i.smiles) || (await api('target', { smiles: i.smiles }));
    cacheTarget(data);
    if (version === v) $('molecule').replaceChildren(picture(data.svg, i.smiles));
  } catch (error) {
    if (version === v) $('molecule').textContent = error.message;
  }
}
function cacheTarget(t) {
  if (imageCache.size >= 15) imageCache.delete(imageCache.keys().next().value);
  imageCache.set(t.smiles, t);
}
function showTarget() {
  const d = imageCache.get(current.smiles),
    e = activeExample();
  if (!d) return;
  const body = modal('Target reaction', 'large');
  body.append(picture(d.svg, d.smiles));
  if (e) body.append(el('p', '', e.description));
  const edits =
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
      button('Edit reaction', 'edit', editTarget, 'soft right'),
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
  if (current.smiles || hasQuery(current.query)) {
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
function editTarget() {
  const body = modal(current.smiles ? 'Edit reaction' : 'Add reaction');
  const input = el('textarea', 'mono'),
    error = el('p', 'error'),
    preview = el('div');
  input.rows = 4;
  input.maxLength = 12000;
  input.value = current.smiles;
  input.placeholder = 'Brc1ccccc1.N1CCCCC1>>c1ccc(N2CCCCC2)cc1';
  input.required = true;
  const submit = el('button', 'primary right', 'Use reaction');
  const hint = current.smiles
    ? 'Changing the structure starts a new investigation and preserves the current evidence.'
    : 'Use reactants>>products. We can start the search with the observed bond changes.';
  const form = el(
    'form',
    '',
    el('label', '', 'Reaction SMILES', input),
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
  body.append(form);
  input.oninput = () => {
    preview.replaceChildren();
    error.textContent = '';
  };
  async function check(use) {
    const smiles = input.value.trim();
    if (!smiles) {
      error.textContent = 'Paste reaction SMILES first.';
      return;
    }
    error.textContent = '';
    submit.disabled = true;
    preview.replaceChildren(loading('Checking the reaction graph…'));
    try {
      const d = imageCache.get(smiles) || (await api('target', { smiles }));
      if (!body.isConnected || !$('modal').open || smiles !== input.value.trim()) return;
      cacheTarget(d);
      if (!use) {
        preview.replaceChildren(
          picture(d.svg, d.smiles),
          el(
            'p',
            'hint',
            d.status === 'resolved'
              ? 'Formed ' + (d.formed.join(', ') || '—') + '  ·  Broken ' + (d.broken.join(', ') || '—')
              : 'Graph unresolved. Set the search filters manually.',
          ),
        );
        return;
      }
      if (current.smiles === smiles) {
        close();
        return;
      }
      const i =
        current.smiles ||
        current.pins.length ||
        current.messages.length ||
        current.job ||
        hasQuery(current.query)
          ? newItem()
          : current;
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

function selectTab(name) {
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
  if (name === 'pins') shortlist();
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

function showQuery(code) {
  const body = modal('Python query');
  body.append(
    el(
      'p',
      'hint',
      'Run from the repository root with the pilot environment. The full selection stays in Python.',
    ),
    el('pre', 'mono', code),
    el(
      'div',
      'actions',
      button('Edit filters', 'filter', showFilters, 'secondary'),
      copyButton(code, 'Copy Python'),
    ),
  );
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
    $('query').onclick = () => showQuery(data.python);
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
function card(row, notes) {
  const citation = row.title || row.reference || 'No publication supplied';
  const ids = row.labels.length ? row.labels : row.ingredients;
  const info = el(
    'span',
    '',
    el('span', 'meta', stage(row.stages), el('code', 'reference', row.ref)),
    el('span', 'labels', ids.join(' · ') || 'No ingredients listed'),
    el('span', 'source', citation),
  );
  const open = button('', '', () => inspect(row.ref), 'row');
  open.setAttribute('aria-label', 'Inspect ' + row.ref + ' · ' + citation);
  open.append(el('span', 'mini', picture(row.svg, row.smiles)), info);
  const article = el('article', 'record', open, bookmark(row));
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
async function inspect(ref) {
  const body = modal('Source record', 'large');
  body.append(loading('Opening the cited observation…'));
  try {
    const [row] = await api('evidence', { refs: [ref] });
    const names = row.labels.length ? row.labels : row.ingredients;
    const meta = el(
      'div',
      'flex source-meta',
      stage(row.stages),
      el('code', 'reference', row.ref),
      bookmark(row, true),
    );
    body.replaceChildren(meta, picture(row.svg, row.smiles));
    if (row.status !== 'resolved') body.append(el('p', 'warning', 'The reaction graph is unresolved.'));
    if (row.stages !== 1)
      body.append(
        el(
          'p',
          'warning',
          'Check step attribution. The recorded ingredients may apply to different stages.',
        ),
      );
    body.append(el('h3', '', 'Recorded ingredients'), el('p', '', names.join(' · ') || 'None listed.'));
    if (row.labels.join() !== row.ingredients.join())
      body.append(el('p', 'hint', 'Original identifiers · ' + row.ingredients.join(' · ')));
    if (row.notes) body.append(el('h3', '', 'Source notes'), el('p', '', row.notes));
    if (row.procedure) body.append(el('h3', '', 'Reported procedure'), el('p', '', row.procedure));
    if (row.outcomes.length) {
      const values = row.outcomes.map((o) => {
        const label = (o.outcome_type || '')
          .replace(/^reported_/, '')
          .replace(/_pct$/, '')
          .replaceAll('_', ' ');
        const unit = o.unit === 'percent' ? '%' : o.unit ? ' ' + o.unit : '';
        return (
          label.charAt(0).toUpperCase() +
          label.slice(1) +
          ' ' +
          (o.value ?? o.raw_value ?? 'unreported') +
          unit
        ).trim();
      });
      body.append(el('h3', '', 'Reported outcomes'), el('p', '', values.join(' · ')));
    }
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
        copyButton(row.ref, 'Copy ref'),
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
  const view = $('pins-view'),
    refs = current.pins.map((p) => p.ref);
  if (!refs.length) {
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
        'Saved in this browser. The agent receives the source references. Your notes stay local.',
      ),
      ...rows.map((r) => card(r, true)),
    );
  } catch (err) {
    if (v === pinVersion) view.replaceChildren(empty('Could not load the shortlist', err.message));
  }
}

async function download() {
  const item = structuredClone(current);
  $('export').disabled = true;
  try {
    const { pins, draft, ...investigation } = item;
    const rows = pins.length ? await api('evidence', { refs: pins.map((p) => p.ref) }) : [];
    const data = {
      schema: 'precedent_lab.v1',
      exported: new Date().toISOString(),
      dataset: config.dataset,
      ...investigation,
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
      'The question, target reaction, active filters, up to 20 shortlisted references and excerpts from the last 12 messages are included. Source records the agent inspects can also reach the provider.',
    ),
    el(
      'p',
      '',
      'Web search and inherited MCP servers are disabled for the pilot. Only use data you are permitted to share with your model provider.',
    ),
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
      const chunks = n.data.split(/\b(r[1-9]\d{0,17}\.[a-f0-9]{10})\b/g);
      if (chunks.length > 1)
        n.replaceWith(
          ...chunks.map((s, k) => {
            if (k % 2 === 0) return s;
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
      for (const r of sources) {
        const title = button('', '', () => inspect(r.ref), 'cite-title');
        title.append(
          el('span', 'meta', stage(r.stages), el('code', 'reference', r.ref)),
          el('span', 'source', r.reference || 'No publication supplied'),
        );
        list.append(el('div', 'flex', title, bookmark(r)));
      }
      node.append(list);
    }
    if (result.unresolved)
      node.append(
        el(
          'p',
          'warning',
          'Some references could not be verified. Only the first 20 distinct references are checked.',
        ),
      );
    entry.citations = sources.map(({ ref, id }) => ({ ref, id }));
    save();
  } catch {
    /* Preserve the original plain message. */
  }
}
function conversation() {
  const view = $('agent-view');
  view.replaceChildren();
  if (!current.messages.length) {
    const prompts = [
      'Find up to five distinct condition systems supported by the closest precedents. Cite the sources and explain any gaps.',
      'Compare the shortlisted sources. Which reagents and catalysts are supported for this step?',
      'Which nearby functional groups could change the choice of conditions?',
    ];
    const intro =
      activeExample()?.description ||
      'Use a reaction above or include reactants and products in your question.';
    view.append(el('p', '', intro));
    if (config.agent) {
      view.append(el('h3', '', 'Ask about this reaction'));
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
  running = i;
  $('stop').disabled = true;
  updateActive();
  try {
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
      time: new Date().toISOString(),
      pins: payload.pins,
      search: payload.search,
    });
    i.tab = 'agent';
    if (i === current) {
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
        i.messages.push({
          role: success ? 'assistant' : 'error',
          text: success ? data.answer : data.progress,
          job: i.job,
        });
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
    $('agent-view').lastElementChild?.scrollIntoView({ block: 'start' });
  } else notice('Turn finished in ' + i.name);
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
  $('new').onclick = () => openItem(newItem());
  $('manage').onclick = manage;
  $('edit').onclick = editTarget;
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

async function start() {
  icons(document);
  sidebar(!compact.matches);
  theme(read('pl-dark'));
  config = await api('workspace');
  storageKey = 'pl-session-v1-' + config.dataset.sha256;
  const state = read(storageKey);
  saved = state?.saved || [];
  const selected = saved.find((item) => item.id === state?.active) || newItem(config.examples[0]);
  $('dataset-name').textContent = config.dataset.literature ? 'Literature sample' : 'Pilot sample';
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
  openItem(selected);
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
