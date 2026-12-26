// Optional conversation presets. Input type always comes from the submitted structure.
export const chatModes = {
  general: {
    label: 'General', icon: 'chat', task: '',
    heading: 'What are you working on?',
    placeholder: 'Ask anything, or paste a reaction or compound SMILES',
    examples: ['C35', 'W04'],
    suggestions: [
      'Describe this structure and highlight useful questions to investigate.',
      'What related experiments have been reported? Cite the sources and flag gaps.',
    ],
  },
  conditions: {
    label: 'Conditions', icon: 'flask', task: 'Reaction condition recommendation',
    heading: 'Which reaction needs conditions?',
    placeholder: 'Paste a reaction SMILES or ask for conditions',
    examples: ['C35', 'S13', 'A12'],
    suggestions: [
      'Recommend conditions using the closest experimental precedents. Explain the evidence, differences and uncertainties.',
      'Which nearby functional groups could change the choice of conditions?',
    ],
  },
  retro: {
    label: 'Retrosynthesis', icon: 'branch', task: 'Retrosynthesis',
    heading: 'What would you like to synthesize?',
    placeholder: 'Paste a target SMILES or ask for a synthesis route',
    examples: ['W04', 'W14', 'W15'],
    suggestions: [
      'Propose two distinct retrosynthetic routes. Show the key steps and cite experimental evidence. Flag gaps and check stereochemistry.',
      'Find experiments that construct the core of this product. Which bonds are formed in each example?',
    ],
  },
};

// Static line icons and common view helpers. User and record strings are plain text.
const paths = {
  flask: 'M9 3h6m-5 0v7L4 19q-1 2 1 2h14q2 0 1-2l-6-9V3M7 15h10',
  branch: 'M6 8v8m0-4h6q3 0 3-3V8m-3 4q3 0 3 3v1M4 4h4v4H4zM4 16h4v4H4zM13 4h4v4h-4zM13 16h4v4h-4z',
  globe: 'M2 12a10 10 0 1 0 20 0 10 10 0 1 0-20 0M2 12h20M12 2c-6 5-6 15 0 20 6-5 6-15 0-20Z',
  compare: 'M12 2v20M8 5H3v14h5M16 5h5v14h-5',
  check: 'M4 13l5 5L20 6',
  panel: 'M5 4h14q2 0 2 2v12q0 2-2 2H5q-2 0-2-2V6q0-2 2-2ZM9 4v16',
  plus: 'M12 5v14M5 12h14',
  close: 'M6 6l12 12M6 18 18 6',
  grid: 'M4 4h6v6H4zM14 4h6v6h-6zM4 14h6v6H4zM14 14h6v6h-6z',
  database: 'M4 6a8 3 0 1 1 16 0 8 3 0 1 1-16 0M4 6v12a8 3 0 0 0 16 0V6M4 12a8 3 0 0 0 16 0',
  moon: 'M21 13A9 9 0 1 1 11 3a7 7 0 0 0 10 10Z',
  sun: 'M8 12a4 4 0 1 0 8 0 4 4 0 1 0-8 0M12 2v2m0 16v2M2 12h2m16 0h2M5 5l1 1m12 12 1 1M5 19l1-1M18 6l1-1',
  chevron: 'M9 6l6 6-6 6',
  back: 'M15 6l-6 6 6 6',
  more: 'M5 11.6v.8m7-.8v.8m7-.8v.8',
  edit: 'M13 5H6Q4 5 4 7v11q0 2 2 2h11q2 0 2-2v-6M10 15l.5-3.5L19 3a2 2 0 0 1 3 3l-8.5 8.5Z',
  download: 'M4 16v3q0 1 1 1h14q1 0 1-1v-3M12 3v12m-5-5 5 5 5-5',
  expand: 'M4 10V4h6M14 4h6v6M20 14v6h-6M4 14v6h6',
  stack: 'M3 7l9-4 9 4-9 4zM3 12l9 4 9-4M3 17l9 4 9-4',
  spark: 'M10 3c1 6 2 8 8 9-6 1-7 3-8 9-1-6-2-8-8-9 6-1 7-3 8-9ZM19 2v6m-3-3h6',
  bookmark: 'M6 21V5q0-2 2-2h8q2 0 2 2v16l-6-4Z',
  filter:
    'M3 7h3m5 0h10M3 17h10m5 0h3M6 7a2.5 2.5 0 1 0 5 0 2.5 2.5 0 0 0-5 0M13 17a2.5 2.5 0 1 0 5 0 2.5 2.5 0 0 0-5 0',
  code: 'M7 7l-5 5 5 5m10-10 5 5-5 5M14 4l-4 16',
  info: 'M3 12a9 9 0 1 1 18 0 9 9 0 1 1-18 0M12 11v5m0-9v.4',
  up: 'M12 20V4m-7 7 7-7 7 7',
  stop: 'M6 6h12v12H6z',
  search: 'M3 10a7 7 0 1 1 14 0 7 7 0 1 1-14 0M15 15l6 6',
  molecule: 'M12 2l9 5v10l-9 5-9-5V7zM7 9v6m5 3 5-3M12 6l5 3',
  chat: 'M20 12a8.5 8.5 0 1 0-16 4l-1 5 5-1a8.5 8.5 0 0 0 12-8Z',
  copy: 'M10 9h9q2 0 2 2v8q0 2-2 2h-9q-2 0-2-2v-8q0-2 2-2ZM4 15H3V5q0-2 2-2h10v2',
  history: 'M3 11a9 9 0 1 1 1 6M3 5v6h6m3-4v5l3 2',
};
export const $ = (id) => document.getElementById(id);
export function el(tag, cls, ...children) {
  const node = document.createElement(tag);
  if (cls) node.className = cls;
  node.append(...children);
  return node;
}
export function icon(name, size = 17) {
  const ns = 'http://www.w3.org/2000/svg';
  const svg = document.createElementNS(ns, 'svg'),
    path = document.createElementNS(ns, 'path');
  const attrs = {
    width: size,
    height: size,
    viewBox: '0 0 24 24',
    fill: 'none',
    stroke: 'currentColor',
    'stroke-width': name === 'more' ? 3 : name === 'up' ? 2.2 : 1.75,
    'stroke-linecap': 'round',
    'stroke-linejoin': 'round',
    'aria-hidden': 'true',
  };
  for (const [k, v] of Object.entries(attrs)) svg.setAttribute(k, v);
  path.setAttribute('d', paths[name]);
  svg.append(path);
  return svg;
}
export function icons(root) {
  root.querySelectorAll('[data-icon]').forEach((node) => {
    node.prepend(icon(node.dataset.icon, node.id === 'send' ? 20 : 17));
  });
}
export function button(text, glyph, click, cls = '', description = '') {
  const node = el('button', cls);
  node.type = 'button';
  if (glyph) node.append(icon(glyph));
  if (text) node.append(text);
  if (description) {
    node.title = description;
    node.setAttribute('aria-label', description);
  }
  node.onclick = click;
  return node;
}
export function picture(svg, alt) {
  if (!svg) return el('code', 'mono', alt);
  const image = new Image();
  image.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(svg);
  image.alt = alt;
  return image;
}

let timer;
export function notice(text, undo) {
  const node = $('notice');
  node.replaceChildren(text);
  if (undo)
    node.append(
      button('Undo', '', () => {
        undo();
        node.hidden = true;
      }),
    );
  node.hidden = false;
  clearTimeout(timer);
  timer = setTimeout(() => (node.hidden = true), undo ? 6500 : 4500);
}
export function modal(title, size = '') {
  const dialog = $('modal');
  $('modal-title').textContent = title;
  dialog.className = size;
  const body = el('div', '');
  $('body').replaceChildren(body);
  $('body').scrollTop = 0;
  if (!dialog.open) dialog.showModal();
  return body;
}
export const close = () => $('modal').close();
export const loading = (text) => el('div', 'empty', el('span', 'spinner'), text);
export const empty = (title, description, ...actions) =>
  el('div', 'empty', el('h2', '', title), el('p', '', description), ...actions);

export function copyButton(text, label) {
  const b = button(
    label,
    'copy',
    async () => {
      try {
        await navigator.clipboard.writeText(text);
        b.replaceChildren('Copied');
      } catch {
        b.replaceChildren('Select the text to copy');
      }
      setTimeout(() => b.replaceChildren(icon('copy'), label), 1800);
    },
    'secondary',
  );
  return b;
}

export function stage(value) {
  const text = value === 1 ? 'Single stage' : value ? value + ' stages' : 'Stages unknown';
  return el('span', value === 1 ? 'stage' : 'stage caution', text);
}

// Labels skip unidentified components. Keep the original groups and their order.
export function components(row) {
  const groups = row.ids ?? row.ingredients.map((id) => [id]);
  let index = 0;
  return groups.map((ids) => {
    const name = ids.length ? row.labels[index++] || ids[0] : 'ID missing';
    return { name, ids };
  });
}

export function ingredients(row) {
  return components(row).map((part) => part.name).join(' · ') || 'No ingredients listed';
}

export function identifiers(row) {
  const list = el('dl', 'raw-ids');
  components(row).forEach(({ name, ids }, i) => {
    list.append(
      el('dt', '', ids.includes(name) ? 'Component ' + (i + 1) : name),
      el('dd', 'mono', ids.join(' / ') || 'No identifier recorded'),
    );
  });
  if (!list.childElementCount) return el('p', 'hint', 'No component identifiers recorded.');
  return list;
}

export function compactRecord(row) {
  const meta = el('span', 'meta', stage(row.stages), el('code', 'reference', row.ref));
  if (row.status !== 'resolved') meta.append(el('span', 'stage caution', 'Graph unresolved'));
  const citation = row.citation || row.title || row.reference || 'No publication supplied';
  return el('span', 'record-info', meta,
    el('span', 'labels', ingredients(row)),
    el('span', 'source', citation),
  );
}

export function sourceNotes(row) {
  const content = document.createDocumentFragment();
  const labels = { catalyst_amd: 'Catalyst', reagent_amd: 'Reagent', solvent_amd: 'Solvent' };
  const entries = Object.entries(row.annotations || {});
  if (entries.length) {
    content.append(el('h3', '', 'Source annotations'));
    for (const [field, text] of entries)
      content.append(el('div', 'annotation', el('b', '', labels[field] || field), text));
    content.append(el('p', 'hint', 'Source labels alone do not establish ingredient roles.'));
  }
  if (row.notes) content.append(el('h3', '', 'Source notes'), el('p', '', row.notes));
  return content;
}

export function outcomes(row) {
  return row.outcomes.map((o) => {
    const label = (o.outcome_type || '').replace(/^reported_/, '').replace(/_pct$/, '').replaceAll('_', ' ');
    const unit = o.unit === 'percent' ? '%' : o.unit ? ' ' + o.unit : '';
    return (label.charAt(0).toUpperCase() + label.slice(1) + ' ' + (o.value ?? o.raw_value ?? 'unreported') + unit).trim();
  }).join(' · ');
}

export async function request(url, token, body, method) {
  let response;
  try {
    response = await fetch('/api/' + url, {
      method: method || (body ? 'POST' : 'GET'),
      headers: { 'Content-Type': 'application/json', 'X-Pilot-Token': token || '' },
      body: body ? JSON.stringify(body) : undefined,
    });
  } catch {
    throw new Error('Cannot reach the local server. Check that the pilot is running.');
  }
  if (!response.ok) {
    const data = await response.json().catch(() => ({}));
    const msg = Array.isArray(data.detail) ? data.detail[0]?.msg : data.detail;
    const err = new Error(msg || 'The server could not finish this request.');
    err.status = response.status;
    throw err;
  }
  return response.json();
}
