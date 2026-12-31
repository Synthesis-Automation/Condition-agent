// Single-role HTE design using the local catalog. Nothing is sent to a model.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 900 } });
  page.setDefaultTimeout(75000);
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const dialog = page.locator('#reagent-dialog');
  const results = page.locator('#reagent-page');
  const action = name => dialog.getByRole('button', { name, exact: true });
  const control = name => results.locator('[name=' + name + ']');
  const cards = results.locator('.rg-well');
  const comparison = results.locator('.rg-pooled');
  const compare = () => comparison.locator('summary').click();
  const requests = [];
  page.on('request', request => {
    if (request.url().endsWith('/api/reagents/hte')) requests.push(request.postDataJSON());
  });
  const context = results.locator('.rg-hte-context');
  const contexts = () => page.waitForResponse('**/api/reagents/hte-contexts');
  const openContext = async () => {
    const pending = contexts();
    await context.locator('summary').click();
    const response = await pending;
    assert.equal(response.status(), 200);
    return response.json();
  };
  const back = () => page.locator('#reagent-back').click();
  const shot = async name => {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/hte-' + name + '.png' });
  };
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  const draftFixture = process.env.PILOT_DRAFT_FIXTURE === '1';
  if (draftFixture) await page.route('**/api/workspace', async route => {
    const response = await route.fetch();
    const config = await response.json();
    await route.fulfill({ response, json: {
      ...config, agent: true, reason: '', models: [{ id: 'fixture', label: 'Draft test' }],
    } });
  });
  await page.route('**/api/turn**', route => {
    errors.push('Unexpected model request');
    return route.abort();
  });
  const ids = data => data.wells.map(w => w.material.substance_id);
  const build = async (change = () => action('Design HTE panel').click()) => {
    const pending = page.waitForResponse('**/api/reagents/hte');
    await change();
    const response = await pending;
    assert.equal(response.status(), 200);
    const data = await response.json();
    const request = response.request().postDataJSON();
    assert.equal(data.objective, request.objective);
    assert.equal('partners' in request, 'reaction' in request);
    assert.equal('catalyst' in request, 'ligand' in request);
    for (const key of ['reaction_smiles', 'reaction', 'partners', 'catalyst', 'ligand']) {
      if (key in request) assert.deepEqual(data.context[key], request[key]);
    }
    await expect(control('objective')).toHaveValue(data.objective);
    assert.equal(data.wells[0].strategy, 'reference');
    assert.equal(new Set(ids(data)).size + data.unfilled, data.budget);
    await expect(results.locator('.rg-hte-results h3')).toHaveText(data.wells.length + ' of ' + data.budget + ' wells');
    await expect(cards).toHaveCount(data.wells.length);
    await expect(cards.first().locator('.rg-identity > button')).toHaveText(data.wells[0].material.name);
    await expect(cards.first().getByRole('button', { name: 'Exclude' })).toHaveCount(0);
    if (data.unfilled) await expect(results).toContainText(data.unfilled + ' unfilled');
    return data;
  };
  const select = (name, value) => build(() => control(name).selectOption(value));
  const downloadPanel = async data => {
    const download = page.waitForEvent('download');
    await action('Download CSV').click();
    const file = await download;
    assert.equal(file.suggestedFilename(), 'hte-' + data.role + '-' + data.objective + '-review.csv');
    const csv = await fs.readFile(await file.path(), 'utf8');
    assert.equal(csv, data.csv);
    assert.ok(csv.split('\n')[0].includes('Objective'));
    assert.ok(csv.includes(',' + data.objective + ','));
    return csv;
  };
  const workspace = page.waitForResponse('**/api/workspace');
  await page.goto(base + '/#chat');
  const config = await (await workspace).json();
  await expect(page.locator('#boot')).toBeHidden({ timeout: 75000 });
  if (config.agent) await page.locator('#question').fill('Keep this question.');

  // The direct tool resolves the actual reference before designing a panel.
  await page.locator('#hte-designer').click();
  await expect(results.locator('[name=query]')).toBeVisible({ timeout: 75000 });
  assert.equal(await dialog.evaluate(node => node.matches(':modal')), false);
  await expect(dialog.locator('nav')).toBeHidden();
  await expect(page.locator('#reagent-title')).toHaveText('HTE designer');
  await shot('start');
  const query = control('query');
  await action('Start panel').click();
  await expect(results).toContainText('Enter a material');
  await query.fill('BINAP');
  await query.press('Enter');
  await expect(results.locator('.rg-main')).toContainText('ambiguous', { timeout: 75000 });
  await expect(results.locator('.rg-section .rg-chip')).toHaveCount(2);
  assert.equal(requests.length, 0);
  // Editing invalidates the response even if the lookup finishes successfully.
  let release;
  const hold = new Promise(resolve => { release = resolve; });
  await page.route('**/api/reagents/lookup', async route => {
    await hold;
    await route.continue();
  }, { times: 1 });
  const started = page.waitForRequest('**/api/reagents/lookup');
  await query.fill('THF');
  await query.press('Enter');
  await started;
  await query.fill('TMEDA');
  const done = page.waitForResponse('**/api/reagents/lookup');
  release();
  await done;
  await query.press('Enter');
  await expect(results).toContainText('Choose which role');
  assert.equal(requests.length, 0);
  await back();
  await expect(query).toHaveValue('TMEDA');
  const direct = await build(() => action('XPhos Pd(crotyl)Cl').first().click());
  assert.equal(direct.query, 'cas:1798782-02-1');
  assert.equal(direct.precursor, 'Pd(crotyl)Cl');
  await expect(control('precursor')).toBeHidden();
  const proposals = results.locator('.rg-proposals');
  const jumps = proposals.locator('.rg-jump:visible');
  await expect(jumps).toHaveCount(Math.min(4, direct.wells.length));
  if (direct.wells.length > 4) {
    await proposals.getByRole('button', { name: 'Show all ' + direct.wells.length }).click();
    await expect(jumps).toHaveCount(direct.wells.length);
    await proposals.getByRole('button', { name: 'Show first 4' }).click();
    await expect(jumps).toHaveCount(4);
  }
  await expect(jumps.nth(1)).toContainText(direct.wells[1].material.name);
  await jumps.nth(1).click();
  await expect(cards.nth(1)).toBeFocused();
  await expect(cards.nth(1)).toBeInViewport();
  await dialog.locator('.rg-expand').click();
  await expect(dialog.locator('.rg-expand')).toHaveAttribute('aria-pressed', 'true');
  await expect(cards).toHaveCount(direct.wells.length);
  for (const n of [dialog, results, cards.first(), results.locator('.rg-hte-controls')])
    assert.ok(await n.evaluate(node => node.scrollWidth <= node.clientWidth + 2));
  await back();
  await expect(query).toHaveValue('XPhos Pd(crotyl)Cl');
  await page.locator('#reagent-close').click();
  await expect(page.locator('#shell')).not.toHaveClass(/tool-wide/);
  if (config.agent) await expect(page.locator('#question')).toHaveValue('Keep this question.');

  await page.locator('#reagents').click();
  const free = await build();
  assert.equal(free.objective, 'balanced');
  assert.equal(free.role, 'ligand');
  assert.equal(free.budget, 8);
  assert.equal(free.precursor, '');
  assert.equal(free.context, null);
  await expect(comparison).toHaveCount(0);
  await expect(context).toBeHidden();
  assert.equal(free.wells[0].material.name, 'XPhos');
  assert.ok(free.wells.every(w => !w.ligand && w.strategy !== 'matched'));
  await shot('free');
  const excluded = free.wells[1].material;
  const edited = await build(() => cards.nth(1).getByRole('button', { name: 'Exclude' }).click());
  assert.ok(!ids(edited).includes(excluded.substance_id));
  const diverse = await select('objective', 'exploration');
  assert.deepEqual(diverse.exclude, [excluded.substance_id]);
  assert.ok(!ids(diverse).includes(excluded.substance_id));
  assert.ok(diverse.wells.slice(1).every(w => w.strategy === 'diverse'));
  await expect(cards.nth(1)).toContainText('Diverse');
  await downloadPanel(diverse);
  const nearby = await select('objective', 'performance');
  assert.deepEqual(nearby.exclude, [excluded.substance_id]);
  assert.ok(!ids(nearby).includes(excluded.substance_id));
  assert.ok(nearby.wells.slice(1).every(w => w.strategy === 'nearest'));
  await expect(cards.nth(1)).toContainText('Nearest structure');
  await expect(control('minimum_experiments')).toBeHidden();
  await select('objective', 'balanced');
  const restored = await build(() => action('Restore ' + excluded.name).click());
  assert.deepEqual(ids(restored), ids(free));
  const bound = await select('precursor', 'Pd(crotyl)Cl');
  assert.ok(bound.wells.length > 1);
  assert.ok(bound.wells.every(w => w.ligand && w.material.substance_id !== w.ligand.substance_id));
  assert.equal(bound.wells[0].material.name, 'XPhos Pd(crotyl)Cl');
  await expect(cards.first()).toContainText('Bound ligand');
  if (bound.wells[0].svg_kind === 'ligand') await expect(cards.first()).toContainText('Ligand only');
  if (bound.source_sha256) {
    const matched = cards.filter({ hasText: 'Matched Roche measurements' }).first();
    await matched.locator('summary').click();
    await expect(matched).toContainText('ELN');
    await expect(matched).toContainText('Matched precursor forms · Pd(crotyl)Cl');
    await matched.locator('summary').click();
  }
  await cards.first().locator('summary').click();
  await expect(cards.first()).toContainText('Pd-170');
  await expect(cards.first()).not.toContainText('D5038');
  await shot('complex');
  const csv = await downloadPanel(bound);
  assert.match(csv, /Fixed precursor,Bound ligand \(information only\)/);
  assert.ok(csv.includes('Pd-170') && !csv.includes('D5038'));
  await page.setViewportSize({ width: 320, height: 800 });
  for (const n of [dialog, results, cards.first(), results.locator('.rg-hte-controls')])
    assert.ok(await n.evaluate(node => node.scrollWidth <= node.clientWidth + 2));
  await page.setViewportSize({ width: 1366, height: 900 });
  const menu = await openContext();
  if (menu.available) {
    assert.ok(menu.choices.length && menu.choices.every(c => !c.systems.length));
    const scoped = await select('reaction', '0');
    assert.equal(scoped.context.reaction, menu.choices[0].reaction);
    assert.deepEqual(scoped.context.partners, menu.choices[0].partners);
    assert.equal(scoped.context.wells, menu.choices[0].wells);
    await expect(control('system')).toBeHidden();
    const absent = '[CH3:1][CH2:2][Br:3].[NH2:4][CH3:5]>>[CH3:1][CH2:2][NH:4][CH3:5]';
    await control('reaction_smiles').fill(absent);
    const fallback = await build(() => control('reaction_smiles').press('Enter'));
    assert.equal(fallback.context.wells, 0);
    assert.equal(fallback.context.reaction, '');
    assert.ok(fallback.wells.every(w => !w.behavior?.candidate_wells));
    await expect(context).toContainText('No matching Roche');
    await page.route('**/api/reagents/hte', async route => {
      const response = await route.fetch();
      const data = await response.json();
      await route.fulfill({ response, json: { ...data, catalog_revision: 'other-revision' } });
    }, { times: 1 });
    await compare();
    await expect(comparison).toContainText('data or settings changed');
    await expect(comparison.locator('table')).toHaveCount(0);
    assert.equal((await select('precursor', '')).context, null);
    await expect(comparison).toHaveCount(0);
    await expect(context).toContainText('Reaction context cleared');
    await expect(context.locator('summary')).toBeHidden();
    await select('precursor', bound.precursor);
  } else await expect(context).toContainText(menu.reason);
  await cards.first().locator('.rg-identity > button').click();
  await expect(results.locator('.rg-main h2')).toHaveText('XPhos Pd(crotyl)Cl');
  const locked = await build();
  assert.equal(locked.precursor, bound.precursor);
  assert.deepEqual(ids(locked), ids(bound));
  await expect(control('precursor')).toBeHidden();
  await expect(results).toContainText('Fixed precursor · Pd(crotyl)Cl');
  const linked = await select('sourcing', 'linked');
  assert.ok(linked.wells.slice(1).every(w => w.material.products.length));
  assert.ok(linked.unfilled > 0);
  await shot('locked');
  await back();
  await back();
  await expect(control('precursor')).toHaveValue('Pd(crotyl)Cl');
  await back();
  await action('BINAP').click();
  await expect(results.locator('.rg-main')).toContainText('ambiguous');
  await expect(action('Design HTE panel')).toHaveCount(0);
  for (const [label, warning] of [['MeO-BIPHEP', 'no phosphorus'], ['109-05-7', 'no nitrogen']]) {
    await control('query').fill(label);
    await control('query').press('Enter');
    await expect(results).toContainText(warning);
    await expect(action('Design HTE panel')).toHaveCount(0);
    await expect(action('Find alternatives')).toHaveCount(0);
  }
  await action('K2CO3').click();
  await action('Find alternatives').click();
  await control('linked_only').check();
  await expect(results.locator('.rg-neighbor').first()).toBeVisible();
  const bases = await build();
  assert.equal(bases.role, 'base');
  assert.equal(bases.sourcing, 'linked');
  assert.ok(bases.wells.length > 1);
  await expect(control('precursor')).toBeHidden();
  if (bases.source_sha256) {
    const available = await openContext();
    const pair = available.choices.findIndex(c => c.systems.length && c.reference_wells);
    assert.ok(pair >= 0);
    await select('reaction', String(pair));
    const fixed = await select('system', '0');
    assert.equal(fixed.context.catalyst, available.choices[pair].systems[0].catalyst);
    assert.equal(fixed.context.wells, available.choices[pair].systems[0].wells);
    assert.deepEqual((await select('objective', 'performance')).context, fixed.context);
    assert.deepEqual((await select('sourcing', 'all')).context, fixed.context);
    assert.deepEqual((await build(() => control('budget').fill('4'))).context, fixed.context);
    assert.equal((await build(() => action('Clear context').click())).context, null);
  }
  const supported = await select('sourcing', 'supported');
  assert.ok(supported.wells.slice(1).every(w => w.material.products.length || w.material.corroborated.length));
  await control('budget').fill('97');
  await expect(results).toContainText('whole number');
  await expect(action('Download CSV')).toHaveCount(0);
  assert.equal((await build(() => control('budget').fill('1'))).wells.length, 1);
  await back();
  await back();
  await control('query').fill('TMEDA');
  await control('query').press('Enter');
  await expect(results.locator('.rg-main h2')).toHaveText('TMEDA');
  await action('Design HTE panel').click();
  await expect(results).toContainText('Choose which role');
  await expect(action('Download CSV')).toHaveCount(0);
  assert.equal((await select('role', 'base')).role, 'base');
  if (bases.source_sha256) {
    await openContext();
    await select('reaction', '0');
    assert.equal((await select('role', 'ligand')).context, null);
    await expect(context).toContainText('Reaction context cleared');
  }
  await back();
  await control('query').fill('THF');
  await control('query').press('Enter');
  await expect(results.locator('.rg-main h2')).toHaveText('Tetrahydrofuran');
  const solvents = await build();
  assert.equal(solvents.role, 'solvent');
  await select('minimum_experiments', '5');
  const exploration = await select('objective', 'exploration');
  assert.ok(exploration.wells.slice(1).every(w => w.strategy === 'diverse'));
  await expect(control('minimum_experiments')).toBeHidden();
  const frequent = await select('objective', 'frequency');
  assert.ok(frequent.wells.slice(1).every(w => ['frequent', 'nearest'].includes(w.strategy)));
  await expect(control('minimum_experiments')).toBeHidden();
  const performance = await select('objective', 'performance');
  assert.equal(performance.minimum_experiments, 5);
  await expect(results.getByLabel('Min. experiments for LC gains')).toHaveValue('5');
  await expect(results.locator('.rg-method')).toContainText('Historical LC area');
  await expect(results.locator('.rg-method')).toContainText('fallback');
  const choices = performance.wells.slice(1);
  assert.ok(choices.every(w => ['higher_area', 'frequent', 'nearest'].includes(w.strategy)));
  for (const w of choices.filter(w => w.strategy === 'higher_area')) {
    assert.ok(w.behavior.experiments >= 5 && w.behavior.plate_median_delta > 0);
    await expect(cards.nth(w.number - 1)).toContainText('Higher LC area');
  }
  await downloadPanel(performance);
  await shot('performance');
  const graph = 'Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1';
  let selected, scoped;
  if (performance.source_sha256) {
    await openContext();
    await control('reaction_smiles').fill('invalid graph');
    await expect(action('Download CSV')).toHaveCount(0);
    const failed = contexts();
    await action('Apply SMILES').click();
    assert.ok((await failed).status() >= 400);
    await expect(context.locator('.rg-warning')).toBeVisible();
    await control('reaction_smiles').fill(graph);
    const pending = contexts();
    const graphOnly = await build(() => action('Apply SMILES').click());
    const filtered = await (await pending).json();
    assert.equal(graphOnly.context.reaction_smiles, graph);
    assert.equal(graphOnly.context.reaction, '');
    assert.equal(graphOnly.context.wells, filtered.choices.reduce((n, c) => n + c.wells, 0));
    const i = filtered.choices.findIndex(c => c.partners.includes('ArBr') && c.systems.length);
    assert.ok(i >= 0);
    await select('reaction', String(i));
    const focused = await select('system', '0');
    selected = focused.context;
    assert.equal(selected.reaction_smiles, graph);
    assert.equal(selected.catalyst, filtered.choices[i].systems[0].catalyst);
    const scopedCsv = await downloadPanel(focused);
    for (const value of ['Reaction SMILES', 'Source reaction', 'Partner A', 'Partner B', 'Context catalyst',
      'Context ligand', graph, selected.reaction, selected.catalyst]) assert.ok(scopedCsv.includes(value));
    await shot('context');
    const diagnostics = results.getByText('Reaction graph diagnostics', { exact: true });
    if (selected.handles.warnings.length) {
      await expect(results).toContainText('Review the atom correspondence');
      const code = results.getByText(selected.handles.warnings[0], { exact: true });
      await expect(code).toBeHidden();
      await diagnostics.click();
      await expect(code).toBeVisible();
      await shot('diagnostics');
      await diagnostics.click();
    }
    const before = requests.length;
    scoped = await build(() => cards.nth(1).getByRole('button', { name: 'Exclude' }).click());
    await expect(comparison.locator('summary')).toHaveText('Compare with all Roche data');
    await expect(comparison.locator('table')).toHaveCount(0);
    assert.equal(requests.length, before + 1);
    const request = { ...requests.at(-1) };
    for (const key of ['reaction_smiles', 'reaction', 'partners', 'catalyst', 'ligand']) delete request[key];
    const response = page.waitForResponse('**/api/reagents/hte');
    await compare();
    const pooled = await (await response).json();
    assert.equal(pooled.context, null);
    assert.deepEqual(requests.at(-1), request);
    const rows = comparison.locator('tbody tr');
    await expect(rows).toHaveCount(Math.max(scoped.wells.length, pooled.wells.length));
    for (const [column, data] of [scoped, pooled].entries()) {
      for (const well of data.wells) {
        const cell = rows.nth(well.number - 1).locator('td').nth(column);
        await expect(cell).toContainText(well.material.name);
        if (well.behavior) await expect(cell).toContainText(well.behavior.experiments + ' ELN');
      }
    }
    await expect(cards).toHaveCount(scoped.wells.length);
    await comparison.scrollIntoViewIfNeeded();
    await shot('comparison');
    await downloadPanel(scoped);
  }
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 800 });
    await results.evaluate(n => { n.scrollTop = 0; });
    await shot('mobile-' + width);
    if (scoped) {
      await comparison.scrollIntoViewIfNeeded();
      await shot('comparison-mobile-' + width);
    }
    for (const n of [dialog, results, cards.first(), results.locator('.rg-hte-controls')])
      assert.ok(await n.evaluate(node => node.scrollWidth <= node.clientWidth + 2));
  }
  if (config.agent) {
    await action('Add to chat draft').click();
    await expect(page.locator('#question')).toHaveValue(/^Keep this question\.\n\nReview the proposed solvent HTE panel for Tetrahydrofuran/);
    await expect(page.locator('#question')).toHaveValue(/Use the performance objective\..*Require 5 or more experiments/);
    if (selected) {
      const draft = await page.locator('#question').inputValue();
      assert.ok(draft.includes(ids(scoped).join(', ')));
      for (const value of [graph, selected.reaction, ...selected.partners, selected.catalyst, selected.ligand])
        assert.ok(draft.includes(value));
    }
  } else await expect(action('Add to chat draft')).toHaveCount(0);
  assert.deepEqual(errors, []);
  console.log('Passed HTE objectives, context, identity, precursor, sourcing, budget, exclusions, CSV and mobile checks.',
    draftFixture ? 'Draft editing tested with a fixture.' : 'Agent enabled = ' + config.agent);
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
