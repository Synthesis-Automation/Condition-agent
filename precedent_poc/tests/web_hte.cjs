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
    assert.equal(data.objective, response.request().postDataJSON().objective);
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
  await page.locator('#reagents').click();
  const free = await build();
  assert.equal(free.objective, 'balanced');
  assert.equal(free.role, 'ligand');
  assert.equal(free.budget, 8);
  assert.equal(free.precursor, '');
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
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 800 });
    await results.evaluate(n => { n.scrollTop = 0; });
    await shot('mobile-' + width);
    for (const n of [dialog, results, cards.first(), results.locator('.rg-hte-controls')])
      assert.ok(await n.evaluate(node => node.scrollWidth <= node.clientWidth + 2));
  }
  if (config.agent) {
    await action('Add to chat draft').click();
    await expect(page.locator('#question')).toHaveValue(/^Keep this question\.\n\nReview the proposed solvent HTE panel for Tetrahydrofuran/);
    await expect(page.locator('#question')).toHaveValue(/Use the performance objective\..*Require 5 or more experiments/);
  } else await expect(action('Add to chat draft')).toHaveCount(0);
  assert.deepEqual(errors, []);
  console.log('Passed HTE objectives, identity, precursor, sourcing, budget, exclusions, CSV and mobile checks.',
    draftFixture ? 'Draft editing tested with a fixture.' : 'Agent enabled = ' + config.agent);
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
