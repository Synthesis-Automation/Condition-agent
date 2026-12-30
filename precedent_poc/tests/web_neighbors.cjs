// Real registry comparisons, optional Roche evidence, navigation and responsive layout.
// No model is contacted. Works with or without --no-agent.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 900 } });
  page.setDefaultTimeout(75000);
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const dialog = page.locator('#reagent-dialog');
  const results = page.locator('#reagent-page');
  const action = name => dialog.getByRole('button', { name, exact: true });
  const control = name => results.locator('[name=' + name + ']');
  const cards = results.locator('.rg-neighbor');
  const first = cards.first();
  const fits = async (...nodes) => {
    for (const node of nodes) assert.ok(await node.evaluate(n => n.scrollWidth <= n.clientWidth + 2));
  };
  const back = () => page.locator('#reagent-back').click();
  const shot = async name => {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/neighbors-' + name + '.png' });
  };
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  // Test editing a draft against a search-only server without enabling model execution.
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
  const compare = async (change = () => action('Find alternatives').click()) => {
    const pending = page.waitForResponse('**/api/reagents/neighbors');
    await change();
    const response = await pending;
    assert.equal(response.status(), 200);
    const data = await response.json();
    await expect(results.locator('.rg-neighbors h3')).toContainText(data.neighbors.length + ' shown');
    await expect(cards).toHaveCount(data.neighbors.length);
    if (data.neighbors.length) {
      await expect(first.locator('.rg-chip')).toHaveText(data.neighbors[0].name);
      await expect(first.locator('.rg-selected strong')).toHaveText(data.neighbors[0][data.sort].toFixed(3));
    }
    return data;
  };
  const sort = value => compare(() => control('sort').selectOption(value));
  const workspace = page.waitForResponse('**/api/workspace');
  await page.goto(base + '/#chat');
  const config = await (await workspace).json();
  await expect(page.locator('#boot')).toBeHidden({ timeout: 75000 });
  if (config.agent) await page.locator('#question').fill('Keep this question.');
  await page.locator('#reagents').click();
  const ligand = await compare();
  assert.equal(ligand.anchor.name, 'XPhos');
  assert.equal(ligand.role, 'ligand');
  await expect(first.locator('img')).toBeVisible();
  await expect(first.locator('.rg-scores strong')).toHaveCount(5);
  await shot('structure');
  await first.locator('.rg-neighbor-detail > summary').click();
  await expect(first.locator('.rg-descriptors')).toContainText('Molar mass');
  await expect(first).toContainText('donor environments');
  if (ligand.precedents_available) {
    await first.getByText('Reported uses in Precedent Lab', { exact: true }).click();
    const lookup = page.waitForResponse('**/api/reagents/precedents');
    await first.getByRole('button', { name: 'Find reported uses' }).click();
    const evidence = await (await lookup).json();
    assert.equal(evidence.substance_id, ligand.neighbors[0].substance_id);
    await expect(first).toContainText('Examples are in source order');
  }
  await first.locator('.rg-chip').click();
  await expect(results.locator('.rg-main h2')).toHaveText(ligand.neighbors[0].name);
  await back();
  await expect(first.locator('.rg-descriptors')).toBeVisible();
  assert.equal((await sort('donor_similarity')).sort, 'donor_similarity');
  const ligands = await compare(() => control('linked_only').check());
  assert.ok(ligands.linked_only && ligands.neighbors.every(n => n.products.length));
  if (!ligands.neighbors.length) await expect(results).toContainText('Clear the product filter');
  await compare(() => control('linked_only').uncheck());
  const contexts = await sort('context');
  const outcome = await sort('outcome');
  assert.equal(outcome.minimum_experiments, 3);
  assert.ok(outcome.neighbors.every(n => n.behavior.experiments >= 3));
  if (outcome.source_sha256) {
    assert.ok(contexts.neighbors.some(n => n.behavior.shared_contexts));
    await first.locator('.rg-neighbor-detail > summary').click();
    await expect(first).toContainText('ELN');
    await expect(first).toContainText('Matched precursor forms');
    await expect(first).toContainText('missing readout labels');
    await shot('outcomes');
  } else {
    await expect(results).toContainText('No candidates with this evidence');
  }
  await back();
  await action('BINAP').click();
  await expect(results.locator('.rg-main')).toContainText('ambiguous');
  await expect(action('Find alternatives')).toHaveCount(0);
  await action('K2CO3').click();
  assert.equal((await compare()).role, 'base');
  const bases = await sort('properties');
  assert.ok(bases.neighbors.length > 0);
  await expect(first.locator('.rg-scores strong')).toHaveCount(4);
  await first.locator('.rg-neighbor-detail > summary').click();
  await expect(first.locator('.rg-descriptors')).toContainText('Cations per formula');
  await shot('base');
  const linked = await compare(() => control('linked_only').check());
  assert.ok(linked.linked_only && linked.neighbors.length);
  assert.ok(linked.neighbors.every(n => n.products.length));
  await back();
  await control('query').fill('pyridine');
  await control('query').press('Enter');
  await expect(results.locator('h2')).toHaveText('Pyridine');
  await action('Find alternatives').click();
  await expect(control('sort')).toBeDisabled();
  await page.setViewportSize({ width: 320, height: 800 });
  await fits(dialog, results, results.locator('.rg-order'));
  assert.equal((await compare(() => control('role').selectOption('base'))).role, 'base');
  assert.equal((await compare(() => control('role').selectOption('solvent'))).role, 'solvent');
  await fits(dialog, results, first);
  await back();
  await control('query').fill('THF');
  await control('query').press('Enter');
  await expect(results.locator('h2')).toHaveText('Tetrahydrofuran');
  assert.equal((await compare()).role, 'solvent');
  await sort('outcome');
  await fits(dialog, results, results.locator('.rg-order'));
  const exploratory = await compare(() => control('minimum_experiments').selectOption('1'));
  if (exploratory.source_sha256) {
    const single = cards.filter({ hasText: '1 experiment only' }).first();
    await single.locator('.rg-neighbor-detail > summary').click();
    await expect(single.locator('.rg-warning').filter({ hasText: 'limited support' })).toBeVisible();
  }
  await sort('properties');
  await first.locator('.rg-neighbor-detail > summary').click();
  await expect(first.locator('.rg-descriptors')).toContainText('Calculated logP');
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 800 });
    await results.evaluate(n => { n.scrollTop = 0; });
    await shot('mobile-' + width);
    await fits(dialog, results, first);
    await first.locator('.rg-descriptors').scrollIntoViewIfNeeded();
    await shot('mobile-details-' + width);
  }
  if (config.agent) {
    await action('Add to chat draft').click();
    await expect(page.locator('#question')).toHaveValue(/^Keep this question\.\n\nCompare Tetrahydrofuran .* as a solvent/);
  } else await expect(action('Add to chat draft')).toHaveCount(0);
  assert.deepEqual(errors, []);
  console.log('Passed ligand, base and solvent comparison, evidence, filtering and mobile checks.',
    draftFixture ? 'Draft editing tested with a fixture.' : 'Agent enabled = ' + config.agent);
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
