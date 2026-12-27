// Exercise product review, source lookup, and export. Intercept every model turn.
const { chromium, expect: check } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const expect = check.configure({ timeout: 75000 });
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const path = require('node:path');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1340, height: 900 } });
  page.setDefaultTimeout(75000);
  const errors = [], sent = [];
  const at = (sel) => page.locator(sel);
  const target = 'C[C@@H]1CC(=O)c2ncnc(N3CCN(C(=O)OC(C)(C)C)CC3)c21';
  const reaction = target.replace('CC(=O)', 'CC(O)') + '>>' + target;
  let config, ref;
  page.on('pageerror', (err) => errors.push(err.message));
  await page.route('**/api/workspace', async (route) => {
    const response = await route.fetch();
    config = await response.json();
    if (!config.agent) {
      config.agent = true;
      config.models = [{ id: 'offline', label: 'Offline', reasoning_efforts: [] }];
    }
    await route.fulfill({ response, json: config });
  });
  await page.route('**/api/turn**', async (route) => {
    if (route.request().method() === 'POST') {
      sent.push(route.request().postDataJSON());
      await route.fulfill({ status: 202, json: { job: String(sent.length) } });
      return;
    }
    const answer = sent.length === 1 ? [
      '## Partial route', '```route', reaction + ' | oxidation', '```',
      ref ? 'Source patents:' + ref : 'Evidence missing.',
    ].join('\n') : 'Review complete.';
    await route.fulfill({ json: { status: 'complete', answer, sources: {} } });
  });
  const shots = process.env.PILOT_TEST_SHOTS;
  async function capture(name) {
    if (shots) await page.screenshot({ path: path.join(shots, name + '.png') });
    assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
  }
  await page.goto('http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017) + '/#retro');
  await expect(at('#body textarea')).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(at('#question')).toHaveValue(/retrosynth/i);
  const prompt = await at('#question').inputValue();
  await expect(at('[data-mode]')).toHaveCount(0);
  await at('#attach').click();
  if (config.products.length) {
    await at('#body select').selectOption('W04');
    await expect(at('#body textarea')).toHaveValue(target.replace('[C@@H]', 'C'));
    await expect(at('#body img')).toBeVisible();
  }
  await at('#body textarea').fill('CCO>>CC=O');
  await page.getByText('Preview', { exact: true }).click();
  await expect(at('#body img')).toHaveAttribute('alt', 'CCO>>CC=O');
  await at('#body textarea').fill('C1');
  await page.getByText('Use structure', { exact: true }).click();
  await expect(at('#body .error')).not.toBeEmpty();
  await at('#body textarea').fill(target);
  if (config.products.length) await expect(at('#body select')).toHaveValue('');
  await page.getByText('Preview', { exact: true }).click();
  await expect(at('#body img')).toBeVisible();
  await page.getByText('Use structure', { exact: true }).click();
  await expect(at('#molecule img')).toHaveAttribute('alt', target);
  await expect(at('#question')).toHaveValue(prompt);
  await expect(at('#target-records')).toContainText('Exact product');
  const both = !!(config.libraries.expanded && config.libraries.patents);
  assert.equal(await at('#both').isChecked(), both);
  await expect(at('#live')).not.toBeChecked();
  if (both) {
    const patent = at('#target-records span').filter({ hasText: 'Patent routes' });
    if (await patent.count() && !/· 0$/.test(await patent.innerText())) {
      ref = await patent.locator('xpath=following-sibling::button[1]').innerText();
    }
  }
  const manual = at('#manual-routes');
  await manual.locator('summary').first().click();
  await manual.locator('textarea').fill('## Local\n' + reaction + ' | proposed\n## Broken\nCOСCl>>C');
  await manual.getByText('Draw and check').click();
  await expect(manual.locator('.route-head').first()).toContainText('Exact target');
  await expect(manual.locator('.route-head').last()).toContainText('Invalid step');
  assert.equal(sent.length, 0);
  await manual.locator('summary').first().click();
  await at('#live').check();
  await expect(at('#live-note')).toBeVisible();
  await at('#question').fill('Propose a partial route.');
  await at('#send').click();
  const panel = at('#agent-view .route-panel');
  await expect(panel).toContainText('Exact target');
  await expect(panel).toContainText('oxidation');
  await expect(at('#live')).not.toBeChecked();
  assert.equal(sent[0].live_literature, true);
  // The prompt is editable. Changing it must not leave a hidden task prefix.
  assert.equal(sent[0].question, 'Propose a partial route.');
  assert.equal(sent[0].product, target);
  assert.equal(sent[0].smiles, '');
  if (both) assert.equal(sent[0].libraries.patents, config.libraries.patents.sha256);
  if (ref) {
    await at('#agent-view').getByText('patents:' + ref, { exact: true }).click();
    await expect(at('#body .source-meta')).toContainText(ref);
    await page.keyboard.press('Escape');
  }
  await panel.scrollIntoViewIfNeeded();
  await capture('retro-desktop');
  await panel.locator('.route-image').click();
  await expect(at('#body img')).toBeVisible();
  await page.keyboard.press('Escape');
  await page.setViewportSize({ width: 390, height: 844 });
  await panel.scrollIntoViewIfNeeded();
  await capture('retro-mobile');
  if (both) {
    await at('#settings').click();
    await at('#both').uncheck();
    await page.keyboard.press('Escape');
  }
  await at('#question').fill('Check again.');
  await at('#send').click();
  await expect(at('#agent-view')).toContainText('Review complete.', { timeout: 15000 });
  assert.equal(sent[1].live_literature, false);
  assert.equal(sent[1].question, 'Check again.');
  assert.equal(sent[1].history[0].text, sent[0].question);
  assert.deepEqual(sent[1].libraries, {});
  const download = page.waitForEvent('download');
  await at('#export').click();
  const exported = JSON.parse(await fs.readFile(await (await download).path(), 'utf8'));
  assert.equal(exported.product, target);
  assert.deepEqual(exported.route_checks.map(r => r.job), ['pasted', 'pasted', '1']);
  assert.equal(exported.route_checks[1].report.status, 'invalid');
  await page.reload();
  await expect(panel).toContainText('Exact target');
  await manual.locator('summary').first().click();
  await expect(manual.locator('.route-panel')).toHaveCount(2);
  assert.deepEqual(errors, []);
  console.log('Product, pasted routes, agent, export and reload passed', { both, ref });
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
