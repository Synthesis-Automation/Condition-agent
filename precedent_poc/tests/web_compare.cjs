// Use a clean browser context and real local records. No model requests.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 900 } });
  page.setDefaultTimeout(75000);
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const at = (sel) => page.locator(sel);
  const errors = [];
  page.on('pageerror', (err) => errors.push(err.message));
  await page.route('**/api/turn**', (route) => {
    errors.push('Unexpected model request');
    return route.abort();
  });
  const shot = async (name) => {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/' + name + '.png' });
  };
  const ready = async (action) => {
    const response = page.waitForResponse((r) => r.url() === base + '/api/search');
    await action();
    const data = await (await response).json();
    await expect(at('#results .reference').first()).toHaveText(data.rows[0].ref);
    return data;
  };
  await page.goto(base);
  await at('#all').click();
  const firstPage = await ready(() => at('.example').filter({ hasText: 'C35' }).click());
  await expect(at('#evidence-panel #search-view')).toBeVisible();
  await expect(at('#scheme')).toBeVisible();
  const first = firstPage.rows[0];
  const row = (ref) => at('#results .record').filter({ hasText: ref });
  const select = (ref) => row(ref).locator('.choose-source');
  await expect(row(first.ref).locator('.source')).toHaveText(first.citation);
  await expect(row(first.ref).locator('.row')).toHaveAccessibleDescription(/stage/i);
  await expect(select(first.ref)).toHaveAccessibleName('Compare ' + first.ref);
  await row(first.ref).locator('.show-ids').click();
  await expect(row(first.ref).locator('dd')).toHaveText(first.ids.map((ids) => ids.join(' / ') || 'No identifier recorded'));
  await expect(row(first.ref).locator('.labels')).toContainText(first.labels[0]);
  await select(first.ref).click();
  await expect(at('#compare-open')).toBeDisabled();
  await expect(at('#compare-refs')).toContainText(first.ref);
  await expect(at('#pin-count')).toHaveText('0');
  const widthBefore = (await at('#evidence-panel').boundingBox()).width;
  await at('#panel-expand').click();
  await expect(at('#panel-expand')).toHaveAttribute('aria-pressed', 'true');
  await expect.poll(async () => (await at('#evidence-panel').boundingBox()).width).toBeGreaterThan(widthBefore);
  await expect(select(first.ref)).toHaveAttribute('aria-pressed', 'true');
  await at('#panel-expand').click();
  await expect(at('#panel-expand')).toHaveAttribute('aria-pressed', 'false');
  await expect.poll(async () => (await at('#evidence-panel').boundingBox()).width).toBe(widthBefore);
  await shot('selected-source');

  // Change pages and switch site queries before comparing. Both highlights must survive.
  if (firstPage.total > firstPage.rows.length)
    await ready(() => page.getByRole('button', { name: 'Next page' }).click());
  const more = await ready(() => at('#broad').click());
  const [second, third] = more.rows.filter((r) => r.ref !== first.ref);
  await select(second.ref).click();
  await expect(select(third.ref)).toBeDisabled();
  await expect(at('#compare-open')).toBeEnabled();
  const queries = [];
  page.on('request', (req) => {
    if (req.url() === base + '/api/evidence') queries.push(req.postDataJSON());
  });
  await at('#compare-open').click();
  const panels = at('.source-panel');
  await expect(panels).toHaveCount(2, { timeout: 30000 });
  assert.equal(queries.length, 2);
  assert.ok(queries.every((q) => q.site));
  assert.equal(new Set(queries.map((q) => q.site)).size, 2);
  await expect(at('.source-panel .reference')).toHaveText([first.ref, second.ref]);
  await expect(at('.source-panel .source-plate img')).toHaveCount(2);
  await expect(panels.first()).toContainText(first.citation);
  await expect(panels.last()).toContainText(second.citation);
  await expect(panels.first()).toContainText('Highlighted');
  await panels.first().locator('.source-names button').first().click();
  await expect(at('#reagent-page')).toContainText(first.ref, { timeout: 30000 });
  await page.keyboard.press('Escape');
  await expect(at('#reagent-dialog')).toBeHidden();
  await expect(at('#modal-title')).toHaveText('Compare sources');
  await expect(at('.source-panel .reference')).toHaveText([first.ref, second.ref]);
  await expect(panels.last()).toContainText('Highlighted');
  if (first.stages !== 1) await expect(panels.first()).toContainText('reported step');
  // Capture the link inside the test page without touching the system clipboard.
  await page.evaluate(() => {
    Object.defineProperty(navigator, 'clipboard', { value: { writeText: async (value) => { window.savedLink = value; } } });
  });
  await page.getByRole('button', { name: 'Copy comparison link' }).click();
  const link = await page.evaluate(() => window.savedLink);
  assert.equal(link, base + '/#compare=' + first.ref + ',' + second.ref);
  await page.waitForFunction(() => Array.from(document.querySelectorAll('.source-plate img')).every((n) => n.naturalWidth));
  await shot('source-comparison');
  await at('.compare-target summary').click();
  await expect(at('.compare-target img')).toBeVisible();
  await at('.compare-target summary').click();
  await panels.first().locator('.original-ids summary').click();
  await expect(panels.first().locator('dd').first()).toBeVisible();
  for (const selector of ['.source-ingredients', '.publication']) {
    const [left, right] = await page.locator(selector).evaluateAll((els) => els.map((el) => el.getBoundingClientRect().top));
    assert.ok(Math.abs(left - right) <= 1, selector + ' should align');
  }
  await panels.last().locator('.pin').click();
  await expect(at('#pin-count')).toHaveText('1');
  await panels.first().getByRole('button', { name: 'Open source' }).click();
  await expect(at('#modal .reference')).toHaveText(first.ref);
  await expect(at('#body')).toContainText('Matched bond');
  await page.getByRole('button', { name: 'Back to comparison' }).click();
  await expect(panels).toHaveCount(2);
  await at('#close').click();
  // A shared pair opens without picking up (or changing) the current comparison.
  await page.goto(base + '/#compare=' + second.ref + ',' + third.ref);
  await expect(at('.source-panel .reference')).toHaveText([second.ref, third.ref]);
  await expect(at('.compare-target')).toHaveCount(0);
  await expect(at('.source-panel .source-status')).toHaveText(['', '']);
  await panels.first().getByRole('button', { name: 'Open source' }).click();
  await page.getByRole('button', { name: 'Back to comparison' }).click();
  await expect(at('.source-panel .reference')).toHaveText([second.ref, third.ref]);
  await at('#close').click();
  await expect(at('#compare-refs button')).toHaveText([first.ref, second.ref]);
  await at('[data-view=pins]').click();
  await expect(at('#evidence-panel #pins-view')).toBeVisible();
  await expect(at('#shortlist .choose-source')).toHaveAttribute('aria-pressed', 'true');
  await at('#new').click();
  await expect(at('#evidence-panel')).toBeHidden();
  await expect(at('#compare-bar')).toBeHidden();
  await at('#recent button').filter({ hasText: 'C35' }).click();
  await expect(at('#evidence-panel #pins-view')).toBeVisible();
  await expect(at('#compare-open')).toBeEnabled();
  await at('#theme').click();
  for (const width of [1366, 390, 320]) {
    await page.setViewportSize({ width, height: 850 });
    await at('#compare-open').click();
    await expect(panels).toHaveCount(2);
    const [a, b] = await panels.evaluateAll((els) => els.map((el) => el.getBoundingClientRect()));
    assert.ok(width > 750 ? b.left >= a.right : b.top >= a.bottom);
    for (const selector of ['#body', '#feed', 'main', '#compare-bar', '#evidence-panel', '#pins-view']) {
      const excess = await at(selector).evaluate((el) => el.scrollWidth - el.clientWidth);
      assert.ok(excess <= 2, selector + ' overflows by ' + excess + ' at ' + width);
    }
    await shot('compare-dark-' + width);
    await at('#close').click();
  }
  await at('#compare-refs button').first().click();
  await expect(at('#compare-open')).toBeDisabled();
  await at('#shortlist .choose-source').click();
  await expect(at('#compare-bar')).toBeHidden();
  await expect(at('#pin-count')).toHaveText('1');
  await at('#shortlist .row').click();
  await at('#body .choose-source').click();
  await expect(at('#compare-refs')).toContainText(second.ref);
  await page.reload();
  await expect(at('#shortlist .record')).toHaveCount(1, { timeout: 30000 });
  await expect(at('#compare-bar')).toBeHidden();
  // The full library uses single identifiers. Also exercise grouped IDs and missing components.
  const grouped = await page.evaluate(async () => {
    const { identifiers, ingredients, sourceNotes } = await import('/assets/ui.js');
    const record = {
      ids: [[], ['EtOH', '64-17-5'], ['7732-18-5']],
      labels: ['EtOH', 'Water'],
      annotations: { catalyst_amd: '<img src=x>' },
      notes: 'unverified <b>text</b>',
    };
    const labels = identifiers(record);
    const notes = sourceNotes(record);
    return [ingredients(record), ...Array.from(labels.querySelectorAll('dd'), (d) => d.textContent),
      notes.querySelectorAll('img, p b').length, notes.querySelector('.annotation').textContent];
  });
  assert.deepEqual(grouped, ['ID missing · EtOH · Water', 'No identifier recorded', 'EtOH / 64-17-5',
    '7732-18-5', 0, 'Catalyst<img src=x>']);
  await page.goto(link);
  await expect(at('.source-panel .reference')).toHaveText([first.ref, second.ref]);
  await at('#close').click();
  await page.goto(base + '/#compare=' + first.ref + ',r7.0000000000');
  await expect(at('#body')).toContainText('Could not compare these sources');
  await expect(at('#compare-bar')).toBeHidden();
  assert.deepEqual(errors, []);
  console.log('Passed comparison, original IDs, site context, shortlist, investigation isolation and layout checks.');
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome', headless: true });
  try {
    await run(browser);
  } finally {
    await browser.close();
  }
})().catch((err) => {
  console.error(err);
  process.exitCode = 1;
});
