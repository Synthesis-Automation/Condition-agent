// Run with the local pilot on 8017. Model calls are always intercepted.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 840 }, acceptDownloads: true });
  page.setDefaultTimeout(75000);
  const errors = [];
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const at = (sel) => page.locator(sel);
  const click = (sel) => at(sel).click();
  // Cold searches and site coverage scan the real local snapshot (up to 257k rows).
  const scanTimeout = 180000;
  const total = (n) => expect(at('#total')).toHaveText(String(n), { timeout: scanTimeout });
  const openTool = async (name) => {
    const view = at('#' + name + '-view');
    if (!(await view.isVisible())) {
      if (name === 'search' && await at('#toggle').getAttribute('aria-expanded') === 'false') {
        await click('#toggle');
      }
      await click('[data-view=' + name + ']');
    }
    await expect(at('#evidence-panel')).toBeVisible();
    await expect(view).toBeVisible();
  };
  const screenshot = async (name) => {
    if (process.env.PILOT_TEST_SHOTS) {
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/' + name + '.png' });
    }
  };
  page.on('pageerror', (err) => errors.push(err.message));
  page.on('console', (m) => {
    if (m.type() === 'error' && !m.text().includes('422')) errors.push(m.text());
  });
  const calls = [];
  let stop = false;
  await page.route('**/api/turn**', async (route) => {
    const r = route.request();
    if (r.method() === 'POST') {
      calls.push(r.postDataJSON());
      await route.fulfill({ status: 202, json: { job: 'offline-' + calls.length } });
    } else {
      stop ||= r.method() === 'DELETE';
      const response = stop
        ? { status: 'cancelled', progress: 'Stopped' }
        : calls.length === 1
          ? {
              status: 'complete',
              answer: '**Example** ' + calls[0].pins[0] + ' <script>bad()</script> r7.0000000000',
            }
          : { status: 'running', progress: 'Working' };
      await route.fulfill({ json: response });
    }
  });
  await page.goto(base);
  await expect(at('#welcome')).toBeVisible();
  await click('#all');
  await at('.example').filter({ hasText: 'C35' }).click();
  const conf = await page.evaluate(async () => (await fetch('/api/workspace')).json());
  assert.equal(conf.examples.length, 12);
  const c35 = {
    50000: { specific: 6, broad: 10, singleSpecific: 3, singleBroad: 7 },
    100000: { specific: 17, broad: 26, singleSpecific: 12, singleBroad: 20 },
    257499: { specific: 41, broad: 63, singleSpecific: 31, singleBroad: 49 },
  }[conf.dataset.rows];
  assert.ok(c35, 'No C35 reference counts for ' + conf.dataset.rows + ' observations');
  await total(c35.specific);
  await expect(at('#evidence-panel #search-view')).toBeVisible();
  await expect(at('#molecule img')).toBeVisible();
  await expect(at('#results .record')).toHaveCount(Math.min(8, c35.specific));
  await page.waitForFunction(() => Array.from(document.images).every((n) => n.complete && n.naturalWidth));
  await screenshot('home');
  await click('#query');
  await expect(at('#body pre')).toContainText('hits.at_site(');
  await expect(at('#body pre')).toContainText('hits[0:8]');
  await expect(at('#body pre')).toContainText('print(row.conditions)');
  await expect(at('#body pre')).toContainText('row.conditions.context');
  await page.getByRole('button', { name: 'Check site coverage' }).click();
  await expect(at('#body')).toContainText(c35.specific + ' matched', { timeout: scanTimeout });
  await expect(at('#body')).toContainText('bond filters already exclude unresolved graphs');
  await screenshot('coverage');
  await click('#close');
  const ref = await at('#results .reference').first().textContent();
  const recorded = await at('#results .row img').first().getAttribute('alt');
  await page.goto(base + '/#record=' + ref);
  await expect(at('#modal .reference')).toHaveText(ref);
  await click('#close');
  await at('#results .row').first().click();
  await expect(at('#modal .reference')).toHaveText(ref);
  await expect(at('#body')).toContainText('Matched bond');
  await expect(at('#body img').first()).toBeVisible();
  await screenshot('site');
  await click('#modal [data-ref]');
  await click('#close');
  await expect(at('#pin-count')).toHaveText('1');
  if (c35.specific > 8) {
    await click('[aria-label="Next page"]');
    await expect(at('#pages')).toContainText('9–16');
  }
  await click('#broad');
  await total(c35.broad);
  await click('#single');
  await total(c35.singleBroad);
  await click('#specific');
  await total(c35.singleSpecific);
  await click('#single');
  await total(c35.specific);
  await click('#filter');
  await expect(at('textarea[name=site]')).toHaveValue(conf.examples[0].site);
  await screenshot('filters');
  await click('#clear-filters');
  await click('#more-filters summary');
  await at('input[name=ingredient]').fill('No_record_x1t8');
  await click('#filters [type=submit]');
  await total(0);
  await expect(at('#results')).toContainText('No matches');
  await click('#filter');
  await click('#defaults');
  await click('#filters [type=submit]');
  await total(c35.specific);
  await click('#filter');
  await at('input[aria-label="Observation reference"]').fill(ref);
  await at('input[aria-label="Observation reference"]').press('Enter');
  await expect(at('#modal .reference')).toHaveText(ref);
  await click('#close');
  await openTool('pins');
  await at('.note textarea').fill('Different nitrogen environment?');
  await page.reload();
  await expect(at('.note textarea')).toHaveValue('Different nitrogen environment?', { timeout: 30000 });
  const download = page.waitForEvent('download');
  await click('#export');
  const file = await download;
  const data = JSON.parse(await fs.readFile(await file.path(), 'utf8'));
  assert.equal(data.shortlist[0].ref, ref);
  assert.ok(data.shortlist[0].id && data.shortlist[0].reference);
  assert.equal(data.shortlist[0].note, 'Different nitrogen environment?');
  assert.equal(data.dataset.sha256, conf.dataset.sha256);
  await click('#panel-close');
  await expect(at('#evidence-panel')).toBeHidden();
  if (conf.agent) {
    await at('.suggestion').first().click();
    await click('#send');
    const citation = at('.message.assistant button').first();
    await expect(citation).toHaveText(ref, { timeout: 10000 });
    assert.deepEqual(calls[0].pins, [ref]);
    assert.equal(calls[0].smiles, conf.examples[0].smiles);
    assert.equal(calls[0].search.site, conf.examples[0].site);
    await expect(at('.message script')).toHaveCount(0);
    await expect(at('.citations summary')).toContainText('1 cited record');
    await expect(at('.message .caution:not(.stage)')).toContainText('unverified');
    await citation.click();
    await expect(at('#modal .reference')).toHaveText(ref);
    await click('#close');
    await at('#question').fill('Compare the next record');
    await click('#send');
    await expect(at('#progress')).toContainText('Working');
    await click('#stop');
    await expect(at('.message.error')).toHaveText('Stopped');
    assert.equal(calls[1].history.length, 2);
  } else {
    await expect(at('#composer')).toBeVisible();
    await expect(at('#web-option')).toBeHidden();
    await expect(at('#manual')).toBeVisible();
    await expect(at('[data-prompt]').first()).toBeHidden();
    assert.deepEqual(calls, []);
  }
  await click('#manage');
  await at('#body button').filter({ hasText: 'Start a fresh run' }).click();
  await expect(at('#crumb')).toContainText('Run 2');
  await expect(at('#pin-count')).toHaveText('0');
  await expect(at('.message')).toHaveCount(0);
  await openTool('search');
  await total(c35.specific);
  await click('#manage');
  await click('#body .danger');
  await click('#body .danger');
  await expect(at('#pin-count')).toHaveText('1');
  await click('#new');
  await click('#all');
  await expect(at('#modal .example')).toHaveCount(12);
  await at('.example').filter({ hasText: 'C38' }).click();
  await total(1);
  await expect(at('#heading')).toContainText('2-Pyrrolidone');
  await expect(at('#pin-count')).toHaveText('0');
  await click('#new');
  await click('#attach');
  await at('#body textarea').fill('not smiles');
  await at('#body form .primary').click();
  await expect(at('#body .error')).not.toBeEmpty();
  await at('#body textarea').fill('CCBr.N>>CCN');
  await at('#body form .primary').click();
  await expect(at('#molecule img')).toHaveAttribute('alt', 'CCBr.N>>CCN');
  await openTool('search');
  await click('#filter');
  await expect(at('input[name=formed_bond]')).toHaveValue('C-N');
  await click('#close');
  await click('#edit');
  await at('#body textarea').fill(recorded);
  await at('#body form .primary').click();
  const direct = at('#target-records button').first();
  await expect(direct).toBeVisible({ timeout: 30000 });
  const firstRef = await direct.textContent();
  await direct.click();
  await expect(at('#modal .reference')).toHaveText(firstRef);
  await click('#close');
  await click('#theme');
  await at('#recent button').filter({ hasText: 'C35' }).first().click();
  await openTool('pins');
  await expect(at('.note textarea')).toHaveValue('Different nitrogen environment?', { timeout: 30000 });
  await screenshot('shortlist-dark');
  await click('#theme');
  await openTool('search');
  await total(c35.specific);
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 820 });
    await screenshot('narrow-' + width);
    await click('#panel-close');
    await expect(at('#evidence-panel')).toBeHidden();
    await click('#toggle');
    await expect(at('#sidebar')).toBeVisible();
    await click('#veil');
    await openTool('search');
    await total(c35.specific);
    await at('#results .row').first().click();
    await expect(at('#modal .reference')).toHaveText(ref);
    await screenshot('source-' + width);
    for (const target of ['#body', '#feed', 'main', '#evidence-panel', '#search-view']) {
      const excess = await at(target).evaluate((el) => el.scrollWidth - el.clientWidth);
      assert.ok(excess <= 2, target + ' overflows by ' + excess + ' at ' + width);
    }
    await click('#close');
  }
  assert.deepEqual(errors, []);
  console.log(
    'Passed search, source, filters, notes, reload, export, custom target and narrow layouts.',
    calls.length,
    'simulated agent turns.',
  );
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
