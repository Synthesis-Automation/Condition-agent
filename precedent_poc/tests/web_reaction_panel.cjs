// Integration check against the complete local catalog and reaction index.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1280, height: 800 } });
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  page.setDefaultTimeout(90000);
  const root = page.locator('#reagent-page');
  const button = name => root.getByRole('button', { name, exact: true });
  const control = name => root.locator('[name=' + name + ']');
  async function response(path, change) {
    const pending = page.waitForResponse('**/api/reagents/' + path);
    await change();
    const result = await pending;
    assert.equal(result.status(), 200, (await result.text()).slice(0, 200));
    return result.json();
  }
  await page.goto('http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017) + '/#chat');
  await expect(page.locator('#boot')).toBeHidden({ timeout: 90000 });
  await page.locator('#reagents').click();
  await control('query').fill('HATU');
  await response('lookup', () => control('query').press('Enter'));
  await response('hte', () => button('Design HTE panel').click());
  await control('objective').selectOption('precedents');
  const reaction = control('precedent_reaction');
  await expect(button('Download CSV')).toHaveCount(0);
  await reaction.fill('CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1');
  const result = await response('reaction-panel', () => button('Find supported alternatives').click());
  assert.equal(result.wells[0].material.cas, '148893-10-1');
  assert.ok(result.wells.length > 1 && result.wells.some(w => w.cross_motif));
  assert.ok(result.wells.slice(1).every(w => w.parents && w.examples.length));
  const cards = root.locator('.rg-hte-results .rg-item');
  await expect(cards).toHaveCount(result.wells.length);
  const example = result.wells[1].examples[0].reported;
  await cards.nth(1).locator('summary').first().click();
  await expect(cards.nth(1)).toContainText(example.observation_id);
  await expect(cards.nth(1)).toContainText(example.reaction_smiles);
  const pending = page.waitForEvent('download');
  await button('Download CSV').click();
  const file = await pending;
  assert.ok((await fs.readFile(await file.path(), 'utf8')).includes(example.observation_id));
  await file.delete();
  await page.setViewportSize({ width: 390, height: 844 });
  await expect.poll(() => root.evaluate(e => e.scrollWidth <= e.clientWidth + 2)).toBe(true);
  const removed = result.wells[1].material;
  const filtered = await response('reaction-panel', () => button('Exclude').first().click());
  assert.ok(!filtered.wells.some(w => w.material.substance_id === removed.substance_id));
  const restored = await response('reaction-panel', () => button('Restore ' + removed.name).click());
  assert.deepEqual(restored.wells, result.wells);
  await reaction.fill('CCO>>CC=O');
  await expect(button('Download CSV')).toHaveCount(0);
  await page.locator('#reagent-back').click();
  await control('query').fill('THF');
  await response('lookup', () => control('query').press('Enter'));
  await response('hte', () => button('Design HTE panel').click());
  await control('objective').selectOption('precedents');
  await control('budget').fill('48');
  await reaction.fill('CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1');
  const strict = await response('reaction-panel', () => button('Find supported alternatives').click());
  assert.equal(strict.frequency_fallback, false);
  const extended = await response('reaction-panel', () => control('frequency_fallback').check());
  assert.deepEqual(extended.wells.slice(0, strict.wells.length), strict.wells);
  const general = extended.wells.slice(strict.wells.length);
  assert.ok(general.length && general.every(w => w.general_parents && !w.parents && !w.examples.length));
  assert.ok(extended.csv.includes('General use only') && extended.csv.includes(general[0].general_example.observation_id));
  await expect(cards.nth(strict.wells.length)).toContainText('General use only');
  await expect.poll(() => root.evaluate(e => e.scrollWidth <= e.clientWidth + 2)).toBe(true);
  assert.deepEqual(errors, []);
  console.log('Passed source evidence, activation families, exclusions, CSV and mobile checks.');
}

(async () => {
  const browser = await chromium.launch({ channel: 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });

