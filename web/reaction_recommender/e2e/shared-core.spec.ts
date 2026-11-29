import { expect, test } from '@playwright/test'

test.skip(process.env.SHARED_CORE_FIXTURE !== '1', 'Requires the shared-core development artifact')

test('workbench forwards the confirmed donor choice to the independent experiment lookup', async ({ page }) => {
  const query = 'CCO>>CCOC'
  const choice = { requirement_id: 'methyl-fragment', option_id: 'methylating-class' }
  await page.route('**/api/v1/reactions/prepare', route => route.fulfill({ json: { data: { valid: true,
    completion_proposal: { requirements: [{ requirement_id: choice.requirement_id, canonical_fragment_smiles: 'C',
      attachment_element: 'O', options: [{ option_id: choice.option_id, option_kind: 'compatible_source_class', display_name: 'Methylating reagent' }] }] } } } }))
  await page.route('**/api/v1/recommendations', route => route.fulfill({ json: { data: {
    valid: false, recommendations: [], query_reaction_smiles: query, recommendation_mode: 'generic', warnings: [],
    candidate_count: 0, compatible_candidate_count: 0 } } }))
  await page.route('**/api/v1/steps/exact-experiments', route => {
    expect(route.request().postDataJSON()).toMatchObject({ reaction_smiles: query, completion_choices: [choice] })
    return route.fulfill({ json: { data: { status: 'unavailable', scope: 'completion_without_structure',
      lookup_complete: false, truncated: false, candidates_examined: 0, records: [] } } })
  })
  await page.goto('/')
  await page.getByLabel('Reaction SMILES', { exact: true }).fill(query)
  await page.getByRole('button', { name: 'Recommend conditions', exact: true }).click()
  await page.getByRole('button', { name: 'Confirm and recommend', exact: true }).click()
  await expect(page.getByRole('region', { name: 'Reported experiments' })).toContainText('requires the structure of the confirmed reactant')
})

test('workbench shows graph levels and product-side evidence without changing the query', async ({ page }) => {
  const errors: string[] = []
  page.on('pageerror', error => errors.push(error.message))
  await page.goto('/')
  const query = 'C#N.IC1=NNC2=C1C=CC=C2>>N#CC1=NNC2=CC=CC=C12'
  await page.getByLabel('Reaction SMILES', { exact: true }).fill(query)
  await page.getByText('Advanced options', { exact: true }).click()
  const mapping = page.getByRole('checkbox', { name: /Use RXNMapper/ })
  if (await mapping.isEnabled()) await mapping.uncheck()
  await page.getByLabel('Independent evidence target').fill('4')
  const responsePromise = page.waitForResponse(response => response.url().endsWith('/recommendations'))
  await page.getByRole('button', { name: 'Recommend conditions', exact: true }).click()
  const response = await responsePromise
  expect(response.ok()).toBeTruthy()
  const result = (await response.json()).data
  expect(result.recommendation_mode).toBe('experimental_shared_core')
  expect(result.query_reaction_smiles).toBe(query)
  expect(result.recommendations).toHaveLength(3)
  expect(result.recommendations[0].match_namespace).toBe('shared_reaction_core.v2')
  await expect(page.getByText('L1: shared transformation', { exact: true }).first()).toBeVisible()
  await expect(page.getByText('Also found through product-side reaction matching.', { exact: true })).toBeVisible()
  await expect(page.getByText('Level 3 · L1: shared transformation', { exact: true })).toHaveCount(0)
  await page.screenshot({ path: '../../results/shared_core_v2/workbench_development.png', fullPage: true })
  await page.getByRole('combobox', { name: /Search scope/ }).selectOption('same_handle')
  const strictPromise = page.waitForResponse(response => response.url().endsWith('/recommendations'))
  await page.getByRole('button', { name: 'Recommend conditions', exact: true }).click()
  const strict = (await (await strictPromise).json()).data
  expect(strict.recommendations).toHaveLength(0)
  expect(errors).toEqual([])
})
