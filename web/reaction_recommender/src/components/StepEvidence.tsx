import { useEffect, useRef, useState } from 'react'
import { api } from '../api/client'
import type { ResolvedRecipe, StepEvidenceResult, StepExperiment } from '../api/types'

function readable(value: string) {
  return value.replaceAll('_', ' ')
}

function Experiment({ title, match, evidence }: { title: string; match: StepExperiment; evidence: StepEvidenceResult }) {
  const row = match.precedent
  const ref = evidence.references[row.reference_id]
  const procedure = row.observation_id && evidence.procedures_by_observation[row.observation_id]
  const recipe = row.resolved_recipe
  const roleFields = ['catalysts', 'ligands', 'bases', 'acids', 'oxidants', 'reductants', 'solvents',
    'additives', 'condensation_agents', 'other_components'] as const
  const materials = roleFields.flatMap(key => (recipe?.[key] || []).map(item =>
    item.canonical_name || item.display_name || item.raw_identifier || item.cas || item.substance_id))
  const operating = (value: Pick<ResolvedRecipe, 'temperature_c' | 'time_h' | 'atmosphere'>) =>
    [value.temperature_c == null ? null : `${value.temperature_c} °C`,
      value.time_h == null ? null : `${value.time_h} h`, value.atmosphere].filter(Boolean).join(', ')
  const basis = row.yield_measurement_bases?.map(readable).join(', ')
  const observed = row.yield_pct != null && !['unusable', 'unreported'].includes(match.outcome)
    ? `${row.yield_pct}% ${basis || 'source yield'}` : readable(match.outcome)
  return <section>
    <h4>{title}</h4>
    <p>{row.level === 'whole_reaction' ? 'Exact reaction' : 'Reaction-core analogue'} · {observed}
      {!match.structurally_comparable && ' · outside transfer criteria'}</p>
    <p className="mono-value">{row.reaction_smiles}</p>
    {materials.length > 0 && <p>{materials.join(' · ')}</p>}
    {recipe && operating(recipe) && <p>{operating(recipe)}</p>}
    {recipe?.stages?.map(stage => operating(stage) && <p key={stage.stage_index}>Stage {stage.stage_index} · {operating(stage)}</p>)}
    {row.differences.length > 0 && <p>Structural differences · {row.differences.map(readable).join(', ')}</p>}
    {match.missing_source_fields.length > 0 && <p>Check the source for {match.missing_source_fields.map(readable).join(', ')}.</p>}
    {procedure ? <details><summary>Source procedure</summary><p>{procedure}</p></details> : <p>No procedure linked to this experiment.</p>}
    <p>{ref?.doi ? <a href={`https://doi.org/${ref.doi}`}>{ref.doi}</a> :
      ref?.raw_reference || ref?.normalized_citation || ref?.patent_number || row.reference_id || 'Reference unknown'}
      {' · '}{row.observation_id || row.reaction_id}</p>
  </section>
}

export function StepEvidence({ reaction, libraryMode = 'full', recipe }: {
  reaction: string; libraryMode?: 'full' | 'compact'; recipe?: ResolvedRecipe
}) {
  const [result, setResult] = useState<StepEvidenceResult>()
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const pending = useRef<AbortController>()
  useEffect(() => {
    setResult(undefined)
    setError('')
    setBusy(false)
    return () => pending.current?.abort()
  }, [reaction, libraryMode, recipe])

  async function inspect() {
    const controller = new AbortController()
    pending.current?.abort()
    pending.current = controller
    setBusy(true)
    setError('')
    try {
      const value = await api.stepEvidence(reaction, libraryMode, controller.signal, recipe)
      if (!controller.signal.aborted) setResult(value)
    } catch (issue) {
      if (!controller.signal.aborted) setError(issue instanceof Error ? issue.message : String(issue))
    } finally {
      if (!controller.signal.aborted) setBusy(false)
    }
  }

  if (!result) return <div><button className="button quiet" disabled={busy} onClick={() => void inspect()}>
    {busy ? 'Checking experiments…' : recipe ? 'Compare this recipe with experiments' : 'Inspect step evidence'}</button>{error && <p role="alert">{error}</p>}</div>
  const counts = result.support_counts
  const closest = result.closest_match
  const adverse = result.closest_adverse_match
  const recipeComparison = result.recipe_evidence
  const matched = recipeComparison?.outcome_counts.find(group => group.status === 'matches_stated_fields')
  const same = closest && adverse && (closest.precedent.observation_id || closest.precedent.reaction_id)
    === (adverse.precedent.observation_id || adverse.precedent.reaction_id)
  return <details className="trace-panel" open><summary>Step evidence · {readable(result.grade)}</summary>
    {recipeComparison && matched && <section><h4>Experiments matching the stated recipe</h4>
      <p>{matched.transferable_count} comparable experiments · {matched.at_or_above_threshold} at ≥{result.policy.low_yield_below_pct}% · {matched.low_yield} low · {matched.zero_yield} zero · {matched.trace} trace · {matched.unreported + matched.unusable} unknown yield</p>
      {recipeComparison.experiments.map((entry, index) => <p key={index}>
        {entry.source_locator.source_location || entry.source_locator.source_record_id || entry.precedent.observation_id || entry.precedent.reaction_id}
        {' · '}{readable(entry.recipe_comparison.status)}{' · '}{entry.precedent.yield_pct != null && !['unusable', 'unreported'].includes(entry.outcome)
          ? `${entry.precedent.yield_pct}% ${entry.precedent.yield_measurement_bases?.map(readable).join(', ') || 'source yield'}` : readable(entry.outcome)}
        {!entry.eligible_for_measured_transfer && ' · outside structural transfer criteria'}
        {entry.recipe_comparison.differences.length > 0 && ` · ${entry.recipe_comparison.differences.join(', ')}`}
        {entry.recipe_comparison.unknowns.length > 0 && ` · unknown: ${entry.recipe_comparison.unknowns.join(', ')}`}
        {' · '}{entry.reference.doi ? <a href={`https://doi.org/${entry.reference.doi}`}>{entry.reference.doi}</a>
          : entry.reference.raw_reference || entry.reference.normalized_citation || entry.reference.patent_number || entry.precedent.reference_id || 'Reference unknown'}
      </p>)}
      {recipeComparison.search_scopes.some(scope => !scope.lookup_complete || scope.truncated) && <p>Partial experiment search coverage.</p>}
    </section>}
    <p>Reaction center · {readable(result.query_evidence_quality)}
      {result.mapping_agreement && ` · ${readable(result.mapping_agreement.status)} (${readable(result.mapping_agreement.reason || 'map-free check')})`}</p>
    {result.mapping_recovery && <p>Exact-source mapping check · {readable(result.mapping_recovery.status)}</p>}
    <p>{counts.comparable_observation_count} comparable experiments · {counts.at_or_above_threshold_yield_count} measured
      at ≥{result.policy.low_yield_below_pct}% · {counts.unknown_yield_count} with unknown yield · {counts.supporting_source_group_count} supporting source groups</p>
    {result.candidate_truncated && <p>Search limited to {result.candidate_count} candidates.</p>}
    {closest && <Experiment title={same ? 'Closest experiment · adverse outcome' : 'Closest experiment'} match={closest} evidence={result} />}
    {adverse && !same && <Experiment title="Closest comparable adverse outcome" match={adverse} evidence={result} />}
  </details>
}
