import { useEffect, useRef, useState } from 'react'
import { api } from '../api/client'
import type { CompletionChoice, ExactExperimentResult, ReportedExperiment, ReportedMaterial, ReportedStage } from '../api/types'
import './reported-experiments.css'

function words(value: string) {
  return value.replaceAll('_', ' ')
}

const fieldNames: Record<string, string> = {
  temperature_c: 'temperature', time_h: 'duration', pressure_bar: 'pressure', concentration_m: 'concentration',
  stage_details: 'individual stage conditions', ingredient_stage_assignments: 'stage assignment for each material',
}

function targetOutcome(record: ReportedExperiment) {
  if (record.outcome_status === 'trace') return 'Trace target yield'
  if (record.outcome_status === 'unusable') return 'Target yield unresolved'
  if (record.outcome_status !== 'measured' || record.yield_pct == null) return 'Target yield unreported'
  return `${record.yield_pct}% target yield`
}

function stageSettings(stage: Partial<ReportedStage> = {}) {
  return [stage.temperature_c != null && `${stage.temperature_c} °C`,
    stage.time_h != null && `${stage.time_h} h`, stage.pressure_bar != null && `${stage.pressure_bar} bar`,
    stage.concentration_m != null && `${stage.concentration_m} M`, stage.atmosphere,
    stage.illumination != null && `Illumination · ${typeof stage.illumination === 'boolean' ? (stage.illumination ? 'yes' : 'no') : stage.illumination}`].filter(Boolean).join(' · ')
}

function Materials({ items }: { items: ReportedMaterial[] }) {
  return <ul className="reported-materials">{items.map((item, index) =>
    <li key={index}>{item.name || item.raw_identifier || 'Unidentified material'}
      {item.source_role && <small> · {words(item.source_role)}</small>}
      {item.amount != null && <small> · {item.amount} {item.amount_unit}</small>}
      {item.name_basis === 'registry' && item.raw_identifier && item.raw_identifier !== item.name &&
        <small> · source ID {item.raw_identifier}</small>}
    </li>)}</ul>
}

function ExperimentRecord({ record, first }: { record: ReportedExperiment; first: boolean }) {
  const { reference: ref, source_locator: locator } = record
  const citation = ref.raw_reference || ref.normalized_citation || ref.patent_number || ref.doi || 'Citation unreported'
  const stageNumbers = [...new Set([...record.stages.map(s => s.stage_index),
    ...record.components.flatMap(c => c.stage_index == null ? [] : [c.stage_index])])].sort((a, b) => a - b)
  const unassigned = record.components.filter(c => c.stage_index == null)
  return <details className="reported-observation" open={first}>
    <summary>
      <strong>{targetOutcome(record)}</strong>
      {record.declared_stage_count != null && <span>{record.declared_stage_count} reported {record.declared_stage_count === 1 ? 'stage' : 'stages'}</span>}
      <span className="reported-citation">{citation}</span>
    </summary>
    <div className="reported-detail">
      {ref.doi && <a href={`https://doi.org/${ref.doi}`}>Publication · {ref.doi}</a>}
      {record.measurement_bases.length > 0 && <p>Measurement basis · {record.measurement_bases.map(words).join(', ')}</p>}
      {stageNumbers.map(n => {
        const stage = record.stages.find(s => s.stage_index === n)
        const items = record.components.filter(c => c.stage_index === n)
        return <div className="reported-stage" key={n}><h4>Stage {n}</h4>
          {stage && stageSettings(stage) && <p>{stageSettings(stage)}</p>}
          {items.length > 0 && <Materials items={items} />}
          {stage?.source_text && <p>{stage.source_text}</p>}
        </div>
      })}
      {unassigned.length > 0 && <div><h4>Materials with unspecified stage</h4><Materials items={unassigned} /></div>}
      {Boolean(record.declared_absences?.length) && <p>Reported absent · {record.declared_absences?.map(words).join(', ')}</p>}
      {stageSettings(record.unassigned_conditions) && <p>Conditions with unspecified stage · {stageSettings(record.unassigned_conditions)}</p>}
      {record.procedure_text && <details><summary>Reported procedure</summary><p className="reported-procedure">{record.procedure_text}</p></details>}
      {record.source_notes && <div><h4>Source notes</h4><p className="reported-procedure">{record.source_notes}</p></div>}
      {record.reported_outcomes.length > 0 && <details><summary>Source measurements</summary><ul>{record.reported_outcomes.map((o, index) =>
        <li key={index}>{words(o.outcome_type)} · {o.raw_value || [o.value, o.unit].filter(v => v != null && v !== '').join(' ') || 'Value unreported'}
          {o.metadata?.measurement_basis && ` · ${words(o.metadata.measurement_basis)}`}
          {o.metadata?.scope && ` · ${words(o.metadata.scope)}`}
          {(o.metadata?.product_smiles || o.metadata?.target_smiles) && <code> · {o.metadata.product_smiles || o.metadata.target_smiles}</code>}
        </li>)}</ul></details>}
      {record.missing_fields.length > 0 && <p className="reported-note">Missing source details · {record.missing_fields.map(field => fieldNames[field] ?? words(field)).join(', ')}</p>}
      {record.warnings?.map(warning => <p className="reported-note" key={warning}>{words(warning)}</p>)}
      <p className="reported-locator">Source observation · {record.observation_id}
        {locator.source_record_id && ` · ${locator.source_record_id}`}
        {locator.source_location && ` · ${locator.source_location}`}
        {locator.source_file && ` · ${locator.source_file}`}
        {locator.source_row_number != null && ` · row ${locator.source_row_number}`}</p>
    </div>
  </details>
}

interface ExperimentProps {
  result?: ExactExperimentResult
  reaction?: string
  libraryMode?: 'full' | 'compact'
}

export function ReportedExperiments({ result, reaction, libraryMode }: ExperimentProps) {
  const graph = result?.query_reaction_smiles ?? reaction
  const mode = result?.library_mode ?? libraryMode ?? 'full'
  return <ExperimentList key={JSON.stringify([graph, mode, result?.release_id])} result={result} reaction={graph} libraryMode={mode} />
}

function ExperimentList({ result: initial, reaction, libraryMode = 'full' }: ExperimentProps) {
  const [expanded, setExpanded] = useState<ExactExperimentResult>()
  const [busy, setBusy] = useState(false)
  const [failed, setFailed] = useState(false)
  const pending = useRef<AbortController | null>(null)
  useEffect(() => () => pending.current?.abort(), [])
  const result = expanded ?? initial
  const rows = result?.records ?? []
  const partial = result && (result.status === 'found' || result.status === 'incomplete')
    && (!result.lookup_complete || result.truncated)
  async function expand() {
    if (!reaction || busy) return
    const controller = new AbortController()
    pending.current = controller
    setBusy(true)
    setFailed(false)
    try {
      const more = await api.exactExperiments(reaction, libraryMode, controller.signal, 128)
      if (controller.signal.aborted) return
      if (more.status === 'unavailable' || more.status === 'invalid_query') setFailed(true)
      else setExpanded(more)
    } catch {
      if (!controller.signal.aborted) setFailed(true)
    } finally {
      if (!controller.signal.aborted) setBusy(false)
    }
  }
  return <section className="reported-experiments" aria-label="Reported experiments">
    <h3>Reported experiments</h3>
    {rows.length > 0 && <p>{rows.length} exact {rows.length === 1 ? 'observation' : 'observations'} for these reactants and product.</p>}
    {result?.status === 'not_found' && <p>No exact experiment found for these reactants and product in this library.</p>}
    {partial && <p className="reported-note">Partial search coverage. {rows.length ? 'Additional observations may exist.' : 'No exact experiment found among the records checked.'}</p>}
    {partial && expanded && <p>Expanded search checked {expanded.candidates_examined} candidates.</p>}
    {partial && !expanded && reaction && <button type="button" className="button secondary" disabled={busy}
      onClick={() => void expand()}>{busy ? 'Checking more records…' : 'Search more source records'}</button>}
    {failed && <p role="alert">The expanded search is unavailable. The initial results are shown.</p>}
    {result?.status === 'invalid_query' && <p>The reaction could not be matched to a complete molecular graph.</p>}
    {(!result || result.status === 'unavailable') && <p>{result?.scope === 'completion_without_structure'
      ? 'Exact lookup requires the structure of the confirmed reactant.' : 'Exact experiment lookup is unavailable for this library.'}</p>}
    {rows.map((record, index) => <ExperimentRecord key={record.observation_id} record={record} first={index === 0} />)}
  </section>
}

export function StepReportedExperiments({ reaction, libraryMode = 'full', completionChoices }: {
  reaction: string; libraryMode?: 'full' | 'compact'; completionChoices?: CompletionChoice[]
}) {
  const [state, setState] = useState<{ reaction: string; libraryMode: string; completionChoices?: CompletionChoice[]; result?: ExactExperimentResult }>()
  useEffect(() => {
    const controller = new AbortController()
    api.exactExperiments(reaction, libraryMode, controller.signal, undefined, completionChoices).then(result => {
      if (!controller.signal.aborted) setState({ reaction, libraryMode, completionChoices, result })
    }).catch(() => {
      if (!controller.signal.aborted) setState({ reaction, libraryMode, completionChoices })
    })
    return () => controller.abort()
  }, [reaction, libraryMode, completionChoices])
  if (state?.reaction !== reaction || state.libraryMode !== libraryMode || state.completionChoices !== completionChoices) return <p role="status">Checking for reported experiments…</p>
  return <ReportedExperiments result={state.result} reaction={reaction} libraryMode={libraryMode} />
}

export function ProposalExperiments({ reaction, libraryMode }: { reaction: string; libraryMode: 'full' | 'compact' }) {
  const [open, setOpen] = useState(false)
  return <details onToggle={event => setOpen(event.currentTarget.open)}>
    <summary>Check experiments for this proposal</summary>
    {open && <StepReportedExperiments reaction={reaction} libraryMode={libraryMode} />}
  </details>
}
