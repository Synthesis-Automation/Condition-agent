import { useEffect, useState } from 'react'
import type {
  CompletionChoice,
  ConditionPrecedent,
  CoupledStrategyAction,
  CoupledStrategyRetrosynthesisResult,
  ExperimentalDetail,
  ForwardProductCandidate,
  ForwardSynthesisResult,
  MultistepRetrosynthesisResult,
  MultistepRetrosynthesisRoute,
  RecipeComponent,
  Recommendation,
  RecommendationResult,
  ReferenceRecord,
  ResolvedRecipe,
  RetrosynthesisCandidate,
  RetrosynthesisForwardAssessment,
  RetrosynthesisResult,
  SynthesisProtocolDraft,
  WeakLabelRecommendation,
  WeakLabelRecommendationResult,
} from '../api/types'
import { ReactionImage } from './ReactionImage'
import { ReactionContext } from './ReactionContext'
import { StepEvidence } from './StepEvidence'
import { StockEvidence } from './StockEvidence'
import { ProposalExperiments, StepReportedExperiments } from './ReportedExperiments'

const ROLE_FIELDS: Array<[keyof ResolvedRecipe, string]> = [
  ['catalysts', 'Catalyst'],
  ['ligands', 'Ligand'],
  ['bases', 'Base'],
  ['condensation_agents', 'Condensation agent'],
  ['oxidants', 'Oxidant'],
  ['reductants', 'Reductant'],
  ['acids', 'Acid'],
  ['additives', 'Additive'],
  ['solvents', 'Solvent'],
  ['other_components', 'Other'],
]

const FACTOR_LABELS: Record<string, string> = {
  similarity: 'Structural similarity',
  partner_category: 'Reacting-center similarity',
  functional_group_tolerance: 'Evidence for your functional groups',
  yield: 'Historical yield',
  independent_support: 'Independent support',
  reaction_breadth: 'Reaction breadth',
  dataset_diversity: 'Dataset diversity',
  compatibility: 'Condition compatibility',
  condition_certainty: 'Procedure completeness',
  edit_similarity: 'Bond-edit similarity',
  reaction_center: 'Reaction center',
  local_environment: 'Local environment',
}

export function displayName(value: unknown): string {
  return String(value ?? '')
    .replaceAll('_', ' ')
    .replace(/\b\w/g, (letter) => letter.toUpperCase())
}

function componentName(component: RecipeComponent): string {
  return String(
    component.canonical_name ??
      component.display_name ??
      component.name ??
      component.cas ??
      component.raw_identifier ??
      component.substance_id ??
      'Unresolved',
  )
}

export function recipeSummary(recipe: ResolvedRecipe): string {
  const parts: string[] = []
  for (const [field, label] of ROLE_FIELDS) {
    const values = recipe[field]
    if (Array.isArray(values) && values.length) {
      parts.push(`${label}: ${values.map(componentName).join(', ')}`)
    }
  }
  if (recipe.temperature_c != null) parts.push(`${recipe.temperature_c} °C`)
  if (recipe.time_h != null) parts.push(`${recipe.time_h} h`)
  return parts.join(' · ') || 'Resolved recipe details unavailable'
}

export function compactRecipeSummary(recipe: ResolvedRecipe): string {
  const parts: string[] = []
  for (const [field] of ROLE_FIELDS) {
    const values = recipe[field]
    if (Array.isArray(values)) parts.push(...values.map(componentName))
  }
  if (recipe.temperature_c != null) parts.push(`${recipe.temperature_c} °C`)
  if (recipe.time_h != null) parts.push(`${recipe.time_h} h`)
  return parts.join(' · ') || 'Conditions unavailable'
}

function Conditions({ recipe }: { recipe: ResolvedRecipe }) {
  const rows: Array<[string, string]> = []
  for (const [field, label] of ROLE_FIELDS) {
    const values = recipe[field]
    if (Array.isArray(values) && values.length) {
      rows.push([label, values.map(componentName).join(', ')])
    }
  }
  for (const [field, label, unit] of [
    ['temperature_c', 'Temperature', '°C'],
    ['time_h', 'Time', 'h'],
    ['concentration_m', 'Concentration', 'M'],
    ['pressure_bar', 'Pressure', 'bar'],
  ] as const) {
    const value = recipe[field]
    if (value != null) rows.push([label, `${value} ${unit}`])
  }
  if (recipe.atmosphere) rows.push(['Atmosphere', recipe.atmosphere])
  return (
    <dl className="detail-list">
      {rows.map(([label, value]) => (
        <div key={label}><dt>{label}</dt><dd>{value}</dd></div>
      ))}
    </dl>
  )
}

function SelectedRecipeConditions({ recipe }: { recipe: ResolvedRecipe }) {
  const groups = ROLE_FIELDS.flatMap(([field, label]) => {
    const values = recipe[field]
    return Array.isArray(values) && values.length
      ? [{ key: field, label, values: values.map(componentName) }]
      : []
  })
  const parameters = [
    recipe.temperature_c != null ? `${recipe.temperature_c} °C` : '',
    recipe.time_h != null ? `${recipe.time_h} h` : '',
    recipe.concentration_m != null ? `${recipe.concentration_m} M` : '',
    recipe.pressure_bar != null ? `${recipe.pressure_bar} bar` : '',
    recipe.atmosphere ?? '',
  ].filter(Boolean)

  if (!groups.length && !parameters.length) {
    return <p className="selected-recipe-empty">Resolved recipe details unavailable</p>
  }

  return (
    <dl className="selected-recipe-conditions" aria-label="Selected reaction conditions">
      {groups.map(({ key, label, values }) => (
        <div className="selected-condition-group" data-role={key} key={key}>
          <dt>{label}</dt>
          <dd>
            {values.map((value, index) => <span key={`${value}-${index}`}>{value}</span>)}
          </dd>
        </div>
      ))}
      {parameters.length > 0 && (
        <div className="selected-condition-group" data-role="parameters">
          <dt>Setup</dt>
          <dd>{parameters.map((value, index) => <span key={`${value}-${index}`}>{value}</span>)}</dd>
        </div>
      )}
    </dl>
  )
}

function MessageList({ title, values, tone = '', collapsible = false }: {
  title: string
  values: string[]
  tone?: string
  collapsible?: boolean
}) {
  if (!values.length) return null
  const messages = <ul>{values.map((value, index) => <li key={`${value}-${index}`}>{value}</li>)}</ul>
  if (collapsible) {
    return (
      <details className={`message-group collapsible-messages ${tone}`}>
        <summary>{title}</summary>
        {messages}
      </details>
    )
  }
  return (
    <div className={`message-group ${tone}`}>
      <h4>{title}</h4>
      {messages}
    </div>
  )
}

function ForwardValidityAudit({ audit }: { audit?: RetrosynthesisForwardAssessment | null }) {
  if (!audit?.evaluated) return null
  const caution = audit.validity !== 'structurally_supported'
  return (
    <details className="trace-panel" open>
      <summary>Independent forward validity audit · {displayName(audit.validity)}</summary>
      <div className={`alert ${caution ? 'caution' : ''}`}>
        This audit is advisory. It independently replays the proposed operator and runs a target-blind competing-product search.
      </div>
      <dl className="detail-list">
        <div><dt>Targeted operator replay</dt><dd>{displayName(audit.targeted_replay_status)}</dd></div>
        <div><dt>Blind target recovery</dt><dd>{audit.intended_product_rank == null ? 'Not recovered' : `Rank ${audit.intended_product_rank} · ${displayName(audit.intended_match)}`}</dd></div>
        <div><dt>Validated pathways</dt><dd>{audit.blind_prediction_summary.valid_pathway_count}</dd></div>
        <div><dt>Generated products</dt><dd>{audit.blind_prediction_summary.candidate_count}</dd></div>
        <div><dt>Condition basis</dt><dd>{audit.blind_prediction_summary.conditions_supplied ? 'Canonical recipe applied' : audit.blind_prediction_summary.condition_profile_supplied ? 'Coarse condition profile applied' : 'Unconditioned structural possibilities'}</dd></div>
        <div><dt>Best competitor</dt><dd className="mono-value">{audit.best_competitor_product ?? 'None generated'}</dd></div>
        <div><dt>Target margin</dt><dd>{audit.score_margin == null ? 'Not available' : audit.score_margin.toFixed(3)}</dd></div>
      </dl>
      <div className="table-scroll">
        <table>
          <thead><tr><th>Check</th><th>Status</th><th>Evidence</th></tr></thead>
          <tbody>{audit.checks.map((check) => (
            <tr key={check.check_id}>
              <td>{displayName(check.check_id)}</td>
              <td>{displayName(check.status)}</td>
              <td>{check.detail}</td>
            </tr>
          ))}</tbody>
        </table>
      </div>
      {audit.blind_prediction_summary.top_products.length > 0 && (
        <details className="trace-panel">
          <summary>Blind forward products ({audit.blind_prediction_summary.top_products.length} shown)</summary>
          <div className="table-scroll"><table>
            <thead><tr><th>Rank</th><th>Score</th><th>Product</th><th>Role</th></tr></thead>
            <tbody>{audit.blind_prediction_summary.top_products.map((product) => (
              <tr key={`${product.rank}:${product.product_smiles}`}>
                <td>{product.rank}</td><td>{product.score.toFixed(3)}</td><td className="mono-value">{product.product_smiles}</td><td>{product.is_intended ? 'Intended' : 'Competitor'}</td>
              </tr>
            ))}</tbody>
          </table></div>
        </details>
      )}
      <MessageList title="Forward-audit cautions" values={[...audit.warnings, ...audit.blind_prediction_summary.warnings]} tone="caution" />
    </details>
  )
}

function CitationText({ record }: { record: ReferenceRecord }) {
  const rawCitation = record.raw_reference || record.normalized_citation || ''
  const sections = rawCitation.split('|').map((value) => value.trim()).filter(Boolean)
  const title = sections.length >= 3 ? sections[0] : ''
  const authors = sections.length >= 3 ? sections[1] : ''
  const publication = sections.length >= 3 ? sections.slice(2).join(' | ') : rawCitation
  const publicationMatch = publication.match(/^(.*)\s+\(((?:18|19|20|21)\d{2})\)(.*)$/)
  const terminalPeriod = (value: string) => /[.!?]$/.test(value) ? value : `${value}.`

  if (!rawCitation) {
    return (
      <span className="reference-citation">
        {record.doi || record.patent_number || 'Reference details unavailable'}
        {record.publication_year && <> <strong>{record.publication_year}</strong>.</>}
      </span>
    )
  }

  return (
    <span className="reference-citation">
      {authors && <>{terminalPeriod(authors)} </>}
      {title && <>{terminalPeriod(title)} </>}
      {publicationMatch ? (
        <>
          <em>{publicationMatch[1].trim()}</em>{' '}
          <strong>{publicationMatch[2]}</strong>{publicationMatch[3]}.
        </>
      ) : (
        <>
          {publication}
          {record.publication_year && <> <strong>{record.publication_year}</strong></>}
          {!/[.!?]$/.test(publication) && '.'}
        </>
      )}
    </span>
  )
}

function ReferenceRecords({ records, title = 'Dataset references' }: { records: ReferenceRecord[]; title?: string }) {
  if (!records.length) return null
  return (
    <div className="reference-records">
      {title && <h5>{title}</h5>}
      <ul>
        {records.map((record) => {
          const metadata = [
            record.doi ? `DOI ${record.doi}` : '',
            record.patent_number ? `Patent ${record.patent_number}` : '',
          ].filter(Boolean)
          return (
            <li key={record.reference_id}>
              <CitationText record={record} />
              {metadata.length > 0 && <small>{metadata.join(' · ')}</small>}
            </li>
          )
        })}
      </ul>
    </div>
  )
}

function ExperimentalDetails({ details }: { details: ExperimentalDetail[] }) {
  if (!details.length) return null
  return (
    <details className="trace-panel experimental-panel">
      <summary>
        Experimental details{details.length > 1 ? ` (${details.length} precedents)` : ''}
      </summary>
      <div className="experimental-detail-list">
        {details.map((detail, index) => (
          <article key={detail.observation_id || detail.reaction_id || index}>
            {details.length > 1 && <h5>Precedent {index + 1}</h5>}
            <p>{detail.procedure_text}</p>
            {detail.notes && <small>Notes: {detail.notes}</small>}
          </article>
        ))}
      </div>
    </details>
  )
}

function ConditionPrecedents({ precedents }: { precedents: ConditionPrecedent[] }) {
  if (!precedents.length) return null
  return (
    <section className="condition-precedents" aria-label="Condition precedent reactions">
      <h5>Condition precedent reactions</h5>
      <div className="condition-precedent-list">
        {precedents.map((precedent, index) => (
          <article key={precedent.observation_id || precedent.reaction_id || `${precedent.reaction_smiles}:${index}`}>
            <div className="condition-precedent-heading">
              <strong>Precedent {index + 1}</strong>
              {precedent.reaction_id && <small>{precedent.reaction_id}</small>}
            </div>
            <ReactionImage
              smiles={precedent.reaction_smiles}
              label={`Condition precedent reaction ${index + 1}`}
              compact
            />
            <ReferenceRecords records={precedent.reference_record ? [precedent.reference_record] : []} />
            {!precedent.reference_record && (
              <p className="retrosynthesis-empty-evidence">
                Publication details unavailable for this condition precedent.
              </p>
            )}
            <ExperimentalDetails details={precedent.experimental_detail ? [precedent.experimental_detail] : []} />
          </article>
        ))}
      </div>
    </section>
  )
}

function protocolFilename(rank: number, recipeId: string): string {
  const recipeToken = recipeId.replace(/[^a-z0-9]+/gi, '_').replace(/^_|_$/g, '').slice(0, 48)
  return `condition_protocol_rank_${rank}_${recipeToken || 'recipe'}.json`
}

function downloadProtocol(protocol: SynthesisProtocolDraft, rank: number) {
  const blob = new Blob([JSON.stringify(protocol, null, 2)], { type: 'application/json' })
  const url = URL.createObjectURL(blob)
  const link = document.createElement('a')
  link.href = url
  link.download = protocolFilename(rank, protocol.recipe_id)
  document.body.appendChild(link)
  link.click()
  link.remove()
  URL.revokeObjectURL(url)
}

function ProtocolPanel({ protocol, rank }: { protocol: SynthesisProtocolDraft; rank: number }) {
  return (
    <details className="trace-panel protocol-panel">
      <summary>
        <span>Condition protocol JSON</span>
        <span className="readiness-badge">{displayName(protocol.execution_readiness)}</span>
      </summary>
      <div className="protocol-toolbar">
        <span>{protocol.materials.length} materials · {protocol.missing_required_fields.length} missing fields</span>
        <button className="button secondary" type="button" onClick={() => downloadProtocol(protocol, rank)}>Download condition JSON</button>
      </div>
      <pre>{JSON.stringify(protocol, null, 2)}</pre>
    </details>
  )
}

function RecommendationDetails({ item }: { item: Recommendation }) {
  const precedent = item.precedent_reaction_smiles[0] ?? ''
  const protocol = item.synthesis_protocol
  const rationale = item.explanation.filter((note) => ![
    'Retrieved at ',
    'Recipe compatibility score:',
    'Supported by ',
  ].some((prefix) => note.startsWith(prefix)))
  return (
    <article className="result-detail">
      <div className="detail-title-row">
        <div className="selected-recipe-heading">
          <span className="eyebrow">SELECTED RECIPE</span>
          <h3>Rank {item.rank}</h3>
          {item.match_level && <p className="match-level" title="Evidence distance, not a success probability">{item.match_namespace === 'shared_reaction_core.v2' ? item.match_label : `Level ${item.match_level} · ${item.match_label}`}</p>}
          {item.evidence_relation === 'analogue_evidence' && <p className="support-summary">Related precedent: its reported inputs differ from this query.</p>}
          {item.candidate_channels?.includes('product_side') && <p className="support-summary">Also found through product-side reaction matching.</p>}
          {item.candidate_channels?.includes('reactant_side') && <p className="support-summary">Also found through reactant-side reaction matching.</p>}
          {item.match_details?.map((detail) => <p key={detail} className="support-summary">{detail}</p>)}
          <SelectedRecipeConditions recipe={item.resolved_recipe} />
        </div>
        <div className="score-orbit"><strong>{item.score.toFixed(3)}</strong><span>score</span></div>
      </div>
      <ReactionImage smiles={precedent} label="Selected precedent reaction" compact />
      <div className="detail-columns recommendation-overview">
        <section className="recommendation-rationale">
          <h4>Why this recipe</h4>
          <p className="evidence-summary">
            Similarity {item.similarity_score.toFixed(3)} · compatibility {item.compatibility_status === 'unknown' ? 'unknown' : item.compatibility_score.toFixed(3)} · historical yield {item.historical_yield_pct == null ? 'unreported' : `${item.historical_yield_pct.toFixed(1)}%`}
          </p>
          {item.historical_yield_summary && item.historical_yield_summary.observation_count > 0 && (
            <p className="support-summary">
              Historical outcomes for the selected condition variant: {item.historical_yield_summary.minimum_pct} to {item.historical_yield_summary.maximum_pct}% across {item.historical_yield_summary.observation_count} observations and {item.historical_yield_summary.independent_evidence_count} independent evidence units. This is not a yield prediction.
            </p>
          )}
          <p className="support-summary">
            {item.support} reaction{item.support === 1 ? '' : 's'} · {item.reference_support} reference{item.reference_support === 1 ? '' : 's'} · {item.dataset_support} dataset{item.dataset_support === 1 ? '' : 's'}
          </p>
          {rationale.length > 0 && <ul>{rationale.map((note) => <li key={note}>{note}</li>)}</ul>}
        </section>
        <section className="recommendation-reference">
          <h4>Reference{(item.precedent_references?.length ?? 0) === 1 ? '' : 's'}</h4>
          <ReferenceRecords records={item.precedent_references ?? []} title="" />
          {(item.precedent_references?.length ?? 0) === 0 && <p>Publication details unavailable.</p>}
        </section>
      </div>
      <ExperimentalDetails details={item.precedent_experimental_details ?? []} />
      {protocol && <ProtocolPanel protocol={protocol} rank={item.rank} />}
      <MessageList title="Compatibility evidence" values={item.compatibility_evidence} />
      <details className="trace-panel">
        <summary>Ranking factor trace</summary>
        <div className="factor-grid">
          {Object.entries(item.score_trace.applied_ranking_weights).map(([name, weight]) => {
            const value = item.score_trace.ranking_components[name]
            const contribution = item.score_trace.ranking_contributions[name] ?? 0
            return (
              <div key={name}>
                <strong>{FACTOR_LABELS[name] ?? displayName(name)}</strong>
                <span>Value {value == null ? '—' : value.toFixed(3)}</span>
                <span>Weight {weight.toFixed(3)}</span>
                <span>Contribution {contribution.toFixed(3)}</span>
              </div>
            )
          })}
        </div>
      </details>
      <MessageList title="Cautions" values={item.cautions} tone="caution" collapsible />
    </article>
  )
}

export function RecommendationResults({ result, libraryMode, completionChoices }: {
  result: RecommendationResult; libraryMode: 'full' | 'compact'; completionChoices: CompletionChoice[]
}) {
  const [selected, setSelected] = useState(0)
  useEffect(() => setSelected(0), [result])
  const active = result.recommendations[selected]
  const activeProtocol = active?.synthesis_protocol
  return (
    <section className="results-card">
      <div className="results-summary">
        <div><span className="eyebrow">RECOMMENDATION RESULT</span><h2>{result.recommendations.length} ranked recipe{result.recommendations.length === 1 ? '' : 's'}</h2></div>
        <div className="results-summary-actions">
          {activeProtocol && active && (
            <button className="button secondary" type="button" onClick={() => downloadProtocol(activeProtocol, active.rank)}>Download condition JSON</button>
          )}
          <div className="metric-strip">
            <div><strong>{result.candidate_count}</strong><span>candidates</span></div>
            <div><strong>{result.compatible_candidate_count}</strong><span>compatible</span></div>
            <div><strong>{result.recommendation_mode === 'experimental_shared_core' ? 'Shared graph search' : displayName(result.retrieval_level ?? 'none')}</strong><span>{result.recommendation_mode === 'experimental_shared_core' ? 'retrieval' : 'fallback level'}</span></div>
          </div>
        </div>
      </div>
      {!result.valid && <div className="alert error">{displayName(result.error ?? 'No recommendation')}</div>}
      <StepReportedExperiments reaction={result.query_reaction_smiles} completionChoices={completionChoices} libraryMode={libraryMode} />
      <MessageList title="Query warnings" values={result.warnings} tone="caution" collapsible />
      {result.recommendations.length > 0 && (
        <div className="results-layout">
          <div className="table-scroll">
            <table>
              <thead><tr><th>Rank</th><th>Match level</th><th>Score</th><th>YIELD</th><th>Conditions</th></tr></thead>
              <tbody>
                {result.recommendations.map((item, index) => (
                  <tr key={item.recipe_id} className={selected === index ? 'selected' : ''} onClick={() => setSelected(index)}>
                    <td><strong>{item.rank}</strong>{item.rank_change !== 0 && <span className="rank-change">{item.rank_change > 0 ? '+' : ''}{item.rank_change}</span>}</td>
                    <td title={item.match_details?.join('; ')}>{item.match_namespace === 'shared_reaction_core.v2' ? item.match_label : item.match_level ? `${item.match_level} · ${item.match_label}` : 'See details'}</td><td>{item.score.toFixed(3)}</td>
                    <td>{item.historical_yield_pct == null ? '—' : `${item.historical_yield_pct.toFixed(1)}%`}</td><td>{compactRecipeSummary(item.resolved_recipe)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          {active && <RecommendationDetails item={active} />}
        </div>
      )}
      <StepEvidence reaction={result.effective_query_reaction_smiles || result.query_reaction_smiles} libraryMode={libraryMode} recipe={active?.resolved_recipe} />
      {libraryMode && <ReactionContext reaction={result.query_reaction_smiles} libraryMode={libraryMode} summarizeRecipe={recipeSummary} />}
    </section>
  )
}

function weakLabelComparisonSummary(
  item: WeakLabelRecommendation,
  queryParticipants: WeakLabelRecommendationResult['query_participants'],
): string {
  const match = item.source_matches[0]
  if (!match) return 'Unreported'
  const queryByRole = new Map(
    queryParticipants.map((participant) => [participant.role ?? '', participant]),
  )
  return match.participant_roles.map((role, index) => {
    const query = queryByRole.get(role)
    const queryLabel = query?.chemist_label || query?.canonical_signature || 'Query unavailable'
    const sourceLabel = match.participant_display_labels[index] || match.participant_signatures[index]
    return `${queryLabel} ↔ ${sourceLabel}`
  }).join(' + ')
}

function WeakLabelRecommendationDetails({
  item,
  queryParticipants,
}: {
  item: WeakLabelRecommendation
  queryParticipants: WeakLabelRecommendationResult['query_participants']
}) {
  const queryByRole = new Map(
    queryParticipants.map((participant) => [participant.role ?? '', participant]),
  )
  return (
    <article className="result-detail weak-label-detail">
      <div className="detail-title-row">
        <div className="selected-recipe-heading">
          <span className="eyebrow">WEAK-LABEL RECIPE</span>
          <h3>Rank {item.rank}</h3>
          <SelectedRecipeConditions recipe={item.resolved_recipe} />
        </div>
        <div className="score-orbit"><strong>{item.score.toFixed(3)}</strong><span>score</span></div>
      </div>
      <div className="detail-columns recommendation-overview">
        <section className="recommendation-rationale">
          <h4>Why this recipe</h4>
          <p className="evidence-summary">
            Label {item.label_similarity.toFixed(3)} · signatures {item.signature_similarity.toFixed(3)} · compatibility {item.compatibility_status === 'unknown' ? 'unknown' : item.compatibility_score.toFixed(3)}
          </p>
          <p className="support-summary">
            {item.support} weak-label observation{item.support === 1 ? '' : 's'} · historical yield {item.historical_yield_pct == null ? 'unreported' : `${item.historical_yield_pct.toFixed(1)}%`}
          </p>
          {item.explanation.length > 0 && <ul>{item.explanation.map((note) => <li key={note}>{note}</li>)}</ul>}
        </section>
        <section className="recommendation-reference">
          <h4>Labels used · query ↔ matched source</h4>
          <div className="weak-label-match-list">
            {item.source_matches.map((match) => (
              <article key={`${match.source_row_number}:${match.source_reaction_type}`}>
                <div><strong>{match.source_reaction_type}</strong><small>row {match.source_row_number}</small></div>
                {match.participant_roles.map((role, index) => {
                  const query = queryByRole.get(role)
                  return (
                  <div className="weak-label-comparison" key={`${role}:${index}`}>
                    <span>{displayName(role)}</span>
                    <p><small>Query</small><strong>{query?.chemist_label || 'Unavailable'}</strong><code>{query?.canonical_signature || '—'}</code></p>
                    <i aria-hidden="true">↔</i>
                    <p><small>Matched source</small><strong>{match.participant_display_labels[index] || match.participant_signatures[index]}</strong><code>{match.participant_signatures[index]}</code></p>
                  </div>
                  )
                })}
              </article>
            ))}
          </div>
          {item.source_matches.length === 0 && <p>No source participant labels were retained.</p>}
        </section>
      </div>
      <MessageList title="Compatibility evidence" values={item.compatibility_evidence} />
      <MessageList title="Cautions" values={item.cautions} tone="caution" collapsible />
    </article>
  )
}

export function WeakLabelRecommendationResults({ result }: { result: WeakLabelRecommendationResult }) {
  const [selected, setSelected] = useState(0)
  useEffect(() => setSelected(0), [result])
  const active = result.recommendations[selected]
  const screening = result.recommendation_mode === 'weak_label_screening'
  return (
    <section className="results-card weak-label-results">
      <div className="results-summary">
        <div>
          <span className="eyebrow">UNVERIFIED WEAK-LABEL EVIDENCE</span>
          <h2>{result.recommendations.length} {screening ? 'screening condition' : 'ranked recipe'}{result.recommendations.length === 1 ? '' : 's'}</h2>
        </div>
        <div className="metric-strip">
          <div><strong>{result.candidate_count}</strong><span>label rows</span></div>
          <div><strong>{result.compatible_candidate_count}</strong><span>compatible</span></div>
          <div><strong>{displayName(result.reaction_type_id ?? 'unsupported')}</strong><span>graph hint</span></div>
        </div>
      </div>
      <div className="alert caution weak-label-banner">
        Source reactions are not structure-verified. Use these recipes as expert-reviewed fallback or screening hypotheses, not literature-validated precedents.
      </div>
      {!result.valid && <div className="alert error">{displayName(result.error ?? 'No weak-label recommendation')}</div>}
      <MessageList title="Query warnings" values={result.warnings} tone="caution" collapsible />
      {result.query_participants.length > 0 && (
        <details className="trace-panel weak-label-query">
          <summary>Graph-derived reaction-type hint</summary>
          <dl className="detail-list">
            <div><dt>Hint ID</dt><dd>{result.reaction_type_hint_id ?? 'Unavailable'}</dd></div>
            <div><dt>Compatible source types</dt><dd>{result.source_reaction_type_candidates.join(', ')}</dd></div>
          </dl>
        </details>
      )}
      {result.recommendations.length > 0 && (
        <div className="results-layout">
          <div className="table-scroll">
            <table>
              <thead><tr><th>Rank</th><th>Score</th><th>Query ↔ source labels</th><th>Yield</th><th>Conditions</th></tr></thead>
              <tbody>
                {result.recommendations.map((item, index) => (
                  <tr key={item.recipe_id} className={selected === index ? 'selected' : ''} onClick={() => setSelected(index)}>
                    <td><strong>{item.rank}</strong></td>
                    <td>{item.score.toFixed(3)}</td>
                    <td>{weakLabelComparisonSummary(item, result.query_participants)}</td>
                    <td>{item.historical_yield_pct == null ? '—' : `${item.historical_yield_pct.toFixed(1)}%`}</td>
                    <td>{compactRecipeSummary(item.resolved_recipe)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          {active && <WeakLabelRecommendationDetails item={active} queryParticipants={result.query_participants} />}
        </div>
      )}
    </section>
  )
}

function RetrosynthesisDetails({
  candidate,
  libraryMode,
  scopeWarnings,
  strategyRank,
}: {
  candidate: RetrosynthesisCandidate
  libraryMode: 'full' | 'compact'
  scopeWarnings: string[]
  strategyRank: number
}) {
  const conditionRecommendations = candidate.condition_evidence?.recommendations ?? []
  const combinedCautions = Array.from(new Set([
    ...scopeWarnings,
    ...(candidate.condition_evidence?.warnings ?? []),
  ]))
  return (
    <article className="result-detail retrosynthesis-detail">
      <div className="detail-title-row">
        <div>
          <span className="eyebrow">SELECTED DISCONNECTION</span>
          <h3>Strategy {strategyRank} · {displayName(candidate.transformation_kind ?? 'graph operator')}</h3>
          <p>{candidate.precursor_smiles}</p>
        </div>
        <div className="score-orbit"><strong>{candidate.score.toFixed(3)}</strong><span>score</span></div>
      </div>
      <ReactionImage smiles={candidate.proposed_reaction_smiles} label="Proposed single-step retrosynthesis" compact />
      <StepReportedExperiments reaction={candidate.proposed_reaction_smiles} libraryMode={libraryMode} />
      <StepEvidence reaction={candidate.condition_query_reaction_smiles || candidate.proposed_reaction_smiles} libraryMode={libraryMode} />
      <ForwardValidityAudit audit={candidate.forward_assessment} />
      {candidate.strategic_complexity && (
        <details className="trace-panel" open>
          <summary>Strategic complexity reduction · {(100 * candidate.strategic_complexity_score).toFixed(1)}/100 · {displayName(candidate.strategic_class)}</summary>
          <dl className="detail-list">
            <div><dt>Strategic scaffold step</dt><dd>{candidate.strategic_candidate ? 'Yes' : 'No — tactical or insufficient simplification'}</dd></div>
            <div><dt>Retained target core</dt><dd>{(100 * candidate.strategic_complexity.largest_retained_core_fraction).toFixed(1)}%</dd></div>
            <div><dt>Product-derived fragments</dt><dd>{candidate.strategic_complexity.product_derived_component_heavy_atom_counts.join(' + ') || 'Mapping unavailable'} heavy atoms</dd></div>
            <div><dt>Core fragmentation</dt><dd>{candidate.strategic_complexity.core_fragmentation_score.toFixed(3)}</dd></div>
            <div><dt>Ring-topology reduction</dt><dd>{candidate.strategic_complexity.ring_topology_reduction_score.toFixed(3)}</dd></div>
            <div><dt>Graph-complexity reduction</dt><dd>{candidate.strategic_complexity.graph_complexity_reduction_fraction.toFixed(3)}</dd></div>
            <div><dt>Convergency</dt><dd>{candidate.strategic_complexity.convergency_score.toFixed(3)}</dd></div>
            <div><dt>Tactical penalty</dt><dd>−{candidate.strategic_complexity.tactical_penalty.toFixed(3)}</dd></div>
            <div><dt>Target graph</dt><dd>{candidate.strategic_complexity.target.heavy_atom_count} heavy atoms · cycle rank {candidate.strategic_complexity.target.cycle_rank} · raw complexity {candidate.strategic_complexity.target.raw_complexity.toFixed(2)}</dd></div>
          </dl>
          <MessageList title="Strategic audit cautions" values={candidate.strategic_complexity.warnings} tone="caution" />
        </details>
      )}
      <MessageList
        title="Strong intramolecular compatibility warning"
        values={(candidate.precursor_compatibility_assessments ?? []).map((assessment) => assessment.message)}
        tone="caution"
      />
      {(candidate.precursor_compatibility_assessments ?? []).length > 0 && (
        <details className="trace-panel" open>
          <summary>Review incompatible sites in one molecular component</summary>
          {(candidate.precursor_compatibility_assessments ?? []).map((assessment) => (
            <dl className="detail-list" key={assessment.assessment_id}>
              <div><dt>Rule</dt><dd className="mono-value">{assessment.rule_id}</dd></div>
              <div><dt>Component</dt><dd className="mono-value">{assessment.component_smiles}</dd></div>
              <div><dt>Reactive pair</dt><dd>{assessment.left_site.chemist_label} + {assessment.right_site.chemist_label}</dd></div>
              <div><dt>Severity</dt><dd>{displayName(assessment.intrinsic_severity)} · {displayName(assessment.warning_strength)} warning</dd></div>
              {assessment.graph_distance != null && <div><dt>Graph distance</dt><dd>{assessment.graph_distance} bonds</dd></div>}
              {assessment.potential_closure_ring_size != null && <div><dt>Possible closure</dt><dd>{assessment.potential_closure_ring_size}-membered ring</dd></div>}
              <div><dt>Scope</dt><dd>Same molecular component</dd></div>
            </dl>
          ))}
        </details>
      )}
      <MessageList
        title="Functional-group competition"
        values={(candidate.selectivity_warnings ?? []).map((warning) => warning.message)}
        tone="caution"
      />
      {(candidate.selectivity_warnings ?? []).map((warning) => (
        <details className="trace-panel" key={warning.code}>
          <summary>Review competing structural outcomes ({warning.competing_outcomes.length})</summary>
          <div className="supporting-precedent-list">
            {warning.competing_outcomes.map((outcome) => (
              <article key={outcome.candidate_id}>
                <strong>{outcome.element} endpoint · atom {outcome.atom_index}</strong>
                <ReactionImage smiles={outcome.product_smiles} label={`Possible competing ${outcome.element} outcome`} compact />
                <small>{displayName(outcome.site_type)} · {displayName(outcome.availability)}</small>
              </article>
            ))}
          </div>
        </details>
      ))}
      <div className="detail-columns">
        <section>
          <h4>Structural evidence</h4>
          <dl className="detail-list">
            <div><dt>Abstraction level</dt><dd>{candidate.abstraction_level}</dd></div>
            <div><dt>Product similarity</dt><dd>{candidate.product_similarity.toFixed(3)}</dd></div>
            <div><dt>Precursor similarity</dt><dd>{candidate.precursor_similarity.toFixed(3)}</dd></div>
            <div><dt>Context similarity</dt><dd>{candidate.context_similarity.toFixed(3)}</dd></div>
            <div><dt>Template specificity</dt><dd>{candidate.template_specificity.toFixed(3)}</dd></div>
            <div><dt>Independent references</dt><dd>{candidate.independent_reference_support}</dd></div>
            <div><dt>Signature sanity check</dt><dd>{displayName(candidate.forward_validation_status)}</dd></div>
            <div><dt>Strategic reduction</dt><dd>{(100 * candidate.strategic_complexity_score).toFixed(1)}/100 · {displayName(candidate.strategic_class)}</dd></div>
            {candidate.precursor_realism_score != null && <div><dt>Precursor realism</dt><dd>{candidate.precursor_realism_score.toFixed(3)}</dd></div>}
          </dl>
        </section>
      </div>
      <details className="trace-panel retrosynthesis-conditions" open>
        <summary>
          Recommended conditions
          {conditionRecommendations.length > 0 ? ` (${conditionRecommendations.length})` : ''}
        </summary>
        {conditionRecommendations.length > 0 ? (
          <div className="retrosynthesis-condition-list">
            {conditionRecommendations.map((recommendation) => (
              <article key={recommendation.recipe_id}>
                <div className="retrosynthesis-condition-heading">
                  <div><strong>Recipe rank {recommendation.rank}</strong><span>{compactRecipeSummary(recommendation.resolved_recipe)}</span></div>
                  <small>Score {recommendation.score.toFixed(3)}{recommendation.historical_yield_pct == null ? '' : ` · ${recommendation.historical_yield_pct.toFixed(1)}% historical yield`}</small>
                </div>
                <Conditions recipe={recommendation.resolved_recipe} />
                <ConditionPrecedents precedents={recommendation.condition_precedents ?? []} />
                {recommendation.condition_precedents == null && (
                  <>
                    <ReferenceRecords records={recommendation.precedent_references ?? []} />
                    <ExperimentalDetails details={recommendation.precedent_experimental_details ?? []} />
                  </>
                )}
              </article>
            ))}
          </div>
        ) : (
          <p className="retrosynthesis-empty-evidence">
            {candidate.condition_evidence?.status === 'pending'
              ? 'Loading condition recommendations…'
              : 'No compatible condition recipe was found for this proposed reaction.'}
          </p>
        )}
      </details>
      {candidate.supporting_precedents.length > 0 && (
        <details className="trace-panel supporting-precedents">
          <summary>Disconnection-template precedents ({candidate.supporting_precedents.length})</summary>
          <div className="supporting-precedent-list">
            {candidate.supporting_precedents.map((precedent, index) => (
              <article key={`${precedent.reaction_smiles}:${index}`}>
                <ReactionImage smiles={precedent.reaction_smiles} label={`Supporting precedent reaction ${index + 1}`} compact />
                <ReferenceRecords records={precedent.reference_record ? [precedent.reference_record] : []} />
                {!precedent.reference_record && <p className="retrosynthesis-empty-evidence">Publication details unavailable for this precedent.</p>}
              </article>
            ))}
          </div>
        </details>
      )}
      <details className="trace-panel">
        <summary>Ranking trace</summary>
        <div className="factor-grid">
          <div><strong>Policy</strong><span>{candidate.ranking_policy_definition_id || 'Default structural ranking'}</span></div>
          <div><strong>Structural rank</strong><span>{candidate.pre_diversity_rank || candidate.rank}</span></div>
          <div><strong>Diversity rank</strong><span>{candidate.diversity_rank || candidate.rank}</span></div>
          <div><strong>Score band</strong><span>{candidate.structural_score_band}</span></div>
          {candidate.precursor_compatibility_policy_definition_id && <div><strong>Compatibility policy</strong><span>{candidate.precursor_compatibility_policy_definition_id}</span></div>}
          {candidate.strategic_complexity && <div><strong>Strategic-complexity policy</strong><span>{candidate.strategic_complexity.definition_id}</span></div>}
          {candidate.strategic_reserve_selected && <div><strong>Strategic reserve</strong><span>Retained as a bounded scaffold-level alternative</span></div>}
          {(candidate.precursor_compatibility_band_penalty ?? 0) > 0 && <div><strong>Compatibility action</strong><span>{displayName(candidate.precursor_compatibility_disposition ?? 'demote')} · band +{candidate.precursor_compatibility_band_penalty}</span></div>}
          {candidate.hierarchical_ranking_definition_id && <div><strong>Hierarchical policy</strong><span>{candidate.hierarchical_ranking_definition_id}</span></div>}
          {candidate.hierarchical_rank > 0 && <div><strong>Hierarchical rerank</strong><span>{candidate.pre_hierarchical_rank} → {candidate.hierarchical_rank}</span></div>}
          {candidate.hierarchical_site_rank > 0 && <div><strong>Reaction site rank / score</strong><span>{candidate.hierarchical_site_rank} / {candidate.hierarchical_site_score.toFixed(3)}</span></div>}
          {candidate.hierarchical_synthon_rank > 0 && <div><strong>Synthon rank / score</strong><span>{candidate.hierarchical_synthon_rank} / {candidate.hierarchical_synthon_score.toFixed(3)}</span></div>}
          {candidate.hierarchical_realization_rank > 0 && <div><strong>Precursor choice rank / score</strong><span>{candidate.hierarchical_realization_rank} / {candidate.hierarchical_realization_score.toFixed(3)}</span></div>}
          {candidate.completion_group_id && <div><strong>Completion group</strong><span>{candidate.completion_group_id}</span></div>}
          {candidate.completion_group_id && <div><strong>Completion prior</strong><span>{candidate.completion_prior_probability == null ? 'Unavailable' : candidate.completion_prior_probability.toFixed(3)} ({displayName(candidate.completion_prior_backoff_level)}, {candidate.completion_prior_independent_support}/{candidate.completion_prior_total_support} support)</span></div>}
          {candidate.precursor_realism_score != null && <div><strong>Realism rerank</strong><span>{candidate.pre_realism_rank} → {candidate.precursor_realism_rank}</span></div>}
          {candidate.precursor_realism_aggregation && <div><strong>Weakest precursor</strong><span>{candidate.precursor_realism_aggregation.weakest_component_score.toFixed(3)}</span></div>}
          {candidate.precursor_realism_aggregation && <div><strong>Known substantial component bonus</strong><span>+{candidate.precursor_realism_aggregation.known_substantial_component_bonus.toFixed(3)}</span></div>}
          {candidate.precursor_realism_score != null && <div><strong>Realism band penalty</strong><span>+{candidate.precursor_realism_band_penalty}</span></div>}
          {(candidate.precursor_realism_score != null || (candidate.precursor_compatibility_band_penalty ?? 0) > 0) && <div><strong>Effective band</strong><span>{candidate.effective_structural_score_band}</span></div>}
        </div>
        {(candidate.precursor_realism_assessments ?? []).map((assessment) => (
          <dl className="detail-list" key={assessment.canonical_smiles}>
            <div><dt>Precursor</dt><dd className="mono-value">{assessment.canonical_smiles}</dd></div>
            <div><dt>Realism tier</dt><dd>{displayName(assessment.evidence_tier)}</dd></div>
            <div><dt>Molecular weight</dt><dd>{assessment.molecular_weight.toFixed(2)} Da</dd></div>
            <div><dt>MW penalty</dt><dd>−{assessment.molecular_weight_penalty.toFixed(3)}</dd></div>
            <div><dt>Evidence</dt><dd>{[
              assessment.evidence.buyable && 'buyable',
              assessment.evidence.in_compound_registry && 'registry',
              assessment.evidence.in_literature && 'literature',
            ].filter(Boolean).join(', ') || 'none'}</dd></div>
          </dl>
        ))}
      </details>
      <details className="trace-panel machine-code-panel">
        <summary>Operator identity</summary>
        <dl className="detail-list">
          <div><dt>Operator</dt><dd className="mono-value">{candidate.operator_id || 'Unavailable'}</dd></div>
          <div><dt>Realization</dt><dd className="mono-value">{candidate.realization_id || 'Unavailable'}</dd></div>
          <div><dt>Site</dt><dd className="mono-value">{candidate.disconnection_site_key || 'Unavailable'}</dd></div>
          <div><dt>Synthon</dt><dd className="mono-value">{candidate.synthon_signature || 'Unavailable'}</dd></div>
        </dl>
      </details>
      <MessageList title="Scope and condition cautions" values={combinedCautions} tone="caution" />
    </article>
  )
}

export function RetrosynthesisResults({ result }: { result: RetrosynthesisResult }) {
  const [selected, setSelected] = useState(0)
  const [realization, setRealization] = useState(0)
  const resultKey = `${result.target_smiles}:${result.strategies.map(strategy => strategy.strategy_id).join('|')}`
  useEffect(() => { setSelected(0); setRealization(0) }, [resultKey])
  const strategy = result.strategies[selected]
  const variants = strategy ? [strategy.representative, ...strategy.alternate_realizations] : []
  const active = variants[realization] ?? variants[0]
  return (
    <section className="results-card">
      <div className="results-summary">
        <div><span className="eyebrow">RETROSYNTHESIS RESULT</span><h2>{result.strategy_count} validated {result.strategy_count === 1 ? 'strategy' : 'strategies'}</h2></div>
        <div className="metric-strip">
          <div><strong>{result.returned_realization_count}</strong><span>precursor choices</span></div>
          <div><strong>{result.library_operator_count}</strong><span>operators</span></div>
          <div><strong>{result.library_template_count}</strong><span>templates</span></div>
          <div><strong>{result.strategic_candidate_count}</strong><span>strategic</span></div>
          <div><strong>{(result.forward_validity_counts.structurally_supported ?? 0) + (result.forward_validity_counts.structurally_supported_with_competition ?? 0)}</strong><span>forward supported</span></div>
        </div>
      </div>
      {!result.valid && <div className="alert error">{displayName(result.error ?? 'No retrosynthesis candidates')}</div>}
      <details className="trace-panel">
        <summary>Search coverage{result.search_diagnostics.budget_limited ? ' — budget limited' : ''}</summary>
        <dl className="detail-list">
          <div><dt>Strategies found / requested</dt><dd>{result.strategy_count} / {result.requested_strategy_count}</dd></div>
          <div><dt>Operator tiers explored</dt><dd>{result.search_diagnostics.levels_attempted.join(' → ')} (L2 specific, L1 broader, L0 broadest)</dd></div>
          <div><dt>Validation attempts</dt><dd>{result.search_diagnostics.validation_attempt_count}</dd></div>
          <div><dt>Operator/site groups considered</dt><dd>{Object.values(result.search_diagnostics.level_diagnostics).reduce((sum, counts) => sum + (counts.provisional_site_group_count ?? 0), 0)}</dd></div>
          <div><dt>Incomplete strategy identities</dt><dd>{result.search_diagnostics.incomplete_strategy_identity_count} proposals retained for review</dd></div>
          <div><dt>Limits per tier</dt><dd>{result.search_diagnostics.max_templates_per_level} templates; {result.search_diagnostics.max_validations_per_level} validations</dd></div>
        </dl>
        <div className="table-scroll"><table>
          <thead><tr><th>Tier</th><th>Applicable templates</th><th>Generated</th><th>Validated</th><th>Accepted</th><th>Skipped by budget</th><th>Invalid / unresolved / conflicting</th></tr></thead>
          <tbody>{Object.entries(result.search_diagnostics.level_diagnostics).map(([level, counts]) => (
            <tr key={level}><td>{level}</td><td>{counts.product_query_match_count}</td><td>{counts.generated_precursor_count}</td><td>{counts.validation_attempt_count}</td><td>{counts.valid_candidate_count}</td><td>{counts.template_budget_excluded_count} templates / {counts.validation_budget_excluded_count} proposals</td><td>{counts.invalid_forward_count} / {counts.unresolved_identity_count} / {counts.operator_mismatch_count}</td></tr>
          ))}</tbody>
        </table></div>
        <p>Counts describe this bounded search. No result does not establish that a synthesis is impossible.</p>
      </details>
      {result.unresolved_candidates.length > 0 && <details className="trace-panel">
        <summary>Unresolved strategy identities ({result.unresolved_candidates.length})</summary>
        <p>These proposals passed the signature check but could not receive a complete strategy identity. They are retained for review and are excluded from ranked strategies.</p>
        {result.unresolved_candidates.map(candidate => <ReactionImage key={`${candidate.template_id}:${candidate.precursor_smiles}`} smiles={candidate.proposed_reaction_smiles} label="Proposal with incomplete strategy identity" compact />)}
      </details>}
      {result.strategies.length === 0 && <MessageList title="Scope and cautions" values={result.warnings} tone="caution" />}
      {result.strategies.length > 0 && (
        <div className="results-layout">
          <div className="table-scroll">
            <table>
              <thead><tr><th>Strategy</th><th>Choices</th><th>Score</th><th>Strategic</th>{result.precursor_realism_enabled && <th>Realism</th>}<th>Forward audit</th><th>Level</th><th>Transformation</th><th>Conditions</th></tr></thead>
              <tbody>
                {result.strategies.map((item, index) => {
                  const candidate = item.representative
                  return (
                  <tr key={item.strategy_id} className={selected === index ? 'selected' : ''} onClick={() => { setSelected(index); setRealization(0) }}>
                    <td><strong>{item.strategy_rank}</strong></td>
                    <td>{item.returned_realization_count}</td>
                    <td>{candidate.score.toFixed(3)}</td>
                    <td>{(100 * candidate.strategic_complexity_score).toFixed(1)} · {displayName(candidate.strategic_class)}</td>
                    {result.precursor_realism_enabled && <td>{candidate.precursor_realism_score?.toFixed(3) ?? '—'}</td>}
                    <td>{candidate.forward_assessment ? displayName(candidate.forward_assessment.validity) : 'Not evaluated'}</td>
                    <td>{candidate.abstraction_level}</td>
                    <td>{displayName(candidate.transformation_kind ?? 'graph operator')}</td>
                    <td>{candidate.condition_evidence?.recommendations?.[0] ? compactRecipeSummary(candidate.condition_evidence.recommendations[0].resolved_recipe) : 'No compatible conditions'}</td>
                  </tr>
                  )
                })}
              </tbody>
            </table>
          </div>
          {active && <div className="strategy-details">
            <label className="strategy-choice">Precursor choice
              <select aria-label="Precursor choice" value={realization} onChange={event => setRealization(Number(event.target.value))}>
                {variants.map((candidate, index) => <option key={`${candidate.template_id}:${candidate.precursor_smiles}`} value={index}>{index + 1}. {candidate.precursor_smiles}</option>)}
              </select>
            </label>
            <p className="strategy-choice-count">Showing {variants.length} of {strategy.total_realization_count} distinct precursor choices found for this strategy.</p>
            <RetrosynthesisDetails candidate={active} libraryMode={result.library_mode} scopeWarnings={result.warnings} strategyRank={strategy.strategy_rank} />
          </div>}
        </div>
      )}
    </section>
  )
}

function ForwardProductDetails({
  candidate,
}: {
  candidate: ForwardProductCandidate
}) {
  const alternativeCount = candidate.alternative_pathway_ids.length
  return (
    <article className="result-detail">
      <div className="detail-title-row">
        <div>
          <span className="eyebrow">PREDICTED PRODUCT</span>
          <h3>Rank {candidate.rank} · {candidate.abstraction_level}</h3>
          <p className="mono-value">{candidate.product_smiles}</p>
        </div>
        <div className="score-orbit"><strong>{candidate.score.toFixed(3)}</strong><span>score</span></div>
      </div>
      <ReactionImage smiles={candidate.reaction_smiles} label={`Forward product rank ${candidate.rank}`} />
      <dl className="detail-list">
        <div><dt>Reverse round trip</dt><dd>{candidate.reverse_round_trip ? 'Passed' : 'Failed'}</dd></div>
        <div><dt>Observed edit agreement</dt><dd>{candidate.operator_edit_agreement ? 'Passed' : 'Failed'}</dd></div>
        <div><dt>Independent references</dt><dd>{candidate.independent_reference_support}</dd></div>
        <div><dt>Observation support</dt><dd>{candidate.observation_support}</dd></div>
        <div><dt>Alternative pathways</dt><dd>{alternativeCount}</dd></div>
        <div><dt>Structural score band</dt><dd>{candidate.structural_score_band}</dd></div>
        <div><dt>Condition compatibility</dt><dd>{candidate.recipe_evidence.evaluated ? `${candidate.recipe_evidence.compatible ? 'Compatible' : 'Conflict'}${candidate.recipe_evidence.score == null ? '' : ` · ${candidate.recipe_evidence.score.toFixed(3)}`}` : 'Not evaluated'}</dd></div>
        <div><dt>Condition-profile adjustment</dt><dd>{candidate.condition_profile_evidence.evaluated ? `${candidate.condition_profile_evidence.score_adjustment >= 0 ? '+' : ''}${candidate.condition_profile_evidence.score_adjustment.toFixed(3)}` : 'Not applied'}</dd></div>
        <div><dt>Participating components</dt><dd>{candidate.participating_component_indices.map((value) => value + 1).join(', ')}</dd></div>
        <div><dt>Stoichiometric input</dt><dd>{candidate.reactant_stoichiometry.map(([index, count]) => `component ${index + 1} × ${count}`).join(' · ')}</dd></div>
        <div><dt>Self-reaction assumption</dt><dd>{candidate.uses_virtual_copies ? 'Yes — multiple equivalents assumed' : 'No'}</dd></div>
      </dl>
      <details className="trace-panel" open>
        <summary>Ranking evidence</summary>
        <dl className="detail-list">
          {Object.entries(candidate.score_components).map(([name, value]) => (
            <div key={name}><dt>{displayName(name)}</dt><dd>{value.toFixed(3)}</dd></div>
          ))}
        </dl>
      </details>
      {candidate.condition_profile_evidence.evaluated && (
        <details className="trace-panel" open>
          <summary>Condition-profile evidence</summary>
          <dl className="detail-list">
            <div><dt>Strategy</dt><dd>{displayName(candidate.condition_profile_evidence.profile.strategy)}</dd></div>
            <div><dt>Catalyst family</dt><dd>{displayName(candidate.condition_profile_evidence.profile.catalyst_family)}</dd></div>
            <div><dt>Redox environment</dt><dd>{displayName(candidate.condition_profile_evidence.profile.redox_mode)}</dd></div>
            <div><dt>Medium</dt><dd>{displayName(candidate.condition_profile_evidence.profile.medium)}</dd></div>
            <div><dt>Matched rules</dt><dd>{candidate.condition_profile_evidence.matched_rules.map(displayName).join(' · ') || 'No structure-only ranking rule'}</dd></div>
            <div><dt>Score adjustment</dt><dd>{candidate.condition_profile_evidence.score_adjustment >= 0 ? '+' : ''}{candidate.condition_profile_evidence.score_adjustment.toFixed(3)}</dd></div>
          </dl>
        </details>
      )}
      <details className="trace-panel">
        <summary>Graph and operator trace</summary>
        <dl className="detail-list">
          <div><dt>Operator</dt><dd className="mono-value">{candidate.operator_id}</dd></div>
          <div><dt>Forward operator</dt><dd className="mono-value">{candidate.forward_operator_id}</dd></div>
          <div><dt>Realization</dt><dd className="mono-value">{candidate.realization_id || 'Unavailable'}</dd></div>
          <div><dt>Template</dt><dd className="mono-value">{candidate.template_id}</dd></div>
          <div><dt>Reaction signature</dt><dd className="mono-value">{candidate.reaction_signature_id || 'Unavailable'}</dd></div>
          <div><dt>Observed edits</dt><dd className="mono-value">{candidate.observed_edit_tokens.join(' · ') || 'Unavailable'}</dd></div>
          <div><dt>Atom correspondence</dt><dd>{candidate.atom_correspondence.length} product atoms traced to precursors</dd></div>
        </dl>
      </details>
      {alternativeCount > 0 && (
        <details className="trace-panel">
          <summary>Alternative pathways ({alternativeCount})</summary>
          <dl className="detail-list">
            <div><dt>Operators</dt><dd className="mono-value">{candidate.alternative_operator_ids.join(' · ') || 'Same operator, different assignment'}</dd></div>
            <div><dt>Templates</dt><dd className="mono-value">{candidate.alternative_template_ids.join(' · ') || 'Same template'}</dd></div>
          </dl>
        </details>
      )}
      <MessageList title="Condition cautions" values={[...candidate.recipe_evidence.hard_conflicts, ...candidate.recipe_evidence.cautions]} tone="caution" />
      <MessageList title="Condition-profile cautions" values={candidate.condition_profile_evidence.cautions} tone="caution" />
      <MessageList title="Prediction warnings" values={candidate.warnings} tone="caution" />
    </article>
  )
}

export function ForwardSynthesisResults({ result }: { result: ForwardSynthesisResult }) {
  const [selected, setSelected] = useState(0)
  useEffect(() => setSelected(0), [result])
  const active = result.prediction.candidates[selected]
  const diagnostics = result.prediction.diagnostics
  const assessment = result.assessment
  return (
    <section className="results-card">
      <div className="results-summary">
        <div>
          <span className="eyebrow">{assessment ? 'FORWARD ROUTE AUDIT' : 'FORWARD SYNTHESIS'}</span>
          <h2>{result.prediction.candidates.length} possible product{result.prediction.candidates.length === 1 ? '' : 's'}</h2>
        </div>
        <div className="metric-strip">
          <div><strong>{diagnostics.unique_product_count}</strong><span>products</span></div>
          <div><strong>{diagnostics.valid_pathway_count}</strong><span>pathways</span></div>
          <div><strong>{diagnostics.self_reaction_pathway_count}</strong><span>self pathways</span></div>
          <div><strong>{diagnostics.condition_profile_conflict_count}</strong><span>conditions excluded</span></div>
          <div><strong>{diagnostics.applied_operator_count}</strong><span>operators applied</span></div>
        </div>
      </div>
      {assessment && (
        <div className={`alert ${assessment.disposition === 'clear' ? '' : 'caution'}`}>
          <strong>{displayName(assessment.disposition)} route-step assessment.</strong>{' '}
          Intended product: {displayName(assessment.intended_match)}
          {assessment.intended_product_rank != null && ` at blind rank ${assessment.intended_product_rank}`}.
          {' '}Targeted replay: {displayName(assessment.targeted_replay_status)}.
          {assessment.best_competitor_product && <> Best competitor: <code>{assessment.best_competitor_product}</code>.</>}
          {assessment.score_margin != null && <> Score margin: {assessment.score_margin.toFixed(3)}.</>}
        </div>
      )}
      {!result.valid && <div className="alert error">{displayName(result.prediction.error ?? result.prediction.status)}</div>}
      <MessageList title="Assessment warnings" values={assessment?.warnings ?? []} tone="caution" />
      {result.prediction.candidates.length === 0 && <MessageList title="Scope and cautions" values={result.prediction.warnings} tone="caution" />}
      {result.prediction.candidates.length > 0 && (
        <div className="results-layout">
          <div className="table-scroll">
            <table>
              <thead><tr><th>Rank</th><th>Score</th><th>Product</th><th>Level</th><th>Support</th><th>Pathways</th><th>Conditions</th></tr></thead>
              <tbody>
                {result.prediction.candidates.map((candidate, index) => (
                  <tr key={candidate.pathway_id} className={selected === index ? 'selected' : ''} onClick={() => setSelected(index)}>
                    <td><strong>{candidate.rank}</strong></td>
                    <td>{candidate.score.toFixed(3)}</td>
                    <td className="mono-value">{candidate.product_smiles}</td>
                    <td>{candidate.abstraction_level}</td>
                    <td>{candidate.independent_reference_support}</td>
                    <td>{1 + candidate.alternative_pathway_ids.length}</td>
                    <td>{candidate.recipe_evidence.evaluated ? (candidate.recipe_evidence.compatible ? 'Compatible' : 'Conflict') : 'Not supplied'}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          {active && <ForwardProductDetails candidate={active} />}
        </div>
      )}
      {result.prediction.competition_groups.length > 0 && (
        <details className="trace-panel">
          <summary>Competing pathway groups ({result.prediction.competition_groups.length})</summary>
          <div className="table-scroll">
            <table>
              <thead><tr><th>Level</th><th>Candidate ranks</th><th>Products</th><th>Operators</th></tr></thead>
              <tbody>{result.prediction.competition_groups.map((group) => (
                <tr key={`${group.competition_level}:${group.group_key}`}>
                  <td>{displayName(group.competition_level)}</td>
                  <td>{group.candidate_ranks.join(', ')}</td>
                  <td>{group.product_smiles.length}</td>
                  <td>{group.operator_ids.length}</td>
                </tr>
              ))}</tbody>
            </table>
          </div>
        </details>
      )}
      <MessageList title="Prediction scope" values={result.prediction.warnings} tone="caution" />
    </section>
  )
}

function CoupledStrategyDetails({ action, libraryMode }: { action: CoupledStrategyAction; libraryMode: 'full' | 'compact' }) {
  return (
    <article className="result-detail coupled-strategy-detail">
      <div className="detail-title-row">
        <div>
          <span className="eyebrow">EXPERIMENTAL LOGICAL STRATEGY</span>
          <h3>Two related physical reactions</h3>
          <p>{displayName(action.relationship_class)} · both steps passed operator-level forward validation.</p>
        </div>
        <div className="score-orbit"><strong>{action.score.toFixed(3)}</strong><span>score</span></div>
      </div>

      <dl className="detail-list">
        <div><dt>Planning cost</dt><dd>1 logical action · {action.physical_step_count} physical steps</dd></div>
        <div><dt>Target-site dependency</dt><dd>{displayName(action.dependency?.status ?? 'not_assessed')} · {displayName(action.dependency?.dependency_class ?? 'unresolved')}</dd></div>
        <div><dt>Conditions / one-pot execution</dt><dd>{displayName(action.condition_compatibility_status ?? 'not_assessed')} / {displayName(action.one_pot_status ?? 'not_assessed')}</dd></div>
        <div><dt>Target</dt><dd className="mono-value">{action.second_reaction_smiles.split('>>').at(-1) ?? '—'}</dd></div>
        <div><dt>Intermediate</dt><dd className="mono-value">{action.intermediate_smiles}</dd></div>
        <div><dt>Terminal precursors</dt><dd className="mono-value">{action.terminal_precursor_smiles}</dd></div>
        <div><dt>Training support</dt><dd>{action.training_patent_count} patents · {action.training_occurrence_count} route occurrences</dd></div>
      </dl>

      <section className="route-step-list" aria-label="Coupled strategy physical reactions">
        <article className="route-step-card">
          <div className="route-step-heading"><div><span>Physical step 1</span><strong>Build the intermediate</strong></div><small>{displayName(action.first_forward_validation_status)}</small></div>
          <ReactionImage smiles={action.first_reaction_smiles} label="Coupled strategy physical step 1" compact />
          <StepReportedExperiments reaction={action.first_reaction_smiles} libraryMode={libraryMode} />
          <dl className="detail-list"><div><dt>Operator</dt><dd className="mono-value">{action.first_operator_id}</dd></div></dl>
        </article>
        <article className="route-step-card">
          <div className="route-step-heading"><div><span>Physical step 2</span><strong>Convert the intermediate to the target</strong></div><small>{displayName(action.second_forward_validation_status)}</small></div>
          <ReactionImage smiles={action.second_reaction_smiles} label="Coupled strategy physical step 2" compact />
          <StepReportedExperiments reaction={action.second_reaction_smiles} libraryMode={libraryMode} />
          <dl className="detail-list"><div><dt>Operator</dt><dd className="mono-value">{action.second_operator_id}</dd></div></dl>
        </article>
      </section>

      <details className="trace-panel">
        <summary>Strategy evidence</summary>
        <dl className="detail-list">
          {(action.physical_steps ?? []).map(step => (
            <div key={step.forward_step_number}><dt>Step {step.forward_step_number} precedents</dt><dd>{step.precedent_reaction_ids.join(', ') || 'None retained'} · precursor compatibility: {displayName(step.precursor_compatibility_disposition)} · reaction compatibility: {displayName(step.reaction_compatibility_disposition)}</dd></div>
          ))}
          <div><dt>Strategy ID</dt><dd className="mono-value">{action.strategy_id}</dd></div>
          <div><dt>V2 review labels</dt><dd>{Object.entries(action.v2_dependency_counts).map(([name, count]) => `${displayName(name)} (${count})`).join(' · ') || 'None'}</dd></div>
        </dl>
      </details>
    </article>
  )
}

export function CoupledStrategyResults({ result, libraryMode }: { result: CoupledStrategyRetrosynthesisResult; libraryMode: 'full' | 'compact' }) {
  const [selected, setSelected] = useState(0)
  useEffect(() => setSelected(0), [result])
  const active = result.actions[selected]
  const diagnostics = result.diagnostics
  return (
    <section className="results-card">
      <div className="results-summary">
        <div><span className="eyebrow">EXPERIMENTAL COMPOSITE TWO-STEP SEARCH</span><h2>{result.actions.length} composite strateg{result.actions.length === 1 ? 'y' : 'ies'}</h2></div>
        <div className="metric-strip">
          <div><strong>{result.actions.length}</strong><span>strategies</span></div>
          <div><strong>{result.one_step_fallbacks.length}</strong><span>fallbacks</span></div>
          <div><strong>{diagnostics.capable_strategy_count}/{diagnostics.strategy_count}</strong><span>pairs available</span></div>
          <div><strong>{diagnostics.first_step_validation_attempt_count + diagnostics.second_step_validation_attempt_count}</strong><span>pair validations</span></div>
          <div><strong>{result.search_elapsed_seconds.toFixed(1)}s</strong><span>search time</span></div>
        </div>
      </div>
      <div className="alert caution"><strong>Experimental strategy prior.</strong> The operator pair is learned from related route steps; review site selectivity, intermediate stability, and condition compatibility before use.</div>
      {(result.dependency_reviews ?? []).length > 0 && (
        <details className="trace-panel"><summary>Dependency review: {result.diagnostics.dependency_rejected_count} pairs withheld</summary>
          <ul>{result.dependency_reviews.map((review, index) => (
            <li key={`${review.strategy_id}:${index}`}>{review.intermediate_smiles}: {displayName(review.dependency.status)} · {displayName(review.dependency.relationship_class)}</li>
          ))}</ul>
        </details>
      )}
      {!result.valid && <div className="alert error">{displayName(result.error ?? 'No coupled strategy results')}</div>}
      {result.actions.length > 0 && (
        <div className="results-layout multistep-results-layout">
          <div className="table-scroll">
            <table>
              <thead><tr><th>Rank</th><th>Score</th><th>Relationship</th><th>Intermediate</th><th>Terminal precursors</th><th>Patent support</th></tr></thead>
              <tbody>{result.actions.map((action, index) => (
                <tr key={`${action.strategy_id}:${action.intermediate_smiles}:${action.terminal_precursor_smiles}`} className={selected === index ? 'selected' : ''} onClick={() => setSelected(index)}>
                  <td><strong>{action.rank}</strong></td>
                  <td>{action.score.toFixed(3)}</td>
                  <td>{displayName(action.relationship_class)}</td>
                  <td className="mono-value">{action.intermediate_smiles}</td>
                  <td className="mono-value">{action.terminal_precursor_smiles}</td>
                  <td>{action.training_patent_count}</td>
                </tr>
              ))}</tbody>
            </table>
          </div>
          {active && <CoupledStrategyDetails action={active} libraryMode={libraryMode} />}
        </div>
      )}
      <details className="trace-panel" open={result.actions.length === 0}>
        <summary>Ordinary one-step fallbacks ({result.one_step_fallbacks.length})</summary>
        {result.one_step_fallbacks.length > 0 ? (
          <div className="table-scroll"><table><thead><tr><th>Rank</th><th>Score</th><th>Level</th><th>Precursors</th><th>Validation</th></tr></thead><tbody>{result.one_step_fallbacks.map((fallback) => (
            <tr key={`${fallback.rank}:${fallback.operator_id}:${fallback.precursor_smiles}`}><td>{fallback.rank}</td><td>{fallback.score.toFixed(3)}</td><td>{fallback.abstraction_level}</td><td className="mono-value">{fallback.precursor_smiles}</td><td>{displayName(fallback.forward_validation_status)}
              <ProposalExperiments reaction={fallback.proposed_reaction_smiles} libraryMode={libraryMode} /></td></tr>
          ))}</tbody></table></div>
        ) : <p className="retrosynthesis-empty-evidence">No ordinary one-step fallback was generated within the bounded search.</p>}
      </details>
      <MessageList title="Experimental scope" values={result.warnings} tone="caution" />
    </section>
  )
}

function MultistepRouteDetails({
  route,
  libraryMode,
}: {
  route: MultistepRetrosynthesisRoute
  libraryMode: 'full' | 'compact'
}) {
  const purchaseCount = route.leaves.filter(leaf => leaf.terminal_evidence === 'supplier_purchase_required').length
  return (
    <article className="result-detail multistep-route-detail">
      <div className="detail-title-row">
        <div>
          <span className="eyebrow">{route.solved ? (purchaseCount ? 'PURCHASE REQUIRED' : 'SOLVED ROUTE') : 'PARTIAL ROUTE'}</span>
          <h3>{route.reaction_count} reaction{route.reaction_count === 1 ? '' : 's'} · depth {route.maximum_depth}</h3>
          <p>{purchaseCount > 0
            ? `Confirm supplier availability for ${purchaseCount} starting material${purchaseCount === 1 ? '' : 's'}.`
            : route.solved ? 'Every leaf satisfies the configured terminal rule.' : 'At least one branch remains unresolved within the search limits.'}</p>
        </div>
        <div className="score-orbit"><strong>{route.route_cost.toFixed(3)}</strong><span>cost</span></div>
      </div>

      <dl className="detail-list">
        <div><dt>Strategic steps</dt><dd>{route.evidence_summary.strategic_step_count}/{route.evidence_summary.strategic_complexity_assessed_step_count}</dd></div>
        <div><dt>Tactical steps</dt><dd>{route.evidence_summary.tactical_step_count}</dd></div>
        <div><dt>Mean strategic reduction</dt><dd>{route.evidence_summary.mean_strategic_complexity_reduction_score == null ? '—' : `${(100 * route.evidence_summary.mean_strategic_complexity_reduction_score).toFixed(1)}/100`}</dd></div>
        <div><dt>Target → frontier reduction</dt><dd>{route.evidence_summary.target_to_frontier_complexity_reduction_fraction == null ? '—' : `${(100 * route.evidence_summary.target_to_frontier_complexity_reduction_fraction).toFixed(1)}%`}</dd></div>
      </dl>

      <section className="route-step-list" aria-label="Retrosynthetic route steps">
        {route.steps.map((step, index) => (
          <article className="route-step-card" key={step.step_id}>
            <div className="route-step-heading">
              <div><span>Step {index + 1} · depth {step.depth}</span><strong>{displayName(step.candidate.transformation_kind ?? 'graph operator')}</strong></div>
              <small>{step.candidate.abstraction_level} · score {step.candidate.score.toFixed(3)}</small>
            </div>
            <ReactionImage smiles={step.candidate.proposed_reaction_smiles} label={`Route reaction ${index + 1}`} compact />
            <StepReportedExperiments reaction={step.candidate.proposed_reaction_smiles} libraryMode={libraryMode} />
            <StepEvidence reaction={step.candidate.condition_query_reaction_smiles || step.candidate.proposed_reaction_smiles} libraryMode={libraryMode} />
            <ForwardValidityAudit audit={step.forward_assessment} />
            <MessageList
              title="Strong intramolecular compatibility warning"
              values={(step.candidate.precursor_compatibility_assessments ?? []).map((assessment) => assessment.message)}
              tone="caution"
            />
            <dl className="detail-list">
              <div><dt>Precursors</dt><dd>{step.precursor_smiles.join(' · ')}</dd></div>
              <div><dt>Step cost</dt><dd>{step.step_cost.toFixed(3)} · {Object.entries(step.step_cost_components).filter(([, value]) => value > 0).map(([name, value]) => `${displayName(name)} ${value.toFixed(3)}`).join(' · ')}</dd></div>
              <div><dt>Signature sanity check</dt><dd>{displayName(step.candidate.forward_validation_status)}</dd></div>
              <div><dt>Independent support</dt><dd>{step.candidate.independent_reference_support}</dd></div>
              {step.candidate.precursor_realism_score != null && <div><dt>Precursor realism</dt><dd>{step.candidate.precursor_realism_score.toFixed(3)} · band +{step.candidate.precursor_realism_band_penalty}</dd></div>}
              <div><dt>Strategic reduction</dt><dd>{(100 * step.candidate.strategic_complexity_score).toFixed(1)}/100 · {displayName(step.candidate.strategic_class)}</dd></div>
              {(step.candidate.precursor_compatibility_band_penalty ?? 0) > 0 && <div><dt>Compatibility audit</dt><dd>{displayName(step.candidate.precursor_compatibility_disposition ?? 'warn')} · band +{step.candidate.precursor_compatibility_band_penalty}</dd></div>}
              <div><dt>Condition availability</dt><dd>{step.condition_evidence
                ? `${displayName(step.condition_evidence.status)} · ${step.condition_evidence.compatible_candidate_count} compatible precedents`
                : 'Not assessed'}</dd></div>
              <div><dt>Operator</dt><dd className="mono-value">{step.candidate.operator_id}</dd></div>
            </dl>
            {(step.candidate.precursor_compatibility_assessments ?? []).length > 0 && (
              <details className="trace-panel">
                <summary>Compatibility audit trace</summary>
                {(step.candidate.precursor_compatibility_assessments ?? []).map((assessment) => (
                  <dl className="detail-list" key={assessment.assessment_id}>
                    <div><dt>Rule</dt><dd className="mono-value">{assessment.rule_id}</dd></div>
                    <div><dt>Component</dt><dd className="mono-value">{assessment.component_smiles}</dd></div>
                    <div><dt>Reactive pair</dt><dd>{assessment.left_site.chemist_label} + {assessment.right_site.chemist_label}</dd></div>
                    <div><dt>Warning</dt><dd>{displayName(assessment.warning_strength)} · same molecular component</dd></div>
                  </dl>
                ))}
              </details>
            )}
            {(step.candidate.precursor_realism_assessments ?? []).length > 0 && (
              <details className="trace-panel">
                <summary>Precursor realism trace</summary>
                {(step.candidate.precursor_realism_assessments ?? []).map((assessment) => (
                  <dl className="detail-list" key={assessment.canonical_smiles}>
                    <div><dt>Precursor</dt><dd className="mono-value">{assessment.canonical_smiles}</dd></div>
                    <div><dt>Tier / score</dt><dd>{displayName(assessment.evidence_tier)} · {assessment.score.toFixed(3)}</dd></div>
                    <div><dt>Evidence</dt><dd>{[assessment.evidence.buyable && 'buyable', assessment.evidence.in_compound_registry && 'registry', assessment.evidence.in_literature && 'literature'].filter(Boolean).join(' · ') || 'none'}</dd></div>
                  </dl>
                ))}
              </details>
            )}
            {step.condition_evidence && (
              <details className="trace-panel retrosynthesis-conditions" open>
                <summary>Recommended conditions ({step.condition_evidence.recommendations.length})</summary>
                {step.condition_evidence.recommendations.length > 0 ? (
                  <div className="retrosynthesis-condition-list">
                    {step.condition_evidence.recommendations.map((recommendation) => (
                      <article key={recommendation.recipe_id}>
                        <div className="retrosynthesis-condition-heading">
                          <div><strong>Recipe rank {recommendation.rank}</strong><span>{compactRecipeSummary(recommendation.resolved_recipe)}</span></div>
                          <small>Score {recommendation.score.toFixed(3)}</small>
                        </div>
                        <Conditions recipe={recommendation.resolved_recipe} />
                        <ConditionPrecedents precedents={recommendation.condition_precedents ?? []} />
                        {recommendation.condition_precedents == null && (
                          <>
                            <ReferenceRecords records={recommendation.precedent_references ?? []} />
                            <ExperimentalDetails details={recommendation.precedent_experimental_details ?? []} />
                          </>
                        )}
                      </article>
                    ))}
                  </div>
                ) : <p className="retrosynthesis-empty-evidence">No compatible condition recipe was found for this reaction.</p>}
                <MessageList title="Condition cautions" values={step.condition_evidence.warnings} tone="caution" />
              </details>
            )}
          </article>
        ))}
      </section>

      <section className="route-leaf-section">
        <h4>Starting-material leaves</h4>
        <div className="route-leaf-grid">
          {route.leaves.map((leaf, index) => (
            <article className={leaf.terminal ? 'route-leaf terminal' : 'route-leaf unresolved'} key={`${leaf.canonical_smiles}:${leaf.depth}:${index}`}>
              <div className="route-leaf-heading">
                <strong>{leaf.canonical_smiles}</strong>
                <span>{leaf.terminal_evidence === 'common_commercial_registry' ? 'Common commercial'
                  : leaf.terminal_evidence === 'local_stock_list' ? 'Local list'
                  : leaf.terminal_evidence === 'supplier_purchase_required' ? 'Purchase required'
                  : leaf.terminal ? 'Terminal' : 'Unresolved'}</span>
              </div>
              <small>MW {leaf.molecular_weight == null ? '—' : leaf.molecular_weight.toFixed(2)} · depth {leaf.depth}</small>
              {leaf.stock_check
                ? <StockEvidence stock={leaf.stock_check} />
                : <p>{displayName(leaf.terminal_evidence)} · {displayName(leaf.catalog_role_status)}</p>}
              {leaf.unresolved_reason && <p>{displayName(leaf.unresolved_reason)}</p>}
              {(leaf.literature_match?.source_records ?? []).map((record, recordIndex) => (
                <div className="route-leaf-source" key={`${record.supplier_record_id ?? record.reaction_id ?? 'source'}:${recordIndex}`}>
                  {record.supplier && <strong>{record.supplier}</strong>}
                  {record.source_collection && <span>{record.source_collection}</span>}
                  {record.snapshot_date && <small>Snapshot {record.snapshot_date}</small>}
                  {record.supplier_record_id && <small>{record.supplier_record_id}</small>}
                  {record.cas_no && <strong>CAS {record.cas_no}</strong>}
                  {record.citation && <span>{record.citation}</span>}
                  {record.reaction_id && <small>{record.reaction_id}</small>}
                </div>
              ))}
            </article>
          ))}
        </div>
      </section>
      <MessageList title="Route cautions" values={route.warnings} tone="caution" />
    </article>
  )
}

export function MultistepRetrosynthesisResults({ result }: { result: MultistepRetrosynthesisResult }) {
  const [selected, setSelected] = useState(0)
  useEffect(() => setSelected(0), [result])
  const availableRoutes = [...result.routes, ...result.partial_routes]
  const active = availableRoutes[selected]
  return (
    <section className="results-card">
      <div className="results-summary">
        <div><span className="eyebrow">MULTI-STEP RETROSYNTHESIS</span><h2>{result.route_count} solved route{result.route_count === 1 ? '' : 's'}</h2></div>
        <div className="metric-strip">
          <div><strong>{result.route_count}</strong><span>solved</span></div>
          <div><strong>{result.partial_route_count}</strong><span>partial</span></div>
          <div><strong>{result.diagnostics.expanded_states}</strong><span>expanded</span></div>
          <div><strong>{result.diagnostics.validation_attempts}</strong><span>validated</span></div>
          <div><strong>{result.search_elapsed_seconds.toFixed(1)}s</strong><span>search time</span></div>
        </div>
      </div>
      {!result.valid && <div className="alert error">{displayName(result.error ?? 'No solved multistep routes')}</div>}
      {availableRoutes.length === 0 && <MessageList title="Scope and cautions" values={result.warnings} tone="caution" />}
      {availableRoutes.length > 0 && (
        <div className="results-layout multistep-results-layout">
          <div className="table-scroll">
            <table>
              <thead><tr><th>Route</th><th>Status</th><th>Steps</th><th>Depth</th><th>Cost</th><th>Strategic steps</th><th>Frontier reduction</th><th>Realism</th><th>Conditions</th><th>Strong incompat.</th><th>Terminal leaves</th></tr></thead>
              <tbody>
                {availableRoutes.map((route, index) => (
                  <tr key={route.route_id} className={selected === index ? 'selected' : ''} onClick={() => setSelected(index)}>
                    <td><strong>{index + 1}</strong></td>
                    <td>{route.solved ? 'Solved' : 'Partial'}</td>
                    <td>{route.reaction_count}</td>
                    <td>{route.maximum_depth}</td>
                    <td>{route.route_cost.toFixed(3)}</td>
                    <td>{route.evidence_summary.strategic_step_count}/{route.evidence_summary.strategic_complexity_assessed_step_count}</td>
                    <td>{route.evidence_summary.target_to_frontier_complexity_reduction_fraction == null ? '—' : `${(100 * route.evidence_summary.target_to_frontier_complexity_reduction_fraction).toFixed(1)}%`}</td>
                    <td>{route.evidence_summary.weakest_precursor_realism_score == null ? '—' : route.evidence_summary.weakest_precursor_realism_score.toFixed(3)}</td>
                    <td>{route.evidence_summary.condition_supported_step_count}/{route.steps.length} supported · {route.evidence_summary.condition_assessed_step_count} assessed</td>
                    <td>{route.evidence_summary.strong_compatibility_warning_step_count}</td>
                    <td>{route.leaves.filter((leaf) => leaf.terminal).length}/{route.leaves.length}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          {active && <MultistepRouteDetails route={active} libraryMode={result.library_mode} />}
        </div>
      )}
      <MessageList title="Search cautions" values={result.warnings} tone="caution" />
    </section>
  )
}
