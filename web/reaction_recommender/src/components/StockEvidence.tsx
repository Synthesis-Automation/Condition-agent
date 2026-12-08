import type { StockCheck } from '../api/types'

const sourceLabels = {
  local: 'Local stocking list',
  registry: 'Common commercial registry',
  supplier: 'Supplier snapshot',
  literature: 'Literature records',
}

const sourceStatuses = {
  matched: 'Exact match',
  no_match: 'No exact match',
  missing: 'Index missing',
  error: 'Index unreadable',
  not_checked: 'Check skipped',
}

export function stockAvailabilityLabel(status: string) {
  if (status === 'readily_available') return 'Level 1 · Readily available'
  if (status === 'maybe_available') return 'Level 2 · Maybe available'
  if (status === 'verified_stock_match') return 'Match in supplier snapshot'
  if (status === 'invalid_structure') return 'Invalid structure'
  return 'Availability unknown'
}

export function StockEvidence({ stock, checkedAt }: { stock: StockCheck; checkedAt?: string }) {
  return <details className="planner-evidence">
    <summary>{stockAvailabilityLabel(stock.status)}</summary>
    {checkedAt && <small>Checked {new Date(checkedAt).toLocaleString()}</small>}
    {stock.sources.some(source => source.source === 'local' && source.status === 'matched') && <p>Exact match on the local list. Quantity is unspecified.</p>}
    {stock.sources.some(source => source.source === 'registry' && source.status === 'matched') && <p>Commercial availability is assumed for this exact form.</p>}
    {stock.supplier_in_stock && <p>Confirm current availability with the supplier.</p>}
    {stock.reason === 'enhanced_stereo_not_indexed' && <p>The indexes do not represent this enhanced stereochemical form.</p>}
    {stock.sources.map(source => <div className="route-leaf-source" key={source.source}>
      <strong>{sourceLabels[source.source]} · {sourceStatuses[source.status]}</strong>
      {source.error && <small>{source.error}</small>}
      {source.occurrence_count > source.records.length && <small>Showing {source.records.length} of {source.occurrence_count} records</small>}
      {source.records.map((record, index) => <div key={index}>
        {record.material_id && <div>
          <strong>{record.name}</strong> · Material ID {record.material_id}
          {record.cas && <span> · CAS {record.cas}</span>}
          {record.specification && <div>{record.specification}</div>}
          {record.name_status === 'needs_review' && <small>Compound name needs review</small>}
        </div>}
        {record.substance_id && <span>{record.name} · {record.substance_id}</span>}
        {record.supplier && <span>{[record.supplier, record.source_collection, record.supplier_record_id, record.snapshot_date].filter(Boolean).join(' · ')}</span>}
        {record.reaction_id && <span>{[record.cas_no && `CAS ${record.cas_no}`, record.reaction_id, record.citation].filter(Boolean).join(' · ')}</span>}
      </div>)}
    </div>)}
  </details>
}
