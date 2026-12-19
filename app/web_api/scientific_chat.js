"use strict";
const base = '/api/v1/scientific';
const $ = id => document.getElementById(id);
const runningStates = new Set(['queued', 'preparing', 'running']);
let token = '', identity = null, active = null, conversation = null, displayed = '';
let loaded = false, submitting = false, polling = false, pollAgain = false;
let pollTimer = null, navigation = 0, stopping = null, sidebarOpen = false, activityVersion = 0;
const drafts = new Map();
const modelSelect = $('model'), effortSelect = $('reasoning-effort');
const modelPreference = 'scientific-model-settings';
let preferredEffort = '', serverEffort;

function updateThemeButton() {
  const dark = document.documentElement.dataset.theme === 'dark';
  $('theme').textContent = dark ? 'Light mode' : 'Dark mode';
  $('theme').title = dark ? 'Switch to light theme' : 'Switch to dark theme';
  $('theme').setAttribute('aria-label', $('theme').title);
}
$('theme').onclick = () => {
  const theme = document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark';
  document.documentElement.dataset.theme = theme;
  try { localStorage.setItem('scientific-theme', theme); } catch {}
  updateThemeButton();
};
updateThemeButton();
function element(tag, text = '', className = '') {
  const node = document.createElement(tag);
  node.textContent = text;
  if (className) node.className = className;
  return node;
}
function selectOption(value, label) {
  const option = element('option', label);
  option.value = value;
  return option;
}
function modelPreferences() {
  const preferences = {};
  if (modelSelect.value) preferences.model = modelSelect.value;
  if (preferredEffort) preferences.reasoning_effort = preferredEffort;
  return preferences;
}
function modelOverrides() {
  const settings = modelPreferences();
  // The default model may require a different effort from the startup profile.
  if (!settings.model && serverEffort && effortSelect.value && effortSelect.value !== serverEffort) {
    settings.reasoning_effort = effortSelect.value;
  }
  return settings;
}
function configureModels(options, requestedEffort) {
  $('model-settings').hidden = !options?.length;
  if (!options?.length) return;
  serverEffort = requestedEffort;
  modelSelect.replaceChildren(...options.map(option => selectOption(option.id, option.label)));
  function chooseModel(id, effort) {
    const match = options.find(option => option.id === id);
    const selectedModel = match || options[0];
    modelSelect.value = selectedModel.id;
    modelSelect.title = selectedModel.label;
    const levels = [...selectedModel.reasoning_efforts];
    const fallback = selectedModel.default_reasoning_effort || '';
    if (!levels.includes(fallback)) levels.unshift(fallback);
    effortSelect.replaceChildren(...levels.map(level => selectOption(level, !level ? 'Codex default' :
      level === 'xhigh' ? 'Extra high' : level[0].toUpperCase() + level.slice(1))));
    preferredEffort = match && selectedModel.reasoning_efforts.includes(effort) ? effort : '';
    effortSelect.value = preferredEffort || fallback;
  }
  // Store only explicit preferences so future defaults apply to untouched settings.
  function remember() {
    try { localStorage.setItem(modelPreference, JSON.stringify(modelPreferences())); } catch {}
  }
  let saved;
  try { saved = JSON.parse(localStorage.getItem(modelPreference)); } catch {}
  chooseModel(saved?.model ?? '', saved?.reasoning_effort);
  modelSelect.onchange = () => {
    chooseModel(modelSelect.value, preferredEffort);
    remember();
    updateControls();
  };
  effortSelect.onchange = () => { preferredEffort = effortSelect.value; remember(); };
}
function formattedMessage(text,presentation){
  const body=element('div','','answer');
  // Only server-generated Markdown HTML enters this sink. Raw model HTML is disabled.
  if(presentation?.html!==undefined){body.innerHTML=presentation.html;body.querySelectorAll('table').forEach(table=>{const scroll=element('div','','table-scroll');scroll.tabIndex=0;scroll.setAttribute('role','region');scroll.setAttribute('aria-label','Scrollable answer table');table.replaceWith(scroll);scroll.append(table)})}
  else{body.textContent=text;body.style.whiteSpace='pre-wrap'}
  return body;
}
function appendStructures(container,presentation){
  if(!presentation?.structures?.length)return;
  container.append(element('div','Structures from the SMILES in this message','structure-heading'));
  const gallery=element('div','','structure-gallery');
  presentation.structures.forEach((structure,index)=>{
    const figure=element('figure','','structure');const image=element('img');image.src=structure.image_url;image.alt='Molecular structure: '+structure.smiles;image.loading='lazy';
    const caption=element('figcaption','Structure '+(index+1));caption.append(element('code',structure.smiles));
    const scroll=element('div','','molecule-scroll');scroll.tabIndex=0;scroll.setAttribute('role','region');scroll.setAttribute('aria-label','Molecular structure; scroll for larger drawings');scroll.append(image);
    figure.append(scroll,caption);gallery.append(figure);
  });container.append(gallery);
}
const basisLabels = {reported:'Reported', computed:'Computed', proposed:'Proposed', unknown:'Unknown', input:'User input'};
function scientificNotes(container, texts = []) {
  const unique = [...new Set(texts.filter(Boolean))];
  if (!unique.length) return;
  const list = element('ul', '', 'scientific-notes');
  unique.forEach(text => list.append(element('li', text)));
  container.append(list);
}
function scientificLinks(container, ids, sources) {
  const citations = element('div', '', 'evidence');
  for (const id of new Set(ids || [])) {
    const source = sources.get(id); if (!source) continue;
    const link = element('a', source.title);
    link.href = source.url || source.artifact_url;
    link.target = '_blank'; link.rel = 'noopener noreferrer';
    link.title = source.locator || ''; citations.append(link);
  }
  if (citations.children.length) container.append(citations);
}
function scientificClaim(item, sources) {
  const box = element('div', '', 'attributed-claim');
  box.append(element('span', basisLabels[item.basis] || item.basis, 'basis basis-' + item.basis), element('span', item.text));
  scientificLinks(box, item.source_ids, sources);
  scientificNotes(box, item.limitations); return box;
}
function reactionFigure(item, label) {
  const figure = element('figure', '', 'scheme-figure');
  const scroll = element('div', '', 'scheme-scroll');
  scroll.tabIndex = 0; scroll.setAttribute('role', 'region'); scroll.setAttribute('aria-label', label);
  const image = element('img', '', 'reaction-scheme'); image.src = item.image_url;
  if (item.scheme_width) image.style.width = item.scheme_width * 0.75 + 'px';
  image.alt = label; image.loading = 'lazy'; scroll.append(image); figure.append(scroll);
  return figure;
}
function precedentCard(precedent, record, key, compact = false) {
  const entry = element('article', '', 'precedent-card');
  const title = element('h5');
  const reference = element(precedent.reference_url ? 'a' : 'span', precedent.reference_title || 'Publication details unavailable');
  if (precedent.reference_url) {
    reference.href = precedent.reference_url; reference.target = '_blank'; reference.rel = 'noopener noreferrer';
  }
  title.append(reference); entry.append(title);
  if (precedent.image_url) {
    entry.append(reactionFigure(precedent, 'Supporting source reaction'));
  }
  else entry.append(element('p', 'Source drawing unavailable.', 'muted'));
  const isCondition = precedent.support_kind === 'condition_observation';
  const observed = element('div', '', 'precedent-conditions');
  observed.append(element('h5', 'Reported conditions & yield'));
  for (const [index, observation] of (precedent.observations || []).entries()) {
    const experiment = element('div', '', 'precedent-observation');
    if (precedent.observations.length > 1) experiment.append(element('h5', 'Experiment ' + (index + 1)));
    const recipe = observation.resolved_recipe || {};
    const buckets = ['catalysts','ligands','bases','acids','condensation_agents','oxidants','reductants','additives','solvents','other_components'];
    const ingredients = buckets.flatMap(name => recipe[name] || []).map(item => item.canonical_name || item.raw_identifier || item.substance_id).filter(Boolean);
    if (ingredients.length) experiment.append(element('p', 'Reagents & solvents: ' + ingredients.join(', ')));
    const operating = [];
    for (const [name, unit] of [['temperature_c', ' °C'], ['time_h', ' h'], ['concentration_m', ' M'], ['atmosphere', '']]) {
      if (recipe[name] != null) operating.push(recipe[name] + unit);
    }
    if (operating.length) experiment.append(element('p', operating.join(' · ')));
    if (observation.yield_pct != null) experiment.append(element('p', 'Reported yield: ' + observation.yield_pct + '%'));
    if (!ingredients.length && !operating.length && observation.yield_pct == null) experiment.append(element('p', 'Conditions and yield not recorded for this experiment.', 'muted'));
    if (observation.condition_uncertain) experiment.append(element('p', 'Condition assignment uncertain.', 'scientific-note'));
    if (recipe.stages?.length) experiment.append(element('p', 'Staged experiment: consult the complete recipe for sequence and stage-specific conditions.', 'scientific-note'));
    observed.append(index === 0 ? experiment : disclosure('Experiment ' + (index + 1), key + ':experiment:' + index, experiment));
  }
  if (!precedent.observations?.length) observed.append(element('p', 'Conditions and yield not recorded for this source.', 'muted'));
  entry.append(observed);
  entry.append(element('p', 'Reported source reaction · transfer to this step is proposed.', 'evidence-context'));
  const comparison = precedent.product_comparison || {};
  if (!isCondition && typeof precedent.same_recorded_product === 'boolean') {
    entry.append(element('p', (precedent.same_recorded_product ? 'Same recorded product' : 'Different recorded product') +
      '; ' + (precedent.same_recorded_precursors ? 'same recorded precursors.' : 'different recorded precursors.'), 'match-summary'));
  }
  const compatibility = precedent.compatibility;
  if (compatibility) {
    scientificNotes(entry, compatibility.hard_conflicts || []);
  }
  if (compact) {
    if (precedent.reaction_smiles) entry.append(disclosure('Reaction SMILES', key + ':smiles',
      element('code', precedent.reaction_smiles, 'precedent-smiles')));
    return entry;
  }
  const structural = precedent.structural_comparison;
  if (isCondition) {
    if (!structural) entry.append(element('p', 'Structural comparison unavailable.', 'scientific-note'));
    else {
      const differing = Object.entries(structural).filter(([, value]) => value.query_only?.length || value.precedent_only?.length);
      entry.append(element('p', differing.length ? 'Recorded differences: ' + differing.map(([name]) => name.replaceAll('_', ' ')).join(', ') + '.' :
        'Recorded bond edits and local environments match; this does not establish experimental transfer.', 'match-summary'));
    }
  }
  const detail = element('div');
  scientificNotes(detail, (precedent.observations || []).flatMap(item => item.resolved_recipe?.warnings || []));
  if (comparison.stereo_relationship) detail.append(element('p', 'Stereochemistry: ' + comparison.stereo_relationship.replaceAll('_', ' '), 'muted'));
  scientificNotes(detail, [...(comparison.warnings || []), ...(precedent.limitations || [])]);
  if (compatibility) {
    detail.append(element('p', 'Compatibility: ' + (compatibility.status || 'unresolved').replaceAll('_', ' '), 'match-summary'));
    compatibilityCoverage(detail, compatibility);
    scientificNotes(detail, [...(compatibility.analysis_warnings || []), ...(compatibility.unresolved_requirements || [])]);
  }
  detail.append(element('p', 'Reaction ID: ' + precedent.reaction_id));
  if (precedent.reference_id) detail.append(element('p', 'Reference ID: ' + precedent.reference_id));
  detail.append(element('div', 'Reaction SMILES', 'precedent-label'), element('code', precedent.reaction_smiles, 'precedent-smiles'));
  detail.append(element('p', isCondition ? 'Conditions are linked to the exact indexed observation.' :
    'Observations are linked by reaction ID; the template does not identify a unique experiment.'));
  const percentage = value => typeof value === 'number' ? Math.round(100 * value) + '%' : 'unavailable';
  if (!isCondition) detail.append(element('p', 'Similarity: product ' + percentage(precedent.product_similarity) + ', precursors ' + percentage(precedent.precursor_similarity)));
  for (const observation of precedent.observations || []) {
    detail.append(element('p', 'Observation: ' + (observation.observation_id || 'not recorded')));
    // Keep full quantities, stages, identifiers and missingness available for review.
    const fullRecipe = element('pre', JSON.stringify(observation.resolved_recipe || {}, null, 2), 'recipe-record');
    detail.append(disclosure('Complete recorded recipe', key + ':recipe:' + observation.observation_id, fullRecipe));
  }
  if (precedent.structural_comparison) detail.append(element('pre', JSON.stringify(precedent.structural_comparison, null, 2), 'recipe-record'));
  if (precedent.missing_operating_fields?.length) detail.append(element('p', 'Not recorded: ' + precedent.missing_operating_fields.join(', ').replaceAll('_', ' ')));
  const procedures = [...(precedent.procedures || []), ...(precedent.reaction_level_procedures || [])];
  if (procedures.length) {
    const content = element('div');
    for (const procedure of procedures) {
      content.append(element('p', procedure.observation_id ? 'Observation: ' + procedure.observation_id : 'Unassigned reaction-level procedure', 'muted'));
      content.append(element('p', procedure.procedure_text || 'Procedure text not recorded.', 'source-procedure'));
    }
    entry.append(disclosure('Experimental procedure', key + ':procedure', content));
  }
  if (record.artifact_url) {
    const link = element('a', 'Saved evidence'); link.href = record.artifact_url; detail.append(link);
  }
  entry.append(disclosure('Match details & cautions', key + ':match', detail));
  return entry;
}
function literatureReactionCard(reaction, sources, key, compact = false) {
  const card = element('article', '', 'precedent-card literature-reaction-card');
  const source = sources.get(reaction.source_id);
  card.append(element('h5', reaction.title));
  scientificLinks(card, [reaction.source_id], sources);
  card.append(element('p', reaction.locator, 'muted'));
  const reconstructed = reaction.structure_origin === 'reconstructed_from_description';
  const indexed = reaction.structure_origin === 'indexed_record';
  card.append(element('span', indexed ? 'Indexed source structures' : reconstructed ? 'Literature reconstruction' : 'Structures supplied by source',
    'basis basis-' + (reconstructed ? 'proposed' : 'reported')));
  if (reaction.image_url) card.append(reactionFigure(reaction, reaction.title + '. ' + (reconstructed ? 'Reconstructed from literature description.' : 'Structures supplied by the source.')));
  else card.append(element('p', 'Literature reaction drawing unavailable: supplied structures could not be rendered.', 'scientific-note'));
  if (reaction.conditions?.length || reaction.yield_info) {
    const conditions = element('div', '', 'precedent-conditions');
    conditions.append(element('h5', 'Reported source conditions & yield'));
    for (const item of reaction.conditions || []) conditions.append(scientificClaim({...item, source_ids:[]}, sources));
    if (reaction.yield_info) conditions.append(scientificClaim({...reaction.yield_info, source_ids:[]}, sources));
    card.append(conditions);
  }
  if (reconstructed) card.append(element('p', 'Agent reconstruction of the source description; structure interpretation remains unverified.', 'evidence-context'));
  if (indexed) card.append(element('p', 'Graphs reused from a saved corpus reaction. Their association with the captured publication remains agent-attributed.', 'evidence-context'));
  if (reaction.source_provenance) {
    const provenance = reaction.source_provenance;
    const acquisition = provenance.acquisition === 'agent_supplied_excerpt'
      ? 'Agent-supplied source text; acquisition and transcription are not independently verified.'
      : 'Recorded source retrieval; structure assignment remains unverified.';
    card.append(element('p', acquisition + ' Extraction: ' + provenance.extraction_status + '.', 'evidence-context'));
    scientificNotes(card, provenance.limitations || []);
  }
  for (const participant of [...(reaction.reactants || []), ...(reaction.products || [])]) {
    if (participant.material_form) card.append(element('p', participant.name + ': ' + participant.material_form, 'evidence-context'));
    if (participant.graph_status === 'conflicting' || participant.graph_status === 'invalid') {
      card.append(element('p', participant.name + ': ' + (participant.graph_status === 'conflicting'
        ? 'Source and graph evidence conflict; inspect the recorded preparation.'
        : 'Structure graph is invalid or unresolved.'), 'scientific-note'));
    }
  }
  scientificNotes(card, reaction.limitations || []);
  if (compact) {
    card.append(disclosure('Reaction SMILES', key + ':smiles', element('code', reaction.reaction_smiles, 'precedent-smiles')));
    return card;
  }
  const details = element('div');
  details.append(element('p', 'Captured structure evidence'), element('p', reaction.structure_evidence),
    element('div', 'Reaction SMILES', 'precedent-label'), element('code', reaction.reaction_smiles, 'precedent-smiles'));
  for (const participant of [...(reaction.reactants || []), ...(reaction.products || [])]) {
    if (participant.evidence_artifact_url) {
      const link = element('a', participant.name + ' · source compound ' + participant.compound_id + ' · exact passage');
      link.href = participant.evidence_artifact_url; details.append(link);
    }
    if (participant.formula) details.append(element('p', participant.name + ' · graph formula: ' + participant.formula, 'muted'));
  }
  if (reaction.preparation_artifact_url) {
    const link = element('a', 'Recorded structure checks & source discrepancies');
    link.href = reaction.preparation_artifact_url; details.append(link);
  }
  for (const captured of reaction.captured_images || []) {
    details.append(element('p', 'Captured source image: ' + captured.locator + '. Compound assignments remain unverified.', 'muted'));
    const img = element('img'); img.src = captured.image_url; img.alt = 'Captured source scheme or page: ' + captured.locator;
    img.loading = 'lazy'; img.style.maxWidth = '100%'; details.append(img);
  }
  if (reaction.captured_images_omitted) details.append(element('p', reaction.captured_images_omitted + ' source images omitted from this view; inspect the preparation artifact.', 'muted'));
  if (reaction.captured_image_status === 'evidence_unavailable') details.append(element('p', 'Captured source-image evidence is unavailable.', 'scientific-note'));
  if (source?.artifact_url) { const link = element('a', 'Saved source excerpt'); link.href = source.artifact_url; details.append(link); }
  card.append(disclosure('Source structures & evidence', key, details));
  return card;
}
function supportingEvidence(step, sources, key, compact = false) {
  const support = element('section', '', 'step-precedents');
  support.append(element('h5', 'Precedent support', 'support-heading'));
  const records = step.supporting_evidence || [];
  const drawings = step.literature_reactions || [];
  const cards = drawings.map((reaction, index) => literatureReactionCard(reaction, sources, key + ':literature:' + index, compact));
  const scope = element('div');
  if (step.analogue_experiments?.length) {
    const experiments = element('div', '', 'comparison-evidence');
    for (const record of step.analogue_experiments) {
      experiments.append(element('strong', record.substrate));
      scientificLinks(experiments, [record.source_id], sources);
      experiments.append(element('p', record.locator, 'muted'));
      if (record.conditions) experiments.append(element('p', record.conditions));
      experiments.append(element('p', 'Source outcome · ' + record.outcome));
      experiments.append(element('p', record.transfer_gap ? 'Transfer gap · ' + record.transfer_gap :
        'Transfer to this substrate has not been assessed.', 'scientific-note'));
    }
    support.append(disclosure('Source analogue experiments (' + step.analogue_experiments.length + ')',
      key + ':analogues', experiments));
  }
  for (const [index, record] of records.entries()) {
    for (const [position, precedent] of (record.precedents || []).entries()) {
      cards.push(precedentCard(precedent, record, key + ':support:' + index + ':' + position, compact));
    }
    if (record.status === 'evidence_unavailable') support.append(element('p', 'Saved evidence could not be loaded. Its support remains unresolved.', 'scientific-note'));
    if (record.status === 'no_precedents_retrieved') support.append(element('p', 'No supporting experiment found in this recorded search.', 'scientific-note'));
    if (record.evidence_origin === 'saved_assessment') support.append(element('p', 'Related reactions were retrieved; detailed source inspection is incomplete.', 'scientific-note'));
    scope.append(element('p', 'Showing ' + (record.precedents || []).length + ' of ' + (record.saved_match_count ?? 0) + ' saved records. This is not an exhaustive literature search.'));
    if (record.distinct_references_on_page != null) scope.append(element('p', record.distinct_references_on_page + ' distinct reference(s) on this page.'));
    if (record.page?.next_offset != null || record.retrieval_truncated) scope.append(element('p', 'Additional records remain outside this saved page.'));
    if (record.observation_page?.next_offset != null) support.append(element('p', 'Only the first page of source experiments is shown.', 'scientific-note'));
    scientificNotes(scope, record.limitations || []);
    if (record.error) scope.append(element('p', record.error));
  }
  const attributed = [step, step.rationale, step.yield_info, ...(step.conditions || []), ...(step.reagents || [])].filter(Boolean);
  const literature = [...new Set(attributed.flatMap(item => item.source_ids || []))]
    .filter(id => sources.get(id)?.kind === 'external_source');
  const linkedLiterature = literature.filter(id => !drawings.some(reaction => reaction.source_id === id));
  if (linkedLiterature.length) {
    support.append(element('p', 'Literature sources', 'muted'));
    scientificLinks(support, linkedLiterature, sources);
    linkedLiterature.forEach(id => { if (sources.get(id).locator) support.append(element('p', sources.get(id).locator, 'muted')); });
  }
  if (cards.length) {
    // Preserve the scientific retrieval order; presentation does not rerank chemistry.
    support.append(...cards.slice(0, 2));
    if (cards.length > 2) {
      const more = element('div'); more.append(...cards.slice(2));
      support.append(disclosure('More precedents (' + (cards.length - 2) + ')', key + ':more', more));
    }
  } else if (literature.length) support.append(element('p', 'Source reaction structures were not supplied for these literature citations.', 'muted'));
  else if (!records.length) support.append(element('p', 'No inspected experimental support supplied for this step.', 'scientific-note'));
  if (!compact && records.length) support.append(disclosure('Search scope', key + ':scope', scope));
  return support;
}
function compatibilityCoverage(parent, assessment) {
  const coverage = assessment.coverage;
  const labels = {
    not_assessed: 'Reaction capability requirements were not assessed.',
    not_covered: 'No applicable reaction capability requirement was checked.',
    supported: 'Applicable capability requirements were satisfied; the experimental outcome remains untested.',
    unresolved: 'Required reaction capability evidence is incomplete.',
  };
  parent.append(element('p', labels[coverage?.capability_status] || 'Reaction capability coverage was not recorded.', 'scientific-note'));
  if (!coverage) return;
  parent.append(element('p', 'Rules evaluated: ' + (coverage.evaluated_hard_conflict_rule_ids || []).length +
    ' conflict checks, ' + (coverage.evaluated_soft_penalty_rule_ids || []).length + ' penalty checks, ' +
    (coverage.evaluated_regime_requirement_ids || []).length + ' regime requirements.', 'muted'));
  parent.append(element('p', 'Condition identities: ' + (coverage.condition_identity_status || 'not assessed').replaceAll('_', ' ') + '.', 'muted'));
  scientificNotes(parent, [...(coverage.unresolved_components || []), ...(coverage.limitations || [])]);
}
function stepAssessmentEvidence(step, key) {
  const section = element('section', '', 'step-assessment-evidence');
  section.append(element('h5', 'Assessment evidence'));
  const evidence = step.assessment_evidence || {};
  if (evidence.status === 'evidence_unavailable') {
    section.append(element('p', 'Saved assessment evidence is unavailable; support remains unresolved.', 'scientific-note'));
    return section;
  }
  const structural = evidence.structural_assessments || [];
  const recipes = evidence.recipe_assessments || [];
  if (!structural.length) section.append(element('p', 'No matching saved structural assessment linked.', 'muted'));
  const details = element('div');
  for (const record of structural) {
    section.append(element('p', 'Structural assessment: ' + (record.status || 'unresolved').replaceAll('_', ' ') + '.', 'match-summary'));
    for (const stage of record.step_review?.stages || []) {
      section.append(element('p', 'Proposed ' + stage.step_id.toLowerCase() + ' stage — ' +
        stage.structural_status.replaceAll('_', ' ') + ' (operator check ' + stage.operator_support + ').'));
    }
    for (const gate of record.gates || []) {
      details.append(element('p', gate.gate_id.replaceAll('_', ' ') + ': ' + gate.status.replaceAll('_', ' ') + ' — ' + (gate.summary || '')));
      scientificNotes(details, gate.warnings || []);
    }
    scientificNotes(details, record.warnings || []);
    if (record.artifact_url) { const link = element('a', 'Saved structural assessment'); link.href = record.artifact_url; details.append(link); }
  }
  if (!recipes.length) section.append(element('p', 'No matching saved recipe assessment linked.', 'muted'));
  for (const record of recipes) {
    const check = element('div', '', 'step-recipe-assessment');
    check.append(element('p', 'Recipe check: ' + (record.status || 'unresolved').replaceAll('_', ' ') + '.', 'match-summary'));
    compatibilityCoverage(check, record);
    if (record.process_coverage === 'stages_recorded_not_evaluated') check.append(element('p', 'Process stages are preserved; stage-specific mixtures, addition order and workup chemistry were not evaluated.', 'scientific-note'));
    scientificNotes(check, [...(record.evidence || []), ...(record.hard_conflicts || []),
      ...(record.unresolved_requirements || []), ...(record.analysis_warnings || [])]);
    if (record.recipe_id) check.append(element('p', 'Assessed recipe: ' + record.recipe_id, 'muted'));
    check.append(element('p', 'This check applies to the saved recipe for the same reaction; changes to the proposed recipe require another assessment.', 'muted'));
    if (record.artifact_url) { const link = element('a', 'Saved recipe assessment'); link.href = record.artifact_url; check.append(link); }
    section.append(check);
  }
  if (structural.length) section.append(disclosure('Structural gates & sources', key + ':assessment', details));
  if (structural.length || recipes.length) section.append(element('p', 'Experimental feasibility is not established by these checks.', 'scientific-note'));
  return section;
}
function routeStepCheck(step) {
  const evidence = step.assessment_evidence || {};
  const records = evidence.structural_assessments || [];
  if (!records.length) {
    const unavailable = evidence.status === 'evidence_unavailable';
    return {checked:false, needsReview:false, unavailable, note:unavailable
      ? 'Saved structural check unavailable.' : 'No structural check recorded.'};
  }
  const problems = records.filter(record => record.admission_eligible === false ||
    ['invalid', 'ambiguous', 'unresolved', 'unsupported', 'conflicting', 'rejected',
      'rejected_by_compatibility', 'verified_with_cautions'].includes(record.status));
  const reasons = problems.flatMap(record => {
    const gates = (record.gates || []).filter(gate => ['fail', 'unresolved', 'warn'].includes(gate.status));
    return gates.length ? gates.map(gate => gate.gate_id + ' ' + gate.status) : [record.status || 'unresolved'];
  });
  const verdicts = [...new Set(reasons.map(reason => reason.replaceAll('_', ' ')))];
  const precedent = records.map(record => record.step_review?.precedent)
    .filter(item => item?.grade && Number.isFinite(item.evidence_rank))
    .sort((a, b) => a.evidence_rank - b.evidence_rank)[0];
  return {checked:true, needsReview:!!problems.length, precedent, note:problems.length
    ? 'Structural review needed (' + verdicts.join(', ') + ').' : ''};
}
function hasExactZeroOrTrace(row) {
  return (row.exact_observations || []).some(record =>
    record.yield_pct === 0 || record.outcome_status === 'trace');
}
function stepEvidencePanel(row, key) {
  const body = element('div', '', 'comparison-evidence');
  const grade = row.grade ? row.grade.replaceAll('_', ' ') : 'ungraded';
  const heading = row.structural_status === 'precedent_supported' ? 'Operator examples found. ' : '';
  body.append(element('p', heading + 'Local substrate evidence · ' + grade + '.'));
  if (!row.grade && row.status) body.append(element('p', 'Assessment · ' + row.status.replaceAll('_', ' ')));
  if (row.exact_lookup_complete === false) body.append(element('p', 'Exact experiment search incomplete.', 'scientific-note'));
  if (row.source_groups != null) {
    body.append(element('p', row.source_groups + ' supporting source groups · ' +
      (row.measured_evidence_status || 'measurement status unknown').replaceAll('_', ' ')));
  }
  if (row.candidate_truncated) body.append(element('p', 'Candidate limit reached. Coverage is incomplete.', 'scientific-note'));
  if (row.stereo_transfer_unverified) body.append(element('p', 'Stereochemical transfer is unverified.', 'scientific-note'));
  const examples = [['Closest supporting example', row.closest_supporting_match],
    ['Closest adverse example', row.closest_adverse_match]];
  const nearest = row.closest_match;
  if (nearest && !nearest.contributes_to_support && !examples.some(([, match]) => match &&
      match.observation_id === nearest.observation_id && match.reaction_id === nearest.reaction_id &&
      match.reference_id === nearest.reference_id && match.reaction_smiles === nearest.reaction_smiles)) {
    examples.push(['Nearest analogue excluded from support', nearest]);
  }
  for (const [label, match] of examples) {
    if (!match) continue;
    const outcome = match.source_yield_pct == null ? (match.outcome || 'outcome unknown').replaceAll('_', ' ') :
      match.source_yield_pct + '% source yield';
    body.append(element('strong', label + ' · ' + outcome));
    if (match.image_url) body.append(reactionFigure(match, label + ' · source reaction'));
    const source = element('div');
    source.append(element('p', [match.reference_id, match.reaction_id, match.observation_id].filter(Boolean).join(' · '), 'muted'));
    if (match.reaction_smiles) source.append(element('code', match.reaction_smiles, 'precedent-smiles'));
    body.append(disclosure('Source IDs and reaction SMILES', key + ':source:' + label, source));
    if (match.context?.missing?.length) body.append(element('p', 'Missing partner context · ' + match.context.missing.join(', ')));
    if (match.context?.source_only?.length) body.append(element('p', 'Source only · ' + match.context.source_only.join(', ')));
    if (match.context?.minimum_partner_similarity != null) {
      body.append(element('p', 'Minimum partner similarity · ' + match.context.minimum_partner_similarity.toFixed(2)));
    }
    if (match.differences?.length) body.append(element('p', 'Substrate differences · ' + match.differences.join(', ')));
    if (match.missing_source_fields?.length) body.append(element('p', 'Missing · ' +
      match.missing_source_fields.map(field => field.replaceAll('_', ' ')).join(', ')));
  }
  for (const record of row.exact_observations || []) {
    body.append(element('p', 'Exact structure match · ' + (record.yield_pct == null ?
      (record.outcome_status || 'yield unknown') : record.yield_pct + '% source yield') +
      ' · ' + [record.reference_id, record.observation_id].filter(Boolean).join(' · ')));
  }
  scientificNotes(body, (row.alerts || []).map(x => x.message));
  scientificNotes(body, row.recipe_conflicts || []);
  body.append(element('p', 'Outcomes apply to the source substrates and recipe. Supplied recipe check · ' +
    (row.recipe_status || 'not assessed').replaceAll('_', ' '), 'muted'));
  const cautions = [row.has_adverse && 'Adverse outcome', hasExactZeroOrTrace(row) && 'Exact match with 0% or trace',
    row.stereo_transfer_unverified && 'Stereo transfer unverified'];
  return disclosure(['Local evidence', grade, ...cautions].filter(Boolean).join(' · '), key + ':evidence', body);
}

function routeComparison(view, comparison) {
  const section = element('section', '', 'route-comparison');
  section.append(element('h3', 'Compare routes'));
  const colors = element('div', '', 'construction-legend');
  colors.append(element('span', 'Shared target bond', 'shared-bond'), element('span', 'Other traced bond', 'other-bond'));
  const grid = element('div', '', 'comparison-grid');
  const drawings = comparison.alternatives.some(row => row.image_url);
  if (drawings) section.append(colors);
  const steps = ids => ids?.length ? (ids.length === 1 ? 'Step ' : 'Steps ') + ids.join(', ') : '—';
  const gradeSteps = (row, grade) => Object.entries(row.steps || {})
    .filter(([, step]) => step.grade === grade).map(([number]) => number);
  const grades = [['No qualifying precedent', 'no_qualified_precedent'],
    ['Structural analogue', 'structural_analogue'], ['Context supported', 'context_supported']]
    .filter(([, grade]) => comparison.alternatives.some(row => gradeSteps(row, grade).length));
  const exactLowSteps = row => Object.keys(row.steps || {}).filter(number => hasExactZeroOrTrace(row.steps[number]));
  const showExactLow = comparison.alternatives.some(row => exactLowSteps(row).length);
  const flags = [['Exact structure matches', 'exact_observation_step_ids'],
    ['Hard conflicts', 'conflict_step_ids'], ['Adverse outcomes', 'adverse_step_ids'],
    ['Compatibility alerts', 'alert_step_ids'], ['Ungraded', 'ungraded_step_ids'],
    ['Stereo transfer unverified', 'stereo_gap_step_ids'], ['Search capped', 'capped_step_ids'],
    ['Constructions to review', 'construction_review_step_ids']]
    .filter(([, key]) => comparison.alternatives.some(row => row.summary?.[key]?.length));
  const sharedBonds = comparison.alternatives.some(row => row.bonds.some(b => b.shared));
  const blocked = comparison.alternatives.some(row => row.materials?.status === 'violated');
  const invalid = comparison.alternatives.some(row => row.status === 'invalid');
  let maxRows = 0;
  for (const row of comparison.alternatives) {
    const route = view.routes.find(r => r.id === row.id);
    if (!route) continue;
    const card = element('section', '', 'comparison-route');
    const field = (name, value) => {
      const line = element('div', '', 'comparison-field');
      line.append(element('span', name), element('b', value)); card.append(line);
    };
    card.append(element('h4', route.title));
    if (row.image_url) {
      const img = element('img'); img.src = row.image_url;
      img.alt = 'Traced bond constructions for ' + route.title; card.append(img);
    } else if (drawings || row.drawing_warning) card.append(element('p',
      row.drawing_warning || 'No unambiguous target bond to highlight.', 'comparison-missing muted'));
    const ops = route.operation_counts;
    field('Operations', !ops ? 'Unknown' : ops.total_operations == null ? ops.reaction_operations + ' + isolation unknown' :
      String(ops.total_operations) + (ops.budget_status === 'over_limit' ? ' · Over limit' : ''));
    const inputs = row.input_review;
    if (inputs) field('Local list matches', inputs.local_list_count + ' of ' + inputs.leaf_count);
    else field('Input check', 'Not linked');
    if (blocked) field('Blocked starting materials', String(row.materials?.blocked_leaf_smiles?.length ?? 'Unknown'));
    if (invalid) field('Route structure', row.status.replaceAll('_', ' '));
    field('Bond tracing', row.coverage.replaceAll('_', ' '));
    const shared = [...new Set(row.bonds.filter(b => b.shared).map(b => b.step))];
    if (sharedBonds) field('Shared construction', steps(shared));
    const summary = row.summary;
    if (row.evidence_status === 'recorded') {
      field('Graded steps', summary.graded_count + ' of ' + route.step_ids.length);
      field('Operator examples', steps(summary.operator_example_step_ids));
      for (const [label, grade] of grades) field(label, steps(gradeSteps(row, grade)));
      field('Supporting source groups', steps(summary.supported_step_ids));
      if (showExactLow) field('Exact match with 0% or trace', steps(exactLowSteps(row)));
      field('Source yield meets threshold', steps(summary.measured_at_threshold_step_ids));
      for (const [label, key] of flags) field(label, steps(summary[key]));
    } else card.append(element('p', 'Comparable step reviews unavailable.', 'muted'));
    if (row.bonds.some(b => b.pairs.length > 1)) card.append(element('p', 'Symmetry-equivalent sites are omitted from the drawing.', 'muted'));
    if (row.bonds.some(b => b.basis !== 'mapped_path')) card.append(element('p', 'Some bonds were traced by local environment.', 'muted'));
    maxRows = Math.max(maxRows, card.children.length);
    grid.append(card);
  }
  for (const card of grid.children) card.style.gridRow = 'span ' + maxRows;
  section.append(grid, element('p', 'Local evidence for the compared steps. A dash means no such evidence was recorded. ' +
    'Incomplete tracing can hide additional overlap. Source yields do not predict route success.', 'match-summary'));
  return section;
}

function reactionCard(step, sources, molecules, key, number, showScheme = true, routeCheck = null) {
  const card = element('article', '', 'scientific-step');
  const heading = element('div', '', 'step-heading');
  heading.append(element('span', String(number), 'step-number'), element('h4', step.title),
    element('span', basisLabels[step.basis] || step.basis, 'basis basis-' + step.basis));
  card.append(heading);
  if (showScheme) {
    const label = step.reactant_ids.map(id => molecules.get(id).name).join(' + ') + ' → ' + step.product_ids.map(id => molecules.get(id).name).join(' + ');
    if (step.image_url) card.append(reactionFigure(step, label));
    else card.append(element('p', 'Scheme unavailable for the supplied structures.', 'scientific-note'));
  }
  if (routeCheck) {
    if (step.reaction_smiles) card.append(disclosure('Reaction SMILES', key + ':smiles',
      element('code', step.reaction_smiles, 'precedent-smiles')));
    const evidence = step.assessment_evidence || {};
    if (routeCheck.note) card.append(element('p', routeCheck.note, 'scientific-note'));
    if (routeCheck.compared) card.append(stepEvidencePanel(routeCheck.compared, key));
    for (const record of evidence.recipe_assessments || []) scientificNotes(card, record.hard_conflicts || []);
    scientificNotes(card, step.limitations);
    card.append(supportingEvidence(step, sources, key, true));
    return card;
  }
  if (step.rationale) {
    const rationale = element('div', '', 'step-rationale');
    rationale.append(element('h5', 'Step rationale'),
      element('span', basisLabels[step.rationale.basis] || step.rationale.basis, 'basis basis-' + step.rationale.basis),
      element('p', step.rationale.text));
    scientificLinks(rationale, step.rationale.source_ids, sources); card.append(rationale);
  }
  const conditions = element('section', '', 'step-conditions');
  conditions.append(element('h5', 'Conditions for this step'));
  for (const item of [...(step.reagents || []), ...step.conditions]) {
    // Qualifications are retained once in the step details, beside the assessments.
    // Source publications are collected under precedent support, avoiding a
    // repeated citation after every ingredient and operating condition.
    conditions.append(scientificClaim({...item, source_ids:[], limitations:[]}, sources));
  }
  if (!step.conditions.length && !step.reagents?.length) conditions.append(element('p', 'Conditions not supplied.', 'muted'));
  if (step.yield_info?.basis === 'reported') conditions.append(scientificClaim({...step.yield_info, source_ids:[], limitations:[]}, sources));
  card.append(conditions);
  if (step.reaction_smiles) card.append(disclosure('Reaction SMILES', key + ':smiles',
    element('code', step.reaction_smiles, 'precedent-smiles')));
  const detail = element('div', '', 'step-detail');
  scientificNotes(detail, [...step.limitations, ...step.conditions.flatMap(item => item.limitations || []),
    ...(step.reagents || []).flatMap(item => item.limitations || []),
    ...(step.yield_info?.limitations || []), ...(step.rationale?.limitations || [])]);
  const assessment = step.assessment_evidence;
  if (assessment?.status === 'evidence_unavailable') card.append(element('p', 'Saved assessment evidence is unavailable; support remains unresolved.', 'scientific-note'));
  for (const record of assessment?.recipe_assessments || []) scientificNotes(card, record.hard_conflicts || []);
  card.append(supportingEvidence(step, sources, key));
  if (step.yield_info && step.yield_info.basis !== 'reported') {
    detail.append(element('h5', 'Target yield'), scientificClaim(step.yield_info, sources));
  }
  if (assessment) detail.append(stepAssessmentEvidence(step, key));
  scientificLinks(detail, [step, ...(step.reagents || []), ...step.conditions, step.yield_info].filter(Boolean).flatMap(item => item.source_ids || []), sources);
  if (detail.children.length) card.append(disclosure('Step cautions & assessment details', key, detail));
  return card;
}
function showStructured(view, key = 'science', comparison = null) {
  const section = element('section', '', 'scientific-view');
  if (view.error) { section.append(element('p', view.error, 'scientific-note')); return section; }
  const sources = new Map(view.sources.map(source => [source.id, source]));
  const molecules = new Map(view.molecules.map(molecule => [molecule.id, molecule]));
  const steps = new Map(view.steps.map(step => [step.id, step]));
  const routed = new Set();
  if (comparison?.alternatives?.length) section.append(routeComparison(view, comparison));
  for (const [index, route] of view.routes.entries()) {
    const box = element('section', '', 'route-section');
    const routeKey = key + ':' + route.id;
    const compared = comparison?.alternatives?.find(row => row.id === route.id);
    const checks = route.step_ids.map((id, i) => {
      const check = routeStepCheck(steps.get(id));
      const evidence = compared?.steps?.[i+1];
      if (!evidence) return check;
      return {...check, compared:evidence,
        precedent:evidence.grade && Number.isFinite(evidence.evidence_rank) ? evidence : null};
    });
    const checked = checks.filter(check => check.checked).length;
    const unavailable = checks.filter(check => check.unavailable).length;
    let title = route.title;
    if (checks.length) {
      title += ' · ' + checked + '/' + checks.length + (checks.length === 1 ? ' step' : ' steps');
      title += unavailable ? ' with confirmed structural checks · ' + unavailable + ' unavailable' : ' structurally assessed';
    }
    if (route.unreached_target_ids.length) box.append(element('p', 'Incomplete route: does not reach ' + route.unreached_target_ids.map(id => molecules.get(id).name).join(', ') + '.', 'scientific-note'));
    const counts = route.operation_counts;
    if (counts && (counts.operation_limit != null || counts.final_isolation_operations != null ||
                   counts.longest_reaction_branch < counts.reaction_operations || counts.reaction_operations !== route.step_ids.length)) {
      const parts = [counts.reaction_operations + ' reaction operations', counts.longest_reaction_branch + ' on the longest reaction branch'];
      if (counts.final_isolation_operations != null) {
        parts.push(counts.final_isolation_operations + ' additional final isolation operations', counts.total_operations + ' total');
      } else if (counts.operation_limit != null) {
        parts.push('additional final isolation operations unassessed');
      }
      if (counts.operation_limit != null) {
        const status = {over_limit:'exceeded', within_limit:'within the declared budget', isolation_unassessed:'conditional on isolation'};
        parts.push('limit ' + counts.operation_limit + ' (' + status[counts.budget_status] + ')');
      }
      box.append(element('p', parts.join(' · '), 'scientific-note'));
    }
    const hasRouteScheme = ['linear_scheme', 'branched_scheme'].includes(route.drawing_status);
    if (route.image_url) {
      const label = route.drawing_status === 'branched_scheme'
        ? 'Follow arrows from top to bottom; read each reaction left to right. Parallel preparations join at their consuming step.'
        : hasRouteScheme
          ? 'Read left to right, then continue at the left of the next row.'
          : 'Declared route dependencies. Individual reaction schemes follow below.';
      const figure = reactionFigure(route, label);
      if (hasRouteScheme) figure.append(element('figcaption', label, 'route-scheme-caption'));
      box.append(figure);
    }
    scientificNotes(box, route.limitations);
    const flagged = checks.flatMap((check, i) => check.needsReview ? [i + 1] : []);
    if (flagged.length) box.append(element('p', 'Structural checks flagged ' +
      (flagged.length === 1 ? 'step ' : 'steps ') + flagged.join(', ') + ' for review.', 'scientific-note'));
    const graded = checks.map((check, i) => ({step:i + 1, precedent:check.precedent})).filter(item => item.precedent);
    if (graded.length) {
      const lowest = Math.min(...graded.map(item => item.precedent.evidence_rank));
      const weak = graded.filter(item => item.precedent.evidence_rank === lowest);
      const grades = [...new Set(weak.map(item => item.precedent.grade.replaceAll('_', ' ')))];
      box.append(element('p', 'Lowest recorded local precedent grade at ' + (weak.length === 1 ? 'step ' : 'steps ') +
        weak.map(item => item.step).join(', ') + ' (' + grades.join(', ') + ').', 'match-summary'));
    }
    if (route.drawing_warning) box.append(element('p', 'Route scheme unavailable: ' + route.drawing_warning, 'scientific-note'));
    route.step_ids.forEach((id, position) => {
      box.append(reactionCard(steps.get(id), sources, molecules, routeKey + ':' + id, position + 1, !hasRouteScheme, checks[position]));
      routed.add(id);
    });
    if (view.routes.length === 1) section.append(element('h3', title), box);
    else {
      const alternative = disclosure(title, routeKey, box);
      alternative.className += ' route-choice'; alternative.open = index === 0; section.append(alternative);
    }
  }
  const groups = new Map();
  for (const step of view.steps.filter(step => !routed.has(step.id))) {
    // Group only identical explicit reactions; do not infer chemical equivalence.
    const group = step.reaction_smiles && !step.after_step_ids.length ? step.reaction_smiles : step.id;
    if (!groups.has(group)) groups.set(group, []);
    groups.get(group).push(step);
  }
  if (groups.size) section.append(element('h3', view.routes.length ? 'Other reaction steps' : 'Reaction schemes'));
  let number = 0;
  for (const group of groups.values()) {
    const first = group[0];
    section.append(reactionCard(first, sources, molecules, key + ':' + first.id, ++number));
    if (group.length > 1) {
      const alternatives = element('div', '', 'condition-alternatives');
      group.slice(1).forEach((step, index) => alternatives.append(reactionCard(step, sources, molecules, key + ':' + step.id, index + 2, false)));
      section.append(disclosure('Alternative conditions (' + (group.length - 1) + ')', key + ':alternatives:' + first.id, alternatives));
    }
  }
  return section;
}

async function request(path, options = {}) {
  const response = await fetch(base + path, {
    ...options, headers: {'Content-Type': 'application/json', 'X-Scientific-Token': token, ...options.headers},
  });
  const data = await response.json();
  if (!response.ok) throw new Error(typeof data.detail === 'string' ? data.detail : JSON.stringify(data.detail));
  return data;
}

function disclosure(title, key, content) {
  const box = element('details', '', 'disclosure');
  box.dataset.key = key;
  box.append(element('summary', title), content);
  return box;
}

function sourcesPanel(turn) {
  const container = element('div');
  const sources = turn.structured_presentation?.sources || [];
  const linked = new Set();
  function link(row, title, href) {
    const a = element('a', title);
    a.href = href; a.target = '_blank'; a.rel = 'noopener noreferrer'; row.append(a);
  }
  for (const source of sources) {
    const row = element('div', '', 'source-card');
    link(row, source.title, source.url || source.artifact_url);
    row.append(element('p', source.locator, 'muted'));
    if (source.url) link(row, 'Saved excerpt', source.artifact_url);
    container.append(row); linked.add(source.artifact_ref);
  }
  for (const [index, ref] of (turn.answer.evidence_refs || []).entries()) {
    if (linked.has(ref)) continue;
    const row = element('div', '', 'source-card');
    link(row, 'Recorded evidence ' + (index + 1), base + '/conversations/' + identity + '/artifacts/' + encodeURIComponent(ref));
    container.append(row);
  }
  return container;
}

function answerDetails(turn) {
  const answer = turn.answer, view = turn.structured_presentation;
  const content = element('div', '', 'answer-detail-content');
  const notes = new Map();
  function addNote(text, scope = '') {
    if (typeof text !== 'string' || !text.trim()) return;
    const key = text.trim().replace(/\s+/g, ' ');
    if (!notes.has(key)) notes.set(key, {text:key, scopes:new Set(), global:false});
    const note = notes.get(key);
    if (scope) note.scopes.add(scope); else note.global = true;
  }
  (view?.molecules || []).forEach(molecule => molecule.limitations.forEach(text => addNote(text, molecule.name)));
  // A legacy answer without drawable steps still retains its route qualifications.
  if (!view?.steps?.length) (view?.routes || []).forEach(route => route.limitations.forEach(text => addNote(text, route.title)));
  if (notes.size) {
    content.append(element('h4', 'Notes'));
    const list = element('ul', '', 'scientific-notes');
    for (const note of notes.values()) {
      const label = note.global ? '' : [...note.scopes].join('; ') + ': ';
      list.append(element('li', label + note.text));
    }
    content.append(list);
  }
  if (view?.claims?.length) {
    content.append(element('h4', 'Findings'));
    const sources = new Map((view.sources || []).map(source => [source.id, source]));
    for (const claim of view.claims) {
      const row = element('div', '', 'attributed-claim');
      row.append(element('span', basisLabels[claim.basis] || claim.basis, 'basis basis-' + claim.basis), element('span', claim.text));
      for (const text of new Set(claim.limitations)) row.append(element('p', text, 'muted'));
      for (const id of new Set(claim.source_ids)) {
        const source = sources.get(id); if (!source) continue;
        const link = element('a', source.title);
        link.href = source.url || source.artifact_url; link.target = '_blank'; link.rel = 'noopener noreferrer';
        link.title = source.locator; row.append(link);
      }
      content.append(row);
    }
  }
  if (answer.evidence_refs?.length || view?.sources?.length) {
    content.append(element('h4', 'Sources'), sourcesPanel(turn));
  }
  if (!content.children.length) return null;
  const details = disclosure('Notes & sources', turn.id + ':details', content);
  details.className += ' answer-details';
  return details;
}

function answerCard(turn) {
  const card = element('article', '', 'assistant');
  let savedTimeline = null;
  const retrospective = !turn.structured_presentation?.error && turn.structured_presentation?.routes?.length > 0 && turn.structured_presentation?.steps?.length > 0;
  if (turn.progress?.length || runningStates.has(turn.status)) {
    const timeline = investigationTimeline(turn);
    if (retrospective && !runningStates.has(turn.status)) savedTimeline = disclosure('Investigation log', turn.id + ':log', timeline);
    else card.append(timeline);
  }
  if (turn.answer) {
    const answer = turn.answer;
    if (answer.partial) card.append(element('p', answer.recovery_notice ||
      'Incomplete result recovered after the time limit. Chemistry remains unreviewed.', 'error'));
    const view = turn.structured_presentation;
    const routeFirst = !view?.error && view?.steps?.length > 0;
    if (!routeFirst) card.append(formattedMessage(answer.answer_markdown, turn.answer_presentation));
    if (view && (view.error || view.steps?.length)) {
      card.append(showStructured(view, turn.id + ':science', turn.route_comparison));
    }
    if (routeFirst) card.append(formattedMessage(answer.answer_markdown, turn.answer_presentation));
    if (retrospective && turn.route_comparison) {
      const {coverage, shared_bond_count:count} = turn.route_comparison;
      const label = coverage === 'indeterminate' ? 'Target-bond tracing was incomplete. The extent of overlap between routes is unresolved.'
        : (coverage === 'partial' ? 'Partial target-bond tracing found at least ' : 'Complete target-bond tracing found ') +
          count + ' shared target-bond construction' + (count === 1 ? '.' : 's.');
      card.append(element('p', label, 'scientific-note'));
    }
    if (answer.uncertainties?.length) {
      const questions = element('section', '', 'answer-uncertainties');
      questions.append(element('h5', 'Open questions')); scientificNotes(questions, answer.uncertainties);
      card.append(questions);
    }
    const details = retrospective ? null : answerDetails(turn);
    if (details) card.append(details);
    if (savedTimeline) card.append(savedTimeline);
    if (answer.needs_user_input) card.append(element('p', 'Add the requested information below to continue.', 'muted'));
    const actions = element('div', '', 'answer-actions');
    const copy = element('button', 'Copy', 'copy-button'); copy.type = 'button';
    copy.setAttribute('aria-label', 'Copy answer');
    copy.onclick = async () => {
      const text = retrospective ? view.routes.map(route => route.title + '\n' + route.step_ids.map(id =>
        view.steps.find(step => step.id === id)?.reaction_smiles || '').join('\n')).join('\n\n') : answer.answer_markdown;
      try { await navigator.clipboard.writeText(text); copy.textContent = 'Copied'; }
      catch { copy.textContent = 'Unable to copy'; }
      setTimeout(() => { copy.textContent = 'Copy'; }, 2000);
    };
    actions.append(copy, element('span', 'Research answer · not independently reviewed'));
    card.append(actions);
  } else if (runningStates.has(turn.status)) {
    const progress = element('div', '', 'progress'); progress.id = 'live-progress';
    const line = element('div', '', 'progress-line');
    const label = element('span', 'Starting investigation…'); label.id = 'progress-label'; label.setAttribute('role', 'status');
    const elapsed = element('span', '', 'elapsed'); elapsed.id = 'elapsed';
    const spinner = element('span', '', 'spinner'); spinner.setAttribute('aria-hidden', 'true');
    line.append(spinner, label, elapsed);
    const caption = element('p', '', 'progress-caption'); caption.hidden = true;
    caption.id = 'progress-caption';
    progress.append(line, caption);
    card.append(progress);
  } else {
    const stopped = turn.status === 'cancelled';
    card.append(element('p', stopped ? 'Stopped. Your question and any saved evidence are preserved.' :
      'This investigation could not finish.', stopped ? 'muted' : 'error-message'));
    if (turn.error && !stopped) card.append(disclosure('Show details', turn.id + ':error', element('p', turn.error.message)));
  }
  return card;
}

function nearBottom() {
  const scroller = $('scroll-area');
  return scroller.scrollHeight - scroller.scrollTop - scroller.clientHeight < 160;
}
function toBottom() { $('scroll-area').scrollTop = $('scroll-area').scrollHeight; }
function renderConversation(data) {
  const firstLoad = conversation === null;
  conversation = data;
  document.title = data.title + ' · Scientific workspace';
  const signature = JSON.stringify(data.turns.map(t => [t.id, t.status, t.answer_ref, t.error]));
  if (signature !== displayed) {
    const follow = firstLoad || nearBottom();
    const position = $('scroll-area').scrollTop;
    const expanded = new Map(Array.from($('messages').querySelectorAll('details'))
      .filter(node => node.dataset.key).map(node => [node.dataset.key, Boolean(node.open)]));
    $('messages').replaceChildren();
    for (const turn of data.turns) {
      const question = element('div', '', 'user');
      const bubble = element('div', '', 'user-bubble'); bubble.append(formattedMessage(turn.question, turn.question_presentation));
      question.append(bubble);
      if (turn.question_presentation?.structures?.length) {
        const structures = element('div'); appendStructures(structures,turn.question_presentation);
        question.append(disclosure('View structure', turn.id + ':input', structures));
      }
      $('messages').append(question, answerCard(turn));
    }
    $('messages').querySelectorAll('details').forEach(node => {
      if (expanded.has(node.dataset.key)) node.open = expanded.get(node.dataset.key);
    });
    displayed = signature;
    if (follow) requestAnimationFrame(toBottom);
    else $('scroll-area').scrollTop = position;
  }
  updateControls();
}

function elapsedText(start) {
  const timestamp = Date.parse(start);
  if (!Number.isFinite(timestamp)) return '';
  const seconds = Math.max(0, Math.floor((Date.now() - timestamp) / 1000));
  return seconds >= 60 ? Math.floor(seconds / 60) + 'm ' + seconds % 60 + 's' : seconds + 's';
}
function activityLabel(event) {
  const names = {command_execution: 'Command', web_search: 'Web search', mcp_tool_call: 'Scientific tool',
    file_change: 'Saving investigation files', todo_list: 'Updating the plan'};
  const label = event.title || names[event.kind] || 'Agent activity';
  const failed = ['failed', 'item.failed', 'error', 'timed_out'].includes(event.status) || (Number.isInteger(event.exit_code) && event.exit_code !== 0);
  const status = failed ? 'failed' : ['completed', 'item.completed'].includes(event.status) ? 'finished' :
    ['cancelled', 'canceled'].includes(event.status) ? 'stopped' : 'running';
  return label + ' · ' + status + (Number.isInteger(event.exit_code) ? ' · exit ' + event.exit_code : '');
}
function investigationTimeline(turn) {
  const events = element('ol', '', 'investigation-timeline');
  events.dataset.turn = turn.id;
  events.setAttribute('aria-label', 'Investigation progress');
  if (runningStates.has(turn.status)) {
    events.id = 'live-timeline';
    events.setAttribute('role', 'log'); events.setAttribute('aria-live', 'polite');
    events.setAttribute('aria-relevant', 'additions text');
  }
  renderTimeline(events, turn.progress || []);
  return events;
}
function actionSummary(event) {
  const subject = (event.action_title || event.detail || event.title || '').replace(/\s+/g, ' ').trim();
  const failed = ['failed', 'item.failed', 'error', 'timed_out'].includes(event.status) ||
    (Number.isInteger(event.exit_code) && event.exit_code !== 0);
  if (failed) return 'Failed: ' + (subject || 'tool action');
  if (['cancelled', 'canceled'].includes(event.status)) return 'Stopped: ' + (subject || 'tool action');
  const finished = ['completed', 'item.completed'].includes(event.status);
  if (event.action_title) return (finished ? 'Completed: ' : 'Running: ') + subject;
  const verbs = {
    command_execution: ['Running', 'Ran'], custom_execution: ['Running', 'Ran'],
    web_search: ['Searching', 'Searched'], file_change: ['Updating', 'Updated'],
    mcp_tool_call: ['Calling', 'Called'], scientific_call: ['Checking', 'Checked'],
    literature_source: ['Reading', 'Read'], todo_list: ['Planning', 'Planned'],
  };
  return (verbs[event.kind] || ['Working on', 'Finished'])[finished ? 1 : 0] + ' ' + (subject || 'investigation');
}
function setTimelineText(node, text) {
  if (node.textContent !== text) node.textContent = text;
}
function createTimelineRow(key, update) {
  const row = element('li', '', 'timeline-entry');
  row.dataset.key = key;
  row.dataset.mode = update ? 'update' : 'action';
  if (update) {
    row.append(element('p', '', 'investigation-update'));
  } else {
    const action = element('details', '', 'timeline-action');
    action.dataset.key = key; action.open = false;
    const summary = element('summary');
    const icon = element('span', '', 'tool-icon'); icon.setAttribute('aria-hidden', 'true');
    summary.append(icon, element('span', '', 'tool-summary'));
    const content = element('div', '', 'action-details');
    const metadata = element('div', '', 'action-metadata');
    metadata.append(element('span', '', 'activity-status'));
    content.append(metadata, element('div', '', 'activity-detail'), element('div', '', 'activity-error'));
    content.append(element('pre', '', 'activity-detail activity-code'), element('pre', '', 'activity-detail activity-output'));
    action.append(summary, content);
    row.append(action);
  }
  return row;
}
function updateTimelineRow(row, event) {
  const signature = JSON.stringify(event);
  if (row.dataset.signature === signature) return;
  if (event.kind === 'agent_update') {
    setTimelineText(row.firstElementChild, event.detail || '');
  } else {
    const action = row.firstElementChild;
    const summary = action.firstElementChild;
    const content = action.lastElementChild;
    const metadata = content.firstElementChild;
    const icons = {command_execution:'›_', custom_execution:'›_', web_search:'⌕', file_change:'✎',
      mcp_tool_call:'◇', scientific_call:'◇', literature_source:'↗', todo_list:'☷'};
    const label = actionSummary(event);
    action.dataset.failed = String(label.startsWith('Failed:'));
    summary.title = label;
    setTimelineText(summary.firstElementChild, icons[event.kind] || '·');
    setTimelineText(summary.lastElementChild, label);
    setTimelineText(metadata.firstElementChild, activityLabel(event));
    const at = event.at ? new Date(event.at) : null;
    let timestamp = metadata.children[1];
    if (at && !Number.isNaN(at.getTime())) {
      if (!timestamp) { timestamp = element('time'); metadata.append(timestamp); }
      setTimelineText(timestamp, at.toLocaleTimeString([], {hour:'2-digit', minute:'2-digit', second:'2-digit'}));
      timestamp.setAttribute('datetime', at.toISOString());
    } else if (timestamp) timestamp.remove();
    let detail = event.detail || (!event.title ? 'The runtime did not provide action details.' : '');
    if (event.kind === 'mcp_tool_call') {
      if (event.item_id) detail += '\nCall ID: ' + event.item_id;
      if (Number.isFinite(event.duration_ms)) detail += '\nTool duration: ' + (event.duration_ms / 1000).toFixed(2) + 's';
    }
    setTimelineText(content.children[1], detail);
    content.children[1].hidden = !detail;
    setTimelineText(content.children[2], event.failure_detail || '');
    content.children[2].hidden = !event.failure_detail;
    setTimelineText(content.children[3], event.code_preview ? 'Executed code (preview):\n' + event.code_preview : '');
    content.children[3].hidden = !event.code_preview;
    setTimelineText(content.children[4], event.output_preview ? 'Recorded output (preview):\n' + event.output_preview : '');
    content.children[4].hidden = !event.output_preview;
  }
  row.dataset.signature = signature;
}
function renderTimeline(events, progress) {
  const signature = JSON.stringify(progress);
  if (events.dataset.signature === signature) return false;
  const rows = new Map(Array.from(events.children).map(row => [row.dataset.key, row]));
  const retained = new Set();
  for (const [index, event] of progress.entries()) {
    const key = events.dataset.turn + ':action:' + (event.activity_id || event.item_id || index);
    const update = event.kind === 'agent_update';
    let row = rows.get(key);
    if (row && row.dataset.mode !== (update ? 'update' : 'action')) { row.remove(); row = null; }
    if (!row) row = createTimelineRow(key, update);
    updateTimelineRow(row, event);
    retained.add(row);
    // Preserve disclosure focus, selection, and live-region history during polling.
    if (events.children[index] !== row) events.insertBefore(row, events.children[index] || null);
  }
  for (const row of Array.from(events.children)) if (!retained.has(row)) row.remove();
  events.dataset.signature = signature;
  return true;
}
function updateProgress() {
  const turn = active?.conversation_id === identity ? active : conversation?.turns.at(-1);
  const label = $('progress-label');
  if (label && turn && runningStates.has(turn.status)) {
    label.textContent = stopping === identity ? 'Stopping investigation…' :
      turn.status === 'preparing' ? 'Preparing your workspace…' : turn.status === 'queued' ? 'Starting investigation…' :
      turn.repair_attempts ? 'Refining the answer…' : 'Investigating…';
    $('elapsed').textContent = elapsedText(turn.created_at);
    const caption = $('progress-caption');
    if (caption) {
      if (turn.status === 'preparing') {
        const preparation = turn.preparation || {};
        const stages = {
          resolving: 'Locating the configured datasets…',
          metadata: 'Reading dataset metadata…',
          validating: 'Checking scientific code, dependencies and condition registry…',
          guidance: 'Preparing investigation context…',
          complete: 'Dataset checks complete. Starting the agent…',
        };
        let detail = stages[preparation.stage] || 'Preparing the scientific baseline before the agent starts…';
        if (preparation.stage === 'fingerprint_reused') {
          detail = `Dataset ${preparation.file_index} of ${preparation.file_count}: ${preparation.artifact} unchanged — reusing its verified checksum.`;
        }
        if (preparation.stage === 'fingerprinting') {
          const read = Number(preparation.bytes_read) || 0;
          const size = Number(preparation.size_bytes) || 0;
          const percent = size > 0 ? Math.min(100, Math.floor(100 * read / size)) : 0;
          detail = `Checking dataset ${preparation.file_index} of ${preparation.file_count}: ${preparation.artifact} — ` +
            `${percent}% (${(read / 1024 ** 3).toFixed(2)} / ${(size / 1024 ** 3).toFixed(2)} GiB read). ` +
            'Large datasets can take several minutes; the agent has not started yet.';
        }
        caption.hidden = false;
        caption.textContent = detail;
      } else {
        const times = (turn.progress || []).map(event => event.updated_at || event.at).filter(value => Number.isFinite(Date.parse(value)));
        const latest = times.sort((a, b) => Date.parse(a) - Date.parse(b)).at(-1);
        const since = latest || turn.created_at;
        const quiet = turn.status === 'running' && Date.now() - Date.parse(since) >= 60000;
        caption.hidden = !quiet;
        caption.textContent = quiet ?
          (latest ? 'Last recorded activity ' : 'No recorded activity for ') + elapsedText(since) +
            (latest ? ' ago. ' : '. ') + 'The runtime is still running; no new update has arrived.' :
          '';
      }
    }
    const events = $('live-timeline');
    const follow = nearBottom();
    const position = $('scroll-area').scrollTop;
    if (events && renderTimeline(events, turn.progress || [])) {
      if (follow) requestAnimationFrame(toBottom);
      else $('scroll-area').scrollTop = position;
    }
  }
  if (active) $('active-text').textContent = (stopping ? 'Stopping investigation' : 'An investigation is running') + ' · ' + elapsedText(active.created_at);
}
function resizeInput() {
  $('question').style.height = 'auto'; $('question').style.height = Math.min($('question').scrollHeight, 140) + 'px';
}
function updateControls() {
  $('history-only').hidden = !conversation?.read_only;
  $('form').hidden = !!conversation?.read_only;
  $('send').disabled = !loaded || submitting || !!active || !$('question').value.trim();
  $('send').hidden = !!active; $('cancel').hidden = !active;
  $('cancel').disabled = !!stopping; $('cancel').setAttribute('aria-label', stopping ? 'Stopping investigation' : 'Stop investigation');
  $('new').disabled = submitting; $('question').disabled = submitting;
  const busy = !loaded || submitting || !!active;
  modelSelect.disabled = busy || modelSelect.children.length < 2;
  effortSelect.disabled = busy || effortSelect.children.length < 2;
  $('global-activity').hidden = !active || active.conversation_id === identity;
  $('stop-active').disabled = !!stopping;
  $('composer-hint').textContent = submitting ? 'Sending…' : !loaded ? 'Connecting…' :
    active ? (stopping ? 'Stopping…' : 'You can write a follow-up while the agent works') : 'Enter to send · Shift + Enter for a new line';
  updateProgress();
}

async function list() {
  const rows = await request('/conversations'); $('saved').replaceChildren();
  for (const row of rows) {
    const button = element('button', '', 'saved');
    button.title = row.title;
    button.setAttribute('aria-current', identity === row.id ? 'page' : 'false');
    if (active?.conversation_id === row.id) { const dot = element('span', '', 'running-dot'); dot.setAttribute('aria-label', 'Running'); button.append(dot); }
    button.append(element('span', row.title, 'saved-title'));
    button.onclick = () => { if (!submitting) openConversation(row.id); }; $('saved').append(button);
  }
  if (!rows.length) $('saved').append(element('p', 'Your chats will appear here.', 'nav-label'));
}
async function loadConversation(id, epoch) {
  const data = await request('/conversations/' + id);
  if (epoch === navigation && id === identity) renderConversation(data);
}
async function poll() {
  clearTimeout(pollTimer);
  if (polling) { pollAgain = true; return; }
  polling = true;
  try {
    const previous = active;
    const version = activityVersion;
    const activity = await request('/activity');
    // A response begun before a submitted turn must not hide its Stop button.
    if (version === activityVersion) active = activity.active;
    if (stopping && active?.conversation_id !== stopping) stopping = null;
    updateControls();
    if (identity && (!conversation || active?.conversation_id === identity || previous?.conversation_id === identity ||
        runningStates.has(conversation.turns.at(-1)?.status))) await loadConversation(identity, navigation);
    if (previous?.conversation_id !== active?.conversation_id) await list();
    if ($('error').dataset.network === 'true') { $('error').textContent = ''; delete $('error').dataset.network; }
  } catch (error) {
    $('error').textContent = 'Connection interrupted. Retrying… ' + error.message;
    $('error').dataset.network = 'true';
  } finally {
    polling = false;
    pollTimer = setTimeout(poll, pollAgain ? 0 : active ? 1500 : 4000); pollAgain = false;
  }
}

function rememberDraft() { drafts.set(identity || 'new', $('question').value); }
function setSidebar(open) {
  sidebarOpen = open; $('app').classList.toggle('sidebar-closed', !open);
  $('sidebar').inert = !open; $('menu').setAttribute('aria-expanded', String(open));
}
async function openConversation(id) {
  rememberDraft(); identity = id; navigation++; conversation = null; displayed = '';
  const epoch = navigation; location.hash = id; $('intro').hidden = true;
  $('messages').replaceChildren(element('p', 'Loading conversation…', 'muted'));
  $('error').textContent = ''; $('question').value = drafts.get(id) || ''; resizeInput(); updateControls();
  if (matchMedia('(max-width:760px)').matches) setSidebar(false);
  try { await loadConversation(id, epoch); await list(); await poll(); }
  catch (error) { if (epoch === navigation) $('error').textContent = error.message; }
}
function newChat() {
  if (submitting) return;
  rememberDraft(); identity = null; navigation++; conversation = null; displayed = '';
  location.hash = ''; document.title = 'Scientific workspace'; $('messages').replaceChildren();
  $('intro').hidden = false; $('error').textContent = ''; $('jump-bottom').hidden = true;
  $('question').value = drafts.get('new') || ''; resizeInput(); updateControls();
  if (matchMedia('(max-width:760px)').matches) setSidebar(false);
  list().catch(error => { $('error').textContent = error.message; }); $('question').focus();
}
async function stopActive() {
  const target = active?.conversation_id;
  if (!target || stopping) return;
  stopping = target; updateControls(); $('error').textContent = '';
  try {
    const result = await request('/conversations/' + target + '/cancel', {method:'POST'});
    if (!result.cancellation_requested) stopping = null;
    await poll();
  } catch (error) { stopping = null; $('error').textContent = error.message; }
  updateControls();
}

$('new').onclick = newChat;
$('start-fresh').onclick = newChat;
$('menu').onclick = () => setSidebar(!sidebarOpen);
$('backdrop').onclick = () => { setSidebar(false); $('menu').focus(); };
document.addEventListener('keydown', event => { if (event.key === 'Escape' && matchMedia('(max-width:760px)').matches) { setSidebar(false); $('menu').focus(); } });
$('open-active').onclick = () => { if (active) openConversation(active.conversation_id); };
$('cancel').onclick = stopActive; $('stop-active').onclick = stopActive;
$('question').oninput = () => { resizeInput(); updateControls(); };
$('question').onkeydown = event => {
  if (event.key === 'Enter' && !event.shiftKey && !event.isComposing) {
    event.preventDefault(); if (!$('send').disabled) $('form').requestSubmit();
  }
};
document.querySelectorAll('[data-example]').forEach(button => { button.onclick = () => { $('question').value = button.dataset.example; resizeInput(); updateControls(); $('question').focus(); }; });
$('scroll-area').onscroll = () => { $('jump-bottom').hidden = !identity || nearBottom(); };
$('jump-bottom').onclick = toBottom;
window.addEventListener('hashchange', () => {
  const id = location.hash.slice(1);
  if (id === (identity || '')) return;
  if (/^[0-9a-f]{32}$/.test(id)) openConversation(id); else newChat();
});
$('form').onsubmit = async event => {
  event.preventDefault(); const question = $('question').value.trim();
  if (!question || !loaded || active || submitting || conversation?.read_only) return;
  const source = identity; submitting = true; activityVersion++; updateControls(); $('error').textContent = '';
  try {
    const turn = await request('/turns', {method:'POST', body:JSON.stringify({question, conversation_id:source, ...modelOverrides()})});
    $('question').value = ''; drafts.delete(source || 'new');
    activityVersion++;
    active = {conversation_id:turn.conversation_id, id:turn.turn_id, status:'queued', created_at:new Date().toISOString(), progress:[]};
    submitting = false; await openConversation(turn.conversation_id);
  } catch (error) {
    $('error').textContent = error.message; submitting = false;
    await poll(); // Discover and expose the running chat after a cross-tab race.
  }
  updateControls(); $('question').focus();
};

async function initialize() {
  setSidebar(!matchMedia('(max-width:760px)').matches);
  try {
    const config = await request('/config'); token = config.token;
    configureModels(config.model_options, config.research_settings?.requested?.reasoning_effort);
    $('environment').replaceChildren(element('p', 'Agent: ' + config.runtime), element('p', 'Default model · ' + config.model),
      element('p', 'Questions and tool context may be sent to your configured model provider. Investigation records stay local.'));
    if (config.research_settings) {
      const settings = config.research_settings;
      $('environment').append(element('p', 'Research defaults · ' + settings.profile +
        ' · reasoning ' + (settings.requested.reasoning_effort || 'inherited') +
        ' · web search ' + (settings.requested.web_search || 'inherited') +
        ' (requested; access is checked during each investigation).'));
    }
    if (config.artifacts) {
      const state = key => config.artifacts[key] ? 'present' : 'unavailable';
      $('environment').append(element('p', 'Local indexes for new chats · Route similarity ' +
        state('route_similarity_index') + ' · Route steps ' + state('route_step_index') + '.'));
    }
    active = (await request('/activity')).active; await list(); loaded = true; updateControls();
    const id = location.hash.slice(1);
    if (/^[0-9a-f]{32}$/.test(id)) await openConversation(id);
    else if (active) await openConversation(active.conversation_id);
    else await poll();
  } catch (error) { $('error').textContent = 'Unable to connect. ' + error.message; updateControls(); }
}
setInterval(updateProgress, 1000);
initialize();
