// Node 22+ and a running local game UI. Only local GETs reach the server.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {withBrowser} from './smoke-browser.mjs';
import {documentFixture, fixtureChecksum, fixtureZip} from './smoke-zip.mjs';
import {
  checkArchiveCopies, checkDraftConflicts, checkFolderPicker, checkModelSaves, checkRecovery, checkReportUpdates,
  pageTools, sampleArchive, simulateOutage,
} from './smoke-archive.mjs';
import {layoutChecks} from './smoke-layout.mjs';

const chrome = process.argv[2] ?? process.env.CHROME_BINARY;
const port = Number(process.argv[3] ?? 4176);
const options = new Set(process.argv.slice(4));
const audit = options.has('--audit');
const enabled = flag => audit || options.has(flag);
if (!chrome || chrome === '--help' || process.argv.includes('--help')) {
  console.log('Usage: node game-ui/smoke.mjs <chromium executable> [port] [--audit] [--isolated[=seed]] [--movie] [--generations] [--edits] [--models] [--performance] [--layout]');
  if (!chrome) process.exitCode = 2;
} else {
  assert.ok(Number.isInteger(port) && port > 0 && port <= 65535, 'Expected a local port number');
  assert.ok(port !== 4174 && port !== 4175, 'Use a non-reserved Game UI port');
  const supported = ['--audit', '--models', '--edits', '--movie', '--layout', '--performance', '--generations'];
  let isolated;
  for (const arg of options) {
    if (supported.includes(arg)) continue;
    if (!/^--isolated(?:=[0-9a-fA-F]{8})?$/.test(arg))
      throw Error('Unknown browser test option or invalid seed. See --help.');
    if (isolated) throw Error('Use only one --isolated option.');
    isolated = arg;
  }
  const modes = ['--layout', '--performance', '--generations'].filter(enabled);
  if (!modes.length || ['--models', '--edits', '--movie'].some(enabled)) modes.unshift('workspace');
  const archive = isolated || audit || modes.includes('--layout') ? sampleArchive(isolated?.split('=')[1]) : undefined;
  if (archive) console.log('Sample archive', ...archive.names, 'replay with --isolated=' + archive.seed);
  const url = new URL(`http://127.0.0.1:${port}/`);
  // Each suite has a fresh profile. Navigation, locale and download state
  // must not carry across suites or touch the interactive Chrome window.
  for (const mode of modes) await smoke(resolve(chrome), url, mode, archive);
  if (audit) console.log('Browser audit passed using isolated samples. No live jobs or provider calls.');
}

function handoffV2Fixture() {
  const runs = ['fixture', 'one', 'two'];
  const run_files = Object.fromEntries(runs.map(id => [id, {
    name: 'Même nom', target: id === 'one' ? 'T-50' : 'T-1', available: ['run_provenance'],
    missing: id === 'two' ? ['conditioning_input_missing'] : [],
  }]));
  const candidates = Array.from({length: 103}, (_, i) => {
    const id = i === 101 ? 'one' : i === 102 ? 'two' : 'fixture';
    return {
      candidate_id: id + '-id-' + i, run_id: id, example_id: [0, 101].includes(i) ? 'Été' : 'Sample ' + i,
      decoded_design_sha256: i.toString(16).padStart(64, 'a'),
      original_run_name: run_files[id].name, original_run_id: 'saved-' + id, target: run_files[id].target,
      disease: 'Étude', entry_id: 'TEST', target_chain: 'A', modality: 'protein', designed_chains: 'B',
      identity_status: i === 1 ? 'blocked' : 'verified', identity_blocker: i === 1 ? 'unreadable' : '',
      selectable: i !== 1, suggested: i === 0, components: i === 0 ? [{
        chain: 'B', role: 'designed', modality: 'protein', synthesis_method: 'Recombinant (E. coli pET)',
        aa_seq_native: 'AC', aa_seq_tagged: 'MGSSHHHHHHSSGENLYFQGAC',
        length_aa: 2, mw_da_tagged: 2460.6, pi_theoretical: 6.58, ext_coeff_m1cm1: 1490, disulfide_basis: 'unrecorded',
        redox_guidance: 'Disulfide status requires confirmation. Review DTT/TCEP use.',
        tagged_sequence_file: 'sequences_tagged.fasta', auto_qc_flags: 'WARN: Odd number of Cysteines (1)',
      }] : i === 101 ? [{
        chain: 'B', role: 'designed', modality: 'protein', synthesis_method: '',
        aa_seq_native: 'AC', aa_seq_tagged: '', tagged_sequence_file: '',
        auto_qc_flags: 'WARN: Confirm synthesis method before assigning tag and construct metrics',
      }] : [], metrics: [], refolds: [], refold_status: 'unresolved',
      screen_status: 'unverified', evidence: [], experimental: {scope: 'none', status: 'not_recorded'},
      pdbcheck_status: i === 1 ? 'unresolved' : i === 102 ? 'review' : 'pass',
      pdbcheck_steric: i === 1 ? '' : 0, pdbcheck_tight: i === 102 ? 1 : 0,
      calibrated_bond_angle_status: i === 101 ? 'fail' : i === 1 ? 'unresolved' : 'pass',
      calibrated_bond_angle_measured: i === 1 ? 3 : 4, calibrated_bond_angle_total: 4,
      calibrated_bond_angle_unmeasurable: i === 1 ? 1 : 0,
      calibrated_bond_angle_outliers: i === 101 ? 1 : 0, calibrated_bond_angle_threshold_sigma: 4,
      calibrated_bond_angle_outlier_limit: 0, calibrated_bond_angle_reference_match: i === 1 ? '' : true,
      computational_review_status: i === 1 ? 'untested' : 'reviewed',
      computational_verdict: i === 101 ? 'fail' : i === 1 ? 'untested' : 'unresolved',
      computational_measurement_sets: i === 1 ? 0 : 2,
      computational_review: {scope: 'computational', measurements: i === 1 ? [] : [{method: 'pdbcheck'}, {method: 'geometry'}]},
      scientific_qualification_status: i === 101 ? 'verified_fail' : 'incomplete',
      scientific_qualification_blockers: i === 101 ? 'target_interface_carrier_only' : 'refold_criterion_unresolved',
      target_interface_accession: i === 101 ? 'TEST' : '', target_interface_intended_pairs: i === 101 ? 0 : '',
      target_interface_carrier_pairs: i === 101 ? 17 : '',
      completeness: i === 0 || i === 1 || i >= 101 ? 'incomplete' : 'complete',
      gaps: i === 0 || i === 1 || i >= 101 ? ['fixture_gap'] : [], available_inputs: [], artifacts: [],
      available_files: i === 1 ? [] : i === 0 ? ['generated_design', 'proposed_production_sequences'] : ['generated_design'],
      design_file: 'design.cif',
      missing_files: i === 1 || i === 101 ? ['fixture_file_missing'] : [],
    };
  });
  return {runs, run_files, candidates, archive_revision: 'b'.repeat(64),
    response_fields: {Review: {'Review.review_notes': 'Review notes', 'Review.reviewer': 'Reviewer'}},
    counts: {total: candidates.length, suggested: 1, incomplete: 4, blocked: 1}};
}

function handoffV2Receipt() {
  return {candidate_index: 1, component_index: 1, generated_design: 2, designed_sequence: 2,
    proposed_production_sequences: 1, cif_derived_molecular_graph: 0, isomeric_smiles: 0, laboratory_workbook: 1,
    package_guide: 1, full_run_generation_report: 1, evidence_status: 1, recorded_metrics: 2, method_evidence: 0,
    conditioning_input: 0, refold_prediction: 0, refold_confidence: 0, research_trace: 0,
    submission_note: 1, handoff_summary: 1, recipient_guide: 1, manifest: 1,
    run_provenance: 5, refold_record: 1, experimental_records: 1, candidate_assessments: 1,
    matched_saved_molecular_graph: 1, saved_ligand_nomination: 0, other_verified_artifacts: 2};
}

// Match the shared setup and review pages without starting a workflow or submitting a job.
function workflowPage(path, report) {
  if (path.endsWith('/step/unavailable')) return '<!doctype html><p>Temporarily unavailable</p>';
  if (/\/step\/llm(-notice)?$/.test(path)) return `<!doctype html><form class="landing">
    <div class="title-row"><nav class="step-nav">
      <button type="submit" name="__nav" value="back">Back</button>
      <button type="submit" name="__nav" value="forward">Forward</button>
    </nav></div>
    <section>
      <div class="llm-ask"><textarea name="llm_question" class="llm-question">Draft</textarea><div class="llm-ask-actions">
        <button type="button" class="llm-add-structures">Add selected structures</button>
        <button type="submit" name="next" value="ask" formnovalidate>Submit question</button></div></div>
      <h2>LLM search</h2>
      <div class="ticks llm-search">
        <label><input type="checkbox" name="all_models" value="yes">Search every listed model (With saved API Key)</label>
        <label><input type="checkbox" name="model" value="nvidia|test" data-saved="yes">NVIDIA Test</label>
        <label><input type="checkbox" name="model" value="openrouter|test" data-saved="yes">OpenRouter Test</label>
      </div>
      <div class="ticks llm-grok-bot"><label><input type="checkbox" name="model" value="grokbot|chief-of-staff"
        data-saved="no">Grok Bot</label><p class="hint">No API key. Submit question pastes this box into the open Chief of Staff chat in Grok Bot and returns the reply here.</p></div>
      <p class="llm-searches">
        <button type="submit" name="next" value="missing" formnovalidate>First search: find structures the program search missed</button>
        <button type="submit" name="next" value="rank" formnovalidate>Research: All found structures by highest value targets for generation</button>
      </p>
      ${path.endsWith('-notice') ? '<p class="notice">Tick a model for the search.</p>' : ''}
      <p class="notice">Other notice</p>
      <ul class="campaign"></ul><div class="structure-rows"><input type="checkbox" name="pick" value="1" checked></div>
    </section>
    <div class="page-actions-top"><button type="submit" name="__nav" value="start">Return to start page</button>
      <button type="submit" name="__nav" value="fresh">Restart Server</button>
      <button type="submit">Download Structures</button></div>
    </form><script>
      document.querySelector('[name=all_models]').onchange = event => {
        for (const box of document.querySelectorAll('.llm-search [name=model]')) box.checked = event.target.checked;
      };
      document.querySelector('.llm-add-structures').onclick = () => document.querySelector('textarea').value += ' #1';
    </script>`;
  if (/\/step\/(choose|review|checks|boards|overview|categories|outcomes|options|target)$/.test(path)) {
    const step = path.split('/').pop();
    const overview = name => step !== 'overview' ? '' : `
      <ul class="status-grid"><li>First status</li><li>Second status</li></ul>
      <input type="radio" id="${name}-one" name="${name}" checked><label for="${name}-one">One</label>
      <input type="radio" id="${name}-two" name="${name}"><label for="${name}-two">Two</label>
      <div class="axis-panels"><div class="axis-panel">One</div><div class="axis-panel">Two</div></div>`;
    const list = `<ul class="campaign"><li>Options</li></ul>
      <div class="structure-view"><label>Filter<input name="filter"></label></div>
      <div class="structure-rows"><label><input type="checkbox" name="pick" value="1">Example</label></div>`;
    const bodies = {
      target: '<section class="panel-focus"><input name="target_name"></section>',
      choose: '<div class="llm-ask"><label>Question<textarea name="draft">Private entry</textarea></label></div>' +
        '<button type="button" disabled>Disabled option</button><div hidden><button>Hidden option</button></div>' +
        '<ol class="llm-results"><li>Reply</li></ol>' + list,
      review: list,
      boards: `<section class="atom-views">
        <h2>Structures</h2><p class="hint">Display help</p>
        <div class="atom-options">
          <label class="atom-sample">Display<select id="atom-representation"><option>atoms</option></select></label>
          <label class="atom-sample">Color<select id="atom-color-mode"><option>secondary</option><option>role</option></select></label>
          <label class="atom-sample">Design<select id="atom-sample"><option value="0">One</option><option value="1">Two</option><option value="2">Three</option></select></label>
        </div>
        <p data-role-colors hidden>Role</p><div data-secondary-colors>Secondary</div>
        <p class="atom-title"></p>
        <style>.atom-stage { position: relative; height: 90px; }</style>
        <div class="atom-grid">${['disease', 'complex', 'binder'].map(name => `<figure>
          <div class="atom-stage" id="atom-${name}"></div>
          <p class="atom-tools"><button type="button" class="atom-reset">Reset view</button>
            <button type="button" class="atom-full" hidden>Full screen</button></p><p class="atom-hover"></p><p class="atom-status"></p>
          ${name === 'complex' ? '<fieldset class="atom-refine"><legend>After this design</legend></fieldset>' : ''}
        </figure>`).join('')}</div>
        <script id="atom-catalog" type="application/json">${JSON.stringify(['First', 'First', 'Second'].map((title, i) =>
          ({title, sample: i === 1 ? 'other' : 'same', disease_token: 'd' + i, complex_token: 'c' + i,
            disease_chains: ['A'], target_chains: [], binder_chains: ['A']})))}</script>
        <script src="/assets/secondary.js"></script><script src="/workflow/live/demo/viewer/3dmol.js"></script>
        </section>
        <section class="screen-board-page"><h2>Panel closed</h2>
        <style>
          .axis-panel { display: none }
          .axis-board > input:first-of-type:checked ~ .axis-panels > :first-child,
          .axis-board > input:last-of-type:checked ~ .axis-panels > :last-child { display: block }
        </style>
        ${['First', 'Second'].map(name => `<article class="axis-board"><h3>${name}</h3><p>Summary</p>
          <div data-candidate-decisions><table><caption>Another verdict</caption></table></div>
          <div data-candidate-decisions><table><caption>Saved candidate verdicts · Element-dependent bond lengths</caption></table></div>
          ${overview(name)}
        </article>`).join('')}</section>`,
      categories: `<section data-screening-methods>
        ${['gravy','clashes','protein_charge','ensembl_paralog','mmseqs','fastsolv'].map(key =>
          `<label><input type="checkbox" name="screen_method" value="${key}" checked><strong>${key}</strong></label>`).join('')}
        </section><section class="screen-board-page"><h2>Results board</h2><p class="hint">Checks</p>
        ${['First','Second'].map((name, i) => `<article class="axis-board"><h3>${name}</h3>
          <ul class="status-grid">
            <li class="chip chip-untested"><span>Paralog</span><strong>Not decided</strong></li>
            <li class="chip chip-untested"><span>ADA</span><strong>Not decided</strong></li>
            <li class="chip chip-clear"><span>Plasma hub</span><strong>Clear (declared)</strong></li>
          </ul>
          <input type="radio" id="${name}-original" checked><label for="${name}-original">Paralog</label>
          <div class="axis-panels" data-saved-methods='${i ? '{}' : '{"gravy":"reported","protein_charge":"partial","mmseqs":"untested"}'}'>
            <article class="axis-panel"><h3>Paralog</h3><p class="axis-status">Not decided</p>
              ${i ? '' : '<svg class="scale-chart"></svg>'}</article>
          </div>
          ${i ? '' : `<div data-candidate-decisions><table><caption>Saved candidate verdicts · clashes</caption>
            <tbody><tr><td data-decision="undecided">Undecided</td></tr></tbody></table></div>
            <section data-catalogue-history><ul><li><strong>ensembl_paralog</strong> (reported). Entry</li>
              <li><strong>fastsolv</strong> (skipped). No result</li></ul></section>`}
        </article>`).join('')}</section>`,
      outcomes: `<section data-screening-methods>
        ${['gravy','protein_charge','bond_length','esmfold2','fastsolv','contact_surface'].map(key =>
          `<label><input type="checkbox" name="screen_method" value="${key}"><strong>${key}</strong></label>`).join('')}
        </section><section class="screen-board-page"><article class="axis-board"><h3>First</h3>
          <ul class="status-grid"><li class="chip chip-clear"><span>Paralog</span><strong>Clear</strong></li></ul>
          <div class="axis-panels" data-saved-methods='{"bond_length":"partial"}'>
            <article class="axis-panel"><h3>Paralog</h3><p class="axis-status">Clear</p></article>
          </div>
          ${Object.entries({gravy: ['pass'], protein_charge: ['fail'], bond_length: ['pass'],
            esmfold2: ['pass','pass'], fastsolv: ['pass','undecided'], contact_surface: ['pass','fail']})
            .map(([key, rows]) => `<div data-candidate-decisions><table><caption>Saved candidate verdicts · ${key}</caption>
              <tbody>${rows.map(state => `<tr><td><strong data-decision="${state}">${state}</strong></td></tr>`).join('')}</tbody>
            </table></div>`).join('')}
        </article></section>`,
      checks: '<div class="results-save">Downloads</div><section class="screen-board-page"><h2>Panel closed</h2></section>' +
        '<section data-retired-screen-history>History</section><section data-screening-methods><input type="checkbox" name="sample"></section>' +
        '<section data-validation-checks><select data-validation-scope><option>Example</option></select></section>',
      options: '<section class="panel-focus"><input name="example"></section>',
    };
    return `<!doctype html><main><form class="landing" method="post" action="/workflow/live/step/restart">
      <div class="title-row"><h1>Standalone</h1><nav class="step-nav">
        <button type="submit" name="__nav" value="back" formnovalidate>Back</button>
      </nav></div><p class="step-title">${step === 'target' ? 'Choose a biological target' : ['boards', 'overview'].includes(step) ? '' : 'Options'}</p>
      ${step === 'overview' ? bodies.boards : bodies[step]}
      <div class="page-actions-top"><button type="submit" name="__nav" value="fresh" formnovalidate>Restart</button>
      <button type="submit">Continue</button></div></form></main>`;
  }
  if (path.endsWith('/step/original')) return `<!doctype html><form class="landing">
    <div data-binder-settings="review" data-modified-available="false">
      <input type="hidden" name="generate_with" value="original">
      <p data-binder-summary></p><button type="button" data-open-model>Review in Power-Ups / Models</button>
    </div></form>`;
  if (path.endsWith('/step/finished')) return `<!doctype html><form class="landing">
    <a href="/workflow/live/structure/report/${'a'.repeat(32)}" download="sample.pdf">Download generation report (PDF)</a>
    <style>
      .results-panel,[hidden] {display:none}
      #results-tab-human:checked ~ .results-panel-human, #results-tab-dynamics:checked ~ .results-panel-dynamics {display:block}
    </style>
    <section class="results-tabbed" id="original-structure-folding">
      <input type="radio" name="results-tab" id="results-tab-binder" value="binder" checked>
      <input type="radio" name="results-tab" id="results-tab-human" value="human">
      <label for="results-tab-human">HUMAN</label>
      <input type="radio" name="results-tab" id="results-tab-dynamics" value="dynamics">
      <label for="results-tab-dynamics">Dynamics</label>
      <div class="results-panel results-panel-human"><input name="human_names"></div>
      <div class="results-panel results-panel-dynamics">
        <input type="radio" name="dynamics_task" value="forward" checked>
        <input type="radio" name="dynamics_task" value="iid">
      </div>
    </section>
    <a href="/other" download="other.txt">Another file</a></form>`;
  const review = path.endsWith('/step/1') || path.endsWith('/step/2');
  const retry = path.endsWith('/step/retry');
  const setup = review ? '<p class="step-title">Confirm inference</p>' : `<div class="title-row"><nav class="step-nav">
    <button type="button" class="nav" disabled>Back</button>
    <button type="submit" class="nav" name="__nav" value="forward" formnovalidate>Forward</button>
    </nav></div><div data-disease-only>
    <input name="disease" required><input name="catalog"></div>
    <p class="hint" data-disease-only>For aging research <button type="button" class="nav" data-open-longevity
      data-longevity-action="longevity-search" ${retry ? 'data-longevity-retry' : ''}>Open in Longevity</button></p>
    ${retry ? '<p class="notice">Check your files.</p><input type="hidden" name="longevity_search" value="yes">' : ''}
    <div class="uploads"><label class="field">Structures<input type="file" name="target_structure" multiple></label>
    <label class="field">CSV<input type="file" name="structures_csv"></label>
    <div class="ticks wide"><label><input type="checkbox" name="confirm_inference" value="yes">
      Confirm inference without another prompt (useful for uploaded targets)</label></div></div>
    <button type="button" class="nav" data-open-power>Manage API keys in Power-Ups / Models</button>`;
  const navigation = review ? '' : `<button type="submit" class="nav" name="__nav" value="start" formnovalidate>Return to start page</button>
    <button type="submit" class="nav" name="__nav" value="fresh" formnovalidate>Restart Server</button>`;
  const evidence = path.endsWith('/step/2') ? `<template data-longevity-evidence>
    <details class="longevity-studies" open><summary>Reviews</summary>
      <select data-longevity-question><option value="first">First</option><option value="second">Second</option></select>
      <div data-longevity-reviews="first">First review</div>
      <div data-longevity-reviews="second" hidden><a href="#longevity-study-1">Second review</a></div>
    </details>
    <details class="longevity-studies" id="longevity-papers"><summary>Papers</summary>
      <p id="longevity-study-1">Sample paper</p></details>
  </template>` : '';
  const fields = review
    ? {local_workers: 'custom', local_workers_custom: '3', remote_workers: '4', remote_workers_custom: ''}
    : {where: 'local', hosts: '', remote_dir: 'disease_runs',
       local_workers: 'every', local_workers_custom: '', remote_workers: 'every', remote_workers_custom: ''};
  const hidden = Object.entries(fields).map(([name, value]) =>
    `<input type="hidden" name="${name}" value="${value}">`).join('');
  const binderFields = review
    ? '<input type="hidden" name="generate_with" value="modified">'
    : `<input type="hidden" name="binder_kind" value="protein">
      <input type="hidden" name="modified_ckpt" value="">
      <input type="hidden" name="hotspots" value="">`;
  const editLink = '<button type="button" data-open-edits>Hotspots in Manual Edits</button>';
  const binderSettings = `<section data-binder-settings="${review ? 'review' : 'setup'}"
    ${review ? 'data-modified-available="true"' : ''}>
    ${review ? '' : '<h2>Binder and model</h2>'}
    ${binderFields}<p data-binder-summary></p>
    <button type="button" class="nav" data-open-model>Edit in Power-Ups / Models</button>
    ${review ? '' : editLink}</section>`;
  const edits = review ? `<div data-edit-summary data-manual-entry="">${editLink}</div>
    <section data-hotspot-preview="example"><details><summary>Review</summary>Sample</details></section>` : '';
  const directories = review ? '' : `<section data-structure-directories>
    <input type="hidden" name="out_dir" value="D:/disease_runs">
    <input type="hidden" name="download_dir" value="D:/disease_runs">
    <p class="hint" data-directory-summary></p>
    <button type="button" class="nav" data-open-directories>Edit in Structures</button></section>`;
  const benchmarks = report.rows.flatMap(row => Object.entries(row).map(([name, value]) =>
    `<input type="hidden" name="benchmark_${name}" value="${value}">`)).join('');
  const reportSettings = `<section data-report-settings>
    <div data-report-fields hidden><input type="hidden" name="report_editor" value="yes">
    ${report.enabled ? '<input type="hidden" name="generation_pdf" value="yes">' : ''}${benchmarks}</div>
    <p data-report-summary></p>
    <button type="button" class="nav" data-open-pdf>Edit in PDF Report</button></section>`;
  return `<!doctype html><body style="margin:0"><form class="landing" method="post" action="/workflow/live/">
    ${setup}${binderSettings}${edits}${reportSettings}
    <section data-machine-settings="${review ? 'workers' : 'setup'}">${hidden}
    <p data-machine-summary></p><button type="button" class="nav">Edit in Machines</button></section>
    ${directories}${evidence}<div class="page-actions-top">${navigation}<button type="submit">Continue</button></div>
    <div id="run-status" hidden><p id="run-status-label"></p>
      <progress id="run-progress" value="0" max="1"></progress></div></form>`;
}

// A folder and a nested file. No directory request reaches the filesystem.
function testDirectories(data) {
  if (data.history_only) return {reports: [{label: 'Saved sample', lines: ['Example <report>']}]};
  const root = 'D:/disease_runs', folder = root + '/Batch 1', file = folder + '/summary.txt';
  const start = !data.out_dir || data.out_dir === 'disease_runs' ? root : data.out_dir;
  const selected = data.pick === file ? file : '';
  const output = selected ? folder : data.pick || start;
  const follows = !data.download_dir || data.download_dir === data.out_dir;
  const query = data.pick && !selected ? '' : (data.query || '').trim();
  const entries = [];
  if (!data.paths_only) {
    if (output === folder) entries.push({kind: 'parent', path: root});
    if (output === root && !query) entries.push({kind: 'dir', path: folder});
    if ((output === folder || query) && 'summary.txt'.includes(query)) entries.push({kind: 'file', path: file});
  }
  return {out_dir: output, download_dir: follows ? output : data.download_dir,
    generation_archive: output + '/generations', query, selected, entries, hint: selected || 'Sample entries'};
}

function testSettings() {
  const providers = ['Grok', 'Claude', 'OpenAI', 'NVIDIA', 'OpenRouter'].map(label => {
    const id = label.toLowerCase();
    const choices = [1, 2].map(n => ({id: id + '-' + n, label: label + ' ' + n}));
    return {id, label, selected: choices[0].id, choices};
  });
  const keys = Object.fromEntries(providers.map(({id}) => [id, {slots: [], revision: 'r0'}]));
  keys.openrouter.slots.push({model: 'openrouter-1'});
  return {providers, keys, keyError: '', checkpoint: {checkpoint: 'Test checkpoint', revision: ''}};
}

async function smoke(binary, url, mode, archive) {
  const html = await fetch(url, {redirect: 'error', signal: AbortSignal.timeout(15000)});
  assert.ok(html.ok, 'The local workspace did not load');
  const page = await html.text();
  assert.ok(page.includes('id="workspace-panel"'), 'Expected the Game UI launcher');
  const originalScripts = new Set([
    '/assets/3dmol.js', '/assets/secondary.js', '/assets/instruments.js',
    '/mp4.js', '/movie.js', '/records.js', '/viewer.js', '/game.js',
  ]);
  await withBrowser(binary, async ({send, call, events, waitFor, profile}) => {
    let errors = 0;
    const aiRequests = [];
    const saveRequests = [];
    const keyRequests = [];
    const modelRequests = [];
    const historyRequests = [];
    const workflowRequests = [];
    let independent = false;
    let attached = false;
    let legacy = false;
    let failLocale = false;
    let testLanguage = false;
    let testHandoffV2 = false;
    let archiveSize = 0;
    let outage;
    let previewPDF;
    const handoffModes = [];
    const referenceLookups = [];
    const validationRequests = [];
    const benchmarks = {
      initial: {name: 'Sample comparison', method: 'Original method', passed: '2', total: '7',
        source: 'Sample report', targets: 'One | 1 | 3\nTwo | 1 | 4'},
      edited: {name: 'Draft comparison', method: 'New method', passed: '3', total: '10',
        source: 'Draft report', targets: 'North | 1 | 4\nSouth | 2 | 6'},
    };
    const initialReport = {enabled: false, rows: [benchmarks.initial]};
    let settings;
    events.on('Runtime.exceptionThrown', ({params:{exceptionDetails}}) => {
      errors++;
      const {exception,text,lineNumber,columnNumber,stackTrace}=exceptionDetails;
      const frames=(stackTrace?.callFrames || []).slice(0,4).map(frame=>{
        const source=frame.url.split(/[?#]/)[0].split('/').at(-1) || 'page';
        return source+':'+(frame.lineNumber+1)+':'+(frame.columnNumber+1);
      });
      console.error('Page exception',exception?.className || text,frames.join(' ← ') || [lineNumber,columnNumber]);
    });
    events.on('Fetch.requestPaused', ({params: {request, requestId}}) => {
      const target = new URL(request.url);
      // Keep the origin check outside the fixture routes. A new mock cannot
      // accidentally permit an external service or a second launcher.
      if (target.origin === url.origin) {
        const stub = (value, responseCode = 200, type = 'application/json') => send('Fetch.fulfillRequest', {
          requestId, responseCode, responseHeaders: [{name: 'Content-Type', value: type}],
          body: Buffer.from(type.startsWith('text/') ? value : JSON.stringify(value)).toString('base64'),
        });
        if (outage && request.method === 'GET' && outage(target.pathname, stub)) return;
        if (legacy && target.pathname === '/') {
          stub(readFileSync(new URL('./index.html', import.meta.url), 'utf8'), 200, 'text/html');
        } else if (legacy && target.pathname.endsWith('.js') && !originalScripts.has(target.pathname)) {
          stub({}, 404);
        } else if (legacy && target.pathname === '/api/workflow' && request.method === 'GET') {
          stub({running: true, ready: true, url: '/workflow/live/'});
        } else if (archiveSize && target.pathname === '/api/library') {
          const runs = Array.from({length: archiveSize}, (_, i) => ({
            id: 'id' + i, name: 'Example ' + i, disease: 'group' + i % 10,
            target: 'X', binder: 'sample', savedAt: '2026-01-01',
          }));
          const diseases = runs.map(({disease}, i) => ({name: disease + ' folder ' + i, targets: ['First', 'Second']}));
          const structures = diseases.map(({name}, i) => ({
            id: 'file' + i, disease: name, target: 'Second', name: 'Sample ' + i + '.cif',
          }));
          stub({runs, structures, diseases, revision: String(archiveSize)});
        } else if (archiveSize && target.pathname.startsWith('/api/reports/')) {
          stub({reports: []});
        } else if (testLanguage && target.pathname === '/api/library') {
          stub({runs: [
            {id: 'fixture', disease: 'Demo', name: 'Example', target: 'X', savedAt: '2026-01-01'},
            {id: 'one', disease: 'Demo 2', name: 'Test 10', target: 'X', binder: 'sample', savedAt: '2025-12-02'},
            {id: 'two', disease: 'Demo 10', name: 'Test 2', target: 'X', binder: 'sample', savedAt: '2025-12-01'},
          ],
            structures: [
              {id: 'a', runId: 'fixture', disease: 'Demo', target: 'X', name: 'Été.txt'},
              {id: 'b', runId: 'two', disease: 'Demo 10', target: 'X', name: 'Été.txt'},
            ], diseases: [], revision: 'fixture-library'});
        } else if (testLanguage && target.pathname === '/api/reports/fixture') {
          stub({reports: [
            {id: 'a', category: 'generation', name: 'Résumé.txt'},
            {id: 'b', category: 'generation', name: 'Another.txt'},
            {id: 'c', category: 'pdf', name: 'Résumé.pdf'},
            {id: 'd', category: 'screening', name: 'Screen.txt'},
            {id: 'e', category: 'refolding', name: 'Confidence.txt'},
            {id: 'f', category: 'human', name: 'Protocol.txt'},
            {id: 'g', category: 'dynamics', name: 'Dynamics.txt'},
          ]});
        } else if (testLanguage && /^\/api\/reports\/fixture\/[de]$/.test(target.pathname)) {
          stub({preview: target.pathname.endsWith('/d') ? 'First preview' : 'Second preview'});
        } else if (testLanguage && target.pathname === '/api/pdf' && request.method === 'POST') {
          const payload = JSON.parse(request.postData);
          assert.deepEqual(payload.runs, ['fixture']);
          assert.equal(payload.language, 'fr-CA');
          send('Fetch.fulfillRequest', {requestId, responseCode: 200, body: previewPDF,
            responseHeaders: [{name: 'Content-Type', value: 'application/pdf'}]});
        } else if (testHandoffV2 && target.pathname === '/api/wet-lab-handoff/preview' && request.method === 'POST') {
          const data = handoffV2Fixture();
          const payload = JSON.parse(request.postData);
          referenceLookups.push(payload.lookup_missing_references);
          if (payload.lookup_missing_references === true) {
            assert.deepEqual(payload, {runs: data.runs, lookup_missing_references: true});
            data.archive_revision = 'c'.repeat(64);
            const candidate = data.candidates[101];
            candidate.public_reference_status = 'alternate_mapping';
            candidate.computational_review.public_target_reference = {
              status: 'alternate_mapping', scope: 'deposited_target_only',
              deposited_accessions: ['P12345'], sifts_accession: 'Q12345',
            };
          } else {
            assert.deepEqual(payload, {runs: data.runs});
          }
          if (referenceLookups.length >= 5) {
            const candidate = data.candidates[101];
            candidate.computational_review.measurements.push({method: 'newly_saved_screen'});
            candidate.computational_measurement_sets = candidate.computational_review.measurements.length;
          }
          if (referenceLookups.length >= 6) {
            data.archive_revision = 'e'.repeat(64);
            data.candidates[0].decoded_design_sha256 = 'f'.repeat(64);
          }
          stub(data);
        } else if ((testHandoffV2 || testLanguage) && target.pathname === '/api/wet-lab-handoff/preflight' && request.method === 'POST') {
          const payload = JSON.parse(request.postData);
          const expectedRuns = testHandoffV2 ? handoffV2Fixture().runs : ['fixture'];
          const expectedCandidates = testHandoffV2 ? handoffV2Fixture().candidates.map(item => item.candidate_id) :
            ['passer', 'manual'];
          assert.deepEqual(payload.runs, expectedRuns);
          assert.match(payload.archive_revision, /^[0-9a-f]{64}$/);
          assert.ok(payload.candidates.length && payload.candidates.every(id => expectedCandidates.includes(id)));
          assert.equal(new Set(payload.candidates).size, payload.candidates.length);
          assert.equal(payload.coding_host, 'ecoli');
          assert.deepEqual(payload.coding_excluded_sites, []);
          assert.ok(!Object.keys(payload).some(key => ![
            'runs', 'archive_revision', 'candidates', 'coding_host', 'coding_excluded_sites',
            'lookup_missing_references',
          ].includes(key)));
          stub({archive_revision: payload.archive_revision, coding_host: payload.coding_host,
            coding_excluded_sites: payload.coding_excluded_sites, components: [],
            eligible_count: 0, ready_count: 0, blocked_count: 0});
        } else if (testHandoffV2 && target.pathname === '/api/wet-lab-handoff' && request.method === 'POST') {
          const {runs, archive_revision} = handoffV2Fixture();
          const payload = JSON.parse(request.postData);
          handoffModes.push(payload.brief?.mode);
          if (payload.brief) {
            const applied = handoffModes.filter(mode => mode === 'workbook').length === 2;
            const task = applied ? payload.brief.task : 'Review the records';
            if (applied) {
              assert.match(task, /^Vérifiez chaque dossier/);
              assert.match(task, /ID complet/);
              assert.match(task, /Review notes/);
              assert.match(task, /inventaire/);
            }
            assert.deepEqual(payload.brief, payload.brief.mode === 'reference' ?
              {mode: 'reference', task: 'Review the records'} :
              {mode: 'workbook', task, return_to: 'Project desk', channel: 'Team inbox',
               deadline: '2027-02-27', extras: 'Memo', fields: ['Review.review_notes']});
            delete payload.brief;
          }
          assert.deepEqual(payload, {runs, archive_revision, candidates: ['fixture-id-0', 'one-id-101'],
            language: 'fr-CA', review: true, benchmarks: true, title: '',
            coding_host: 'ecoli', coding_excluded_sites: []});
          const cover = Buffer.from('PROJECT H.U.M.A.N.\nÉtude témoin\n');
          const note = Buffer.concat([cover, Buffer.from('Record index')]);
          const inventory = handoffV2Receipt();
          const records = {...documentFixture(), 'Submission-Note.txt': note};
          const total = Object.values(inventory).reduce((sum, count) => sum + count, 0);
          for (let i = Object.keys(records).length; i < total; i++) records['example-' + i] = 'example';
          const fixture = fixtureZip(records);
          const range = [fixture.offsets.get('Submission-Note.txt'), note.length, cover.length].join(',');
          const header = JSON.stringify(inventory);
          const checksum = fixtureChecksum(fixture.bytes, header, range);
          // Exercise a same-length transport error, a legacy launcher and then a clean retry.
          if (handoffModes.length === 1) fixture.bytes[fixture.offsets.get('README.md')] ^= 1;
          send('Fetch.fulfillRequest', {requestId, responseCode: 200, responseHeaders: [
            {name: 'Content-Type', value: 'application/zip'},
            {name: 'X-Handoff-Note', value: range},
            {name: 'X-Handoff-Inventory', value: header},
            ...(handoffModes.length === 2 ? [] : [{name: 'X-Handoff-Checksum', value: checksum}]),
          ], body: fixture.bytes.toString('base64')});
        } else if (testLanguage && target.pathname === '/api/wet-lab-handoff/preview' && request.method === 'POST') {
          assert.deepEqual(JSON.parse(request.postData), {runs: ['fixture']});
          const candidate = (id, suggested, selectable) => ({candidate_id: id, run_id: 'fixture', example_id: id, original_run_name: 'Example',
            target: 'X', disease: 'Demo', entry_id: 'TEST', target_chain: 'A', modality: 'protein', designed_chains: 'B',
            identity_status: selectable ? 'verified' : 'blocked', identity_basis: 'fixed_target_sequence', identity_blocker: selectable ? '' : 'unreadable',
            selectable, suggested, components: [], metrics: [], refolds: [], refold_status: suggested ? 'pass' : 'unresolved',
            screen_status: suggested ? 'verified' : 'unverified', evidence: [], experimental: {scope: 'none', status: 'not_recorded'},
            completeness: 'incomplete', gaps: ['fixture_gap'], available_inputs: [], artifacts: [], design_file: 'design.cif',
            available_files: selectable ? ['generated_design'] : [], missing_files: []});
          stub({archive_revision: 'a'.repeat(64), runs: ['fixture'], counts: {total: 3, suggested: 1, incomplete: 3, blocked: 1},
            run_files: {fixture: {name: 'Example', target: 'X', available: ['run_provenance'], missing: []}},
            candidates: [candidate('passer', true, true), candidate('manual', false, true), candidate('blocked', false, false)]});
        } else if (testLanguage && target.pathname === '/api/wet-lab-handoff' && request.method === 'POST') {
          const payload = JSON.parse(request.postData);
          assert.deepEqual(payload.runs, ['fixture']);
          assert.equal(payload.archive_revision, 'a'.repeat(64));
          assert.equal(payload.language, 'fr-CA');
          if (payload.candidates.length === 1) {
            assert.deepEqual(payload.candidates, ['manual']);
            stub({error: 'The saved archive changed. Review handoff candidates again.'}, 409);
          } else {
            assert.deepEqual(payload.candidates, ['passer', 'manual']);
            stub('zip', 200, 'application/zip');
          }
        } else if (failLocale && target.pathname === '/api/locale/fr-CA') {
          failLocale = false;
          stub({}, 503);
        } else if (request.method === 'GET' && target.pathname === '/' && attached) {
          stub(page.replace('<html lang="en">', '<html lang="en" data-attached-workflow>'), 200, 'text/html');
        } else if (request.method === 'GET' &&
            ['/api/starts', '/api/plan'].includes(target.pathname)) {
          stub({}, 404);
        } else if (request.method === 'GET' && target.pathname === '/api/settings') {
          stub(settings);
        } else if (request.method === 'POST' && target.pathname === '/api/account-models') {
          const {provider} = JSON.parse(request.postData);
          stub({models: [provider + '-extra', provider + '-other']});
        } else if (request.method === 'POST' && target.pathname === '/api/custom-models') {
          const data = JSON.parse(request.postData);
          settings.customModels ??= [];
          const rows = settings.customModels;
          if (data.remove) {
            const [removed] = rows.splice(rows.findIndex(item => item.id === data.remove), 1);
            const provider = settings.providers.find(item => item.id === removed.provider);
            if (provider) provider.choices = provider.choices.filter(item => item.id !== removed.model);
          } else {
            const {provider, model, label = model, url = ''} = data;
            rows.push({id: 'custom-' + rows.length, provider, model, label, url, hasKey: Boolean(data.secret)});
            settings.providers.find(item => item.id === provider)?.choices.push({id: model, label: model});
          }
          stub({providers: settings.providers, customModels: rows});
        } else if (request.method === 'POST' && target.pathname === '/api/models') {
          const changes = JSON.parse(request.postData);
          modelRequests.push(changes);
          for (const item of settings.providers) if (changes[item.id]) item.selected = changes[item.id];
          stub({providers: settings.providers});
        } else if (request.method === 'POST' && target.pathname === '/api/keys') {
          const payload = JSON.parse(request.postData);
          keyRequests.push(payload);
          const {mode, provider, index, model} = payload;
          const store = settings.keys[provider];
          if (mode === 'add') store.slots.push({model});
          if (mode === 'edit') store.slots[index] = {model};
          if (mode === 'remove') store.slots.splice(index, 1);
          store.revision = 'r' + keyRequests.length;
          stub({keys: settings.keys});
        } else if (request.method === 'GET' && target.pathname === '/api/machines') {
          const query = target.searchParams.get('q') || '';
          const hosts = legacy ? ['gpu-east', 'gpu-west'] :
            query ? ['gpu-east', 'gpu-west'].filter(host => host.includes(query)) : ['gpu-east'];
          stub({system: 'Test', processors: 4, hosts});
        } else if (request.method === 'POST' && target.pathname === '/api/machines/browse') {
          stub({host: 'picker-node'});
        } else if (request.method === 'POST' && target.pathname === '/api/directories') {
          if (!Object.entries(request.headers).some(([key, value]) => key.toLowerCase() === 'x-game-ui' && value === '1')) {
            errors++;
            stub({error: 'Missing Game UI header'}, 403);
          } else {
            const data = JSON.parse(request.postData);
            if (data.history_only) historyRequests.push(data.out_dir);
            stub(testDirectories(data));
          }
        } else if (request.method === 'GET' && target.pathname === '/api/generation-report') {
          stub(initialReport);
        } else if (request.method === 'POST' && target.pathname === '/api/generation-report') {
          const data = JSON.parse(request.postData);
          validationRequests.push(data);
          if (data.rows?.[0]?.total === '11') stub({error: 'Target counts do not match the total.'}, 400);
          else stub({valid: true});
        } else if (['GET', 'POST'].includes(request.method) && target.pathname === '/api/workflow') {
          const owner = independent ? (request.method === 'POST' ?
            JSON.parse(request.postData).owner : target.searchParams.get('owner')) : undefined;
          if (request.method === 'POST') workflowRequests.push(independent ? owner : 'open');
          const session = (owner === 'longevity' ? 'b' : 'a').repeat(32);
          stub({running: true, ready: true, url: '/workflow/live/', session, attached, owner});
        } else if (request.method === 'POST' && target.pathname === '/api/workflow/stop') {
          const {owner, session} = JSON.parse(request.postData);
          assert.equal(session, (independent && owner === 'longevity' ? 'b' : 'a').repeat(32), 'Only close the opened workflow');
          workflowRequests.push(independent ? 'close ' + owner : 'close');
          stub({running: false, ready: false, url: ''});
        } else if (request.method === 'POST' &&
                   ['/workflow/live/step/restart', '/workflow/live/step/conflict'].includes(target.pathname)) {
          assert.equal(new URLSearchParams(request.postData).get('__nav'), 'fresh');
          if (target.pathname.endsWith('/conflict')) stub('<p data-workflow-conflict>Changed</p>', 409, 'text/html');
          else stub(workflowPage('/step/0', initialReport), 200, 'text/html');
        } else if (request.method === 'GET' && target.pathname === '/workflow/live/demo/viewer/3dmol.js') {
          send('Fetch.continueRequest', {requestId, url: url.origin + '/assets/3dmol.js'});
        } else if (request.method === 'GET' && target.pathname.startsWith('/workflow/live/demo/structure/view/')) {
          stub({cif: ['data_test', 'loop_', '_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol',
            '_atom_site.label_atom_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_seq_id',
            '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z', '_atom_site.pdbx_PDB_model_num',
            'HETATM 1 C C LIG A 1 1.0 0.0 0.0 1', '#', ''].join('\n')});
        } else if (request.method === 'GET' && target.pathname.startsWith('/workflow/live/')) {
          const report = target.pathname.endsWith('/step/1') ? {enabled: true, rows: [benchmarks.edited]} : initialReport;
          const resume = independent && target.searchParams.get('session') === 'b'.repeat(32);
          stub(workflowPage(attached ? '/step/retry' : resume ? '/step/2' : target.pathname, report), 200, 'text/html');
        } else if (request.method === 'GET' && target.pathname === '/api/ai/providers') {
          stub({providers: [{id: 'openai', label: 'OpenAI', model: 'test-openai'},
            {id: 'claude', label: 'Claude', model: 'test-claude'},
            ...(settings.customModels || []).filter(item => item.provider === 'custom')]});
        } else if (request.method === 'POST' && target.pathname === '/api/ai/message') {
          aiRequests.push(JSON.parse(request.postData));
          if (aiRequests.length === 1) stub({error: 'Provider unavailable. Try again.'}, 502);
          else stub({provider: 'claude', model: 'test-claude', reply: 'Maple Harbor <tag>'});
        } else if (request.method === 'POST' && target.pathname === '/api/ai/scrub-message') {
          const payload = JSON.parse(request.postData);
          saveRequests.push(payload);
          stub(payload);
        } else if (request.method === 'GET' && archive?.handle(target.pathname, stub)) {
          return;
        } else if (request.method === 'GET' &&
                   (!archive || /^\/(?:assets\/|bundles\/|[\w-]+\.(?:css|js)$|$)/.test(target.pathname) ||
                    ['/api/locale/fr-CA', '/api/ai/presets'].includes(target.pathname))) {
          send('Fetch.continueRequest', {requestId});
        } else return rejectRequest();
      } else rejectRequest();

      function rejectRequest() {
        console.error('Unexpected request', request.method, target.origin === url.origin ? target.pathname : 'outside the launcher');
        errors++;
        send('Fetch.failRequest', {requestId, errorReason: 'BlockedByClient'});
      }
    });
    await call('Page.enable');
    await call('Emulation.setFocusEmulationEnabled', {enabled: true});
    await call('Browser.setDownloadBehavior', {behavior: 'deny'});
    await call('Runtime.enable');
    await call('Network.enable');
    await call('Network.setCacheDisabled', {cacheDisabled: true});
    await call('Fetch.enable');
    async function load(address) {
      await Promise.all([
        waitFor('Page.loadEventFired'),
        address ? call('Page.navigate', {url: address}) : call('Page.reload'),
      ]);
    }
    async function checkPageState(check, ...args) {
      const {result} = await call('Runtime.evaluate', {
        expression: `(${check})((${pageTools})(${selectWindow}), ...${JSON.stringify(args)})`,
        returnByValue: true, awaitPromise: true,
      });
      return result.value;
    }
    if (mode === '--layout') {
      settings = testSettings();
      // Force the first canvas load to finish *after* the mobile panel opens.
      // A real user can expand the editor before the example has downloaded.
      let release;
      outage = (path, stub) => {
        if (path !== '/api/view/example') return false;
        release = () => archive.handle(path, stub);
        return true;
      };
      await call('Emulation.setDeviceMetricsOverride', {width: 568, height: 320, mobile: true, deviceScaleFactor: 1});
      await call('Emulation.setTouchEmulationEnabled', {enabled: true});
      await load(url.href + '#power');
      await checkPageState(async ({el, wait}) => {
        await wait(() => window.gameRecords?.selectedId(), 'Example archive did not load');
        if (!el('show-cage').hidden) throw Error('Example arrived before the test');
        el('expand-panel').click();
      });
      outage = undefined;
      release?.();
      await checkPageState(async ({el, wait}) => {
        await wait(() => !el('show-cage').hidden, 'Delayed example did not load');
        if (el('expand-panel').ariaPressed !== 'true' || el('tab-power').ariaSelected !== 'true')
          throw Error('Background load changed the active editor');
      });
      console.log('Delayed startup preserves the expanded editor');
      await layoutChecks({call, load, url, selectWindow});
      assert.equal(errors, 0, 'Unexpected script error or blocked request during layout checks');
      return;
    }
    if (mode === '--generations') {
      settings = testSettings();
      await call('Emulation.setDeviceMetricsOverride', {width: 1366, height: 820, deviceScaleFactor: 1, mobile: false});
      await load(url.href + '#dynamics');
      for (const [count, format] of [[1, 'pdb'], [1, 'cif'], [2, 'mixed'], [50, 'pdb'], [1000, 'cif'], [1001, 'mixed']]) {
        const {result, exceptionDetails} = await call('Runtime.evaluate', {
          expression: `(${checkGenerationMovie})(${count}, "${format}")`, returnByValue: true, awaitPromise: true,
        }, 300000);
        assert.equal(result.value, 'ok', exceptionDetails?.exception?.description || result.value);
        assert.equal(errors, 0);
        console.log(`${count} ${format} ${count === 1 ? 'file' : 'files'} → one ${count}-frame MP4 at 24 fps, all frames decoded, passed`);
      }
      return;
    }
    if (mode === '--performance') {
      await call('Emulation.setDeviceMetricsOverride', {width: 1366, height: 820, deviceScaleFactor: 1, mobile: false});
      for (const size of [100, 1000, 5000]) {
        settings = testSettings();
        archiveSize = size;
        await load('about:blank');
        await load(url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${archivePerformance})(${size})`, awaitPromise: true, returnByValue: true,
        }, 120000);
        console.log('Synthetic archive', size, result.value);
        if (size === 5000) await checkRunPicker(call, checkPageState);
        assert.equal(errors, 0);
      }
      settings = testSettings();
      archiveSize = 100;
      await load('about:blank');
      await load(url.href);
      await call('Runtime.evaluate', {expression: `(${archiveRefresh})()`, awaitPromise: true});
      assert.equal(errors, 0);
      console.log('Archive replacement, partial preparation and ordered selection passed');
      return;
    }
    // Produce a real empty page for the successful download test, before
    // loading any app data. The application now rejects incomplete PDFs.
    previewPDF = (await call('Page.printToPDF', {displayHeaderFooter: false})).data;
    for (const [width, height] of [[1366, 820], [390, 844]]) {
      aiRequests.length = 0;
      saveRequests.length = 0;
      keyRequests.length = 0;
      modelRequests.length = 0;
      historyRequests.length = 0;
      workflowRequests.length = 0;
      validationRequests.length = 0;
      settings = testSettings();
      await call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile: width < 600});
      await call('Emulation.setTouchEmulationEnabled', {enabled: width < 600});
      if (archive) {
        outage = simulateOutage();
        await load(url.href + '#pdf');
        await checkFolderPicker({profile, call, checkPageState});
        console.log(width + 'px on-disk folder selection during startup, review, clear and print passed');
        await checkPageState(checkRecovery);
        outage = undefined;
        console.log(width + 'px settings retry, draft recovery, delayed provider list and failed second response passed');
        await checkPageState(checkDraftConflicts);
        console.log(width + 'px simultaneous edits, stale delete and damaged message storage passed');
        await checkPageState(checkModelSaves);
        console.log(width + 'px incomplete and stale model settings, draft and retry passed');
        await load('about:blank');
        await load(url.href + '#results');
        assert.equal(await checkPageState(checkArchiveCopies, archive.names, archive.runs), 12);
        console.log(width + 'px two groups, six records, twelve matching previews and separate PDF selections passed');
        await checkPageState(checkReportUpdates);
        console.log(width + 'px invalid report index, repeated names and delayed preview passed');
        await load('about:blank');
      }
      for (const reload of [false, true]) {
        await load(reload ? null : url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkPage})(${reload}, ${width}, ${selectWindow}, ${JSON.stringify(benchmarks)})`,
          returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', `${width}px ${reload ? 'reload' : 'navigation'}: ${result.value}`);
      }
      const prepared = {provider: 'claude', model: 'test-claude', message: 'Maple harbor\n\nSummarize as a title.'};
      assert.equal(aiRequests.length, 5, 'Only explicit AI sends should reach the provider endpoint');
      assert.deepEqual([aiRequests[0], aiRequests[1], aiRequests[4]], [prepared, prepared, prepared]);
      assert.equal(aiRequests[2].preset, 'find-missing-structures');
      assert.ok(aiRequests[2].message.startsWith('Disease: Example disease (TEST:1)'));
      assert.equal(aiRequests[3].preset, 'rank-structure-evidence');
      assert.ok(aiRequests[3].message.includes('Example record: experimental structure; validation report attached.'));
      assert.deepEqual(saveRequests, [{label: 'Maple summary', message: prepared.message}]);
      assert.deepEqual(modelRequests, [{openrouter: 'openrouter-2'}]);
      assert.deepEqual(historyRequests, ['D:/disease_runs/Batch 1'], 'Read saved reports only on demand');
      assert.deepEqual(workflowRequests, ['open', 'close', 'open', 'close'], 'Switching tabs must reuse the open session');
      assert.deepEqual(validationRequests, [
        {rows: [{...benchmarks.edited, total: '11'}]}, {rows: [benchmarks.edited]},
      ], 'Validate only the requested comparison rows');
      assert.deepEqual(keyRequests.map(({mode, provider, index, model, secret, revision}) =>
        [mode, provider, index, model, secret, revision]), [
        ['add', 'openrouter', null, 'openrouter-2', 'smoke-test-value', 'r0'],
        ['edit', 'openrouter', 1, '', '', 'r1'],
        ['remove', 'openrouter', 1, '', '', 'r2'],
      ]);
      await load('about:blank');
      settings.customModels = [{id: 'custom-local', provider: 'custom', label: 'Local', model: 'local-chat',
        url: 'http://localhost:1234/v1/chat/completions'}];
      await load(url.href + '#longevity');
      const dynamicCheck = await call('Runtime.evaluate', {
        expression: `(${checkDynamicViews})(${selectWindow})`, returnByValue: true, awaitPromise: true,
      });
      assert.equal(dynamicCheck.result.value, 'ok', dynamicCheck.result.value);
      assert.deepEqual(workflowRequests.slice(4), ['open', 'close'], 'Reuse the single document in tab 05');
      console.log(width + 'px combined simulation, playback and MP4 controls passed');
      settings.customModels = [];
      await load('about:blank');
      await load(url.href + '#disease');
      const workflowCheck = await call('Runtime.evaluate', {
        expression: `(${checkWorkflowPages})(${selectWindow})`, returnByValue: true, awaitPromise: true,
      });
      assert.equal(workflowCheck.result.value, 'ok', workflowCheck.result.value);
      assert.deepEqual(workflowRequests.slice(6), ['open', 'close'], 'Routing and recovery reuse the active workflow');
      console.log(width + 'px workflow navigation, review, recommendations and recovery passed');
      await load('about:blank');
      attached = true;
      await load(url.href + '#disease');
      const attachedCheck = await call('Runtime.evaluate', {
        expression: `(${checkAttachedWindow})()`, returnByValue: true, awaitPromise: true,
      });
      assert.equal(attachedCheck.result.value, 'ok', attachedCheck.result.value);
      assert.deepEqual(workflowRequests.slice(8), ['open', 'close'], 'Attach to the waiting form exactly once');
      attached = false;
      console.log(width + 'px automatic attachment to a prefilled window passed');
      await load('about:blank');
      testLanguage = true;
      await load(url.href + '#disease');
      failLocale = true;
      for (const reload of [false, true]) {
        if (reload) await load(null);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkLanguage})(${selectWindow}, ${reload})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', result.value);
      }
      testHandoffV2 = true;
      const handoff = await call('Runtime.evaluate', {
        expression: `(${checkHandoffV2})(${selectWindow}, ${JSON.stringify(handoffV2Receipt())})`, returnByValue: true, awaitPromise: true,
      });
      assert.equal(handoff.result.value, 'ok', handoff.result.value);
      assert.deepEqual(handoffModes.splice(0), [undefined, undefined, undefined, 'workbook', 'reference', 'workbook']);
      assert.deepEqual(referenceLookups.splice(0), [undefined, undefined, true, undefined, undefined, undefined, undefined, undefined]);
      testHandoffV2 = false;
      console.log(width + 'px bilingual handoff search, pagination, selection and ZIP review passed');
      assert.deepEqual(workflowRequests.slice(10), ['open', 'close'], 'Language changes must reuse the same session');
      testLanguage = false;
      assert.equal(aiRequests.length, 5, 'Language selection must stay local');
      console.log(width + 'px Québec French switching, retry, draft preservation, search and reload passed');
      await load('about:blank');
      independent = true;
      const beforeSwitch = workflowRequests.length;
      await load(url.href + '#longevity');
      const separate = await call('Runtime.evaluate', {
        expression: `(${checkIndependentWorkflows})(${selectWindow}, ${enabled('--movie')})`,
        returnByValue: true, awaitPromise: true,
      });
      assert.equal(separate.result.value, 'ok', separate.result.value);
      assert.deepEqual(workflowRequests.slice(beforeSwitch), ['longevity', 'disease', 'close disease', 'close longevity']);
      independent = false;
      console.log(width + 'px independent workflows, scrolling, drafts and close controls passed');
      if (width === 1366 && enabled('--edits')) {
        await load('about:blank');
        await load(url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkEdits})(${selectWindow})`, returnByValue: true, awaitPromise: true,
        }, 60000);
        assert.equal(result.value, 'ok', result.value);
        console.log('Manual Edits segment selection, preview, highlights, undo and reset passed');
      }
      if (enabled('--movie')) {
        await load('about:blank');
        await load(url.href + '#machines');
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkMachinesZoom})()`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', result.value);
        console.log(width + 'px Atomic Viewer wheel zoom and restore from Machines passed');
      }
      if (width === 1366 && enabled('--movie')) {
        await load('about:blank');
        await load(url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkMovie})(${selectWindow})`, returnByValue: true, awaitPromise: true,
        }, 120000);
        assert.equal(result.value, 'ok', result.value);
        console.log('Viewer layers, multiple files, forward frame ranges, PNG and MP4 exports passed');
        const picker = await call('Runtime.evaluate', {
          expression: `(${checkStructureBrowser})(${selectWindow})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(picker.result.value, 'ok', picker.result.value);
        console.log('Structures import and preview preserve Longevity citations');
      }
      if (width === 1366) {
        await load('about:blank');
        await load(url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkDesktopWindows})(${checkArtwork})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', result.value);
        console.log('Multiple desktop windows, sizing and independent Workspace tab toggles passed');
        await load('about:blank');
        legacy = true;
        const before = workflowRequests.length;
        await load(url.href);
        const fallback = await call('Runtime.evaluate', {
          expression: `(${checkOriginalLauncher})(${checkArtwork})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(fallback.result.value, 'ok', fallback.result.value);
        assert.equal(workflowRequests.length, before, 'Reconnect without posting or ending a workflow');
        legacy = false;
        console.log('Original launcher icons, right-hand controls and existing form passed');
      }
      if (enabled('--models')) {
        // Use only the launcher's public choices. Saved keys and changes stay simulated.
        const response = await fetch(new URL('/api/settings', url), {redirect: 'error', signal: AbortSignal.timeout(15000)});
        assert.ok(response.ok, 'Read the launcher model list');
        settings = testSettings();
        for (const {id, choices} of (await response.json()).providers) {
          const provider = settings.providers.find(item => item.id === id);
          provider.choices = choices;
          provider.selected = choices[0].id;
        }
        await load('about:blank');
        await load(url.href + '#model');
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkModelChoices})(${selectWindow})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', result.value);
        console.log(width + 'px launcher model choices, shared defaults and search passed');
      }
      assert.equal(errors, 0, 'Unexpected script error or blocked request');
      console.log(`${width} × ${height} navigation, report browsing and PDF controls passed`);
      await load('about:blank');
    }
  });
}

// Replace the library between idle slices and open the PDF before preparation finishes.
async function archiveRefresh() {
  const el = id => document.getElementById(id);
  const records = window.gameRecords;
  if (!records.selectedId()) await new Promise(resolve => window.addEventListener('game-saved-archive', resolve, {once: true}));
  const idle = window.requestIdleCallback;
  const queue = [];
  window.requestIdleCallback = fn => queue.push(fn);
  const slice = () => queue.shift()?.({timeRemaining: () => 5});
  try {
    const runs = prefix => Array.from({length: 700}, (_, i) => ({
      id: prefix + i, name: prefix + i, disease: 'Example', target: 'X',
    }));
    records.setLibrary(runs('old'));
    slice();
    const current = runs('new');
    records.setLibrary(current);
    slice();
    slice();
    if (el('pdf-runs').childElementCount || el('pdf-run').length !== 1) throw Error('Premature archive rendering');
    records.selectRun('new699');
    el('tab-pdf').click();
    while (queue.length) slice();
    const boxes = el('pdf-runs').querySelectorAll('input');
    const options = el('pdf-run').options;
    if (boxes.length !== current.length || options.length !== current.length ||
        current.some(({id}, i) => boxes[i].value !== id || options[i].value !== id) ||
        records.pdfSettings().runs.join() !== 'new699') throw Error('Stale archive rows or selection');
    boxes[0].click();
    records.setLibrary(current.slice().reverse());
    if (records.pdfSettings().runs.join() !== 'new699,new0') throw Error('Refresh lost the ordered selection');
  } finally {
    window.requestIdleCallback = idle;
  }
}

// Wall time through the next frame and layout. Timing is diagnostic, correctness is mandatory.
// Exercise the actual native control after it has moved between multiple
// panels. Programmatically setting a value misses keyboard and popup regressions.
async function checkRunPicker(call, check) {
  const point = await check(async ({selectWindow, el, wait}) => {
    selectWindow(el('tab-results'));
    const picker = el('generation-run');
    await wait(() => picker.length === 5000 && !picker.disabled, 'Full run picker');
    picker.scrollIntoView({block: 'center', behavior: 'instant'});
    picker.focus({preventScroll: true});
    const box = picker.getBoundingClientRect();
    return {x: Math.round(box.left + 10), y: Math.round(box.top + box.height / 2)};
  });
  async function key(name, code) {
    for (const type of ['rawKeyDown', 'keyUp']) {
      await call('Input.dispatchKeyEvent', {type, key: name, code: name, windowsVirtualKeyCode: code});
    }
  }
  async function selected({el, wait}, id) {
    const picker = el('generation-run');
    await wait(() => document.activeElement === picker && picker.value === id &&
      window.gameRecords.selectedId() === id && !picker.matches(':open'), 'Keyboard selection ' + id);
    if (picker.labels[0]?.control !== picker || picker.scrollWidth > picker.clientWidth + 2)
      throw Error('Run picker lost its label or overflowed');
  }
  for (const [name, code, id] of [['Home', 36, 'id0'], ['End', 35, 'id4999'], ['Home', 36, 'id0'],
    ['ArrowDown', 40, 'id1']]) {
    await key(name, code);
    await check(selected, id);
  }
  for (const type of ['mousePressed', 'mouseReleased']) {
    await call('Input.dispatchMouseEvent', {...point, type, button: 'left', clickCount: 1});
  }
  await check(async ({el, wait}) => {
    await wait(() => el('generation-run').matches(':open'), 'Open run picker by pointer');
  });
  await key('End', 35);
  await key('Enter', 13);
  await check(selected, 'id4999');
  await check(async ({el, edit, wait}) => {
    // Replacing one group with another of the same length must update
    // membership, even when the count label can stay unchanged.
    edit('run-search', 'group7');
    await wait(() => el('run-results').childElementCount === 500, 'First filter');
    edit('run-search', 'group6');
    await wait(() => el('run-results').firstElementChild.firstChild.data === 'Example 6', 'Second filter');
    el('results-to-pdf').click();
    const ids = window.gameRecords.pdfSettings().runs;
    if (ids.length !== 500 || ids.some(id => !id.endsWith('6'))) throw Error('Stale matching runs');
  });
  console.log('5,000-run picker keyboard, pointer, focus and equal-size filters passed');
}

async function archivePerformance(size) {
  const el = id => document.getElementById(id);
  const frame = () => new Promise(resolve => requestAnimationFrame(resolve));
  const wait = async condition => {
    const start = performance.now();
    while (!condition()) {
      if (performance.now() - start > 10000) throw Error('Timed out waiting for ' + condition);
      await frame();
    }
  };
  const time = async (action, done, handlers) => {
    await frame();
    const start = performance.now();
    action();
    handlers?.push(Math.round((performance.now() - start) * 100) / 100);
    await frame();
    if (done) await wait(done);
    void document.body.offsetHeight;
    return Math.round((performance.now() - start) * 10) / 10;
  };
  const activate = id => document.querySelector('.window-pick[aria-controls="' + id + '"]').click();
  const filter = (id, text) => {
    el(id).value = text;
    el(id).dispatchEvent(new Event('input', {bubbles: true}));
  };
  const summary = times => {
    times.sort((a, b) => a - b);
    return {median: Math.round((times[9] + times[10]) * 50) / 100, p95: times[18]};
  };
  await wait(() => window.gameRecords?.selectedId() && el('viewer-status').dataset.rotation);
  await document.fonts.ready;
  // Include initial viewer layout in startup, independent of which tab is tested first.
  await frame();
  await frame();
  const startup = Math.round(performance.now());
  const results = el('run-results'), pdf = el('pdf-runs');
  const firstHandlers = [];
  const firstResults = await time(() => el('tab-results').click(), () => results.childElementCount === size, firstHandlers);
  const firstPDF = await time(() => el('tab-pdf').click(), () => pdf.childElementCount === size, firstHandlers);
  // Finish opening both windows before measuring subsequent switches.
  await wait(() => !el('generation-report-controls').disabled && !el('handoff-preview').disabled);
  await document.fonts.ready;
  await time(() => activate('results'));
  await time(() => activate('pdf'));
  const tabs = [], tabHandlers = [], search = [], same = [];
  for (let i = 0; i < 20; i++) tabs.push(await time(() => activate(i % 2 ? 'pdf' : 'results'), null, tabHandlers));
  // The PDF checklist scrolls independently of the surrounding window.
  // Dropping the covered window from layout can silently rewind this list.
  pdf.scrollTop = 550;
  await frame();
  const checklistTop = pdf.scrollTop;
  await time(() => activate('results'));
  await time(() => activate('pdf'));
  if (!checklistTop || Math.abs(pdf.scrollTop - checklistTop) > 1) throw Error('PDF list position lost between tabs');
  activate('results');
  for (let i = 0; i < 20; i++) {
    search.push(await time(() => filter('run-search', i % 2 ? '' : 'group7'),
      () => results.childElementCount === (i % 2 ? size : size / 10)));
  }
  const labels = [el('run-status'), el('results-to-pdf')];
  const counts = labels.map(label => label.firstChild);
  for (let i = 0; i < 20; i++) same.push(await time(() => filter('run-search', i % 2 ? 'group' : 'gr')));
  if (labels.some((label, i) => label.firstChild !== counts[i] || !label.textContent.includes(String(size))))
    throw Error('Replaced or lost an unchanged count');
  const last = results.lastElementChild;
  last.scrollIntoView({block: 'center'});
  await wait(() => last.checkVisibility({contentVisibilityAuto: true}));
  activate('pdf');
  const box = pdf.lastElementChild.querySelector('input');
  box.focus();
  await wait(() => document.activeElement === box && box.checkVisibility({contentVisibilityAuto: true}));
  box.click();
  filter('pdf-search', 'group7');
  filter('pdf-search', 'GROUP7 ');
  const other = pdf.children[6].querySelector('input');
  if (other.checkVisibility() || (pdf.shadowRoot && other.parentNode.assignedSlot))
    throw Error('Filtered checkbox is still visible');
  other.focus();
  if (document.activeElement === other) throw Error('Filtered checkbox can still receive focus');
  if (!pdf.children[7].querySelector('input').checkVisibility()) throw Error('Matching checkbox is missing');
  el('pdf-select-matching').click();
  const ids = window.gameRecords.pdfSettings().runs;
  if (!ids.includes(box.value) || ids.length !== size / 10 + 2) throw Error('Lost a hidden PDF selection');
  filter('pdf-search', 'no-such-run');
  if (!pdf.hidden || window.gameRecords.pdfSettings().runs.join() !== ids.join())
    throw Error('An empty search changed the PDF selection');
  filter('pdf-search', '');
  if (!box.checked || box.closest('label').hidden || (pdf.shadowRoot && !box.closest('label').assignedSlot))
    throw Error('Last checkbox was not restored');
  const toggles = [], pdfFilter = [], toggleHandlers = [];
  let changes = 0;
  const onSelection = () => changes++;
  window.addEventListener('game-pdf-runs', onSelection);
  for (let i = 0; i < 20; i++) {
    toggles.push(await time(() => box.click(), null, toggleHandlers));
  }
  if (!box.checked || changes !== 20) throw Error('A checkbox change was lost');
  for (let i = 0; i < 20; i++) {
    pdfFilter.push(await time(() => filter('pdf-search', i % 2 ? '' : 'group7')));
  }
  window.removeEventListener('game-pdf-runs', onSelection);
  if (changes !== 20 || window.gameRecords.pdfSettings().runs.join() !== ids.join())
    throw Error('Filtering changed the ordered selection');
  el('pdf-all').click();
  if (window.gameRecords.pdfSettings().runs.length !== size) throw Error('Incomplete select all');
  el('pdf-all').click();
  if (window.gameRecords.pdfSettings().runs.length || !el('pdf-create').disabled)
    throw Error('Incomplete clear all');
  const follow = el('pdf-follow-run');
  follow.click();
  if (window.gameRecords.pdfSettings().runs.join() !== 'id0') throw Error('Follow did not restore the active run');
  const picker = el('pdf-run');
  picker.value = 'id' + (size - 1);
  picker.dispatchEvent(new Event('change'));
  if (window.gameRecords.pdfSettings().runs.join() !== box.value || !box.checked)
    throw Error('Follow did not track the last run');
  el('panel-back').click();
  await wait(() => el('tab-results').ariaSelected === 'true');
  el('panel-forward').click();
  await wait(() => el('tab-pdf').ariaSelected === 'true');
  if (window.gameRecords.pdfSettings().runs.join() !== box.value || !box.checked ||
      !follow.checked || el('pdf-run').value !== box.value) throw Error('History lost the active selection');
  const french = {};
  if (size === 5000) {
    const language = async lang => {
      document.querySelector('[data-language="' + lang + '"]').click();
      await wait(() => document.documentElement.lang === lang);
      await frame();
    };
    const checkCaption = (row, name, label) => {
      if (row.firstChild.data !== name || !row.querySelector('.run-meta').textContent.endsWith(label))
        throw Error('Incorrect archive caption for ' + name);
    };
    activate('results');
    await time(() => filter('run-search', 'group7'), () => results.childElementCount === size / 10);
    await language('fr-CA');
    checkCaption(results.firstElementChild, 'Example 7', 'Aucun fichier indexé');
    await time(() => filter('run-search', ''), () => results.childElementCount === size);
    checkCaption(results.firstElementChild, 'Example 0', 'Aucun fichier indexé');
    const switches = [], filters = [];
    for (let i = 0; i < 20; i++) switches.push(await time(() => activate(i % 2 ? 'results' : 'pdf')));
    for (let i = 0; i < 20; i++) {
      filters.push(await time(() => filter('run-search', i % 2 ? '' : 'group7'),
        () => results.childElementCount === (i % 2 ? size : size / 10)));
    }
    french.tabs = summary(switches);
    french.search = summary(filters);
    const translated = labels.map(label => label.firstChild);
    await time(() => filter('run-search', 'group'));
    if (labels.some((label, i) => label.firstChild !== translated[i] || !label.textContent.includes(String(size))))
      throw Error('Replaced or lost an unchanged French count');
    await language('en');
    checkCaption(results.lastElementChild, 'Example 4999', 'No indexed files');
    if (!box.checked || el('generation-run').value !== box.value) throw Error('Language change lost the selection');
  }
  // Exercise both sides of the grouping threshold, including a partial last group.
  el('tab-longevity').click();
  await frame();
  if (!el('longevity-library').checkVisibility() || el('longevity-structures') ||
      el('longevity-structure-list') || el('longevity').textContent.includes('Sample 7.cif'))
    throw Error('Longevity should open the reading list without duplicating the file archive');
  const rows = el('structure-results'), query = 'structure-search';
  const show = await time(() => el('tab-structures').click(), () => rows.childElementCount === size);
  const end = rows.lastElementChild;
  const panel = el('panel-scroll');
  const reachEnd = async () => {
    panel.scrollTop = panel.scrollHeight;
    await frame();
    await frame();
    await wait(() => end.checkVisibility({contentVisibilityAuto: true}) &&
      end.getBoundingClientRect().bottom <= panel.getBoundingClientRect().bottom + 1);
  };
  await reachEnd();
  panel.scrollTop = 0;
  filter(query, 'group');
  await frame();
  if (rows.childElementCount !== size) throw Error('Missing files when matching the full archive');
  await reachEnd();
  end.focus();
  await wait(() => document.activeElement === end && end.checkVisibility({contentVisibilityAuto: true}));
  const narrow = await time(() => filter(query, 'group7'), () => rows.childElementCount === size / 10);
  const first = rows.firstElementChild;
  filter(query, 'GROUP7 ');
  if (first !== rows.firstElementChild) throw Error('Rebuilt unchanged rows in Structures');
  filter(query, 'group7 second');
  if (rows.childElementCount !== size / 10 || rows.firstElementChild !== first ||
      first.firstChild.data !== 'Sample 7.cif') throw Error('Wrong files for the disease and target');
  filter(query, 'group7 first');
  if (rows.childElementCount) throw Error('Target filter included a sibling');
  const restore = await time(() => filter(query, ''), () => rows.childElementCount === size);
  if (rows.lastElementChild !== end || (rows.shadowRoot && !end.assignedSlot))
    throw Error('Last row was not restored in Structures');
  const lists = {structures: {show, narrow, restore}};
  el('tab-disease').click();
  await frame();
  if (el('tab-disease').ariaSelected !== 'true' || !el('workflow-open').checkVisibility() ||
      el('disease').querySelector('#disease-results, .disease-card') || el('disease').textContent.includes('group7 folder'))
    throw Error('Opening Disease should show the workflow without archived targets');
  return {startup, firstResults, firstPDF, tabs: summary(tabs), search: summary(search), same: summary(same), lists,
    toggles: summary(toggles), pdfFilter: summary(pdfFilter), firstHandlers, french,
    tabHandlers: summary(tabHandlers), toggleHandlers: summary(toggleHandlers)};
}

// Optional. Requires a live WebGL view and H.264 WebCodecs support.
// A marked Workspace tab closes its window. Use the exposed title to bring it forward.
function selectWindow(tab) {
  if (tab.ariaExpanded !== 'true') return tab.click();
  if (tab.ariaSelected === 'true') return;
  const id = tab.getAttribute('aria-controls');
  document.querySelector(`.window-pick[aria-controls="${id}"]`).click();
}

async function checkLanguage(selectWindow, reload) {
  const el = id => document.getElementById(id);
  for (const [code, name] of [['en', 'English'], ['fr-CA', 'Français']]) {
    const button = document.querySelector('[data-language="' + code + '"]');
    if (button.title !== name || button.ariaLabel !== name || button.lastElementChild.textContent !== name)
      return 'top language name for ' + code;
  }
  const choose = lang => document.querySelector('[data-language="' + lang + '"]').click();
  const active = lang => document.documentElement.lang === lang &&
    document.querySelector('[data-language="' + lang + '"]').ariaPressed === 'true';
  const waitFor = async test => {
    for (let count = 0; count < 200; count++) {
      if (test()) return true;
      await new Promise(done => setTimeout(done, 25));
    }
    return false;
  };
  if (reload) {
    if (!await waitFor(() => active('fr-CA') && el('tab-home').ariaLabel === 'Accueil')) return 'remember French';
    choose('en');
    return active('en') && el('tab-home').ariaLabel === 'Home' && el('tab-home').title === 'Home' &&
      localStorage.getItem('human-ui-language') === 'en' ? 'ok' : 'restore English';
  }
  if (!active('en')) return 'default language';
  if (!await waitFor(() => !el('quick-pdf').disabled && el('quick-pdf').textContent.includes('1')))
    return 'quick PDF follows the active run before opening the archive';
  const pickers = [...document.querySelectorAll('[data-records] select[translate=no]')];
  if (pickers.length !== 3 || pickers.some(p => p.length !== 1 || p.value !== 'fixture') ||
      ['run-results', 'structure-results', 'longevity-list', 'pdf-runs'].some(id => el(id).childElementCount) ||
      window.createWetLabHandoff || window.createLongevityReferences || document.querySelectorAll('script[src]').length > 4)
    return 'startup should keep only saved captions and defer unopened lists';
  const frame = el('workflow-frame');
  const inside = selector => frame.contentDocument?.querySelector(selector);
  el('workflow-open').click();
  if (!await waitFor(() => inside('[data-open-longevity]') && el('workflow-outline').hidden &&
      el('workflow-stage').hidden && inside('[data-workflow-close]')?.checkVisibility() &&
      !el('workflow-close').checkVisibility())) return 'open draft';
  const page = frame.contentDocument;
  const form = inside('form');
  const field = inside('[name=disease]');
  field.value = 'Home <Québec>';
  const transfer = new DataTransfer();
  transfer.items.add(new File(['example'], 'Model 1.pdb'));
  const upload = inside('[name=target_structure]');
  upload.files = transfer.files;
  upload.dispatchEvent(new Event('change', {bubbles: true}));
  const option = page.createElement('option');
  const select = page.createElement('select');
  select.name = 'example';
  option.textContent = 'Home';
  select.append(option);
  form.append(select);
  for (const [id, value] of [['machine-where', 'remote'], ['machine-hosts', 'Home'], ['machine-remote-dir', 'Results']]) {
    el(id).value = value;
    el(id).dispatchEvent(new Event('input', {bubbles: true}));
  }
  const saved = new Option('Home', 'saved:example');
  el('ai-message-choice').append(saved);
  el('ai-reply').textContent = 'Home';
  const payload = () => JSON.stringify([...new FormData(form)].map(([k, v]) => [k, v.name ?? v]));
  const original = payload();
  choose('fr-CA');
  if (!await waitFor(() => !el('language-error').hidden) || !active('en')) return 'failed French request fallback';
  choose('fr-CA');
  if (!await waitFor(() => active('fr-CA') && page.documentElement.lang === 'fr-CA')) return 'retry French';
  if (!el('language-error').hidden || el('tab-home').ariaLabel !== 'Accueil' ||
      el('workflow-open').textContent !== 'Ouvrir le flux de travail Maladie' ||
      inside('[data-workflow-open]').title !== el('workflow-open').textContent ||
      inside('[data-workflow-close]').title !== el('workflow-close').textContent ||
      inside('[data-open-model]').textContent !== 'Modifier dans Clés d’API / Modèles' ||
      option.textContent !== 'Accueil' || select.value !== 'Home') return 'French controls and values';
  if (saved.text !== 'Home' || el('ai-reply').textContent !== 'Home') return 'user text was translated';
  if (!upload.closest('.upload-picker')?.textContent.includes('Choisir des fichiers') ||
      !upload.closest('.upload-picker').textContent.includes('Model 1.pdb') ||
      !inside('[name=structures_csv]').closest('.upload-picker')?.textContent.includes('Aucun fichier sélectionné'))
    return 'localize native picker captions but preserve file names';
  const catalog = await (await fetch('/api/locale/fr-CA')).json();
  if (el('viewer-title').textContent !== catalog['Atomic Viewer'] || el('tab-viewer').ariaLabel !== catalog['Atomic Viewer'])
    return 'French Atomic Viewer title and tab';
  if (el('tab-dynamics').ariaLabel !== catalog['Forward Simulation / iid / MP4'] ||
      el('tab-edits').ariaLabel !== catalog['Manual Edits / Hotspots'] ||
      el('binder-edits').textContent !== catalog['Manual Edits / Hotspots · 06'] ||
      el('workflow-longevity') || el('workflow-close').textContent !== catalog['Close workflow'] ||
      el('longevity-open').textContent !== catalog['Open longevity workflow']) return 'French workflow navigation';
  for (const name of ['longevity', 'dynamics', 'edits', 'structures']) {
    const tab = el('tab-' + name);
    if (tab.innerText.trim() !== tab.ariaLabel || tab.scrollWidth > tab.clientWidth + 1 ||
        tab.scrollHeight > tab.clientHeight + 1) return 'clipped French Workspace label for ' + name;
  }
  const card = page.createElement('section');
  card.innerHTML = '<label><input type="checkbox" name="screen_method" value="example" checked>' +
    '<strong>ChEMBL structure checker</strong></label><small>Stored evidence review</small>' +
    '<p id="screen-reason-example"></p><a aria-label="Validation source for ChEMBL structure checker">Validation source</a>' +
    '<div class="chip-clear"><strong>Clear</strong></div><button type="button">Clear</button>' +
    '<div class="chip-clear"><button type="button" class="screen-card"><strong>Clear</strong></button></div>';
  const purpose = 'Review the supplied method, study and measurement scale.';
  const reason = card.querySelector('p');
  const originalReason = purpose + ' The run folder needs a file named A.csv or B.tsv. Links cannot be used here.';
  reason.textContent = originalReason;
  form.append(card);
  const methodName = catalog['ChEMBL structure checker'];
  if (!await waitFor(() => reason.textContent.startsWith(catalog[purpose]) && reason.textContent.includes('A.csv ou B.tsv') &&
      card.querySelector('small').textContent === catalog['Stored evidence review'] &&
      card.querySelector('a').ariaLabel.endsWith(methodName) && card.querySelector('strong').textContent === methodName &&
      card.querySelector('.chip-clear strong').textContent === 'Aucun signal' &&
      card.querySelector('.screen-card strong').textContent === 'Aucun signal' &&
      card.querySelector('button').textContent === 'Effacer')) return 'French screening card, status and accessibility';
  reason.textContent = '1 saved observation in this selection. ' + purpose;
  if (!await waitFor(() => reason.textContent === catalog['1 saved observation in this selection.'] + ' ' + catalog[purpose]))
    return 'French screening observation count';
  const linkLabel = card.querySelector('a');
  linkLabel.firstChild.data = linkLabel.ariaLabel = 'Home';
  if (!await waitFor(() => linkLabel.textContent === 'Accueil' && linkLabel.ariaLabel === 'Accueil'))
    return 'translate an edited caption and accessible name';
  choose('en');
  if (linkLabel.textContent !== 'Home' || linkLabel.ariaLabel !== 'Home') return 'restore latest caption and name';
  if (card.querySelector('.chip-clear strong').textContent !== 'Clear' ||
      card.querySelector('.screen-card strong').textContent !== 'Clear' ||
      reason.textContent !== '1 saved observation in this selection. ' + purpose ||
      !card.querySelector('input').checked || new FormData(form).get('screen_method') !== 'example')
    return 'English screening selection and descriptions';
  card.remove();
  choose('fr-CA');
  const fill = text => text.replace(/\{(\d+)\}/g, (_, i) => String(21 + Number(i)));
  for (const [source, expected] of Object.entries(catalog)) {
    if (window.gameLocale.translate(fill(source)) !== fill(expected)) return 'unreachable translation: ' + source;
  }
  const translate = window.gameLocale.translate;
  if (!translate('1/3 passed (33.3%), 1 failed, 1 unresolved.').includes('33,3 %')) return 'French result percent';
  const machine = inside('[data-machine-summary]');
  if (!await waitFor(() => machine.textContent.includes('Machines distantes uniquement · Home · Results · Aucune limite')))
    return 'preserve machine name and directory in French';
  if (translate('25 750 atoms · Ball & stick') !== '25 750 atomes · Boules et bâtonnets' ||
      translate('25 750 atoms') !== '25 750 atomes' || translate(' · 2 active') !== ' · Options actives : 2' ||
      translate('12.5% passed') !== 'Taux de réussite : 12,5 %' ||
      translate('3.5× · Pan with two fingers') !== '3,5× · Glissez à deux doigts' ||
      !translate('MP4 ready · 10s · 600 × 600 · 2.54 MB').endsWith('2,54 Mo')) return 'French numeric labels';
  if (!translate('2 of 3 selected · 1 match · 2 selected outside the filter').includes('1 résultat') ||
      translate('Local limit 2 · Remote limit 3') !== 'Limite locale : 2 · Limite pour les machines distantes : 3' ||
      translate('1.5 MiB') !== '1,5 Mio' || translate('Chain B') !== 'Chaîne B' ||
      !translate('File checksums did not start. Resource unavailable.').includes(catalog['Resource unavailable.']) ||
      translate('Folder Model  1 · Home') !== 'Dossier Model  1 · Home' ||
      !translate('File checksums finished.').includes(catalog['File checksums'])) return 'interpolated French captions';
  const header = document.querySelector('.masthead');
  if (header.scrollWidth > header.clientWidth + 1 || !el('language-switch').checkVisibility()) return 'language layout';
  choose('en');
  if (inside('[data-open-model]').textContent !== 'Edit in Power-Ups / Models' || option.textContent !== 'Home') return 'restore form';
  if (!machine.textContent.includes('Remote machines only · Home · Results · No remote limit')) return 'restore machine summary';
  choose('fr-CA');
  selectWindow(el('tab-home'));
  const search = el('option-search');
  search.value = 'modele';
  search.dispatchEvent(new Event('input'));
  if (!await waitFor(() => [...document.querySelectorAll('[data-tool=power]')].some(button =>
      button.textContent.includes('Liant et modèle')))) return 'accent-insensitive French search';
  search.value = '';
  search.dispatchEvent(new Event('input'));
  const freshCaption = document.createElement('span');
  freshCaption.textContent = 'Home';
  el('disease').append(freshCaption);
  selectWindow(el('tab-disease'));
  if (!await waitFor(() => freshCaption.textContent === 'Accueil')) return 'translate new text during a panel move';
  freshCaption.remove();
  if (frame.contentDocument !== page || original !== payload() || upload.files[0]?.name !== 'Model 1.pdb' ||
      field.value !== 'Home <Québec>') return 'language switch changed the draft';
  const pdf = el('generation-pdf');
  const inlinePDF = inside('#workflow-generation-pdf');
  const reportLanguage = () => new FormData(form).getAll('report_language').join(',');
  if (pdf.checked || inlinePDF.checked || reportLanguage()) return 'unsolicited report language';
  if (inlinePDF.labels[0].textContent !== catalog['Create and export a generation PDF']) return 'French PDF label';
  inlinePDF.click();
  if (reportLanguage() !== 'fr-CA' || !pdf.checked) return 'French PDF selection';
  choose('en');
  if (reportLanguage() !== 'en' || !pdf.checked) return 'English PDF selection';
  choose('fr-CA');
  if (reportLanguage() !== 'fr-CA') return 'stale report language';
  pdf.click();
  if (reportLanguage() || inlinePDF.checked) return 'unexpected language after disabling PDF';
  frame.contentWindow.location.replace('/workflow/live/step/choose');
  if (!await waitFor(() => frame.contentDocument !== page && frame.contentDocument?.documentElement?.lang === 'fr-CA' &&
      el('workflow-current').textContent === 'Choisir des structures')) return 'French next page';
  if (!el('workflow-finder').hidden || !el('workflow-current').hidden) return 'unexpected Disease finder or chooser heading';
  selectWindow(el('tab-structures'));
  if (!el('workflow-finder').checkVisibility() || !el('workflow-current').checkVisibility() ||
      el('workflow-current').textContent !== 'Choisir des structures') return 'missing Structures control finder or translated heading';
  el('workflow-finder').open = true;
  el('workflow-find').value = 'continuer';
  el('workflow-find').dispatchEvent(new Event('input'));
  if (!await waitFor(() => el('workflow-matches').textContent.includes('Continuer'))) return 'French form search';
  if (inside('textarea[name=draft]').value !== 'Private entry') return 'translated draft';
  el('workflow-close').click();
  if (!await waitFor(() => frame.hidden)) return 'close translated workflow';
  selectWindow(el('tab-power'));
  if (!await waitFor(() => el('add-openrouter') && !el('add-openrouter').disabled)) return 'open translated key editor';
  el('add-openrouter').click();
  const editor = el('key-dialog');
  const any = el('key-model').options[0];
  if (!await waitFor(() => any.text === catalog['Any model'])) return 'translate model placeholder';
  const fieldValue = el('key-value');
  fieldValue.value = 'Home';
  editor.querySelector('[data-language=en]').click();
  if (!active('en') || !editor.open || fieldValue.value !== 'Home' || any.text !== 'Any model')
    return 'preserve unsaved input in modal';
  editor.querySelector('[data-language=fr-CA]').click();
  el('close-key-dialog').click();
  const filterArchive = (id, text) => {
    el(id).value = text;
    el(id).dispatchEvent(new Event('input'));
  };
  const archive = el('structure-results');
  selectWindow(el('tab-structures'));
  if (archive.childElementCount !== 2 || !await waitFor(() => el('structure-status').textContent === translate('2 structures listed')))
    return 'first Structures visit replaces the loading message and lists all files';
  filterArchive('structure-search', 'ete');
  if (archive.childElementCount !== 2) return 'preserve duplicate accented filenames';
  const second = archive.lastElementChild;
  filterArchive('structure-search', 'ete 10');
  if (archive.childElementCount !== 1 || archive.firstElementChild !== second) return 'reuse the matching file row';
  filterArchive('structure-search', '');
  if (archive.childElementCount !== 2 || archive.lastElementChild !== second) return 'restore file order';
  const reports = document.querySelector('[data-records="generation"] .results');
  let draws = 0;
  const observer = new MutationObserver(changes => {
    for (const change of changes) if (change.addedNodes.length) draws++;
  });
  observer.observe(reports, {childList: true});
  selectWindow(el('tab-results'));
  if (el('generation-run').length !== 3 || el('generation-run').value !== 'fixture' ||
      el('run-results').childElementCount !== 3) return 'open all saved runs synchronously';
  const savedChoice = el('generation-run').options[2];
  for (const term of ['r', 're', 'res', 'resume']) filterArchive('report-search', term);
  if (!await waitFor(() => reports.childElementCount === 1 && reports.firstChild.textContent === 'Résumé.txt'))
    return 'use the latest report query';
  observer.disconnect();
  if (draws !== 1) return 'draw only once when pending searches share an index';
  const chooseReport = category => {
    el('report-category').value = category;
    el('report-category').dispatchEvent(new Event('change'));
  };
  chooseReport('all');
  if (!await waitFor(() => reports.childElementCount === 2 && reports.lastElementChild.download === 'Résumé.pdf'))
    return 'include a matching downloadable report';
  filterArchive('report-search', '');
  for (const [category, filename] of [['screening', 'Screen.txt'], ['refolding', 'Confidence.txt']]) {
    chooseReport(category);
    if (!await waitFor(() => reports.childElementCount === 1 && reports.querySelector('.record-print-row button')?.textContent === filename))
      return 'printable saved report for ' + category;
    reports.querySelector('input').click();
  }
  chooseReport('all');
  if (!await waitFor(() => reports.childElementCount === 7 && reports.querySelectorAll('input').length === 2 &&
      reports.querySelectorAll('input:checked').length === 2 && !el('results-print').disabled))
    return 'preserve both print selections and exclude other report types';
  const originalPrint = window.print;
  let printed;
  window.print = () => { printed = el('record-print-document')?.textContent; };
  try {
    el('results-print').click();
    if (!await waitFor(() => printed) || !printed.includes(catalog.Screening + ' · Screen.txt') ||
        !printed.includes(catalog['Refolding & Confidence'] + ' · Confidence.txt') ||
        !printed.includes('First preview') || !printed.includes('Second preview') || el('record-print-document'))
      return 'print both localized report previews and clean up';
  } finally {
    window.print = originalPrint;
  }
  for (const [category, filename] of [['screening', 'Screen.txt'], ['refolding', 'Confidence.txt'], ['human', 'Protocol.txt']]) {
    selectWindow(el('tab-home'));
    location.hash = category;
    if (!await waitFor(() => el('tab-results').ariaSelected === 'true' && el('report-category').value === category &&
        reports.childElementCount === 1 && reports.querySelector('button')?.textContent === filename))
      return 'saved reports from legacy bookmark #' + category;
  }
  if (el('results-human') || el('dynamic-human')) return 'obsolete HUMAN link to tab 05';
  selectWindow(el('tab-dynamics'));
  if (el('tab-dynamics').ariaSelected !== 'true' || !el('frame-play').checkVisibility() ||
      el('dynamic-title').textContent !== catalog['H.U.M.A.N / Forward / iid / MP4'] ||
      el('movie-explorer').querySelector('summary').textContent !== catalog['MP4 file explorer'])
    return 'open combined simulation and MP4 controls in French';
  if (el('dynamics-run').length !== 3 || el('generation-run').value !== 'fixture' ||
      pickers.filter(p => p.length === 3).length !== 1) return 'keep one full run picker and the preview caption';
  if (el('dynamics-run').options[2] !== savedChoice || pickers.some(select =>
      select.closest('[data-records]').querySelector('label[for]').control !== select))
    return 'reuse the run options with the correct label in each window';
  selectWindow(el('tab-results'));
  if (el('generation-run').options[2] !== savedChoice || el('dynamics-run').value !== 'fixture')
    return 'restore the picker and preserve the background caption';
  selectWindow(el('tab-dynamics'));
  if (!await waitFor(() => el('saved-dynamics').open &&
      el('saved-dynamics').querySelector('.results button')?.textContent === 'Dynamics.txt'))
    return 'saved dynamics records in tab 05';
  const files = new DataTransfer();
  files.items.add(new File(['Home\nÉté'], 'Home.txt'));
  files.items.add(new File(['{'], 'not-json.json'));
  const picker = el('local-dynamics');
  picker.files = files.files;
  picker.dispatchEvent(new Event('change'));
  const record = el('record-body');
  const reader = el('record-dialog');
  if (!await waitFor(() => reader.open && record.textContent === 'Home\nÉté')) return 'preserve report contents';
  const filter = el('record-filter');
  filter.value = 'ete';
  filter.dispatchEvent(new Event('input'));
  if (record.textContent !== 'Été') return 'accent-free report search';
  filter.value = 'missing';
  filter.dispatchEvent(new Event('input'));
  if (!await waitFor(() => record.textContent === catalog['No matches'])) return 'French empty search';
  el('record-next').click();
  if (!await waitFor(() => record.textContent === catalog['This file contains invalid JSON.'])) return 'French report error';
  reader.querySelector('[data-language=en]').click();
  if (!reader.open || record.textContent !== 'This file contains invalid JSON.') return 'restore English in modal';
  reader.querySelector('[data-language=fr-CA]').click();
  el('record-prev').click();
  if (!await waitFor(() => record.textContent === 'Home\nÉté')) return 'notice leaked into report content';
  el('record-close').click();
  const query = el('run-search');
  const order = el('run-order');
  for (const [key, first] of [['name', 'Test 2'], ['disease', 'Test 10'], ['oldest', 'Test 2'],
                              ['newest', 'Test 10'], ['name', 'Test 2']]) {
    order.value = key;
    order.dispatchEvent(new Event('change'));
    query.value = 'test';
    query.dispatchEvent(new Event('input'));
    const rows = el('run-results').children;
    if (rows.length !== 2 || rows[0].firstChild.data !== first) return 'numeric run order with active search';
  }
  query.value = 'non precise';
  query.dispatchEvent(new Event('input'));
  const matches = () => el('run-results').children.length === 1 && !el('results-to-pdf').disabled;
  if (!await waitFor(matches)) return 'French results query';
  choose('en');
  if (el('run-results').children.length || !el('results-to-pdf').disabled) return 'stale French results';
  choose('fr-CA');
  if (!await waitFor(matches)) return 'restore French results';
  const unchanged = el('run-results').firstElementChild;
  let refreshed = false;
  window.addEventListener('game-saved-archive', () => { refreshed = true; }, {once: true});
  const refresh = el('results').querySelector('[data-refresh]');
  refresh.click();
  if (!await waitFor(() => refreshed && !refresh.disabled) || el('run-results').firstElementChild !== unchanged)
    return 'unchanged archive refresh should keep the results list';
  selectWindow(el('tab-pdf'));
  if (el('pdf-runs').childElementCount !== 3 || el('pdf-runs').querySelector(':checked')?.value !== 'fixture')
    return 'first PDF opening keeps the shortcut selection';
  el('pdf-create').click();
  const link = el('pdf-download');
  if (!await waitFor(() => !link.hidden && link.hreflang === 'fr-CA' && link.textContent === catalog['Download PDF · Français (Québec)']))
    return 'French archive export';
  if (el('tab-pdf').ariaLabel !== catalog['Wet Lab Handoff / PDF reports']) return 'localized handoff tab';
  if (!await waitFor(() => !el('handoff-preview').disabled)) return 'load handoff controls on first use';
  if (!await waitFor(() => el('project-total').textContent === '26 au total') ||
      el('project-name').value !== 'IL6R-Binder-v2' || el('project-files').querySelector('span').textContent !== catalog.Unchecked)
    return 'French project record counts, identifier or checklist';
  el('handoff-project').open = true;
  el('project-review').click();
  const previewText = () => el('project-preview').textContent;
  if (!await waitFor(() => el('project-review').textContent === catalog['Edit record']) ||
      ![catalog['For manual review'], catalog['Expected files'], catalog.Unchecked, '26 au total', 'Computational team',
        'Wet lab team', 'IL6R-Binder-v2'].every(text => previewText().includes(text))) return 'French project preview';
  if (![catalog['Campaign goal'], catalog['Candidate summary & ordering specs'], catalog['Expression & purification notes'],
        catalog['Primary screening assay (Octet BLI)'], 'IL6R_des_089', 'CTRL_POS_01', 'CTRL_NEG_01',
        el('project-goal').value, el('project-host').value, el('project-single-point').value].every(text => text && previewText().includes(text)))
    return 'French project sections and original supplied campaign data';
  choose('en');
  if (!previewText().includes('For manual review') || previewText().includes('26 au total')) return 'preview language change';
  choose('fr-CA');
  if (!await waitFor(() => previewText().includes(catalog['For manual review']))) return 'restore French preview';
  el('project-review').click();
  // With no existing review, acquisition must use the current run selection and
  // choose its readable candidates, excluding molecular identities that are blocked.
  el('project-acquire').click();
  const candidateBox = id => el('handoff-candidates').querySelector(`input[value="${id}"]`);
  const checkCoding = async () => {
    if (!el('handoff-create').disabled || el('handoff-coding-preflight').disabled) return false;
    el('handoff-coding-preflight').click();
    return await waitFor(() => !el('handoff-create').disabled &&
      el('handoff-coding-preflight-result').textContent.includes(
        catalog['No eligible coding inserts. The package can still be created without coding DNA.']));
  };
  if (!await waitFor(() => !el('project-acquired-inventory').hidden && candidateBox('passer')?.checked && candidateBox('manual')?.checked) ||
      !candidateBox('blocked')?.disabled || candidateBox('blocked').checked || el('project-name').value.includes('IL6R-Binder-v2') ||
      el('project-goal').value.includes('Site I')) return 'acquire saved run without a prior review';
  el('project-manual').click();
  if (!await waitFor(() => el('project-name').value === 'IL6R-Binder-v2' && el('project-acquired-inventory').hidden))
    return 'restore original manual project after first acquisition';
  el('handoff-clear').click();
  el('handoff-project').open = false;
  el('handoff-preview').click();
  if (!await waitFor(() => el('handoff-candidates').children.length === 3 && !el('handoff-passers').disabled))
    return 'handoff candidate review';
  if (el('handoff-preview').textContent !== catalog['Review handoff candidates']) return 'localized handoff controls';
  if (!candidateBox('blocked').disabled || candidateBox('manual').checked) return 'blocked and manual handoff candidates';
  el('handoff-passers').click();
  if (!candidateBox('passer').checked || candidateBox('manual').checked) return 'verified-only suggestions';
  candidateBox('manual').click();
  if (!await checkCoding()) return 'coding preflight enables the first handoff ZIP';
  el('handoff-create').click();
  const zip = el('handoff-download');
  if (!await waitFor(() => !zip.hidden && zip.hreflang === 'fr-CA' && !link.hidden)) return 'independent handoff ZIP';
  el('handoff-clear').click();
  if (!zip.hidden || link.hidden) return 'candidate selection preserves PDF';
  candidateBox('manual').click();
  if (!await checkCoding()) return 'changed shortlist requires a fresh coding preflight';
  el('handoff-create').click();
  if (!await waitFor(() => !el('handoff-candidates').children.length && el('handoff-status').textContent === catalog['The saved archive changed. Review handoff candidates again.']))
    return 'stale handoff selection requests refresh';
  if (link.hidden) return 'stale handoff keeps PDF available';
  choose('en');
  if (link.hidden || link.textContent !== 'Download PDF · Français (Québec)') return 'retain document language';
  const href = link.href;
  el('pdf-search').value = 'Test 10';
  el('pdf-search').dispatchEvent(new Event('input', {bubbles: true}));
  if (link.hidden || link.href !== href || !el('pdf-count').textContent.includes('1 selected outside the filter'))
    return 'filtering preserves the download and hidden selection';
  el('pdf-title').value = 'Revised title';
  el('pdf-title').dispatchEvent(new Event('input', {bubbles: true}));
  if (!link.hidden || link.hasAttribute('href') || el('pdf-runs').querySelector(':checked')?.value !== 'fixture')
    return 'editing the title invalidates the download without changing the selection';
  choose('fr-CA');
  return 'ok';
}

async function checkHandoffV2(selectWindow, inventoryReceipt) {
  const el = id => document.getElementById(id);
  const waitFor = async test => {
    for (let i = 0; i < 160; i++) {
      if (test()) return true;
      await new Promise(done => setTimeout(done, 25));
    }
    return false;
  };
  const checkCoding = async () => {
    if (!el('handoff-create').disabled || el('handoff-coding-preflight').disabled) return false;
    el('handoff-coding-preflight').click();
    return await waitFor(() => !el('handoff-create').disabled &&
      el('handoff-coding-preflight-result').textContent.includes(
        'No eligible coding inserts. The package can still be created without coding DNA.'));
  };
  const set = (id, value) => {
    const field = el('handoff-' + id);
    field.value = value;
    field.dispatchEvent(new Event(id === 'search' ? 'input' : 'change', {bubbles: true}));
  };
  const box = id => el('handoff-candidates').querySelector(`input[value="${id}"]`);
  const rows = () => el('handoff-candidates').childElementCount;
  const summary = el('handoff-shortlist');
  const first = 'fixture-id-0', last = 'one-id-101';
  selectWindow(el('tab-pdf'));
  if (!await waitFor(() => el('pdf-runs').childElementCount === 3 && !el('handoff-preview').disabled))
    return 'missing saved runs';
  const record = el('handoff-project'), folder = el('project-folder');
  record.open = true;
  const settings = JSON.stringify(window.gameRecords.pdfSettings());
  if (el('project-date').value !== '2026-12-20' || el('project-total').textContent !== '26 total' ||
      el('project-files').querySelectorAll('li').length !== 5 || record.querySelector('[data-found]') ||
      !el('project-clear').hidden || record.scrollWidth > record.clientWidth + 1) return 'project record at first open';
  const priority = el('project-priority-rows');
  if (el('project-priority-title').textContent !== 'Top priority candidates (Tier 1 — test first if batching)')
    return 'manual project priority heading';
  const priorityValues = row => ['id', 'length', 'mw', 'pi', 'iptm', 'epitope', 'notes'].map(column =>
    row.querySelector(`[data-project-column="${column}"]`)?.value);
  if (priority.children.length !== 5 ||
      JSON.stringify([...priority.children].map(priorityValues)) !== JSON.stringify([
        ['IL6R_des_014', '68', '9.82', '6.4', '0.89', 'Site I', 'High solubility score; no unpaired Cys'],
        ['IL6R_des_089', '72', '10.31', '7.1', '0.87', 'Site I', 'Contains 1 internal disulfide bond'],
        ['IL6R_des_102', '65', '9.45', '5.9', '0.86', 'Site I', 'Hydrophobic patch near C-term; add 5% glycerol'],
        ['CTRL_POS_01', '70', '10.05', '6.8', 'N/A', 'Site I', 'Known literature binder (KD ~ 12 nM)'],
        ['CTRL_NEG_01', '68', '9.82', '6.4', '0.21', 'None', 'Sequence-scrambled version of des_014'],
      ])) return 'supplied tier-one candidates and controls';
  const projectFields = ['goal', 'deliverable-manifest', 'deliverable-genbank', 'deliverable-fasta', 'deliverable-structures',
    'deliverable-protocol', 'gene-synthesis', 'tag', 'tag-note', 'host', 'scale', 'lysis', 'elution', 'qc',
    'biochemical-qc', 'target', 'sensors', 'assay-buffer', 'single-point', 'hit-criteria', 'review-notes'];
  const supplied = projectFields.map(field => el('project-' + field).value.trim());
  if (supplied.some(value => !value) || !el('project-goal').value.includes('KD < 50 nM') ||
      !el('project-gene-synthesis').value.includes('NdeI') || !el('project-gene-synthesis').value.includes('XhoI') ||
      !el('project-tag').value.includes('MGSSHHHHHHSSGENLYFQG') || !el('project-host').value.includes('SHuffle T7') ||
      !el('project-scale').value.includes('50 mL') || !el('project-lysis').value.includes('0.5 mM TCEP') ||
      !el('project-lysis').value.includes('omit TCEP for IL6R_des_089') || !el('project-elution').value.includes('300 mM Imidazole') ||
      !el('project-qc').value.includes('>85% purity') || !el('project-sensors').value.includes('Streptavidin') ||
      !el('project-single-point').value.includes('500 nM') || !el('project-hit-criteria').value.includes('0.2 nm') ||
      !el('project-hit-criteria').value.includes('4.1 nM')) return 'supplied ordering, purification and BLI settings';
  const preview = el('project-preview'), toggle = el('project-review');
  toggle.click();
  if (preview.hidden || toggle.ariaExpanded !== 'true' || preview.querySelectorAll('.sheet-files dd').length !== 5 ||
      ![...preview.querySelectorAll('.sheet-files dd')].every(item => item.textContent === 'Unchecked') ||
      !['Computational team', 'Wet lab team', 'No folder checked', '26 total'].every(text => preview.textContent.includes(text)) ||
      preview.scrollWidth > preview.clientWidth + 1 || preview.querySelector('input')) return 'default project record preview';
  if (!supplied.every(text => preview.textContent.includes(text)) ||
      ![...priority.children].flatMap(priorityValues).every(text => preview.textContent.includes(text)) ||
      preview.querySelectorAll('.sheet-priority tbody tr').length !== 5 ||
      !preview.textContent.includes('Top priority candidates (Tier 1 — test first if batching)'))
    return 'complete local project document preview';
  toggle.click();
  if (!preview.hidden || preview.childElementCount || toggle.ariaExpanded !== 'false' ||
      document.activeElement !== el('project-name')) return 'return to editing project record';
  el('project-designs').value = '';
  el('project-designs').dispatchEvent(new Event('input'));
  toggle.click();
  if (!preview.hidden || el('project-total').textContent !== '—') return 'missing declared count in project record';
  el('project-designs').value = '5';
  el('project-designs').dispatchEvent(new Event('input'));
  el('project-lab').value = 'Lab <example>';
  el('project-goal').value = 'Manual target <50 nM';
  el('project-deliverable-manifest').value = 'Manifest review <pending>';
  el('project-priority-add').click();
  const added = priority.lastElementChild;
  if (priority.children.length !== 6) return 'add local priority candidate';
  added.querySelector('[data-project-column="id"]').value = 'MANUAL_001';
  added.querySelector('[data-project-column="notes"]').value = '<img src=x> pending QC';
  const length = added.querySelector('[data-project-column="length"]');
  for (const value of ['49', '50', '80', '81']) {
    length.value = value;
    length.dispatchEvent(new Event('input', {bubbles: true}));
    if (priorityValues(added)[1] !== value) return 'priority length update at ' + value;
    toggle.click();
    if (preview.hidden || !preview.querySelector('.sheet-priority tbody tr:last-child')?.textContent.includes(value))
      return 'priority length preview at ' + value;
    toggle.click();
  }
  const checkFolder = paths => {
    const entries = new DataTransfer();
    for (const path of paths) {
      const file = new File([], path.split('/').at(-1));
      Object.defineProperty(file, 'webkitRelativePath', {value: 'private-folder/' + path});
      entries.items.add(file);
    }
    folder.files = entries.files;
    folder.dispatchEvent(new Event('change'));
  };
  checkFolder(['candidates_manifest.csv','other/sequences_aa.fasta','structures/a.cif','structures/b.CIF','other/structures/a.cif']);
  if (el('project-total').textContent !== '7 total' || el('project-matches').textContent !== '2 of 5 matched' ||
      record.querySelectorAll('[data-found=true]').length !== 2 || folder.files.length) return 'project name check or counts';
  toggle.click();
  if (preview.hidden || preview.querySelectorAll('[data-match=true]').length !== 2 ||
      preview.querySelectorAll('[data-match=false]').length !== 3) return 'preview filename matches';
  if (preview.querySelectorAll('.sheet-priority tbody tr').length !== 6 || preview.querySelector('img') ||
      !preview.querySelector('.sheet-priority tbody tr:last-child')?.textContent.includes('81') ||
      !['Manual target <50 nM', 'Manifest review <pending>', 'MANUAL_001', '<img src=x> pending QC'].every(text => preview.textContent.includes(text)))
    return 'edited project goal, description and added candidate remain literal in preview';
  const previousPrint = window.print;
  let receipt;
  window.print = () => { receipt = el('record-print-document')?.cloneNode(true); };
  try { el('project-print').click(); } finally { window.print = previousPrint; }
  if (!receipt?.textContent.includes('Lab <example>') || !receipt.textContent.includes('2 of 5 matched') ||
      receipt.textContent !== preview.textContent ||
      receipt.querySelector('example,img,pending') || receipt.textContent.includes('private-folder') || receipt.textContent.includes('Saved runs') ||
      !['MANUAL_001', 'IL6R_des_089', 'CTRL_NEG_01', 'Manual target <50 nM', '0.5 mM TCEP', '500 nM'].every(text => receipt.textContent.includes(text)) ||
      el('record-print-document') || document.documentElement.classList.contains('printing-records'))
    return 'project print isolation or cleanup';
  toggle.click();
  if (el('project-lab').value !== 'Lab <example>' || el('project-total').textContent !== '7 total' ||
      el('project-matches').textContent !== '2 of 5 matched') return 'editing preserves the review draft';
  if (priority.children.length !== 6 || priorityValues(added)[0] !== 'MANUAL_001' ||
      el('project-goal').value !== 'Manual target <50 nM') return 'editing preserves project campaign and candidates';
  added.querySelector('[data-project-remove]').click();
  if (priority.children.length !== 5 || priorityValues(priority.lastElementChild)[0] !== 'CTRL_NEG_01')
    return 'remove local priority candidate';
  checkFolder(['other/candidates_manifest.csv','other/structures/a.cif','structures/a.cif.txt']);
  if (el('project-matches').textContent !== '0 of 5 matched') return 'stale or nested project filenames';
  el('project-clear').click();
  if (record.querySelector('[data-found]') || !el('project-clear').hidden ||
      JSON.stringify(window.gameRecords.pdfSettings()) !== settings) return 'project record leaked into PDF settings';
  checkFolder(['candidates_manifest.csv', 'constructs_codon_opt.gb', 'sequences_aa.fasta',
    'structures/a.cif', 'protocol_purification_assay.pdf']);
  if (el('project-matches').textContent !== '5 of 5 matched') return 'complete filename check';
  el('project-name').value = 'X'.repeat(100);
  el('project-name').dispatchEvent(new Event('input'));
  el('project-lab').value = '';
  toggle.click();
  if (preview.scrollWidth > preview.clientWidth + 1 || !preview.textContent.includes('Unassigned') ||
      !preview.textContent.includes('No folder checked') || preview.querySelector('[data-match]'))
    return 'new project retains previous filenames or overflows';
  toggle.click();
  record.open = false;
  el('pdf-all').click();
  el('handoff-preview').click();
  if (!await waitFor(() => rows() === 50 && !el('handoff-preview').disabled)) return 'bounded review page';
  const overview = () => el('handoff-count').querySelector('.handoff-qualification');
  if (!overview() || !['Qualification of visible records', '101 · Pass', '1 · Review required', '1 · Fail',
    'Automated screen review', 'Records with measurements 102 / 103',
    '102 · Incomplete', '1 · Scientific qualification failed'].every(text => overview().textContent.includes(text)))
    return 'qualification totals must include records beyond the first page';
  if (!['102 · refold_criterion_unresolved', '1 · target_interface_carrier_only'].every(
    text => overview().querySelector('details')?.textContent.includes(text))) return 'qualification reasons across pages';
  const firstCandidate = box(first).closest('tr');
  const qc = [...firstCandidate.querySelectorAll('summary')].find(item => item.textContent.includes('Protein QC flags'));
  if (!qc?.textContent.includes('1 / 1')) return 'protein construct QC count';
  qc.click();
  if (!await waitFor(() => firstCandidate.textContent.includes('Odd number of Cysteines (1)') &&
      firstCandidate.textContent.includes('Recombinant (E. coli pET)') &&
      firstCandidate.textContent.includes('MW 2460.6 Da') && firstCandidate.textContent.includes('ε280 1490') &&
      firstCandidate.textContent.includes('Review DTT/TCEP use.'))) return 'proposed construct QC details';
  if (el('handoff-empty').hidden || !el('handoff-create').disabled || el('handoff-run').length !== 4 ||
      !el('handoff-count').textContent.includes('103 visible records') ||
      !el('handoff-count').textContent.includes('4 incomplete records') ||
      !el('handoff-count').textContent.includes('1 blocked design')) return 'review totals or empty selection';
  box(first).click();
  if (summary.children.length !== 1) return 'first selected candidate';
  el('handoff-clear').click();
  if (summary.children.length) return 'cleared shortlist';
  box(first).click();
  el('handoff-next').click();
  el('handoff-next').click();
  if (rows() !== 3 || !el('handoff-next').disabled || !box(last)) return 'last handoff page';
  box(last).click();
  if (summary.children.length !== 2 || !summary.textContent.includes(first) || !summary.textContent.includes(last) ||
      !summary.textContent.includes('Design coordinates') || !summary.textContent.includes('Proposed production sequences') ||
      !summary.textContent.includes('Protein QC flags') || el('handoff-run-files').children.length !== 3)
    return 'full shortlist and run-wide files';
  record.open = true;
  el('project-acquire').click();
  const inventory = el('project-acquired-inventory');
  if (!await waitFor(() => !inventory.hidden && !el('project-manual').hidden) ||
      el('project-name').value.includes('IL6R-Binder-v2') || el('project-goal').value.includes('Site I') ||
      el('project-host').value.includes('IL6R_des_089') || el('project-single-point').value.includes('50 nM biotinylated IL-6R'))
    return 'acquired workflow project must not reuse the example target or manual SOP';
  const acquiredLengths = () => [...priority.children].map(row => priorityValues(row)[1]);
  if (priority.children.length !== 2 || acquiredLengths().join() !== '2,2' ||
      !priorityValues(priority.children[0])[0].includes(first) ||
      !priorityValues(priority.children[1])[0].includes(last))
    return 'acquired priority rows preserve native sequence lengths across pages';
  if (preview.hidden) toggle.click();
  if (preview.hidden || ![first, last, 'T-1', 'T-50', '2.4606', '6.58', 'A280 ε 1490', 'Native length'].every(text => preview.textContent.includes(text)) ||
      preview.textContent.includes('IL6R_des_089') || preview.textContent.includes('CTRL_POS_01') ||
      preview.textContent.includes('Manual target <50 nM') || summary.children.length !== 2 || !box(last)?.checked)
    return 'acquired project reflects actual selected shortlist and preserves its selection';
  if (el('project-priority-title').textContent !== 'Reviewed candidates (up to 5)' ||
      !preview.textContent.includes('Reviewed candidates (up to 5)') ||
      preview.textContent.includes('Top priority candidates (Tier 1 — test first if batching)'))
    return 'acquired project heading describes reviewed candidates without assigning a priority tier';
  if (!inventory.querySelector('[data-kind~="generated_design"][data-status="Ready to export"]') ||
      inventory.querySelector('[data-verified=true]') || inventory.textContent.includes('constructs_codon_opt.gb') ||
      inventory.textContent.includes('protocol_purification_assay.pdf') || preview.querySelector('[data-match=true]'))
    return 'acquired inventory is planned and does not claim unverified ZIP or example files';
  if (!await checkCoding() || el('project-create').disabled)
    return 'acquired shortlist requires coding preflight before export';
  record.open = false;
  const lookup = el('handoff-rcsb');
  if (lookup.checked || overview().textContent.includes('Public reference checks')) return 'offline preview by default';
  lookup.click();
  if (!await waitFor(() => overview()?.textContent.includes('Public reference checks 1') &&
      !lookup.disabled && summary.children.length === 2)) return 'reference lookup lost project selection';
  if (!await checkCoding() || el('project-create').disabled) return 'reference lookup refreshes coding preflight';
  set('run', 'one');
  if (!box(last)?.checked || !['Deposited accession P12345', 'RCSB SIFTS accession Q12345',
    'Different accessions require review.', 'Scientific qualification failed'].every(
    text => overview().textContent.includes(text))) return 'public target context must preserve the model verdict';
  lookup.click();
  if (!await waitFor(() => !lookup.disabled && overview() && !overview().textContent.includes('Public reference checks') &&
      summary.children.length === 2 && box(first)?.checked))
    return 'offline re-review retained a public response or lost the shortlist';
  if (!await checkCoding() || el('project-create').disabled) return 'offline review refreshes coding preflight';
  summary.querySelector('summary').click();
  if (!await waitFor(() => summary.textContent.includes('fixture_gap'))) return 'recorded gaps';
  set('search', 'ETE meme nom');
  if (rows() !== 2 || !box(first)?.checked || !box(last)?.checked) return 'accent-insensitive duplicate sample search';
  set('run', 'one');
  if (rows() !== 1 || !box(last)?.checked || !el('handoff-count').textContent.includes('1 selected outside the filter'))
    return 'duplicate display names need distinct run filters';
  if (summary.children.length !== 2 || acquiredLengths().join() !== '2,2')
    return 'visible filters must not change the shortlist or native lengths';
  if (!['Angles measured 4 / 4', 'Outliers 1 (|Z| > 4)', 'Local outlier limit 0', 'Matched 2025.11 reference',
    'Intended target atom pairs at 4 Å 0', 'Fusion carrier atom pairs at 4 Å 17'].every(
      text => overview().textContent.includes(text))) return 'qualification measurements filtered by run';
  overview().querySelector('summary').click();
  box(last).click();
  box(last).click();
  if (!overview().querySelector('details')?.open || !overview().textContent.includes('target_interface_carrier_only'))
    return 'qualification reasons must remain open on shortlist changes';
  if (!el('project-create').disabled) return 'changed shortlist must invalidate the project snapshot';
  el('project-acquire').click();
  if (!await waitFor(() => !el('project-acquire').disabled) || !box(last)?.checked || summary.children.length !== 2)
    return 'reacquire both reviewed records after a shortlist change';
  if (!await checkCoding() || el('project-create').disabled)
    return 'reacquired shortlist requires a new coding preflight';
  if (acquiredLengths().join() !== '2,2') return 'reacquired shortlist preserves native lengths';
  if (rows() !== 1 || el('handoff-run').value !== 'one' || el('handoff-search').value !== 'ETE meme nom' ||
      !overview().textContent.includes('Measurement sets 3'))
    return 'acquisition must reload new screen results and retain the current filters';
  set('search', 'T-50 SAVED-one id-101');
  if (rows() !== 1 || !box(last)?.checked) return 'target, recorded run and candidate ID';
  set('selection', 'unselected');
  if (rows() || el('handoff-no-match').hidden || el('handoff-create').disabled) return 'zero matches retain selections';
  el('handoff-reset').click();
  el('handoff-incomplete').click();
  if (rows() !== 4) return 'incomplete filter';
  el('handoff-missing').click();
  if (rows() !== 3 || box(first) || !box('two-id-102')) return 'missing file vs missing evidence';
  set('selection', 'blocked');
  if (rows() !== 1 || !box('fixture-id-1')?.disabled) return 'blocked filter';
  if (!overview().textContent.includes('Unmeasurable angles 1') || overview().textContent.includes('Matched 2025.11'))
    return 'unmeasured angles and missing reference check';
  set('selection', 'selected');
  selectWindow(el('tab-results'));
  selectWindow(el('tab-pdf'));
  if (rows() !== 1 || !box(last)?.checked || !el('handoff-missing').checked || summary.children.length !== 2)
    return 'handoff filters and selections across tabs';
  document.querySelector('[data-language="fr-CA"]').click();
  if (!await waitFor(() => el('handoff-summary-title').textContent === 'Sommaire du dossier') ||
      !summary.textContent.includes('Coordonnées de la conception') || !summary.textContent.includes('Été') ||
      !summary.textContent.includes('Séquences de production proposées') || !summary.textContent.includes('Alertes QC des protéines') ||
      !el('handoff-count').textContent.includes('2 candidats sélectionnés') ||
      el('handoff-search').placeholder !== 'ID, exécution, cible ou nom') return 'Québec French handoff';
  if (!await waitFor(() => el('project-priority-title').textContent === 'Candidats examinés (jusqu’à 5)' &&
      preview.textContent.includes('Candidats examinés (jusqu’à 5)')))
    return 'French acquired project heading';
  if (!el('handoff-candidates').textContent.includes('Identité vérifiée')) return 'French identity status';
  if (!await waitFor(() => overview().textContent.includes('Qualification des dossiers visibles') &&
      overview().textContent.includes('Angles de liaison étalonnés') &&
      overview().textContent.includes('Paires d’atomes de la cible prévue à 4 Å')))
    return 'French qualification and source contact summary';
  set('search', 'missing-id');
  if (!await waitFor(() => el('handoff-count').textContent.includes('0 dossier visible')))
    return 'French count with no results';
  set('search', '');
  if (!box(last)?.checked) return 'selection after clearing French search';
  for (const id of ['handoff-filters', 'handoff-summary', 'wet-lab-handoff']) {
    if (el(id).scrollWidth > el(id).clientWidth + 1) return 'handoff overflow in ' + id;
  }
  const link = el('handoff-download');
  const unverified = () => el('project-download').hidden && !inventory.querySelector('[data-verified=true]');
  el('handoff-create').click();
  if (!await waitFor(() => el('handoff-status').dataset.error === 'true') || !link.hidden ||
      !el('handoff-note').hidden || !unverified()) return 'reject a changed ZIP before exposing any download';
  el('handoff-create').click();
  if (!await waitFor(() => !link.hidden) || !unverified()) return 'legacy ZIP cannot receive a verification badge';
  el('handoff-create').click();
  if (!await waitFor(() => !link.hidden && link.hreflang === 'fr-CA')) return 'export includes hidden selections';
  if (!await waitFor(() => inventory.querySelector('[data-kind~="generated_design"][data-verified=true]')) ||
      !inventory.querySelector('[data-kind~="candidate_index"][data-verified=true]') ||
      !inventory.querySelector('[data-kind~="candidate_assessments"][data-verified=true]') ||
      !inventory.querySelector('[data-kind~="proposed_production_sequences"][data-verified=true]') ||
      inventory.querySelector('[data-kind~="refold_prediction"][data-verified=true]') ||
      !preview.querySelector('[data-match=true]')) return 'verified project inventory follows the actual ZIP receipt';
  const verifiedRows = [...inventory.querySelectorAll('[data-kind][data-verified=true]')];
  const verifiedKinds = verifiedRows.flatMap(row => row.dataset.kind.split(' '));
  const receiptTotal = Object.values(inventoryReceipt).reduce((sum, count) => sum + count, 0);
  if (Object.keys(inventoryReceipt).some(kind => inventoryReceipt[kind] > 0 && !verifiedKinds.includes(kind)) ||
      new Set(verifiedKinds).size !== verifiedKinds.length ||
      verifiedRows.some(row => Number(row.querySelector('small').textContent) !==
        row.dataset.kind.split(' ').reduce((sum, kind) => sum + inventoryReceipt[kind], 0)) ||
      verifiedRows.reduce((sum, row) => sum + Number(row.querySelector('small').textContent), 0) !== receiptTotal)
    return 'verified project inventory covers each positive receipt count exactly once';
  const sheetCounts = [...preview.querySelectorAll('.sheet-files [data-match=true] dd')];
  if (sheetCounts.reduce((sum, item) => sum + Number(item.textContent.split('·').at(-1).trim()), 0) !== receiptTotal ||
      !await waitFor(() => inventory.querySelector('[data-kind~="other_verified_artifacts"]').textContent.includes('Autres fichiers vérifiés')))
    return 'localized acquired inventory and its preview retain every verified receipt count';
  const href = link.href;
  const message = el('handoff-message'), note = el('handoff-note'), full = el('handoff-note-download');
  if (note.hidden || message.value !== 'PROJECT H.U.M.A.N.\nÉtude témoin\n' || !full.href.startsWith('blob:') ||
      full.hreflang !== 'fr-CA' || full.download !== 'Submission-Note.txt' || note.scrollWidth > note.clientWidth + 1)
    return 'short message and full note';
  const noteHref = full.href;
  el('handoff-reset').click();
  if (!await waitFor(() => el('handoff-page').textContent === 'Page 1 sur 3') ||
      !box(first)?.checked || link.hidden || link.href !== href) return 'filters preserve ZIP';
  const mode = el('handoff-mode'), create = el('handoff-create');
  if (mode.options[1].textContent !== 'Retourner le classeur rempli') return 'localized response controls';
  const task = el('handoff-task'), apply = el('handoff-apply'), undo = el('handoff-undo');
  const notes = el('handoff-fields').querySelector('input[value="Review.review_notes"]');
  const draft = el('handoff-draft').textContent, reason = el('handoff-reason').textContent;
  if (!notes.closest('label').textContent.includes('Notes de révision (Review notes)') ||
      !el('handoff-fields').textContent.includes('Révision (Review)') ||
      !el('handoff-suggested-fields').textContent.includes('Notes de révision (Review notes)') ||
      !draft.includes('« Review notes »') || draft.length > 400) return 'French workbook glossary';
  if (mode.value || task.value || notes.checked || apply.hidden || !undo.hidden || full.href !== noteHref ||
      !draft.includes('ID complet') || !draft.includes('inventaire') || !reason.includes('2 / 2') ||
      reason.includes('Exécutions avec fichiers')) return 'suggestion follows shortlist, not filter';
  apply.click();
  if (!link.hidden || !note.hidden || message.value || full.hasAttribute('href') || !notes.checked ||
      mode.value !== 'workbook' || task.value !== draft || undo.hidden || !create.disabled ||
      el('handoff-to').value || el('handoff-channel').value) return 'applying the suggested request';
  if (inventory.querySelector('[data-verified=true]') || preview.querySelector('[data-match=true]'))
    return 'discarding the current ZIP also clears its verified project inventory';
  record.open = true;
  el('project-manual').click();
  if (!await waitFor(() => el('project-priority-title').textContent === 'Candidats prioritaires (niveau 1 — à tester en premier lors d’essais par lots)') ||
      !inventory.hidden || el('project-name').value !== 'X'.repeat(100) || el('project-goal').value !== 'Manual target <50 nM' ||
      el('project-deliverable-manifest').value !== 'Manifest review <pending>' || !preview.textContent.includes('IL6R_des_089') ||
      !preview.textContent.includes('Candidats prioritaires (niveau 1 — à tester en premier lors d’essais par lots)') ||
      preview.textContent.includes('Candidats examinés (jusqu’à 5)') || preview.textContent.includes('MANUAL_001') ||
      summary.children.length !== 2 || !box(first)?.checked)
    return 'restoring original manual draft does not change the saved-run shortlist';
  record.open = false;
  undo.click();
  if (mode.value || task.value || notes.checked || create.disabled) return 'undo draft and suggested field';
  set('mode', 'workbook');
  if (!link.hidden || !create.disabled || el('handoff-return').hidden) return 'brief invalidation and validation';
  set('task', 'Review the records');
  set('to', 'Project desk');
  set('channel', 'Team inbox');
  set('deadline', '2027-02-27');
  set('extras', 'Memo');
  if (!create.disabled) return 'missing required fields';
  el('handoff-fields').querySelector('input').click();
  if (create.disabled || !el('handoff-required').textContent.includes('Review notes')) return 'field selection';
  if (!el('handoff-required').textContent.includes('Notes de révision (Review notes)'))
    return 'translated required field summary';
  apply.click();
  if (task.value !== draft || create.disabled) return 'replace a manual task';
  undo.click();
  if (task.value !== 'Review the records' || !notes.checked || create.disabled) return 'restore existing task and notes';
  selectWindow(el('tab-results'));
  selectWindow(el('tab-pdf'));
  if (mode.value !== 'workbook' || el('handoff-channel').value !== 'Team inbox') return 'retain response draft';
  if (el('handoff-instructions').scrollWidth > el('handoff-instructions').clientWidth + 1) return 'brief overflow';
  create.click();
  if (!await waitFor(() => !link.hidden && link.href !== href))
    return 'workbook instructions missing from export';
  const workbookUrl = link.href, fullUrl = full.href;
  const visibleFields = () => el('handoff-fields').querySelectorAll('details[open]:not([hidden]) label:not([hidden])');
  const countLabels = el('handoff-field-count');
  const fieldSearch = el('handoff-field-search');
  const searchFields = query => {
    fieldSearch.value = query;
    fieldSearch.dispatchEvent(new Event('input', {bubbles: true}));
  };
  el('handoff-fields').querySelector('details').open = false;
  searchFields('revision NOTES');
  if (!await waitFor(() => countLabels.textContent.includes('1 sur 2')) || visibleFields().length !== 1 ||
      !visibleFields()[0].contains(notes)) return 'accent-insensitive French field search';
  searchFields('reviewer');
  if (visibleFields().length !== 1 || visibleFields()[0].contains(notes) || !notes.checked)
    return 'English heading lookup while in French';
  el('handoff-chosen').click();
  if (visibleFields().length || !await waitFor(() => countLabels.textContent.includes('Aucune correspondance')) ||
      !countLabels.textContent.includes('Champs sélectionnés · 1')) return 'selected fields filter';
  searchFields('');
  if (visibleFields().length !== 1 || !visibleFields()[0].contains(notes)) return 'find selected workbook field';
  el('handoff-field-reset').click();
  if (el('handoff-fields').querySelector('details').open || el('handoff-chosen').checked || !notes.checked ||
      link.hidden || link.href !== workbookUrl || full.href !== fullUrl || task.value !== 'Review the records')
    return 'field filters preserve the ZIP, draft and previous sheet visibility';
  set('channel', 'Updated inbox');
  if (!link.hidden || create.disabled) return 'editing destination invalidates the ZIP';
  set('mode', 'reference');
  if (!el('handoff-return').hidden || create.disabled) return 'information only';
  create.click();
  if (!await waitFor(() => !link.hidden))
    return 'reference export';
  set('mode', 'workbook');
  set('channel', 'Team inbox');
  apply.click();
  create.click();
  if (!await waitFor(() => !link.hidden && !note.hidden && full.href !== noteHref))
    return 'export applied suggestion';
  document.querySelector('[data-language="en"]').click();
  if (!await waitFor(() => task.value.includes('full candidate ID'))) return 'applied suggestion follows language';
  if (!notes.checked || notes.closest('label').textContent !== 'Review notes' ||
      el('handoff-required').textContent !== 'Review · Review notes') return 'workbook language round trip';
  set('selection', 'selected');
  box(last).click();
  if (!link.hidden || !note.hidden || rows() !== 1 || !box(first)?.checked || summary.children.length !== 1)
    return 'removing a selected candidate updates the filtered view and clears the ZIP';
  if (task.value.includes('full candidate ID') || task.value.includes('export inventory') ||
      !task.value.includes('Review notes')) return 'applied suggestion follows selected records';
  set('task', 'My own request');
  set('selection', '');
  box('fixture-id-2').click();
  if (task.value !== 'My own request' || !undo.hidden) return 'sender edits take precedence';
  record.open = true;
  for (let attempt = 0; attempt < 2; attempt++) {
    el('project-acquire').click();
    if (!await waitFor(() => !el('project-acquire').disabled &&
        el('project-acquire-status').textContent.includes('shortlist could not be confirmed')) ||
        summary.children.length || !el('project-create').disabled || !create.disabled || !link.hidden ||
        box(first)?.checked || box('fixture-id-2')?.checked || !el('project-download').hidden)
      return 'changed coordinates under the same ID must block the entire previous shortlist and retry';
  }
  box('fixture-id-2').click();
  el('project-acquire').click();
  if (!await waitFor(() => !el('project-acquire').disabled && box('fixture-id-2')?.checked) ||
      summary.children.length !== 1 || box(first)?.checked || task.value !== 'My own request')
    return 'manual reselection restores only the confirmed candidate and preserves the brief';
  if (!await checkCoding() || el('project-create').disabled)
    return 'manual reselection needs a current coding check';
  record.open = false;
  el('pdf-all').click();
  if (rows() || summary.children.length || !el('handoff-create').disabled) return 'changed runs require review';
  if (mode.value || el('handoff-channel').value || el('handoff-task').value) return 'stale return instructions';
  return 'ok';
}

async function checkIndependentWorkflows(selectWindow, checkViewer) {
  const el = id => document.getElementById(id);
  const current = () => el('workflow-frame').contentDocument;
  const select = id => selectWindow(el('tab-' + id));
  const wait = async test => {
    for (let i = 0; i < 200; i++) {
      if (test()) return true;
      await new Promise(done => setTimeout(done, 25));
    }
    return false;
  };
  el('longevity-open').click();
  if (!await wait(() => el('longevity-evidence').querySelector('select'))) return 'open existing Longevity results';
  const longevity = current();
  const study = el('longevity-evidence').querySelector('select');
  study.value = 'second';
  study.dispatchEvent(new Event('change'));
  // Keep a long list at its current position when another panel covers it.
  const results = longevity.scrollingElement;
  longevity.querySelector('form').style.minHeight = '2400px';
  if (!await wait(() => results.scrollHeight > 2300 && longevity.querySelector('link[href="/workflow.css"]')?.sheet))
    return 'Longevity results not ready';
  results.scrollTop = 540;
  const width = results.clientWidth;
  if (el('maximize-panel').checkVisibility()) {
    select('machines');
    if (results.clientWidth !== width) return 'preview reflowed the result list';
    el('maximize-panel').click();
    await new Promise(requestAnimationFrame);
    if (el('window-stack').checkVisibility({visibilityProperty: true})) return 'preview visible behind maximized tab';
    el('maximize-panel').click();
    select('longevity');
    if (results.scrollTop !== 540 || results.clientWidth !== width) return 'restore lost workflow position';
  }
  select('disease');
  if (el('workflow-open').textContent !== 'Open disease workflow') return 'Disease offered only a return link';
  el('workflow-open').click();
  if (!await wait(() => current()?.documentElement?.classList.contains('game-workflow') &&
      current().querySelector('[name=disease]')?.checkVisibility() && !el('binder-setup').disabled) ||
      el('tab-disease').ariaSelected !== 'true') return 'Disease opened Longevity instead';
  const disease = current();
  const field = disease.querySelector('[name=disease]');
  const diseasePDF = disease.getElementById('workflow-generation-pdf');
  const longevityPDF = longevity.getElementById('workflow-generation-pdf');
  const originalPDF = longevityPDF.checked;
  if (diseasePDF.checked === originalPDF) diseasePDF.click();
  if (el('generation-pdf').checked !== diseasePDF.checked || longevityPDF.checked !== originalPDF)
    return 'changing Disease PDF altered the Longevity draft';
  // A growing setup should scroll in the outer panel, even after a resize.
  const inner = disease.scrollingElement;
  field.form.style.minHeight = '1200px';
  if (!await wait(() => inner.clientHeight >= 1200 && inner.scrollHeight === inner.clientHeight))
    return 'Disease setup has a competing scrollbar';
  field.form.style.removeProperty('min-height');
  if (!await wait(() => inner.clientHeight < 1200 && inner.scrollHeight === inner.clientHeight))
    return 'Disease setup failed to shrink';
  // Check before any viewer resize. A maximize/restore cycle also refreshes
  // the window stack and would otherwise conceal an initial layout error.
  if (el('tab-disease').ariaExpanded === 'true' && !el('longevity').closest('.window-preview')?.hidden)
    return 'covered workflow still being laid out before resize';
  if (checkViewer) {
    const spin = el('spin'), enabled = () => el('auto-spin').checked;
    if (!await wait(() => !spin.disabled)) return 'viewer not ready for workflow scrolling';
    const original = enabled(), draw = window.previewArt.drawAxes;
    const size = el('maximize-panel').checkVisibility() ? el('maximize-panel') : el('expand-panel');
    let paints = 0;
    const moving = () => {
      const before = paints;
      return wait(() => paints > before);
    };
    const still = async ms => {
      const before = paints;
      await new Promise(done => setTimeout(done, ms));
      return paints === before;
    };
    window.previewArt.drawAxes = (...args) => { paints++; draw(...args); };
    try {
      if (!original) spin.click();
      if (!await moving()) return 'visible viewer did not rotate';
      el('panel-scroll').dispatchEvent(new Event('scroll'));
      if (!await still(100) || !enabled() || !await moving()) return 'scroll must yield and resume auto-rotation';
      if (!field.dispatchEvent(new WheelEvent('wheel', {bubbles: true, cancelable: true})) ||
          !await still(100) || !enabled()) return 'workflow wheel should scroll without camera work';
      spin.click();
      if (!await still(250) || enabled()) return 'scroll resume overrode manual pause';
      spin.click();
      size.click();
      if (!await wait(() => getComputedStyle(document.querySelector('.scene')).visibility === 'hidden') ||
          !await still(250) || !enabled()) return 'covered viewer rotation';
      size.click();
      if (!await moving()) return 'restore did not resume rotation';
      // The browser may deny native full screen without a user gesture. The
      // viewport fallback must suspend the canvas and preserve spin as well.
      const full = el('panel-fullscreen');
      full.click();
      if (!await wait(() => full.ariaPressed === 'true' &&
          getComputedStyle(document.querySelector('.scene')).visibility === 'hidden') ||
          !await still(350) || !enabled()) return 'viewer drawing behind full screen';
      full.click();
      if (!await wait(() => full.ariaPressed === 'false') || !await moving())
        return 'full screen restore did not resume rotation';
    } finally {
      window.previewArt.drawAxes = draw;
      if (original !== enabled()) spin.click();
    }
  }
  const report = (page, done) => {
    page.getElementById('run-status-label').textContent = 'Downloading ' + done + ' of 5';
    const bar = page.getElementById('run-progress');
    bar.max = 5;
    bar.value = done;
    page.getElementById('run-status').hidden = done === 5;
  };
  const progress = (id, done) => {
    const row = el(id + '-progress'), bar = row.querySelector('progress');
    return row.checkVisibility() && bar.max === 5 && bar.value === done &&
      row.textContent.includes('Downloading ' + done + ' of 5');
  };
  if (el('workflow-progress').offsetHeight) return 'idle workflows should not reserve progress space';
  report(disease, 1);
  report(longevity, 3);
  if (!await wait(() => progress('disease', 1) && progress('longevity', 3) &&
      !disease.getElementById('run-status').checkVisibility())) return 'both workflows need progress at the top only';
  const scroll = el('panel-scroll'), top = el('workflow-progress').getBoundingClientRect();
  scroll.scrollTop = 200;
  if (top.top < document.querySelector('.panel-head').getBoundingClientRect().bottom - 1 ||
      top.bottom > scroll.getBoundingClientRect().top + 1 || el('workflow-progress').getBoundingClientRect().top !== top.top)
    return 'progress should stay above the scrolling work area';
  scroll.scrollTop = 0;
  report(longevity, 4);
  report(disease, 5);
  if (!await wait(() => el('disease-progress').hidden && progress('longevity', 4)))
    return 'completed progress should clear independently of the background workflow';
  const updates = new MutationObserver(() => {});
  updates.observe(el('workflow-progress'), {subtree: true, attributes: true, childList: true});
  report(longevity, 4);
  await Promise.resolve();
  if (updates.takeRecords().length) return 'unchanged progress should not rewrite either bar';
  updates.disconnect();
  const ids = el('workflow-ids');
  const setIds = value => {
    ids.value = value;
    ids.dispatchEvent(new Event('input', {bubbles: true}));
  };
  const submissions = [];
  const capture = event => {
    event.preventDefault();
    event.stopImmediatePropagation();
    submissions.push(new FormData(event.currentTarget, event.submitter));
  };
  const form = field.form;
  form.addEventListener('submit', capture, true);
  const search = el('disease-start');
  if (!el('disease-uploads').contains(ids) || !ids.checkVisibility() || !search.disabled ||
      !el('longevity-add-csv').checkVisibility() || !el('longevity-add-structures').checkVisibility())
    return 'Disease setup needs CSV and manual ID entry together';
  setIds(' 1ABC, Q12345\nAF-Q12345-F1\tDEMO ');
  if (submissions.length || field.required || search.disabled) return 'ID entry must wait for an explicit search';
  search.click();
  if (submissions.length !== 1 || submissions[0].has('__action') ||
      await submissions[0].get('structures_csv').text() !== 'Gene ID\r\n"1ABC"\r\n"Q12345"\r\n"AF-Q12345-F1"\r\n"DEMO"\r\n')
    return 'manual Disease IDs must follow the CSV submission route';
  setIds(' ,\n ');
  if (!field.required || !search.disabled) return 'clearing IDs must restore Disease validation';
  const source = new File(['Gene ID,Note\n1ABC,Sample'], 'input.csv', {type: 'text/csv'});
  form.elements.structures_csv.addEventListener('click', event => {
    event.preventDefault();
    const list = new DataTransfer();
    list.items.add(source);
    event.target.files = list.files;
    event.target.dispatchEvent(new Event('change', {bubbles: true}));
  }, {once: true});
  el('longevity-add-csv').click();
  search.click();
  if (submissions.length !== 2 || await submissions[1].get('structures_csv').text() !== await source.text())
    return 'Disease CSV search must keep the file intact';
  setIds('Q12345');
  search.click();
  if (submissions.length !== 3 || await submissions[2].get('structures_csv').text() !==
      'Gene ID,Note\n1ABC,Sample\r\n"Q12345"\r\n' || await source.text() !== 'Gene ID,Note\n1ABC,Sample')
    return 'combine CSV and manually entered IDs once';
  el('longevity-attachments').querySelector('button').click();
  if (form.elements.structures_csv.files.length || search.disabled || ids.value !== 'Q12345')
    return 'clearing the CSV discarded typed IDs';
  form.removeEventListener('submit', capture, true);
  if (el('tab-disease').ariaExpanded === 'true') {
    const preview = el('longevity').closest('.window-preview');
    if (!preview?.hidden) return 'covered workflow still being laid out';
    const resize = el('panel-resize');
    resize.dispatchEvent(new KeyboardEvent('keydown', {key: 'ArrowRight', bubbles: true}));
    if (preview.hidden) return 'resizing should reveal the background preview';
    resize.dispatchEvent(new KeyboardEvent('keydown', {key: 'Enter', bubbles: true}));
    if (!preview.hidden) return 'restoring default size should cover the background preview';
  }
  field.value = 'Unsent draft';
  const files = new DataTransfer();
  files.items.add(new File(['draft'], 'draft.csv'));
  disease.querySelector('[name=structures_csv]').files = files.files;
  const checkpoint = el('modified-checkpoint');
  checkpoint.value = 'Disease only';
  checkpoint.dispatchEvent(new Event('input', {bubbles: true}));
  for (let i = 0; i < 4; i++) {
    select('longevity');
    if (results.scrollTop !== 540) return 'opening Disease or switching workflows reset the results list' +
      ' on switch ' + (i + 1) + ' (expected 540, got ' + results.scrollTop +
      ', viewport ' + results.clientHeight + ', content ' + results.scrollHeight + ')';
    if (el('generation-pdf').checked !== originalPDF || longevityPDF.checked !== originalPDF)
      return 'returning to Longevity lost the PDF setting';
    if (current() !== longevity || !progress('longevity', 4) || study.value !== 'second' || !study.isConnected || !study.checkVisibility() ||
        !el('longevity-library').hidden || checkpoint.value === 'Disease only') return 'Longevity results lost or settings mixed';
    const background = disease.defaultView.frameElement;
    if (!background.inert || background.checkVisibility({visibilityProperty: true}) ||
        el('workflow-frame').inert) return 'background workflow must be inert and invisible';
    if (CSS.supports('content-visibility', 'hidden') &&
        (getComputedStyle(background).contentVisibility !== 'hidden' ||
         getComputedStyle(el('workflow-frame')).contentVisibility === 'hidden'))
      return 'only the background workflow should skip rendering';
    select('disease');
    if (el('generation-pdf').checked === originalPDF || diseasePDF.checked === originalPDF)
      return 'returning to Disease lost the PDF setting';
    if (current() !== disease || field.value !== 'Unsent draft' || !field.checkVisibility() || ids.value !== 'Q12345' ||
        disease.querySelector('[name=structures_csv]').files[0]?.name !== 'draft.csv' ||
        checkpoint.value !== 'Disease only') return 'Disease form or settings lost';
  }
  const chooseLanguage = lang => document.querySelector('[data-language="' + lang + '"]').click();
  const action = page => page.querySelector('.page-actions-top button:not([hidden])').textContent;
  chooseLanguage('fr-CA');
  if (!await wait(() => action(disease) === 'Continuer')) return 'translate active Disease form';
  select('longevity');
  if (action(longevity) !== 'Continuer') return 'translate Longevity on first return';
  const langWrites = new MutationObserver(() => {});
  for (const page of [disease, longevity]) langWrites.observe(page.documentElement, {attributeFilter: ['lang']});
  select('disease');
  select('longevity');
  if (langWrites.takeRecords().length) return 'switching workflows restyled a translated page';
  langWrites.disconnect();
  // A background response must still be translated, even if its form was cached.
  const note = disease.createElement('span');
  note.textContent = 'Back';
  field.form.append(note);
  if (!await wait(() => note.textContent === 'Retour')) return 'missed background translation';
  chooseLanguage('en');
  if (!await wait(() => action(longevity) === 'Continue')) return 'restore active Longevity form';
  select('disease');
  if (action(disease) !== 'Continue' || note.textContent !== 'Back' || field.value !== 'Unsent draft' ||
      ids.value !== 'Q12345') return 'restore background Disease form and drafts';
  select('longevity');
  el('workflow-frame').contentWindow.location.replace('/workflow/live/step/llm');
  if (!await wait(() => !el('power-llm').hidden)) return 'Longevity picker unavailable';
  if (el('workflow-progress').offsetHeight) return 'a new page kept stale progress';
  const question = current().querySelector('.llm-question');
  question.value = 'Question draft';
  question.dispatchEvent(new Event('input'));
  current().querySelector('[name=model]').click();
  const checked = el('ai-llm-models').querySelector('[name=model]:checked');
  select('disease');
  if (!el('power-llm').hidden || current() !== disease || !el('disease-intro').checkVisibility())
    return 'Disease setup did not return with its own instructions';
  current().querySelector('[data-workflow-close]').click();
  if (!el('workflow-leave').open || document.activeElement !== el('workflow-stay') ||
      current() !== disease || ids.value !== 'Q12345' ||
      disease.querySelector('[name=structures_csv]').files[0]?.name !== 'draft.csv') return 'protect Disease draft on close';
  el('workflow-end').click();
  if (!await wait(() => el('workflow-frame').hidden)) return 'close Disease';
  select('longevity');
  if (current() !== question.ownerDocument || el('ai-question').value !== 'Question draft' ||
      !checked?.isConnected || !checked.checked || el('ai-llm-models').querySelectorAll('[name=model]:checked').length !== 1 ||
      current().querySelectorAll('.llm-ask-actions button.nav').length !== 1) return 'Longevity draft lost on Disease close';
  current().querySelector('[data-workflow-close]').click();
  if (!el('workflow-leave').open || document.activeElement !== el('workflow-stay') ||
      el('ai-question').value !== 'Question draft') return 'protect Longevity draft on close';
  el('workflow-end').click();
  return await wait(() => el('workflow-frame').hidden) ? 'ok' : 'close Longevity';
}

async function checkAttachedWindow() {
  const frame = document.getElementById('workflow-frame');
  const start = document.getElementById('longevity-start');
  for (let attempt = 0; attempt < 200; attempt++) {
    if (location.hash === '#longevity' && start.checkVisibility() && !start.disabled &&
        frame.contentDocument?.querySelector('[data-longevity-retry]')) {
      document.getElementById('workflow-close').click();
      for (let count = 0; count < 100; count++) {
        if (frame.hidden) return 'ok';
        await new Promise(done => setTimeout(done, 25));
      }
      return 'attached window did not detach';
    }
    await new Promise(done => setTimeout(done, 25));
  }
  return 'attached window did not open the waiting form';
}

async function checkWorkflowPages(selectWindow) {
  const el = id => document.getElementById(id);
  const frame = el('workflow-frame');
  const current = () => frame.contentDocument;
  const inside = selector => current()?.querySelector(selector);
  const route = id => document.querySelector('[data-workflow-tab="' + id + '"]');
  const visible = node => node?.checkVisibility() && node.offsetWidth > 0;
  const waitFor = async test => {
    for (let i = 0; i < 240; i++) {
      if (test()) return true;
      await new Promise(done => setTimeout(done, 25));
    }
    return false;
  };
  async function step(name) {
    const previous = current();
    frame.contentWindow.location.replace('/workflow/live/step/' + name);
    return waitFor(() => previous !== current() && current()?.documentElement?.classList.contains('game-workflow') &&
      !visible(inside('.title-row h1')) && visible(inside('.page-actions-top button:last-child')));
  }
  const intro = el('disease-intro');
  if (!visible(intro)) return 'missing Disease instructions before setup';
  el('workflow-open').click();
  if (!await waitFor(() => inside('[data-open-longevity]') && visible(intro) && el('workflow-outline').hidden &&
      el('workflow-stage').hidden && !visible(el('workflow-current'))) ||
      new URL(frame.src).searchParams.get('session') !== 'a'.repeat(32)) return 'session-bound workflow setup';
  const drafts = ['output-directory', 'modified-checkpoint', 'machine-remote-dir'].map(el);
  const pdf = el('generation-pdf');
  const initial = drafts.map(field => field.value);
  function editDrafts() {
    for (const field of drafts) {
      field.value = 'draft';
      field.dispatchEvent(new Event('input', {bubbles: true}));
    }
    pdf.click();
  }
  const retained = () => drafts.every(field => field.value === 'draft') && pdf.checked;
  editDrafts();
  if (!retained()) return 'edit workflow drafts';
  if (el('disease-workflow').querySelector(':scope > h2') || !await step('target') ||
      el('panel-title').textContent !== 'Disease workflow' || !el('workflow-stage').hidden ||
      visible(intro) || visible(el('workflow-current')) || visible(inside('.step-title')) ||
      !visible(inside('[name=target_name]'))) return 'Disease target page headings or fields';
  if (!await step('choose') || visible(el('workflow-current')) || route('structures') ||
      !el('workflow-stage').hidden || !visible(inside('[name=pick]'))) return 'Disease chooser shortcut or missing selection';
  // Exercise the fallback against detached controls. Never replace a method
  // on the page or the live workflow frame.
  const copy = el('workflow-session').cloneNode(true);
  const parked = document.createElement('div');
  const owner = document.createElement('div');
  owner.append(copy);
  Object.defineProperty(copy, 'moveBefore', {value: undefined});
  const detached = id => {
    if (id === 'panel-scroll') return parked;
    if (id === 'disease-workflow') return owner;
    if (id === 'workflow-session') return copy;
    return copy.querySelector('#' + id) || document.createElement('div');
  };
  const fallback = window.createWorkflowPages({element: detached});
  detached('workflow-frame').hidden = true;
  fallback.activate('disease');
  fallback.prepare();
  detached('workflow-frame').hidden = false;
  fallback.connect(inside('form'), {open: true, owner: 'disease'});
  if (copy.hidden || !parked.contains(copy) || !detached('workflow-destinations').hidden ||
      fallback.options()[0][2] !== 'disease') return 'fallback lost the owner';
  fallback.activate('structures');
  if (!copy.hidden || !parked.contains(copy)) return 'fallback moved a live frame';
  fallback.activate('disease');
  if (copy.hidden || !parked.contains(copy)) return 'fallback failed to restore a live frame';
  const chooser = current();
  const draft = inside('[name=draft]');
  draft.value = 'Saved text';
  inside('[name=pick]').click();
  selectWindow(el('tab-structures'));
  if (!el('structures').contains(frame) || location.hash !== '#structures' || chooser !== current() ||
      !visible(el('workflow-current')) || el('workflow-current').textContent !== 'Choose structures')
    return 'host the actual chooser in Structures';
  const finder = el('workflow-finder');
  const find = el('workflow-find');
  const match = value => {
    find.value = value;
    find.dispatchEvent(new Event('input'));
    return el('workflow-matches').querySelector('.workflow-match');
  };
  finder.open = true;
  if (match('Private entry') || match('Saved text') || match('hidden option') || match('disabled option'))
    return 'finder exposed a field value or unavailable control';
  // Reuse the page's search index, then change captions and availability
  // without waiting for the MutationObserver callback.
  const dynamic = chooser.createElement('button');
  dynamic.type = 'button';
  dynamic.textContent = 'Added control';
  inside('form').append(dynamic);
  if (!match('added control')) return 'finder missed an inserted control';
  dynamic.firstChild.data = 'Renamed control';
  if (match('added control') || !match('renamed control')) return 'finder kept an old caption';
  dynamic.setAttribute('aria-label', 'Accessible caption');
  if (!match('accessible caption')) return 'finder missed an updated accessible name';
  dynamic.disabled = true;
  if (match('accessible caption')) return 'finder kept a disabled match';
  dynamic.remove();
  if (match('accessible caption')) return 'finder retained a removed control';
  const example = match('example');
  if (!visible(example) || example.type !== 'button' || el('workflow-match-status').textContent !== '1 match')
    return 'missing matching control';
  example.click();
  if (current().activeElement !== inside('[name=pick]') || !inside('[name=pick]').checked)
    return 'finding a checkbox must focus without toggling';
  const restartMatch = match('restart');
  if (!restartMatch) return 'finder omitted a navigation button';
  restartMatch.click();
  if (current().activeElement !== inside('[value=fresh]') || chooser !== current()) return 'finder submitted a form';
  finder.open = false;
  const jump = el('workflow-jump');
  const label = text => [...jump.options].find(option => option.text === text);
  if (!visible(jump) || !visible(el('workflow-top'))) return 'missing Structures navigation';
  if (!label('Research replies') || !label('Structures')) return 'chooser sections missing';
  jump.value = label('Structures').value;
  jump.dispatchEvent(new Event('change'));
  if (current().activeElement !== inside('.structure-rows')) return 'section keyboard focus';
  el('workflow-owner').click();
  if (chooser !== current() || !el('disease').contains(frame) || draft.value !== 'Saved text' ||
      !inside('[name=pick]').checked) return 'lost chooser state';
  // Long steps and replies should use the same scrollbar as the Disease toolbar.
  const panel = el('panel-scroll'), inner = chooser.scrollingElement;
  const replies = inside('.llm-results');
  const fits = () => inner.scrollHeight === inner.clientHeight && inner.scrollTop === 0;
  replies.style.minHeight = '2400px';
  if (!await waitFor(() => fits() && inner.clientHeight >= 2400 && panel.scrollHeight > panel.clientHeight))
    return 'Disease chooser has a competing scrollbar';
  if (visible(jump) || visible(el('workflow-top'))) return 'Disease should omit section navigation';
  panel.scrollTop = panel.scrollHeight;
  const inPanel = () => {
    const box = inside('.structure-rows').getBoundingClientRect();
    const y = frame.getBoundingClientRect().top + frame.clientTop + box.top;
    const bounds = panel.getBoundingClientRect();
    return y >= bounds.top - 1 && y + box.height <= bounds.bottom + 1;
  };
  if (!await waitFor(() => fits() && panel.scrollTop > 2000 && inPanel()))
    return 'Cannot reach the last Disease row using the panel scrollbar';
  selectWindow(el('tab-structures'));
  if (!await waitFor(() => inner.clientHeight < 2400 && inner.scrollHeight > inner.clientHeight))
    return 'Disease frame height leaked into Structures';
  jump.value = label('Structures').value;
  jump.dispatchEvent(new Event('change'));
  if (!await waitFor(() => inner.scrollTop > 1500)) return 'Structures section jump did not scroll';
  el('workflow-top').click();
  if (!await waitFor(() => inner.scrollTop === 0)) return 'Structures back to top';
  el('workflow-owner').click();
  if (!await waitFor(() => fits() && inner.clientHeight >= 2400 && el('workflow-outline').hidden))
    return 'Disease did not recover its full height without section navigation';
  replies.style.removeProperty('min-height');
  if (!await waitFor(() => fits() && inner.clientHeight < 2400)) return 'Disease retained empty space after filtering';
  selectWindow(el('tab-home'));
  const search = el('option-search');
  search.value = 'Choose structures';
  search.dispatchEvent(new Event('input'));
  const live = () => document.querySelector('#option-list [data-open="structures"][data-jump="workflow-current"]');
  if (!visible(live())) return 'Home did not find the current live chooser';
  live().click();
  if (!el('structures').contains(frame) || chooser !== current() || !inside('[name=pick]').checked)
    return 'Home did not return to the live chooser';
  if (!await step('review') || label('Research replies') || !label('Structures') ||
      el('workflow-current').textContent !== 'Review structures') return 'review shows stale research controls';
  if (find.value || el('workflow-matches').childElementCount || finder.open) return 'old controls retained';
  selectWindow(el('tab-home'));
  if (live() || visible(el('workflow-current'))) return 'Home retained a stale workflow search result or heading';
  selectWindow(el('tab-disease'));
  if (!visible(route('structures')) || route('structures').textContent !== 'Structures · 07' ||
      !visible(el('workflow-current'))) return 'missing Structures review link or heading';
  inside('.campaign').style.minHeight = '2400px';
  if (!await waitFor(() => current().scrollingElement.clientHeight >= 2400)) return 'Disease review did not expand';
  panel.scrollTop = 1500;
  selectWindow(el('tab-home'));
  selectWindow(el('tab-disease'));
  if (panel.scrollTop !== 1500) return 'Disease review lost its position on a tab switch';
  route('structures').click();
  if (!await step('checks') || !el('disease').contains(frame) || !route('results') ||
      route('structures') || route('screening') || route('refolding')) return 'move to recommendations after selection review';
  if (panel.scrollTop !== 0) return 'New Disease step kept the previous scroll position';
  const checks = current();
  if (inside('.screen-board-page > h2').textContent !== 'Results board' || visible(intro))
    return 'incorrect Results board heading or Disease instructions';
  const createReport = el('workflow-create-pdf');
  if (!visible(createReport) || route('results').nextElementSibling !== createReport ||
      createReport.textContent !== 'Create PDF report') return 'missing PDF action beside Results';
  createReport.click();
  if (!visible(el('pdf-form')) || document.activeElement !== el('pdf-title')) return 'workflow PDF action missed the saved report form';
  selectWindow(el('tab-disease'));
  if (current() !== checks) return 'PDF action replaced the live results';
  selectWindow(el('tab-home'));
  for (const [term, anchor] of [['Downloads', 'workflow-current'], ['Previous screens', 'workflow-history'],
                               ['Validation', 'workflow-validation']]) {
    search.value = term;
    search.dispatchEvent(new Event('input'));
    if (!document.querySelector('#option-list [data-open="results"][data-jump="' + anchor + '"]'))
      return 'Home omitted ' + term;
  }
  document.querySelector('#option-list [data-open="results"][data-jump="workflow-validation"]').click();
  if (!el('results').contains(frame) || current().activeElement !== inside('[data-validation-checks]'))
    return 'Home did not reveal validation recommendations';
  selectWindow(el('tab-disease'));
  const screeningLink = [...el('workflow-destinations').children].find(link => link.textContent === 'Screening recommendations');
  if (!visible(screeningLink)) return 'missing direct screening recommendation shortcut';
  screeningLink.click();
  if (current() !== checks || current().activeElement !== inside('[data-screening-methods]'))
    return 'direct screening shortcut lost the live section';
  el('workflow-owner').click();
  route('results').click();
  if (!el('results').contains(frame) || !visible(jump) || !visible(el('workflow-top')))
    return 'recommendations and section navigation in Generation Results';
  for (const [title, selector] of [['Screening recommendations', '[data-screening-methods]'],
                                   ['Previous screens', '[data-retired-screen-history]'],
                                   ['Validation recommendations', '[data-validation-checks]']]) {
    if (!label(title)) return 'missing workflow section ' + title;
    jump.value = label(title).value;
    jump.dispatchEvent(new Event('change'));
    if (current().activeElement !== inside(selector)) return 'section keyboard focus for ' + title;
    if (selector === '[data-screening-methods]') inside('[name=sample]').click();
  }
  if (checks !== current() || !el('results').contains(frame) || !inside('[name=sample]').checked)
    return 'check states lost between recommendation sections';
  el('workflow-owner').click();
  if (!await step('boards')) return 'missing saved reports page';
  const tabs = el('workflow-result-tabs'), picker = inside('#atom-sample');
  const articles = [...current().querySelectorAll('.axis-board')];
  const selected = i => tabs.children[i]?.ariaSelected === 'true' && visible(articles[i]) && !visible(articles[1-i]);
  if (!visible(tabs) || tabs.children.length !== 2 || !selected(0) || tabs.previousElementSibling !== el('workflow-current') ||
      inside('.screen-board-page').getBoundingClientRect().top >= inside('.atom-views').getBoundingClientRect().top ||
      articles.some(article => !article.querySelector('h3 + div caption')?.textContent.endsWith('Element-dependent bond lengths')))
    return 'missing per-structure tabs or misplaced board';
  const rendered = () => current().querySelectorAll('.atom-stage canvas').length === 3 &&
    [...current().querySelectorAll('.atom-status')].every(status => status.textContent.startsWith('1 atom.'));
  if (!await waitFor(rendered)) return 'read-only structure views did not load';
  picker.value = '1';
  picker.dispatchEvent(new Event('change'));
  tabs.firstElementChild.dispatchEvent(new KeyboardEvent('keydown', {key: 'ArrowRight'}));
  if (!selected(1) || picker.value !== '2' || !await waitFor(rendered)) return 'structure tab and saved view disagree';
  inside('.atom-reset').click();
  route('results').click();
  if (visible(tabs) || !articles.every(visible) || !inside('.axis-board h3 + p')) return 'Disease tabs leaked into Results';
  el('workflow-owner').click();
  if (!selected(1)) return 'lost current structure returning to Disease';
  tabs.firstElementChild.click();
  if (!selected(0) || picker.value !== '1') return 'lost sample within the structure';
  picker.value = '2';
  picker.dispatchEvent(new Event('change'));
  if (!selected(1)) return 'picker did not update the selected report';
  if (!await step('overview') || !await waitFor(rendered)) return 'missing status overview';
  const gallery = inside('.atom-grid');
  const statusLayout = name => {
    const article = inside('#' + name + '-one').parentElement;
    const sequence = 'h3 + .status-grid + .report-gallery + input + label + input + label + .axis-panels + [data-candidate-decisions]';
    const position = selector => article.querySelector(selector).getBoundingClientRect();
    const controls = position('.report-view-options'), side = position('.atom-refine');
    return visible(article) && article.querySelector(sequence + ' caption')?.textContent.endsWith('Element-dependent bond lengths') &&
      article.querySelector('.atom-grid') === gallery && gallery.querySelectorAll('canvas').length === 3 &&
      position('.status-grid').bottom <= position('.atom-grid').top &&
      position('.atom-grid').bottom <= controls.top && position('#atom-sample').height < 34 &&
      (article.clientWidth < 760 ? controls.bottom <= side.top : controls.right <= side.left) &&
      position('.report-gallery').bottom <= position(':scope > label:first-of-type').top &&
      position(':scope > label:last-of-type').bottom <= position('.axis-panels').top;
  };
  if (!statusLayout('First')) return 'overview and views missing above the first verdict';
  const views = [...gallery.querySelectorAll('.atom-stage')];
  const sameRow = () => views.length === 3 && views.every((view, i) => visible(view) &&
    view.offsetTop === views[0].offsetTop && (!i || view.getBoundingClientRect().left >= views[i-1].getBoundingClientRect().right)) &&
    gallery.scrollWidth <= gallery.clientWidth + 1;
  if (!sameRow()) return 'three structure views must fit on one row';
  const full = el('panel-fullscreen');
  full.click();
  if (!await waitFor(() => full.ariaPressed === 'true' && el('workspace-panel').offsetWidth === innerWidth &&
      el('workspace-panel').offsetHeight === innerHeight && sameRow())) return 'failed to expand the active workflow';
  full.click();
  if (!await waitFor(() => full.ariaPressed === 'false' && sameRow())) return 'failed to restore workflow size';
  const expand = gallery.querySelector('.atom-full');
  if (!visible(expand) || gallery.querySelectorAll('.atom-full:not([hidden])').length !== 3) return 'missing full screen views';
  expand.click();
  if (!await waitFor(() => expand.textContent === 'Exit full screen' && views[0].clientWidth > innerWidth * .8))
    return 'individual view did not fill the screen';
  expand.click();
  if (!await waitFor(() => expand.textContent === 'Full screen' && sameRow() && statusLayout('First')))
    return 'failed to restore the three views';
  const colors = inside('#atom-color-mode');
  colors.value = 'role';
  colors.dispatchEvent(new Event('change'));
  if (!visible(inside('[data-role-colors]')) || visible(inside('[data-secondary-colors]'))) return 'wrong compact display legend';
  inside('label[for=First-two]').click();
  if (visible(inside('.axis-panel:first-child')) || !visible(inside('.axis-panel:last-child')))
    return 'selected saved result did not open beneath the tabs';
  const detail = inside('.axis-panel:last-child .axis-full');
  if (!visible(detail)) return 'missing result tab expansion';
  detail.click();
  if (!await waitFor(() => detail.textContent === 'Exit full screen' && !visible(gallery))) return 'failed to expand selected tab';
  inside('label[for=First-one]').click();
  const first = inside('.axis-panel:first-child .axis-full');
  if (!visible(first) || first.textContent !== 'Exit full screen' || visible(detail)) return 'cannot switch full screen results';
  inside('label[for=First-two]').click();
  detail.click();
  if (!await waitFor(() => detail.textContent === 'Full screen' && inside('#First-two').checked && sameRow()))
    return 'restoring the view lost the selected result';
  tabs.lastElementChild.click();
  if (!statusLayout('Second') || !inside('#Second-one').checked || !await waitFor(rendered))
    return 'second structure lost its status or views';
  tabs.firstElementChild.click();
  if (!statusLayout('First') || !inside('#First-two').checked) return 'first structure lost its selected status';
  route('results').click();
  if (inside('.axis-board .atom-grid') || !inside('.atom-views > .atom-options #atom-sample') ||
      !inside('.atom-grid figure > .atom-refine') ||
      !inside('.axis-board h3 + p') || !inside('#First-two').checked ||
      !inside('.axis-board [data-candidate-decisions] + .status-grid')) return 'overview changed Generation Results';
  el('workflow-owner').click();
  if (!statusLayout('First') || !inside('#First-two').checked) return 'overview lost on returning to Disease';
  if (!await step('categories')) return 'missing categorized results';
  const saved = inside('.axis-board');
  const cards = [...saved.querySelectorAll('.screen-card')], categories = [...saved.querySelectorAll('.screen-tab')];
  const methodIds = [...saved.querySelectorAll('.screen-method')].map(node => node.dataset.screenId).sort();
  if (methodIds.join() !== 'clashes,ensembl_paralog,gravy,protein_charge' ||
      categories.map(t => t.textContent).join() !== 'Paralog,Protein properties,Structure quality' ||
      cards.length !== categories.length || visible(inside('label[for=First-original]'))) return 'wrong saved screen categories';
  if (cards.some(card => !card.closest('.chip-untested') || card.querySelector('strong').textContent !== 'Not decided'))
    return 'measurements without decisions must stay grey';
  for (const [index, card] of cards.entries()) {
    card.click();
    const shown = [...saved.querySelectorAll('.screen-category')].filter(visible);
    if (shown.length !== 1 || categories[index].ariaPressed !== 'true' ||
        shown[0].querySelector('h3').textContent !== categories[index].textContent)
      return 'screen card does not open its own detail';
  }
  const groupFull = saved.querySelector('.screen-category:not([hidden]) .axis-full');
  groupFull.click();
  if (!await waitFor(() => groupFull.textContent === 'Exit full screen' && visible(categories[0])))
    return 'missing full screen category switcher';
  categories[0].click();
  const chart = saved.querySelector('.scale-chart');
  if (!chart?.checkVisibility() || !chart.getBoundingClientRect().width || !visible(saved.querySelector('[data-screen-id=ensembl_paralog]')))
    return 'lost a measurement or history entry in the same category';
  saved.querySelector('.screen-category:not([hidden]) .axis-full').click();
  if (!await waitFor(() => groupFull.textContent === 'Full screen')) return 'cannot restore grouped results';
  tabs.lastElementChild.click();
  const empty = inside('.axis-board:not([data-other-structure])');
  if (!visible(empty.querySelector('.no-screens')) || visible(empty.querySelector('.status-grid')) ||
      visible(empty.querySelector('.screen-tabs')) || visible(empty.querySelector('.axis-panels')) ||
      current().querySelectorAll('[name=screen_method]:checked').length !== 6) return 'unrun screens or changed selection';
  tabs.firstElementChild.click();
  if (!visible(categories[0]) || categories[0].ariaPressed !== 'true') return 'lost selected category between structures';
  if (!await step('outcomes')) return 'missing outcome colors';
  const outcomeCards = new Map([...current().querySelectorAll('.screen-card')].map(card =>
    [card.querySelector('span').textContent, card]));
  for (const [title, color, word] of [
    ['Paralog', 'clear', 'Clear'], ['Protein properties', 'hit', 'Hit'], ['Structure quality', 'untested', 'Not decided'],
    ['Folds & alignment', 'clear', 'Clear'], ['Solubility', 'untested', 'Not decided'], ['Binding & interfaces', 'hit', 'Hit'],
  ]) {
    const card = outcomeCards.get(title);
    if (!card?.closest('.chip-' + color) || card.querySelector('strong').textContent !== word)
      return 'wrong result color for ' + title;
  }
  if (outcomeCards.get('Protein properties').querySelector('small').textContent !== '2 screens' ||
      current().querySelectorAll('.screen-method [data-decision]').length !== 9) return 'lost separate method results';
  route('results').click();
  if (!await step('options') || !el('disease').contains(frame) || visible(el('workflow-destinations')) || visible(tabs))
    return 'optional page route cleanup';
  const form = inside('form');
  const fresh = inside('[value=fresh]');
  fresh.focus();
  form.addEventListener('submit', event => event.preventDefault(), {once: true});
  form.requestSubmit(fresh);
  if (!await step('review') || !retained()) return 'cancelled restart cleared drafts';
  function restart() {
    const button = inside('[value=fresh]');
    button.focus();
    inside('form').requestSubmit(button);
  }
  restart();
  if (!await waitFor(() => inside('[data-open-longevity]') && visible(intro) && !el('binder-setup').disabled) ||
      !drafts.every((field, index) => field.value === initial[index]) || pdf.checked)
    return 'accepted restart did not restore setup defaults';
  editDrafts();
  if (!await step('review')) return 'review before conflicting restart';
  route('structures').click();
  inside('form').action = '/workflow/live/step/conflict';
  restart();
  if (!await waitFor(() => visible(el('workflow-recover')) && el('disease').contains(frame)) || !retained() ||
      !el('workflow-status').textContent.includes('not applied')) return 'rejected restart lost drafts or its warning';
  el('workflow-recover').click();
  if (!await waitFor(() => inside('[data-open-longevity]') && el('workflow-recover').hidden &&
      !el('binder-setup').disabled) || !retained())
    return 'current page recovery after conflict';
  if (!await step('review')) return 'reopen review';
  route('structures').click();
  frame.contentWindow.location.replace('/workflow/live/step/unavailable');
  if (!await waitFor(() => visible(el('workflow-recover')) && el('disease').contains(frame))) return 'missing recovery control';
  el('workflow-recover').click();
  if (!await waitFor(() => inside('[data-open-longevity]') && el('workflow-recover').hidden))
    return 'GET current page recovery failed';
  frame.contentWindow.location.replace('/workflow/live/step/retry');
  if (!await waitFor(() => visible(el('longevity-start')) && el('longevity').contains(frame) &&
      location.hash === '#longevity')) return 'prefilled retry opened in a hidden tab';
  el('workflow-close').click();
  if (!await waitFor(() => frame.hidden && el('workflow-outline').hidden && el('workflow-stage').hidden))
    return 'workflow state retained after close';
  return 'ok';
}

// Run on a fresh document so the combined navigation suite stays below the
// browser's per-document history rate limit. All workflow responses are fixtures.
async function checkDynamicViews(selectWindow) {
  const find = selector => document.querySelector(selector);
  const tabs = [...find('#tabs').querySelectorAll('[role="tab"]')];
  const frame = find('#workflow-frame');
  const embedded = selector => frame.contentDocument?.querySelector(selector);
  const visible = el => el?.checkVisibility({visibilityProperty: true}) && el.offsetWidth > 0;
  const active = tab => tab.ariaSelected === 'true' && location.hash === '#' + tab.getAttribute('aria-controls');
  const waitFor = async check => {
    for (let i = 0; i < 200; i++) {
      if (check()) return true;
      await new Promise(done => setTimeout(done, 25));
    }
    return false;
  };
  if (!await waitFor(() => find('#longevity-list').childElementCount === 100)) return 'direct Longevity reading list';
  if (find('#panel-title').textContent !== 'Life Extensions/Longevity Search' ||
      find('#longevity-workflow > h2') || !visible(find('#longevity-library'))) return 'Longevity first page heading';
  find('#longevity-open').click();
  if (!await waitFor(() => embedded('[data-open-longevity]') && visible(find('#longevity-start'))))
    return 'open workflow for tab 05';
  frame.contentWindow.location.replace('/workflow/live/step/llm');
  if (!await waitFor(() => embedded('.llm-search')?.hidden && !find('#power-llm').hidden))
    return 'connect the Longevity model list';
  if (!find('#workflow-stage').hidden || visible(find('#workflow-current')) || find('[data-workflow-tab="structures"]') ||
      !find('#longevity-library').hidden || find('#panel-title').textContent !== 'Life Extensions/Longevity Search')
    return 'unexpected Longevity chooser shortcut, reading list or title';
  const form = embedded('form');
  const posts = [];
  form.addEventListener('submit', event => {
    event.preventDefault();
    posts.push(new FormData(form, event.submitter));
  }, true);
  if (visible(embedded('h2')) || visible(embedded('.llm-grok-bot')) ||
      !['back', 'forward', 'start', 'fresh'].every(value => visible(embedded('[name=__nav][value=' + value + ']'))) ||
      !visible(embedded('.page-actions-top > button:last-child')) || !visible(embedded('.llm-add-structures')) ||
      embedded('[value=rank]').textContent !== 'Ask selected models to rank structures separately from the longevity studies' ||
      !['ask', 'missing', 'rank'].every(value => visible(embedded('[name=next][value=' + value + ']'))))
    return 'Longevity must retain the native question, searches, download and navigation';
  const ai = selector => find('#ai-llm-models ' + selector);
  const power = selector => find('#power-llm-models ' + selector);
  const question = find('#ai-question');
  const modelNotice = find('#ai-search #ai-model-notice');
  embedded('[name=next][value=missing]').click();
  if (posts.length || !visible(modelNotice) || modelNotice.textContent !== 'Tick a model for the search.' ||
      !visible(ai('[name=all_models]'))) return 'prompt for a model in bottom AI search without submitting';
  ai('[data-saved=no]').click();
  if (!visible(modelNotice)) return 'Grok Bot is question-only';
  ai('[data-saved=no]').click();
  ai('[data-saved=yes]').click();
  if (!modelNotice.hidden || posts.length) return 'choosing a model clears the search prompt without submitting';
  ai('[data-saved=yes]').click();
  find('#ai-close').click();
  embedded('[name=next][value=rank]').click();
  if (!visible(modelNotice) || posts.length) return 'rank also prompts for a keyed model';
  find('#ai-power').click();
  power('[data-saved=yes]').click();
  if (!modelNotice.hidden || posts.length) return 'Power-Ups clears the same model prompt';
  power('[data-saved=yes]').click();
  find('#power-return').click();
  find('#ai-toggle').click();
  if (!visible(ai('[name=all_models]')) || !visible(ai('.llm-grok-bot .hint')) ||
      question.value !== 'Draft' || visible(find('#ai-send'))) return 'show the workflow in AI search';
  ai('[name=all_models]').click();
  if (ai('[data-saved=no]').checked || !power('[name=all_models]').checked ||
      new FormData(form).getAll('model').join() !== 'nvidia|test,openrouter|test') return 'select only keyed models';
  if (!visible(ai('[name=custom_model]')) || new FormData(form).has('custom_model'))
    return 'select all must exclude custom servers';
  ai('[name=custom_model]').click();
  if (!power('[name=custom_model]').checked || new FormData(form).get('custom_model') !== 'custom-local')
    return 'custom server selection sync';
  power('[name=custom_model]').click();
  if (new FormData(form).has('custom_model')) return 'clear custom server selection';
  find('#ai-show-message').click();
  find('#ai-text').value = 'Separate draft';
  find('#ai-show-longevity').click();
  find('#ai-power').click();
  if (!active(find('#tab-power')) || !visible(power('[data-saved=yes]')) || visible(question))
    return 'open Power-Ups from Longevity search';
  power('[data-saved=yes]').click();
  power('[data-saved=no]').click();
  if (!ai('[name=all_models]').indeterminate || !ai('[data-saved=no]').checked || posts.length)
    return 'Power-Ups selection must sync without sending';
  find('#power-return').click();
  if (embedded('form') !== form || !visible(embedded('.llm-question'))) return 'lost Longevity form';
  embedded('.llm-add-structures').click();
  embedded('.llm-ask-actions button.nav').click();
  if (!visible(question) || question.value !== 'Draft #1') return 'selected structures in AI search';
  question.value += '?';
  question.dispatchEvent(new Event('input'));
  find('#ai-ask').click();
  find('#ai-close').click();
  for (const value of ['ask', 'missing', 'rank']) embedded('[name=next][value=' + value + ']').click();
  if (posts.map(data => data.get('next')).join() !== 'ask,ask,missing,rank' ||
      posts.some(data => data.getAll('model').join() !== 'openrouter|test,grokbot|chief-of-staff' ||
        data.has('all_models') || data.get('llm_question') !== 'Draft #1?' || data.get('pick') !== '1') ||
      find('#ai-text').value !== 'Separate draft') return 'one native post per action and independent AI draft';
  selectWindow(find('#tab-structures'));
  if (!visible(find('#workflow-current')) || !visible(embedded('.llm-search')) ||
      !visible(find('#workflow-finder')) || !visible(find('#workflow-model')))
    return 'preserve the native chooser and shortcuts in Structures';
  find('#workflow-owner').click();
  if (!find('#workflow-stage').hidden || visible(find('#workflow-current')) || find('[data-workflow-tab="structures"]') ||
      visible(embedded('.llm-search')) || visible(find('#workflow-finder')) || visible(find('#workflow-model')))
    return 'restore the compact Longevity chooser';
  // The provider fixture now offers two different providers. Neither was
  // on this form, so only the independent Grok Bot choice should remain.
  window.dispatchEvent(new Event('game-providers-changed'));
  if (!await waitFor(() => ai('[name=all_models]').disabled && power('[name=all_models]').disabled) ||
      !power('.provider-update') || new FormData(form).getAll('model').join() !== 'grokbot|chief-of-staff')
    return 'removed keys or new, unlisted providers in the current selection';
  embedded('[name=next][value=rank]').click();
  if (!visible(modelNotice) || posts.length !== 4 || document.activeElement !== find('#ai-power'))
    return 'Grok Bot alone cannot start a search';
  find('#ai-close').click();
  frame.contentWindow.location.replace('/workflow/live/step/llm-notice');
  if (!await waitFor(() => embedded('form') !== form && visible(modelNotice)) ||
      embedded('.notice')?.textContent !== 'Other notice') return 'move only the server model warning to AI search';
  frame.contentWindow.location.replace('/workflow/live/step/finished');
  if (!await waitFor(() => find('#generation-downloads a'))) return 'load tab 05 fixture';
  if (!modelNotice.hidden || !find('#ai-views').hidden || !find('#power-llm').hidden || question.value || ai('input') || power('input'))
    return 'stale workflow controls after leaving Longevity search';
  const dynamics = find('#tab-dynamics');
  const finished = frame.contentDocument;
  const resultsRoute = find('[data-workflow-tab="results"]');
  if (!visible(resultsRoute)) return 'missing live Results link';
  const shortcuts = [resultsRoute, find('#workflow-create-pdf'), find('#workflow-dynamics')];
  if (!shortcuts.every(visible) || shortcuts.some((item, i) =>
      item.getBoundingClientRect().top !== resultsRoute.getBoundingClientRect().top ||
      (i && item.previousElementSibling !== shortcuts[i-1]))) return 'Results, PDF and Forward must share a row';
  resultsRoute.click();
  if (find('#workflow-create-pdf') || !find('.workflow-tools #workflow-dynamics'))
    return 'workflow shortcuts left behind on the borrowed Results page';
  if (!find('#results').contains(frame) || frame.contentDocument !== finished || !visible(embedded('a[download]')))
    return 'Results tab did not preserve the live document';
  if (find('#workflow-owner').textContent !== 'Longevity · 03') return 'Longevity return link number';
  find('#workflow-owner').click();
  const resultsArchive = find('#saved-dynamics [data-records]');
  const title = 'H.U.M.A.N / Forward / iid / MP4';
  const link = embedded('[data-dynamic-view="dynamics"]');
  if (tabs[4] !== dynamics || !visible(find('#workflow-dynamics')) || !visible(link) ||
      link.textContent !== title + ' · 05' || embedded('[data-dynamic-view="human"]') || find('#dynamic-human') ||
      find('#dynamic-playback') || find('#dynamic-rbase') || find('#dynamics .edit-views') ||
      find('#dynamic-title').textContent !== title) return 'tab 05 result shortcuts';
  embedded('label[for=results-tab-human]').click();
  const textDraft = embedded('[name="human_names"]');
  if (!visible(textDraft) || active(dynamics)) return 'HUMAN stays in the original results';
  textDraft.value = 'Sample draft';
  textDraft.dispatchEvent(new Event('input', {bubbles: true}));
  link.click();
  if (!active(dynamics) || find('#panel-title').textContent !== 'Forward Simulation / iid / MP4' ||
      find('#dynamic-title').textContent !== title || !find('#dynamic-live').contains(frame) ||
      !await waitFor(() => !visible(embedded('a[download]')))) return 'simulation panel in tab 05';
  const iid = embedded('[name="dynamics_task"][value="iid"]');
  const forward = embedded('[name="dynamics_task"][value="forward"]');
  if (!visible(iid) || !visible(forward) || !forward.checked || visible(textDraft) ||
      resultsArchive.dataset.records !== 'dynamics') return 'simulation options in tab 05';
  iid.click();
  if (!iid.checked || forward.checked || find('#dynamic-mode').textContent !== 'iid' ||
      embedded('form').dispatchEvent(new Event('submit', {cancelable: true})))
    return 'simulation choice or implicit submit';
  if (!visible(find('#frame-start')) || !visible(find('#frame-play')) || !visible(find('#movie-start')) ||
      !visible(find('#movie-explorer summary')) || visible(find('#rbase-modes'))) return 'combined playback controls';
  find('#movie-explorer summary').click();
  if (!visible(find('#movie-add-files')) || !visible(find('#movie-source-folder')) ||
      frame.contentDocument !== finished || !iid.checked || !visible(iid)) return 'retain simulation draft while browsing';
  find('#dynamic-return').click();
  if (!find('#workflow-steps').contains(frame) || !embedded('#results-tab-human').checked ||
      textDraft.value !== 'Sample draft' || !visible(textDraft)) return 'retain HUMAN draft';
  if (!active(find('#tab-longevity')) || !find('#longevity').contains(frame) || frame.contentDocument !== finished || !visible(embedded('a[download]')))
    return 'tab 05 restores original result document';
  find('#workflow-dynamics').click();
  if (!find('#dynamic-live').contains(frame) || frame.contentDocument !== finished ||
      !visible(iid) || !iid.checked || !find('#movie-explorer').open) return 'reopen the combined view';
  frame.contentWindow.location.replace('/workflow/live/step/unavailable');
  if (!await waitFor(() => active(find('#tab-longevity')) && visible(find('#workflow-recover')) &&
      find('#workflow-steps').contains(frame))) return 'missing recovery from borrowed view';
  find('#workflow-close').click();
  if (!await waitFor(() => frame.hidden && find('#workflow-dynamics').hidden && !find('#dynamic-live iframe')))
    return 'release closed result panels';
  selectWindow(dynamics);
  if (!active(dynamics) || !find('#dynamic-mode').hidden || !find('#dynamic-return').hidden ||
      !visible(find('#rbase-modes')) || !visible(find('#frame-play')) || !visible(find('#movie-mode')) ||
      !find('#saved-dynamics').open) return 'closed workflow must leave playback, MP4, archive and mode guide';
  return 'ok';
}

async function checkEdits(selectWindow) {
  const el = id => document.getElementById(id);
  const set = (id, value) => {
    el(id).value = value;
    el(id).dispatchEvent(new Event('input', {bubbles: true}));
  };
  selectWindow(el('tab-edits'));
  for (let i = 0; i < 300 && el('mark-batch').disabled; i++) await new Promise(done => setTimeout(done, 100));
  if (el('mark-batch').disabled) return 'Manual Edits requires the live viewer';
  const kinds = [...el('mark-kinds').querySelectorAll('input:not(:disabled)')];
  if (kinds.length < 2) return 'missing segments for the default example';
  const marked = () => parseInt(el('mark-status').textContent, 10) || 0;
  const count = id => parseInt(el('mark-' + id + '-count').textContent.replaceAll(',', ''), 10);
  kinds[0].click();
  kinds[1].click();
  const checks = [...el('mark-options').querySelectorAll('input:checked')];
  if (checks.length < 2 || count('segment') !== checks.length || marked()) return 'combined preview';
  checks[0].click();
  if (count('segment') !== checks.length - 1) return 'individual segment selection';
  checks[0].click();
  set('mark-element', 'C');
  set('mark-limit', '1');
  if (count('element') !== 1 || count('segment') !== checks.length ||
      count('residue') !== checks.length || !count('chain')) return 'preview metrics';
  el('mark-add').click();
  if (marked() !== checks.length || !el('mark-add').disabled || el('mark-remove').disabled) return 'add once';
  el('mark-remove').click();
  if (marked()) return 'batch removal';
  el('undo-mark').click();
  if (marked() !== checks.length) return 'undo batch removal';
  el('undo-mark').click();
  if (marked() || !el('undo-mark').disabled) return 'single undo per batch';
  el('redo-mark').click();
  if (marked() !== checks.length) return 'redo all marks in one step';
  el('undo-mark').click();
  el('mark-reset').click();
  el('mark-custom').open = true;
  const a = kinds[0].value, b = kinds[1].value;
  set('mark-' + a + '-groups', '1');
  set('mark-' + a + '-limit', '2');
  set('mark-' + a + '-element', 'C');
  set('mark-' + b + '-groups', '1');
  set('mark-' + b + '-limit', '1');
  set('mark-' + b + '-element', 'O');
  if (count('segment') !== 2 || count('element') !== 2 || !el('mark-preview').textContent.startsWith('3 atoms'))
    return 'independent group rules';
  if (!kinds.slice(0, 2).every(kind => kind.nextElementSibling.textContent.startsWith('1 / ')) ||
      (checks.length > 2 && !el('mark-chosen').textContent.includes('2 of ' + checks.length)))
    return 'matching segment totals';
  if (el('mark-rules').scrollWidth > el('mark-rules').clientWidth + 1) return 'rule controls horizontal overflow';
  el('mark-3d').click();
  if (marked() || el('mark-3d').ariaPressed !== 'true') return '3D preview must not commit marks';
  el('mark-add').click();
  if (marked() !== 3 || !el('redo-mark').disabled || el('mark-3d').ariaPressed !== 'false')
    return 'new mixed batch closes preview and replaces redo history';
  set('mark-' + a + '-limit', '3');
  if (!el('mark-overlap').textContent.includes('1 new · 3 marked')) return 'overlapping batch count';
  el('mark-add').click();
  if (marked() !== 4) return 'deduplicate overlapping highlights';
  el('undo-mark').click();
  if (marked() !== 3) return 'undo keeps earlier highlights';
  el('undo-mark').click();
  set('mark-' + a + '-groups', '-1');
  if (!el('mark-add').disabled || !el('mark-3d').disabled) return 'invalid custom group count';
  el('mark-defaults').click();
  if (el('mark-custom-count').textContent || count('segment') !== checks.length) return 'clear overrides';
  el('mark-custom').open = false;
  set('mark-limit', '0');
  if (!el('mark-add').disabled || el('mark-preview').dataset.error !== 'true') return 'reject invalid count';
  set('mark-limit', '1000000');
  if (!el('mark-add').disabled || !el('mark-preview').textContent.includes('too small')) return 'undersized segments';
  el('mark-reset').click();
  el('mark-model').click();
  set('mark-first', '5');
  set('mark-last', '1');
  if (!el('mark-add').disabled || el('mark-preview').dataset.error !== 'true') return 'reject reversed range';
  set('mark-first', '');
  set('mark-last', '');
  set('mark-limit', '45');
  el('mark-add').click();
  if (marked() !== 45 || el('mark-pages').hidden) return 'whole model batch';
  el('mark-next').click();
  if (el('marks').children.length !== 5) return 'mark pagination';
  el('marks').firstElementChild.click();
  if (marked() !== 44) return 'remove an individual atom';
  el('mark-reset').click();
  if (marked() !== 44 || el('mark-limit').value) return 'reset selection only';
  el('clear-marks').click();
  if (marked()) return 'clear all marks';
  el('undo-mark').click();
  if (marked() !== 44) return 'undo clear marks';
  if (el('edits').scrollWidth > el('edits').clientWidth + 1) return 'editor horizontal overflow';
  selectWindow(el('tab-home'));
  el('home-tool').value = 'edits';
  el('home-tool').dispatchEvent(new Event('change'));
  if (!el('home-controls').contains(el('mark-batch')) || el('mark-batch').disabled || marked() !== 44)
    return 'edit state shared with Home';
  await window.gameViewer.showCage();
  if (marked() || !el('undo-mark').disabled || !el('redo-mark').disabled || !el('mark-model').checked ||
      !el('mark-segments').hidden || el('mark-unassigned').hidden) return 'reset for unannotated model';
  const frames = [1, 2].map(n => [
    'MODEL        ' + n,
    'HETATM    1  C   LIG A   1       ' + n + '.000   0.000   0.000  1.00  0.00           C  ',
    'ENDMDL',
  ].join('\n')).join('\n') + '\nEND';
  await window.gameViewer.load(frames, 'pdb', 'Two frames');
  el('mark-add').click();
  if (marked() !== 1) return 'whole model with no segment labels';
  el('frame-next').click();
  if (el('frame-index').value !== '1' || marked() || !el('undo-mark').disabled || el('mark-add').disabled)
    return 'mark reset on frame change';
  return 'ok';
}

async function checkModelChoices(selectWindow) {
  const el = id => document.getElementById(id);
  for (let i = 0; !el('model-openai') && i < 100; i++) await new Promise(done => setTimeout(done, 25));
  if (el('tab-model') || el('tab-power').ariaSelected !== 'true' ||
      !el('power').contains(el('binder-settings')) || !el('power').contains(el('providers')) ||
      !el('power').contains(el('power-llm')) || el('panel-title').textContent !== 'Power-Ups / Models')
    return 'Model bookmark should open the combined tab';
  for (const [provider, value, label] of [
    ['openai', 'gpt-6.1-terra', 'Terra'], ['openai', 'gpt-6-luna', 'Luna'], ['openai', 'gpt-6.1-sol', 'Sol'],
    ['claude', 'claude-fable-5-1', 'Fable 5.1'], ['claude', 'claude-opus-5-5', 'Opus 5.5'], ['claude', 'claude-opus-5', 'Opus 5'],
    ['openai', 'gpt-6.3-astra', 'Astra 6.3'], ['openai', 'gpt-6.2-sol', 'Sol 6.2'],
    ['openai', 'gpt-6.2-astra', 'Astra 6.2'], ['grok', 'grok-4.8', 'Grok 4.8'],
  ]) {
    const picker = el('model-' + provider);
    if (!picker?.offsetWidth || picker.disabled || picker.size < Math.min(6, picker.length))
      return 'missing expanded model list for ' + provider;
    picker.value = value;
    picker.dispatchEvent(new Event('change', {bubbles: true}));
    if (picker.selectedOptions[0]?.text !== label || el('power-model-' + provider).value !== value ||
        el('power-model-' + provider).size < 2 ||
        !el('power-model-' + provider).selectedOptions[0]?.text.includes(label))
      return 'Both model lists must offer ' + label;
  }
  selectWindow(el('tab-power'));
  for (const id of ['binder-title', 'provider-title', 'custom-editor']) {
    el('power-sections').querySelector('[data-jump="' + id + '"]').click();
    const target = id === 'custom-editor' ? el(id).querySelector('summary') : el(id);
    if (document.activeElement !== target || el('tab-power').ariaSelected !== 'true')
      return 'Power-Ups / Models shortcut for ' + id;
  }
  el('custom-editor').open = false;
  const waitFor = async test => {
    for (let i = 0; i < 200 && !test(); i++) await new Promise(done => setTimeout(done, 25));
    return test();
  };
  const change = (id, value) => {
    el(id).value = value;
    el(id).dispatchEvent(new Event('change'));
  };
  for (const provider of ['openai', 'claude']) {
    const link = el('model-fields').querySelector('[aria-controls="provider-' + provider + '"]');
    if (!link?.checkVisibility()) return 'missing provider link';
    link.click();
    if (document.activeElement !== el('power-model-' + provider)) return 'show full model list from defaults';
    el('list-' + provider + '-models').click();
    if (!el('custom-editor').open || el('custom-provider').value !== provider) return 'provider account shortcut';
    if (!el('account-load').checkVisibility()) return 'missing account model control';
    if (!await waitFor(() => !el('account-choices').hidden && el('account-models').length === 2))
      return 'account model listing';
    change('account-models', provider + '-extra');
    el('custom-add').click();
    if (!await waitFor(() => [...el('power-model-' + provider).options].some(o => o.value === provider + '-extra')))
      return 'add provider model';
  }
  change('custom-provider', 'custom');
  el('custom-id').value = 'sample-local';
  el('custom-name').value = 'My server';
  el('custom-url').value = 'http://localhost:1234/v1';
  el('custom-secret').value = 'test-local-value';
  el('custom-add').click();
  if (!await waitFor(() => el('custom-saved').childElementCount === 3) || el('custom-secret').value ||
      el('custom-saved').textContent.includes('test-local-value') || el('power-model-grok').value !== 'grok-4.8')
    return 'custom server and pending provider defaults';
  el('ai-toggle').click();
  if (!await waitFor(() => [...el('ai-provider').options].some(o => o.text.includes('My server (sample-local)'))))
    return 'server in AI search';
  el('ai-close').click();
  el('custom-saved').lastElementChild.querySelector('button').click();
  if (!await waitFor(() => el('custom-saved').childElementCount === 2)) return 'remove a custom server';
  selectWindow(el('tab-home'));
  const search = el('option-search');
  search.value = 'Astra 6.3';
  search.dispatchEvent(new Event('input', {bubbles: true}));
  if (!el('option-list').querySelector('[data-open="power"][data-jump="model-openai"]'))
    return 'find an OpenAI model by name in Power-Ups / Models';
  return 'ok';
}

async function checkMachinesZoom() {
  const el = id => document.getElementById(id);
  await document.fonts.ready;
  await window.gameViewer.showCage();
  const canvas = el('molecule').querySelector('canvas');
  if (!canvas || el('reset').disabled) return 'live viewer required for zoom test';
  el('reset').click();
  const restore = el('scene-page');
  const ring = el('reticle');
  if (ring.hidden || restore.ariaPressed !== 'false') return 'Machines starts with the reticle';
  for (let i = 0; i < 10 && !ring.hidden; i++) {
    canvas.dispatchEvent(new WheelEvent('wheel', {detail: 1, bubbles: true, cancelable: true}));
  }
  const {x, y, width, height} = restore.getBoundingClientRect();
  if (!ring.hidden || restore.ariaPressed !== 'true' || document.fullscreenElement ||
      el('molecule').clientWidth !== innerWidth || el('molecule').clientHeight !== innerHeight ||
      !restore.contains(document.elementFromPoint(x + width / 2, y + height / 2)))
    return 'wheel zoom expands across Machines with a reachable restore button';
  restore.click();
  if (ring.hidden || restore.ariaPressed !== 'false' || location.hash !== '#machines' ||
      el('tab-machines').ariaSelected !== 'true') return 'restore keeps Machines selected';
  return 'ok';
}

async function checkGenerationMovie(count, format) {
  const el = id => document.getElementById(id);
  const pause = () => new Promise(done => setTimeout(done, 50));
  const start = el('movie-start');
  const picker = el('movie-files');
  const video = el('movie-preview');
  const download = el('movie-download');
  for (let i = 0; i < 500 && (start.disabled || !el('specimen-detail').textContent.includes('Default')); i++)
    await pause();
  if (start.disabled || !picker.multiple || !picker.checkVisibility()) return 'generation recorder unavailable';
  const before = el('specimen-title').textContent;

  // Use two distinct colors so decoding the endpoints also catches blank or stale frames.
  const file = i => {
    const atom = i === count ? 'O' : 'C';
    const pdb = 'HETATM    1  ' + atom + '   LIG A   1       1.000   0.000   0.000  1.00  0.00           ' + atom + '  \nEND\n';
    const cif = ['data_test', 'loop_', '_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol',
      '_atom_site.label_atom_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_seq_id',
      '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z', '_atom_site.pdbx_PDB_model_num',
      'HETATM 1 ' + atom + ' ' + atom + ' LIG A 1 1.0 0.0 0.0 1', '#', ''].join('\n');
    const extension = format === 'mixed' ? (i % 2 ? 'cif' : 'pdb') : format;
    return new File([extension === 'pdb' ? pdb : cif], 'generation-' + i + '.' + extension);
  };
  const choose = (files, input = picker) => {
    const transfer = new DataTransfer();
    for (const entry of files) transfer.items.add(entry);
    input.files = transfer.files;
    input.dispatchEvent(new Event('change'));
  };
  choose([file(1)]);
  if (start.disabled || !el('movie-file-count').textContent.startsWith('1 file · 1 frame · ')) return 'single file unavailable';
  el('movie-remove-file').click();
  if (!start.disabled || el('movie-sources').length) return 'empty generation selection';
  choose([file(1), new File([], 'empty.pdb')]);
  if (!start.disabled || el('movie-file-count').dataset.error !== 'true') return 'skipped an invalid file';
  const previous = download.href;
  choose([file(1), new File(['invalid'], 'unreadable.pdb')]);
  start.click();
  while (window.gameMovie.recording) await pause();
  if (download.href !== previous || !el('movie-status').textContent.includes('unreadable.pdb'))
    return 'partial video after an unreadable file';
  const files = Array.from({length: count}, (_, i) => file(i + 1));
  choose([...files].reverse());
  if (start.disabled || el('movie-mode').value !== 'generations' || !el('movie-timing').hidden ||
      !el('movie-file-count').textContent.includes(count + (count === 1 ? ' frame' : ' frames'))) return 'generation timing';
  const order = el('movie-sources');
  const explorer = el('movie-explorer');
  explorer.open = true;
  if (order.length !== count || files.some((file, i) => !order.options[i].text.endsWith(file.name))) return 'initial MP4 order';
  // Check that the third file moves up when the second is removed. Reserve the last for folder import.
  if (count >= 4) {
    el('movie-clear-files').click();
    if (order.length || !start.disabled) return 'clear MP4 sources';
    choose(files.slice(0, -1).reverse());
    order.selectedIndex = 1;
    el('movie-remove-file').click();
    if (order.length !== count - 2 || !order.options[1].text.endsWith(files[2].name)) return 'remove one MP4 source';
    choose([new File([], 'empty.cif')], el('movie-add-files'));
    if (order.length !== count - 2 || el('movie-source-status').dataset.error !== 'true') return 'reject invalid additions';
    choose([files[1]], el('movie-add-files'));
    if (order.length !== count - 1 || !order.options[1].text.endsWith(files[1].name)) return 'append individual generation';
    const folder = el('movie-source-folder');
    const folderFiles = [file(0), files.at(-1), new File(['skip'], 'notes.txt'), new File([], 'empty.cif')];
    for (const entry of folderFiles) {
      const path = 'Extras/' + (entry === files.at(-1) ? 'nested/' : '') + entry.name;
      Object.defineProperty(entry, 'webkitRelativePath', {value: path});
    }
    Object.defineProperty(folder, 'files', {value: folderFiles, configurable: true});
    folder.dispatchEvent(new Event('change'));
    delete folder.files;
    const tree = el('movie-source-files');
    if (tree.childElementCount !== 2 || tree.querySelectorAll('input').length !== 1 ||
        !tree.querySelector('button') || !el('movie-source-add').disabled) return 'filter MP4 folder';
    tree.querySelector('button').click();
    if (!tree.textContent.includes(files.at(-1).name) || el('movie-source-up').disabled) return 'browse MP4 subfolder';
    el('movie-source-up').click();
    const search = el('movie-source-file-search');
    search.value = files.at(-1).name;
    search.dispatchEvent(new Event('input'));
    el('movie-source-select-matching').click();
    el('movie-source-add').click();
    if (!el('movie-source-add').disabled || order.length !== count ||
        !order.options[count - 1].text.endsWith('Extras/nested/' + files.at(-1).name)) return 'add matching MP4 source';
    el('movie-source-select-matching').click();
    el('movie-source-add').click();
    el('movie-source-close-folder').click();
    if (!el('movie-source-browser').hidden || tree.childElementCount || order.length !== count ||
        !el('movie-file-count').textContent.includes(count + ' frames')) return 'retain MP4 file order after closing folder';
  }
  start.click();
  if (!explorer.inert || !picker.disabled) return 'lock MP4 sources during export';
  el('movie-cancel').click();
  if (window.gameMovie.recording || download.href !== previous || picker.disabled) return 'generation cancellation';
  const reads = [];
  const read = File.prototype.text;
  const createURL = URL.createObjectURL;
  const clips = [];
  try {
    File.prototype.text = function() { reads.push(this.name); return read.call(this); };
    URL.createObjectURL = function(blob) {
      if (blob.type === 'video/mp4') clips.push(blob);
      return createURL.call(this, blob);
    };
    start.click();
    while (window.gameMovie.recording) await pause();
  } finally {
    File.prototype.text = read;
    URL.createObjectURL = createURL;
  }
  if (clips.length !== 1 || download.hidden || !download.download.endsWith('.mp4') ||
      download.href === previous || video.src !== download.href)
    return 'missing MP4 · ' + el('movie-status').textContent;
  if (reads.length !== count || files.some((f, i) => reads[i] !== f.name)) return 'numeric file order';
  if (el('specimen-title').textContent !== before || picker.disabled) return 'preserve viewer after export';
  // Inspect the actual MP4 sample size box and decode both ends in the browser.
  const bytes = await clips[0].arrayBuffer();
  const header = new TextDecoder('latin1').decode(bytes.slice(0, 1024 + count * 8));
  const stsz = header.indexOf('stsz');
  const view = new DataView(bytes);
  if (stsz < 4 || view.getUint32(stsz + 12) !== count) return 'incorrect MP4 sample count';
  for (let i = 0; (video.currentSrc !== download.href || video.readyState < 1) && i < 100; i++) await pause();
  if (video.currentSrc !== download.href) return 'preview used the previous MP4';
  if (!Number.isFinite(video.duration) || Math.abs(video.duration - count / 24) > 0.001) return 'MP4 duration';
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = 32;
  const context = canvas.getContext('2d', {willReadFrequently: true});
  function sample(source) {
    // A paused video can have HAVE_ENOUGH_DATA before Chrome can paint it.
    // H.264 here is opaque. Clear the previous read so a no-op drawImage
    // cannot pass. Check the color of the first frame that actually painted.
    context.clearRect(0, 0, 32, 32);
    context.drawImage(source, 344, 344, 32, 32, 0, 0, 32, 32);
    const pixels = context.getImageData(0, 0, 32, 32).data;
    return pixels[3] === 255 ? pixels : null;
  }
  const correctColor = (pixels, last) => pixels.some((red, i) =>
    i % 4 === 0 && (last ? red - pixels[i + 1] : pixels[i + 1] - red) > 45);
  for (const last of count === 1 ? [true] : [false, true]) {
    video.currentTime = (last ? count - 0.5 : 0.5) / 24;
    let pixels;
    for (let i = 0; i < 100; i++) {
      if (!video.seeking && video.readyState >= 2 && (pixels = sample(video))) break;
      await pause();
    }
    if (!pixels) return 'video decode';
    if (!correctColor(pixels, last))
      return 'missing or incorrect model in ' + (last ? 'last' : 'first') + ' frame';
  }

  // Verify the encoded samples directly, independent of the <video> preview.
  // The app writes a single AVC chunk with one sample per clock tick.
  const cfg = header.indexOf('avcC'), chunk = header.indexOf('stco'), keys = header.indexOf('stss');
  if (cfg < 4 || chunk < 4 || keys < 4 || view.getUint32(chunk + 8) !== 1 ||
      view.getUint32(stsz + 8) !== 0 || view.getUint32(keys + 8) > count) return 'unexpected MP4 sample table';
  const description = bytes.slice(cfg + 4, cfg - 4 + view.getUint32(cfg - 4));
  const codec = 'avc1.' + Array.from(new Uint8Array(description, 1, 3),
    value => value.toString(16).padStart(2, '0')).join('');
  const randomAccess = new Set(Array.from({length: view.getUint32(keys + 8)},
    (_, i) => view.getUint32(keys + 12 + 4 * i) - 1));
  let offset = view.getUint32(chunk + 12), decoded = 0, issue;
  const decoder = new VideoDecoder({
    error(error) { issue ??= error.message; },
    output(frame) {
      try {
        const pixels = sample(frame);
        if (!pixels || !correctColor(pixels, decoded === count - 1) ||
            frame.timestamp !== Math.round(decoded * 1e6 / 24)) issue ??= 'incorrect sample ' + (decoded + 1);
        decoded++;
      } finally {
        frame.close();
      }
    },
  });
  try {
    decoder.configure({codec, description});
    for (let i = 0; i < count; i++) {
      const size = view.getUint32(stsz + 16 + 4 * i);
      if (!size || offset + size > bytes.byteLength) return 'incomplete video sample ' + (i + 1);
      decoder.decode(new EncodedVideoChunk({
        type: randomAccess.has(i) ? 'key' : 'delta', timestamp: Math.round(i * 1e6 / 24),
        data: new Uint8Array(bytes, offset, size),
      }));
      offset += size;
      if (decoder.decodeQueueSize >= 16) {
        await new Promise(resolve => decoder.addEventListener('dequeue', resolve, {once: true}));
      }
      if (issue) return issue;
    }
    await decoder.flush();
    if (issue) return issue;
    if (decoded !== count || offset !== bytes.byteLength) return 'incomplete MP4 stream';
  } finally {
    if (decoder.state !== 'closed') decoder.close();
  }
  return 'ok';
}

async function checkMovie(selectWindow) {
  const el = id => document.getElementById(id);
  const pause = () => new Promise(done => setTimeout(done, 100));
  selectWindow(el('tab-dynamics'));
  for (let i = 0; i < 300; i++) {
    if (!el('movie-start').disabled && el('specimen-detail').textContent.includes('Default')) break;
    await pause();
  }
  if (el('movie-start').disabled) return 'Recording unavailable';
  if (!el('specimen-detail').textContent.includes('Default')) return 'Unexpected default view';
  // Drive two paints 100 ms apart. A slow browser must combine all four
  // rotation steps, then stop scheduling them when the user pauses.
  const spin = el('spin'), speed = el('speed');
  const initialSpeed = speed.value, moving = el('auto-spin').checked;
  if (moving) spin.click();
  const requestFrame = window.requestAnimationFrame, cancelFrame = window.cancelAnimationFrame;
  const drawAxes = window.previewArt.drawAxes, callbacks = new Map();
  let serial = 0, pose;
  window.requestAnimationFrame = fn => { callbacks.set(++serial, fn); return serial; };
  window.cancelAnimationFrame = id => callbacks.delete(id);
  window.previewArt.drawAxes = (canvas, view) => { pose = view; drawAxes(canvas, view); };
  function paint(now) {
    for (const [id, fn] of [...callbacks]) if (callbacks.delete(id)) fn(now);
    return pose;
  }
  try {
    for (const option of speed.options) {
      speed.value = option.value;
      speed.dispatchEvent(new Event('change'));
      spin.click();
      const t = performance.now();
      const a = paint(t + 30), b = paint(t + 130);
      if (!a || !b) return 'missing rotation';
      const delta = 2 * Math.acos(Math.abs(a.reduce((s, v, i) => s + v * b[i], 0))) * 180 / Math.PI;
      const expected = 4 * Number(option.value) * Math.hypot(0.17, 1, 0.09);
      if (!Number.isFinite(delta) || Math.abs(delta - expected) > 0.001) return 'rotation speed ' + option.text;
      spin.click();
      if (paint(t + 330) !== b || el('dynamic-spin').checked || el('auto-spin').checked) return 'pause rotation';
    }
  } finally {
    if (el('auto-spin').checked) spin.click();
    window.requestAnimationFrame = requestFrame;
    window.cancelAnimationFrame = cancelFrame;
    window.previewArt.drawAxes = drawAxes;
    speed.value = initialSpeed;
    if (moving) spin.click();
  }
  const reticle = el('reticle');
  const reticleToggle = el('reticle-toggle');
  const fullscreen = el('scene-fullscreen');
  selectWindow(el('tab-home'));
  await pause();
  reticleToggle.click();
  el('zoom-in').click();
  if (matchMedia('(pointer: fine)').matches &&
      (el('scene-page').ariaPressed !== 'true' || document.fullscreenElement)) return 'zoom expands within Home';
  el('reset').click();
  if (el('scene-page').ariaPressed !== 'false') return 'reset restores the docked viewer';
  if (!reticleToggle.checked || reticle.hidden) return 'normal Reset view restores the reticle';
  if (matchMedia('(pointer: fine)').matches) {
    // Switch a paused canvas back to Home and zoom before a resize or draw
    // can refresh its limits. Only the tab change has had time to take effect.
    selectWindow(el('tab-dynamics'));
    await Promise.resolve();
    selectWindow(el('tab-home'));
    await Promise.resolve();
    el('zoom-in').click();
    if (el('scene-page').ariaPressed !== 'true' || document.fullscreenElement || el('auto-spin').checked)
      return 'first Home zoom after switching a paused viewer';
    el('reset').click();
  }
  reticleToggle.click();
  fullscreen.click();
  for (let i = 0; fullscreen.title !== 'Exit full screen' && i < 30; i++) await pause();
  if (fullscreen.title !== 'Exit full screen' || !reticle.hidden) return 'expanded viewer hides reticle';
  el('zoom-in').click();
  el('reset').click();
  if (!reticleToggle.checked || !reticle.hidden) return 'expanded viewer resets reticle without showing it';
  fullscreen.click();
  for (let i = 0; fullscreen.title !== 'Full screen' && i < 30; i++) await pause();
  if (reticle.hidden || fullscreen.title !== 'Full screen') return 'reset reticle returns after fullscreen';
  selectWindow(el('tab-dynamics'));
  const change = (id, value) => {
    el(id).value = value;
    el(id).dispatchEvent(new Event('change', {bubbles: true}));
  };
  if (!el('ribbon-options').hidden) {
    if (el('ribbon-colors').value !== 'secondary') return 'original ribbon colors';
    change('display-layers', 'atoms');
    if (!el('atomic-legend').hidden) return 'atoms only';
    change('display-layers', 'ribbons');
    change('ribbon-colors', 'atomic');
    if (el('atomic-legend').hidden || el('atomic-legend').dataset.palette !== 'atomic') return 'alternate colors';
    change('ribbon-colors', 'secondary');
    change('display-layers', 'both');
  }
  el('movie-duration').value = '3';
  el('movie-start').click();
  while (window.gameMovie.recording) await pause();
  if (el('movie-download').hidden) return 'Missing MP4 download';
  const preview = el('movie-preview');
  for (let i = 0; !preview.videoWidth && i < 80; i++) await pause();
  if (preview.videoWidth !== 720 || preview.videoHeight !== 720) return 'MP4 dimensions';
  if (preview.duration !== 3) return 'MP4 duration';
  if (el('quick-movie').dataset.state !== 'ready') return 'MP4 shortcut did not update';
  selectWindow(el('tab-home'));
  el('quick-movie').click();
  if (el('quick-movie').dataset.state !== '' || el('movie-download').hidden) return 'MP4 export reset';
  el('quick-movie').click();
  if (!window.gameMovie.recording || !el('home-controls').contains(el('movie-cancel')) ||
      !el('quick-png').disabled) return 'repeat recording on Home';
  el('movie-cancel').click();
  if (window.gameMovie.recording || el('movie-download').hidden) return 'MP4 cancellation';
  el('home-back').click();
  el('quick-png').click();
  for (let i = 0; el('quick-png').disabled && i < 50; i++) await pause();
  if (!el('snapshot-status').textContent.startsWith('PNG ready')) return 'PNG export';

  // Use a synthetic, one-point trajectory. Local files never leave this page.
  const trajectory = numbers => numbers.map(i => [
    'MODEL        ' + i,
    'HETATM    1  C   LIG A   1       ' + i + '.000   0.000   0.000  1.00  0.00           C  ',
    'ENDMDL',
  ].join('\n')).join('\n') + '\nEND';
  const frames = trajectory([1, 2, 3]);
  const files = new DataTransfer();
  for (const name of ['first.pdb', 'second.pdb', 'skip.txt']) files.items.add(new File([frames], name));
  selectWindow(el('tab-structures'));
  el('structure-file').files = files.files;
  el('structure-file').dispatchEvent(new Event('change'));
  const loaded = async name => {
    for (let i = 0; i < 40 && el('specimen-title').textContent !== name; i++) await pause();
    return el('specimen-title').textContent === name;
  };
  if (!await loaded('first.pdb') || el('local-file').length !== 2 || !el('file-status').textContent) return 'local files';
  el('local-prev').click();
  if (!await loaded('second.pdb')) return 'previous file';
  el('local-remove').click();
  if (!await loaded('first.pdb') || el('local-file').length !== 1) return 'remove file';
  selectWindow(el('tab-dynamics'));
  if (el('frame-select').length !== 3 || el('frame-browser').hidden) return 'frame picker';
  el('frame-prev').click();
  if (el('frame-index').value !== '2') return 'frame wrap';
  el('frame-next').click();
  selectWindow(el('tab-viewer'));
  if (el('viewer-models').hidden || el('viewer-model').length !== 3) return 'viewer model list';
  change('viewer-model', '2');
  selectWindow(el('tab-dynamics'));
  if (el('frame-select').value !== '2') return 'shared frame selection';
  change('frame-select', '1');
  if (el('frame-index').value !== '1' || el('viewer-model').value !== '1') return 'frame selection';
  change('frame-rate', '10');
  el('frame-play').click();
  if (el('frame-index').value !== '2') return 'play from selected frame';
  el('frame-loop').click();
  await pause();
  await pause();
  if (el('frame-play').textContent !== 'Play frames' || el('frame-index').value !== '2') return 'stop at end when repeat changes';
  change('frame-rate', '22');
  el('frame-play').click();
  if (el('frame-index').value !== '0') return 'explicit replay from final frame';
  for (let i = 0; i < 15 && el('frame-index').value !== '2'; i++) await pause();
  if (el('frame-play').textContent !== 'Play frames' || el('frame-index').value !== '2') return 'one pass';
  change('movie-mode', 'frames');
  change('movie-duration', 'custom');
  if (el('movie-custom').hidden) return 'custom duration';
  change('movie-seconds', '1');
  change('movie-cycles', '2');
  el('movie-loop').click();
  el('movie-start').click();
  while (window.gameMovie.recording) await pause();
  for (let i = 0; preview.duration !== 1 && i < 80; i++) await pause();
  if (el('movie-download').hidden || !preview.loop || preview.duration !== 1 || el('frame-index').value !== '2')
    return 'repeated frame clip or frame restoration';

  // Both inclusive endpoints are inside the file, so a full-file wrap or a
  // zero-based offset cannot pass as a successful forward playback.
  await window.gameViewer.load(trajectory([1, 2, 3, 4, 5]), 'pdb', 'Five saved frames');
  const start = el('frame-start'), end = el('frame-end');
  const frame = () => Number(el('frame-index').value) + 1;
  const range = (a, b) => start.valueAsNumber === a && end.valueAsNumber === b;
  if (start.disabled || end.disabled || !range(1, 5)) return 'initial full playback range';
  change('frame-start', '2');
  change('frame-end', '4');
  if (!range(2, 4) || frame() !== 2) return 'move into selected range';
  el('frame-prev').click();
  if (frame() !== 4) return 'step backwards wraps to the selected end';
  el('frame-next').click();
  if (frame() !== 2) return 'step forwards wraps to the selected start';
  el('frame-prev').click();
  if (el('frame-loop').checked) el('frame-loop').click();
  el('frame-play').click();
  if (frame() !== 2) return 'replay from the selected end';
  for (let i = 0; i < 20 && el('frame-play').textContent !== 'Play frames'; i++) await pause();
  if (frame() !== 4 || el('frame-play').textContent !== 'Play frames') return 'stop at the selected end';

  change('movie-mode', 'frames');
  for (const value of ['2', '1', '', '6']) {
    change('frame-end', value);
    if (!el('frame-play').disabled || !el('movie-start').disabled ||
        el('frame-range-status').dataset.error !== 'true') return 'reject invalid playback range';
  }
  change('frame-end', '4');
  if (el('frame-play').disabled || el('movie-start').disabled ||
      el('frame-range-status').dataset.error === 'true') return 'recover after fixing playback range';
  // Start outside the interval so simply leaving the last recorded frame
  // on screen cannot pass the check for restoring the original view.
  change('frame-select', '4');
  if (frame() !== 5 || !range(2, 4)) return 'inspect outside the playback range';
  const sampled = [];
  const observer = new MutationObserver(() => {
    if (window.gameMovie.recording && sampled.at(-1) !== frame()) sampled.push(frame());
  });
  observer.observe(el('frame-status'), {childList: true});
  const previousClip = preview.src;
  el('movie-start').click();
  while (window.gameMovie.recording) await pause();
  observer.disconnect();
  if (sampled.join() !== '2,3,4,2,3,4' || preview.src === previousClip || frame() !== 5)
    return 'MP4 follows only the selected frames and restores the view';
  el('frame-range-reset').click();
  if (!range(1, 5)) return 'reset to the entire file';
  change('frame-start', '2');
  change('frame-end', '4');
  await window.gameViewer.load(frames, 'pdb', 'Three saved frames');
  if (!range(1, 3) || frame() !== 1 || el('frame-play').disabled) return 'new file resets playback range';
  const pairFile = (id, numbers) => {
    const transfer = new DataTransfer();
    transfer.items.add(new File([trajectory(numbers)], id + '.pdb'));
    el(id).files = transfer.files;
    el(id).dispatchEvent(new Event('change'));
  };
  el('frame-pair').open = true;
  pairFile('pair-start', [1]);
  if (!el('pair-show').disabled) return 'pair requires both saved files';
  pairFile('pair-end', [2, 3]);
  el('pair-show').click();
  for (let i = 0; i < 30 && el('pair-show').disabled; i++) await pause();
  if (el('pair-status').dataset.error !== 'true' || !range(1, 3) || el('specimen-title').textContent !== 'Three saved frames')
    return 'invalid pair must retain the previous file';
  pairFile('pair-end', [2]);
  el('pair-show').click();
  if (!await loaded('pair-start.pdb → pair-end.pdb') || !range(1, 2) || frame() !== 1 ||
      el('frame-pair').open || el('frame-select').length !== 2) return 'load two independent saved files';
  el('frame-play').click();
  if (frame() !== 2 || el('frame-play').textContent !== 'Play frames') return 'one pass from start to end';
  return 'ok';
}

// Executed inside the test page. Only return test labels, never form values or archive data.
async function checkStructureBrowser(selectWindow) {
  const el = id => document.getElementById(id);
  const waitFor = async name => {
    for (let i = 0; i < 80 && el('specimen-title').textContent !== name; i++)
      await new Promise(resolve => setTimeout(resolve, 50));
    return el('specimen-title').textContent === name;
  };
  selectWindow(el('tab-longevity'));
  if (el('longevity-structures') || el('longevity-files') || el('longevity-structure-list'))
    return 'Longevity still has a second file browser';
  const run = window.gameRecords.selectedId();
  for (let i = 0; i < 80 && !el('longevity-list').firstElementChild; i++)
    await new Promise(resolve => setTimeout(resolve, 25));
  const references = el('longevity-list').querySelector('input');
  if (!references) return 'load Longevity reading list';
  references.click();
  if (!references.checked) return 'select a Longevity citation';
  selectWindow(el('tab-structures'));
  if (el('local-file').length) el('forget-folder').click();
  const files = new DataTransfer();
  const point = 'HETATM    1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00           C  \nEND';
  for (const name of ['view-01.pdb', 'view-02.pdb', 'skip.txt']) files.items.add(new File([point], name));
  el('structure-file').files = files.files;
  el('structure-file').dispatchEvent(new Event('change'));
  const choices = el('structure-results');
  if (!await waitFor('view-01.pdb') || !el('file-status').textContent ||
      choices.childElementCount !== 2 || el('local-file').length !== 2) return 'Structures import';
  const query = el('structure-search');
  query.value = 'view-02';
  query.dispatchEvent(new Event('input'));
  if (choices.childElementCount !== 1) return 'Structures file filter';
  choices.querySelector('button').click();
  if (!await waitFor('view-02.pdb') || el('local-file').selectedIndex !== 1) return 'Structures preview';
  query.value = '';
  query.dispatchEvent(new Event('input'));
  if (choices.childElementCount !== 2 || el('local-file').selectedIndex !== 1) return 'retain preview after filtering';
  selectWindow(el('tab-longevity'));
  if (!references.isConnected || !references.checked || window.gameRecords.selectedId() !== run ||
      el('specimen-title').textContent !== 'view-02.pdb') return 'independent file preview and citation selection';
  return 'ok';
}

function checkArtwork() {
  const painted = canvas => {
    if (!canvas) return false;
    const pixels = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height).data;
    for (let i = 0; i < pixels.length; i += 4) {
      if (pixels[i] < 180 && pixels[i + 1] > 200 && pixels[i + 2] > 200 && pixels[i + 3] > 100) return true;
    }
    return false;
  };
  if (!painted(document.querySelector('.brand-mark canvas[data-icon="atom"]'))) return 'PROJECT H.U.M.A.N atom';
  if (!document.fonts.check('14px "IBM Plex Mono"')) return 'workspace font';
  const tabs = [...document.querySelectorAll('#tabs [role="tab"]')];
  const options = [...document.querySelectorAll('#option-list .option-row')];
  if (tabs.length !== 11 || options.length < 17 ||
      ![...tabs, ...options].every(row => painted(row.querySelector('canvas'))) ||
      !painted(document.getElementById('panel-icon'))) return 'cyan workspace and option icons';
  return 'ok';
}

async function checkOriginalLauncher(checkArtwork) {
  await document.fonts.ready;
  const art = checkArtwork();
  if (art !== 'ok') return art;
  const el = id => document.getElementById(id);
  const open = id => document.querySelector(`#option-list .open-tab[data-open="${id}"]`).click();
  const raise = id => document.querySelector(`.window-pick[aria-controls="${id}"]`).click();
  open('disease');
  el('workflow-open').click();
  const frame = el('workflow-frame');
  for (let i = 0; i < 100 && !frame.contentDocument?.querySelector('form'); i++)
    await new Promise(done => setTimeout(done, 25));
  const field = frame.contentDocument?.querySelector('[name="disease"]');
  if (!field || !frame.checkVisibility()) return 'existing form unavailable';
  field.value = 'Saved draft';
  raise('home');
  open('viewer');
  if (el('tab-viewer').ariaSelected !== 'true') return 'right-hand tab shortcut';
  for (let i=0; i<100 && el('zoom-in').disabled; i++)
    await new Promise(done=>setTimeout(done,25));
  for (const key of ['X','Y','Z']) {
    const axis=document.querySelector('.axis [data-view-axis='+key+']');
    if (!axis || axis.disabled || !axis.checkVisibility()) return 'missing compass button '+key;
    for (const side of ['+','−']) {
      axis.click();
      if (axis.dataset.facing!==side || axis.getAttribute('aria-current')!=='true')
        return 'compass without optional viewer controls '+side+key;
    }
  }
  raise('disease');
  if (!frame.checkVisibility() || frame.contentDocument !== field.ownerDocument || field.value !== 'Saved draft')
    return 'existing draft lost';
  raise('home');
  open('machines');
  el('machine-search').value = 'West';
  el('machine-search-button').click();
  for (let i = 0; i < 100 && el('refresh-machines').disabled; i++)
    await new Promise(done => setTimeout(done, 25));
  if (el('host-list').textContent !== 'gpu-west') return 'original launcher machine search';
  return 'ok';
}

async function checkDesktopWindows(checkArtwork) {
  await document.fonts.ready;
  const art = checkArtwork();
  if (art !== 'ok') return art;
  const el = id => document.getElementById(id);
  const panel = el('workspace-panel');
  const workspaceTab = id => el('tab-' + id);
  const marked = tab => {
    const style = getComputedStyle(tab, '::before');
    return style.content !== 'none' && parseFloat(style.right) < 10 && style.backgroundColor === 'rgb(255, 203, 98)';
  };
  const title = id => el('window-stack').querySelector(`.window-pick[aria-controls="${id}"]`);
  const openCount = () => el('tabs').querySelectorAll('[aria-expanded="true"]').length;
  const active = id => el('tabs').querySelector('[aria-selected="true"]') === el('tab-' + id) &&
    !panel.inert && panel.checkVisibility() && panel.contains(el(id)) && !el(id).hidden &&
    panel.querySelectorAll('[role="tabpanel"]:not([hidden])').length === 1 &&
    workspaceTab(id).ariaExpanded === 'true' && marked(workspaceTab(id));
  const closed = () => panel.inert && !panel.checkVisibility() && el('workspace').dataset.panel === 'closed' &&
    !document.querySelector('#tabs [aria-selected="true"], #tabs [aria-expanded="true"], [role="tabpanel"]:not([hidden])');
  const reachable = button => {
    if (!button) return false;
    const box = button.getBoundingClientRect();
    return button.contains(document.elementFromPoint(box.left + box.width / 2, box.top + Math.min(12, box.height / 2)));
  };
  const key = (button, key) => button.dispatchEvent(new KeyboardEvent('keydown', {key, bubbles: true, cancelable: true}));
  const behind = id => workspaceTab(id).ariaExpanded === 'true' && workspaceTab(id).ariaSelected === 'false' && marked(workspaceTab(id)) &&
    reachable(title(id)) && title(id).parentElement.contains(el(id)) && !el(id).hidden;
  const rail = document.querySelector('.rail').getBoundingClientRect();
  if (rail.left > 50 || rail.width < 200 || rail.right >= panel.getBoundingClientRect().left ||
      document.querySelectorAll('[role="tablist"]').length !== 1) return 'single original full-size Workspace list on the left';
  if (document.querySelector('#window-dock, .window-tab, #window-prev, #window-next, #window-count, [aria-roledescription="carousel"]'))
    return 'unexpected duplicate tabs or carousel controls';
  if (!active('home')) return 'fresh Home window';
  const homeButton = workspaceTab('home');
  homeButton.click();
  if (!closed() || marked(homeButton) || !reachable(homeButton) || homeButton.ariaExpanded !== 'false') return 'close Home from Workspace tab';
  homeButton.click();
  if (!active('home') || homeButton.ariaExpanded !== 'true') return 'reopen Home from same Workspace tab';
  el('tab-viewer').click();
  el('tab-structures').click();
  const toggle = workspaceTab('viewer');
  if (!active('structures') || !reachable(toggle) || !behind('home') || !behind('viewer') || openCount() !== 3)
    return 'latest window in front with two open windows behind it';
  const {x, y, width, height} = toggle.getBoundingClientRect();
  const underPointer = () => document.elementFromPoint(x + width / 2, y + height / 2).closest('button');
  const address = location.href;
  underPointer().click();
  if (!active('structures') || !behind('home') || !el('viewer').hidden || toggle.ariaExpanded !== 'false' ||
      openCount() !== 2 || address !== location.href || underPointer() !== toggle)
    return 'Workspace tab closes only its background window without navigating';
  underPointer().click();
  if (!active('viewer') || !behind('structures') || !behind('home') || underPointer() !== toggle)
    return 'open viewer at a fixed Workspace tab position';
  toggle.dispatchEvent(new WheelEvent('wheel', {deltaY: 120, bubbles: true, cancelable: true}));
  if (!active('viewer')) return 'scrolling the tab list must not switch windows';
  underPointer().click();
  if (!active('structures') || !behind('home') || !el('viewer').hidden || underPointer() !== toggle || toggle.ariaExpanded !== 'false' ||
      !reachable(workspaceTab('structures')) || !reachable(homeButton))
    return 'second click closes only the front window and reveals the previous one';
  underPointer().click();
  if (!active('viewer') || !reachable(el('panel-resize'))) return 'same Workspace tab reopens the intended window';
  const original = panel.getBoundingClientRect();
  key(el('panel-resize'), 'ArrowLeft');
  key(el('panel-resize'), 'ArrowUp');
  const size = panel.getBoundingClientRect();
  if (size.width <= original.width || size.height >= original.height) return 'resize from bottom left';
  const sameSize = () => Math.abs(panel.offsetWidth - size.width) < 1 && Math.abs(panel.offsetHeight - size.height) < 1;
  el('scene-page').click();
  el('maximize-panel').click();
  document.dispatchEvent(new PointerEvent('pointermove', {clientX: 1, clientY: 1}));
  if (el('stage').checkVisibility({visibilityProperty: true}) || el('molecule').checkVisibility({visibilityProperty: true}) ||
      !reachable(el('maximize-panel')) || !reachable(el('ai-toggle'))) return 'wide viewer overlaps a maximized window';
  if (el('maximize-panel').ariaPressed !== 'true' || panel.offsetWidth < innerWidth * 0.6 ||
      panel.offsetHeight <= size.height || !reachable(el('tab-home')) || !reachable(toggle) || !marked(homeButton))
    return 'maximize keeps the Workspace tabs accessible';
  const clearRail = () => document.querySelector('.rail').getBoundingClientRect().right <= panel.getBoundingClientRect().left &&
    reachable(homeButton) && reachable(toggle);
  if (!clearRail()) return 'the panel covered the rail on the first maximized frame';
  const railToggle = el('rail-toggle');
  const compact = () => el('workspace').dataset.rail === 'compact' && railToggle.ariaExpanded === 'false';
  if (!compact()) return 'maximize should compact the Workspace list';
  railToggle.click();
  if (railToggle.ariaExpanded !== 'true') return 'cannot open the rail while maximized';
  if (!clearRail()) return 'expanding the rail blocked a tab while maximized';
  railToggle.click();
  if (!clearRail()) return 'collapsing the rail blocked a tab while maximized';
  key(el('maximize-panel'), 'Escape');
  if (railToggle.ariaExpanded !== 'true') return 'restore should reopen the original Workspace list';
  if (!sameSize() || !el('stage').checkVisibility({visibilityProperty: true}) ||
      el('scene-page').ariaPressed !== 'true') return 'Escape restores the window and wide viewer';
  el('scene-page').click();
  el('maximize-panel').click();
  toggle.click();
  if (!active('structures') || !behind('home') || !reachable(toggle) || openCount() !== 2)
    return 'close maximized window from Workspace tab while preserving others';
  toggle.click();
  if (!active('viewer') || el('maximize-panel').ariaPressed !== 'true') return 'reopen maximized window';
  if (!compact()) return 'returning to a maximized window did not compact the rail';
  el('maximize-panel').click();
  if (!sameSize() || el('maximize-panel').ariaPressed !== 'false') return 'restore custom size';
  railToggle.click();
  el('maximize-panel').click();
  el('maximize-panel').click();
  if (!compact()) return 'restore lost the compact Workspace preference';
  railToggle.click();
  el('minimize-panel').click();
  if (!active('structures') || !behind('home') || !reachable(toggle) || toggle.ariaExpanded !== 'false' || marked(toggle))
    return 'minimize only one window';
  title('home').click();
  if (!active('home') || !behind('structures') || openCount() !== 2) return 'raise window by its title';
  toggle.click();
  if (!active('viewer') || !sameSize()) return 'restore custom size from Workspace tab';
  el('close-panel').click();
  if (!reachable(toggle) || marked(toggle) || !active('home') || !behind('structures') || !reachable(homeButton) || !reachable(workspaceTab('structures')))
    return 'close removes only the selected window';
  key(el('tab-home'), 'Escape');
  if (!closed() || !reachable(workspaceTab('structures'))) return 'Escape keeps the Workspace list usable';
  workspaceTab('structures').click();
  if (!active('structures')) return 'restore from Workspace';
  const tabs = el('tabs').querySelectorAll('[role="tab"]');
  for (const tab of tabs) if (tab.ariaExpanded !== 'true') tab.click();
  if (el('tabs').childElementCount !== tabs.length || openCount() !== tabs.length)
    return 'all windows open at once with one Workspace tab each';
  const front = tabs[tabs.length - 1].getAttribute('aria-controls');
  for (const tab of tabs) {
    const id = tab.getAttribute('aria-controls');
    if (id !== front && !behind(id)) return 'unreachable background window ' + id;
  }
  for (const [index, tab] of tabs.entries()) {
    const id = tab.getAttribute('aria-controls');
    if (!reachable(tab) || !marked(tab)) return 'unreachable open Workspace tab ' + id;
    tab.click();
    if (!el(id).hidden || marked(tab) || tab.ariaExpanded !== 'false' || openCount() !== tabs.length - index - 1 ||
        (id !== front && !active(front))) return 'independent close from Workspace tab ' + id;
  }
  if (!closed()) return 'last Workspace tab clears the window area';
  for (const tab of tabs) {
    const id = tab.getAttribute('aria-controls');
    if (!reachable(tab)) return 'unreachable Workspace tab ' + id;
    tab.click();
    if (!active(id)) return 'open from Workspace tab ' + id;
    if (!reachable(el('panel-fullscreen'))) return 'missing full screen button for ' + id;
    el('maximize-panel').click();
    if (!compact()) return 'Workspace did not compact for ' + id;
    el('maximize-panel').click();
    if (railToggle.ariaExpanded !== 'true') return 'Workspace did not restore for ' + id;
    tab.click();
    if (!closed() || !reachable(tab) || marked(tab)) return 'close from Workspace tab ' + id;
  }
  return 'ok';
}

async function checkPage(reload, width, selectWindow, benchmarks) {
  await document.fonts.ready;
  const find = selector => document.querySelector(selector);
  const tabs = [...document.querySelectorAll('#tabs [role="tab"]')];
  const id = tab => tab.getAttribute('aria-controls');
  const visible = el => el?.checkVisibility({visibilityProperty: true}) && el.offsetWidth > 0;
  const panel = find('#workspace-panel');
  const search = find('#option-search');
  const option = name => find(`#option-list [data-open="${name}"]`);
  function active(tab) {
    const name = id(tab);
    const content = document.getElementById(name);
    return tab.ariaSelected === 'true' && tab.tabIndex === 0 && !panel.inert &&
      visible(content) && content.role === 'tabpanel' && content.getAttribute('aria-labelledby') === tab.id &&
      (location.hash === '#' + name || (name === 'home' && !location.hash)) &&
      [document.documentElement, find('#panel-scroll'), find('.rail')].every(el => el.scrollWidth <= el.clientWidth + 1);
  }
  if (innerWidth !== width) return 'viewport mismatch';
  if (!visible(find('.brand-mark canvas')) || !visible(find('.brand p')) ||
      find('.wordmark').getBoundingClientRect().right > find('.session-tools').getBoundingClientRect().left)
    return 'PROJECT H.U.M.A.N logo and tagline';
  if (find('#tab-pdf').scrollWidth > find('#tab-pdf').clientWidth + 1) return 'clipped PDF tab';
  const title = find('.masthead h1');
  if (!visible(title) || title.textContent !== "Humanity's Last Disease") return 'workspace title';
  const bounds = title.getBoundingClientRect();
  if (Math.abs(bounds.left + bounds.right - width) > 1) return 'workspace title centering';
  for (const selector of ['.brand', '.session-tools']) {
    const other = find(selector).getBoundingClientRect();
    if (bounds.left < other.right && bounds.right > other.left &&
        bounds.top < other.bottom && bounds.bottom > other.top) return 'workspace title overlap';
  }
  const order = ['home', 'disease', 'longevity', 'viewer', 'dynamics', 'edits',
    'structures', 'results', 'pdf', 'power', 'machines'];
  if (tabs.length !== order.length || tabs.some((tab, index) => id(tab) !== order[index]))
    return 'unexpected Workspace tabs or order';
  if (['screening', 'refolding', 'human', 'model'].some(name => find('#' + name + '[role="tabpanel"]')))
    return 'retired Workspace panels';
  if (find('#viewer-title').textContent !== 'Atomic Viewer') return 'Atomic Viewer title';
  for (const [name, title] of [['longevity', 'Longevity / Anti-aging'], ['viewer', 'Atomic Viewer'],
                               ['dynamics', 'Forward Simulation / iid / MP4'],
                               ['edits', 'Manual Edits / Hotspots'], ['structures', 'Structures'], ['power', 'Power-Ups / Models']]) {
    const tab = find('#tab-' + name);
    if (tab.ariaLabel !== title || tab.dataset.title !== title || tab.innerText.trim() !== title ||
        tab.scrollWidth > tab.clientWidth + 1 || tab.scrollHeight > tab.clientHeight + 1)
      return 'missing or clipped Workspace label for ' + name;
  }
  const power = tabs.find(tab => id(tab) === 'power');
  const input = (field, value) => {
    field.value = value;
    field.dispatchEvent(new Event('input', {bubbles: true}));
  };
  const ai = find('#ai-panel');
  const toggleAI = find('#ai-toggle');
  const message = find('#ai-text');
  const send = find('#ai-send');
  const provider = find('#ai-provider');
  const choice = find('#ai-message-choice');
  const aiStatus = find('#ai-status');
  const prepared = 'Maple harbor\n\nSummarize as a title.';
  const choose = (control, value) => {
    control.value = value;
    control.dispatchEvent(new Event('change'));
  };
  const waitFor = async check => {
    for (let i = 0; !check() && i < 60; i++) await new Promise(done => setTimeout(done, 25));
    return check();
  };
  if (reload) {
    if (!active(power)) return 'Model was not restored';
    const saved = [...choice.options].find(option => option.textContent === 'Maple summary');
    if (!saved) return 'saved AI message survives reload';
    toggleAI.click();
    choose(choice, saved.value);
    if (message.value !== prepared || !await waitFor(() => !provider.disabled)) return 'load saved AI draft';
    choose(provider, 'claude');
    if (send.disabled) return 'enable Send for a saved message';
    send.click();
    if (!await waitFor(() => aiStatus.textContent === 'Reply received.')) return 'send a saved message';
    find('#ai-delete-message').click();
    if (!await waitFor(() => !choice.disabled)) return 'finish deleting saved message';
    if ([...choice.options].some(option => option.value === saved.value) || message.value !== prepared)
      return 'delete saved entry while keeping its draft';
    find('#ai-close').click();
    return 'ok';
  }
  const home = tabs[0];
  if (id(home) !== 'home' || !active(home) || !visible(search)) return 'Home landing page';
  if (!find('#home-menu #quick-actions') || find('.hud-footer #quick-actions, #quick-power') ||
      !visible(find('.hud-footer #ai-toggle'))) return 'Home and footer actions';
  toggleAI.click();
  if (!visible(ai) || document.activeElement !== message || find('#ai-query, #ai-mode, #ai-files')) return 'open AI composer';
  const size = ai.offsetHeight;
  find('#ai-resize').dispatchEvent(new KeyboardEvent('keydown', {key: 'ArrowDown', bubbles: true}));
  if (ai.offsetHeight >= size) return 'resize message search';
  find('#ai-fit').click();
  if (ai.offsetHeight < size) return 'maximize message search';
  find('#ai-fit').click();
  input(message, prepared);
  if (!await waitFor(() => !provider.disabled) || !send.disabled) return 'select a configured provider';
  provider.value = 'claude';
  provider.dispatchEvent(new Event('change'));
  input(message, '字'.repeat(4001));
  if (!send.disabled || !find('#ai-send-help').textContent.includes('12 KB')) return 'AI message length limit';
  input(message, prepared);
  if (send.disabled) return 'enable Send';
  send.click();
  if (!message.readOnly || !send.disabled) return 'AI send pending';
  find('#ai-form').dispatchEvent(new Event('submit', {cancelable: true}));
  if (!await waitFor(() => aiStatus.dataset.error === 'true') || message.value !== prepared || send.disabled)
    return 'preserve draft after AI error';
  send.click();
  const reply = find('#ai-reply');
  if (!await waitFor(() => visible(reply)) || reply.textContent !== 'Maple Harbor <tag>' || reply.querySelector('tag'))
    return 'display provider reply as text';
  if (!find('#ai-reply-heading').textContent.includes('test-claude')) return 'show AI reply model';
  find('#ai-save-message').click();
  input(find('#ai-message-name'), 'Maple summary');
  find('#ai-save-confirm').click();
  if (!await waitFor(() => choice.selectedOptions[0]?.textContent === 'Maple summary')) return 'save custom AI message';
  const preset = 'preset:find-missing-structures';
  if (!await waitFor(() => [...choice.options].some(option => option.value === preset))) return 'load discovery message';
  choose(choice, preset);
  if (!message.value.startsWith('Disease: [Disease name] ([Disease ID])') || !send.disabled ||
      !find('#ai-send-help').textContent.includes('bracketed')) return 'prepare discovery message with missing context';
  input(message, message.value.replace('[Disease name]', 'Example disease').replace('[Disease ID]', 'TEST:1')
    .replace('[Target accessions]', '(none)').replace('[Already found structure IDs and chains]', '(none)'));
  if (send.disabled) return 'enable Send for a prepared message';
  send.click();
  if (!await waitFor(() => aiStatus.textContent === 'Reply received.')) return 'send the discovery message';
  const ranking = 'preset:rank-structures';
  if (![...choice.options].some(option => option.value === ranking &&
      option.textContent === 'Research: All found structures by highest value targets for generation'))
    return 'load structure ranking message';
  choose(choice, ranking);
  if (!message.value.startsWith('Structures to rate:') || !message.value.includes('[All found structures]') ||
      !message.value.includes('Allosteric Binders') || !send.disabled)
    return 'prepare the ranking message from the structures page';
  const evidence = 'preset:rank-structure-evidence';
  if (![...choice.options].some(option => option.value === evidence &&
      option.textContent === 'Rank all found structures by evidence quality')) return 'load evidence ranking message';
  choose(choice, evidence);
  if (!message.value.includes('[All found structures and supporting evidence]') || !send.disabled)
    return 'evidence review waits for structure records';
  input(message, message.value.replace('[All found structures and supporting evidence]',
    'Example record: experimental structure; validation report attached.'));
  if (send.disabled) return 'enable Send for submitted evidence';
  send.click();
  if (!await waitFor(() => aiStatus.textContent === 'Reply received.')) return 'send the evidence review message';
  find('#ai-close').click();
  if (visible(ai) || !active(home) || document.activeElement !== toggleAI) return 'close message panel';
  const scene = find('.scene');
  const expandViewer = find('#scene-fullscreen');
  const viewerWidth = () => find('#molecule').getBoundingClientRect().width;
  const coversWindow = () => ['#stage', '#molecule'].every(selector => {
    const rect = find(selector).getBoundingClientRect();
    return Math.abs(rect.left) < 1 && Math.abs(rect.top) < 1 &&
      Math.abs(rect.width - innerWidth) <= 1 && Math.abs(rect.height - innerHeight) <= 1;
  });
  const homeWidth = viewerWidth();
  if (matchMedia('(pointer: fine)').matches) {
    if (Math.abs(homeWidth - find('#stage').getBoundingClientRect().width) > 1) return 'desktop canvas fills its stage';
    const widen = find('#scene-page');
    widen.click();
    if (!coversWindow() || document.fullscreenElement || !visible(panel) || !visible(find('.rail')) ||
        !visible(toggleAI) || widen.ariaPressed !== 'true') return 'page overlay keeps the desktop workspace';
    widen.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true, cancelable: true}));
    if (widen.ariaPressed !== 'false' || !active(home) || Math.abs(viewerWidth() - homeWidth) > 1)
      return 'Escape restores the docked viewer without closing Home';
  }
  selectWindow(find('#tab-viewer'));
  if (!await waitFor(() => viewerWidth() < homeWidth - 8)) return 'Home gives the normal viewer more room';
  const dockedCanvas = find('#molecule').getBoundingClientRect();
  if (find('#panel-title').textContent !== 'Atomic Viewer') return 'Atomic Viewer panel title';
  if (Math.abs(dockedCanvas.width - dockedCanvas.height) > 1) return 'docked Atomic Viewer keeps its square framing';
  if (!find('#zoom-in').disabled) {
    const widen = find('#scene-page');
    const ring = find('#reticle');
    const key = key => find('#stage').dispatchEvent(new KeyboardEvent('keydown', {key, bubbles: true, cancelable: true}));
    find('#reset').click();
    key('-');
    key('-');
    key('+');
    if (ring.hidden || widen.ariaPressed !== 'false') return 'zoom inside the reticle stays docked';
    for (let i = 0; i < 7 && !ring.hidden; i++) find('#zoom-in').click();
    if (!coversWindow() || !ring.hidden || !find('#reticle-toggle').checked || !visible(widen) ||
        widen.ariaPressed !== 'true' || document.fullscreenElement || !active(find('#tab-viewer')))
      return 'zoom beyond the reticle fills the page and preserves Atomic Viewer controls';
    key('Escape');
    if (ring.hidden || widen.ariaPressed !== 'false' || Math.abs(viewerWidth() - dockedCanvas.width) > 1)
      return 'Escape restores the Atomic Viewer reticle and frame';
    find('#reset').click();
  }
  selectWindow(home);
  if (!await waitFor(() => Math.abs(viewerWidth() - homeWidth) < 1)) return 'normal viewer size returns on Home';
  const normalSize = scene.getBoundingClientRect();
  expandViewer.click();
  if (!await waitFor(() => expandViewer.title === 'Exit full screen')) return 'expand viewer from Home';
  const expandedSize = scene.getBoundingClientRect();
  if (Math.abs(expandedSize.width - innerWidth) > 1 || Math.abs(expandedSize.height - innerHeight) > 1 ||
      expandedSize.width <= normalSize.width || expandedSize.height <= normalSize.height || !find('#reticle').hidden)
    return 'expanded viewer fills the viewport without the reticle';
  if (!coversWindow()) return 'fullscreen canvas reaches all four viewport edges';
  if (width < 600 && find('#workspace').hasAttribute('data-viewer-expanded')) {
    expandViewer.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true, cancelable: true}));
  } else expandViewer.click();
  if (!await waitFor(() => expandViewer.title === 'Full screen') || !active(home) ||
      find('#reticle').hidden || document.activeElement !== expandViewer) return 'restore Home after fullscreen';
  if (document.body.innerText.includes('Resource unavailable.')) return 'unexplained server error on Home';
  input(search, 'saved');
  for (const name of ['generation', 'screening', 'refolding', 'human', 'model']) {
    const shortcut = name === 'model' ? find('#home-review [data-tool="power"][data-jump="research-model-title"]') :
      find(`#home-review [data-tool="results"][data-jump="report-${name}"]`);
    if (!visible(shortcut)) return 'missing Home review shortcut ' + name;
    shortcut.focus();
    shortcut.click();
    const target = find(name === 'model' ? '#home-controls #power #checkpoint' :
      '#home-controls #results [data-records="generation"] #report-category');
    if (!active(home) || !target) return 'Home review ' + name;
    if (name === 'model') {
      await waitFor(() => !target.hidden);
      if (!find('#checkpoint-name').textContent.trim()) return 'configured checkpoint name';
    } else if (target.value !== name || !visible(find('#local-results'))) return 'inline report category ' + name;
    if (!visible(target)) return 'hidden Home review ' + name;
    find('#home-back').click();
    if (document.activeElement !== shortcut || search.value !== 'saved') return 'return to Home review ' + name;
  }
  input(search, '');
  const archiveLink = find('#option-list [data-tool="results"][data-jump="run-search"]');
  if (!archiveLink || find('[data-jump="disease-search"]')) return 'Home archive shortcut destination';
  archiveLink.click();
  if (!active(home) || !visible(find('#run-search')) || document.activeElement !== find('#run-search'))
    return 'Home archive shortcut opens saved run search';
  input(find('#run-search'), 'saved filter');
  find('#home-back').click();
  const browse = find('#option-page');
  const filterPage = value => {
    browse.value = value;
    browse.dispatchEvent(new Event('change'));
  };
  const sharedRuns = find('#home-start');
  const availability = find('#run-availability');
  sharedRuns.hidden = false;
  availability.hidden = true;
  const runSummary = find('#home-start-title');
  if (!visible(runSummary) || visible(find('#run-selected'))) return 'run controls start collapsed';
  runSummary.click();
  if (!sharedRuns.open || !visible(find('#run-selected')) || getComputedStyle(sharedRuns).position === 'sticky')
    return 'open run controls without covering the tab';
  const disease = tabs.find(tab => id(tab) === 'disease');
  filterPage('viewer');
  input(search, 'reticle');
  selectWindow(disease);
  if (!active(disease) || !sharedRuns.open) return 'tab keeps its controls when shared runs are open';
  if (!visible(find('#workflow-open')) || find('#disease-search, #disease-results, #disease-status, #disease [data-refresh], #disease [data-jump="structure-file"]') ||
      find('#disease').textContent.includes('Saved diseases & targets')) return 'Disease should only show workflow controls';
  selectWindow(home);
  if (browse.value !== 'viewer' || search.value !== 'reticle') return 'Home retains its directory filter';
  selectWindow(disease);
  if (find('#run-search').value !== 'saved filter') return 'saved runs keep their own filter';
  input(find('#run-search'), '');
  runSummary.click();

  // Model's session draft must be independent of provider defaults.
  selectWindow(power);
  const binderKind = find('#binder-kind');
  const checkpointDraft = find('#modified-checkpoint');
  const sitesDraft = find('#target-hotspots');
  const reviewModel = find('#review-model');
  const modelReturn = find('#model-return');
  const edits = find('#tab-edits');
  const editsReturn = find('#edits-return');
  const modelFields = [binderKind, checkpointDraft];
  const setupFields = [...modelFields, sitesDraft];
  const editable = field => !field.matches(':disabled') && !field.readOnly;
  if (tabs[9] !== power || !active(power) || !modelFields.every(visible) || find('#power').contains(sitesDraft) ||
      !setupFields.every(editable) || binderKind.value !== 'protein' || !visible(modelReturn))
    return 'Model tab 10 setup controls';
  if (setupFields.some(field => field.form === find('#model-form'))) return 'Model draft in provider settings form';
  const alternative = [...binderKind.options].find(option => option.value && option.value !== binderKind.value);
  if (!alternative) return 'missing alternative in Model kind selection';
  const pickModelOption = (control, value) => {
    input(control, value);
    control.dispatchEvent(new Event('change', {bubbles: true}));
  };
  pickModelOption(binderKind, alternative.value);
  input(checkpointDraft, 'Before opening');
  if (find('#binder-edits').textContent !== 'Manual Edits / Hotspots · 06') return 'Manual Edits / Hotspots link number';
  find('#binder-edits').click();
  if (tabs[5] !== edits || !active(edits) || !visible(sitesDraft) || document.activeElement !== sitesDraft ||
      find('#panel-title').textContent !== 'Manual Edits / Hotspots' ||
      find('#pick-enable').checked || !visible(find('#edits-longevity'))) return 'tab 06 edits from Model';
  input(sitesDraft, 'Before opening');
  find('#edits-model').click();
  if (!active(power) || !visible(binderKind)) return 'Manual Edits back to Model';
  modelReturn.click();
  if (!active(disease)) return 'return from Model before starting a workflow';

  const structures = find('#tab-structures');
  const openDirectories = () => {
    selectWindow(structures);
    const panel = find('#structure-directories');
    if (!panel.open) panel.querySelector('summary').click();
  };
  openDirectories();
  const output = find('#output-directory'), download = find('#download-directory');
  const followOutput = find('#follow-output'), archive = find('#generation-archive');
  const searchOutput = find('#search-output');
  const entry = kind => find(`#output-entries button[data-kind="${kind}"]`);
  const root = 'D:/disease_runs', batch = root + '/Batch 1';
  const pathsMatch = (out, downloads = out) =>
    output.value === out && download.value === downloads && archive.value === out + '/generations';
  if (tabs[6] !== structures || !active(structures) || !visible(output) || !archive.readOnly ||
      !followOutput.checked || !await waitFor(() => pathsMatch(root) && !searchOutput.disabled))
    return 'Structures directory defaults';
  if (!entry('dir')) searchOutput.click();
  if (!await waitFor(() => entry('dir'))) return 'output folder listing';
  entry('dir').click();
  if (!await waitFor(() => pathsMatch(batch) && entry('parent'))) return 'download and archive follow output folder';
  find('#directory-return').click();
  if (!active(disease)) return 'return from Structures to Disease';

  // The next generation's report draft is separate from the saved-run PDF exporter.
  const pdf = find('#tab-pdf');
  const generationPDF = find('#generation-pdf');
  const savedBenchmarks = find('#pdf-benchmarks');
  const comparisons = find('#comparison-benchmarks');
  const expandComparisons = () => {
    if (!comparisons.open) comparisons.querySelector('summary').click();
  };
  const benchmarkField = name => find(`#benchmark-list [name="benchmark_${name}"]`);
  const benchmarkMatches = row => Object.entries(row).every(([name, value]) => benchmarkField(name)?.value === value);
  const reportMatches = (fields, enabled, ...rows) =>
    fields.get('report_editor') === 'yes' && fields.get('generation_pdf') === (enabled ? 'yes' : null) &&
    fields.getAll('generation_pdf').length === Number(enabled) &&
    Object.keys(benchmarks.initial).every(name => {
      const values = fields.getAll('benchmark_' + name);
      return values.length === rows.length && rows.every((row, i) => values[i] === row[name]);
    });
  selectWindow(pdf);
  if (tabs[8] !== pdf || !active(pdf) || !visible(generationPDF) ||
      !await waitFor(() => !generationPDF.matches(':disabled') && benchmarkMatches(benchmarks.initial)) ||
      generationPDF.checked || !savedBenchmarks.checked) return 'generation PDF defaults in tab 09';
  generationPDF.click();
  savedBenchmarks.click();
  if (!generationPDF.checked || savedBenchmarks.checked) return 'saved PDF comparison settings are independent';
  expandComparisons();
  const removeBenchmark = () => find('#benchmark-list [data-remove-benchmark]').click();
  removeBenchmark();
  if (benchmarkField('name')) return 'remove the last generation benchmark';
  find('#undo-benchmark').click();
  if (!benchmarkMatches(benchmarks.initial)) return 'undo benchmark removal';
  removeBenchmark();
  find('#add-benchmark').click();
  if (!visible(benchmarkField('name')) || benchmarkField('name').value) return 'add a blank generation benchmark';
  for (const [name, value] of Object.entries(benchmarks.edited)) input(benchmarkField(name), value);
  const validate = find('#validate-benchmarks');
  const validation = find('#benchmark-status');
  input(benchmarkField('total'), '11');
  validate.click();
  if (!await waitFor(() => !validate.disabled && validation.textContent.includes('Target counts do not match')) ||
      benchmarkField('total').value !== '11') return 'keep invalid benchmark totals for correction';
  input(benchmarkField('total'), benchmarks.edited.total);
  validate.click();
  if (!await waitFor(() => !validate.disabled && validation.textContent.trim() && validation.dataset.error === 'false') ||
      !benchmarkMatches(benchmarks.edited)) return 'validate corrected generation benchmarks';
  find('#report-return').click();
  if (!active(disease)) return 'return from PDF settings before starting a workflow';

  const machines = find('#tab-machines');
  selectWindow(machines);
  const settings = find('#machine-settings').elements;
  const setMachine = (control, value) => {
    input(control, value);
    control.dispatchEvent(new Event('change', {bubbles: true}));
  };
  if (tabs[10] !== machines || !active(machines) || settings.where.value !== 'local' ||
      settings.remote_dir.value !== 'disease_runs' || settings.hosts.value) return 'Machines defaults';
  find('#theme-switch').click();
  if (getComputedStyle(settings.hosts).backgroundColor !== getComputedStyle(settings.remote_dir).backgroundColor)
    return 'remote machine field must follow the active theme';
  find('#theme-switch').click();
  setMachine(settings.where, 'remote');
  if (settings.hosts.validity.valid) return 'remote-only needs a machine name';
  setMachine(settings.where, 'local-and-remote');
  for (const [kind, count] of [['local', '3'], ['remote', '5']]) {
    const workers = settings[kind + '_workers'];
    const custom = settings[kind + '_workers_custom'];
    if (workers.value !== 'every' || visible(custom)) return 'default ' + kind + ' workers';
    setMachine(workers, 'custom');
    if (!visible(custom) || custom.disabled) return 'custom ' + kind + ' workers';
    input(custom, count);
  }
  input(settings.remote_dir, 'test runs');
  input(settings.hosts, 'node, node');
  if (!await waitFor(() => find('#host-list input[type="checkbox"]'))) return 'SSH list';
  find('#host-list input').click();
  const names = text => text.split(',').map(name => name.trim()).join(',');
  const selected = 'node,node,gpu-east';
  if (names(settings.hosts.value) !== selected) return 'SSH selection preserves typed repeats';
  input(find('#machine-search'), 'west');
  find('#machine-search-button').click();
  if (!await waitFor(() => find('#host-list').textContent.includes('gpu-west'))) return 'search beyond initial SSH list';
  find('#refresh-machines').click();
  if (!await waitFor(() => !find('#refresh-machines').disabled) || names(settings.hosts.value) !== selected)
    return 'machine search and refresh preserve selection';
  find('#machine-browse').click();
  if (!await waitFor(() => names(settings.hosts.value) === selected + ',picker-node')) return 'remote machine picker';

  find('#machine-return').click();
  if (!active(disease)) return 'return from Machines to Disease';
  const frame = find('#workflow-frame');
  const embedded = selector => frame.contentDocument?.querySelector(selector);
  const posted = () => new FormData(embedded('form'));
  const longevity = find('#tab-longevity');
  const longevityOpen = find('#longevity-open');
  const longevityStart = find('#longevity-start');
  function reviewHeader(label) {
    const title = find('#panel-title'), step = find('#workflow-current');
    const main = title.getBoundingClientRect(), subtitle = step.getBoundingClientRect();
    return visible(step) && step.closest('.panel-head') === title.closest('.panel-head') &&
      title.textContent === label && step.textContent === 'Confirm inference' &&
      main.right <= subtitle.left && main.top < subtitle.bottom && subtitle.top < main.bottom &&
      find('#workflow-stage').hidden && !visible(embedded('.step-title'));
  }
  const workflowIn = tab => active(tab) && ['frame', 'close', 'machines', 'directories', 'power', 'pdf', 'model', 'edits', 'finder'].every(name => {
    const control = find('#workflow-' + name);
    if (name === 'close' && embedded('[data-workflow-close]')) {
      return document.getElementById(id(tab)).contains(control) && !visible(control) &&
        visible(embedded('[data-workflow-close]'));
    }
    const expected = name === 'frame' || name === 'close';
    return document.getElementById(id(tab)).contains(control) && visible(control) === expected;
  });
  const submissions = [];
  const interceptSearch = event => {
    event.preventDefault();
    event.stopImmediatePropagation();
    const button = event.submitter;
    submissions.push({name: button?.name, value: button?.value, bypass: button?.formNoValidate,
      fields: new FormData(event.currentTarget, button)});
  };
  const openDisease = find('#workflow-open'), closeWorkflow = find('#workflow-close');
  if (!visible(openDisease) || visible(closeWorkflow) || find('#workflow-longevity') ||
      openDisease.getBoundingClientRect().bottom > find('#disease-workflow .input-help').getBoundingClientRect().top)
    return 'Disease should start with Open and no Longevity shortcut';
  openDisease.click();
  if (!await waitFor(() => embedded('[data-machine-settings="setup"]') && posted().get('where') === 'local-and-remote'))
    return 'disease workflow opens with Machines settings';
  const confirm = embedded('[name=confirm_inference]');
  const report = embedded('[data-report-settings]');
  const inlinePDF = embedded('#workflow-generation-pdf');
  const reportInView = () => {
    const panel = find('#panel-scroll').getBoundingClientRect();
    const top = frame.getBoundingClientRect().top + report.getBoundingClientRect().top;
    return top >= panel.top - 1 && top < panel.bottom;
  };
  const headerReady = () => {
    const nav = embedded('.step-nav');
    const [open, close, ...buttons] = nav.querySelectorAll('button');
    const next = embedded('.workflow-continue button:not([hidden])');
    const agingHint = embedded('[data-open-longevity]').closest('p');
    const rect = el => el.getBoundingClientRect();
    const row = [open, close, ...buttons, next];
    return frame.contentDocument.querySelector('link[href="/workflow.css"]')?.sheet &&
      !visible(closeWorkflow) && !visible(active(disease) ? openDisease : longevityOpen) &&
      row.every(visible) && open.title === (active(disease) ? 'Open disease workflow' : 'Open longevity workflow') &&
      close.title === 'Close workflow' && next.textContent === 'Continue' &&
      !visible(agingHint) && !visible(embedded('[data-open-longevity]')) &&
      row.every((button, i) => Math.abs(rect(button).top - rect(open).top) < 1 &&
        (!i || rect(row[i - 1]).right <= rect(button).left) && button.scrollWidth <= button.clientWidth + 1) &&
      rect(next).right <= frame.clientWidth && rect(next).width < frame.clientWidth / 2 &&
      !visible(find('#workflow-current')) && !visible(embedded('[data-binder-settings]')) &&
      ['[data-binder-settings] h2', '[data-binder-summary]', '[data-open-model]', '[data-open-edits]']
        .every(selector => embedded(selector) && !visible(embedded(selector))) &&
      [nav, ...buttons, confirm, report, inlinePDF].every(visible) &&
      !embedded('[data-open-pdf], [data-report-summary]') &&
      inlinePDF.type === 'checkbox' && inlinePDF.form === confirm.form &&
      inlinePDF.labels[0].textContent === 'Create and export a generation PDF' &&
      Math.abs(rect(confirm).top - rect(inlinePDF).top) < 2 && rect(confirm).right < rect(inlinePDF).left &&
      buttons.map(button => button.textContent.trim()).join('|') === 'Back|Forward|Restart Server|Return to start page' &&
      buttons[0].disabled && buttons.slice(1).every(button => button.formNoValidate && button.form === confirm.form) &&
      confirm === embedded('[name=confirm_inference]') && report === embedded('[data-report-settings]') &&
      rect(frame).top < rect(find('#workflow-imports')).top && find('#workflow-outline').hidden &&
      !visible(find('#workflow-jump')) && !visible(find('#workflow-top')) &&
      rect(nav).bottom <= rect(confirm).top && rect(nav).bottom <= rect(report).top &&
      (!visible(embedded('[name=disease]')) || (rect(report).bottom <= rect(embedded('[name=disease]')).top &&
        rect(frame).bottom <= rect(find('#disease-uploads')).top &&
        rect(find('#disease-start')).bottom <= rect(find('#disease-uploads')).bottom));
  };
  if (!await waitFor(headerReady) || confirm.checked || posted().has('confirm_inference'))
    return 'Disease navigation and settings should lead the form without changing defaults';
  confirm.click();
  if (posted().getAll('confirm_inference').join() !== 'yes') return 'confirmation is not bound to the live form';
  for (const selector of ['[data-open-power]', '[data-machine-settings]', '[data-structure-directories]']) {
    if (!embedded(selector) || visible(embedded(selector))) return 'Disease should hide ' + selector;
  }
  const setup = posted();
  if (setup.get('binder_kind') !== alternative.value || setup.get('modified_ckpt') !== 'Before opening' ||
      setup.get('hotspots') !== 'Before opening' || setup.has('generate_with') ||
      !embedded('[data-binder-summary]')?.textContent.trim())
    return 'workflow receives Model draft without review fields';
  selectWindow(power);
  if (!active(power) || !visible(binderKind) || binderKind.value !== alternative.value ||
      checkpointDraft.value !== 'Before opening') return 'edit existing draft from Disease';
  pickModelOption(binderKind, 'protein');
  modelReturn.click();
  if (!workflowIn(disease)) return 'Model return to Disease setup';
  selectWindow(edits);
  if (!active(edits) || !visible(sitesDraft) || !editable(sitesDraft) || sitesDraft.value !== 'Before opening')
    return 'edit the original draft in Manual Edits';
  input(sitesDraft, 'Draft text');
  if (posted().get('binder_kind') !== 'protein' || posted().get('hotspots') !== 'Draft text')
    return 'Model and Manual Edits update the open setup';
  editsReturn.click();
  if (!workflowIn(disease)) return 'Manual Edits return to Disease setup';
  if (!reportMatches(setup, true, benchmarks.edited) || !inlinePDF.checked)
    return 'workflow receives the generation PDF draft from tab 09';
  inlinePDF.click();
  if (generationPDF.checked || !reportMatches(posted(), false, benchmarks.edited) || !confirm.checked)
    return 'turning off PDF in Disease changed another option';
  inlinePDF.click();
  selectWindow(pdf);
  if (!active(pdf) || !visible(generationPDF) || !visible(find('#report-return')) ||
      !generationPDF.checked || savedBenchmarks.checked) return 'edit generation PDF from setup';
  expandComparisons();
  generationPDF.click();
  if (posted().has('generation_pdf') || inlinePDF.checked || savedBenchmarks.checked) return 'turn off only the generation PDF';
  generationPDF.click();
  if (savedBenchmarks.checked || !inlinePDF.checked) return 'turning on generation PDF must not change saved runs';
  find('#add-benchmark').click();
  const removeButtons = () => document.querySelectorAll('#benchmark-list [data-remove-benchmark]');
  if (removeButtons().length !== 2) return 'add another comparison in the open workflow';
  for (const [name, value] of Object.entries(benchmarks.initial)) {
    input(document.querySelectorAll(`#benchmark-list [name="benchmark_${name}"]`)[1], value);
  }
  if (!reportMatches(posted(), true, benchmarks.edited, benchmarks.initial))
    return 'mirror repeated benchmark fields and multiline targets in order';
  removeButtons()[0].click();
  input(benchmarkField('name'), 'Renumbered');
  const renumbered = {...benchmarks.initial, name: 'Renumbered'};
  if (!reportMatches(posted(), true, renumbered)) return 'edit the remaining benchmark after removal';
  find('#undo-benchmark').click();
  input(benchmarkField('name'), 'Reinserted');
  if (!reportMatches(posted(), true, {...benchmarks.edited, name: 'Reinserted'}, renumbered))
    return 'edit the restored benchmark without changing its neighbor';
  input(benchmarkField('name'), benchmarks.edited.name);
  removeButtons()[1].click();
  find('#report-return').click();
  if (!active(disease) || !reportMatches(posted(), true, benchmarks.edited)) return 'return PDF draft to Disease';
  if (!await waitFor(reportInView)) return 'return to the PDF settings at the top of Disease';
  if (names(setup.get('hosts')) !== selected + ',picker-node' || setup.get('remote_dir') !== 'test runs' ||
      setup.get('local_workers') !== 'custom' || setup.get('local_workers_custom') !== '3' ||
      setup.get('remote_workers') !== 'custom' || setup.get('remote_workers_custom') !== '5')
    return 'embedded machine fields before edits';

  if (setup.get('out_dir') !== batch || setup.get('download_dir') !== batch ||
      !embedded('[data-directory-summary]').textContent.includes(batch)) return 'workflow uses the Structures draft';
  openDirectories();
  if (!active(structures) || !visible(output) || !pathsMatch(batch)) return 'edit in Structures';
  if (!entry('parent')) searchOutput.click();
  if (!await waitFor(() => entry('parent'))) return 'parent folder listing';
  entry('parent').click();
  if (!await waitFor(() => pathsMatch(root) && entry('dir'))) return 'open parent folder';
  followOutput.click();
  if (download.disabled || download.readOnly) return 'enable separate downloads';
  const separate = 'D:/Downloads';
  input(download, separate);
  input(find('#output-search'), 'summary');
  searchOutput.click();
  if (!await waitFor(() => entry('file')?.textContent.includes('summary.txt'))) return 'search nested output files';
  entry('file').click();
  if (!await waitFor(() => entry('file')?.getAttribute('aria-pressed') === 'true') ||
      !pathsMatch(batch, separate) || followOutput.checked) return 'select file and preserve separate downloads';
  const reports = find('#directory-reports');
  if (reports.textContent.trim() || find('#directory-history').open) return 'directory history starts closed';
  find('#directory-history summary').click();
  if (!await waitFor(() => reports.textContent.includes('Example <report>')) ||
      !reports.textContent.includes('Saved sample') || reports.querySelector('report')) return 'saved directory reports';
  // A pending listing must never overwrite a newer, manually typed destination.
  entry('parent').click();
  const typedPath = root + '/An example folder with a long name for a narrow panel';
  input(output, typedPath);
  if (!await waitFor(() => pathsMatch(typedPath, separate)) || reports.textContent.trim() ||
      find('#directory-history').open || entry('file') || posted().get('out_dir') !== typedPath)
    return 'typed directory preview supersedes the old listing';
  input(output, '  ');
  find('#directory-return').click();
  if (embedded('form').dispatchEvent(new Event('submit', {bubbles: true, cancelable: true})) ||
      !active(structures) || document.activeElement !== output) return 'blank output must return to Structures';
  input(output, batch + '\n');
  const enterPath = new KeyboardEvent('keydown', {key: 'Enter', bubbles: true, cancelable: true});
  if (output.value !== batch || output.dispatchEvent(enterPath)) return 'wrap paths without accepting line breaks';
  if (!await waitFor(() => pathsMatch(batch, separate) && entry('parent'))) return 'restore typed output directory';
  followOutput.click();
  if (!pathsMatch(batch) || posted().get('download_dir') !== batch) return 'relink output downloads';
  input(download, separate);
  if (followOutput.checked) return 'typing a separate directory unlinks downloads';
  find('#directory-return').click();
  const changed = posted();
  if (!active(disease) || changed.get('out_dir') !== batch || changed.get('download_dir') !== separate ||
      changed.has('generation_archive') || changed.has('out_file_search')) return 'live directory fields';

  selectWindow(power);
  if (power !== find('#tab-power')) return 'one shared Power-Ups / Models tab';
  if (tabs[9] !== power || !active(power) || !visible(find('#power-return'))) return 'Power-Ups from Disease';
  for (const id of ['grok', 'claude', 'openai', 'nvidia', 'openrouter']) {
    const dropdown = find('#power-model-' + id);
    if (!visible(find('#add-' + id)) || !visible(dropdown) || dropdown.value !== id + '-1' ||
        dropdown.options.length !== 2) return 'Power-Ups controls for ' + id;
  }
  const slots = () => [...document.querySelectorAll('#provider-openrouter .key-row')];
  if (slots().length !== 1 || !slots()[0].textContent.includes('*****')) return 'masked saved key';
  const defaultModel = find('#power-model-openrouter');
  defaultModel.value = 'openrouter-2';
  defaultModel.dispatchEvent(new Event('change', {bubbles: true}));
  if (find('#model-openrouter').value !== defaultModel.value) return 'shared model default';
  find('#save-power-models').click();
  if (!await waitFor(() => !find('#save-power-models').disabled && find('#power-model-status').textContent))
    return 'save defaults from Power-Ups';
  const editor = find('#key-dialog');
  const password = find('#key-value');
  const keyModel = find('#key-model');
  find('#add-openrouter').click();
  if (!editor.open || password.type !== 'password' || password.value || keyModel.value !== 'openrouter-2')
    return 'new key follows the selected default';
  input(password, 'smoke-test-value');
  find('#save-key').click();
  if (!await waitFor(() => !editor.open && slots().length === 2) || password.value ||
      !slots()[1].textContent.includes('*****') || document.body.innerHTML.includes('smoke-test-value'))
    return 'add a second key and clear its secret';
  slots()[1].querySelector('button').click();
  if (!editor.open || password.value || password.required || keyModel.value !== 'openrouter-2')
    return 'edit saved key without exposing it';
  choose(keyModel, '');
  find('#save-key').click();
  if (!await waitFor(() => !editor.open && slots()[1]?.textContent.includes('Any model')) ||
      find('#power-model-openrouter').value !== 'openrouter-2') return 'key assignment preserves the default';
  slots()[1].querySelector('button').click();
  find('#remove-key').click();
  if (!await waitFor(() => !editor.open && slots().length === 1) || !slots()[0].textContent.includes('OpenRouter 1'))
    return 'remove only the edited key';
  find('#power-return').click();
  if (!active(disease) || !visible(frame) || [...posted()].some(([name, value]) =>
      name.endsWith('_key') || value === '*****' || value === 'smoke-test-value')) return 'keys stay out of the workflow form';

  selectWindow(machines);
  if (!active(machines) || settings.where.disabled) return 'edit in Machines';
  setMachine(settings.remote_workers, '4');
  if (visible(settings.remote_workers_custom) || posted().get('remote_workers') !== '4') return 'live worker limit';
  input(settings.local_workers_custom, '0');
  find('#machine-return').click();
  const submit = new Event('submit', {bubbles: true, cancelable: true});
  if (embedded('form').dispatchEvent(submit) || !active(machines) || document.activeElement !== settings.local_workers_custom)
    return 'invalid custom worker limit must return to Machines before submitting';
  input(settings.local_workers_custom, '3');
  find('#machine-return').click();

  // Move the live setup both ways. Reloading the iframe would discard the form and its draft.
  const draft = embedded('form');
  draft.addEventListener('submit', interceptSearch, true);
  input(draft.elements.disease, 'Example draft');
  input(draft.elements.catalog, 'catalog.json');
  selectWindow(power);
  if (!active(power) || sitesDraft.value !== 'Draft text' || checkpointDraft.value !== 'Before opening' ||
      find('#model-openrouter').value !== 'openrouter-2') return 'Model draft survives provider changes';
  input(checkpointDraft, 'Draft checkpoint');
  modelReturn.click();
  selectWindow(edits);
  if (!visible(sitesDraft) || sitesDraft.value !== 'Draft text') return 'Manual Edits survives provider changes';
  input(sitesDraft, '');
  editsReturn.click();
  if (!workflowIn(disease) || embedded('form') !== draft || posted().get('hotspots') !== '')
    return 'Model returns to the same Disease form with the cleared draft';
  embedded('[data-open-longevity]').click();
  if (!await waitFor(() => workflowIn(longevity) && visible(longevityStart) && !longevityStart.disabled) ||
      embedded('form') !== draft || visible(draft.elements.disease) || visible(draft.elements.catalog) ||
      posted().get('modified_ckpt') !== 'Draft checkpoint' || submissions.length)
    return 'switch to Longevity without submitting or replacing the Disease draft';
  if (!await waitFor(headerReady) || !confirm.checked) return 'Longevity must retain the same top controls and draft';
  const steps = find('#workflow-steps');
  steps.open = false;
  if (!visible(closeWorkflow) || !visible(longevityOpen)) return 'folding hid the session controls';
  steps.open = true;
  if (!await waitFor(headerReady)) return 'unfolding duplicated the session controls';
  confirm.click();
  if (posted().has('confirm_inference')) return 'unchecking the confirmation must clear it from the form';
  inlinePDF.click();
  if (generationPDF.checked || !reportMatches(posted(), false, benchmarks.edited) || confirm.checked)
    return 'changing the Longevity PDF altered confirmation or benchmarks';
  inlinePDF.click();
  if (!reportMatches(posted(), true, benchmarks.edited) || submissions.length)
    return 'checking the Longevity PDF submitted a form or duplicated a field';
  for (const [control, tab, back] of [
    ['workflow-machines', machines, 'machine-return'],
    ['workflow-directories', structures, 'directory-return'],
    ['workflow-power', power, 'power-return'],
    ['workflow-pdf', pdf, 'report-return'],
    ['workflow-model', power, 'model-return'],
    ['workflow-edits', edits, 'edits-return'],
  ]) {
    if (visible(find('#' + control))) return 'unexpected Longevity shortcut ' + control;
    selectWindow(tab);
    if (!active(tab) || !visible(find('#' + back))) return 'open ' + control + ' from Longevity';
    if (tab === power && (checkpointDraft.value !== 'Draft checkpoint' || !setupFields.every(editable)))
      return 'preserve Model draft across workflow tabs';
    if (tab === pdf) {
      if (!generationPDF.checked || !benchmarkMatches(benchmarks.edited) ||
          !reportMatches(posted(), true, benchmarks.edited)) return 'preserve PDF settings in Longevity';
      generationPDF.click();
      if (posted().has('generation_pdf')) return 'edit generation PDF from Longevity';
      generationPDF.click();
    }
    find('#' + back).click();
    if (!workflowIn(longevity) || embedded('form') !== draft) return 'return to Longevity from ' + control;
    if (tab === pdf && !await waitFor(reportInView)) return 'return to the PDF settings at the top of Longevity';
  }
  find('#longevity-switch-disease').click();
  if (!await waitFor(() => workflowIn(disease)) || embedded('form') !== draft || !visible(draft.elements.disease) ||
      posted().get('disease') !== 'Example draft' || posted().get('catalog') !== 'catalog.json' ||
      posted().get('modified_ckpt') !== 'Draft checkpoint' || submissions.length)
    return 'return from Longevity restores the same Disease draft';
  const restored = Array.from(find('#workflow-jump').options, option => option.text);
  if (!find('#workflow-outline').hidden || ['Machines', 'Directories', 'Model and manual edits'].some(label => restored.includes(label)) ||
      !restored.includes('PDF report'))
    return 'Disease should keep the section index current and hidden after returning from Longevity';
  draft.removeEventListener('submit', interceptSearch, true);
  frame.contentWindow.location.replace('/workflow/live/step/1');
  if (!await waitFor(() => embedded('[data-machine-settings="workers"]') && settings.where.disabled))
    return 'review locks generation machines';
  if (!await waitFor(() => reviewHeader('Disease workflow'))) return 'Disease confirmation heading is not beside the window title';
  if (!output.matches(':disabled') || !download.matches(':disabled') || !followOutput.matches(':disabled') ||
      posted().has('out_dir') || posted().has('download_dir')) return 'review locks setup directories';
  embedded('[data-open-model]').click();
  if (!active(power) || visible(find('#workflow-current')) || setupFields.some(editable) || !visible(reviewModel) || !editable(reviewModel) ||
      reviewModel.value !== 'modified') return 'review locks setup fields and enables only the Model choice';
  pickModelOption(reviewModel, 'original');
  const reviewFields = posted();
  if (reviewFields.get('generate_with') !== 'original' || ['binder_kind', 'modified_ckpt', 'hotspots'].some(name =>
      reviewFields.has(name))) return 'review shares only the Model choice';
  modelReturn.click();
  if (!workflowIn(disease) || posted().get('generate_with') !== 'original') return 'Model return to review';
  const reviewEdits = async owner => {
    const page = frame.contentDocument;
    const review = embedded('[data-hotspot-preview]');
    const editor = review?.querySelector('details');
    if (!review?.hidden || !editor || !visible(embedded('[data-open-edits]'))) return 'review handoff missing';
    embedded('[data-open-edits]').click();
    if (!active(edits) || !find('#hotspot-review').contains(frame) || !visible(frame) ||
        !await waitFor(() => visible(review) && !visible(embedded('.page-actions-top'))) ||
        find('#pick-enable').checked || editable(sitesDraft)) return 'show just the live review in tab 06';
    const submit = new Event('submit', {bubbles: true, cancelable: true});
    if (embedded('form').dispatchEvent(submit)) return 'Manual Edits allows accidental submission';
    editor.open = true;
    find('#highlight-mode').click();
    if (!visible(find('#mark-pick')) || !review.hidden || !find('#workflow-steps').contains(frame))
      return 'separate local highlight controls';
    find('#hotspot-mode').click();
    if (!visible(review) || !editor.open || frame.contentDocument !== page || find('#pick-enable').checked)
      return 'review state lost switching views';
    editsReturn.click();
    if (!workflowIn(owner) || frame.contentDocument !== page || !editor.open || !review.hidden ||
        !visible(embedded('.page-actions-top'))) return 'restore the same review to its workflow';
    return '';
  };
  const diseaseEditIssue = await reviewEdits(disease);
  if (diseaseEditIssue) return diseaseEditIssue;
  const reviewPDF = embedded('#workflow-generation-pdf');
  if (!visible(reviewPDF) || !reviewPDF.checked || embedded('[data-open-pdf], [data-report-summary]'))
    return 'review should have the same PDF checkbox';
  reviewPDF.click();
  if (generationPDF.checked || posted().has('generation_pdf')) return 'review PDF checkbox not linked';
  reviewPDF.click();
  selectWindow(pdf);
  if (!active(pdf) || !generationPDF.checked || !benchmarkMatches(benchmarks.edited)) return 'edit PDF at review';
  expandComparisons();
  input(benchmarkField('name'), 'Review only');
  if (!reportMatches(posted(), true, {...benchmarks.edited, name: 'Review only'}))
    return 'reconnect benchmark edits to the review document';
  removeBenchmark();
  if (!reportMatches(posted(), true)) return 'review can request a PDF without comparisons';
  find('#report-return').click();
  if (!active(disease) || !visible(frame)) return 'return to review after editing PDF';
  if (visible(embedded('[data-machine-settings]'))) return 'Disease review should hide the inline machine summary';
  selectWindow(machines);
  if (!active(machines) || !settings.hosts.matches(':disabled') || !settings.remote_dir.matches(':disabled') ||
      settings.local_workers_custom.disabled) return 'review allows only worker changes';
  input(settings.local_workers_custom, '7');
  const review = posted();
  if (review.get('local_workers_custom') !== '7' || review.get('remote_workers') !== '4' ||
      ['where', 'hosts', 'remote_dir'].some(name => review.has(name))) return 'worker-only review fields';
  find('#machine-return').click();
  find('#workflow-close').click();
  if (!find('#workflow-leave').open || document.activeElement !== find('#workflow-stay') ||
      frame.hidden || !settings.where.disabled || posted().get('local_workers_custom') !== '7')
    return 'retain review changes until close is confirmed';
  find('#workflow-end').click();
  if (!await waitFor(() => frame.hidden && !settings.where.disabled && !settings.hosts.matches(':disabled')))
    return 'closing the workflow unlocks Machines';
  if (output.matches(':disabled') || download.matches(':disabled') || followOutput.matches(':disabled'))
    return 'closing the workflow unlocks directories';
  if (!setupFields.every(editable) || sitesDraft.value || checkpointDraft.value || binderKind.value !== 'protein')
    return 'closing the workflow resets and unlocks Model and Manual Edits';
  if (!await waitFor(() => !generationPDF.checked && benchmarkMatches(benchmarks.initial)) || savedBenchmarks.checked)
    return 'closing a workflow resets only the generation PDF draft';
  savedBenchmarks.click();

  // Opening tab 03 alone is navigation. Search must be a separate, explicit action.
  if (find('#workflow-longevity') || visible(closeWorkflow)) return 'unexpected shortcut or close button after closing';
  selectWindow(longevity);
  if (tabs[2] !== longevity || !active(longevity) || !visible(longevityOpen) || !frame.hidden ||
      (visible(longevityStart) && !longevityStart.disabled)) return 'opening the Longevity tab must not start a session';
  longevityOpen.click();
  if (!await waitFor(() => workflowIn(longevity) && embedded('[data-open-longevity]') &&
      visible(longevityStart) && !longevityStart.disabled) || visible(embedded('[name="disease"]')))
    return 'open setup directly in Longevity';
  const direct = embedded('form');
  const readingList = find('#longevity-library');
  if (!visible(readingList) || !await waitFor(() => find('#longevity-list input'))) return 'reading list on Longevity setup';
  const citation = find('#longevity-list input');
  citation.click();
  if (!reportMatches(posted(), false, benchmarks.initial)) return 'new Longevity session starts with a fresh report';
  direct.addEventListener('submit', interceptSearch, true);
  const manualIds = find('#workflow-ids');
  if (!visible(manualIds) || !find('#longevity-uploads').contains(manualIds) || manualIds.value)
    return 'Longevity ID input must start empty beside its CSV picker';
  input(manualIds, '1ABC, DEMO');
  if (submissions.length) return 'entering Longevity IDs submitted a search';
  embedded('[data-longevity-continue]').click();
  if (submissions.length !== 1 || submissions[0].fields.get('__action') !== 'longevity-search' ||
      submissions[0].fields.has('disease')) return 'Continue must use only the active Longevity action';
  submissions.length = 0;
  longevityStart.click();
  if (submissions.length !== 1 || submissions[0].fields.get('__action') !== 'longevity-search' ||
      submissions[0].fields.has('disease') ||
      await submissions[0].fields.get('structures_csv').text() !== 'Gene ID\r\n"1ABC"\r\n"DEMO"\r\n')
    return 'manual Longevity IDs must accompany the Longevity action';
  submissions.length = 0;
  input(manualIds, '');
  const attach = (name, picker, filename) => {
    const field = direct.querySelector('input[type="file"][name="' + name + '"]');
    field.addEventListener('click', event => {
      event.preventDefault();
      const transfer = new DataTransfer();
      transfer.items.add(new File(['sample'], filename));
      field.files = transfer.files;
      field.dispatchEvent(new Event('change', {bubbles: true}));
    }, {once: true});
    find(picker).click();
    return find('#longevity-attachments').textContent.includes(filename);
  };
  if (!attach('target_structure', '#longevity-add-structures', 'example.cif')) return 'Longevity structure upload';
  find('#longevity-attachments button').click();
  if (find('#longevity-attachments').textContent || direct.elements.target_structure.files.length)
    return 'clear Longevity upload';
  if (!attach('structures_csv', '#longevity-add-csv', 'list.csv')) return 'Longevity ID CSV';
  selectWindow(power);
  if (!active(power) || !editable(checkpointDraft)) return 'edit Model from a direct Longevity session';
  input(checkpointDraft, 'Direct draft');
  modelReturn.click();
  if (!workflowIn(longevity) || embedded('form') !== direct) return 'Model preserves Longevity form and upload';
  selectWindow(edits);
  if (!active(edits) || !visible(sitesDraft) || !editable(sitesDraft)) return 'Manual Edits from direct Longevity';
  input(sitesDraft, 'Second draft');
  editsReturn.click();
  longevityStart.click();
  if (!await waitFor(() => submissions.length) || submissions.length !== 1) return 'one Longevity Search submission';
  const submission = submissions[0];
  if (submission.name !== '__action' || submission.value !== 'longevity-search' || !submission.bypass ||
      submission.fields.get('__action') !== 'longevity-search' || submission.fields.get('modified_ckpt') !== 'Direct draft' ||
      submission.fields.get('hotspots') !== 'Second draft' ||
      submission.fields.has('disease') || submission.fields.has('catalog') || submission.fields.get('structures_csv')?.name !== 'list.csv' ||
      submission.fields.get('out_dir') !== batch || submission.fields.get('download_dir') !== separate ||
      submission.fields.get('local_workers_custom') !== '7' || submission.fields.get('remote_workers') !== '4')
    return 'Longevity Search preserves the shared setup and bypasses the required disease field';

  frame.contentWindow.location.replace('/workflow/live/step/2');
  const reviews = key => find(`#longevity-evidence [data-longevity-reviews="${key}"]`);
  if (!await waitFor(() => find('#longevity-evidence [data-longevity-question]')) ||
      !workflowIn(longevity) || !find('#longevity-evidence #longevity-papers')?.textContent.includes('Sample paper') ||
      !visible(reviews('first')) || visible(reviews('second'))) return 'import Longevity reviews and papers from the frame';
  if (!readingList.hidden || !citation.checked) return 'hide the reading list while keeping selections on later pages';
  if (!await waitFor(() => reviewHeader('Life Extensions/Longevity Search')))
    return 'Longevity confirmation heading is not beside the window title';
  const longevityEditIssue = await reviewEdits(longevity);
  if (longevityEditIssue) return longevityEditIssue;
  choose(find('#longevity-evidence [data-longevity-question]'), 'second');
  if (visible(reviews('first')) || !visible(reviews('second'))) return 'change Longevity review question';
  reviews('second').querySelector('a').click();
  if (!find('#longevity-papers').open || location.hash !== '#longevity' ||
      document.activeElement !== find('#longevity-study-1')) return 'open study without changing the active tab';
  frame.contentWindow.location.replace('/workflow/live/step/retry');
  if (!await waitFor(() => embedded('[data-longevity-retry]') && !longevityStart.hidden) ||
      !find('#workflow-status').textContent.includes('Check your files.') || !posted().has('longevity_search') ||
      !find('#longevity-evidence').hidden) return 'Longevity retry shows its notice and clears old reviews';
  if (!visible(readingList) || !citation.isConnected || !citation.checked) return 'restore the reading list on retry';
  citation.click();
  find('#longevity-switch-disease').click();
  if (!workflowIn(disease) || posted().has('longevity_search') || !visible(embedded('[name="disease"]')))
    return 'Disease must not submit a previous Longevity retry';
  embedded('[data-open-longevity]').click();
  if (!workflowIn(longevity)) return 'return to Longevity after a retry';
  frame.contentWindow.location.replace('/workflow/live/step/original');
  if (!await waitFor(() => embedded('[data-binder-settings="review"]') && !find('#model-review').hidden &&
      reviewModel.matches(':disabled')))
    return 'lock model choice when only the original is available';
  embedded('[data-open-model]').click();
  if (!active(power) || !visible(reviewModel) || reviewModel.value !== 'original' ||
      !reviewModel.querySelector('[value="modified"]').disabled || posted().get('generate_with') !== 'original')
    return 'show the original model and clear the previous choice';
  modelReturn.click();
  if (!workflowIn(longevity)) return 'return from Model to Longevity review';
  frame.contentWindow.location.replace('/workflow/live/step/finished');
  if (!await waitFor(() => find('#generation-downloads a'))) return 'completed generation download';
  selectWindow(pdf);
  const reportsForRun = document.querySelectorAll('#generation-downloads a');
  if (!active(pdf) || reportsForRun.length !== 1 || reportsForRun[0].download !== 'sample.pdf' ||
      !visible(reportsForRun[0]) || !generationPDF.matches(':disabled')) return 'offer only the completed PDF in tab 09';
  find('#report-return').click();
  if (!workflowIn(longevity)) return 'return to completed workflow';
  find('#workflow-close').click();
  if (!await waitFor(() => frame.hidden && !settings.where.disabled && visible(longevityOpen)))
    return 'close the shared workflow from Longevity';
  if (!visible(readingList)) return 'return to the reading list when closing Longevity';
  if (sitesDraft.value || !editable(sitesDraft)) return 'discard the closed session’s Manual Edits draft';
  if (!find('#longevity-evidence').hidden || find('#longevity-evidence').childElementCount)
    return 'clear previous Longevity results on close';
  if (find('#generation-downloads a')) return 'drop expired workflow downloads on close';
  if (!find('#workflow-dynamics').hidden || find('#dynamic-live iframe')) return 'drop closed tab 05 panels';

  selectWindow(home);
  filterPage('all');
  input(search, 'Run selected');
  const runsShortcut = find('#option-list [data-tool="home"][data-jump="run-selected"]');
  if (!runsShortcut) return 'shared controls appear in the directory';
  runsShortcut.click();
  if (!active(home) || sharedRuns.open || document.activeElement !== runSummary)
    return 'shared directory shortcut keeps Home and its data in place';
  sharedRuns.hidden = true;
  availability.hidden = false;
  for (const tab of tabs.slice(1)) {
    filterPage(id(tab));
    if (!option(id(tab)) || find('#option-list [data-tool]:not([data-tool="' + id(tab) + '"])') ||
        !active(home)) return 'page directory ' + id(tab);
  }
  filterPage('all');
  if (tabs.slice(1).some(tab => !option(id(tab))) || !active(home)) return 'all controls';
  for (const shortcut of document.querySelectorAll('#option-list [data-tool][data-jump]')) {
    if (shortcut.dataset.jump && !document.getElementById(shortcut.dataset.tool)
        .contains(document.getElementById(shortcut.dataset.jump))) return 'missing jump destination';
  }
  find('#option-list [data-tool="edits"][data-jump="target-hotspots"]').click();
  if (!active(home) || !visible(sitesDraft) || document.activeElement !== sitesDraft ||
      find('#pick-enable').checked) return 'open Manual Edits from Home without changing the viewer';
  find('#home-back').click();
  find('#option-list [data-tool="machines"][data-jump="machine-explorer-title"]').click();
  if (find('#machine-settings').elements !== settings || settings.local_workers_custom.value !== '7' ||
      names(settings.hosts.value) !== selected + ',picker-node') return 'Home shares the Machines draft';
  const folder = find('#machine-folder');
  if (!active(home) || !visible(find('#machine-explorer-title')) || !folder.webkitdirectory) return 'local explorer';
  const files = ['Folder/sub/first.txt', 'Folder/second.txt', 'Folder/memo.md'].map(path => {
    const file = new File(['sample'], path.split('/').at(-1));
    Object.defineProperty(file, 'webkitRelativePath', {value: path});
    return file;
  });
  Object.defineProperty(folder, 'files', {value: files, configurable: true});
  folder.dispatchEvent(new Event('change'));
  delete folder.files;
  const tree = find('#machine-files');
  if (!find('#machine-files button') || tree.querySelectorAll('input').length !== 2) return 'directory listing';
  find('#machine-files button').click();
  if (!tree.textContent.includes('first.txt') || find('#machine-up').disabled) return 'browse folder';
  find('#machine-up').click();
  input(find('#machine-file-search'), '.txt');
  find('#machine-select-matching').click();
  if (tree.querySelectorAll(':checked').length !== 2) return 'recursive file selection';
  find('#machine-clear-selection').click();
  find('#machine-close-folder').click();
  if (!find('#machine-browser').hidden || tree.childElementCount) return 'release folder';
  find('#home-back').click();
  filterPage('longevity');
  if (find('#option-list [data-jump^="longevity-structure"], #option-list [data-jump="longevity-files"]') ||
      find('#longevity-structures, #longevity-files, #longevity-structure-list'))
    return 'Longevity directory includes a removed file shortcut';
  find('#option-list [data-tool="longevity"][data-jump="longevity-search"]').click();
  const references = find('#longevity-list');
  if (!await waitFor(() => references.childElementCount === 100) || !visible(references) || references.querySelectorAll('a').length !== 200)
    return 'longevity bibliography';
  const year = find('#longevity-year');
  year.selectedIndex = 1;
  year.dispatchEvent(new Event('change'));
  find('#longevity-select').click();
  const checked = references.querySelectorAll(':checked').length;
  if (!checked || checked !== references.querySelectorAll('li:not([hidden])').length || find('#longevity-export').disabled)
    return 'filtered citation selection';
  year.selectedIndex = 0;
  year.dispatchEvent(new Event('change'));
  find('#longevity-selected').click();
  if (references.querySelectorAll('li:not([hidden])').length !== checked) return 'selected citations';
  find('#longevity-clear').click();
  if (!find('#longevity-export').disabled) return 'clear citation selection';
  find('#home-back').click();
  filterPage('dynamics');
  find('#option-list [data-tool][data-jump="movie-cycles"]').click();
  if (!active(home) || !visible(find('#movie-cycles'))) return 'inline clip settings';
  const navigate = async direction => {
    const changed = new Promise(resolve => window.addEventListener('popstate', resolve, {once: true}));
    find('#panel-' + direction).click();
    await Promise.race([changed, new Promise(resolve => setTimeout(resolve, 1500))]);
  };
  await navigate('back');
  if (!active(home) || !visible(search) || browse.value !== 'dynamics') return 'inline history back';
  await navigate('forward');
  if (!active(home) || !visible(find('#movie-cycles')) || !find('#panel-forward').disabled) return 'inline history forward';
  find('#home-back').click();
  for (const category of ['screening', 'refolding']) {
    find('#home-review [data-jump="report-' + category + '"]').click();
    find('#home-back').click();
  }
  await navigate('back');
  if (!active(home) || !visible(find('#results-print-options')) || find('#report-category').value !== 'refolding')
    return 'restore inline Refolding and print controls';
  await navigate('back');
  await navigate('back');
  if (!active(home) || !visible(find('#report-category')) || find('#report-category').value !== 'screening')
    return 'restore inline Screening from history';
  find('#home-back').click();
  filterPage('all');
  const theme = find('#theme-switch');
  const background = () => getComputedStyle(document.documentElement).backgroundColor;
  if (!visible(theme) || theme.ariaPressed !== 'true' || background() !== 'rgb(4, 8, 12)') return 'default dark colors';
  theme.click();
  if (!active(home) || theme.ariaPressed !== 'false' || background() !== 'rgb(231, 237, 242)') return 'original colors';
  theme.click();
  if (!active(home) || theme.ariaPressed !== 'true' || background() !== 'rgb(4, 8, 12)') return 'restore dark colors';
  for (const name of ['file', 'png', 'movie', 'pdf']) {
    if (!visible(find('#quick-' + name))) return 'missing quick action ' + name;
  }
  for (const [index, tab] of tabs.entries()) {
    if (![...tab.querySelectorAll('span')].some(visible) || !tab.innerText.trim()) return 'missing tab label ' + index;
    selectWindow(tab);
    if (!active(tab)) return 'tab ' + index;
    selectWindow(home);
    if (tab === home) continue;
    const inline = find(`#option-list [data-tool="${id(tab)}"]`);
    if (!visible(inline) || !inline.innerText.trim()) return 'missing inline tool ' + index;
    const section = document.getElementById(id(tab));
    inline.click();
    if (!active(home) || !visible(section) || !find('#home-controls').contains(section) ||
        find('#home-tool').value !== id(tab)) return 'inline activation ' + index;
    find('#home-back').click();
    if (!active(home) || visible(section) || section.role !== 'tabpanel' || !visible(search)) return 'inline restore ' + index;
    const action = option(id(tab));
    if (!visible(action) || !action.innerText.trim()) return 'missing Home option ' + index;
    action.click();
    if (!active(tab)) return 'Home option ' + index;
    selectWindow(home);
  }
  search.value = 'model';
  search.dispatchEvent(new Event('input', {bubbles: true}));
  if (!visible(option('power')) || visible(option('machines'))) return 'option filter';
  const press = key => document.activeElement.dispatchEvent(new KeyboardEvent('keydown', {key, bubbles: true, cancelable: true}));
  search.focus();
  search.dispatchEvent(new KeyboardEvent('keydown', {key: 'Enter', shiftKey: true, bubbles: true, cancelable: true}));
  if (!active(home) || !visible(find('#power'))) return 'inline search';
  press('Escape');
  if (!active(home) || !visible(search) || search.value !== 'model') return 'inline search restore';
  search.focus();
  press('Enter');
  if (!active(power)) return 'search result activation';
  const viewer = tabs.find(tab => id(tab) === 'viewer');
  selectWindow(viewer);
  const reticle = find('#reticle-toggle');
  reticle.click();
  if (!find('#reticle').hidden) return 'reticle toggle';
  reticle.click();
  reticle.focus();
  press('/');
  if (!active(home) || document.activeElement !== search) return 'quick search';
  search.value = 'reticle';
  search.dispatchEvent(new Event('input', {bubbles: true}));
  press('Enter');
  if (!active(viewer) || document.activeElement !== reticle) return 'direct option focus';
  selectWindow(home);
  let opens = 0;
  const intercept = event => { opens++; event.preventDefault(); };
  find('#structure-file').addEventListener('click', intercept);
  find('#quick-file').click();
  find('#structure-file').removeEventListener('click', intercept);
  if (opens !== 1 || !active(home) || !visible(find('#structures'))) return 'inline file picker';
  const switcher = find('#home-tool');
  switcher.value = 'viewer';
  switcher.dispatchEvent(new Event('change'));
  if (!active(home) || !visible(reticle)) return 'inline tool switch';
  reticle.click();
  selectWindow(viewer);
  if (!active(viewer) || !find('#reticle').hidden || reticle !== find('#reticle-toggle')) return 'shared viewer state';
  reticle.click();
  selectWindow(home);
  input(search, '');
  find('#home-menu [data-tool="pdf"]').click();
  const layout = find('#pdf-layout');
  const before = layout.value;
  layout.value = 'classic';
  selectWindow(find('#tab-pdf'));
  if (layout !== find('#pdf-layout') || layout.value !== 'classic') return 'shared PDF form';
  layout.value = before;
  const pdfSearch = find('#pdf-search');
  const filterReports = value => {
    pdfSearch.value = value;
    pdfSearch.dispatchEvent(new Event('input', {bubbles: true}));
  };
  const rows = find('#pdf-runs');
  if (rows.childElementCount) {
    const selected = () => rows.querySelectorAll(':checked').length;
    if (selected() !== rows.childElementCount) find('#pdf-all').click();
    filterReports('nonexistent-' + crypto.randomUUID());
    if (!rows.hidden || selected() !== rows.childElementCount) return 'hidden PDF selections';
    filterReports(rows.firstElementChild.textContent.trim());
    const count = rows.querySelectorAll('label:not([hidden])').length;
    find('#pdf-deselect-matching').click();
    if (!count || selected() !== rows.childElementCount - count) return 'filtered clear';
    find('#pdf-select-matching').click();
    if (selected() !== rows.childElementCount) return 'filtered selection';
    filterReports('');
    find('#pdf-all').click();
    const follow = find('#pdf-follow-run');
    if (follow.checked || selected()) return 'clear reports';
    const refresh = find('#results [data-refresh]');
    refresh.click();
    for (let i = 0; i < 100 && refresh.disabled; i++) await new Promise(done => setTimeout(done, 25));
    if (refresh.disabled || follow.checked || selected()) return 'cleared PDF selection after refresh';
    follow.click();
    if (selected() !== 1) return 'follow saved run';
    for (const inline of [true, false]) {
      if (inline) {
        selectWindow(home);
        filterPage('results');
        find('#option-list [data-tool="results"][data-jump="report-search"]').click();
      } else selectWindow(find('#tab-results'));
      const type = find('#report-category');
      if (!visible(type) || !visible(find('#report-search'))) return 'report directory';
      type.value = 'all';
      type.dispatchEvent(new Event('change'));
      const runSearch = find('#run-search');
      const bulk = find('#results-to-pdf');
      runSearch.value = 'nonexistent-' + crypto.randomUUID();
      runSearch.dispatchEvent(new Event('input'));
      if (!bulk.disabled) return 'empty PDF matches';
      runSearch.value = '';
      runSearch.dispatchEvent(new Event('input'));
      const total = find('#run-results').childElementCount;
      if (bulk.disabled || !total) return 'result matches unavailable';
      bulk.click();
      if (!active(inline ? home : find('#tab-pdf')) || !visible(pdfSearch) || follow.checked ||
        selected() !== total || pdfSearch.value !== '') return 'matching results to PDF';
      follow.click();
    }
  }
  selectWindow(find('#tab-results'));
  choose(find('#report-category'), 'human');
  const transfer = new DataTransfer();
  for (const text of ['first', 'second']) transfer.items.add(new File([text], text + '.txt'));
  const picker = find('#local-results');
  picker.files = transfer.files;
  picker.dispatchEvent(new Event('change'));
  if (!find('#record-dialog').open || find('#record-file').length !== 2) return 'report picker';
  find('#record-next').click();
  const record = find('#record-body');
  for (let i = 0; i < 40 && record.textContent !== 'second'; i++) await new Promise(done => setTimeout(done, 25));
  if (record.textContent !== 'second' || !find('#record-next').disabled) return 'report switching';
  find('#record-close').click();

  const tables = new DataTransfer();
  const data = ['Name,Note', '"A, B","Line 1\nLine 2"', 'C,"She said ""yes"""'];
  for (let i = 3; i <= 51; i++) data.push('row' + i + ',example');
  tables.items.add(new File([data.join('\r\n')], 'quoted.csv'));
  tables.items.add(new File(['A\tB\n123\t<tag>\n'], 'tab.tsv'));
  tables.items.add(new File(['A,B\n1,2,3'], 'irregular.csv'));
  tables.items.add(new File([JSON.stringify({columns: ['A'], rows: [['B']], moreRows: true})], 'limited.json'));
  tables.items.add(new File(['{'], 'bad.json'));
  tables.items.add(new File(['first\rsecond\r\nthird\n'], 'line-breaks.txt'));
  tables.items.add(new File(['Name,Note\na"b,test'], 'bad-quote.csv'));
  tables.items.add(new File([JSON.stringify({columns: ['A'], rows: [['B']], note: 'Check this note'})], 'notes.json'));
  tables.items.add(new File([], 'empty.txt'));
  tables.items.add(new File([new Uint8Array(2 * 1024 * 1024 + 1)], 'large.txt'));
  picker.files = tables.files;
  picker.dispatchEvent(new Event('change'));
  const waitReport = async check => {
    for (let i = 0; !check() && i < 60; i++) await new Promise(done => setTimeout(done, 25));
    return check();
  };
  const grid = find('#record-grid');
  const cells = () => [...grid.querySelectorAll('td')].map(cell => cell.textContent);
  if (!await waitReport(() => visible(grid)) || grid.querySelectorAll('tbody tr').length !== 50 ||
      cells()[0] !== 'A, B' || cells()[1] !== 'Line 1\nLine 2' || cells()[3] !== 'She said "yes"') return 'quoted CSV table';
  find('#record-page-next').click();
  if (cells()[0] !== 'row51' || !find('#record-page-next').disabled) return 'next rows';
  find('#record-page-prev').click();
  const rowFilter = find('#record-filter');
  rowFilter.value = 'line 2';
  rowFilter.dispatchEvent(new Event('input'));
  if (cells().length !== 2 || visible(find('#record-pages'))) return 'table row filter';
  find('#record-switch').click();
  if (visible(grid) || !visible(record) || !record.textContent.includes('Line 2')) return 'report text';
  find('#record-next').click();
  if (!await waitReport(() => visible(grid)) || cells()[1] !== '<tag>' || grid.querySelector('tag')) return 'TSV text escaping';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('1,2,3')) || visible(grid)) return 'irregular table text';
  find('#record-next').click();
  if (!await waitReport(() => visible(grid)) || !find('#record-count').textContent.includes('Preview limited')) return 'limited table';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('invalid JSON')) || !rowFilter.disabled) return 'report error';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('third'))) return 'line endings';
  input(rowFilter, 'second');
  if (record.textContent !== 'second' || find('#record-count').textContent !== '1 of 3 lines') return 'mixed line filtering';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('a"b')) || visible(grid)) return 'unquoted field with stray quote';
  find('#record-next').click();
  if (!await waitReport(() => visible(record) && record.textContent.includes('Check this note'))) return 'JSON metadata';
  find('#record-switch').click();
  if (!visible(grid) || cells()[0] !== 'B') return 'JSON table with metadata';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('empty')) || !rowFilter.disabled) return 'empty local report';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('2 MiB')) || !rowFilter.disabled) return 'oversize report';
  find('#record-close').click();
  selectWindow(home);
  if (width < 600) {
    const expand = find('#expand-panel');
    const original = panel.offsetHeight;
    expand.click();
    if (panel.offsetHeight <= original || visible(find('#stage')) || visible(find('#molecule'))) return 'expand panel';
    expand.click();
    if (panel.offsetHeight !== original || !visible(find('#stage'))) return 'restore panel';
  }
  home.focus();
  for (const [key, next] of [['End', tabs.at(-1)], ['Home', home], ['ArrowDown', tabs[1]]]) {
    press(key);
    if (document.activeElement !== next || !active(next)) return key;
  }
  press('Escape');
  if (!panel.inert || document.activeElement !== tabs[1]) return 'Escape';
  tabs[1].click();
  if (!active(tabs[1])) return 'reopen';
  power.click();
  return active(power) ? 'ok' : 'Model hash';
}
