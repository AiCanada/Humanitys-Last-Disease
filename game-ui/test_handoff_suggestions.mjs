// Sender suggestions use the current shortlist and the workbook's own field catalog.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import test from 'node:test';
import {runInNewContext} from 'node:vm';

const source = path => readFileSync(new URL(path, import.meta.url), 'utf8');
const context = {window: {}};
runInNewContext(source('./wet-lab-handoff.js'), context);
const suggest = context.suggestHandoffInstructions;
const acquired = context.acquiredProjectData;
const parseCodingExcludedSites = context.parseCodingExcludedSites;
const codingPreflightKey = context.codingPreflightKey;
const codingPreflightState = context.codingPreflightState;
const parsedCodingSites = value => {
  const {sites, error} = parseCodingExcludedSites(value);
  return {sites: Array.from(sites), error};
};
const fr = JSON.parse(source('./locales/forms.fr-CA.json'));
const english = text => text;
const french = text => {
  assert.ok(fr[text], 'Missing translation for ' + text);
  return fr[text];
};
const fields = {Review: {'Review.review_notes': 'Review notes'}};
const clean = {run_id: 'a', example_id: 'Private sample', gaps: [], missing_files: [], completeness: 'complete'};
const incomplete = {...clean, completeness: 'incomplete', gaps: ['specific_detail'], missing_files: ['file_name']};

test('An empty shortlist or an unavailable review field cannot introduce a request', () => {
  assert.equal(suggest([], {}, fields, '', english), null);
  assert.equal(suggest([incomplete], {}, {}, '', english), null);
  assert.equal(suggest([clean], {}, {}, 'workbook', english), null);
});

test('Only selected runs count, with one shared gap count per run', () => {
  const runs = {b: {missing: ['missing', 'missing_again']}};
  const info = suggest([clean], runs, fields, '', english);
  assert.equal(info.mode, 'reference');
  assert.equal(info.notes, '');
  assert.match(info.task, /No reply is requested/);
  const other = {...clean, run_id: 'b'};
  const review = suggest([other, {...other, example_id: 'Other'}], runs, fields, '', english);
  assert.equal(review.mode, 'workbook');
  assert.equal(review.notes, 'Review notes');
  assert.equal(review.reasons.join(''), 'Runs with unavailable shared files · 1');
  assert.match(review.task, /export inventory/);
});

test('Gap counts cover records once and duplicate names prompt a full ID check', () => {
  const draft = suggest([clean, incomplete, {...clean, gaps: ['one', 'two']}], {}, fields, '', english);
  assert.equal(draft.mode, 'workbook');
  assert.equal(draft.reasons[0], 'Records with gaps · 2 / 3');
  assert.equal(draft.reasons[1], 'Records with unavailable files · 1');
  assert.match(draft.task, /full candidate ID/);
  assert.doesNotMatch(JSON.stringify(draft), /Private sample|specific_detail|file_name/);
});

test('Explicit sender choice takes precedence, regardless of recorded verdicts', () => {
  const rows = [{...clean, refold_status: 'fail', screen_status: 'untested', suggested: true}];
  assert.equal(suggest(rows, {}, fields, '', english).mode, 'reference');
  assert.equal(suggest(rows, {}, fields, 'workbook', english).mode, 'workbook');
  const info = suggest([incomplete], {}, fields, 'reference', english);
  assert.equal(info.mode, 'reference');
  assert.equal(info.notes, '');
  assert.match(info.task, /known gaps/);
  assert.doesNotMatch(info.task, /Review notes/);
});

test('Both languages fit the task input and use the literal workbook heading', () => {
  for (const translate of [english, french]) {
    for (const [rows, runs] of [[[clean], {}], [[clean, incomplete], {a: {missing: ['one']}}]]) {
      for (const mode of ['workbook', 'reference']) {
        const draft = suggest(rows, runs, fields, mode, translate);
        assert.ok(draft.task.length > 0 && draft.task.length <= 400);
        assert.equal(draft.task.includes('Review notes'), mode === 'workbook');
        assert.match(draft.task, /Start-Here\.html/);
      }
    }
  }
});

test('Acquired handoff lists proposed coding inserts and cloning plans only for eligible components', () => {
  const row = {
    candidate_id: 'candidate-1', run_id: 'run-1', selectable: true,
    components: [
      {role: 'designed', chain: 'B', synthesis_method: 'Recombinant (E. coli pET)',
        aa_seq_tagged: 'MGSSHHHHHHSSGENLYFQGAC',
        coding_sequence_file: 'coding/B.fasta', coding_genbank_file: 'coding/B.gb',
        cloning_plan_file: 'coding/B-cloning-plan.json'},
      {role: 'designed', chain: 'C', synthesis_method: 'SPPS'},
    ],
  };
  const data = acquired({runs: ['run-1'], run_files: {'run-1': {name: 'Run 1'}}, candidates: [row]}, [row]);
  const count = kind => data.inventory.find(item => item.kinds.includes(kind))?.expected ?? 0;
  assert.equal(count('proposed_coding_insert_fasta'), 1);
  assert.equal(count('proposed_coding_insert_genbank'), 1);
  assert.equal(count('proposed_cloning_plan'), 1);
  assert.equal(count('proposed_synthesis_request_draft'), 1);
  assert.equal(data.inventory.find(item => item.kinds.includes('proposed_synthesis_request_draft')).name,
    'Synthesis-Request-Draft.csv');
  assert.match(data.fields['project-gene-synthesis'], /On successful export/);
  assert.match(data.fields['project-gene-synthesis'], /synthesis request draft covering eligible inserts/);
  assert.match(data.fields['project-gene-synthesis'], /Excluded DNA motifs can prevent export/);
  assert.match(data.fields['project-gene-synthesis'], /saved-run route and His6-TEV tag may still be E\. coli pET/);
  assert.match(data.fields['project-gene-synthesis'], /Confirm the expression system, vector, assembly method, and vendor order/);
  assert.match(data.fields['project-host'], /ZIP selector changes the codon usage profile only/);
});

test('Acquired project data counts all reviewed run files but only shortlisted candidate files', () => {
  const chosen = {candidate_id: 'selected', run_id: 'run-1', selectable: true, target: 'Target one',
    available_inputs: ['run-1/input.cif'], components: []};
  const omitted = {candidate_id: 'omitted', run_id: 'run-2', selectable: true, target: 'Target two',
    available_inputs: ['run-2/input.cif'], components: [{role: 'designed', coding_sequence_file: 'coding/omitted.fasta',
      coding_genbank_file: 'coding/omitted.gb', cloning_plan_file: 'coding/omitted.json', aa_seq_tagged: 'MG'}]};
  const result = {
    runs: ['run-1', 'run-2'], candidates: [chosen, omitted],
    run_files: {
      'run-1': {name: 'Selected run', available: ['conditioning_input', 'run_provenance']},
      'run-2': {name: 'Omitted run', available: ['conditioning_input', 'run_provenance']},
    },
  };
  const data = acquired(result, [chosen]);
  const count = kind => data.inventory.find(item => item.kinds.includes(kind))?.expected ?? 0;
  assert.equal(data.fields['project-name'], 'Selected run + 1 saved runs');
  assert.match(data.fields['project-goal'], /Selected run/);
  assert.match(data.fields['project-goal'], /Omitted run/);
  assert.match(data.fields['project-goal'], /Target one/);
  assert.doesNotMatch(data.fields['project-goal'], /Target two/);
  assert.equal(data.fields['project-designs'], 1);
  assert.equal(count('run_provenance'), 2);
  assert.equal(count('conditioning_input'), 2);
  assert.equal(count('generated_design'), 1);
  assert.equal(count('proposed_coding_insert_fasta'), 0);
  assert.equal(count('proposed_synthesis_request_draft'), 0);
});

test('Peptide-only acquired data does not claim proposed coding inserts', () => {
  const row = {candidate_id: 'peptide', run_id: 'run-1', selectable: true,
    components: [{role: 'designed', chain: 'B', synthesis_method: 'SPPS'}]};
  const data = acquired({runs: ['run-1'], candidates: [row]}, [row]);
  assert.match(data.fields['project-gene-synthesis'], /No proposed coding DNA insert or synthesis request draft is available/);
  assert.doesNotMatch(data.fields['project-gene-synthesis'], /ZIP includes proposed coding DNA/);
  for (const kind of ['proposed_coding_insert_fasta', 'proposed_coding_insert_genbank',
    'proposed_cloning_plan', 'proposed_synthesis_request_draft']) {
    assert.equal(data.inventory.find(item => item.kinds.includes(kind)), undefined);
  }
});

test('Excluded DNA sites are normalized and deduplicated before export', () => {
  assert.deepEqual(parsedCodingSites(''), {sites: [], error: ''});
  assert.deepEqual(parsedCodingSites(' gaattc, GGTCTC\ngaattc '),
    {sites: ['GAATTC', 'GGTCTC'], error: ''});
  assert.deepEqual(parsedCodingSites('ACGT'.repeat(5)),
    {sites: ['ACGT'.repeat(5)], error: ''});
});

test('Excluded DNA site validation rejects malformed motifs and more than 12 unique sites', () => {
  for (const value of ['AAA', 'ACGT'.repeat(6), 'GAATTC;GGTCTC', 'ACGN', 'ACGT/TTAA']) {
    assert.match(parseCodingExcludedSites(value).error, /Use 4–20 A\/C\/G\/T bases/);
  }
  const thirteen = Array.from({length: 13}, (_, index) => 'ACGT' + 'ACGT'[index % 4] + 'ACGT'[Math.floor(index / 4)]);
  assert.match(parseCodingExcludedSites(thirteen.join(',')).error, /no more than 12 unique/);
  assert.equal(parseCodingExcludedSites(thirteen.slice(0, 12).join(' ')).error, '');
});

test('Coding checks stay bound to the runs, revision, shortlist, host and motifs', () => {
  const current = {runs: ['run-b', 'run-a'], archive_revision: 'revision-1',
    candidates: ['candidate-b', 'candidate-a'], coding_host: 'ecoli', coding_excluded_sites: ['GAATTC']};
  const result = {archive_revision: 'revision-1', coding_host: 'ecoli', coding_excluded_sites: ['GAATTC'],
    components: [{candidate_id: 'candidate-a', component_id: 'B', status: 'ready'}],
    eligible_count: 1, ready_count: 1, blocked_count: 0};
  const checked = {key: codingPreflightKey(current), result};
  assert.equal(codingPreflightState(checked, current).ready, true);
  assert.equal(codingPreflightState(checked, {...current, runs: ['run-a', 'run-b']}).ready, true);
  assert.equal(codingPreflightState(checked, {...current, candidates: ['candidate-a', 'candidate-b']}).ready, true);
  for (const changed of [
    {...current, runs: ['run-a']}, {...current, archive_revision: 'revision-2'},
    {...current, candidates: ['candidate-a']}, {...current, coding_host: 'cho'},
    {...current, coding_excluded_sites: ['GGTCTC']},
  ]) {
    assert.equal(codingPreflightState(checked, changed).ready, false);
    assert.equal(codingPreflightState(checked, changed).current, false);
  }
  assert.equal(codingPreflightState({...checked, result: {...result, coding_host: 'yeast'}}, current).current, false);
  assert.equal(codingPreflightState({...checked, result: {...result, components: [], eligible_count: 1}}, current).current, false);
});

test('A blocked coding insert prevents export; a checked peptide-only shortlist does not', () => {
  const request = {runs: ['run'], archive_revision: 'revision', candidates: ['candidate'],
    coding_host: 'yeast', coding_excluded_sites: []};
  const blocked = {archive_revision: 'revision', coding_host: 'yeast', coding_excluded_sites: [],
    components: [{candidate_id: 'candidate', component_id: 'B', status: 'infeasible'}],
    eligible_count: 1, ready_count: 0, blocked_count: 1};
  assert.equal(codingPreflightState({key: codingPreflightKey(request), result: blocked}, request).current, true);
  assert.equal(codingPreflightState({key: codingPreflightKey(request), result: blocked}, request).ready, false);
  const invalid = {...blocked, components: [{candidate_id: 'candidate', component_id: 'B', status: 'invalid_construct'}]};
  assert.equal(codingPreflightState({key: codingPreflightKey(request), result: invalid}, request).ready, false);
  const peptideOnly = {...blocked, components: [], eligible_count: 0, blocked_count: 0};
  assert.equal(codingPreflightState({key: codingPreflightKey(request), result: peptideOnly}, request).ready, true);
  const wrongCandidate = {...blocked, components: [{candidate_id: 'other', component_id: 'B', status: 'ready'}],
    ready_count: 1, blocked_count: 0};
  assert.equal(codingPreflightState({key: codingPreflightKey(request), result: wrongCandidate}, request).current, false);
});
