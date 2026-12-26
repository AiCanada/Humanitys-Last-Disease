// Sender suggestions use the current shortlist and the workbook's own field catalog.
import assert from 'node:assert/strict';
import {webcrypto} from 'node:crypto';
import {readFileSync} from 'node:fs';
import test from 'node:test';
import {runInNewContext} from 'node:vm';
import {documentFixture, fixtureChecksum, fixtureZip} from './smoke-zip.mjs';

const source = path => readFileSync(new URL(path, import.meta.url), 'utf8');
const context = {window: {}, TextDecoder, TextEncoder, crypto: webcrypto};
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

const receipt = {
  manifest: 1, laboratory_workbook: 1, package_guide: 1, recipient_guide: 1, submission_note: 1,
  handoff_summary: 1, full_run_generation_report: 1, candidate_index: 1, component_index: 1,
  evidence_status: 1, recorded_metrics: 2, experimental_records: 1,
};
const readReceipt = (data, counts = receipt) => context.handoffReceipt(new Blob([data]), JSON.stringify(counts));

test('the project folder check never combines names from two folders or accepts ambiguous paths', () => {
  const names = (...paths) => [...context.handoffFileNames(paths.map(webkitRelativePath => ({webkitRelativePath})))];
  assert.deepEqual(names('project/index.csv', 'project/structures/File.cif', 'project/nested/other.csv'),
    ['index.csv', 'structures/*.cif']);
  for (const path of ['another/index.csv', 'project/index.csv', 'project/../index.csv', '/index.csv',
    'project//index.csv', 'project/structures/../../index.csv', 'index.csv']) {
    assert.deepEqual(names('project/index.csv', path), []);
  }
});

test('the project receipt needs complete document counts matching the ZIP that arrived', async () => {
  const files = documentFixture();
  const {bytes} = fixtureZip(files);
  assert.deepEqual({...await readReceipt(bytes)}, receipt);
  for (const wrong of [null, {}, {manifest: 1}, {...receipt, extra: 1}, {...receipt, recorded_metrics: 1},
    {...receipt, laboratory_workbook: 0, extra: 1}, {...receipt, extra: -1}, {...receipt, extra: 2**55}]) {
    assert.equal(await readReceipt(bytes, wrong), null);
  }
  assert.equal(await context.handoffReceipt(new Blob([bytes]), '{'), null);
  assert.equal(await readReceipt(bytes.subarray(0,-1)), null);
  assert.equal(await readReceipt(bytes.subarray(0,17)), null);
  delete files['Lab-Submission.xlsx'];
  assert.equal(await readReceipt(fixtureZip({...files,'umlaut.txt':'test'}).bytes), null);
  const damaged = Buffer.from(bytes);
  damaged[damaged.readUInt32LE(damaged.length - 6)] = 0;
  assert.equal(await readReceipt(damaged), null);
});

test('the ZIP inventory rejects repeated names, aliases, missing payloads and spanned files', async () => {
  const {bytes} = fixtureZip({...documentFixture(), 'extra.txt': 'different'});
  const extra = {...receipt, other: 1};
  const start = bytes.readUInt32LE(bytes.length - 6);
  for (const alias of ['README.md', '../xx.txt', 'a//xx.txt', 'a/./x.txt']) {
    const changed = Buffer.from(bytes);
    changed.write(alias, changed.lastIndexOf('extra.txt'));
    assert.equal(await readReceipt(changed, extra), null, alias);
  }
  for (const [at, value] of [[start + 34, 1], [start + 42, start], [start + 8, 0x40]]) {
    const changed = Buffer.from(bytes);
    changed.writeUInt32LE(value, at);
    assert.equal(await readReceipt(changed, extra), null);
  }
});

test('ZIP64 directory counts, locator, length and record must agree with the normal footer', async () => {
  const {bytes} = fixtureZip(documentFixture(), true);
  const footer = bytes.subarray(-22);
  const extension = Buffer.alloc(76);
  extension.writeUInt32LE(0x06064b50);
  extension.writeBigUInt64LE(44n, 4);
  extension.writeUInt16LE(45, 12);
  extension.writeUInt16LE(45, 14);
  extension.writeBigUInt64LE(BigInt(footer.readUInt16LE(8)), 24);
  extension.writeBigUInt64LE(BigInt(footer.readUInt16LE(10)), 32);
  extension.writeBigUInt64LE(BigInt(footer.readUInt32LE(12)), 40);
  extension.writeBigUInt64LE(BigInt(footer.readUInt32LE(16)), 48);
  extension.writeUInt32LE(0x07064b50, 56);
  extension.writeBigUInt64LE(BigInt(bytes.length - 22), 64);
  extension.writeUInt32LE(1, 72);
  const wide = Buffer.concat([bytes.subarray(0, -22), extension, footer]);
  assert.deepEqual({...await readReceipt(wide)}, receipt);
  for (const at of [0, 4, 16, 20, 24, 32, 40, 48, 56, 60, 64, 72, 88, 92]) {
    const changed = Buffer.from(wide);
    changed[bytes.length - 22 + at] ^= 1;
    assert.equal(await readReceipt(changed), null, 'ZIP64 offset ' + at);
  }
});

test('large central directories and optional file categories retain exact counts', async () => {
  const counts = {...receipt, other_verified_artifacts: 5100};
  const files = documentFixture();
  for (let i = 0; i < counts.other_verified_artifacts; i++) files['optional/record-' + i] = '';
  const {bytes} = fixtureZip(files);
  assert.deepEqual({...await readReceipt(bytes, counts)}, counts);
});

test('transfer verification covers the receipt, cover offsets and every block and stops when cancelled', async () => {
  const inventory = JSON.stringify(receipt), cover = '1,2,1';
  const block = 4 * 1024 * 1024;
  const bytes = Buffer.alloc(block * 2 + 1, 31);
  const digest = fixtureChecksum(bytes, inventory, cover);
  const verify = context.handoffTransferMatches;
  const zip = new Blob([bytes]);
  assert.equal(await verify(zip, inventory, cover, digest), true);
  assert.equal(await verify(zip, inventory, cover, ''), false);
  assert.equal(await verify(zip, inventory, '1,2,2', digest), false);
  assert.equal(await verify(zip, inventory.replace('manifest', 'other'), cover, digest), false);
  for (const at of [0, block, 2 * block]) {
    bytes[at] ^= 1;
    assert.equal(await verify(new Blob([bytes]), inventory, cover, digest), false);
    bytes[at] ^= 1;
  }
  const controller = new AbortController();
  const ranges = [];
  const cancelled = {size: zip.size, slice(start, end) {
    ranges.push([start, end]);
    controller.abort();
    return zip.slice(start, end);
  }};
  assert.equal(await verify(cancelled, inventory, cover, digest, controller.signal), false);
  assert.deepEqual(ranges, [[0, block]]);
});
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
