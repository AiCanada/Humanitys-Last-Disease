// Exercise the script embedded in the offline document with real File and Web Crypto APIs.
import assert from 'node:assert/strict';
import {createHash, webcrypto} from 'node:crypto';
import {readFileSync} from 'node:fs';
import test from 'node:test';
import {runInNewContext} from 'node:vm';

const script = readFileSync(new URL('./handoff-guide.js', import.meta.url), 'utf8');
const digest = bytes => createHash('sha256').update(bytes).digest('hex');
const guide = 'Start-Here.html';
const manifest = 'artifacts.csv';
const payload = 'evidence/record.csv';
const prefix = 'path,run_id,candidate_id,kind,status,blocker,source,original_sha256,original_digest_basis,archived_sha256,exported_sha256,size\n'
  + payload + ',,,recorded_metrics,available,,,,,,' + digest('abcdefghij') + ',10\n'
  + ',r,c,research_trace,missing,known_gap,,,,,,\n';
const csv = prefix + guide + ',,,recipient_guide,available,,,,,,' + digest(script) + ',' + Buffer.byteLength(script) + '\n';
const files = {[guide]: script, [manifest]: csv, [payload]: 'abcdefghij'};

class LocalFile extends File {
  get webkitRelativePath() { return 'folder/' + this.name; }
}

function element() {
  return {
    dataset: {}, value: '', children: [], hidden: true, checked: false,
    addEventListener(name, fn) { this[name] = fn; },
    replaceChildren() { this.children = []; },
    append(child) { this.children.push(child); },
    get childElementCount() { return this.children.length; },
    focus() {}, select() {}, scrollIntoView() {},
  };
}

function openGuide(lang = 'en', crypto = webcrypto, sections = []) {
  const nodes = new Map();
  const get = id => {
    if (!nodes.has(id)) nodes.set(id, element());
    return nodes.get(id);
  };
  const records = ['Été', 'Été'].map((textContent, i) => ({
    dataset: {run: 'run-' + i, gaps: String(i)}, querySelector: () => ({textContent})
  }));
  const document = {
    documentElement: {lang}, getElementById: get, createElement: element,
    querySelector: () => get('index-link'),
    querySelectorAll: selector => selector === '.record' ? records : selector === '#column-list section' ? sections : [],
  };
  get('revision').textContent = 'test-revision';
  get('fallback').hidden = false;
  get('folder').webkitdirectory = true;
  get('inventory').dataset = {guide, prefix: digest(prefix), prefixSize: String(prefix.length), block: '4'};
  get('inventory').children = [{dataset: {path: payload, size: '10', hashes: ['abcd','efgh','ij'].map(digest).join(' ')}}];
  const window = {crypto, File: LocalFile, location: {hash: ''}, addEventListener() {}};
  runInNewContext(script, {document, window, ...window, TextDecoder});
  async function check(entries) {
    const input = get('folder');
    input.files = Object.entries(entries).map(([name, content]) => new LocalFile([content], name));
    await input.change();
    assert.equal(input.disabled, false);
    return get('result').dataset.state;
  }
  return {get, check, records};
}

test('column lookup matches either language and Excel addresses without changing record filters', () => {
  const entry = (address, caption, requested) => ({
    children: [address, caption].map(textContent => ({textContent})),
    querySelector: () => requested,
  });
  const review = entry('Review!L1', 'Notes de révision (Review notes)', true);
  const other = entry('Assay Results!L1', 'Conditions expérimentales (Experimental conditions)', false);
  const sections = [review, other].map(row => ({
    querySelector: () => ({textContent: row.children[0].textContent.split('!')[0]}),
    querySelectorAll: () => [row],
  }));
  const {get, records} = openGuide('fr-CA', webcrypto, sections);
  get('search').value = 'run-0';
  get('search').input();
  get('index-link').click();
  assert.equal(get('columns').open, true);
  for (const query of ['NOTES revision', 'review notes', 'Review!L2', "'Review'!$L$42"]) {
    get('column-search').value = query;
    get('column-search').input();
    assert.equal(get('column-count').textContent, '1 / 2');
    assert.equal(review.hidden, false);
    assert.equal(other.hidden, true);
  }
  get('column-search').value = 'L42';
  get('column-search').input();
  assert.equal(get('column-count').textContent, '2 / 2');
  get('column-required').checked = true;
  get('column-required').change();
  assert.equal(get('column-count').textContent, '1 / 2');
  get('column-search').value = 'conditions';
  get('column-search').input();
  assert.equal(get('column-count').textContent, 'Aucun résultat');
  get('column-reset').click();
  assert.equal(get('column-count').textContent, '2 / 2');
  assert.deepEqual(records.map(record => record.hidden), [false, true]);
});

test('offline verification distinguishes known gaps, missing files, extras and a wrong folder', async () => {
  const {check, get} = openGuide();
  assert.equal(await check(files), 'ok');
  assert.equal(await check({...files, 'unrelated.txt': 'extra'}), 'warning');
  assert.doesNotMatch(get('result').textContent, /unrelated/);
  assert.equal(await check({[guide]: script, [manifest]: csv}), 'error');
  const problem = get('problems').children[0];
  assert.match(problem.textContent, /record\.csv.*Missing/);
  problem.children[0].click();
  assert.match(get('draft').value, /record\.csv.*Missing\nArchive revision test-revision/);
  assert.equal(await check({['nested/' + guide]: script}), 'error');
  assert.equal(await check(files), 'ok');
  assert.equal(get('problems').childElementCount, 0);
  assert.doesNotMatch(get('draft').value, /record\.csv/);
});

test('size, first and final blocks, manifest bytes and the guide must agree', async () => {
  const {check, get} = openGuide('fr-CA');
  for (const [key, value] of [[payload,'abcdefghi'], [payload,'Abcdefghij'], [payload,'abcdefghiJ'],
    [manifest, csv.replace('known_gap','wrong_gap')], [manifest, csv + '\n'],
    [manifest, csv.replace('recipient_guide','different_guide')], [guide, script.slice(1) + '!']]) {
    assert.equal(await check({...files, [key]: value}), 'error');
    assert.ok(get('problems').children[0].textContent.startsWith(key));
    assert.match(get('result').textContent, /Échec/);
  }
  assert.equal(await check(files), 'ok');
  assert.match(get('result').textContent, /3 fichiers/);
});

test('without Web Crypto the shortlist remains searchable and manual checking remains visible', () => {
  const {get, records} = openGuide('fr-CA', null);
  assert.equal(get('verify').hidden, true);
  assert.equal(get('fallback').hidden, false);
  assert.equal(get('filters').hidden, false);
  get('search').value = 'ETE run-0';
  get('search').input();
  assert.deepEqual(records.map(row => row.hidden), [false,true]);
  get('gaps').checked = true;
  get('gaps').change();
  assert.equal(get('found').textContent, 'Aucun résultat');
  get('reset').click();
  assert.equal(get('found').textContent, '2 / 2');
});

const response = {document: {getElementById: () => null}};
runInNewContext(readFileSync(new URL('./handoff-response.js', import.meta.url), 'utf8'), response);
const checkSheet = response.checkResponseSheet;
const english = value => value;
const cellRow = (...values) => new Map(values.map((value, i) => [String.fromCharCode(65 + i), value]));
const columns = ['Candidate ID', 'Component ID', 'Notes'];
const sheet = {
  headers: columns, ids: [['a','first'],['a','second'],['b','first']], required: {C: 'Notes'}, except: {1:['C']},
};
const filledRows = () => new Map([
  [1, cellRow(...columns)], [2, cellRow('b','first','0')], [3, cellRow('a','second')], [4, cellRow('a','first','Done')],
]);

test('French return check shows the translated caption beside the unchanged Excel heading', () => {
  const french = (en, fr) => fr;
  const spec = {...sheet, field_labels: {Notes: 'Commentaires'}};
  const rows = filledRows();
  rows.get(4).set('C', '');
  const result = checkSheet('Constructs', spec, rows, french);
  assert.equal(result.errors[0], 'Constructs!C4 · Commentaires (Notes) · Valeur manquante · a / first');
  rows.get(1).set('C', 'Commentaires');
  assert.match(checkSheet('Constructs', spec, rows, french).errors[0], /Rétablissez les titres/);
});

test('return check follows sorted component IDs, counts zero and skips only originally locked entries', () => {
  const rows = filledRows();
  const ok = checkSheet('Constructs', sheet, rows, english);
  assert.equal(ok.total, 2);
  assert.equal(ok.filled, 2);
  assert.equal(ok.errors.length, 0);
  for (const blank of ['', ' \t', null, undefined]) {
    rows.get(4).set('C', blank);
    const err = checkSheet('Constructs', sheet, rows, english);
    assert.equal(err.filled, 1);
    assert.equal(err.errors.length, 1);
    assert.match(err.errors[0], /Constructs!C4.*Notes.*a \/ first/);
  }
});

test('return check identifies duplicate, changed and missing IDs and modified headers', () => {
  const rows = filledRows();
  rows.set(4,cellRow('b','first','Unexpected duplicate'));
  let check = checkSheet('Constructs', sheet, rows, english);
  assert.match(check.errors.join('\n'), /A4:B4.*Duplicate ID/);
  assert.match(check.errors.join('\n'), /Missing ID.*a \/ first/);
  assert.equal(check.filled,1);
  rows.set(4,cellRow('a','changed','Done'));
  check = checkSheet('Constructs', sheet, rows, english);
  assert.match(check.errors[0], /A4:B4.*changed/);
  rows.get(1).set('C','New header');
  check = checkSheet('Constructs', sheet, rows, english);
  assert.match(check.errors[0], /column headings/);
  assert.equal(check.filled,0);
});
