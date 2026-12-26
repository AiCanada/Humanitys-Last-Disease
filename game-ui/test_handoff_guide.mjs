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

function openGuide(lang = 'en', crypto = webcrypto, sections = [], paths = [payload]) {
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
  get('inventory').children = paths.map(path => ({
    dataset: {path, size: '10', hashes: ['abcd','efgh','ij'].map(digest).join(' ')},
  }));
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
  get('column-search').value = "'Assay Results'!$L$42";
  get('column-search').input();
  assert.equal(review.hidden, true);
  assert.equal(other.hidden, false);
  for (const query of ['view!L42', 'Results!L2']) {
    get('column-search').value = query;
    get('column-search').input();
    assert.equal(get('column-count').textContent, 'Aucun résultat');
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

test('column search distinguishes A from AA and AB on wide worksheets', () => {
  const items = ['A','AA','AB'].map(letter => ({
    children: [{textContent: 'Review!' + letter + '1'}, {textContent: 'Status'}],
    querySelector: () => null,
  }));
  const {get} = openGuide('en', webcrypto, [{
    querySelector: () => ({textContent: 'Review'}), querySelectorAll: () => items,
  }]);
  for (const [query, expected] of [['A1', 0], ["'Review'!$A$42", 0], ['review!AA2', 1], ['AB51', 2]]) {
    get('column-search').value = query;
    get('column-search').input();
    assert.deepEqual(items.map(row => !row.hidden), items.map((_, i) => i === expected), query);
  }
});

test('folder verification does not merge two roots with complementary files', async () => {
  const {get} = openGuide();
  const picker = get('folder');
  picker.files = Object.entries(files).map(([name, content]) => {
    const file = new File([content], name);
    Object.defineProperty(file, 'webkitRelativePath', {value: (name === payload ? 'two/' : 'one/') + name});
    return file;
  });
  await picker.change();
  assert.equal(get('result').dataset.state, 'error');
  assert.match(get('result').textContent, /Cannot identify/);
});

test('folder checks limit concurrent reads and show failures in inventory order', async () => {
  let running = 0, peak = 0;
  const crypto = {subtle: {async digest(algorithm, data) {
    peak = Math.max(peak, ++running);
    await new Promise(resolve => setTimeout(resolve, new Uint8Array(data)[0] === 88 ? 20 : 1));
    running--;
    return webcrypto.subtle.digest(algorithm, data);
  }}};
  const paths = Array.from({length: 12}, (_, i) => 'record-' + i);
  const {check, get} = openGuide('en', crypto, [], paths);
  const entries = Object.fromEntries(paths.map(path => [path, files[payload]]));
  entries[paths[0]] = 'Xbcdefghij';
  entries[paths[2]] = 'short';
  delete entries[paths[7]];
  assert.equal(await check({[guide]: script, [manifest]: csv, ...entries}), 'error');
  assert.equal(peak, 4);
  assert.equal(running, 0);
  assert.deepEqual(get('problems').children.map(item => item.textContent.split(' ')[0]), [paths[0], paths[2], paths[7]]);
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

const response = {document: {getElementById: () => null, createElement: element}};
runInNewContext(readFileSync(new URL('./handoff-response.js', import.meta.url), 'utf8'), response);
const checkSheet = response.checkResponseSheet;
const english = value => value;

function reviewFixture({manual = false, french = false, extras = true} = {}) {
  const nodes = new Map();
  function get(id) {
    if (!extras && id === 'extras-checked') return null;
    if (!nodes.has(id)) nodes.set(id, element());
    return nodes.get(id);
  }
  get('verify').hidden = manual;
  const folder = response.responseReview(get, french ? (en, fr) => fr : english, file => file.data);
  async function check(data = {errors: [], filled: 3, total: 3, identity: true}) {
    get('response-file').files = [{name: 'example.xlsx', data}];
    await get('response-file').change();
    return get('response-result').dataset.state;
  }
  function confirm() {
    get('extras-checked').checked = true;
    get('extras-checked').change();
    return get('response-result').dataset.state;
  }
  return {folder, check, get, confirm};
}

test('only successful automatic verification can complete the overall review, in either order', async () => {
  const {folder, check, get, confirm} = reviewFixture();
  assert.equal(await check(), 'warning');
  assert.equal(confirm(), 'warning');
  folder('busy');
  folder('ok');
  assert.match(get('response-result').textContent, /Ready for your final review/);
  assert.equal(await check(), 'warning');
  assert.equal(get('extras-checked').checked, false);
  assert.equal(confirm(), 'ok');
  for (const state of ['warning', 'error']) {
    folder('busy');
    assert.equal(get('extras-checked').checked, false);
    assert.equal(get('response-name').textContent, '');
    folder(state);
    assert.equal(await check(), 'warning');
    assert.equal(confirm(), 'warning');
  }
  const manual = reviewFixture({manual: true, french: true, extras: false});
  assert.equal(await manual.check(), 'warning');
  assert.match(manual.get('response-result').textContent, /vérification manuelle/);
  const automatic = reviewFixture({french: true, extras: false});
  automatic.folder('busy');
  automatic.folder('ok');
  assert.equal(await automatic.check(), 'ok');
  assert.match(automatic.get('response-result').textContent, /dernière lecture/);
});

test('replacing the folder during an outstanding workbook read discards its result', async () => {
  const {folder, check, get} = reviewFixture({extras: false});
  folder('busy');
  folder('ok');
  let resolve;
  const pending = check(new Promise(done => { resolve = done; }));
  folder('busy');
  folder('ok');
  resolve({errors: [], filled: 1, total: 1, identity: true});
  assert.equal(await pending, 'unchecked');
  assert.equal(get('response-name').textContent, '');
  assert.equal(await check(), 'ok');
});

test('large workbooks keep every error accessible and clear old pages when replaced', async () => {
  const {folder, check, get} = reviewFixture({extras: false});
  folder('ok');
  const errors = Array.from({length: 15001}, (_, i) => 'error ' + i);
  assert.equal(await check({errors, filled: 1, total: 15002, identity: false}), 'error');
  assert.match(get('check-identity').textContent, /Check IDs/);
  assert.equal(get('check-fields').textContent, '1 / 15002');
  const shown = [];
  do {
    get('response-errors').children.forEach(item => shown.push(item.textContent));
    assert.ok(get('response-errors').children.length <= 50);
    if (get('response-next').disabled) break;
    get('response-next').click();
  } while (shown.length <= errors.length);
  assert.deepEqual(shown, errors);
  get('response-prev').click();
  assert.equal(get('response-page').textContent, '14951–15000 / 15001');
  assert.equal(await check(), 'ok');
  assert.equal(get('response-errors').children.length, 0);
  assert.equal(get('response-pages').hidden, true);
});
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

test('wide workbook checks use Excel column names and still flag a changed heading after Z', () => {
  const headers = Array.from({length: 703}, (_, n) => 'Field ' + n);
  const row = new Map();
  for (const prefix of ['', ...'ABCDEFGHIJKLMNOPQRSTUVWXYZ']) {
    for (const suffix of 'ABCDEFGHIJKLMNOPQRSTUVWXYZ') row.set(prefix + suffix, headers[row.size]);
  }
  row.set('AAA', headers[702]);
  const spec = {headers, ids: [['one']], required: {AW: 'Notes'}, except: {}};
  const rows = new Map([[1,row],[2,new Map([['A','one'], ['AW','recorded']])]]);
  const checked = () => checkSheet('Review', spec, rows, english);
  assert.equal(checked().identity, true);
  assert.equal(checked().filled, 1);
  for (const address of ['Z','AA','AO','AW','AZ','ZZ','AAA']) {
    const saved = row.get(address);
    row.set(address, 'changed');
    assert.equal(checked().identity, false, address);
    row.set(address, saved);
  }
});

test('ambiguous original IDs and invisible-only responses cannot give a clean result', () => {
  const rows = filledRows();
  const duplicate = {...sheet, ids: [...sheet.ids, sheet.ids[0]], required: {}, except: {}};
  const invalid = checkSheet('Constructs', duplicate, rows, english);
  assert.equal(invalid.identity, false);
  assert.match(invalid.errors.join(' '), /Duplicate ID/);
  rows.get(4).set('C', ' \u200b\u200c\u2060\ufeff');
  const incomplete = checkSheet('Constructs', sheet, rows, english);
  assert.equal(incomplete.filled, 1);
  assert.match(incomplete.errors[0], /C4.*Missing entry/);
});
