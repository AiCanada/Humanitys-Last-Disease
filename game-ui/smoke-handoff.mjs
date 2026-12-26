// Exercise the recipient's actual offline XLSX reader in a disposable browser.
// Fixtures stay in memory and contain no project data. The server serves only the guide.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {once} from 'node:events';
import {readFileSync} from 'node:fs';
import {createServer} from 'node:http';
import {withTestPage} from './smoke-page.mjs';
import {fixtureZip} from './smoke-zip.mjs';

const binary = process.argv[2];
assert.ok(binary, 'Usage: node game-ui/smoke-handoff.mjs <browser executable>');
const columns = [...'ABCDEFGHIJKLMNOPQRSTUVWXYZ','AA','AB'];
const headers = columns.map(letter => 'Column ' + letter);
const spec = {
  start: {'Request ID': 'desk', 'Archive revision': 'original'},
  sheets: {
    Candidates: {ids: [['one','item']], headers: ['ID','Record'], required: {}, except: {}},
    Review: {ids: [['one']], headers, required: {AB: 'Column AB'}, except: {}},
  },
};
const script = ['./handoff-guide.js','./handoff-response.js'].map(path =>
  readFileSync(new URL(path, import.meta.url), 'utf8').replaceAll('\r\n', '\n')).join('\n');
const digest = createHash('sha256').update(script).digest('base64');
const sha = data => createHash('sha256').update(data).digest('hex');
const prefix = 'path,run_id,candidate_id,kind,status,blocker,source,original_sha256,original_digest_basis,archived_sha256,exported_sha256,size\n' +
  'test.txt,,,document,available,,,,,,' + sha('sample') + ',6\n';
const elements = ['response-picker','response-name','response-errors','response-prev','response-next','response-page',
  'response-pages','response-fallback','check-status','check-identity','check-fields','check-package',
  'found','filters','reset','revision','message','general','fallback','result','problems'];
const page = '<!doctype html><html lang="en"><meta charset="utf-8"><title>Offline document test</title>' +
  '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; img-src data:; script-src \'sha256-' + digest + '\'">' +
  '<link rel="icon" href="data:,">' +
  '<input id="search"><input id="gaps" type="checkbox"><textarea id="draft"></textarea>' +
  '<div id="verify" hidden><input id="folder" type="file" multiple webkitdirectory></div>' +
  '<div hidden id="inventory" data-guide="Start-Here.html" data-prefix="' + sha(prefix) +
  '" data-prefix-size="' + Buffer.byteLength(prefix) + '" data-block="4194304">' +
  '<i data-path="test.txt" data-size="6" data-hashes="' + sha('sample') + '"></i></div>' +
  '<div id="response" data-spec=\'' + JSON.stringify(spec) + '\'>' +
  '<input type="file" id="response-file"><output id="response-result"></output>' +
  elements.map(id => '<div id="' + id + '"></div>').join('') + '</div><script>' + script + '</script></html>';
const original = {
  'Start-Here.html': page, 'test.txt': 'sample',
  'artifacts.csv': prefix + 'Start-Here.html,,,recipient_guide,available,,,,,,' + sha(page) + ',' + Buffer.byteLength(page) + '\n',
};

const main = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main';
const relations = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships';
const packageNS = 'http://schemas.openxmlformats.org/package/2006/relationships';
const inline = (address, text) => '<c r="' + address + '" t="inlineStr"><is><t>' + text + '</t></is></c>';
const row = (n, ...cells) => '<row r="' + n + '">' + cells.join('') + '</row>';
const sheet = (...rows) => '<worksheet xmlns="' + main + '"><sheetData>' + rows.join('') + '</sheetData></worksheet>';
const link = (id, target, type = 'worksheet') => '<Relationship Id="' + id + '" Type="' + relations +
  '/' + type + '" Target="' + target + '"/>';
const sheets = ['Start Here', 'Candidates', 'Review'];
const rel = 'xl/_rels/workbook.xml.rels', start = 'xl/worksheets/sheet1.xml', review = 'xl/worksheets/sheet3.xml';
const answer = '<c r="AB2" t="s"><v>0</v></c>';
const files = {
  'xl/workbook.xml': '<workbook xmlns="' + main + '" xmlns:r="' + relations + '"><sheets>' +
    sheets.map((name, i) => '<sheet name="' + name + '" sheetId="' + (i+1) + '" r:id="id' + i + '"/>').join('') +
    '</sheets></workbook>',
  [rel]: '<Relationships xmlns="' + packageNS + '">' +
    sheets.map((_, i) => link('id' + i, 'worksheets/sheet' + (i+1) + '.xml')).join('') +
    link('words', 'sharedStrings.xml', 'sharedStrings') + '</Relationships>',
  'xl/sharedStrings.xml': '<sst xmlns="' + main + '"><si><r><t>Good</t></r><r><t> entry</t></r></si></sst>',
  [start]: sheet(row(1, inline('A1','Request ID'), inline('B1','desk')),
    row(2, inline('A2','Archive revision'), inline('B2','original')), row(3,inline('A3','one'))),
  'xl/worksheets/sheet2.xml': sheet(row(1,inline('A1','ID'),inline('B1','Record')),
    row(2,inline('A2','one'),inline('B2','item'))),
  [review]: sheet(row(1,...columns.map((c,i) => inline(c+'1',headers[i]))),row(2,inline('A2','one'),answer)),
};
const replace = (path, source, target) => {
  assert.ok(files[path].includes(source));
  return {...files, [path]: files[path].replace(source,target)};
};
const responses = {
  valid: files,
  stored: files,
  strict: Object.fromEntries(Object.entries(files).map(([name, xml]) => [name, xml
    .replaceAll(main, 'http://purl.oclc.org/ooxml/spreadsheetml/main')
    .replaceAll(relations, 'http://purl.oclc.org/ooxml/officeDocument/relationships')])),
  alternatePrefix: {...files, 'xl/workbook.xml': files['xl/workbook.xml'].replaceAll('xmlns:r=', 'xmlns:q=')
    .replaceAll('r:id=', 'q:id=')},
  zero: replace(review, answer, '<c r="AB2"><v>0</v></c>'),
  missing: replace(review, answer, ''),
  formula: replace(review, answer, '<c r="AB2"><f>1+1</f><v>2</v></c>'),
  error: replace(review, answer, '<c r="AB2" t="e"><v>#VALUE!</v></c>'),
  empty: replace(review, answer, inline('AB2','   ')),
  phoneticOnly: replace('xl/sharedStrings.xml','<r><t>Good</t></r><r><t> entry</t></r>', '<rPh sb="0" eb="1"><t>hint</t></rPh>'),
  changedColumn: replace(review,'Column AA','Changed'),
  differentRequest: replace(start,'desk','other'),
  duplicateRequest: replace(start,'<row r="1">',row(8,inline('A8','Request ID'),inline('B8','other')) + '<row r="1">'),
  duplicateRecord: replace(start,'</sheetData>',row(4,inline('A4','one')) + '</sheetData>'),
  duplicateBlank: replace(review,answer,'<c r="AB2"/>' + answer),
  conflictingValues: replace(review,'<v>0</v>','<v>0</v><v>4</v>'),
  duplicateLink: replace(rel, '<Relationship Id="id2"', link('id2','worksheets/sheet1.xml')+'<Relationship Id="id2"'),
  externalLink: replace(rel,'Id="id2"', 'Id="id2" TargetMode="External"'),
  repeatedTable: replace(review,'</worksheet>', '<sheetData/></worksheet>'),
  invalidAddress: replace(review,answer, answer + inline('XFE2','ignored')),
  missingSheet: replace('xl/workbook.xml','name="Review"','name="Renamed"'),
  foreignBook: replace('xl/workbook.xml', main, 'urn:unrelated'),
  foreignSheet: replace(review, main, 'urn:unrelated'),
  foreignLinks: replace(rel, packageNS, 'urn:unrelated'),
  wrongType: replace(rel, 'Id="id2" Type="' + relations + '/worksheet"', 'Id="id2" Type="unrelated"'),
  externalStrings: replace(rel, 'Id="words"', 'Id="words" TargetMode="External"'),
  wrongStrings: replace('xl/sharedStrings.xml', main, 'urn:unrelated'),
  nestedLabel: replace('xl/sharedStrings.xml', '<t>Good</t>', '<t><value>Good</value></t>'),
  nestedNumber: replace(review, '<v>0</v>', '<v><value>0</value></v>'),
  invalidRow: replace(review, '<row r="2">', '<row r="2e0">'),
  invalidNumber: replace(review, answer, '<c r="AB2"><v>word</v></c>'),
  duplicateHeader: replace(review, '</row>', inline('AC1','Column AB') + '</row>'),
  alias: replace('xl/workbook.xml', '</sheets>', '<sheet name="review" sheetId="4" r:id="words"/></sheets>'),
};

const books = Object.fromEntries(Object.entries(responses).map(([name, entries]) =>
  [name, fixtureZip(entries, name !== 'stored').bytes.toString('base64')]));
const malformed = Buffer.from(books.valid, 'base64');
malformed[malformed.indexOf('xl/workbook.xml')] = 88; // Directory still points to the original local name.
books.mismatchedHeader = malformed.toString('base64');
books.truncated = malformed.subarray(0,-8).toString('base64');
for (const [name, offset] of [['localCRC',14], ['localSize',22], ['localFlags',6]]) {
  const changed = Buffer.from(books.valid, 'base64');
  changed[offset] ^= 1;
  books[name] = changed.toString('base64');
}

async function checkFiles(files, folder = false) {
  const byId = id => document.getElementById(id);
  const input = byId(folder ? 'folder' : 'response-file');
  const transfer = new DataTransfer();
  if (folder) {
    for (const [name, data] of Object.entries(files)) {
      const file = new File([data], name);
      Object.defineProperty(file, 'webkitRelativePath', {value: 'example/' + name});
      transfer.items.add(file);
    }
  } else {
    transfer.items.add(new File([Uint8Array.from(atob(files), c => c.charCodeAt(0))], 'response.xlsx'));
  }
  input.files = transfer.files;
  input.dispatchEvent(new Event('change'));
  const deadline = Date.now()+15000;
  while (input.disabled && Date.now()<deadline) await new Promise(resolve => setTimeout(resolve,10));
  if (input.disabled) throw Error('File check timed out');
  if (folder) return [byId('result').dataset.state, byId('response-result').dataset.state];
  return {state: byId('response-result').dataset.state, count: byId('check-fields').textContent,
    errors: byId('response-errors').textContent, manual: !byId('response-fallback').hidden};
}

const unexpected = [];
const server = createServer((req,res) => {
  if (req.method !== 'GET' || req.url !== '/') {
    unexpected.push(req.method);
    res.writeHead(404).end();
  } else {
    res.writeHead(200,{'Content-Type':'text/html; charset=utf-8','Cache-Control':'no-store'}).end(page);
  }
});
server.listen(0,'127.0.0.1');
await once(server,'listening');
try {
  await withTestPage(binary, async ({viewport,navigate,evaluate,version}) => {
    await viewport(960,760);
    await navigate('http://127.0.0.1:' + server.address().port + '/');
    assert.equal(await evaluate('typeof onFolderCheck'), 'function', 'Raw DEFLATE workbook checks must be available');
    const check = (files, folder = false) => evaluate('(' + checkFiles + ')(' + JSON.stringify(files) + ',' + folder + ')');
    assert.equal((await check(books.valid)).state, 'warning', 'The original folder still needs verification');
    assert.deepEqual(await check(original, true), ['ok','ok']);
    assert.deepEqual(await check({...original, 'test.txt': 'Sample'}, true), ['error','unchecked']);
    assert.deepEqual(await check({...original, 'other.txt': 'extra'}, true), ['warning','unchecked']);
    assert.deepEqual(await check(original, true), ['ok','unchecked']);
    const issues = [];
    for (const [name, data] of [...Object.entries(books), ['retry',books.valid]]) {
      const result = await check(data);
      const valid = ['valid','stored','strict','alternatePrefix','zero','retry'].includes(name);
      if (!result || result.state !== (valid ? 'ok' : 'error')) issues.push(name);
      if (valid) assert.deepEqual(result,{state:'ok',count:'1 / 1',errors:'',manual:false},name);
      if (['missing','formula','error','empty'].includes(name)) assert.match(result.errors,/Review!AB2/);
    }
    assert.deepEqual(issues, [], 'Unexpected workbook verdicts');
    assert.deepEqual(unexpected, [], 'The offline checker must not send any requests');
    console.log(version, Object.keys(books).length+2, 'workbook checks and four folder checks passed.');
  });
} finally {
  server.close();
}
