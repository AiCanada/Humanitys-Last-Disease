// Sender suggestions use the current shortlist and the workbook's own field catalog.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import test from 'node:test';
import {runInNewContext} from 'node:vm';

const source = path => readFileSync(new URL(path, import.meta.url), 'utf8');
const context = {window: {}};
runInNewContext(source('./wet-lab-handoff.js'), context);
const suggest = context.suggestHandoffInstructions;
const fr = JSON.parse(source('./locales/handoff.fr-CA.json'));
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
