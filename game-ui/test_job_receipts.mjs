import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {runInNewContext} from 'node:vm';

const source = readFileSync(new URL('./job-receipts.js', import.meta.url), 'utf8');

class Storage extends Map {
  get length() { return this.size; }
  key(i) { return [...this.keys()][i] ?? null; }
  getItem(k) { return this.get(k) ?? null; }
  setItem(k, v) { this.set(k, v); }
  removeItem(k) { this.delete(k); }
}

function open(localStorage, sessionStorage = new Storage()) {
  const window = {localStorage, sessionStorage};
  runInNewContext(source, {window});
  return window.gameJobReceipts;
}

const tokens = api => Array.from(api.read(), row => row.token);

test('each window settles its own receipt without rewriting a snapshot of other jobs', () => {
  const store = new Storage();
  const a = open(store), b = open(store);
  a.save({token:'first', started:1});
  b.save({token:'second', started:2});
  assert.deepEqual(tokens(a), ['first', 'second']);
  b.remove('second');
  assert.deepEqual(tokens(open(store)), ['first']);
  a.remove('first');
  assert.deepEqual(tokens(b), []);
});

test('snapshot migration preserves both stores, removes duplicates and ignores broken rows', () => {
  const local = new Storage(), tab = new Storage();
  local.setItem('game-start-jobs', JSON.stringify({jobs:[{token:'one'}, {token:'two'}, {token:'../bad'}, null]}));
  tab.setItem('game-start-jobs', JSON.stringify({jobs:[{token:'two'}, {token:'three'}]}));
  const api = open(local, tab);
  assert.deepEqual(tokens(api).sort(), ['one','three','two']);
  assert.equal(local.getItem('game-start-jobs'), null);
  assert.equal(tab.getItem('game-start-jobs'), null);
  local.setItem('game-start-job:wrong', JSON.stringify({token:'unexpected'}));
  local.setItem('game-start-job:damaged', '{');
  local.setItem('unrelated', 'keep');
  assert.deepEqual(tokens(open(local)).sort(), ['one','three','two']);
  assert.equal(local.getItem('unrelated'), 'keep');
});

test('a partial migration cannot bring back a finished job or demote another job to tab storage', () => {
  const local = new Storage(), tab = new Storage();
  local.setItem('game-start-jobs', JSON.stringify({jobs:[{token:'done'}, {token:'keep'}]}));
  const write = local.setItem;
  local.setItem = function(key,value) {
    if (key === 'game-start-job:keep') throw Error('quota');
    write.call(this,key,value);
  };
  const old = open(local, tab);
  assert.deepEqual(tokens(old), ['done','keep']);
  assert.equal(old.read()[1].storage, 'localStorage');
  old.remove('done');
  assert.deepEqual(tokens(open(local, tab)), ['keep']);
  local.setItem = write;
  assert.deepEqual(tokens(open(local)), ['keep']);
  assert.equal(local.getItem('game-start-jobs'), null);
  open(local).remove('keep');
  assert.deepEqual(tokens(open(local, tab)), []);
});

test('an older tab snapshot cannot replace the label and time of an existing receipt', () => {
  const local = new Storage(), tab = new Storage();
  open(local).save({token:'same',label:'Current',started:42});
  tab.setItem('game-start-jobs', JSON.stringify({jobs:[{token:'same',label:'Old'}]}));
  const [result] = open(local,tab).read();
  assert.equal(result.label, 'Current');
  assert.equal(result.started, 42);
  assert.equal(tab.getItem('game-start-jobs'), null);
});

test('finishing an unmigrated job removes only that row even if the quota stays full', () => {
  const store = new Storage();
  store.setItem('game-start-jobs', JSON.stringify({jobs:[{token:'a'}, {token:'b'}]}));
  store.setItem = function(key,value) {
    if (value.length >= (this.getItem(key)?.length || 0)) throw Error('quota');
    this.set(key,value);
  };
  const view = open(store);
  assert.deepEqual(tokens(view), ['a','b']);
  view.remove('a');
  const again = open(store);
  assert.deepEqual(tokens(again), ['b']);
  again.remove('b');
  assert.deepEqual(tokens(open(store)), []);
  assert.equal(store.getItem('game-start-jobs'), null);
  assert.equal(view.matches('game-start-jobs'), true);
});

test('receipts keep only the safe label, token and timestamp and have no silent 32-job cutoff', () => {
  const store = new Storage(), api = open(store);
  for (const token of ['a/b','a?b', '', 1, null, 't'.repeat(81)]) assert.equal(api.save({token}), false);
  for (let i = 1; i <= 65; ++i) {
    api.save({token:'j'+i, label:'unsafe/path', command:'do not store', started:i});
  }
  assert.deepEqual(JSON.parse(store.get('game-start-job:j1')), {token:'j1',label:'Run',started:1});
  assert.equal(tokens(api).length, 65);
  assert.equal(tokens(api).at(-1), 'j65');
  assert.equal(api.matches('game-start-job:j2'), true);
  assert.equal(api.matches('other'), false);
});

test('a full or disabled store falls back to the tab or the open page', () => {
  const full = new Storage(), tab = new Storage();
  full.setItem = () => { throw new Error('quota'); };
  const api = open(full, tab);
  assert.equal(api.save({token:'first'}), 'sessionStorage');
  assert.deepEqual(tokens(open(full, tab)), ['first']);
  assert.equal(open(full, tab).read()[0].storage,'sessionStorage');
  assert.equal(open(new Storage(), tab).read()[0].storage,'sessionStorage');
  assert.equal('storage' in JSON.parse(tab.getItem('game-start-job:first')),false);
  assert.deepEqual(tokens(open(full)), []);
  const window = {get localStorage() { throw new Error('blocked'); }, get sessionStorage() { throw new Error('blocked'); }};
  runInNewContext(source, {window});
  const isolated = window.gameJobReceipts;
  assert.equal(isolated.save({token:'next'}), 'memory');
  assert.equal(isolated.read()[0].storage,'memory');
  assert.deepEqual(tokens(isolated), ['next']);
  isolated.remove('next');
  assert.deepEqual(tokens(isolated), []);
});
