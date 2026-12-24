import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import test from 'node:test';
import {runInNewContext} from 'node:vm';

const source = readFileSync(new URL('../shared/sync.js', import.meta.url), 'utf8');

// Drive the same small browser client used on Android and iPhone. No
// dependency on the user's desktop window or on real API submissions.
function phone() {
  let tab = 'home', desktop = 'home', timer, changed, visible, expire = false, hold;
  let failing = false, description, retry;
  const label = {dataset: {}};
  const calls = [], signals = [];
  const document = {
    hidden: false,
    getElementById(id) {
      if (id === 'tabs') return {contains: button=>button.tab};
      if (id === 'mirror-label') return label;
      if (id === 'session-open') return {
        setAttribute(key, value) {
          assert.equal(key, 'aria-description');
          description = value;
        },
      };
      return {tab: id!=='tab-missing', getAttribute() { return null; }, click() { tab = id.slice(4); }};
    },
    querySelector(query) { return query.startsWith('#tabs') ? {id: 'tab-' + tab} : null; },
    addEventListener(name, fn) {
      assert.equal(name, 'visibilitychange');
      visible = fn;
    },
  };
  runInNewContext(source, {
    document, AbortSignal,
    gameSession: {attachDesktop(check) { retry=check; return state=>signals.push(state); }},
    MutationObserver: class {
      constructor(fn) { changed = fn; }
      observe() {}
    },
    setTimeout(fn) { timer = fn; return 1; },
    clearTimeout() { timer = undefined; },
    async fetch(path, options) {
      const method = options.method || 'GET';
      calls.push([path, method]);
      if (path === '/') {
        assert.equal(method, 'GET');
        assert.equal(options.redirect, 'error');
        expire = false;
        return {ok: true};
      }
      assert.equal(path, '/shared-navigation');
      if (expire) return {status: 403, headers: {get: () => 'expired'}};
      if (failing) throw Error('Simulated outage');
      if (method === 'POST') desktop = options.headers['X-Cell-Tab'];
      const reply = {tab: desktop};
      if (hold) await hold;
      return {ok: true, json: async () => reply};
    },
  });
  return {
    calls, signals, retry, current: () => tab, tick: () => timer(),
    link: () => [label.dataset.link, description],
    outage(value) { failing = value; },
    tap(value) { tab = value; changed(); },
    desktop(value) { desktop = value; },
    hidden(value) { document.hidden = value; visible(); },
    expire() { expire = true; },
    pause() {
      let done;
      hold = new Promise(resolve => { done = resolve; });
      return () => { hold = undefined; done(); };
    },
  };
}

test('switching apps discards a queued selection and reads the current desktop tab', async () => {
  const f = phone();
  f.tap('machines');
  f.hidden(true);
  f.desktop('structures');
  f.hidden(false);
  await f.tick();
  assert.equal(f.current(), 'structures');
  assert.deepEqual(f.calls, [['/shared-navigation', 'GET']]);
});

test('a late reply from before suspension cannot overwrite the resumed view', async () => {
  const f = phone();
  f.desktop('power');
  const resume = f.pause();
  const old = f.tick();
  f.hidden(true);
  f.desktop('pdf');
  f.hidden(false);
  resume();
  await old;
  assert.equal(f.current(), 'home');
  assert.deepEqual(f.link(), ['connecting', 'Connecting']);
  await f.tick();
  assert.equal(f.current(), 'pdf');
  assert.deepEqual(f.link(), ['ready', 'Desktop connected']);
});

test('Mirror reports connection loss and waits for a selected desktop tab to show ready', async () => {
  const f = phone();
  assert.deepEqual(f.link(), ['connecting', 'Connecting']);
  await f.tick();
  assert.deepEqual(f.link(), ['ready', 'Desktop connected']);
  f.outage(true);
  await f.tick();
  assert.deepEqual(f.link(), ['lost', 'Desktop connection interrupted']);
  f.outage(false);
  f.desktop(null);
  await f.tick();
  assert.deepEqual(f.link(), ['lost', 'Desktop connection interrupted']);
  f.desktop('viewer');
  await f.tick();
  assert.deepEqual(f.link(), ['ready', 'Desktop connected']);
  assert.equal(f.current(), 'viewer');
  assert.deepEqual(f.calls, Array(4).fill(['/shared-navigation', 'GET']));
});

test('renew a lost Mirror session once and do not replay the interrupted action', async () => {
  const f = phone();
  f.expire();
  f.tap('viewer');
  await f.tick();
  f.desktop('results');
  await f.tick();
  assert.equal(f.current(), 'results');
  assert.deepEqual(f.calls, [
    ['/shared-navigation', 'POST'], ['/', 'GET'], ['/shared-navigation', 'GET'],
  ]);
});

test('a manual desktop check stays read-only and ignores a late selection', async () => {
  const f = phone();
  await f.tick();
  f.desktop('power');
  const resume = f.pause();
  const old = f.tick();
  f.tap('structures');
  f.retry();
  resume();
  await old;
  assert.equal(f.current(), 'structures');
  f.desktop('viewer');
  await f.tick();
  assert.equal(f.current(), 'viewer');
  assert.deepEqual(f.signals, ['connecting','ready','connecting','ready']);
  assert.deepEqual(f.calls, Array(3).fill(['/shared-navigation','GET']));
});

test('a missing desktop tab cannot report ready or navigate', async () => {
  const f = phone();
  for (const value of ['missing', null, {tab:'pdf'}]) {
    f.desktop(value);
    await f.tick();
    assert.equal(f.current(),'home');
    assert.equal(f.signals.at(-1),'lost');
  }
  f.desktop('home');
  f.retry();
  await f.tick();
  assert.deepEqual(f.signals.slice(-2),['connecting','ready']);
});
