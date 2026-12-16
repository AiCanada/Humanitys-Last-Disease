// Run with node --test website/scripts/test_explorer.mjs. No server or browser required.
import assert from 'node:assert/strict';
import test from 'node:test';

test('the explorer revalidates the snapshot and matches sparse bars to their tooltips', async t => {
  const fields = new Map();
  function field(id) {
    if (!fields.has(id)) fields.set(id, {style: {}, value: '', clientWidth: 640, addEventListener() {}});
    return fields.get(id);
  }
  let bars;
  field('target-chart').querySelectorAll = function (selector) {
    assert.equal(selector, '[data-cell]');
    bars = Array.from(this.innerHTML.matchAll(/data-cell="([^"]+)" data-target="([^"]+)"/g),
      ([, cell, target]) => ({
        dataset: {cell, target},
        addEventListener(name, fn) { this[name] = fn; },
      }));
    return bars;
  };
  // Leave a gap before each model's bar on the other target.
  const rows = ['A', 'B'].map((model, i) => ({
    model, target: 'T' + i, attempts: 200, passes: 10 + i, clusters: 3 + i,
    generation_gpu_s: 100, af3_gpu_s: 10,
    dataset: 'ppi_backbone', criterion: 'ppi', protocol: 'one_shot', figure2: true,
  }));
  const data = {
    rows, meta: {snapshot: 'test'}, labels: {},
    models: {A: {name: 'First', color: '#000000'}, B: {name: 'Second', color: '#123456'}},
  };
  const events = {};
  function addEventListener(event, listener) { events[event] = listener; }
  const globals = {
    document: {getElementById: field, querySelectorAll: () => [], documentElement: {dataset: {}}, addEventListener},
    location: {search: '', pathname: '/'}, history: {replaceState() {}}, window: {addEventListener},
    innerWidth: 800, innerHeight: 600,
  };
  for (const [key, value] of Object.entries(globals)) {
    const original = Object.getOwnPropertyDescriptor(globalThis, key);
    t.after(() => original ? Object.defineProperty(globalThis, key, original) : delete globalThis[key]);
    globalThis[key] = value;
  }
  const request = t.mock.method(globalThis, 'fetch', async () => ({ok: true, json: async () => data}));
  await import('../benchmarks/explorer.mjs');
  assert.equal(request.mock.calls[0].arguments[1].cache, 'no-cache');
  assert.deepEqual(bars.map(bar => bar.dataset.target), ['T0', 'T1']);
  const initialBars = bars;
  assert.match(field('scatter').innerHTML, /log scale/);
  field('log').checked = false;
  field('log').onchange();
  assert.doesNotMatch(field('scatter').innerHTML, /log scale/);
  events.keydown({key: 'Escape'});
  assert.equal(bars, initialBars, 'axis changes and Escape leave the separate target chart intact');
  field('detail').open = true;
  field('detail').close = function () {
    this.open = false;
    bars[0].focus({});
  };
  field('sort').value = 'throughput';
  field('sort').onchange();
  assert.equal(field('detail').open, false);
  assert.equal(field('tooltip').hidden, true, 'restoring focus after a dialog closes leaves the tooltip hidden');
  field('clear-target').onclick();
  assert.equal(bars, initialBars, 'overview sorting and drilldown reset keep the comparison chart');
  field('target-chart').clientWidth = 410;
  field('log').checked = true;
  field('log').onchange();
  assert.match(field('target-chart').innerHTML, /<svg width="410"/, 'refresh a resized comparison chart');
  for (const [i, bar] of bars.entries()) {
    bar.focus({});
    const tip = field('tooltip').innerHTML;
    assert.ok(tip.includes(`<b>${10 + i} / 200</b>`));
    assert.ok(tip.includes(`<b>${i ? '2.0' : '1.5'}%</b>`));
    bar.blur();
    assert.equal(field('tooltip').hidden, true);
    bar.pointerenter({clientX: 4, clientY: 5});
    assert.equal(field('tooltip').innerHTML, tip);
  }
  field('target-search').value = 'T1';
  field('target-search').oninput();
  assert.equal(bars.length, 1);
  bars[0].focus({});
  assert.match(field('tooltip').innerHTML, /<strong>Second<\/strong>/);
  const filteredBars = bars;
  field('target-search').value = ' t1 ';
  field('target-search').oninput();
  assert.equal(bars, filteredBars, 'matching the same rows keeps the existing chart');
  field('target-search').value = 'T0';
  field('target-search').oninput();
  assert.deepEqual(bars.map(bar => bar.dataset.target), ['T0'], 'same count with a different match redraws');
  field('target-chart').clientWidth = 460;
  field('target-search').oninput();
  assert.match(field('target-chart').innerHTML, /<svg width="460"/, 'new width with the same search redraws');
  field('target-search').value = 'no match';
  field('target-search').oninput();
  assert.equal(field('target-download').disabled, true);
  field('target-search').value = '';
  field('target-search').oninput();
  assert.equal(field('target-download').disabled, false);
  assert.deepEqual(bars.map(bar => bar.dataset.target), ['T0', 'T1']);
  field('condition').value = 'ppi_all_atom';
  field('condition').onchange();
  assert.equal(field('target-download').disabled, true, 'a different conditioning filter replaces the groups');
  field('condition').value = 'paper';
  field('condition').onchange();
  assert.equal(field('target-download').disabled, false);

  // Flush the debounced resize immediately and count actual SVG replacements.
  const plot = field('scatter');
  plot.querySelector = () => ({viewBox: {baseVal: {width: 640}}});
  let markup = plot.innerHTML, writes = 0;
  Object.defineProperty(plot, 'innerHTML', {set(value) { markup = value; writes++; }});
  t.mock.method(globalThis, 'setTimeout', callback => { callback(); });
  events.resize();
  assert.equal(writes, 0);
  plot.clientWidth = 480;
  events.resize();
  assert.equal(writes, 1);
  assert.match(markup, /viewBox="0 0 480 405"/);
});
