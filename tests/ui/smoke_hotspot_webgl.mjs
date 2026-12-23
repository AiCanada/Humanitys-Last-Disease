// Optional real-browser smoke. Node 22+ and an existing Chromium binary are required.
// Run: node tests/ui/smoke_hotspot_webgl.mjs <chromium executable>
// Uses a loopback fixture replay and a throwaway browser profile. No inference runs.
import assert from 'node:assert/strict';
import {spawn} from 'node:child_process';
import {createHash} from 'node:crypto';
import {readFileSync, mkdtempSync, realpathSync} from 'node:fs';
import {rm} from 'node:fs/promises';
import {createServer} from 'node:http';
import {tmpdir} from 'node:os';
import {basename, dirname, join, resolve} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';
import {fileURLToPath} from 'node:url';
import {gunzipSync} from 'node:zlib';

const root = fileURLToPath(new URL('../../', import.meta.url));
const chrome = process.argv[2] ?? process.env.CHROME_BINARY;
if (!chrome || chrome === '--help') {
  console.log('Usage: node tests/ui/smoke_hotspot_webgl.mjs <chromium executable>');
  console.log('You can also set CHROME_BINARY to the path of an existing executable.');
  if (!chrome) process.exitCode = 2;
} else {
  await smoke(resolve(chrome));
}

async function smoke(chrome) {
  assert.equal(typeof WebSocket, 'function', 'Node 22+ is required');
  const source = readFileSync(join(root, 'src/rfproteina/disease/hotspot_view.py'), 'utf8');
  const pickerScript = /^PICKER_SCRIPT = SECONDARY_STRUCTURE_SCRIPT \+ r"""\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
  const shared = readFileSync(join(root, 'src/rfproteina/disease/secondary_structure.py'), 'utf8');
  const secondaryScript = /^SECONDARY_STRUCTURE_SCRIPT = r"""\r?\n([\s\S]*?)^"""/m.exec(shared)?.[1];
  const legend = /^SECONDARY_STRUCTURE_LEGEND = """\r?\n([\s\S]*?)^"""/m.exec(shared)?.[1];
  const atomicLegend = /^ATOMIC_DETAIL_LEGEND = """\r?\n([\s\S]*?)^"""/m.exec(shared)?.[1];
  const ui = readFileSync(join(root, 'src/rfproteina/disease/ui.py'), 'utf8');
  const countTemplate = /return f'''(<div class="structure-count">[\s\S]*?<\/div>)'''/.exec(ui)?.[1];
  assert.ok(countTemplate, 'load the production count field');
  const countCss = ui.match(/\.structure-count[^{}]*\{[^}]*\}/g).join('\n');
  const pageScript = /^_PAGE_SCRIPT = """\r?\n([\s\S]*?)^"""/m.exec(ui)?.[1].replaceAll('\\\\', '\\');
  const css = /^PICKER_STYLE = """\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
  const template = /^    return f"""\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
  assert.ok(pageScript && pickerScript && secondaryScript && legend && atomicLegend && css && template,
    'load production markup, styles, and scripts');
  const cif = gunzipSync(readFileSync(join(root, 'tests/fixtures/hotspot_preview/1YCR.cif.gz'))).toString('utf8');
  const sha256 = createHash('sha256').update(cif).digest('hex');
  const ligandCif = `data_inspection
_entry.id inspection
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
HETATM 1 O O1 . EDO X 1 . -2.05 0.00 0.00 O1 EDO L 17 1
HETATM 2 C C1 . EDO X 1 . -0.65 0.00 0.00 C1 EDO L 17 1
HETATM 3 C C2 . EDO X 1 .  0.65 0.65 0.00 C2 EDO L 17 1
HETATM 4 O O2 . EDO X 1 .  2.05 0.65 0.00 O2 EDO L 17 1
#
`;
  const lines = cif.trimEnd().split(/\r?\n/).map(line => line.trim());
  const first = lines.indexOf('_atom_site.group_PDB');
  assert.ok(first > 0);
  const columns = [];
  while (lines[first + columns.length]?.startsWith('_atom_site.')) {
    columns.push(lines[first + columns.length].slice('_atom_site.'.length));
  }
  const rows = [];
  for (let index = first + columns.length; /^(?:ATOM|HETATM)\s/.test(lines[index]); index++) {
    const parts = lines[index].split(/\s+/);
    assert.equal(parts.length, columns.length);
    rows.push(Object.fromEntries(columns.map((column, col) => [column, parts[col]])));
  }
  assert.ok(rows.length > 100);
  // Replay the display annotations of the local 1YCR fixture, keyed by label chain and sequence.
  const ranges = {
    A: [[10, 14, 'E', 1], [16, 25, 'H'], [34, 47, 'H'], [48, 48, 'H', 1], [58, 60, 'E'],
      [65, 70, 'H'], [74, 76, 'E'], [79, 79, 'H', 1], [80, 90, 'H']],
    B: [[5, 11, 'H']],
  };
  const groups = Map.groupBy(rows.keys(), i => rows[i].label_asym_id + '/' + rows[i].label_seq_id);
  const secondary_residues = [];
  const secondary_structure = [];
  for (const indices of groups.values()) {
    const ca = indices.find(i => rows[i].label_atom_id === 'CA');
    if (ca === undefined) continue;
    const chain = rows[ca].label_asym_id, seq = Number(rows[ca].label_seq_id);
    const spans = [indices[0], indices.at(-1)];
    secondary_residues.push([ca, '1', chain, seq, spans]);
    const match = ranges[chain].find(([start, end]) => start <= seq && end >= seq);
    const code = match?.[2] ?? 'C';
    const previous = secondary_structure.at(-1);
    const starts = !previous || previous[2] !== code || rows[previous[0]].label_asym_id !== chain;
    if (previous && !starts) previous[4] &= ~2;
    secondary_structure.push([...spans, code, match ? (match[3] ?? 0) : 1, starts ? 3 : 2]);
  }
  const manifest = chain => ({cif, sha256, secondary_structure, secondary_residues,
    view_id: chain.toLowerCase().repeat(64), notice: '',
    atoms: rows.flatMap((row, serial) => row.label_asym_id === chain && row.group_PDB === 'ATOM' &&
      /^\d+$/.test(row.label_seq_id) && row.type_symbol !== 'H' ? [[serial, Number(row.label_seq_id),
        row.label_atom_id, row.label_comp_id, Number(row.Cartn_x), Number(row.Cartn_y), Number(row.Cartn_z), chain]] : [])});
  const allowedB = new Set(manifest('B').atoms.map(row => row[0]));
  const highlightRow = manifest('B').atoms.find(row => row[2] === 'O');
  const site = {sha256, chain: 'B', title: 'Fixture interface',
    positions: [{label_seq_id: highlightRow[1], label_atom_ids: [highlightRow[2]]}]};
  const editable = JSON.stringify({...site, choice: 'fixture-B'});
  const evidence = (chain, revision) => `<p>Evidence revision ${revision}</p>` +
    (chain === 'B' ? `<button type="button" data-hotspot-highlight='${JSON.stringify(site)}'>Inspect in 3D</button>` : '') +
    `<label><input data-citation-review type="checkbox" value="review-${chain.toLowerCase().repeat(64)}">Mark citation for review</label>` +
    `<ul><li><label><input data-hotspot-choice ${chain === 'B' ? 'data-hotspot-recommended' : ''} type="checkbox" ` +
    `name="hotspot_site_${chain}" value="fixture-${chain}">Use for this structure</label>` +
    (chain === 'B' ? `<button type="button" data-hotspot-edit='${editable}' data-edit-recommended>Edit</button>` : '') +
    '</li></ul>';
  const renderCard = (chain, index, cards) => {
    const values = {endpoint: `/structure/hotspot/smoke/${chain}`, mode: 'pick',
      label: 'View 3D atoms and pick hotspots', opt_in_visibility: ' hidden', badge: '',
      status: 'Open to load the downloaded CIF.', key: chain, checked: '', without_checked: '', disabled: ' disabled',
      SECONDARY_STRUCTURE_LEGEND: legend, ATOMIC_DETAIL_LEGEND: atomicLegend, 'escape(draft, quote=True)': ''};
    const markup = template.replace(/\{([^{}]+)\}/g, (_, key) => {
      assert.ok(Object.hasOwn(values, key), `unexpected Python renderer field ${key}`);
      return values[key];
    });
    const count = cards === gallery ?
      `<h3 id="structure-title-${index + 1}">Fixture · Chain ${chain}</h3>` + countTemplate
        .replaceAll('{field}', `generation-count-${index + 1}`).replace('{label}', '')
        .replace('{submit}', index === 0 ? ' name="generations_per_structure"' : ' disabled')
        .replace('{_esc(value)}', '1').replace('{heading}', ` structure-title-${index + 1}`)
        .replace('{note}', 'Each of the 8 selected structures is generated this many times. 0 skips all.') : '';
    return `<article id="card${chain}" class="hotspot-card" data-hotspot-selector="${chain}">${count}${markup}` +
      `<p data-hotspot-card-status hidden></p>` +
      `<button type="button" data-picker-toggle-recommended hidden>Select recommended site</button>` +
      `<button type="button" data-picker-edit-recommended>Edit recommended locations in 3D</button>` +
      `<button type="button" data-picker-evidence-toggle hidden>Evidence and sites</button>` +
      `<div data-hotspot-evidence>${evidence(chain, 0)}</div>` +
      `<input type="hidden" data-hotspot-declined name="hotspot_declined_${chain}" value=""></article>`;
  };
  const gallery = ['B', 'A', 'C', 'D', 'E', 'F', 'G', 'H'];
  const renderPage = cards => `<!doctype html><meta charset="utf-8"><title>Reviewed CIF picker smoke</title>` +
    `<style>body {max-width: 1000px; margin: 15px auto; font-family: sans-serif;} ${css} ${countCss}</style>` +
    `<form data-step="1">` +
    (cards === gallery ? '<input type="hidden" name="accept" value="count">' : '') +
    `<div data-hotspot-preview="smoke" data-hotspot-revision="0">` +
    `<button type="button" data-hotspot-select-recommended>Select recommended hotspots</button>` +
    `<button type="button" class="nav" data-picker-show-all aria-pressed="false">Show all structures (${cards.length})</button>` +
    `<span class="hint" data-picker-loading role="status"></span>` +
    `<p data-hotspot-recommendation-status role="status"></p>` +
    `<div role="status"><p data-hotspot-delay hidden>Evidence updates delayed</p></div>` +
    `<div class="hotspot-downloads">${cards.map(renderCard).join('')}</div></div></form>` +
    `<script>${pageScript}</script><script>${secondaryScript}${pickerScript}</script>`;

  // Observe real viewer objects without replacing model parsing, rendering, raycasting, or event handlers.
  const instrument = `\n;(() => {
    window.smokeViewers = new Set();
    window.smokeViewerFor = chain => [...smokeViewers].find(view =>
      view.getCanvas() === document.querySelector('#card' + chain + ' .hotspot-picker-stage canvas'));
    const baseModels = new WeakSet();
    window.smokeCalls = {setStyle: 0, createMolObj: 0};
    for (const method of Object.keys(smokeCalls)) {
      const original = $3Dmol.GLModel.prototype[method];
      $3Dmol.GLModel.prototype[method] = function(...args) {
        if (baseModels.has(this)) smokeCalls[method]++;
        return original.apply(this, args);
      };
    }
    const original = $3Dmol.GLViewer.prototype.addModel;
    $3Dmol.GLViewer.prototype.addModel = function(...args) {
      window.smokeViewers.add(this);
      window.smokeViewer = this;
      window.smokeModel = original.apply(this, args);
      if (args[1] === 'cif') baseModels.add(smokeModel);
      return window.smokeModel;
    };
  })();`;
  const vendor = readFileSync(join(root, 'website/vendor/3Dmol-min.js'), 'utf8') + instrument;
  let revision = 0;
  let progressReports = 0;
  let evidenceRequests = 0;
  let inspectLigand = false;
  let heldEvidence;
  const server = createServer((request, response) => {
    const route = request.url;
    if (route === '/' || route === '/gallery') {
      response.setHeader('Content-Type', 'text/html; charset=utf-8');
      return response.end(renderPage(route === '/gallery' ? gallery : ['B', 'A']));
    }
    if (route === '/viewer/3dmol.js') {
      response.setHeader('Content-Type', 'application/javascript; charset=utf-8');
      return response.end(vendor);
    }
    if (route === '/progress') {
      progressReports++;
      response.setHeader('Content-Type', 'application/json');
      return response.end(JSON.stringify({step: 1, closed: false, hotspots: {token: 'smoke', revision}}));
    }
    if (route === '/structure/hotspot-evidence/smoke') {
      evidenceRequests++;
      if (evidenceRequests <= 2) {
        response.writeHead(503);
        return response.end();
      }
      response.setHeader('Content-Type', 'application/json');
      heldEvidence = response;
      return;
    }
    if (/^\/structure\/hotspot\/smoke\/[A-H]$/.test(route)) {
      response.setHeader('Content-Type', 'application/json; charset=utf-8');
      if (inspectLigand && route.endsWith('/A')) {
        return response.end(JSON.stringify({cif: ligandCif, sha256: createHash('sha256').update(ligandCif).digest('hex'),
          atoms: [], view_id: null, notice: 'View only.'}));
      }
      // The overflow gallery replays the same two known fixture chains under separate card IDs.
      const chain = route.endsWith('/A') ? 'A' : 'B';
      return response.end(JSON.stringify({...manifest(chain), inspection_atoms: chain === 'B' ? [highlightRow] : []}));
    }
    response.statusCode = 404;
    response.end();
  });
  await new Promise((resolve, reject) => {
    server.once('error', reject);
    server.listen(0, '127.0.0.1', resolve);
  });
  const port = server.address().port;
  const profileRoot = realpathSync(tmpdir());
  const profilePrefix = 'rfd4-hotspot-smoke-';
  const profile = mkdtempSync(join(profileRoot, profilePrefix));
  const browser = spawn(chrome, [
    '--headless=new', '--remote-debugging-address=127.0.0.1', '--remote-debugging-port=0',
    `--user-data-dir=${profile}`, '--disable-background-networking', '--disable-component-update',
    '--disable-sync', '--disable-extensions', '--no-first-run', '--no-default-browser-check',
    '--no-proxy-server', '--host-resolver-rules=MAP * ~NOTFOUND, EXCLUDE 127.0.0.1', '--window-size=1200,850',
    '--use-angle=swiftshader', '--enable-unsafe-swiftshader', 'about:blank',
  ], {windowsHide: true, stdio: ['ignore', 'ignore', 'pipe']});
  let stderr = '';
  let spawnFailure;
  browser.on('error', error => { spawnFailure = error; });
  browser.stderr.on('data', bytes => { stderr = (stderr + bytes).slice(-5000); });
  const browserClosed = new Promise(resolve => {
    browser.once('exit', resolve);
    browser.once('error', resolve);
  });

  async function waitFor(check, description, timeout = 16000) {
    const end = Date.now() + timeout;
    let issue;
    while (Date.now() < end) {
      if (spawnFailure) throw spawnFailure;
      try {
        const outcome = await check();
        if (outcome) return outcome;
      } catch (error) { issue = error; }
      await delay(100);
    }
    throw new Error(`Timed out waiting for ${description}`, {cause: issue});
  }

  let ws;
  let closeBrowser;
  try {
    const cdpPort = await waitFor(() => readFileSync(join(profile, 'DevToolsActivePort'), 'utf8').split(/\r?\n/)[0],
      'headless Chrome loopback control');
    const targets = await fetch(`http://127.0.0.1:${cdpPort}/json/list`).then(r => r.json());
    ws = new WebSocket(targets.find(target => target.type === 'page').webSocketDebuggerUrl);
    await new Promise((resolve, reject) => {
      ws.addEventListener('open', resolve, {once: true});
      ws.addEventListener('error', reject, {once: true});
    });
    const pending = new Map();
    const exceptions = [];
    let id = 0;
    ws.addEventListener('message', event => {
      const response = JSON.parse(event.data);
      if (response.method === 'Runtime.exceptionThrown') exceptions.push(response.params.exceptionDetails.text);
      const request = pending.get(response.id);
      if (!request) return;
      pending.delete(response.id);
      clearTimeout(request.timer);
      if (response.error) request.reject(new Error(response.error.message));
      else request.resolve(response.result);
    });
    const send = (method, params = {}) => new Promise((resolve, reject) => {
      const messageId = ++id;
      const timer = setTimeout(() => {
        pending.delete(messageId);
        reject(new Error(`Browser command timed out: ${method}`));
      }, 10000);
      pending.set(messageId, {resolve, reject, timer});
      ws.send(JSON.stringify({id: messageId, method, params}));
    });
    closeBrowser = () => send('Browser.close');
    const evalPage = async expression => {
      const result = await send('Runtime.evaluate', {expression, returnByValue: true, awaitPromise: true});
      if (result.exceptionDetails) {
        throw new Error(result.exceptionDetails.exception?.description || result.exceptionDetails.text);
      }
      return result.result.value;
    };
    const readCard = (chain, query, property) => evalPage(`document.querySelector('#card${chain} ${query}').${property}`);
    const status = chain => readCard(chain, '[data-picker-status]', 'textContent');
    const drawnPixels = (card = null) => evalPage(`(() => {
      const source = ${card ? `document.querySelector('#card${card} .hotspot-picker-stage canvas')` : 'smokeViewer.getCanvas()'};
      const probe = document.createElement('canvas');
      probe.width = probe.height = 96;
      const ctx = probe.getContext('2d');
      ctx.fillStyle = 'white';
      ctx.fillRect(0, 0, 96, 96);
      ctx.drawImage(source, 0, 0, 96, 96);
      const pixels = ctx.getImageData(0, 0, 96, 96).data;
      let colored = 0;
      for (let i = 0; i < pixels.length; i += 4) {
        if (Math.min(pixels[i], pixels[i + 1], pixels[i + 2]) < 225) colored++;
      }
      return colored;
    })()`);
    const click = async ({x, y}, button = 'left') => {
      for (const type of ['mousePressed', 'mouseReleased']) {
        await send('Input.dispatchMouseEvent', {type, x, y, button, clickCount: 1});
      }
    };
    const open = chain => evalPage(`document.querySelector('#card${chain} details').open = true`);
    const ready = chain => waitFor(() => evalPage(`(() => {
      const card = document.querySelector('#card${chain}');
      return !card.querySelector('[data-picker-tools]').hidden && !card.querySelector('[data-picker-granularity-label]').hidden &&
        !card.querySelector('.hotspot-picker-stage').hidden && Boolean(card.querySelector('.hotspot-picker-stage canvas'));
    })()`), `verified chain ${chain} WebGL picker`);

    await send('Runtime.enable');
    await send('Page.enable');
    const page = await send('Page.navigate', {url: `http://127.0.0.1:${port}/`});
    assert.equal(page.errorText, undefined, 'browser navigation to loopback fixture');
    try { await waitFor(() => evalPage(`document.querySelectorAll('details').length === 2`), 'picker markup'); }
    catch (error) {
      throw new Error(`Picker markup missing at ${await evalPage('location.href')}: ` +
        `${await evalPage('document.body?.innerText?.slice(0, 300)')}`, {cause: error});
    }
    const withoutVisible = chain => evalPage(`(() => {
      const boxes = document.querySelectorAll('#card${chain} input[name="hotspot_none"]');
      return boxes.length === 1 && boxes[0].value === '${chain}' && boxes[0].offsetWidth > 0;
    })()`);
    assert.ok(await withoutVisible('B'), 'the without-hotspots control is available before opening a view');
    const selectRecommended = () => evalPage(`document.querySelector('[data-hotspot-select-recommended]').click()`);
    const submittedSites = () => evalPage(`Array.from(new FormData(document.querySelector('form')))
      .filter(([name]) => name.startsWith('hotspot_site_'))`);
    assert.deepEqual(await submittedSites(), []);
    const cardNote = () => readCard('B', '[data-hotspot-card-status]', 'textContent');
    assert.match(await cardNote(), /Recommendation ready/);
    await selectRecommended();
    assert.match(await cardNote(), /with the batch/);
    assert.deepEqual(await submittedSites(), [['hotspot_site_B', 'fixture-B']]);
    await evalPage(`document.querySelector('#cardB [data-hotspot-choice]').click()`);
    assert.match(await cardNote(), /declined/);
    await selectRecommended();
    assert.deepEqual(await submittedSites(), [], 'a manual deselection survives another recommendation request');
    await open('B');
    try { await ready('B'); }
    catch (error) { throw new Error(`Chain B did not become actionable: ${await status('B')}`, {cause: error}); }
    const rendered = await evalPage(`(() => {
      const canvas = smokeViewer.getCanvas();
      const gl = smokeViewer.getRenderer().getContext();
      return {width: canvas.width, height: canvas.height, lost: gl.isContextLost(),
        renderer: gl.getParameter(gl.RENDERER), clickable: smokeViewer.clickables.length};
    })()`);
    assert.ok(rendered.width > 100 && rendered.height > 100);
    assert.equal(rendered.lost, false);
    assert.equal(rendered.clickable, allowedB.size);
    await waitFor(async () => (await drawnPixels()) > 25, 'visible WebGL drawing');
    const ribbonCount = await evalPage('smokeViewer.shapes.filter(Boolean).length');
    assert.equal(ribbonCount, 3, 'the fixture has a mesh for each secondary-structure color');
    assert.ok(await evalPage(`(() => {
      const box = smokeViewer.getCanvas().getBoundingClientRect();
      return smokeModel.selectedAtoms({}).every(atom => {
        const {x, y} = smokeViewer.modelToScreen(atom);
        return x - scrollX > box.left && x - scrollX < box.right &&
          y - scrollY > box.top && y - scrollY < box.bottom;
      });
    })()`), 'the first frame includes both chains without clipping');
    assert.equal(await readCard('B', '[data-picker-display]', 'hidden'), false);
    assert.equal(await readCard('B', '[data-picker-ribbons]', 'checked'), true);
    assert.ok(await evalPage(`(() => {
      const rect = selector => document.querySelector('#cardB ' + selector).getBoundingClientRect();
      const none = rect('input[name="hotspot_none"]'), ribbons = rect('[data-picker-ribbons]');
      return Math.abs(none.top - ribbons.top) < 2 && none.right < ribbons.left &&
        none.bottom < rect('.hotspot-picker-stage').top;
    })()`), 'both controls share a row above the structure');
    const visibleAtom = (chain = null, allowedSerials = null, card = null) => evalPage(`(() => {
      const viewer = ${card ? `smokeViewerFor('${card}')` : 'smokeViewer'};
      const allowed = ${JSON.stringify(allowedSerials)};
      for (const atom of viewer.clickables) {
        if (${JSON.stringify(chain)} && atom.lchain !== ${JSON.stringify(chain)}) continue;
        if (allowed && !allowed.includes(atom.serial)) continue;
        // MouseEvent exposes integer CSS pixels even when DevTools accepts
        // a fractional pointer position. Raycast the exact pixel we send.
        const projected = viewer.modelToScreen(atom);
        const pos = {x: Math.round(projected.x - scrollX) + scrollX, y: Math.round(projected.y - scrollY) + scrollY};
        if (document.elementFromPoint(pos.x - scrollX, pos.y - scrollY) !== viewer.getCanvas()) continue;
        const {x, y} = viewer.mouseXY(pos.x, pos.y);
        const hit = viewer.targetedObjects(x, y, viewer.clickables)[0]?.clickable;
        if (hit === atom) return {x: pos.x - scrollX, y: pos.y - scrollY, serial: atom.serial, name: atom.atom};
      }
      return null;
    })()`);
    const point = await visibleAtom();
    assert.ok(point && allowedB.has(point.serial), 'visible eligible atom with a real 3Dmol raycast hit');
    await send('Emulation.setTouchEmulationEnabled', {enabled: true, maxTouchPoints: 2});
    const touch = (type, touchPoints) => send('Input.dispatchTouchEvent', {type, touchPoints});
    const contact = {id: 1, x: point.x, y: point.y};
    await touch('touchStart', [contact]);
    await touch('touchEnd', []);
    const touchDraft = await waitFor(() => readCard('B', '[data-picker-value]', 'value'), 'single tap picked an atom');
    assert.ok(allowedB.has(Number(touchDraft.split('|')[1])));
    assert.equal(await readCard('B', '[data-picker-use]', 'checked'), false);
    await evalPage(`document.querySelector('#cardB [data-picker-undo]').click()`);
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), '');
    await send('Emulation.setTouchEmulationEnabled', {enabled: false});
    await click(point);
    const draft = await waitFor(() => readCard('B', '[data-picker-value]', 'value'), 'actual mouse-picked draft');
    assert.equal(draft, `${'b'.repeat(64)}|${point.serial}`);
    assert.equal(await readCard('B', '[data-picker-use]', 'checked'), false);
    assert.equal(await evalPage(`new FormData(document.querySelector('form')).has('hotspot_pick_use_B')`), false);
    await evalPage(`document.querySelector('#cardB [data-picker-use]').click()`);
    assert.equal(await evalPage(`new FormData(document.querySelector('form')).get('hotspot_pick_use_B')`), 'yes');
    const formValues = () => evalPage(`Array.from(new FormData(document.querySelector('form')).entries())`);
    const confirmedForm = await formValues();
    const confirmedCamera = await evalPage('smokeViewer.getView()');
    const detail = '[data-picker-atomic]';
    assert.equal(await readCard('B', detail, 'textContent'), 'Default');
    assert.ok(await evalPage(`(() => {
      const rect = selector => document.querySelector('#cardB ' + selector).getBoundingClientRect();
      const button = rect('[data-picker-atomic]');
      return button.width > 0 && button.bottom < rect('.hotspot-picker-stage').top;
    })()`), 'the display toggle is visible above the structure');
    assert.equal(await readCard('B', detail, 'type'), 'button');
    assert.equal(await readCard('B', detail, 'ariaPressed'), 'false');
    await readCard('B', detail, 'click()');
    assert.equal(await readCard('B', detail, 'ariaPressed'), 'true');
    assert.equal(await readCard('B', '[data-picker-atomic-legend]', 'hidden'), false);
    assert.equal(await readCard('B', '[data-picker-legend]', 'hidden'), true);
    assert.match(await readCard('B', '.hotspot-picker-mount', 'style.backgroundImage'), /radial-gradient/);
    assert.ok(await drawnPixels() > 100, 'Default draws in WebGL');
    assert.equal(await evalPage('smokeViewer.clickables.length'), allowedB.size);
    assert.ok(await visibleAtom('B'), 'the highlighted chain still has a visible click target');
    assert.deepEqual(await formValues(), confirmedForm);
    assert.deepEqual(await evalPage('smokeViewer.getView()'), confirmedCamera);
    await readCard('B', detail, 'click()');
    assert.equal(await readCard('B', detail, 'ariaPressed'), 'false');
    assert.equal(await readCard('B', '.hotspot-picker-mount', 'style.backgroundImage'), '');
    assert.equal(await readCard('B', '[data-picker-atomic-legend]', 'hidden'), true);
    assert.equal(await readCard('B', '[data-picker-legend]', 'hidden'), false);
    const toggleRibbons = () => evalPage(`document.querySelector('#cardB [data-picker-ribbons]').click()`);
    await toggleRibbons();
    assert.equal(await evalPage('smokeViewer.shapes.filter(Boolean).length'), 0);
    assert.equal(await readCard('B', '[data-picker-legend]', 'hidden'), true);
    assert.equal(await evalPage('smokeViewer.clickables.length'), allowedB.size);
    await toggleRibbons();
    assert.equal(await evalPage('smokeViewer.shapes.filter(Boolean).length'), ribbonCount);
    assert.equal(await readCard('B', '[data-picker-legend]', 'hidden'), false);
    assert.deepEqual(await formValues(), confirmedForm);
    assert.deepEqual(await evalPage('smokeViewer.getView()'), confirmedCamera);
    const interactionMode = mode => evalPage(`(() => {
      const select = document.querySelector('#cardB [data-picker-granularity]');
      select.value = ${JSON.stringify(mode)};
      select.dispatchEvent(new Event('change', {bubbles: true}));
    })()`);
    const tooltip = '.hotspot-picker-stage [data-picker-tooltip]';
    const hoverAtom = async ({x, y}) => {
      await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x, y});
      const label = await waitFor(async () => {
        if (await readCard('B', tooltip, 'hidden')) return false;
        return readCard('B', tooltip, 'textContent');
      }, 'atom details beside the pointer');
      assert.ok(await evalPage(`(async () => {
        await new Promise(requestAnimationFrame);
        const stage = document.querySelector('#cardB .hotspot-picker-stage');
        const tip = stage.querySelector('[data-picker-tooltip]');
        const box = stage.getBoundingClientRect(), note = tip.getBoundingClientRect();
        return note.width > 0 && note.height > 0 && note.left >= box.left && note.right <= box.right &&
          note.top >= box.top && note.bottom <= box.bottom && getComputedStyle(tip).pointerEvents === 'none' &&
          document.elementFromPoint(${x}, ${y}) === smokeViewer.getCanvas();
      })()`), 'tooltip fits inside its viewer and never intercepts the mouse');
      assert.deepEqual(await formValues(), confirmedForm, 'hover leaves picks and opt-in unchanged');
      return label;
    };
    const leaveStage = async () => {
      await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: 0, y: 0});
      await waitFor(() => readCard('B', tooltip, 'hidden'), 'atom details hidden on pointer leave');
    };
    await interactionMode('inspect');
    const partnerPoint = await visibleAtom('A');
    assert.ok(partnerPoint && !allowedB.has(partnerPoint.serial), 'partner chain is visible for inspection');
    const partnerHover = await hoverAtom(partnerPoint);
    assert.equal(await readCard('B', '[data-picker-inspection]', 'hidden'), true, 'hover does not pin inspection');
    await click(partnerPoint);
    const partnerInfo = await waitFor(async () => {
      if (await readCard('B', '[data-picker-inspection]', 'hidden')) return false;
      return readCard('B', '[data-picker-inspection]', 'textContent');
    }, 'inspected partner in the verified complex');
    assert.ok(partnerInfo.includes('Atom ' + partnerPoint.name), partnerInfo);
    assert.match(partnerInfo, /Chain A\b/);
    assert.equal(partnerHover, partnerInfo, 'hover and click describe the same inspected atom');
    await leaveStage();
    assert.deepEqual(await formValues(), confirmedForm);
    await interactionMode('atom');
    assert.equal(await readCard('B', '[data-picker-inspection]', 'hidden'), true);
    assert.equal(await evalPage('smokeViewer.clickables.every(atom => atom.lchain === "B")'), true);
    assert.deepEqual(await evalPage('smokeViewer.getView()'), confirmedCamera);
    assert.deepEqual(await formValues(), confirmedForm);
    const atomPoint = await visibleAtom('B');
    assert.ok(atomPoint, 'an eligible atom is visible in pick mode');
    const atomHover = await hoverAtom(atomPoint);
    assert.ok(atomHover.includes('Atom ' + atomPoint.name), atomHover);
    assert.match(atomHover, /Chain B\b/);
    await leaveStage();
    await click(point, 'right');
    await click(point, 'middle');
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft, 'camera buttons must not edit the draft');
    await evalPage(`(() => {
      const mode = document.querySelector('#cardB [data-picker-granularity]');
      mode.value = 'area';
      mode.dispatchEvent(new Event('change', {bubbles: true}));
    })()`);
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: 0, y: 0});
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: point.x, y: point.y});
    const areaPreview = await waitFor(async () => {
      if (await readCard('B', '[data-picker-preview]', 'hidden')) return false;
      return readCard('B', '[data-picker-preview]', 'textContent');
    }, 'native 3Dmol area hover');
    // An earlier selection changes glyph size and can change which atom is under
    // the pixel. Use the current physical hit to calculate and verify the area.
    const hoverSerial = await evalPage('smokeViewer.current_hover.serial');
    const center = manifest('B').atoms.find(row => row[0] === hoverSerial);
    assert.ok(center, 'the native hover hits an eligible atom');
    const expectedArea = manifest('B').atoms.filter(row => row.slice(4, 7).reduce(
      (sum, coordinate, index) => sum + (coordinate - center[index + 4]) ** 2, 0) <= 16).map(row => row[0]);
    assert.ok(expectedArea.length > 1);
    const additions = expectedArea.filter(serial => serial !== point.serial);
    assert.match(areaPreview, new RegExp(`\\badd ${additions.length} atom`));
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft, 'hover must not edit picks');
    await click(point);
    const combined = [point.serial, ...additions].sort((a, b) => a - b);
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), `${'b'.repeat(64)}|${combined.join(',')}`);
    await evalPage(`document.querySelector('#cardB [data-picker-undo]').click()`);
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft);
    const camera = await evalPage(`smokeViewer.getView()`);
    await open('A');
    try { await ready('A'); }
    catch (error) { throw new Error(`Chain A did not become actionable: ${await status('A')}`, {cause: error}); }
    assert.equal(await readCard('B', 'details', 'open'), false);
    assert.equal(await evalPage(`smokeViewers.size`), 1);
    assert.equal(await evalPage(`document.querySelectorAll('canvas').length`), 1);
    assert.match(await readCard('B', '[data-picker-summary]', 'textContent'), /Opted in/);
    await open('B');
    await ready('B');
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft);
    assert.equal(await readCard('B', '[data-picker-use]', 'checked'), true);
    assert.deepEqual(await evalPage(`smokeViewer.getView()`), camera);
    const lossExtension = await evalPage(`(() => {
      window.smokeGl = smokeViewer.getRenderer().getContext();
      window.smokeContextLoss = smokeGl.getExtension('WEBGL_lose_context');
      if (!smokeContextLoss) return false;
      smokeContextLoss.loseContext();
      return true;
    })()`);
    if (lossExtension) {
      await waitFor(async () => await readCard('B', '[data-picker-retry]', 'hidden') === false,
        'retry affordance after real WebGL context loss');
      assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft);
      await evalPage(`document.querySelector('#cardB [data-picker-retry]').click()`);
      await ready('B');
      await waitFor(async () =>
        await evalPage('!smokeViewer.getRenderer().getContext().isContextLost()') && (await drawnPixels()) > 25,
        'Retry restores visible WebGL drawing');
      assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft);
      assert.equal(await readCard('B', '[data-picker-use]', 'checked'), true);
      assert.equal(await evalPage(`smokeViewers.size`), 1);
      assert.equal(await evalPage(`document.querySelectorAll('canvas').length`), 1);
    }
    assert.ok(progressReports > 0);
    assert.equal(evidenceRequests, 0, 'unchanged initial evidence should never be re-fetched');
    revision++;
    await waitFor(() => heldEvidence, 'automatic retry after an unavailable evidence response');
    assert.equal(await evalPage(`document.querySelector('[data-hotspot-delay]').hidden`), false);
    const beforeCitationReview = await formValues();
    await evalPage(`document.querySelector('#cardB [data-citation-review]').click()`);
    assert.deepEqual(await formValues(), beforeCitationReview);
    await evalPage(`(() => {
      const box = document.querySelector('#cardB [data-hotspot-choice]');
      box.click();
      box.focus({preventScroll: true});
    })()`);
    heldEvidence.end(JSON.stringify({token: 'smoke', revision, cards: {A: evidence('A', revision), B: evidence('B', revision)}}));
    await waitFor(() => readCard('B', '[data-hotspot-evidence] p', 'textContent').then(text => text === 'Evidence revision 1'),
      'evidence revision visible in the live card');
    assert.equal(await evalPage(`document.activeElement === document.querySelector('#cardB [data-hotspot-choice]')`), true);
    assert.equal(await readCard('B', '[data-hotspot-choice]', 'checked'), true);
    assert.equal(await readCard('B', '[data-citation-review]', 'checked'), true);
    assert.equal(await readCard('A', '[data-citation-review]', 'checked'), false);
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft);
    assert.equal(await readCard('B', '[data-picker-use]', 'checked'), true);
    assert.equal(await evalPage(`document.querySelector('[data-hotspot-delay]').hidden`), true);
    const afterEvidenceRefresh = await formValues();
    await selectRecommended();
    assert.deepEqual(await formValues(), afterEvidenceRefresh, 'another request preserves a confirmed shape and site');
    const afterRefresh = progressReports;
    await waitFor(() => progressReports >= afterRefresh + 2, 'steady progress polling after evidence recovery');
    assert.equal(evidenceRequests, 3, 'two failed requests and one recovery for the changed revision');
    await send('Emulation.setTouchEmulationEnabled', {enabled: true, maxTouchPoints: 2});
    const secondContact = {...contact, id: 2, x: contact.x + 22};
    await touch('touchStart', [contact, secondContact]);
    await touch('touchMove', [contact, {...secondContact, x: secondContact.x + 13}]);
    await touch('touchEnd', []);
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), draft, 'pinching must not change opted-in picks');
    await evalPage(`document.querySelector('#cardB input[name="hotspot_none"]').click()`);
    assert.equal(await readCard('B', '[data-hotspot-choice]', 'checked'), false);
    assert.equal(await readCard('B', '[data-citation-review]', 'checked'), true, 'review stays when generation is declined');
    assert.equal(await evalPage(`new FormData(document.querySelector('form')).has('hotspot_pick_use_B')`), false);
    assert.match(await readCard('B', '[data-picker-summary]', 'textContent'), /Draft/);

    const beforeEvidenceInspection = await formValues();
    await evalPage(`document.querySelector('#cardB [data-hotspot-highlight]').click()`);
    assert.match(await readCard('B', '[data-picker-evidence]', 'textContent'), /1 atom highlighted/);
    const highlightedRows = await evalPage(`smokeModel.selectedAtoms({}).filter(
      atom => atom.style.sphere?.color === '#14765d' || atom.style.sphere?.color === 0x14765d).map(atom => atom.serial)`);
    assert.deepEqual(highlightedRows, [highlightRow[0]]);
    assert.deepEqual(await formValues(), beforeEvidenceInspection);

    const chooseInspectionRadius = (chain, size) => evalPage(`(() => {
      const radius = document.querySelector('#card${chain} [data-picker-inspection-radius]');
      radius.value = '${size}';
      radius.dispatchEvent(new Event('change', {bubbles: true}));
      return smokeViewer.shapes.filter(Boolean).length;
    })()`);
    const buttonB = key => evalPage(`document.querySelector('#cardB [data-picker-${key}]').click()`);
    await send('Emulation.setTouchEmulationEnabled', {enabled: false});
    await buttonB('clear');
    await interactionMode('inspect');
    await buttonB('reset');
    const firstHotspot = await visibleAtom('B');
    assert.ok(firstHotspot, 'eligible atom visible in Inspect');
    await click(firstHotspot);
    await buttonB('add');
    const firstDraft = `${'b'.repeat(64)}|${firstHotspot.serial}`;
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), firstDraft);
    assert.equal(await readCard('B', '[data-picker-use]', 'checked'), false);
    const cells = manifest('B').atoms;
    const distance = (a, b) => Math.hypot(a[4] - b[4], a[5] - b[5], a[6] - b[6]);
    const firstCell = cells.find(row => row[0] === firstHotspot.serial);
    const disjoint = cells.filter(row => distance(row, firstCell) > 2).map(row => row[0]);
    const nextHotspot = await visibleAtom('B', disjoint);
    assert.ok(nextHotspot, 'a visible second region excludes the original hotspot');
    await click(nextHotspot);
    assert.equal(await chooseInspectionRadius('B', 2), ribbonCount + 1);
    await toggleRibbons();
    assert.equal(await evalPage('smokeViewer.shapes.filter(Boolean).length'), 1, 'inspection sphere stays visible');
    await toggleRibbons();
    assert.equal(await evalPage('smokeViewer.shapes.filter(Boolean).length'), ribbonCount + 1);
    const origin = cells.find(row => row[0] === nextHotspot.serial);
    const near = cells.filter(row => distance(row, origin) <= 2);
    assert.ok(near.length > 1, 'the inspected region contains multiple eligible atoms');
    const union = [...new Set([firstHotspot.serial, ...near.map(row => row[0])])].sort((a, b) => a - b);
    await buttonB('add');
    assert.equal(await readCard('B', '[data-picker-value]', 'value'), `${'b'.repeat(64)}|${union.join(',')}`);
    await buttonB('use');
    const addedForm = await formValues();
    await buttonB('reset');
    assert.deepEqual(await formValues(), addedForm, 'reset retains the multi-hotspot draft and its opt-in');
    const removeAtom = await visibleAtom('B', union);
    assert.ok(removeAtom, 'a previously selected atom remains visible after reset');
    await click(removeAtom);
    await buttonB('remove');
    const retained = union.filter(serial => serial !== removeAtom.serial);
    const retainedForm = new Map(await formValues());
    assert.equal(retainedForm.get('hotspot_pick_B'), `${'b'.repeat(64)}|${retained.join(',')}`);
    assert.equal(retainedForm.get('hotspot_pick_use_B'), 'yes');
    const retainedSlab = await evalPage("smokeViewerFor('B').getSlab()");

    inspectLigand = true;
    await open('A');
    await waitFor(() => evalPage(`smokeViewer.clickables.length === 4 &&
      smokeViewer.clickables.every(atom => atom.resn === 'EDO')`), 'ligand atoms available for inspection');
    assert.equal(await readCard('A', '[data-picker-display]', 'hidden'), true);
    assert.ok(await withoutVisible('A'), 'a structure without ribbons still has its hotspot control');
    assert.equal(await evalPage('smokeViewer.shapes.filter(Boolean).length'), 0);
    const ligandPoint = await visibleAtom();
    assert.ok(ligandPoint, 'visible ligand atom with a real raycast hit');
    await click(ligandPoint);
    const inspected = await waitFor(async () => {
      if (await readCard('A', '[data-picker-inspection]', 'hidden')) return false;
      return readCard('A', '[data-picker-inspection]', 'textContent');
    }, 'inspected ligand atom label');
    assert.ok(inspected.includes('Atom ' + ligandPoint.name), inspected);
    assert.match(inspected, /Residue EDO 17/);
    const ligandCamera = await evalPage('smokeViewer.getView()');
    const beforeInspectionRadius = await formValues();
    assert.equal(await chooseInspectionRadius('A', 4), 1);
    assert.deepEqual(await evalPage('smokeViewer.getView()'), ligandCamera);
    assert.equal(await chooseInspectionRadius('A', 2), 1);
    assert.deepEqual(await formValues(), beforeInspectionRadius);
    assert.equal(await chooseInspectionRadius('A', 0), 0);
    assert.equal(await readCard('A', '[data-picker-inspection]', 'textContent'), inspected);
    assert.equal(await readCard('A', '[data-picker-use]', 'disabled'), true);
    assert.equal(await readCard('A', '[data-picker-value]', 'value'), '');
    assert.equal(await evalPage(`new FormData(document.querySelector('form')).has('hotspot_pick_use_A')`), false);

    // Restore the two protein fixtures after the single-view and ligand checks.
    // Resolve each live viewer through its card, regardless of which request finished last.
    inspectLigand = false;
    await open('B');
    await ready('B');
    const toggleAll = () => evalPage(`document.querySelector('[data-picker-show-all]').click()`);
    const paint = () => evalPage('new Promise(done => requestAnimationFrame(() => requestAnimationFrame(() => done(true))))');
    const draftOf = chain => readCard(chain, '[data-picker-value]', 'value');
    const orangePixels = (chain, {x, y}) => evalPage(`(() => {
      const canvas = smokeViewerFor('${chain}').getCanvas();
      const box = canvas.getBoundingClientRect();
      const probe = document.createElement('canvas');
      probe.width = probe.height = 24;
      const ctx = probe.getContext('2d');
      ctx.drawImage(canvas, box.left - ${x} + 12, box.top - ${y} + 12, box.width, box.height);
      const pixels = ctx.getImageData(0, 0, 24, 24).data;
      let count = 0;
      for (let i = 0; i < pixels.length; i += 4) {
        if (pixels[i] > pixels[i + 1] + 35 && pixels[i + 1] > pixels[i + 2] + 20) count++;
      }
      return count;
    })()`);
    await toggleAll();
    await Promise.all([ready('A'), ready('B')]);
    await evalPage(`document.querySelector('#cardB canvas').scrollIntoView({block: 'center'})`);
    await paint();
    assert.ok(await evalPage(`(() => {
      const a = smokeViewerFor('A'), b = smokeViewerFor('B');
      if (!a || !b || a === b) return false;
      if (b.getCanvas().getBoundingClientRect().right >= a.getCanvas().getBoundingClientRect().left) return false;
      return [a, b].every(v => {
        const canvas = v.getCanvas(), box = canvas.getBoundingClientRect();
        return canvas.closest('details').open && box.width > 100 && box.height > 100 &&
          box.bottom > 0 && box.top < innerHeight && !v.getRenderer().getContext().isContextLost();
      });
    })()`), 'both downloaded structures have live WebGL canvases displayed side by side');
    assert.deepEqual(await evalPage("smokeViewerFor('B').getSlab()"), retainedSlab,
      'returning from a small ligand restores the protein clipping planes along with its camera');
    for (const chain of ['A', 'B']) {
      assert.ok(await drawnPixels(chain) > 25, `chain ${chain} draws in its own pane`);
    }
    assert.equal(await draftOf('B'), retainedForm.get('hotspot_pick_B'));
    assert.equal(await draftOf('A'), '');
    await interactionMode('area');
    await paint();
    const before = await evalPage('smokeCalls');
    assert.ok(before.setStyle > 0 && before.createMolObj > 0, 'instrumented the real CIF geometry');
    const pointB = await visibleAtom('B', null, 'B');
    assert.ok(pointB, 'visible hit in the B pane');
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: 0, y: 0});
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: pointB.x, y: pointB.y});
    await waitFor(async () => !await readCard('B', '[data-picker-preview]', 'hidden'), 'area hover in the B pane');
    await paint();
    assert.equal(await draftOf('B'), retainedForm.get('hotspot_pick_B'));
    assert.deepEqual(await evalPage('smokeCalls'), before, 'hover leaves both base meshes intact');
    await click(pointB);
    await paint();
    const updatedB = await draftOf('B');
    assert.notEqual(updatedB, retainedForm.get('hotspot_pick_B'));
    assert.equal(await draftOf('A'), '', 'a click in B cannot select anything in A');
    const pointA = await visibleAtom('A', null, 'A');
    assert.ok(pointA, 'visible hit in the A pane');
    const beforePick = await orangePixels('A', pointA);
    await click(pointA);
    await paint();
    assert.ok(await orangePixels('A', pointA) > beforePick, 'orange selection appears at the click in pane A');
    assert.equal(await draftOf('A'), `${'a'.repeat(64)}|${pointA.serial}`);
    assert.equal(await draftOf('B'), updatedB, 'a click in A preserves the B draft');
    assert.deepEqual(await evalPage('smokeCalls'), before, 'clicks leave both base meshes intact');
    assert.ok(await orangePixels('B', pointB) > 0, 'B still shows orange after the click in pane A');
    const gridForm = await formValues();
    await toggleAll();
    await waitFor(() => evalPage(`document.querySelectorAll('details[open] .hotspot-picker-stage canvas').length < 2`),
      'leaving simultaneous display');
    assert.deepEqual(await formValues(), gridForm, 'switching back keeps independent drafts and opt-ins');
    assert.deepEqual(exceptions, []);

    // An independent page exercises more cards than the live WebGL viewer pool holds.
    revision = 0;
    await send('Page.navigate', {url: `http://127.0.0.1:${port}/gallery`});
    await waitFor(() => evalPage(`document.querySelectorAll('details[data-hotspot-picker]').length === 8`),
      'eight-card gallery');
    const linkedCounts = await evalPage(`(() => {
      const form = document.querySelector('form');
      const fields = [...form.querySelectorAll('[data-generation-count]')];
      const labelled = fields.every(field => !field.disabled && field.offsetWidth > 0 &&
        field.labels[0].textContent === 'Generations per structure' &&
        field.getAttribute('aria-labelledby').split(' ').every(id => field.closest('article').contains(document.getElementById(id))));
      const change = value => {
        const field = fields.at(-1);
        field.value = value;
        field.dispatchEvent(new Event('input', {bubbles: true}));
        return [fields.every(input => input.value === value), form.checkValidity(),
          new FormData(form).getAll('generations_per_structure')];
      };
      return [fields.length, labelled, change('0'), change('1.5'), change('3')];
    })()`);
    assert.deepEqual(linkedCounts, [8, true, [true, true, ['0']], [true, false, ['1.5']], [true, true, ['3']]]);
    await selectRecommended();
    assert.equal(await readCard('B', '[data-picker-toggle-recommended]', 'textContent'), 'Clear recommended site');
    await selectRecommended();
    assert.deepEqual(await submittedSites(), []);
    await buttonB('toggle-recommended');
    assert.deepEqual(await submittedSites(), [['hotspot_site_B', 'fixture-B']]);
    await buttonB('edit-recommended');
    await ready('B');
    assert.equal(await draftOf('B'), 'b'.repeat(64) + '|' + highlightRow[0]);
    assert.deepEqual(await submittedSites(), [], 'editing removes the full-site checkbox');
    assert.equal(await readCard('B', '[data-picker-use]', 'checked'), false);
    await buttonB('undo');
    assert.equal(await draftOf('B'), '');
    assert.deepEqual(await submittedSites(), [['hotspot_site_B', 'fixture-B']], 'undo restores the original site');
    await buttonB('toggle-recommended');
    assert.deepEqual(await submittedSites(), []);
    await evalPage("document.querySelector('#cardB summary').scrollIntoView()");
    await paint();
    const initialHit = await visibleAtom('B', null, 'B');
    assert.ok(initialHit, 'initial gallery card is interactive');
    await click(initialHit);
    await buttonB('use');
    await buttonB('focus');
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: 0, y: 0});
    await paint();
    const savedCamera = await evalPage("smokeViewerFor('B').getView()");
    const galleryForm = await formValues();
    await toggleAll();
    const galleryReady = () => evalPage(`document.querySelectorAll('details[open] .hotspot-picker-stage canvas').length === 8 &&
      document.querySelectorAll('.hotspot-picker-snapshot canvas').length === 2 && smokeViewers.size === 6`);
    await waitFor(galleryReady, 'six live viewers and two snapshots');
    await paint();
    for (const id of gallery) assert.ok(await drawnPixels(id) > 25, `gallery card ${id} shows a structure`);
    assert.ok(await evalPage("Boolean(smokeViewerFor('B'))"), 'background loading protects the active view');
    const activate = await evalPage(`(() => {
      const button = document.querySelector('.hotspot-picker-snapshot');
      const id = button.closest('article').dataset.hotspotSelector;
      button.click();
      return id;
    })()`);
    await ready(activate);
    assert.ok(await evalPage(`document.querySelector('#cardB .hotspot-picker-snapshot canvas')?.clientWidth > 100`),
      'the oldest live view was replaced by a visible snapshot');
    await evalPage(`document.querySelector('#cardB .hotspot-picker-snapshot').click()`);
    await ready('B');
    await paint();
    assert.ok(await galleryReady(), 'activating a snapshot reuses an existing viewer');
    assert.deepEqual(await evalPage("smokeViewerFor('B').getView()"), savedCamera, 'the focused camera returns');
    assert.deepEqual(await formValues(), galleryForm, 'reopening a snapshot restores its draft and opt-in');
    assert.deepEqual(exceptions, []);
    const summary = {browser: await evalPage('navigator.userAgent'), rendered, ribbonCount, realMousePick: point.serial,
      areaHoverAndUndo: true, areaAtomCount: expectedArea.length, oneViewer: true, oneCanvas: true,
      simultaneousViews: 2, independentDrafts: true, baseRebuildsOnHoverAndClick: 0,
      galleryCards: gallery.length, liveViewers: 6, snapshotReactivated: true, recommendationEditAndUndo: true,
      restoredDraftOptInAndCamera: true, recoveredActualContextLoss: lossExtension, batchRecommendationsPreservedForm: true,
      inspectedLigand: inspected, inspectedPartner: partnerInfo, inspectionRadiusToggled: true,
      inspectedEvidenceAtom: highlightRow[0], manualHotspotAtomsRetained: retained.length,
      cameraButtonsPreservedDraft: true, touchTapAndPinch: true, evidenceRecoveredWithFocusAndPicks: true, evidenceRequests, exceptions};
    console.log(JSON.stringify(summary, null, 2));
  } catch (error) {
    console.error(error);
    if (stderr) console.error(stderr);
    process.exitCode = 1;
  } finally {
    if (closeBrowser) await Promise.race([closeBrowser().catch(() => {}), delay(1500)]);
    if (ws) ws.close();
    if (browser.exitCode === null) browser.kill();
    await Promise.race([browserClosed, delay(1500)]);
    server.closeAllConnections();
    await new Promise(resolve => server.close(resolve));
    // Only delete this smoke's directly-created profile, including on Windows.
    const actualProfile = realpathSync(profile);
    assert.equal(dirname(actualProfile), profileRoot);
    assert.ok(basename(actualProfile).startsWith(profilePrefix));
    await rm(actualProfile, {recursive: true, force: true, maxRetries: 3, retryDelay: 150});
  }
}
