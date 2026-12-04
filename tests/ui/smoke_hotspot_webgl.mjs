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
  const pickerScript = /^PICKER_SCRIPT = r"""\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
  const ui = readFileSync(join(root, 'src/rfproteina/disease/ui.py'), 'utf8');
  const pageScript = /^_PAGE_SCRIPT = """\r?\n([\s\S]*?)^"""/m.exec(ui)?.[1].replaceAll('\\\\', '\\');
  const css = /^PICKER_STYLE = """\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
  const template = /^    return f"""\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
  assert.ok(pageScript && pickerScript && css && template, 'load production markup, styles, and scripts');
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
  const manifest = chain => ({cif, sha256, view_id: chain.toLowerCase().repeat(64), notice: '',
    atoms: rows.flatMap((row, serial) => row.label_asym_id === chain && row.group_PDB === 'ATOM' &&
      /^\d+$/.test(row.label_seq_id) && row.type_symbol !== 'H' ? [[serial, Number(row.label_seq_id),
        row.label_atom_id, row.label_comp_id, Number(row.Cartn_x), Number(row.Cartn_y), Number(row.Cartn_z), chain]] : [])});
  const allowedB = new Set(manifest('B').atoms.map(row => row[0]));
  const highlightRow = manifest('B').atoms.find(row => row[2] === 'O');
  const site = {sha256, chain: 'B', title: 'Fixture interface',
    positions: [{label_seq_id: highlightRow[1], label_atom_ids: [highlightRow[2]]}]};
  const evidence = (chain, revision) => `<p>Evidence revision ${revision}</p>` +
    (chain === 'B' ? `<button type="button" data-hotspot-highlight='${JSON.stringify(site)}'>Inspect in 3D</button>` : '') +
    `<label><input data-citation-review type="checkbox" value="review-${chain.toLowerCase().repeat(64)}">Mark citation for review</label>` +
    `<label><input data-hotspot-choice ${chain === 'B' ? 'data-hotspot-recommended' : ''} type="checkbox" ` +
    `name="hotspot_site_${chain}" value="fixture-${chain}">Use for this structure</label>`;
  const renderCard = chain => {
    const values = {endpoint: `/structure/hotspot/smoke/${chain}`, mode: 'pick',
      label: 'View 3D atoms and pick hotspots', opt_in_visibility: ' hidden', badge: '',
      status: 'Open to load the downloaded CIF.', key: chain, checked: '', disabled: ' disabled',
      'escape(draft, quote=True)': ''};
    const markup = template.replace(/\{([^{}]+)\}/g, (_, key) => {
      assert.ok(Object.hasOwn(values, key), `unexpected Python renderer field ${key}`);
      return values[key];
    });
    return `<section id="card${chain}" data-hotspot-selector="${chain}">${markup}` +
      `<div data-hotspot-evidence>${evidence(chain, 0)}</div>` +
      `<input type="hidden" data-hotspot-declined name="hotspot_declined_${chain}" value="">` +
      `<input type="checkbox" name="hotspot_none" value="${chain}"></section>`;
  };
  const html = `<!doctype html><meta charset="utf-8"><title>Reviewed CIF picker smoke</title>` +
    `<style>body {max-width: 1000px; margin: 15px auto; font-family: sans-serif;} ${css}</style>` +
    `<form data-step="1"><div data-hotspot-preview="smoke" data-hotspot-revision="0">` +
    `<button type="button" data-hotspot-select-recommended>Select recommended hotspots</button>` +
    `<p data-hotspot-recommendation-status role="status"></p>` +
    `<div role="status"><p data-hotspot-delay hidden>Evidence updates delayed</p></div>${renderCard('B')}${renderCard('A')}</div></form>` +
    `<script>${pageScript}</script><script>${pickerScript}</script>`;

  // Observe real viewer objects without replacing model parsing, rendering, raycasting, or event handlers.
  const instrument = `\n;(() => {
    window.smokeViewers = new Set();
    const original = $3Dmol.GLViewer.prototype.addModel;
    $3Dmol.GLViewer.prototype.addModel = function(...args) {
      window.smokeViewers.add(this);
      window.smokeViewer = this;
      window.smokeModel = original.apply(this, args);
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
    if (route === '/') {
      response.setHeader('Content-Type', 'text/html; charset=utf-8');
      return response.end(html);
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
    if (route === '/structure/hotspot/smoke/A' || route === '/structure/hotspot/smoke/B') {
      response.setHeader('Content-Type', 'application/json; charset=utf-8');
      if (inspectLigand && route.endsWith('/A')) {
        return response.end(JSON.stringify({cif: ligandCif, sha256: createHash('sha256').update(ligandCif).digest('hex'),
          atoms: [], view_id: null, notice: 'View only.'}));
      }
      return response.end(JSON.stringify({...manifest(route.at(-1)), inspection_atoms: route.endsWith('/B') ? [highlightRow] : []}));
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
    const drawnPixels = () => evalPage(`(() => {
      const probe = document.createElement('canvas');
      probe.width = probe.height = 96;
      const ctx = probe.getContext('2d');
      ctx.fillStyle = 'white';
      ctx.fillRect(0, 0, 96, 96);
      ctx.drawImage(smokeViewer.getCanvas(), 0, 0, 96, 96);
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
    const selectRecommended = () => evalPage(`document.querySelector('[data-hotspot-select-recommended]').click()`);
    const submittedSites = () => evalPage(`Array.from(new FormData(document.querySelector('form')))
      .filter(([name]) => name.startsWith('hotspot_site_'))`);
    assert.deepEqual(await submittedSites(), []);
    await selectRecommended();
    assert.deepEqual(await submittedSites(), [['hotspot_site_B', 'fixture-B']]);
    await evalPage(`document.querySelector('#cardB [data-hotspot-choice]').click()`);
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
    const visibleAtom = (chain = null) => evalPage(`(() => {
      for (const atom of smokeViewer.clickables) {
        if (${JSON.stringify(chain)} && atom.lchain !== ${JSON.stringify(chain)}) continue;
        const pos = smokeViewer.modelToScreen(atom);
        if (document.elementFromPoint(pos.x - scrollX, pos.y - scrollY) !== smokeViewer.getCanvas()) continue;
        const {x, y} = smokeViewer.mouseXY(pos.x, pos.y);
        const hit = smokeViewer.targetedObjects(x, y, smokeViewer.clickables)[0]?.clickable;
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
    const interactionMode = mode => evalPage(`(() => {
      const select = document.querySelector('#cardB [data-picker-granularity]');
      select.value = ${JSON.stringify(mode)};
      select.dispatchEvent(new Event('change', {bubbles: true}));
    })()`);
    await interactionMode('inspect');
    const partnerPoint = await visibleAtom('A');
    assert.ok(partnerPoint && !allowedB.has(partnerPoint.serial), 'partner chain is visible for inspection');
    await click(partnerPoint);
    const partnerInfo = await waitFor(async () => {
      if (await readCard('B', '[data-picker-inspection]', 'hidden')) return false;
      return readCard('B', '[data-picker-inspection]', 'textContent');
    }, 'inspected partner in the verified complex');
    assert.ok(partnerInfo.includes('Atom ' + partnerPoint.name), partnerInfo);
    assert.match(partnerInfo, /Chain A\b/);
    assert.deepEqual(await formValues(), confirmedForm);
    await interactionMode('atom');
    assert.equal(await readCard('B', '[data-picker-inspection]', 'hidden'), true);
    assert.equal(await evalPage('smokeViewer.clickables.every(atom => atom.lchain === "B")'), true);
    assert.deepEqual(await evalPage('smokeViewer.getView()'), confirmedCamera);
    assert.deepEqual(await formValues(), confirmedForm);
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

    inspectLigand = true;
    await open('A');
    await waitFor(() => evalPage(`smokeViewer.clickables.length === 4 &&
      smokeViewer.clickables.every(atom => atom.resn === 'EDO')`), 'ligand atoms available for inspection');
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
    const chooseInspectionRadius = size => evalPage(`(() => {
      const radius = document.querySelector('#cardA [data-picker-inspection-radius]');
      radius.value = '${size}';
      radius.dispatchEvent(new Event('change', {bubbles: true}));
      return smokeViewer.shapes.filter(Boolean).length;
    })()`);
    assert.equal(await chooseInspectionRadius(4), 1);
    assert.deepEqual(await evalPage('smokeViewer.getView()'), ligandCamera);
    assert.equal(await chooseInspectionRadius(2), 1);
    assert.deepEqual(await formValues(), beforeInspectionRadius);
    assert.equal(await chooseInspectionRadius(0), 0);
    assert.equal(await readCard('A', '[data-picker-inspection]', 'textContent'), inspected);
    assert.equal(await readCard('A', '[data-picker-use]', 'disabled'), true);
    assert.equal(await readCard('A', '[data-picker-value]', 'value'), '');
    assert.equal(await evalPage(`new FormData(document.querySelector('form')).has('hotspot_pick_use_A')`), false);
    assert.deepEqual(exceptions, []);
    const summary = {browser: await evalPage('navigator.userAgent'), rendered, realMousePick: point.serial,
      areaHoverAndUndo: true, areaAtomCount: expectedArea.length, oneViewer: true, oneCanvas: true,
      restoredDraftOptInAndCamera: true, recoveredActualContextLoss: lossExtension, batchRecommendationsPreservedForm: true,
      inspectedLigand: inspected, inspectedPartner: partnerInfo, inspectionRadiusToggled: true,
      inspectedEvidenceAtom: highlightRow[0],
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
