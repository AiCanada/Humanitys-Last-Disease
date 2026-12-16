// Node 22+ and a running local game UI. Allows local GETs and stubs AI requests.
import assert from 'node:assert/strict';
import {spawn} from 'node:child_process';
import {EventEmitter, once} from 'node:events';
import {mkdtempSync, readFileSync, realpathSync} from 'node:fs';
import {rm} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {dirname, join, resolve} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';

const chrome = process.argv[2] ?? process.env.CHROME_BINARY;
const port = Number(process.argv[3] ?? 4174);
if (!chrome || chrome === '--help') {
  console.log('Usage: node game-ui/smoke.mjs <chromium executable> [port] [--movie]');
  if (!chrome) process.exitCode = 2;
} else {
  assert.ok(Number.isInteger(port) && port > 0 && port <= 65535, 'Expected a local port number');
  await smoke(resolve(chrome), new URL(`http://127.0.0.1:${port}/`));
}

async function smoke(binary, url) {
  const root = realpathSync(tmpdir());
  const profile = mkdtempSync(join(root, 'human-ui-smoke-'));
  const browser = spawn(binary, [
    '--headless=new', '--remote-debugging-address=127.0.0.1', '--remote-debugging-port=0',
    `--user-data-dir=${profile}`, '--disable-background-networking', '--disable-component-update',
    '--disable-sync', '--disable-extensions', '--no-first-run', '--no-default-browser-check',
    '--no-proxy-server', '--host-resolver-rules=MAP * ~NOTFOUND, EXCLUDE 127.0.0.1', 'about:blank',
  ], {stdio: 'ignore', windowsHide: true});
  const closed = new Promise(done => browser.once('close', done).once('error', done));
  let socket;
  try {
    let debugPort;
    for (let attempt = 0; !debugPort && attempt < 150 && browser.pid; attempt++) {
      await delay(100);
      try {
        debugPort = Number(readFileSync(join(profile, 'DevToolsActivePort'), 'utf8').split('\n')[0]);
      } catch (error) {
        if (error.code !== 'ENOENT') throw error;
      }
    }
    assert.ok(debugPort, 'Could not start headless Chrome');
    const targets = await fetch(`http://127.0.0.1:${debugPort}/json/list`).then(r => r.json());
    const endpoint = new URL(targets.find(t => t.type === 'page').webSocketDebuggerUrl);
    assert.equal(endpoint.origin, `ws://127.0.0.1:${debugPort}`);
    socket = new WebSocket(endpoint);
    await once(socket, 'open', {signal: AbortSignal.timeout(10000)});
    const events = new EventEmitter();
    let id = 0, errors = 0;
    const aiRequests = [];
    const saveRequests = [];
    function send(method, params = {}) {
      socket.send(JSON.stringify({id: ++id, method, params}));
    }
    async function call(method, params, timeout = 20000) {
      send(method, params);
      const [reply] = await once(events, String(id), {signal: AbortSignal.timeout(timeout)});
      const error = reply.error?.message || reply.result?.exceptionDetails?.exception?.description;
      assert.ok(!reply.error && !reply.result?.exceptionDetails, `Failed browser command ${method}${error ? `\n${error}` : ''}`);
      return reply.result;
    }
    socket.onmessage = event => {
      const message = JSON.parse(event.data);
      if (message.method === 'Runtime.exceptionThrown') errors++;
      if (message.method === 'Fetch.requestPaused') {
        const {request, requestId} = message.params;
        const target = new URL(request.url);
        const stub = (value, responseCode = 200) => send('Fetch.fulfillRequest', {
          requestId, responseCode, responseHeaders: [{name: 'Content-Type', value: 'application/json'}],
          body: Buffer.from(JSON.stringify(value)).toString('base64'),
        });
        if (target.origin === url.origin && request.method === 'GET' &&
            ['/api/starts', '/api/plan'].includes(target.pathname)) {
          stub({}, 404);
        } else if (target.origin === url.origin && request.method === 'GET' && target.pathname === '/api/ai/providers') {
          stub({providers: [{id: 'openai', label: 'OpenAI', model: 'test-openai'},
            {id: 'claude', label: 'Claude', model: 'test-claude'}]});
        } else if (target.origin === url.origin && request.method === 'POST' && target.pathname === '/api/ai/message') {
          aiRequests.push(JSON.parse(request.postData));
          if (aiRequests.length === 1) stub({error: 'Provider unavailable. Try again.'}, 502);
          else stub({provider: 'claude', model: 'test-claude', reply: 'Maple Harbor <tag>'});
        } else if (target.origin === url.origin && request.method === 'POST' && target.pathname === '/api/ai/scrub-message') {
          const payload = JSON.parse(request.postData);
          saveRequests.push(payload);
          stub(payload);
        } else if (request.method === 'GET' && target.origin === url.origin) {
          send('Fetch.continueRequest', {requestId});
        } else {
          errors++;
          send('Fetch.failRequest', {requestId, errorReason: 'BlockedByClient'});
        }
      }
      events.emit(String(message.id ?? message.method), message);
    };
    await call('Page.enable');
    await call('Emulation.setFocusEmulationEnabled', {enabled: true});
    await call('Browser.setDownloadBehavior', {behavior: 'deny'});
    await call('Runtime.enable');
    await call('Fetch.enable');
    async function load(address) {
      await Promise.all([
        once(events, 'Page.loadEventFired', {signal: AbortSignal.timeout(20000)}),
        address ? call('Page.navigate', {url: address}) : call('Page.reload'),
      ]);
    }
    for (const [width, height] of [[1366, 820], [390, 844]]) {
      aiRequests.length = 0;
      saveRequests.length = 0;
      await call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile: width < 600});
      await call('Emulation.setTouchEmulationEnabled', {enabled: width < 600});
      for (const reload of [false, true]) {
        await load(reload ? null : url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkPage})(${reload}, ${width}, ${selectWindow})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', `${width}px ${reload ? 'reload' : 'navigation'}: ${result.value}`);
      }
      const prepared = {provider: 'claude', model: 'test-claude', message: 'Maple harbor\n\nSummarize as a title.'};
      assert.equal(aiRequests.length, 5, 'Only explicit AI sends should reach the provider endpoint');
      assert.deepEqual([aiRequests[0], aiRequests[1], aiRequests[4]], [prepared, prepared, prepared]);
      assert.equal(aiRequests[2].preset, 'find-missing-structures');
      assert.ok(aiRequests[2].message.startsWith('Disease: Example disease (TEST:1)'));
      assert.equal(aiRequests[3].preset, 'rank-structure-evidence');
      assert.ok(aiRequests[3].message.includes('Example record: experimental structure; validation report attached.'));
      assert.deepEqual(saveRequests, [{label: 'Maple summary', message: prepared.message}]);
      if (width === 1366 && process.argv.includes('--movie')) {
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkMovie})(${selectWindow})`, returnByValue: true, awaitPromise: true,
        }, 120000);
        assert.equal(result.value, 'ok', result.value);
        console.log('Viewer layers, multiple files, frame controls, PNG and MP4 exports passed');
        const picker = await call('Runtime.evaluate', {
          expression: `(${checkLongevityStructures})()`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(picker.result.value, 'ok', picker.result.value);
        console.log('Longevity structure selection and preview passed');
      }
      if (width === 1366) {
        await load('about:blank');
        await load(url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkDesktopWindows})()`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', result.value);
        console.log('Multiple desktop windows, sizing and independent Workspace tab toggles passed');
      }
      assert.equal(errors, 0, 'Unexpected script error or blocked request');
      console.log(`${width} × ${height} navigation, report browsing and PDF controls passed`);
      await load('about:blank');
    }
    send('Browser.close');
    await Promise.race([closed, delay(1500)]);
  } finally {
    socket?.close();
    if (browser.exitCode === null) browser.kill();
    await closed;
    assert.equal(dirname(realpathSync(profile)), root);
    assert.equal(realpathSync(profile), profile);
    await rm(profile, {recursive: true, force: true, maxRetries: 4, retryDelay: 200});
  }
}

// Optional. Requires a live WebGL view and H.264 WebCodecs support.
// A marked Workspace tab closes its window. Use the exposed title to bring it forward.
function selectWindow(tab) {
  if (tab.ariaExpanded !== 'true') return tab.click();
  if (tab.ariaSelected === 'true') return;
  const id = tab.getAttribute('aria-controls');
  document.querySelector(`.window-pick[aria-controls="${id}"]`).click();
}

async function checkMovie(selectWindow) {
  const el = id => document.getElementById(id);
  const pause = () => new Promise(done => setTimeout(done, 100));
  selectWindow(el('tab-dynamics'));
  for (let i = 0; i < 300; i++) {
    if (!el('movie-start').disabled && el('specimen-detail').textContent.includes('Alternate Display')) break;
    await pause();
  }
  if (el('movie-start').disabled) return 'Recording unavailable';
  if (!el('specimen-detail').textContent.includes('Alternate Display')) return 'Unexpected default view';
  const reticle = el('reticle');
  const reticleToggle = el('reticle-toggle');
  const fullscreen = el('scene-fullscreen');
  selectWindow(el('tab-home'));
  await pause();
  reticleToggle.click();
  el('zoom-in').click();
  if (matchMedia('(pointer: fine)').matches &&
      (el('scene-page').ariaPressed !== 'true' || document.fullscreenElement)) return 'zoom expands within Home';
  el('reset').click();
  if (el('scene-page').ariaPressed !== 'false') return 'reset restores the docked viewer';
  if (!reticleToggle.checked || reticle.hidden) return 'normal Reset view restores the reticle';
  reticleToggle.click();
  fullscreen.click();
  for (let i = 0; fullscreen.title !== 'Exit full screen' && i < 30; i++) await pause();
  if (fullscreen.title !== 'Exit full screen' || !reticle.hidden) return 'expanded viewer hides reticle';
  el('zoom-in').click();
  el('reset').click();
  if (!reticleToggle.checked || !reticle.hidden) return 'expanded viewer resets reticle without showing it';
  fullscreen.click();
  for (let i = 0; fullscreen.title !== 'Full screen' && i < 30; i++) await pause();
  if (reticle.hidden || fullscreen.title !== 'Full screen') return 'reset reticle returns after fullscreen';
  selectWindow(el('tab-dynamics'));
  const change = (id, value) => {
    el(id).value = value;
    el(id).dispatchEvent(new Event('change', {bubbles: true}));
  };
  if (!el('ribbon-options').hidden) {
    if (el('ribbon-colors').value !== 'secondary') return 'original ribbon colors';
    change('display-layers', 'atoms');
    if (!el('atomic-legend').hidden) return 'atoms only';
    change('display-layers', 'ribbons');
    change('ribbon-colors', 'atomic');
    if (el('atomic-legend').hidden || el('atomic-legend').dataset.palette !== 'atomic') return 'alternate colors';
    change('ribbon-colors', 'secondary');
    change('display-layers', 'both');
  }
  el('movie-duration').value = '3';
  el('movie-start').click();
  while (window.gameMovie.recording) await pause();
  if (el('movie-download').hidden) return 'Missing MP4 download';
  const preview = el('movie-preview');
  for (let i = 0; !preview.videoWidth && i < 80; i++) await pause();
  if (preview.videoWidth !== 720 || preview.videoHeight !== 720) return 'MP4 dimensions';
  if (preview.duration !== 3) return 'MP4 duration';
  if (el('quick-movie').dataset.state !== 'ready') return 'MP4 shortcut did not update';
  selectWindow(el('tab-home'));
  el('quick-movie').click();
  if (el('quick-movie').dataset.state !== '' || el('movie-download').hidden) return 'MP4 export reset';
  el('quick-movie').click();
  if (!window.gameMovie.recording || !el('home-controls').contains(el('movie-cancel')) ||
      !el('quick-png').disabled) return 'repeat recording on Home';
  el('movie-cancel').click();
  if (window.gameMovie.recording || el('movie-download').hidden) return 'MP4 cancellation';
  el('home-back').click();
  el('quick-png').click();
  for (let i = 0; el('quick-png').disabled && i < 50; i++) await pause();
  if (!el('snapshot-status').textContent.startsWith('PNG ready')) return 'PNG export';

  // Use a synthetic, one-point trajectory. Local files never leave this page.
  const frames = [1, 2, 3].map(i => [
    'MODEL        ' + i,
    'HETATM    1  C   LIG A   1       ' + i + '.000   0.000   0.000  1.00  0.00           C  ',
    'ENDMDL',
  ].join('\n')).join('\n') + '\nEND';
  const files = new DataTransfer();
  for (const name of ['first.pdb', 'second.pdb', 'skip.txt']) files.items.add(new File([frames], name));
  selectWindow(el('tab-structures'));
  el('structure-file').files = files.files;
  el('structure-file').dispatchEvent(new Event('change'));
  const loaded = async name => {
    for (let i = 0; i < 40 && el('specimen-title').textContent !== name; i++) await pause();
    return el('specimen-title').textContent === name;
  };
  if (!await loaded('first.pdb') || el('local-file').length !== 2 || !el('file-status').textContent) return 'local files';
  el('local-prev').click();
  if (!await loaded('second.pdb')) return 'previous file';
  el('local-remove').click();
  if (!await loaded('first.pdb') || el('local-file').length !== 1) return 'remove file';
  selectWindow(el('tab-dynamics'));
  if (el('frame-select').length !== 3 || el('frame-browser').hidden) return 'frame picker';
  el('frame-prev').click();
  if (el('frame-index').value !== '2') return 'frame wrap';
  el('frame-next').click();
  selectWindow(el('tab-viewer'));
  if (el('viewer-models').hidden || el('viewer-model').length !== 3) return 'viewer model list';
  change('viewer-model', '2');
  selectWindow(el('tab-dynamics'));
  if (el('frame-select').value !== '2') return 'shared frame selection';
  change('frame-select', '1');
  if (el('frame-index').value !== '1' || el('viewer-model').value !== '1') return 'frame selection';
  change('frame-rate', '10');
  el('frame-play').click();
  if (el('frame-index').value !== '2') return 'play from selected frame';
  el('frame-loop').click();
  await pause();
  await pause();
  if (el('frame-play').textContent !== 'Play frames' || el('frame-index').value !== '2') return 'stop at end when repeat changes';
  change('frame-rate', '22');
  el('frame-play').click();
  if (el('frame-index').value !== '0') return 'explicit replay from final frame';
  for (let i = 0; i < 15 && el('frame-index').value !== '2'; i++) await pause();
  if (el('frame-play').textContent !== 'Play frames' || el('frame-index').value !== '2') return 'one pass';
  change('movie-mode', 'frames');
  change('movie-duration', 'custom');
  if (el('movie-custom').hidden) return 'custom duration';
  change('movie-seconds', '1');
  change('movie-cycles', '2');
  el('movie-loop').click();
  el('movie-start').click();
  while (window.gameMovie.recording) await pause();
  for (let i = 0; preview.duration !== 1 && i < 80; i++) await pause();
  if (el('movie-download').hidden || !preview.loop || preview.duration !== 1 || el('frame-index').value !== '2')
    return 'repeated frame clip or frame restoration';
  return 'ok';
}

// Executed inside the test page. Only return test labels, never form values or archive data.
async function checkLongevityStructures() {
  const el = id => document.getElementById(id);
  const waitFor = async name => {
    for (let i = 0; i < 80 && el('specimen-title').textContent !== name; i++)
      await new Promise(resolve => setTimeout(resolve, 50));
    return el('specimen-title').textContent === name;
  };
  el('tab-longevity').click();
  const run = window.gameRecords.selectedId();
  const references = el('longevity-list').querySelector('input');
  references.click();
  const checked = references.checked;
  const files = new DataTransfer();
  const point = 'HETATM    1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00           C  \nEND';
  for (const name of ['view-01.pdb', 'view-02.pdb', 'skip.txt']) files.items.add(new File([point], name));
  el('longevity-files').files = files.files;
  el('longevity-files').dispatchEvent(new Event('change'));
  const choices = el('longevity-structure-list');
  if (!await waitFor('view-01.pdb') || !el('longevity-file-status').textContent ||
      choices.querySelectorAll(':checked').length !== 2) return 'Longevity import';
  el('longevity-structure-only').click();
  if (choices.childElementCount !== 2) return 'Longevity selected only';
  const query = el('longevity-structure-search');
  query.value = 'view-02';
  query.dispatchEvent(new Event('input'));
  if (choices.childElementCount !== 1) return 'Longevity file filter';
  choices.querySelector('button').click();
  if (!await waitFor('view-02.pdb') || !choices.querySelector('button[aria-current="true"]')) return 'Longevity preview';
  el('longevity-structure-clear').click();
  if (choices.querySelector(':checked') || references.checked !== checked || window.gameRecords.selectedId() !== run)
    return 'independent Longevity selections';
  return 'ok';
}

async function checkDesktopWindows() {
  await document.fonts.ready;
  const el = id => document.getElementById(id);
  const panel = el('workspace-panel');
  const workspaceTab = id => el('tab-' + id);
  const marked = tab => {
    const style = getComputedStyle(tab, '::before');
    return style.content !== 'none' && parseFloat(style.right) < 10 && style.backgroundColor === 'rgb(255, 203, 98)';
  };
  const title = id => el('window-stack').querySelector(`.window-pick[aria-controls="${id}"]`);
  const openCount = () => el('tabs').querySelectorAll('[aria-expanded="true"]').length;
  const active = id => el('tabs').querySelector('[aria-selected="true"]') === el('tab-' + id) &&
    !panel.inert && panel.checkVisibility() && panel.contains(el(id)) && !el(id).hidden &&
    panel.querySelectorAll('[role="tabpanel"]:not([hidden])').length === 1 &&
    workspaceTab(id).ariaExpanded === 'true' && marked(workspaceTab(id));
  const closed = () => panel.inert && !panel.checkVisibility() && el('workspace').dataset.panel === 'closed' &&
    !document.querySelector('#tabs [aria-selected="true"], #tabs [aria-expanded="true"], [role="tabpanel"]:not([hidden])');
  const reachable = button => {
    if (!button) return false;
    const box = button.getBoundingClientRect();
    return button.contains(document.elementFromPoint(box.left + box.width / 2, box.top + Math.min(12, box.height / 2)));
  };
  const key = (button, key) => button.dispatchEvent(new KeyboardEvent('keydown', {key, bubbles: true, cancelable: true}));
  const behind = id => workspaceTab(id).ariaExpanded === 'true' && workspaceTab(id).ariaSelected === 'false' && marked(workspaceTab(id)) &&
    reachable(title(id)) && title(id).parentElement.contains(el(id)) && !el(id).hidden;
  const rail = document.querySelector('.rail').getBoundingClientRect();
  if (rail.left > 50 || rail.width < 200 || rail.right >= panel.getBoundingClientRect().left ||
      document.querySelectorAll('[role="tablist"]').length !== 1) return 'single original full-size Workspace list on the left';
  if (document.querySelector('#window-dock, .window-tab, #window-prev, #window-next, #window-count, [aria-roledescription="carousel"]'))
    return 'unexpected duplicate tabs or carousel controls';
  if (!active('home')) return 'fresh Home window';
  const homeButton = workspaceTab('home');
  homeButton.click();
  if (!closed() || marked(homeButton) || !reachable(homeButton) || homeButton.ariaExpanded !== 'false') return 'close Home from Workspace tab';
  homeButton.click();
  if (!active('home') || homeButton.ariaExpanded !== 'true') return 'reopen Home from same Workspace tab';
  el('tab-viewer').click();
  el('tab-structures').click();
  const toggle = workspaceTab('viewer');
  if (!active('structures') || !reachable(toggle) || !behind('home') || !behind('viewer') || openCount() !== 3)
    return 'latest window in front with two open windows behind it';
  const {x, y, width, height} = toggle.getBoundingClientRect();
  const underPointer = () => document.elementFromPoint(x + width / 2, y + height / 2).closest('button');
  const address = location.href;
  underPointer().click();
  if (!active('structures') || !behind('home') || !el('viewer').hidden || toggle.ariaExpanded !== 'false' ||
      openCount() !== 2 || address !== location.href || underPointer() !== toggle)
    return 'Workspace tab closes only its background window without navigating';
  underPointer().click();
  if (!active('viewer') || !behind('structures') || !behind('home') || underPointer() !== toggle)
    return 'open viewer at a fixed Workspace tab position';
  toggle.dispatchEvent(new WheelEvent('wheel', {deltaY: 120, bubbles: true, cancelable: true}));
  if (!active('viewer')) return 'scrolling the tab list must not switch windows';
  underPointer().click();
  if (!active('structures') || !behind('home') || !el('viewer').hidden || underPointer() !== toggle || toggle.ariaExpanded !== 'false' ||
      !reachable(workspaceTab('structures')) || !reachable(homeButton))
    return 'second click closes only the front window and reveals the previous one';
  underPointer().click();
  if (!active('viewer') || !reachable(el('panel-resize'))) return 'same Workspace tab reopens the intended window';
  const original = panel.getBoundingClientRect();
  key(el('panel-resize'), 'ArrowLeft');
  key(el('panel-resize'), 'ArrowUp');
  const size = panel.getBoundingClientRect();
  if (size.width <= original.width || size.height >= original.height) return 'resize from bottom left';
  const sameSize = () => Math.abs(panel.offsetWidth - size.width) < 1 && Math.abs(panel.offsetHeight - size.height) < 1;
  el('maximize-panel').click();
  if (el('maximize-panel').ariaPressed !== 'true' || panel.offsetWidth < innerWidth * 0.6 ||
      panel.offsetHeight <= size.height || !reachable(el('tab-home')) || !reachable(toggle) || !marked(homeButton))
    return 'maximize keeps the Workspace tabs accessible';
  toggle.click();
  if (!active('structures') || !behind('home') || !reachable(toggle) || openCount() !== 2)
    return 'close maximized window from Workspace tab while preserving others';
  toggle.click();
  if (!active('viewer') || el('maximize-panel').ariaPressed !== 'true') return 'reopen maximized window';
  el('maximize-panel').click();
  if (!sameSize() || el('maximize-panel').ariaPressed !== 'false') return 'restore custom size';
  el('minimize-panel').click();
  if (!active('structures') || !behind('home') || !reachable(toggle) || toggle.ariaExpanded !== 'false' || marked(toggle))
    return 'minimize only one window';
  title('home').click();
  if (!active('home') || !behind('structures') || openCount() !== 2) return 'raise window by its title';
  toggle.click();
  if (!active('viewer') || !sameSize()) return 'restore custom size from Workspace tab';
  el('close-panel').click();
  if (!reachable(toggle) || marked(toggle) || !active('home') || !behind('structures') || !reachable(homeButton) || !reachable(workspaceTab('structures')))
    return 'close removes only the selected window';
  key(el('tab-home'), 'Escape');
  if (!closed() || !reachable(workspaceTab('structures'))) return 'Escape keeps the Workspace list usable';
  workspaceTab('structures').click();
  if (!active('structures')) return 'restore from Workspace';
  const tabs = el('tabs').querySelectorAll('[role="tab"]');
  for (const tab of tabs) if (tab.ariaExpanded !== 'true') tab.click();
  if (el('tabs').childElementCount !== tabs.length || openCount() !== tabs.length)
    return 'all windows open at once with one Workspace tab each';
  const front = tabs[tabs.length - 1].getAttribute('aria-controls');
  for (const tab of tabs) {
    const id = tab.getAttribute('aria-controls');
    if (id !== front && !behind(id)) return 'unreachable background window ' + id;
  }
  for (const [index, tab] of tabs.entries()) {
    const id = tab.getAttribute('aria-controls');
    if (!reachable(tab) || !marked(tab)) return 'unreachable open Workspace tab ' + id;
    tab.click();
    if (!el(id).hidden || marked(tab) || tab.ariaExpanded !== 'false' || openCount() !== tabs.length - index - 1 ||
        (id !== front && !active(front))) return 'independent close from Workspace tab ' + id;
  }
  if (!closed()) return 'last Workspace tab clears the window area';
  for (const tab of tabs) {
    const id = tab.getAttribute('aria-controls');
    if (!reachable(tab)) return 'unreachable Workspace tab ' + id;
    tab.click();
    if (!active(id)) return 'open from Workspace tab ' + id;
    tab.click();
    if (!closed() || !reachable(tab) || marked(tab)) return 'close from Workspace tab ' + id;
  }
  return 'ok';
}

async function checkPage(reload, width, selectWindow) {
  await document.fonts.ready;
  const find = selector => document.querySelector(selector);
  const tabs = [...document.querySelectorAll('#tabs [role="tab"]')];
  const id = tab => tab.getAttribute('aria-controls');
  const visible = el => el?.checkVisibility({visibilityProperty: true}) && el.offsetWidth > 0;
  const panel = find('#workspace-panel');
  const search = find('#option-search');
  const option = name => find(`#option-list [data-open="${name}"]`);
  function active(tab) {
    const name = id(tab);
    const content = document.getElementById(name);
    return tab.ariaSelected === 'true' && tab.tabIndex === 0 && !panel.inert &&
      visible(content) && content.role === 'tabpanel' && content.getAttribute('aria-labelledby') === tab.id &&
      (location.hash === '#' + name || (name === 'home' && !location.hash)) &&
      [document.documentElement, find('#panel-scroll'), find('.rail')].every(el => el.scrollWidth <= el.clientWidth + 1);
  }
  if (innerWidth !== width) return 'viewport mismatch';
  const title = find('.masthead h1');
  if (!visible(title) || title.textContent !== "Humanity's Last Disease") return 'workspace title';
  const bounds = title.getBoundingClientRect();
  if (Math.abs(bounds.left + bounds.right - width) > 1) return 'workspace title centering';
  for (const selector of ['.brand', '.session-tools']) {
    const other = find(selector).getBoundingClientRect();
    if (bounds.left < other.right && bounds.right > other.left &&
        bounds.top < other.bottom && bounds.bottom > other.top) return 'workspace title overlap';
  }
  for (const name of ['home', 'model', 'power', 'viewer', 'results', 'machines', 'disease', 'structures',
    'screening', 'refolding', 'human', 'pdf', 'edits', 'dynamics', 'longevity']) {
    if (!tabs.some(tab => id(tab) === name)) return 'missing ' + name;
  }
  const model = tabs.find(tab => id(tab) === 'model');
  const input = (field, value) => {
    field.value = value;
    field.dispatchEvent(new Event('input', {bubbles: true}));
  };
  const ai = find('#ai-panel');
  const toggleAI = find('#ai-toggle');
  const message = find('#ai-text');
  const send = find('#ai-send');
  const provider = find('#ai-provider');
  const choice = find('#ai-message-choice');
  const aiStatus = find('#ai-status');
  const prepared = 'Maple harbor\n\nSummarize as a title.';
  const choose = (control, value) => {
    control.value = value;
    control.dispatchEvent(new Event('change'));
  };
  const waitFor = async check => {
    for (let i = 0; !check() && i < 60; i++) await new Promise(done => setTimeout(done, 25));
    return check();
  };
  if (reload) {
    if (!active(model)) return 'Model was not restored';
    const saved = [...choice.options].find(option => option.textContent === 'Maple summary');
    if (!saved) return 'saved AI message survives reload';
    toggleAI.click();
    choose(choice, saved.value);
    if (message.value !== prepared || !await waitFor(() => !provider.disabled)) return 'load saved AI draft';
    choose(provider, 'claude');
    if (send.disabled) return 'enable Send for a saved message';
    send.click();
    if (!await waitFor(() => aiStatus.textContent === 'Reply received.')) return 'send a saved message';
    find('#ai-delete-message').click();
    if ([...choice.options].some(option => option.value === saved.value) || message.value !== prepared)
      return 'delete saved entry while keeping its draft';
    find('#ai-close').click();
    return 'ok';
  }
  const home = tabs[0];
  if (id(home) !== 'home' || !active(home) || !visible(search)) return 'Home landing page';
  if (!find('#home-menu #quick-actions') || find('.hud-footer #quick-actions, #quick-power') ||
      !visible(find('.hud-footer #ai-toggle'))) return 'Home and footer actions';
  toggleAI.click();
  if (!visible(ai) || document.activeElement !== message || find('#ai-query, #ai-mode, #ai-files')) return 'open AI composer';
  const size = ai.offsetHeight;
  find('#ai-resize').dispatchEvent(new KeyboardEvent('keydown', {key: 'ArrowDown', bubbles: true}));
  if (ai.offsetHeight >= size) return 'resize message search';
  find('#ai-fit').click();
  if (ai.offsetHeight < size) return 'maximize message search';
  find('#ai-fit').click();
  input(message, prepared);
  if (!await waitFor(() => !provider.disabled) || !send.disabled) return 'select a configured provider';
  provider.value = 'claude';
  provider.dispatchEvent(new Event('change'));
  input(message, '字'.repeat(4001));
  if (!send.disabled || !find('#ai-send-help').textContent.includes('12 KB')) return 'AI message length limit';
  input(message, prepared);
  if (send.disabled) return 'enable Send';
  send.click();
  if (!message.readOnly || !send.disabled) return 'AI send pending';
  find('#ai-form').dispatchEvent(new Event('submit', {cancelable: true}));
  if (!await waitFor(() => aiStatus.dataset.error === 'true') || message.value !== prepared || send.disabled)
    return 'preserve draft after AI error';
  send.click();
  const reply = find('#ai-reply');
  if (!await waitFor(() => visible(reply)) || reply.textContent !== 'Maple Harbor <tag>' || reply.querySelector('tag'))
    return 'display provider reply as text';
  if (!find('#ai-reply-heading').textContent.includes('test-claude')) return 'show AI reply model';
  find('#ai-save-message').click();
  input(find('#ai-message-name'), 'Maple summary');
  find('#ai-save-confirm').click();
  if (!await waitFor(() => choice.selectedOptions[0]?.textContent === 'Maple summary')) return 'save custom AI message';
  const preset = 'preset:find-missing-structures';
  if (!await waitFor(() => [...choice.options].some(option => option.value === preset))) return 'load discovery message';
  choose(choice, preset);
  if (!message.value.startsWith('Disease: [Disease name] ([Disease ID])') || !send.disabled ||
      !find('#ai-send-help').textContent.includes('bracketed')) return 'prepare discovery message with missing context';
  input(message, message.value.replace('[Disease name]', 'Example disease').replace('[Disease ID]', 'TEST:1')
    .replace('[Target accessions]', '(none)').replace('[Already found structure IDs and chains]', '(none)'));
  if (send.disabled) return 'enable Send for a prepared message';
  send.click();
  if (!await waitFor(() => aiStatus.textContent === 'Reply received.')) return 'send the discovery message';
  const ranking = 'preset:rank-structures';
  if (![...choice.options].some(option => option.value === ranking &&
      option.textContent === 'Research: All found structures by highest value targets for generation'))
    return 'load structure ranking message';
  choose(choice, ranking);
  if (!message.value.startsWith('Structures to rate:') || !message.value.includes('[All found structures]') ||
      !message.value.includes('Allosteric Binders') || !send.disabled)
    return 'prepare the ranking message from the structures page';
  const evidence = 'preset:rank-structure-evidence';
  if (![...choice.options].some(option => option.value === evidence &&
      option.textContent === 'Rank all found structures by evidence quality')) return 'load evidence ranking message';
  choose(choice, evidence);
  if (!message.value.includes('[All found structures and supporting evidence]') || !send.disabled)
    return 'evidence review waits for structure records';
  input(message, message.value.replace('[All found structures and supporting evidence]',
    'Example record: experimental structure; validation report attached.'));
  if (send.disabled) return 'enable Send for submitted evidence';
  send.click();
  if (!await waitFor(() => aiStatus.textContent === 'Reply received.')) return 'send the evidence review message';
  find('#ai-close').click();
  if (visible(ai) || !active(home) || document.activeElement !== toggleAI) return 'close message panel';
  const scene = find('.scene');
  const expandViewer = find('#scene-fullscreen');
  const viewerWidth = () => find('#molecule').getBoundingClientRect().width;
  const coversWindow = () => ['#stage', '#molecule'].every(selector => {
    const rect = find(selector).getBoundingClientRect();
    return Math.abs(rect.left) < 1 && Math.abs(rect.top) < 1 &&
      Math.abs(rect.width - innerWidth) <= 1 && Math.abs(rect.height - innerHeight) <= 1;
  });
  const homeWidth = viewerWidth();
  if (matchMedia('(pointer: fine)').matches) {
    if (Math.abs(homeWidth - find('#stage').getBoundingClientRect().width) > 1) return 'desktop canvas fills its stage';
    const widen = find('#scene-page');
    widen.click();
    if (!coversWindow() || document.fullscreenElement || !visible(panel) || !visible(find('.rail')) ||
        !visible(toggleAI) || widen.ariaPressed !== 'true') return 'page overlay keeps the desktop workspace';
    widen.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true, cancelable: true}));
    if (widen.ariaPressed !== 'false' || !active(home) || Math.abs(viewerWidth() - homeWidth) > 1)
      return 'Escape restores the docked viewer without closing Home';
  }
  selectWindow(find('#tab-viewer'));
  if (!await waitFor(() => viewerWidth() < homeWidth - 8)) return 'Home gives the normal viewer more room';
  const dockedCanvas = find('#molecule').getBoundingClientRect();
  if (Math.abs(dockedCanvas.width - dockedCanvas.height) > 1) return 'docked Atomic View keeps its square framing';
  selectWindow(home);
  if (!await waitFor(() => Math.abs(viewerWidth() - homeWidth) < 1)) return 'normal viewer size returns on Home';
  const normalSize = scene.getBoundingClientRect();
  expandViewer.click();
  if (!await waitFor(() => expandViewer.title === 'Exit full screen')) return 'expand viewer from Home';
  const expandedSize = scene.getBoundingClientRect();
  if (Math.abs(expandedSize.width - innerWidth) > 1 || Math.abs(expandedSize.height - innerHeight) > 1 ||
      expandedSize.width <= normalSize.width || expandedSize.height <= normalSize.height || !find('#reticle').hidden)
    return 'expanded viewer fills the viewport without the reticle';
  if (!coversWindow()) return 'fullscreen canvas reaches all four viewport edges';
  if (width < 600 && find('#workspace').hasAttribute('data-viewer-expanded')) {
    expandViewer.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true, cancelable: true}));
  } else expandViewer.click();
  if (!await waitFor(() => expandViewer.title === 'Full screen') || !active(home) ||
      find('#reticle').hidden || document.activeElement !== expandViewer) return 'restore Home after fullscreen';
  if (document.body.innerText.includes('Resource unavailable.')) return 'unexplained server error on Home';
  input(search, 'saved');
  for (const [name, destination] of [
    ['results', '[data-records="generation"]'],
    ['screening', '[data-records="screening"]'],
    ['refolding', '[data-records="refolding"]'],
    ['model', '#checkpoint'],
  ]) {
    const shortcut = find(`#home-review [data-tool="${name}"]`);
    if (!visible(shortcut)) return 'missing Home review shortcut ' + name;
    shortcut.focus();
    shortcut.click();
    const target = find(`#home-controls #${name} ${destination}`);
    if (!active(home) || !target) return 'Home review ' + name;
    if (name === 'model') {
      await waitFor(() => !target.hidden);
      if (!find('#checkpoint-name').textContent.trim()) return 'configured checkpoint name';
    }
    if (!visible(target)) return 'hidden Home review ' + name;
    find('#home-back').click();
    if (document.activeElement !== shortcut || search.value !== 'saved') return 'return to Home review ' + name;
  }
  input(search, '');
  const browse = find('#option-page');
  const filterPage = value => {
    browse.value = value;
    browse.dispatchEvent(new Event('change'));
  };
  const sharedRuns = find('#home-start');
  const availability = find('#run-availability');
  sharedRuns.hidden = false;
  availability.hidden = true;
  const runSummary = find('#home-start-title');
  if (!visible(runSummary) || visible(find('#run-selected'))) return 'run controls start collapsed';
  runSummary.click();
  if (!sharedRuns.open || !visible(find('#run-selected')) || getComputedStyle(sharedRuns).position === 'sticky')
    return 'open run controls without covering the tab';
  const disease = tabs.find(tab => id(tab) === 'disease');
  filterPage('viewer');
  input(search, 'reticle');
  selectWindow(disease);
  input(find('#disease-search'), 'saved filter');
  if (!active(disease) || !sharedRuns.open) return 'tab keeps its controls when shared runs are open';
  selectWindow(home);
  if (browse.value !== 'viewer' || search.value !== 'reticle') return 'Home retains its directory filter';
  selectWindow(disease);
  if (find('#disease-search').value !== 'saved filter') return 'tab keeps its own filter';
  input(find('#disease-search'), '');
  runSummary.click();
  selectWindow(home);
  filterPage('all');
  input(search, 'Run selected');
  const runsShortcut = find('#option-list [data-tool="home"][data-jump="run-selected"]');
  if (!runsShortcut) return 'shared controls appear in the directory';
  runsShortcut.click();
  if (!active(home) || sharedRuns.open || document.activeElement !== runSummary)
    return 'shared directory shortcut keeps Home and its data in place';
  sharedRuns.hidden = true;
  availability.hidden = false;
  for (const tab of tabs.slice(1)) {
    filterPage(id(tab));
    if (!option(id(tab)) || find('#option-list [data-tool]:not([data-tool="' + id(tab) + '"])') ||
        !active(home)) return 'page directory ' + id(tab);
  }
  filterPage('all');
  if (tabs.slice(1).some(tab => !option(id(tab))) || !active(home)) return 'all controls';
  for (const shortcut of document.querySelectorAll('#option-list [data-tool][data-jump]')) {
    if (shortcut.dataset.jump && !document.getElementById(shortcut.dataset.tool)
        .contains(document.getElementById(shortcut.dataset.jump))) return 'missing jump destination';
  }
  find('#option-list [data-tool="machines"][data-jump="machine-explorer-title"]').click();
  const folder = find('#machine-folder');
  if (!active(home) || !visible(find('#machine-explorer-title')) || !folder.webkitdirectory) return 'local explorer';
  const files = ['Folder/sub/first.txt', 'Folder/second.txt', 'Folder/memo.md'].map(path => {
    const file = new File(['sample'], path.split('/').at(-1));
    Object.defineProperty(file, 'webkitRelativePath', {value: path});
    return file;
  });
  Object.defineProperty(folder, 'files', {value: files, configurable: true});
  folder.dispatchEvent(new Event('change'));
  delete folder.files;
  const tree = find('#machine-files');
  if (!find('#machine-files button') || tree.querySelectorAll('input').length !== 2) return 'directory listing';
  find('#machine-files button').click();
  if (!tree.textContent.includes('first.txt') || find('#machine-up').disabled) return 'browse folder';
  find('#machine-up').click();
  input(find('#machine-file-search'), '.txt');
  find('#machine-select-matching').click();
  if (tree.querySelectorAll(':checked').length !== 2) return 'recursive file selection';
  find('#machine-clear-selection').click();
  find('#machine-close-folder').click();
  if (!find('#machine-browser').hidden || tree.childElementCount) return 'release folder';
  find('#home-back').click();
  filterPage('longevity');
  find('#option-list [data-tool="longevity"][data-jump="longevity-structure-search"]').click();
  if (!active(home) || !visible(find('#longevity-files')) ||
      document.activeElement !== find('#longevity-structure-search')) return 'inline Longevity structures';
  find('#home-back').click();
  find('#option-list [data-tool="longevity"][data-jump="longevity-search"]').click();
  const references = find('#longevity-list');
  if (!visible(references) || references.childElementCount !== 100 || references.querySelectorAll('a').length !== 200)
    return 'longevity bibliography';
  const year = find('#longevity-year');
  year.selectedIndex = 1;
  year.dispatchEvent(new Event('change'));
  find('#longevity-select').click();
  const checked = references.querySelectorAll(':checked').length;
  if (!checked || checked !== references.querySelectorAll('li:not([hidden])').length || find('#longevity-export').disabled)
    return 'filtered citation selection';
  year.selectedIndex = 0;
  year.dispatchEvent(new Event('change'));
  find('#longevity-selected').click();
  if (references.querySelectorAll('li:not([hidden])').length !== checked) return 'selected citations';
  find('#longevity-clear').click();
  if (!find('#longevity-export').disabled) return 'clear citation selection';
  find('#home-back').click();
  filterPage('dynamics');
  find('#option-list [data-tool][data-jump="movie-cycles"]').click();
  if (!active(home) || !visible(find('#movie-cycles'))) return 'inline clip settings';
  const navigate = async direction => {
    const changed = new Promise(resolve => window.addEventListener('popstate', resolve, {once: true}));
    find('#panel-' + direction).click();
    await Promise.race([changed, new Promise(resolve => setTimeout(resolve, 1500))]);
  };
  await navigate('back');
  if (!active(home) || !visible(search) || browse.value !== 'dynamics') return 'inline history back';
  await navigate('forward');
  if (!active(home) || !visible(find('#movie-cycles')) || !find('#panel-forward').disabled) return 'inline history forward';
  find('#home-back').click();
  filterPage('all');
  const theme = find('#theme-switch');
  const background = () => getComputedStyle(document.documentElement).backgroundColor;
  if (!visible(theme) || theme.ariaPressed !== 'true' || background() !== 'rgb(4, 8, 12)') return 'default dark colors';
  theme.click();
  if (!active(home) || theme.ariaPressed !== 'false' || background() !== 'rgb(231, 237, 242)') return 'original colors';
  theme.click();
  if (!active(home) || theme.ariaPressed !== 'true' || background() !== 'rgb(4, 8, 12)') return 'restore dark colors';
  for (const name of ['file', 'png', 'movie', 'pdf']) {
    if (!visible(find('#quick-' + name))) return 'missing quick action ' + name;
  }
  for (const [index, tab] of tabs.entries()) {
    if (![...tab.querySelectorAll('span')].some(visible) || !tab.innerText.trim()) return 'missing tab label ' + index;
    selectWindow(tab);
    if (!active(tab)) return 'tab ' + index;
    selectWindow(home);
    if (tab === home) continue;
    const inline = find(`#option-list [data-tool="${id(tab)}"]`);
    if (!visible(inline) || !inline.innerText.trim()) return 'missing inline tool ' + index;
    const section = document.getElementById(id(tab));
    inline.click();
    if (!active(home) || !visible(section) || !find('#home-controls').contains(section) ||
        find('#home-tool').value !== id(tab)) return 'inline activation ' + index;
    find('#home-back').click();
    if (!active(home) || visible(section) || section.role !== 'tabpanel' || !visible(search)) return 'inline restore ' + index;
    const action = option(id(tab));
    if (!visible(action) || !action.innerText.trim()) return 'missing Home option ' + index;
    action.click();
    if (!active(tab)) return 'Home option ' + index;
    selectWindow(home);
  }
  search.value = 'model';
  search.dispatchEvent(new Event('input', {bubbles: true}));
  if (!visible(option('model')) || visible(option('machines'))) return 'option filter';
  const press = key => document.activeElement.dispatchEvent(new KeyboardEvent('keydown', {key, bubbles: true, cancelable: true}));
  search.focus();
  search.dispatchEvent(new KeyboardEvent('keydown', {key: 'Enter', shiftKey: true, bubbles: true, cancelable: true}));
  if (!active(home) || !visible(find('#model'))) return 'inline search';
  press('Escape');
  if (!active(home) || !visible(search) || search.value !== 'model') return 'inline search restore';
  search.focus();
  press('Enter');
  if (!active(model)) return 'search result activation';
  const viewer = tabs.find(tab => id(tab) === 'viewer');
  selectWindow(viewer);
  const reticle = find('#reticle-toggle');
  reticle.click();
  if (!find('#reticle').hidden) return 'reticle toggle';
  reticle.click();
  reticle.focus();
  press('/');
  if (!active(home) || document.activeElement !== search) return 'quick search';
  search.value = 'reticle';
  search.dispatchEvent(new Event('input', {bubbles: true}));
  press('Enter');
  if (!active(viewer) || document.activeElement !== reticle) return 'direct option focus';
  selectWindow(home);
  let opens = 0;
  const intercept = event => { opens++; event.preventDefault(); };
  find('#structure-file').addEventListener('click', intercept);
  find('#quick-file').click();
  find('#structure-file').removeEventListener('click', intercept);
  if (opens !== 1 || !active(home) || !visible(find('#structures'))) return 'inline file picker';
  const switcher = find('#home-tool');
  switcher.value = 'viewer';
  switcher.dispatchEvent(new Event('change'));
  if (!active(home) || !visible(reticle)) return 'inline tool switch';
  reticle.click();
  selectWindow(viewer);
  if (!active(viewer) || !find('#reticle').hidden || reticle !== find('#reticle-toggle')) return 'shared viewer state';
  reticle.click();
  selectWindow(home);
  input(search, '');
  find('#home-menu [data-tool="pdf"]').click();
  const layout = find('#pdf-layout');
  const before = layout.value;
  layout.value = 'classic';
  selectWindow(find('#tab-pdf'));
  if (layout !== find('#pdf-layout') || layout.value !== 'classic') return 'shared PDF form';
  layout.value = before;
  const pdfSearch = find('#pdf-search');
  const filterReports = value => {
    pdfSearch.value = value;
    pdfSearch.dispatchEvent(new Event('input', {bubbles: true}));
  };
  const rows = find('#pdf-runs');
  if (rows.childElementCount) {
    const selected = () => rows.querySelectorAll(':checked').length;
    if (selected() !== rows.childElementCount) find('#pdf-all').click();
    filterReports('nonexistent-' + crypto.randomUUID());
    if (!rows.hidden || selected() !== rows.childElementCount) return 'hidden PDF selections';
    filterReports(rows.firstElementChild.textContent.trim());
    const count = rows.querySelectorAll('label:not([hidden])').length;
    find('#pdf-deselect-matching').click();
    if (!count || selected() !== rows.childElementCount - count) return 'filtered clear';
    find('#pdf-select-matching').click();
    if (selected() !== rows.childElementCount) return 'filtered selection';
    filterReports('');
    find('#pdf-all').click();
    const follow = find('#pdf-follow-run');
    if (follow.checked || selected()) return 'clear reports';
    const refresh = find('#results [data-refresh]');
    refresh.click();
    for (let i = 0; i < 100 && refresh.disabled; i++) await new Promise(done => setTimeout(done, 25));
    if (refresh.disabled || follow.checked || selected()) return 'cleared PDF selection after refresh';
    follow.click();
    if (selected() !== 1) return 'follow saved run';
    for (const inline of [true, false]) {
      if (inline) {
        selectWindow(home);
        filterPage('results');
        find('#option-list [data-tool="results"][data-jump="report-search"]').click();
      } else selectWindow(find('#tab-results'));
      const type = find('#report-category');
      if (!visible(type) || !visible(find('#report-search'))) return 'report directory';
      type.value = 'all';
      type.dispatchEvent(new Event('change'));
      const runSearch = find('#run-search');
      const bulk = find('#results-to-pdf');
      runSearch.value = 'nonexistent-' + crypto.randomUUID();
      runSearch.dispatchEvent(new Event('input'));
      if (!bulk.disabled) return 'empty PDF matches';
      runSearch.value = '';
      runSearch.dispatchEvent(new Event('input'));
      const total = find('#run-results').childElementCount;
      if (bulk.disabled || !total) return 'result matches unavailable';
      bulk.click();
      if (!active(inline ? home : find('#tab-pdf')) || !visible(pdfSearch) || follow.checked ||
        selected() !== total || pdfSearch.value !== '') return 'matching results to PDF';
      follow.click();
    }
  }
  selectWindow(find('#tab-human'));
  const transfer = new DataTransfer();
  for (const text of ['first', 'second']) transfer.items.add(new File([text], text + '.txt'));
  const picker = find('#local-human');
  picker.files = transfer.files;
  picker.dispatchEvent(new Event('change'));
  if (!find('#record-dialog').open || find('#record-file').length !== 2) return 'report picker';
  find('#record-next').click();
  const record = find('#record-body');
  for (let i = 0; i < 40 && record.textContent !== 'second'; i++) await new Promise(done => setTimeout(done, 25));
  if (record.textContent !== 'second' || !find('#record-next').disabled) return 'report switching';
  find('#record-close').click();

  const tables = new DataTransfer();
  const data = ['Name,Note', '"A, B","Line 1\nLine 2"', 'C,"She said ""yes"""'];
  for (let i = 3; i <= 51; i++) data.push('row' + i + ',example');
  tables.items.add(new File([data.join('\r\n')], 'quoted.csv'));
  tables.items.add(new File(['A\tB\n123\t<tag>\n'], 'tab.tsv'));
  tables.items.add(new File(['A,B\n1,2,3'], 'irregular.csv'));
  tables.items.add(new File([JSON.stringify({columns: ['A'], rows: [['B']], moreRows: true})], 'limited.json'));
  tables.items.add(new File(['{'], 'bad.json'));
  picker.files = tables.files;
  picker.dispatchEvent(new Event('change'));
  const waitReport = async check => {
    for (let i = 0; !check() && i < 60; i++) await new Promise(done => setTimeout(done, 25));
    return check();
  };
  const grid = find('#record-grid');
  const cells = () => [...grid.querySelectorAll('td')].map(cell => cell.textContent);
  if (!await waitReport(() => visible(grid)) || grid.querySelectorAll('tbody tr').length !== 50 ||
      cells()[0] !== 'A, B' || cells()[1] !== 'Line 1\nLine 2' || cells()[3] !== 'She said "yes"') return 'quoted CSV table';
  find('#record-page-next').click();
  if (cells()[0] !== 'row51' || !find('#record-page-next').disabled) return 'next rows';
  find('#record-page-prev').click();
  const rowFilter = find('#record-filter');
  rowFilter.value = 'line 2';
  rowFilter.dispatchEvent(new Event('input'));
  if (cells().length !== 2 || visible(find('#record-pages'))) return 'table row filter';
  find('#record-switch').click();
  if (visible(grid) || !visible(record) || !record.textContent.includes('Line 2')) return 'report text';
  find('#record-next').click();
  if (!await waitReport(() => visible(grid)) || cells()[1] !== '<tag>' || grid.querySelector('tag')) return 'TSV text escaping';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('1,2,3')) || visible(grid)) return 'irregular table text';
  find('#record-next').click();
  if (!await waitReport(() => visible(grid)) || !find('#record-count').textContent.includes('Preview limited')) return 'limited table';
  find('#record-next').click();
  if (!await waitReport(() => record.textContent.includes('invalid JSON')) || !rowFilter.disabled) return 'report error';
  find('#record-close').click();
  selectWindow(home);
  if (width < 600) {
    const expand = find('#expand-panel');
    const original = panel.offsetHeight;
    expand.click();
    if (panel.offsetHeight <= original) return 'expand panel';
    expand.click();
    if (panel.offsetHeight !== original) return 'restore panel';
  }
  home.focus();
  for (const [key, next] of [['End', tabs.at(-1)], ['Home', home], ['ArrowDown', tabs[1]]]) {
    press(key);
    if (document.activeElement !== next || !active(next)) return key;
  }
  press('Escape');
  if (!panel.inert || document.activeElement !== tabs[1]) return 'Escape';
  tabs[1].click();
  if (!active(tabs[1])) return 'reopen';
  model.click();
  return active(model) ? 'ok' : 'Model hash';
}
