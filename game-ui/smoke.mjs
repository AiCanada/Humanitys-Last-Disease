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
    function send(method, params = {}) {
      socket.send(JSON.stringify({id: ++id, method, params}));
    }
    async function call(method, params, timeout = 20000) {
      send(method, params);
      const [reply] = await once(events, String(id), {signal: AbortSignal.timeout(timeout)});
      assert.ok(!reply.error && !reply.result.exceptionDetails, `Failed browser command ${method}`);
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
        if (target.origin === url.origin && request.method === 'GET' && target.pathname === '/api/ai/providers') {
          stub({providers: [{id: 'openai', label: 'OpenAI', model: 'test-openai'},
            {id: 'claude', label: 'Claude', model: 'test-claude'}]});
        } else if (target.origin === url.origin && request.method === 'POST' && target.pathname === '/api/ai/message') {
          aiRequests.push(JSON.parse(request.postData));
          if (aiRequests.length === 1) stub({error: 'Provider unavailable. Try again.'}, 502);
          else stub({provider: 'claude', model: 'test-claude', reply: 'Maple Harbor <tag>'});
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
      await call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile: width < 600});
      for (const reload of [false, true]) {
        await load(reload ? null : url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkPage})(${reload}, ${width})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', `${width}px ${reload ? 'reload' : 'navigation'}: ${result.value}`);
      }
      const prepared = {provider: 'claude', model: 'test-claude', message: 'Maple harbor\n\nSummarize as a title.'};
      assert.deepEqual(aiRequests, [prepared, prepared], 'Only explicit AI sends should reach the provider endpoint');
      if (width === 1366 && process.argv.includes('--movie')) {
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkMovie})()`, returnByValue: true, awaitPromise: true,
        }, 120000);
        assert.equal(result.value, 'ok', result.value);
        console.log('Viewer layers, multiple files, frame controls, PNG and MP4 exports passed');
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
async function checkMovie() {
  const el = id => document.getElementById(id);
  const pause = () => new Promise(done => setTimeout(done, 100));
  el('tab-dynamics').click();
  for (let i = 0; i < 300; i++) {
    if (!el('movie-start').disabled && el('specimen-detail').textContent.includes('Alternate Display')) break;
    await pause();
  }
  if (el('movie-start').disabled) return 'Recording unavailable';
  if (!el('specimen-detail').textContent.includes('Alternate Display')) return 'Unexpected default view';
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
  el('tab-home').click();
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
  el('tab-structures').click();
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
  el('tab-dynamics').click();
  if (el('frame-select').length !== 3 || el('frame-browser').hidden) return 'frame picker';
  el('frame-prev').click();
  if (el('frame-index').value !== '2') return 'frame wrap';
  el('frame-next').click();
  el('tab-viewer').click();
  if (el('viewer-models').hidden || el('viewer-model').length !== 3) return 'viewer model list';
  change('viewer-model', '2');
  el('tab-dynamics').click();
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
async function checkPage(reload, width) {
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
  if (reload) return active(model) ? 'ok' : 'Model was not restored';
  const home = tabs[0];
  if (id(home) !== 'home' || !active(home) || !visible(search)) return 'Home landing page';
  if (!find('#home-menu #quick-actions') || find('.hud-footer #quick-actions, #quick-power') ||
      !visible(find('.hud-footer #ai-toggle'))) return 'Home and footer actions';
  const input = (field, value) => {
    field.value = value;
    field.dispatchEvent(new Event('input', {bubbles: true}));
  };
  const ai = find('#ai-panel');
  const toggleAI = find('#ai-toggle');
  const message = find('#ai-text');
  const send = find('#ai-send');
  const provider = find('#ai-provider');
  const aiStatus = find('#ai-status');
  const waitFor = async check => {
    for (let i = 0; !check() && i < 60; i++) await new Promise(done => setTimeout(done, 25));
    return check();
  };
  toggleAI.click();
  if (!visible(ai) || document.activeElement !== message || find('#ai-query, #ai-mode, #ai-files')) return 'open AI composer';
  const size = ai.offsetHeight;
  find('#ai-resize').dispatchEvent(new KeyboardEvent('keydown', {key: 'ArrowDown', bubbles: true}));
  if (ai.offsetHeight >= size) return 'resize message search';
  find('#ai-fit').click();
  if (ai.offsetHeight < size) return 'maximize message search';
  find('#ai-fit').click();
  const prepared = 'Maple harbor\n\nSummarize as a title.';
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
  find('#ai-close').click();
  if (visible(ai) || !active(home) || document.activeElement !== toggleAI) return 'close message panel';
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
  home.click();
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
    tab.click();
    if (!active(tab)) return 'tab ' + index;
    home.click();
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
    home.click();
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
  viewer.click();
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
  home.click();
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
  viewer.click();
  if (!active(viewer) || !find('#reticle').hidden || reticle !== find('#reticle-toggle')) return 'shared viewer state';
  reticle.click();
  home.click();
  find('#home-menu [data-tool="pdf"]').click();
  const layout = find('#pdf-layout');
  const before = layout.value;
  layout.value = 'classic';
  find('#tab-pdf').click();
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
        home.click();
        filterPage('results');
        find('#option-list [data-tool="results"][data-jump="report-search"]').click();
      } else find('#tab-results').click();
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
  find('#tab-human').click();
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
  home.click();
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
