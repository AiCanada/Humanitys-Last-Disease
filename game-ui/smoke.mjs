// Node 22+ and a running local game UI. Uses a fresh profile and permits only local GETs.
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
        if (request.method === 'GET' && new URL(request.url).origin === url.origin) {
          send('Fetch.continueRequest', {requestId});
        } else {
          errors++;
          send('Fetch.failRequest', {requestId, errorReason: 'BlockedByClient'});
        }
      }
      events.emit(String(message.id ?? message.method), message);
    };
    await call('Page.enable');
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
      await call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile: width < 600});
      for (const reload of [false, true]) {
        await load(reload ? null : url.href);
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkPage})(${reload}, ${width})`, returnByValue: true, awaitPromise: true,
        });
        assert.equal(result.value, 'ok', `${width}px ${reload ? 'reload' : 'navigation'}: ${result.value}`);
      }
      if (width === 1366 && process.argv.includes('--movie')) {
        const {result} = await call('Runtime.evaluate', {
          expression: `(${checkMovie})()`, returnByValue: true, awaitPromise: true,
        }, 120000);
        assert.equal(result.value, 'ok', result.value);
        console.log('Alternate Display, PNG capture and 3-second MP4 metadata passed');
      }
      assert.equal(errors, 0, 'Unexpected script error or blocked request');
      console.log(`${width} × ${height} navigation passed`);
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
    'screening', 'refolding', 'human', 'pdf', 'edits', 'dynamics']) {
    if (!tabs.some(tab => id(tab) === name)) return 'missing ' + name;
  }
  const model = tabs.find(tab => id(tab) === 'model');
  if (reload) return active(model) ? 'ok' : 'Model was not restored';
  const home = tabs[0];
  if (id(home) !== 'home' || !active(home) || !visible(search)) return 'Home landing page';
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
