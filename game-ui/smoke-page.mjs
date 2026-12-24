// Use a fresh, disposable browser profile for each integration test. The
// Chromium path reuses the repository's pipe. Firefox provides WebDriver BiDi.
import assert from 'node:assert/strict';
import {spawn} from 'node:child_process';
import {EventEmitter, once} from 'node:events';
import {mkdtemp, realpath, rm, writeFile} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {basename, dirname, join} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from './smoke-browser.mjs';
import {withWebKit} from './smoke-webkit.mjs';

export function withTestPage(binary, test, options) {
  if (binary === '--webkit' || binary.startsWith('--webkit=')) return withWebKit(binary, test, options);
  if (/^firefox(?:\.exe)?$/i.test(basename(binary))) return withFirefox(binary, test);
  return withBrowser(binary, async ({call, events, waitFor}) => {
    const errors = [];
    events.on('Runtime.exceptionThrown', ({params: {exceptionDetails: e}}) => {
      errors.push(e.exception?.description || e.text);
    });
    events.on('Runtime.consoleAPICalled', ({params: e}) => {
      if (e.type === 'error') errors.push(e.args.map(arg => arg.value || arg.description).join(' '));
    });
    await call('Page.enable');
    await call('Runtime.enable');
    // A new headless target can be visible but unfocused. Fullscreen
    // requests need the active page even following a real mouse click.
    await call('Page.bringToFront');
    const version = await call('Browser.getVersion');
    let touch = false;
    await test({
      errors, version: version.product, call,
      async cancelReload() {
        const opened = waitFor('Page.javascriptDialogOpening', 5000);
        await Promise.all([call('Page.reload'), opened.then(async ({params}) => {
          assert.equal(params.type, 'beforeunload');
          const closed = waitFor('Page.javascriptDialogClosed', 5000);
          await call('Page.handleJavaScriptDialog', {accept: false});
          assert.equal((await closed).params.result, false);
        })]);
      },
      async navigate(url) {
        const loaded = waitFor('Page.loadEventFired');
        const result = await call('Page.navigate', {url});
        assert.ok(!result.errorText, result.errorText);
        await loaded;
      },
      async viewport(width, height, mobile = false) {
        await call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile});
        await call('Emulation.setTouchEmulationEnabled', {enabled: mobile});
        touch = mobile;
      },
      async evaluate(expression) {
        const {result} = await call('Runtime.evaluate', {expression, returnByValue: true, awaitPromise: true}, 60000);
        return result.value;
      },
      async key(key, shift = false) {
        if (key === 'Control+k') {
          for (const type of ['keyDown', 'keyUp']) {
            await call('Input.dispatchKeyEvent', {key:'k', type, code:'KeyK', windowsVirtualKeyCode:75, modifiers:2});
          }
          return;
        }
        const code = {Enter: 13, Tab: 9, Escape: 27, ArrowLeft: 37, ArrowUp: 38, ArrowRight: 39, ArrowDown: 40,
          '0': 48, '=': 187, '-': 189}[key] ?? 0;
        const physical = {'0': 'Digit0', '=': 'Equal', '-': 'Minus'}[key] || key;
        for (const type of ['keyDown', 'keyUp']) {
          // Without the carriage return CDP emits key down/up but no
          // keypress, so even a native button doesn't activate on Enter.
          const text = key === 'Enter' && type === 'keyDown' ? '\r' : '';
          await call('Input.dispatchKeyEvent', {key, type, code: physical, text, windowsVirtualKeyCode: code, modifiers: shift ? 8 : 0});
        }
      },
      move(x, y) {
        assert.ok(!touch, 'Touch input has no hover');
        return call('Input.dispatchMouseEvent', {type: 'mouseMoved', x, y});
      },
      async click(x, y) {
        if (touch) {
          await call('Input.dispatchTouchEvent', {type: 'touchStart', touchPoints: [{x, y}]});
          await call('Input.dispatchTouchEvent', {type: 'touchEnd', touchPoints: []});
          return;
        }
        for (const type of ['mousePressed', 'mouseReleased']) {
          await call('Input.dispatchMouseEvent', {type, x, y, button: 'left', clickCount: 1});
        }
      },
      async screenshot() {
        return Buffer.from((await call('Page.captureScreenshot', {format: 'png'})).data, 'base64');
      },
    });
    assert.deepEqual(errors, [], 'Uncaught browser exceptions or console errors');
  });
}

class MissingWindow extends Error {}

async function withFirefox(binary, test) {
  // A BiDi session can expose null IDs or lose its new window on Windows.
  // Only restart before loading the app. Never retry a test or an action.
  for (let attempt = 1; ; attempt++) {
    try {
      return await firefoxSession(binary, test);
    } catch (error) {
      if (!(error instanceof MissingWindow) || attempt >= 4) throw error;
      console.warn(error.message + '. Retrying startup with a fresh profile.');
    }
  }
}

async function firefoxSession(binary, test) {
  const root = await realpath(tmpdir());
  const profile = await mkdtemp(join(root, 'human-ui-firefox-'));
  let browser, socket, closed;
  try {
    await writeFile(join(profile, 'user.js'), [
      'user_pref("browser.shell.checkDefaultBrowser", false);',
      'user_pref("browser.startup.page", 0);',
      'user_pref("browser.aboutwelcome.enabled", false);',
      'user_pref("startup.homepage_welcome_url", "");',
      'user_pref("datareporting.policy.dataSubmissionEnabled", false);',
      'user_pref("network.captive-portal-service.enabled", false);',
      'user_pref("network.connectivity-service.enabled", false);',
      'user_pref("network.proxy.type", 1);',
      'user_pref("network.proxy.http", "127.0.0.1");',
      'user_pref("network.proxy.http_port", 1);',
      'user_pref("network.proxy.ssl", "127.0.0.1");',
      'user_pref("network.proxy.ssl_port", 1);',
      'user_pref("network.proxy.no_proxies_on", "localhost,127.0.0.1");',
    ].join('\n'));
    browser = spawn(binary, [
      '-no-remote', '-headless', '-profile', profile, '--remote-debugging-port', '0', 'about:blank',
    ], {stdio: ['ignore', 'ignore', 'pipe'], windowsHide: true});
    closed = new Promise(resolve => browser.once('close', resolve));
    const endpoint = await new Promise((resolve, reject) => {
      const timer = setTimeout(() => reject(new Error('Firefox did not announce a BiDi port')), 30000);
      timer.unref();
      browser.once('error', reject);
      browser.once('exit', code => reject(new Error('Firefox closed before the test started, exit ' + code)));
      let message = '';
      browser.stderr.setEncoding('utf8').on('data', chunk => {
        message = (message + chunk).slice(-2048);
        const match = message.match(/WebDriver BiDi listening on ws:\/\/127\.0\.0\.1:(\d+)/);
        if (match) {
          clearTimeout(timer);
          resolve('ws://127.0.0.1:' + match[1] + '/session');
        }
      });
    });
    socket = new WebSocket(endpoint);
    await once(socket, 'open', {signal: AbortSignal.timeout(12000)});
    const errors = [], pending = new Map(), prompts = new EventEmitter();
    let id = 0;
    socket.addEventListener('message', ({data}) => {
      const reply = JSON.parse(data);
      if (reply.method === 'browsingContext.userPromptOpened') prompts.emit('open', reply.params);
      if (reply.method === 'log.entryAdded' && reply.params.level === 'error') {
        errors.push(reply.params.text);
      }
      const handler = pending.get(reply.id);
      if (handler) handler(reply);
    });
    socket.addEventListener('close', () => {
      for (const handler of pending.values()) handler({error: 'BiDi session closed'});
    });
    function call(method, params = {}) {
      const sequence = ++id;
      return new Promise((resolve, reject) => {
        const timer = setTimeout(() => reject(new Error('Timed out calling ' + method)), 60000);
        timer.unref();
        pending.set(sequence, reply => {
          clearTimeout(timer);
          pending.delete(sequence);
          if (reply.error) reject(new Error([method, reply.error, reply.message].filter(Boolean).join(' ')));
          else resolve(reply.result);
        });
        socket.send(JSON.stringify({id: sequence, method, params}));
      });
    }
    assert.ok((await call('session.status')).ready, 'Firefox did not accept a new session');
    const {capabilities} = await call('session.new', {
      capabilities: {alwaysMatch: {unhandledPromptBehavior: {beforeUnload: 'ignore'}}},
    });
    // The startup tab is visible but does not receive keyboard events.
    // Use a focused window. A discard during creation (Mozilla bug
    // 1935104) can still leave a usable replacement in the context tree.
    const tree = async () => (await call('browsingContext.getTree', {maxDepth: 0})).contexts;
    const startup = new Set((await tree()).map(tab => tab.context));
    if (startup.size === 1 && startup.has(null)) {
      await call('browser.close');
      await Promise.race([closed, delay(4000, null, {ref: false})]);
      throw new MissingWindow('Firefox BiDi startup context has no ID');
    }
    let context;
    for (let attempt = 0; !context && attempt < 4; attempt++) {
      try {
        const tab = attempt && (await tree()).find(t => t.context && !startup.has(t.context));
        const next = tab || await call('browsingContext.create', {type: 'window', background: false});
        await call('browsingContext.activate', {context: next.context});
        const ready = await call('script.evaluate', {
          target: {context: next.context}, awaitPromise: false, expression: 'document.hasFocus()',
        });
        if (ready.result?.value === true) context = next.context;
      } catch (error) {
        if (!/no such frame|DiscardedBrowsingContextError/.test(error.message)) throw error;
      }
      if (!context) await delay(350);
    }
    if (!context) {
      await call('browser.close');
      await Promise.race([closed, delay(4000, null, {ref: false})]);
      throw new MissingWindow('Firefox did not expose a focused tab in the temporary profile');
    }
    await call('session.subscribe', {events: ['log.entryAdded', 'browsingContext.userPromptOpened'], contexts: [context]});
    await test({
      errors, version: 'Firefox/' + capabilities.browserVersion,
      async cancelReload() {
        const [[prompt]] = await Promise.all([
          once(prompts, 'open', {signal: AbortSignal.timeout(5000)}),
          call('script.evaluate', {
            expression: 'setTimeout(()=>location.reload(),0)', target: {context}, awaitPromise: false,
          }),
        ]);
        assert.equal(prompt.context, context);
        assert.equal(prompt.type, 'beforeunload');
        assert.equal(prompt.handler, 'ignore');
        await call('browsingContext.handleUserPrompt', {context, accept: false});
      },
      navigate: url => call('browsingContext.navigate', {context, url, wait: 'complete'}),
      viewport(width, height, touch = false) {
        assert.ok(!touch, 'Use a Chromium browser for touch emulation');
        return call('browsingContext.setViewport', {context, viewport: {width, height}});
      },
      async evaluate(expression) {
        const result = await call('script.evaluate', {
          expression: 'Promise.resolve(' + expression + ').then(v => JSON.stringify(v ?? null))',
          target: {context}, awaitPromise: true,
        });
        if (result.type === 'exception') {
          throw new Error(result.exceptionDetails.text + '\n' + (result.exceptionDetails.stackTrace?.callFrames || [])
            .slice(0, 6).map(f => f.functionName + ' ' + f.lineNumber).join('\n'));
        }
        return JSON.parse(result.result.value);
      },
      key(key, shift = false) {
        const value = {Enter: '\uE006', Tab: '\uE004', Escape: '\uE00C', ArrowLeft: '\uE012',
          ArrowUp: '\uE013', ArrowRight: '\uE014', ArrowDown: '\uE015'}[key] || key;
        const actions = key==='Control+k' ? [
          {type:'keyDown',value:'\uE009'}, {type:'keyDown',value:'k'},
          {type:'keyUp',value:'k'}, {type:'keyUp',value:'\uE009'},
        ] : [{type: 'keyDown', value}, {type: 'keyUp', value}];
        if (shift) {
          actions.unshift({type: 'keyDown', value: '\uE008'});
          actions.push({type: 'keyUp', value: '\uE008'});
        }
        return call('input.performActions', {context, actions: [{id: 'keyboard', type: 'key', actions}]});
      },
      move: (x, y) => call('input.performActions', {context, actions: [{
        id: 'mouse', type: 'pointer', parameters: {pointerType: 'mouse'},
        actions: [{type: 'pointerMove', x, y, duration: 0}],
      }]}),
      click: (x, y) => call('input.performActions', {context, actions: [{
        id: 'mouse', type: 'pointer', parameters: {pointerType: 'mouse'},
        actions: [
          {type: 'pointerMove', x, y, duration: 0}, {type: 'pointerDown', button: 0}, {type: 'pointerUp', button: 0},
        ],
      }]}),
      async screenshot() {
        return Buffer.from((await call('browsingContext.captureScreenshot', {context})).data, 'base64');
      },
    });
    assert.deepEqual(errors, [], 'Uncaught browser exceptions or console errors');
    await call('browser.close');
    await Promise.race([closed, delay(4000, null, {ref: false})]);
  } finally {
    socket?.close();
    if (browser?.pid && browser.exitCode === null) browser.kill();
    await closed;
    assert.equal(dirname(await realpath(profile)), root);
    assert.equal(await realpath(profile), profile);
    await rm(profile, {recursive: true, force: true, maxRetries: 5, retryDelay: 200});
  }
}
