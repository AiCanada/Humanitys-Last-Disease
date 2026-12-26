// Use Chromium's inherited pipes. No listener, user profile or discovery file.
import assert from 'node:assert/strict';
import {execFileSync, spawn} from 'node:child_process';
import {EventEmitter, once} from 'node:events';
import {mkdtempSync, realpathSync} from 'node:fs';
import {rm} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {dirname, join} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';

// Keep the launch default and Mirror recovery suggestions in the same order.
export const sharedDesktopPorts = Object.freeze([4183, 4176]);
export async function withBrowser(binary, test, options = {}) {
  const {sharedWindow, sharedPort = sharedDesktopPorts[0], afterRestart} = options;
  if (sharedWindow) assert.ok(sharedDesktopPorts.includes(sharedPort), 'Unsupported shared Game UI port');
  const root = realpathSync(tmpdir());
  const profile = mkdtempSync(join(root, sharedWindow ? 'human-cell-' : 'human-ui-smoke-'));
  try {
    await runProfile(binary, test, profile, options);
    // A new process rules out an in-memory cache surviving a page reload.
    // Only the disposable profile created above can be reopened.
    if (afterRestart) await runProfile(binary, afterRestart, profile, options);
  } finally {
    assert.equal(dirname(realpathSync(profile)), root);
    assert.equal(realpathSync(profile), profile);
    await rm(profile, {recursive: true, force: true, maxRetries: 4, retryDelay: 200});
  }
}

async function runProfile(binary, test, profile, {
  sharedWindow = false, sharedPort = sharedDesktopPorts[0], highPerformance = false, webgl1Only = false, webglDisabled = false,
}) {
  let browser, closed, expectedStop = false;
  try {
    browser = spawn(binary, [
      ...(sharedWindow ? [`--app=http://127.0.0.1:${sharedPort}/`, '--window-size=1100,810'] : ['--headless=new']),
      ...(highPerformance ? ['--force-high-performance-gpu'] : []),
      ...(webgl1Only ? ['--disable-webgl2'] : []),
      ...(webglDisabled ? ['--disable-webgl'] : []),
      '--remote-debugging-pipe', `--user-data-dir=${profile}`,
      '--disable-background-networking', '--disable-component-update', '--disable-sync',
      '--disable-extensions', '--no-first-run', '--no-default-browser-check', '--no-proxy-server',
      '--host-resolver-rules=MAP * ~NOTFOUND, EXCLUDE 127.0.0.1', ...(sharedWindow ? [] : ['about:blank']),
    ], {stdio: ['ignore', 'ignore', 'ignore', 'pipe', 'pipe'], windowsHide: !sharedWindow});
    closed = new Promise(done => browser.once('close', done));
    const stopped = new AbortController();
    const fail = error => { if (!expectedStop) stopped.abort(error); };
    const stop = () => {
      // End the process tree here. Browser.close would let pagehide store a drag.
      expectedStop = true;
      if (!browser?.pid || browser.exitCode !== null) return;
      if (process.platform === 'win32') {
        try {
          execFileSync('taskkill', ['/PID', String(browser.pid), '/T', '/F'], {stdio: 'ignore'});
          return;
        } catch { /* The pipe kill below still ends this process. */ }
      }
      browser.kill();
    };
    browser.once('error', fail);
    browser.once('exit', code => fail(new Error(`Test browser exited with code ${code}`)));
    const events = new EventEmitter();
    let sessionId, id = 0;

    // A pipe read may contain part of a UTF-8 character, part of a message,
    // or multiple replies. Decode before splitting on the protocol delimiter.
    const [, , , input, output] = browser.stdio;
    input.on('error', fail);
    output.on('error', fail);
    let pending = '';
    output.setEncoding('utf8').on('data', chunk => {
      if (stopped.signal.aborted) return;
      try {
        const messages = (pending + chunk).split('\0');
        pending = messages.pop();
        for (const raw of messages) {
          const message = JSON.parse(raw);
          events.emit(String(message.id ?? message.method), message);
        }
      } catch (error) {
        fail(error);
      }
    });
    function send(method, params = {}, session) {
      stopped.signal.throwIfAborted();
      const attached = method.startsWith('Browser.') ? undefined : (session ?? sessionId);
      input.write(JSON.stringify({id: ++id, method, params, sessionId: attached}) + '\0');
      return id;
    }
    async function waitFor(event, timeout = 20000) {
      const signal = AbortSignal.any([stopped.signal, AbortSignal.timeout(timeout)]);
      try {
        const [reply] = await once(events, String(event), {signal});
        return reply;
      } catch (error) {
        stopped.signal.throwIfAborted();
        throw new Error(`Timed out waiting for browser event ${event}`, {cause: error});
      }
    }
    async function call(method, params, timeout, session) {
      const reply = await waitFor(send(method, params, session), timeout);
      const error = reply.error?.message || reply.result?.exceptionDetails?.exception?.description;
      assert.ok(!reply.error && !reply.result?.exceptionDetails, `Failed browser command ${method}${error ? `\n${error}` : ''}`);
      return reply.result;
    }
    const {targetInfos} = await call('Target.getTargets');
    const page = targetInfos.find(target => target.type === 'page') ||
      await call('Target.createTarget', {url: 'about:blank'});
    ({sessionId} = await call('Target.attachToTarget', {targetId: page.targetId, flatten: true}));
    await test({send, call, events, waitFor, profile, stopped: stopped.signal, stop});
    if (expectedStop || (sharedWindow && stopped.signal.aborted)) return;
    stopped.signal.throwIfAborted();
    send('Browser.close');
    await Promise.race([closed, delay(1500, null, {ref: false})]);
  } finally {
    if (browser?.pid && browser.exitCode === null) browser.kill();
    await closed;
  }
}
