// Optional fourth engine. Run a stock Playwright WebKit browser in a
// private context. WebKit builds and Apple Safari have different host APIs.
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';

export async function withWebKit(binary, test, {expectedResource} = {}) {
  const module = binary.slice('--webkit='.length);
  const {webkit} = await import(module ? pathToFileURL(module).href : 'playwright');
  const browser = await webkit.launch({headless: true});
  const errors = [];
  let context, page, touch, origin, simulated = 0;
  function record(message) {
    if (message.type() !== 'error') return;
    // WebKit includes its HTTP diagnostics in the console. Separate only
    // actual browser diagnostics for faults injected by the current test.
    // An exception or a console.error() from a script must always fail.
    const detail = message.text(), location = message.location();
    if (expectedResource && !message.args().length && !location.lineNumber && !location.columnNumber &&
        location.url && detail.startsWith('Failed to load resource:')) {
      const url = new URL(location.url);
      const status = detail.match(/status of (\d{3})\b/);
      const dropped = /Server returned nothing \(no headers, no data\)$/.test(detail);
      if (url.origin === origin && (status || dropped) &&
          expectedResource(url.pathname, dropped ? 'dropped' : Number(status[1]))) {
        simulated++;
        return;
      }
    }
    errors.push(detail);
  }
  try {
    await test({
      errors, version: 'WebKit/' + browser.version(),
      async viewport(width, height, mobile = false) {
        const viewport = {width, height};
        if (page && touch === mobile) return page.setViewportSize(viewport);
        await context?.close();
        touch = mobile;
        context = await browser.newContext({
          viewport, hasTouch: touch, isMobile: touch, acceptDownloads: false, serviceWorkers: 'block',
        });
        await context.route('**/*', route => {
          const target = new URL(route.request().url());
          return origin && target.origin === origin ? route.continue() : route.abort();
        });
        page = await context.newPage();
        page.on('pageerror', err => errors.push(String(err)));
        page.on('console', record);
      },
      async navigate(url) {
        const target = new URL(url);
        assert.equal(target.hostname, '127.0.0.1');
        assert.equal(target.protocol, 'http:');
        origin ??= target.origin;
        assert.equal(origin, target.origin);
        await page.goto(url);
      },
      async cancelReload() {
        await Promise.all([
          page.waitForEvent('dialog', {timeout: 5000}).then(async dialog => {
            await dialog.dismiss();
            assert.equal(dialog.type(), 'beforeunload');
          }),
          assert.rejects(page.reload({waitUntil: 'commit', timeout: 7000}), /cancelled by beforeunload/),
        ]);
      },
      evaluate: expression => page.evaluate(expression),
      key: (key, shift = false) => page.keyboard.press((shift ? 'Shift+' : '') + key),
      move(x, y) {
        assert.ok(!touch, 'Touch input has no hover');
        return page.mouse.move(x, y);
      },
      click: (x, y) => touch ? page.touchscreen.tap(x, y) : page.mouse.click(x, y),
      screenshot: () => page.screenshot(),
    });
    if (simulated) console.log('Expected WebKit network diagnostics during simulated failures:', simulated);
    assert.deepEqual(errors, [], 'Uncaught browser exceptions or console errors');
  } finally {
    await browser.close();
  }
}
