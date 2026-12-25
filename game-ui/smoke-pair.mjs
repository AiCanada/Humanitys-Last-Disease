// One browser launch, one fixture server, two windows. The phone window is
// the inert Mirror relay. No remote machine and no external provider.
import assert from "node:assert/strict";
import {once} from "node:events";
import {setTimeout as delay} from "node:timers/promises";
import {relay} from "../Cell/shared.mjs";
import {withBrowser} from "./smoke-browser.mjs";

const browser = process.argv[2];
const host = "127.0.0.1";
const desktopPort = 4212;
const port = 4182;
assert.ok(browser, "Usage: node smoke-pair.mjs <browser>");
const desktop = "http://" + host + ":" + desktopPort + "/";
const mirror = "http://" + host + ":" + port + "/";
const state = await (await fetch(desktop + "ui-check", {redirect: "error"})).json();
assert.equal(state.fixture, "two-sample-panels", "Start smoke-workflows.py on 4212 first");
assert.deepEqual(state.requests, []);

await withBrowser(browser, async ({call, events}) => {
  const errors = [];
  events.on("Runtime.exceptionThrown", event => errors.push(event.params.exceptionDetails.text));

  function bind(session) {
    const invoke = (method, params, timeout) => call(method, params, timeout, session);
    const read = async expression => (await invoke("Runtime.evaluate", {
      expression, returnByValue: true, awaitPromise: true,
    })).result.value;
    const until = async (condition, message) => {
      const end = Date.now() + 16000;
      do {
        assert.deepEqual(errors, []);
        if (await condition()) return;
        await delay(60);
      } while (Date.now() < end);
      assert.fail(message);
    };
    const active = () => read('document.querySelector("#tabs [aria-selected=true]")?.id.slice(4)');
    const selected = (key, who) => until(async () => await active() === key, "Expected " + key + " on " + who);
    const choose = key => read(`(() => {
      const t=document.getElementById("tab-${key}");
      const pick=t.ariaExpanded==="true" && document.querySelector('.window-pick[aria-controls="${key}"]');
      if(t.ariaSelected!=="true") (pick || t).click();
      return true;
    })()`);
    return {invoke, read, until, selected, choose};
  }

  async function open(session, url, phone) {
    const view = bind(session);
    await view.invoke("Runtime.enable");
    await view.invoke("Page.enable");
    await view.invoke("Emulation.setDeviceMetricsOverride", {
      width: phone ? 369 : 1366, height: phone ? 905 : 820, mobile: phone, deviceScaleFactor: 1,
    });
    await view.invoke("Page.navigate", {url});
    await view.until(
      async () => view.read('!!window.gameSession && !!document.querySelector("#tabs [aria-selected=true]")'),
      "Workspace did not finish loading",
    );
    return view;
  }

  const desk = await open(undefined, desktop, false);
  await desk.choose("viewer");
  await desk.selected("viewer", "desktop");

  let online = true;
  const posts = [];
  const server = relay({host, phone: host, port, desktopPort, call, authorized: () => online});
  server.on("request", request => {
    if (request.url === "/shared-navigation" && request.method === "POST") posts.push(request.headers["x-cell-tab"]);
    else if (request.method === "POST" && request.url !== "/api/directories") errors.push("Unexpected POST " + request.url);
  });
  server.listen(port, host);
  await once(server, "listening");
  try {
    const created = await call("Target.createTarget", {url: "about:blank"});
    const attached = await call("Target.attachToTarget", {targetId: created.targetId, flatten: true});
    const phone = await open(attached.sessionId, mirror, true);
    const link = () => phone.read('document.getElementById("mirror-label")?.dataset.link');
    await phone.until(async () => await link() === "ready", "Mirror did not acknowledge the desktop");
    await phone.selected("viewer", "phone");
    await phone.choose("results");
    await desk.selected("results", "desktop");
    await phone.read('document.getElementById("report-search").value="Only on this phone"');
    assert.equal(await desk.read('document.getElementById("report-search").value'), "");
    assert.deepEqual(posts, ["results"]);
    console.log("One browser launch held the desktop and Mirror windows without crossing a draft.");

    await phone.read('document.getElementById("session-open").click()');
    online = false;
    await phone.until(async () => await link() === "lost", "No loss indication");
    const retry = 'document.querySelector("#session-reads [data-read=desktop] button")';
    await phone.read(retry + ".click()");
    await phone.until(async () => await link() === "lost", "Retry claimed a disconnected desktop was ready");
    await desk.choose("viewer");
    online = true;
    await phone.read(retry + ".click()");
    await phone.until(async () => await link() === "ready", "Mirror did not recover");
    assert.equal(await phone.read('document.getElementById("report-search").value'), "Only on this phone");
    assert.equal(await desk.read('document.getElementById("report-search").value'), "");
    assert.deepEqual(posts, ["results"]);
    const after = await (await fetch(desktop + "ui-check")).json();
    assert.deepEqual(after.requests, []);
    assert.deepEqual(errors, []);
    console.log("Relay loss and recovery kept both drafts and sent no start.");
  } finally {
    server.close();
  }
});
