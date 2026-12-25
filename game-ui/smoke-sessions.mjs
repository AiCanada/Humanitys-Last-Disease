// Three windows on one inert server. No job is submitted. The embedded
// Disease and Longevity run status stays on the fixture.
import assert from "node:assert/strict";
import {setTimeout as delay} from "node:timers/promises";
import {withBrowser} from "./smoke-browser.mjs";

const [browser, port = "4212"] = process.argv.slice(2);
assert.ok(browser && /^\d+$/.test(port), "Usage: node smoke-sessions.mjs <browser> [fixture port]");
const origin = "http://127.0.0.1:" + port;
const panels = ["home", "disease", "longevity", "viewer", "dynamics", "edits", "structures", "results", "pdf", "power", "machines"];
const started = await fetch(origin + "/ui-check", {redirect: "error"});
assert.equal(started.status, 200);
assert.equal((await started.json()).fixture, "two-sample-panels", "Start smoke-workflows.py first");

async function fixture(body) {
  const response = await fetch(origin + "/ui-check", {
    method: "POST",
    headers: {"Content-Type": "application/json", "X-Game-UI": "1", Origin: origin},
    body: JSON.stringify(body),
  });
  assert.equal(response.status, 200, "Fixture update failed");
}

await withBrowser(browser, async ({call}) => {
  async function page(session) {
    const invoke = (method, params, timeout) => call(method, params, timeout, session);
    await invoke("Page.enable");
    await invoke("Runtime.enable");
    const read = async expression => (await invoke("Runtime.evaluate", {
      expression, returnByValue: true, awaitPromise: true,
    })).result.value;
    const until = async (expression, message) => {
      const end = Date.now() + 20000;
      do {
        if (await read("!!(" + expression + ")")) return;
        await delay(50);
      } while (Date.now() < end);
      assert.fail(message + " " + JSON.stringify(await read("document.body?.innerText?.slice(0,180)")));
    };
    return {read, until, invoke};
  }

  async function open(session, url) {
    const view = await page(session);
    await view.invoke("Page.navigate", {url});
    await view.until('document.querySelector("#tab-home") && window.gameSession', "Workspace did not load");
    return view;
  }

  const first = await open(undefined, origin + "/");
  const extras = [];
  for (let index = 0; index < 2; index += 1) {
    const created = await call("Target.createTarget", {url: "about:blank"});
    const attached = await call("Target.attachToTarget", {targetId: created.targetId, flatten: true});
    extras.push({targetId: created.targetId, view: await open(attached.sessionId, origin + "/")});
  }
  const views = [first, ...extras.map(item => item.view)];

  async function mark(view, index) {
    const name = "window-" + index + ".pdb";
    const label = "only-window-" + index;
    await view.read(`(() => {
      const set = (id, value) => {
        const node = document.getElementById(id);
        node.value = value;
        node.dispatchEvent(new Event("input", {bubbles: true}));
      };
      set("generations-per-structure", String(${index + 1}));
      set("longevity-search", ${JSON.stringify("pmid-window-")}+${index});
      set("project-name", ${JSON.stringify("Window ")}+${index});
      set("report-search", ${JSON.stringify(label)});
      const list = new DataTransfer();
      list.items.add(new File(["ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00           C\\nEND\\n"], ${JSON.stringify(name)}));
      const input = document.getElementById("structure-file");
      input.files = list.files;
      input.dispatchEvent(new Event("change"));
      return true;
    })()`);
    await view.until(`document.querySelector("#local-collection")?.textContent.includes(${JSON.stringify(name)})`, "Local file did not open");
    for (const id of panels) {
      await view.read(`(() => {
        const active = document.querySelector("#tabs [aria-selected=true]")?.getAttribute("aria-controls");
        if (active === ${JSON.stringify(id)}) return true;
        const tab = document.getElementById("tab-${id}");
        const layer = document.querySelector('[data-open="${id}"].window-pick');
        (layer || tab).click();
        if (document.querySelector("#tabs [aria-selected=true]")?.getAttribute("aria-controls") !== ${JSON.stringify(id)}) tab.click();
        return true;
      })()`);
      await view.until(`document.querySelector("#tabs [aria-selected=true]")?.getAttribute("aria-controls")==="${id}"`, id + " did not open");
    }
    const text = await view.read(`[
      document.getElementById("generations-per-structure").value,
      document.getElementById("longevity-search").value,
      document.getElementById("project-name").value,
      document.getElementById("report-search").value,
      document.querySelector("#local-collection").textContent,
      document.getElementById("structure-status")?.textContent || "",
      document.getElementById("file-status")?.textContent || ""
    ]`);
    assert.equal(text[0], String(index + 1));
    assert.equal(text[1], "pmid-window-" + index);
    assert.equal(text[2], "Window " + index);
    assert.equal(text[3], label);
    assert.equal(text[4].includes(name), true);
    assert.equal(text.join(" ").includes("\\") || text.join(" ").includes("C:"), false);
    return text;
  }

  const saved = [];
  for (const [index, view] of views.entries()) saved.push(await mark(view, index + 1));
  await call("Target.closeTarget", {targetId: extras[1].targetId});
  await delay(200);
  const left = await views[0].read("document.getElementById('report-search').value");
  const right = await views[1].read("document.getElementById('report-search').value");
  assert.equal(left, saved[0][3]);
  assert.equal(right, saved[1][3]);
  assert.notEqual(left, right);

  await fixture({faults: ["delay-starts"]});
  const waited = await views[0].read(`(async () => {
    const began = performance.now();
    const response = await fetch("/api/starts");
    return {ok: response.ok, ms: performance.now() - began, runs: document.getElementById("start-log")?.textContent || ""};
  })()`);
  assert.equal(waited.ok, true);
  assert.ok(waited.ms >= 1000, "The run menu replied before the delay");
  assert.equal(waited.runs.includes("Started"), false);

  await fixture({faults: ["offline"]});
  const outage = await views[1].read(`(async () => {
    const response = await fetch("/api/library");
    return {status: response.status, search: document.getElementById("longevity-search").value,
      project: document.getElementById("project-name").value};
  })()`);
  assert.equal(outage.status, 503);
  assert.equal(outage.search, "pmid-window-2");
  assert.equal(outage.project, "Window 2");
  const during = await (await fetch(origin + "/ui-check")).json();
  assert.deepEqual(during.requests, []);
  await fixture({faults: []});
  const back = await views[0].read("(async () => (await fetch('/api/starts')).ok)()");
  assert.equal(back, true);
  assert.deepEqual(await views[0].read(`[
    document.getElementById("report-search").value,
    document.querySelector("#local-collection").textContent
  ]`), [saved[0][3], saved[0][4]]);
  const check = await (await fetch(origin + "/ui-check")).json();
  assert.deepEqual(check.requests, []);
  console.log("Three windows kept separate forms, a local file and Results through a closed window, a late menu and an outage. No start was submitted.");
});
