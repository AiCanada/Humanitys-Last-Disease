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

// This fixture also serves smoke-workflows.mjs. Start with a fresh log
// before opening the first window, then account for every request.
await fixture({clear:true});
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
  await checkReceipts(views[0],views[1]);
  const after = await (await fetch(origin + "/ui-check")).json();
  assert.deepEqual(after.requests, []);
  assert.deepEqual(after.cancels, []);
  await fixture({faults:["sticky-running"]});
  const tab = views[1];
  const storage = await tab.read(`(() => {
    const original = Storage.prototype.setItem;
    try {
      Storage.prototype.setItem = function(key, value) {
        if (this===localStorage && key==="game-start-job:job-1") throw new DOMException("Full","QuotaExceededError");
        return original.call(this,key,value);
      };
      return gameJobReceipts.save({token:"job-1",label:"Only this tab"});
    } finally { Storage.prototype.setItem = original; }
  })()`);
  assert.equal(storage,"sessionStorage");
  assert.deepEqual(await views[0].read("receipts()"),[]);
  await tab.invoke("Page.reload");
  await tab.until('document.querySelector("#start-log [data-job=job-1]") && '+
    'document.querySelector("#start-storage:not([hidden])")?.textContent.includes("only in this tab")',
    "The tab-only receipt lost its warning on reload");
  await fixture({faults:[]});
  await tab.until('document.querySelector("#start-log [data-outcome=reply]") && '+
    'document.getElementById("start-storage").hidden && !window.gameJobReceipts.read().length',
    "Finishing the tab-only job left a stale warning or receipt");
  const finished = await (await fetch(origin+"/ui-check")).json();
  assert.deepEqual(finished.requests,[]);
  assert.deepEqual(finished.cancels,[]);
  console.log("Tab-only status and warning survived reload, cleared on completion and stayed private.");
}).finally(()=>fixture({faults:[]}));

// Intercept every job operation inside the disposable pages. A second
// window can start, finish or cancel a different receipt at any point.
function installFakeJobs(name) {
  const real = window.fetch;
  const el = id => document.getElementById(id);
  const state = job => localStorage.getItem("fixture-state-"+job) || "running";
  window.sent = [];
  // Other renderer processes receive storage events asynchronously.
  // Synchronize on those events before inspecting their copies of the list.
  window.receiptChanges = [];
  window.addEventListener("storage", event => {
    if (event.key?.startsWith("game-start-job:"))
      receiptChanges.push((event.newValue===null ? "remove " : "add ")+event.key.slice("game-start-job:".length));
  });
  window.fetch = async (url,options) => {
    const path = new URL(url,location.href);
    if (path.pathname==="/api/start") {
      sent.push("start "+name);
      return Response.json({state:"running",job:name});
    }
    if (path.pathname==="/api/start-status") {
      const job = path.searchParams.get("job");
      const current = state(job);
      if (current==="late") {
        // Observe the abort, then simulate a response already in flight.
        options.signal.addEventListener("abort",()=>{ window.staleReadAborted = true; },{once:true});
        await new Promise(done=>{ window.releaseStatus = done; });
        return Response.json({state:"finished",sentence:"Stale reply"});
      }
      return Response.json({state:current});
    }
    if (path.pathname==="/api/start-cancel") {
      const {job} = JSON.parse(options.body);
      sent.push("cancel "+job);
      if (window.loseCancel) throw Error("Fixture connection lost");
      localStorage.setItem("fixture-state-"+job,"failed");
      return Response.json({state:"failed",sentence:"The run stopped before it finished."});
    }
    return real(url,options);
  };
  window.fire = id => el(id).click();
  window.receipts = () => window.gameJobReceipts.read().map(entry=>entry.token).sort();
  window.cancelRow = id => el("start-log").querySelector('[data-job="'+id+'"] .start-cancel').click();
  el("home-start").open = true;
  window.gameRecords.selectRun("sample-a");
  for (const item of el("start-options").querySelectorAll("input[data-kind]:checked")) item.click();
  el("start-results-list").querySelector("input").click();
}

async function checkReceipts(left,right) {
  const settled = '!document.getElementById("run-selected").disabled';
  const paused = settled + ' && !document.getElementById("start-check").hidden';
  const ready = '!document.getElementById("start-active").hidden';
  for (const [page,name] of [[left,"one"],[right,"two"]]) {
    await page.until('document.querySelector("#start-results-list input")',"Missing inert results action");
    await page.read("(" + installFakeJobs + ")(" + JSON.stringify(name) + ")");
    await page.read('fire("run-selected")');
    await page.until('receipts().includes("' + name + '")',"Receipt was not saved");
  }
  await left.until('receiptChanges.includes("add two")',"First window missed the second receipt");
  assert.deepEqual(await left.read("receipts()"),["one","two"]);
  await right.read('localStorage.setItem("fixture-state-two","finished")');
  await right.until(settled+" && "+ready, "A completed job obscured another window's receipt");
  assert.deepEqual(await right.read("receipts()"),["one"]);
  await left.read('fire("start-stop")');
  await left.until(paused, "Stop waiting did not pause the receipt");
  assert.deepEqual(await left.read("sent"),["start one"]);
  await left.read('window.gameJobReceipts.save({...window.gameJobReceipts.read()[0],token:"three"})');
  await right.until('receiptChanges.includes("add three") && '+ready,"Second window missed the new receipt");
  await right.read('localStorage.setItem("fixture-state-three","late"); fire("start-active")');
  await right.until('window.releaseStatus && document.querySelectorAll("#start-log .start-cancel").length===2',
    "Could not inspect both receipts");
  const {root} = await right.invoke("DOM.getDocument");
  const {nodeIds} = await right.invoke("DOM.querySelectorAll",{nodeId:root.nodeId,selector:"#start-log .start-cancel"});
  assert.equal(nodeIds.length,2);
  for (const language of ["en","fr-CA","en"]) {
    await right.read('window.gameLocale.select("'+language+'")');
    const caption = language==="en" ? "Cancel job" : "Annuler la tâche";
    await right.until('document.querySelector(".start-cancel").textContent==='+JSON.stringify(caption),
      "The action was not translated");
    const names = await right.read('[...document.querySelectorAll("#start-log strong")].map(n=>n.textContent)');
    assert.equal(names[0],names[1]);
    for (const [index,nodeId] of nodeIds.entries()) {
      const {nodes} = await right.invoke("Accessibility.getPartialAXTree",{nodeId,fetchRelatives:false});
      assert.equal(nodes[0].role.value,"button");
      assert.equal(nodes[0].name.value,caption+" 0"+(index+1)+" "+names[index]);
      assert.ok(nodes[0].description.value);
    }
  }
  console.log("Same-name jobs expose separate numbered cancel buttons and start times in English and French.");
  await right.read('cancelRow("three"); fire("start-cancel"); releaseStatus()');
  assert.equal(await right.read("window.staleReadAborted"),true);
  await right.until('document.getElementById("start-log").textContent.includes("stopped before it finished")',
    "A stale status replaced a confirmed cancellation");
  assert.deepEqual(await right.read("sent"),["start two","cancel three"]);
  assert.deepEqual(await right.read("receipts()"),["one"]);
  await right.read('fire("start-stop")');
  await right.until(paused,"Lost the other active job");
  await right.read('window.loseCancel=true; cancelRow("one"); fire("start-cancel")');
  await right.until(paused+' && document.getElementById("start-log").textContent.includes("Cancellation unconfirmed")',
    "A lost cancellation response incorrectly settled the job");
  await left.until('receiptChanges.includes("remove three") && document.getElementById("start-active").hidden',
    "First window did not clear the completed receipt");
  assert.deepEqual(await left.read("receipts()"),["one"]);
  await left.read('fire("start-check"); cancelRow("one")');
  await left.until('document.getElementById("start-confirm").open && document.activeElement.id==="start-keep"',
    "A pending cancellation should start with the non-destructive action focused");
  await left.read('localStorage.setItem("fixture-state-one","finished")');
  await left.until(settled+' && receipts().length===0',"Final status did not clear the last receipt");
  await left.until('!document.getElementById("start-confirm").open && document.activeElement.id==="start-status"',
    "A job finished during confirmation without returning focus to its status");
  assert.deepEqual(await left.read("sent"),["start one"]);
  assert.deepEqual(await right.read("sent"),["start two","cancel three","cancel one"]);
  console.log("Independent job receipts, pause, one-job cancellation, stale GET and lost confirmation passed.");
}
