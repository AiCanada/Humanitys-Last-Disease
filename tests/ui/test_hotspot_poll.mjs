// Exercise the shipped page script with delayed fetch completions and a manual clock.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import test from "node:test";
import {runInNewContext} from "node:vm";

const source = readFileSync(new URL("../../src/rfproteina/disease/ui.py", import.meta.url), "utf8");
const pageScript = /^_PAGE_SCRIPT = """\r?\n([\s\S]*?)^"""/m.exec(source)[1].replaceAll("\\\\", "\\");
const settle = () => new Promise(resolve => setImmediate(resolve));
const sectionToken = "current";
const evidencePath = "/structure/hotspot-evidence/" + sectionToken;
const progress = (revision, token = sectionToken) => ({step: 3, hotspots: {token, revision}});
const snapshot = (revision, cards, token = sectionToken) => ({token, revision, cards});

function events() {
  const listeners = new Map();
  return {
    addEventListener(type, fn) {
      if (!listeners.has(type)) listeners.set(type, []);
      listeners.get(type).push(fn);
    },
    emit(type, extra = {}) {
      for (const fn of listeners.get(type) || []) fn({type, ...extra});
    },
  };
}

// The polling code treats server fragments as opaque. Represent each fragment by
// its choice values and citation URLs so replacing it creates fresh DOM controls.
function evidenceFragment(document, initial) {
  let markup;
  let children;
  const fragment = {
    writes: 0,
    set innerHTML(html) {
      this.writes++;
      if (this.contains(document.activeElement)) document.activeElement = null;
      markup = html;
      children = html.split(" ").filter(Boolean).map(value => {
        const link = value.startsWith("https://");
        return {
          tagName: link ? "A" : "INPUT", value, href: link ? value : "", checked: false,
          hasAttribute: attr => !link && attr === "data-hotspot-choice",
          focus(options) { this.focusOptions = options; document.activeElement = this; },
        };
      });
    },
    get innerHTML() { return markup; },
    contains(node) { return children?.includes(node) ?? false; },
    querySelectorAll(selector) {
      if (selector === "a[href]") return children.filter(node => node.tagName === "A");
      const boxes = children.filter(node => node.tagName === "INPUT");
      return selector.endsWith(":checked") ? boxes.filter(box => box.checked) : boxes;
    },
  };
  fragment.innerHTML = initial;
  fragment.writes = 0;
  return fragment;
}

function harness({sections = {A: "a https://example.org/study", B: "b"}, revision = "0", ignoreAbort = false} = {}) {
  const navigation = [];
  const requests = [];
  const timers = new Map();
  const indicators = {"run-status": {}, "run-progress": {}, "run-status-label": {}};
  const document = {...events(), activeElement: null, getElementById: id => indicators[id] ?? null};
  const fragments = new Map(Object.entries(sections).map(([selector, html]) => [selector, evidenceFragment(document, html)]));
  const cards = Array.from(fragments, ([selector, evidence]) => ({
    getAttribute: () => selector, querySelector: () => evidence,
  }));
  const delayNotice = {hidden: true};
  const panel = cards.length ? {...events(), querySelectorAll: () => cards,
    querySelector: key => key === "[data-hotspot-delay]" ? delayNotice : null,
    getAttribute: key => key === "data-hotspot-preview" ? sectionToken : revision,
  } : null;
  const form = {...events(), getAttribute: key => key === "data-step" ? "3" : null,
    querySelector: selector => selector === "[data-hotspot-preview]" ? panel : null, querySelectorAll: () => [],
  };
  document.querySelector = selector => selector === "form" ? form : null;
  let id = 0;
  const window = {...events(), location: {replace: path => navigation.push(path), reload: () => navigation.push("reload")},
    setTimeout(fn, delay) { timers.set(++id, {fn, delay}); return id; }, clearTimeout(key) { timers.delete(key); },
  };
  function fetch(path, options) {
    return new Promise((resolve, reject) => {
      if (!ignoreAbort) options.signal.addEventListener("abort", () => reject(new Error("aborted")), {once: true});
      requests.push({path, options, reply: (data, ok = true) => resolve({ok, json: async () => data})});
    });
  }
  function tick() {
    assert.equal(timers.size, 1, "exactly one outstanding request deadline or scheduled next poll");
    const [key, {fn, delay}] = timers.entries().next().value;
    timers.delete(key);
    fn();
    return delay;
  }
  runInNewContext(pageScript, {window, document, fetch, AbortController});
  async function answer(path, body, ok = true) {
    const last = requests.at(-1);
    assert.equal(last.path, path);
    assert.equal(last.options.cache, "no-store");
    last.reply(body, ok);
    await settle();
  }
  return {requests, timers, navigation, document, form, window, fragments, indicators, delayNotice, tick, answer};
}

test("unchanged, foreign, and absent previews only request progress", async () => {
  const page = harness({revision: "2"});
  for (const data of [progress(2), progress(6, "previous"), {step: 3}]) {
    await page.answer("/progress", data);
    assert.equal(page.tick(), 300);
  }
  assert.deepEqual(page.requests.map(req => req.path), Array(4).fill("/progress"));
  assert.equal(page.fragments.get("A").writes, 0);
  const normal = harness({sections: {}});
  await normal.answer("/progress", progress(9));
  assert.equal(normal.requests.length, 1);
});

test("changed evidence preserves live checkbox edits, keyboard focus and unchanged card controls", async () => {
  const page = harness();
  const first = page.fragments.get("A"), second = page.fragments.get("B");
  const original = first.querySelectorAll("[data-hotspot-choice]")[0];
  await page.answer("/progress", progress(1));
  original.checked = true;
  original.focus();
  await page.answer(evidencePath, snapshot(2, {A: "a x https://example.org/study", B: "b"}));
  const [retained, newChoice] = first.querySelectorAll("[data-hotspot-choice]");
  assert.equal(retained.checked, true);
  assert.equal(newChoice.checked, false);
  assert.equal(page.document.activeElement, retained);
  assert.equal(retained.focusOptions.preventScroll, true);
  assert.equal(second.writes, 0);
  page.tick();
  await page.answer("/progress", progress(2));
  assert.equal(page.requests.at(-1).path, "/progress", "coalesced revision already on screen");
  page.tick();
  await page.answer("/progress", progress(3));
  retained.checked = false;
  first.querySelectorAll("a[href]")[0].focus();
  await page.answer(evidencePath, snapshot(3, {A: "q a https://example.org/study", B: "b"}));
  assert.equal(page.document.activeElement, first.querySelectorAll("a[href]")[0]);
  assert.deepEqual(first.querySelectorAll("[data-hotspot-choice]:checked"), []);
});

test("a stale revision, incomplete document, or wrong token cannot partially overwrite a card", async () => {
  const page = harness();
  for (const body of [snapshot(7, {A: "x"}), snapshot(5, {A: "x", B: "y"}), snapshot(8, {A: "x", B: "y"}, "old")]) {
    await page.answer("/progress", progress(6));
    await page.answer(evidencePath, body);
    assert.equal(page.fragments.get("A").writes, 0);
    assert.equal(page.fragments.get("B").writes, 0);
    page.tick();
  }
  await page.answer("/progress", progress(6));
  await page.answer(evidencePath, snapshot(7, {A: "fixed", B: "b"}));
  assert.equal(page.fragments.get("A").innerHTML, "fixed");
  assert.equal(page.tick(), 300);
});

test("hung progress and failed evidence requests back off and recover without overlap", async () => {
  const page = harness();
  const hung = page.requests[0];
  assert.ok(page.tick() > 300, "while a request is outstanding only its deadline is armed");
  assert.equal(hung.options.signal.aborted, true);
  assert.equal(page.requests.length, 1);
  await settle();
  assert.equal(page.delayNotice.hidden, true);
  assert.equal(page.tick(), 600);
  await page.answer("/progress", progress(1));
  await page.answer(evidencePath, {}, false);
  assert.equal(page.delayNotice.hidden, false);
  assert.equal(page.tick(), 1200);
  await page.answer("/progress", progress(1));
  await page.answer(evidencePath, snapshot(1, {A: "a", B: "b"}));
  assert.equal(page.delayNotice.hidden, true);
  assert.equal(page.tick(), 300);
});

test("delayed evidence is announced only on the active panel and clears on submit", async () => {
  const page = harness(), normal = harness({sections: {}});
  for (const current of [page, normal]) {
    for (let i = 0; i < 2; i++) {
      await current.answer("/progress", {}, false);
      current.tick();
    }
  }
  assert.equal(normal.delayNotice.hidden, true);
  assert.equal(page.delayNotice.hidden, false);
  await page.answer("/progress", progress(1, "other"));
  assert.equal(page.delayNotice.hidden, false);
  page.form.emit("submit");
  assert.equal(page.delayNotice.hidden, true);
  await page.answer("/progress", {}, false);
  assert.equal(page.delayNotice.hidden, true);
});

test("submit interrupts an evidence request, paints active progress and follows the next step", async () => {
  const page = harness();
  await page.answer("/progress", progress(1));
  const request = page.requests.at(-1);
  page.form.emit("submit");
  assert.equal(request.options.signal.aborted, true);
  await settle();
  assert.equal(page.tick(), 0);
  await page.answer("/progress", {...progress(2), active: true, done: 1, total: 3, label: "File", action: "Downloading"});
  assert.equal(page.indicators["run-status"].hidden, false);
  assert.equal(page.indicators["run-progress"].value, 1);
  assert.equal(page.indicators["run-status-label"].textContent, "Downloading 1 of 3: File");
  page.tick();
  await page.answer("/progress", {...progress(2), step: 4});
  assert.deepEqual(page.navigation, ["/step/4"]);
  assert.equal(page.fragments.get("A").writes, 0);
});

test("submission bypasses an idle retry delay, and ordinary panels still follow results and closure", async () => {
  const page = harness({sections: {}});
  await page.answer("/progress", {}, false);
  page.form.emit("submit");
  assert.equal(page.requests.length, 2);
  await page.answer("/progress", {step: 3, results: 2});
  assert.equal(page.tick(), 300);
  await page.answer("/progress", {step: 3, results: 3});
  assert.deepEqual(page.navigation, ["reload"]);
  assert.equal(page.timers.size, 0);
  const closed = harness({sections: {}});
  await closed.answer("/progress", {closed: true});
  assert.deepEqual(closed.navigation, ["/closed"]);
  assert.equal(closed.timers.size, 0);
});

test("pagehide cancels work, restored tabs poll afresh, and a late completion cannot restart the old poll", async () => {
  const page = harness({ignoreAbort: true});
  await page.answer("/progress", progress(1));
  const old = page.requests.at(-1);
  page.window.emit("pagehide");
  assert.equal(old.options.signal.aborted, true);
  page.window.emit("pageshow", {persisted: true});
  await page.answer("/progress", progress(2));
  await page.answer(evidencePath, snapshot(2, {A: "current", B: "b"}));
  old.reply(snapshot(1, {A: "wrong", B: "b"}));
  await settle();
  assert.equal(page.fragments.get("A").innerHTML, "current");
  assert.equal(page.tick(), 300);
  page.form.emit("submit");
  page.window.emit("pagehide");
  page.window.emit("pageshow", {persisted: true});
  assert.deepEqual(page.navigation, ["/"]);
});
