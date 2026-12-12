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
// its choices, citation-review IDs, inspection buttons and URLs so replacing it creates fresh controls.
// Prefix verified single-choice recommendations with "study-" to also mark those inputs.
function evidenceFragment(document, card, initial) {
  let markup;
  let children;
  const fragment = {
    writes: 0,
    set innerHTML(html) {
      this.writes++;
      if (this.contains(document.activeElement)) document.activeElement = null;
      markup = html;
      children = html.split(" ").filter(Boolean).map(token => {
        const [value, alias] = token.split("|");
        const link = value.startsWith("https://");
        const inspect = value.startsWith("inspect-");
        const marker = inspect ? "data-hotspot-highlight" :
          value.startsWith("review-") ? "data-citation-review" : "data-hotspot-choice";
        return {
          tagName: link ? "A" : inspect ? "BUTTON" : "INPUT", value, href: link ? value : "", checked: false,
          disabled: false,
          hasAttribute: attr => !link && (attr === marker || (attr === "data-review-aliases" && Boolean(alias))
            || (attr === "data-hotspot-recommended" && value.startsWith("study-"))),
          getAttribute: attr => attr === "data-review-aliases" ? alias :
            attr === "data-hotspot-highlight" && inspect ? value : null,
          closest: selector => selector === "[data-hotspot-selector]" ? card : null,
          focus(options) { this.focusOptions = options; document.activeElement = this; },
        };
      });
    },
    get innerHTML() { return markup; },
    contains(node) { return children?.includes(node) ?? false; },
    querySelectorAll(selector) {
      if (selector === "a[href]") return children.filter(node => node.tagName === "A");
      const markers = selector.split(",").map(part => {
        const match = /^\[(data-hotspot-choice|data-hotspot-recommended|data-citation-review|data-hotspot-highlight)\](:checked)?$/.exec(part.trim());
        assert.ok(match, `unsupported fixture selector ${part}`);
        return {attribute: match[1], checkedOnly: Boolean(match[2])};
      });
      return children.filter(node => markers.some(rule =>
        node.hasAttribute(rule.attribute) && (!rule.checkedOnly || node.checked)));
    },
  };
  fragment.innerHTML = initial;
  fragment.writes = 0;
  return fragment;
}

function harness({sections = {A: "a https://example.org/study", B: "b"}, revision = "0", ignoreAbort = false,
  recommendations = true, formFields = {}, countFields = [], submitButtons = []} = {}) {
  const navigation = [];
  const requests = [];
  const timers = new Map();
  const indicators = {"run-status": {}, "run-progress": {}, "run-status-label": {}};
  const document = {...events(), activeElement: null, getElementById: id => indicators[id] ?? null};
  const fragments = new Map();
  const cards = new Map();
  for (const [selector, initial] of Object.entries(sections)) {
    const card = {
      getAttribute: key => key === "data-hotspot-selector" ? selector : null,
      querySelector(key) {
        if (key === "[data-hotspot-evidence]") return evidence;
        if (key === 'input[name="hotspot_none"]') return this.without;
        if (key === "[data-picker-value]") return this.draft;
        if (key === "[data-hotspot-declined]") return this.declined;
        return this.querySelectorAll(key)[0] ?? null;
      },
      querySelectorAll: key => evidence.querySelectorAll(key),
    };
    card.without = {name: "hotspot_none", checked: false, hasAttribute: () => false, closest: () => card};
    card.draft = {value: ""};
    card.declined = {value: ""};
    const evidence = evidenceFragment(document, card, initial);
    fragments.set(selector, evidence);
    cards.set(selector, card);
  }
  const delayNotice = {hidden: true};
  const recommend = recommendations ? {...events(), disabled: false} : null;
  const recommendationStatus = {textContent: ""};
  const panelControls = new Map([["[data-hotspot-delay]", delayNotice], ["[data-hotspot-select-recommended]", recommend],
    ["[data-hotspot-recommendation-status]", recommendationStatus]]);
  const panel = cards.size ? {...events(), querySelectorAll: key => {
    assert.equal(key, "[data-hotspot-selector]");
    return Array.from(cards.values());
  },
    querySelector: key => panelControls.get(key) ?? null,
    getAttribute: key => key === "data-hotspot-preview" ? sectionToken : revision,
  } : null;
  const form = {...events(), getAttribute: key => key === "data-step" ? "3" : null,
    querySelector: selector => selector === "[data-hotspot-preview]" ? panel : formFields[selector] ?? null,
    querySelectorAll: selector => selector === "button[type=submit]" ? submitButtons :
      selector === "[data-generation-count]" ? countFields : [],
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
  function setChecked(target, checked) {
    target.checked = checked;
    panel.emit("change", {target});
  }
  return {requests, timers, navigation, document, form, window, fragments, cards, indicators, delayNotice,
    recommend, recommendationStatus, setChecked, tick, answer};
}

function confirmationPage() {
  const accept = {type: "hidden", name: "accept", value: "count"};
  const countFields = Array.from({length: 3}, (_, index) => ({
    ...events(), type: "text", name: index ? "" : "generations_per_structure", value: index ? "" : "1", disabled: index > 0,
    reportValidity() { return this.disabled || /^[0-9]+$/.test(this.value); },
  }));
  const navigation = {tagName: "BUTTON", disabled: false, getAttribute: name => name === "name" ? "__nav" : null};
  const action = {tagName: "BUTTON", textContent: "Continue", disabled: false, setAttribute() {}};
  const page = harness({sections: {}, countFields, submitButtons: [navigation, action], formFields: {
    'input[name="accept"]': accept, 'input[name="generations_per_structure"]': countFields[0],
  }});
  const submitted = () => [accept, ...countFields].filter(field => field.name && !field.disabled)
    .map(field => [field.name, field.value]);
  function edit(index, value, event) {
    const input = countFields[index];
    page.document.activeElement = input;
    input.value = value;
    input.emit(event, {target: input, currentTarget: input});
  }
  return {page, countFields, submitted, edit, navigation, action};
}

test("all count fields reflect edits and only one count is submitted", () => {
  const {page, countFields, edit, submitted} = confirmationPage();
  assert.deepEqual(countFields.map(field => field.value), ["1", "1", "1"]);
  for (const [index, value, event] of [[0, "7", "input"], [2, "0", "change"], [1, "3", "input"], [0, "4", "change"]]) {
    edit(index, value, event);
    assert.deepEqual(countFields.map(field => field.value), [value, value, value]);
    assert.ok(countFields.every(field => !field.disabled));
    assert.deepEqual(submitted(), [["accept", "count"], ["generations_per_structure", value]]);
  }
  countFields[0].value = "6";
  page.window.emit("pageshow", {persisted: false});
  assert.deepEqual(countFields.map(field => field.value), ["6", "6", "6"]);
});

test("implicit Continue from a linked field validates the shared count before processing", () => {
  const {page, edit, navigation, action, submitted} = confirmationPage();
  edit(1, "", "input");
  let prevented = false;
  const implicitSubmit = {submitter: navigation, preventDefault() { prevented = true; }};
  page.form.emit("submit", implicitSubmit);
  assert.equal(prevented, true);
  assert.equal(navigation.disabled, false);
  assert.equal(action.textContent, "Continue");

  edit(1, "7", "input");
  prevented = false;
  page.form.emit("submit", implicitSubmit);
  assert.equal(prevented, false);
  assert.equal(navigation.disabled, true);
  assert.equal(action.textContent, "Processing");
  assert.deepEqual(submitted(), [["accept", "count"], ["generations_per_structure", "7"]]);
});

test("Continue checks the primary field without input focus and accepts a shared zero", () => {
  const {page, edit, navigation, action, submitted} = confirmationPage();
  function submit() {
    page.document.activeElement = null;
    let prevented = false;
    page.form.emit("submit", {preventDefault() { prevented = true; }});
    return prevented;
  }
  edit(2, "-1", "change");
  assert.equal(submit(), true);
  assert.equal(navigation.disabled, false);
  assert.equal(action.textContent, "Continue");
  edit(2, "0", "change");
  assert.equal(submit(), false);
  assert.deepEqual(submitted(), [["accept", "count"], ["generations_per_structure", "0"]]);
  assert.equal(action.textContent, "Processing");
});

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

test("a paper changing from a file DOI to its verified PMID keeps its mark and keyboard focus", async () => {
  const page = harness({sections: {A: "review-doi"}});
  const card = page.fragments.get("A");
  const marked = card.querySelectorAll("[data-citation-review]")[0];
  marked.checked = true;
  marked.focus();
  await page.answer("/progress", progress(1));
  await page.answer(evidencePath, snapshot(1, {A: "review-pmid|review-doi review-other"}));
  const [merged, other] = card.querySelectorAll("[data-citation-review]");
  assert.equal(merged.checked, true);
  assert.equal(other.checked, false);
  assert.equal(page.document.activeElement, merged);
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

test("an inspection button retains focus across a refresh only while its inspection remains", async () => {
  const page = harness({sections: {A: "a inspect-original", B: "b inspect-other"}});
  const evidence = page.fragments.get("A");
  const original = evidence.querySelectorAll("[data-hotspot-highlight]")[0];
  original.focus();
  await page.answer("/progress", progress(1));
  await page.answer(evidencePath, snapshot(1, {A: "a inspect-new inspect-original", B: "b inspect-other"}));
  const replacement = evidence.querySelectorAll("[data-hotspot-highlight]")[1];
  assert.notEqual(replacement, original);
  assert.equal(page.document.activeElement, replacement);
  assert.equal(replacement.focusOptions.preventScroll, true);
  assert.deepEqual(evidence.querySelectorAll("[data-hotspot-choice]:checked"), []);

  page.tick();
  await page.answer("/progress", progress(2));
  await page.answer(evidencePath, snapshot(2, {A: "a inspect-new", B: "b inspect-original"}));
  assert.equal(page.document.activeElement, null, "a changed or different-card inspection does not inherit focus");
});

test("one explicit action selects verified recommendations across untouched cards and preserves other decisions", () => {
  const page = harness({sections: {
    A: "study-a file-a review-a", B: "file-b review-b", C: "study-c", D: "study-d",
    E: "study-e file-e", F: "study-f", G: "study-g", H: "study-h", I: "study-i",
  }});
  const card = id => page.cards.get(id);
  const choices = id => card(id).querySelectorAll("[data-hotspot-choice]");
  const selected = () => Array.from(page.cards.values()).flatMap(current =>
    current.querySelectorAll("[data-hotspot-choice]:checked").map(input => input.value));
  assert.deepEqual(selected(), [], "loading evidence never selects a site");
  page.setChecked(card("A").querySelector("[data-citation-review]"), true);
  page.setChecked(card("C").without, true);
  card("D").draft.value = "retained-view|42";
  page.setChecked(choices("E")[1], true);
  choices("F")[0].disabled = true;
  page.setChecked(choices("G")[0], true);
  page.setChecked(choices("G")[0], false);
  card("I").declined.value = "study-i"; // restored by a server-rendered retry

  page.recommend.emit("click");
  assert.deepEqual(selected(), ["study-a", "file-e", "study-h"]);
  assert.match(page.recommendationStatus.textContent, /2 of 9 cards/);
  assert.equal(card("A").querySelector("[data-citation-review]").checked, true);
  assert.equal(card("C").without.checked, true);
  assert.equal(card("D").draft.value, "retained-view|42");
  page.recommend.emit("click");
  assert.deepEqual(selected(), ["study-a", "file-e", "study-h"], "repeated activation is idempotent");
  assert.match(page.recommendationStatus.textContent, /no additional/i);
});

test("late evidence requires a new activation and a refreshed choice remembers a manual deselection", async () => {
  const page = harness({sections: {A: "study-a", B: "review-b", C: "file-c"}});
  const recommended = id => page.cards.get(id).querySelector("[data-hotspot-recommended]");
  page.recommend.emit("click");
  assert.equal(recommended("A").checked, true);
  await page.answer("/progress", progress(1));
  page.setChecked(recommended("A"), false);
  await page.answer(evidencePath, snapshot(1, {A: "review-a study-a", B: "study-b review-b", C: "file-c"}));
  assert.equal(recommended("A").checked, false);
  assert.equal(recommended("B").checked, false);
  assert.match(page.recommendationStatus.textContent, /new recommendations.*again/i);
  page.recommend.emit("click");
  assert.equal(recommended("A").checked, false, "refresh preserves the veto for this evidence choice");
  assert.equal(recommended("B").checked, true);
  assert.equal(page.cards.get("C").querySelector("[data-hotspot-choice]").checked, false);
  page.tick();
  await page.answer("/progress", progress(2));
  await page.answer(evidencePath, snapshot(2, {A: "study-replacement", B: "study-b", C: "file-c"}));
  assert.equal(recommended("A").checked, false, "a new choice remains unchecked until requested");
  page.recommend.emit("click");
  assert.equal(recommended("A").checked, true, "a previous decision applies only to its original choice");
});

test("manual mode and submission cannot acquire batch selections from a pending update", async () => {
  const manual = harness({sections: {A: "review-a"}, recommendations: false});
  await manual.answer("/progress", progress(1));
  await manual.answer(evidencePath, snapshot(1, {A: "review-a file-a"}));
  assert.equal(manual.recommend, null);
  assert.deepEqual(manual.cards.get("A").querySelectorAll("[data-hotspot-choice]:checked"), []);

  const page = harness({sections: {A: "study-a"}, ignoreAbort: true});
  await page.answer("/progress", progress(1));
  page.form.emit("submit");
  page.recommend.emit("click");
  await page.answer(evidencePath, snapshot(1, {A: "study-late"}));
  assert.deepEqual(page.cards.get("A").querySelectorAll("[data-hotspot-choice]:checked"), []);
  assert.equal(page.fragments.get("A").writes, 0);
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

test("citation reviews stay with their file and chain across live refreshes", async () => {
  const url = "https://example.org/study";
  const original = "review-" + "a".repeat(64);
  const otherChain = "review-" + "b".repeat(64);
  const replacement = "review-" + "c".repeat(64);
  const page = harness({sections: {A: `a ${url} ${original}`, B: `b ${url} ${otherChain}`}});
  const a = page.fragments.get("A"), b = page.fragments.get("B");
  const review = fragment => fragment.querySelectorAll("[data-citation-review]")[0];
  await page.answer("/progress", progress(1));
  review(a).checked = true;
  review(a).focus();
  await page.answer(evidencePath, snapshot(1, {A: `${url} ${original} a x`, B: `${otherChain} b ${url} z`}));
  assert.equal(review(a).checked, true);
  assert.equal(page.document.activeElement, review(a));
  assert.equal(review(a).focusOptions.preventScroll, true);
  assert.equal(review(b).checked, false);
  assert.deepEqual(a.querySelectorAll("[data-hotspot-choice]:checked"), []);
  assert.deepEqual(b.querySelectorAll("[data-hotspot-choice]:checked"), []);
  page.tick();
  await page.answer("/progress", progress(2));
  await page.answer(evidencePath, snapshot(2, {A: `${url} ${replacement} a`, B: `${otherChain} b ${url} z`}));
  assert.equal(review(a).checked, false, "the same citation URL on a replacement file has a different ID");
  assert.notEqual(page.document.activeElement, review(a));
  assert.deepEqual(a.querySelectorAll("[data-hotspot-choice]:checked"), []);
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
