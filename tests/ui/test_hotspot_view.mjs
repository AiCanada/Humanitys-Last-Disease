// Run with node --test tests/ui/test_hotspot_view.mjs. No packages or WebGL are
// required. Run the production script with a minimal DOM and viewer adapter.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import test from "node:test";
import {runInNewContext} from "node:vm";
import {gunzipSync} from "node:zlib";

const source = readFileSync(new URL("../../src/rfproteina/disease/hotspot_view.py", import.meta.url), "utf8");
const script = /^PICKER_SCRIPT = r"""\r?\n([\s\S]*?)^"""/m.exec(source)?.[1];
assert.ok(script, "find the production browser script");
const settle = () => new Promise(resolve => setImmediate(resolve));

class Element {
  constructor(tag = "div", options = {}) {
    Object.assign(this, {tagName: tag.toUpperCase(), nodeName: tag.toUpperCase(),
      dataset: {}, style: {}, value: "", disabled: false, hidden: false, checked: false,
      textContent: "", children: [], parentNode: null, selectors: new Map(),
      listeners: new Map(), _open: false}, options);
  }

  get open() { return this._open; }

  set open(open) {
    const changed = this._open !== open;
    this._open = open;
    if (changed) queueMicrotask(() => this.emit("toggle"));
  }

  querySelector(selector) {
    if (this.selectors.has(selector)) return this.selectors.get(selector);
    for (const child of this.children) {
      if (child.tagName === selector.toUpperCase()) return child;
      const found = child.querySelector(selector);
      if (found) return found;
    }
    return null;
  }

  addEventListener(name, callback) {
    if (!this.listeners.has(name)) this.listeners.set(name, []);
    this.listeners.get(name).push(callback);
  }

  removeEventListener(name, callback) {
    this.listeners.set(name, (this.listeners.get(name) ?? []).filter(listener => listener !== callback));
  }

  emit(name, fields = {}) {
    for (const callback of this.listeners.get(name) ?? []) {
      callback({type: name, target: this, currentTarget: this, preventDefault() {}, ...fields});
    }
  }

  contains(node) {
    return node === this || this.children.some(child => child.contains(node));
  }

  appendChild(child) {
    child.remove();
    child.parentNode = this;
    this.children.push(child);
    return child;
  }

  replaceChildren(...children) {
    for (const child of this.children) child.parentNode = null;
    this.children = [];
    for (const child of children) this.appendChild(child);
  }

  remove() {
    if (!this.parentNode) return;
    const siblings = this.parentNode.children;
    siblings.splice(siblings.indexOf(this), 1);
    this.parentNode = null;
  }

  focus() {}
  setAttribute() {}
}

function makeCard(name, mode = "pick") {
  const detail = new Element("details", {dataset: {hotspotPicker: `/${name}`, hotspotPickerMode: mode}});
  const card = new Element();
  const none = new Element("input");
  detail.closest = () => card;
  card.selectors.set('input[name="hotspot_none"]', none);
  const stage = new Element("div", {hidden: true});
  for (const [selector, element] of [
    [".hotspot-picker-stage", stage], [".hotspot-picker-help", new Element("p")], ["summary", new Element("summary")],
    ...["status", "summary", "list", "preview", "tools", "opt-in", "granularity-label", "radius-label", "value",
      "focus", "undo", "clear", "use", "reset", "retry"].map(key => [
      `[data-picker-${key}]`, new Element("div", {hidden: key !== "status", disabled: true}),
    ]),
    ["[data-picker-granularity]", new Element("select", {value: "atom"})],
    ["[data-picker-radius]", new Element("select", {value: "4"})],
  ]) detail.selectors.set(selector, element);
  return {detail, stage, none, control: key => detail.querySelector(`[data-picker-${key}]`)};
}

function fixture(name, overrides = {}) {
  const chain = "B";
  const atoms = [
    [0, 5, "N", "ALA", 0, 0, 0, chain],
    [2, 5, "CA", "ALA", 1.5, 0, 0, chain],
    [4, 6, "C", "GLY", 4, 0, 0, chain], // exactly at the radius boundary
    [5, 7, "O", "ALA", 4.2, 0, 0, chain],
    [6, 8, "CA", "ALA", 3.1, 3.1, 3.1, chain], // each axis is in range, Euclidean distance is not
  ];
  const data = {cif: `mock CIF for ${name}`, sha256: "d".repeat(64), view_id: name.repeat(64),
    atoms, notice: "Preview available", ...overrides};
  const rendered = [...atoms.map(([serial, , , , x, y, z, lchain]) => ({serial, x, y, z, lchain})),
    {serial: 7, x: 0.1, y: 0, z: 0, lchain: "A"}]; // near the click but not authorized on this card
  return {data, rendered};
}

function harness(...cards) {
  const models = new Map();
  const requests = [];
  const viewers = [];
  const timers = new Set();
  const view = () => [0, 0, 0, 1, 0, 0, 0, 1];
  const document = {createElement: tag => new Element(tag), createDocumentFragment: () => new Element(),
    head: new Element("head"), querySelectorAll: () => cards.map(card => card.detail)};

  const context = {
    document, AbortController, queueMicrotask, requestAnimationFrame: callback => setTimeout(callback, 0),
    setTimeout(callback, delay) { const timer = {callback, delay}; timers.add(timer); return timer; },
    clearTimeout(timer) { timers.delete(timer); },
    fetch(path, options) {
      // The test can fulfill a response after abort on purpose, exercising the
      // application's active-view check as well as its use of AbortController.
      return new Promise((resolve, reject) => requests.push({path, options, resolve, reject}));
    },
    $3Dmol: {createViewer(mount) {
      const canvas = new Element("canvas");
      mount.appendChild(canvas);
      const viewer = {
        mount, canvas, rendererCanvas: canvas, displayed: [], styles: [], camera: view(),
        addModel(cif) {
          assert.ok(models.has(cif), "vendor received a registered mock model");
          this.modelName = cif;
          this.displayed = models.get(cif);
          return {selectedAtoms: () => this.displayed};
        },
        removeAllModels() { this.modelName = null; this.displayed = []; this.clickable = this.hoverable = null; },
        removeAllShapes() {}, removeAllLabels() {}, removeAllSurfaces() {},
        getCanvas() { return this.canvas; },
        getRenderer() { return {getContext: () => ({canvas: this.rendererCanvas})}; },
        getView() { return [...this.camera]; },
        setView(camera) { this.camera = [...camera]; },
        render() {}, resize() {}, zoom() {},
        zoomTo(selection) { this.framed = this.displayed.filter(selection.predicate ?? (() => true)).map(a => a.serial); },
        setStyle(selection, style) {
          this.styles.push([style, this.displayed.filter(selection.predicate ?? (() => true)).map(a => a.serial)]);
        },
        setClickable(selection, enabled, callback) { this.clickable = enabled ? {selection, callback} : null; },
        setHoverable(selection, enabled, callback, unhover) {
          this.hoverable = enabled ? {selection, callback, unhover} : null;
        },
        setHover(atom) {
          if (atom === this.hovered) return;
          if (this.hovered) this.hoverable?.unhover(this.hovered);
          this.hovered = atom;
          if (atom && this.hoverable?.selection.predicate(atom)) this.hoverable.callback(atom);
        },
        releaseOn(serial, event) {
          const atom = this.displayed.find(a => a.serial === serial);
          if (atom && this.clickable?.selection.predicate(atom)) this.clickable.callback(atom, this, event);
        },
        pick(serial) {
          const stage = this.mount.parentNode;
          stage.emit("pointerdown", {target: canvas, pointerId: 1, isPrimary: true,
            button: 0, pointerType: "mouse", clientX: 20, clientY: 30});
          this.releaseOn(serial, {type: "mouseup", target: canvas, button: 0});
        },
      };
      viewers.push(viewer);
      return viewer;
    }},
  };
  context.window = context;
  runInNewContext(script, context, {filename: "hotspot_view.py#PICKER_SCRIPT"});
  return {
    requests, viewers,
    async open(card) { card.detail.open = true; await settle(); },
    expire() {
      const timer = timers.values().next().value;
      assert.ok(timer && timer.delay > 0, "picker has a request deadline");
      timers.delete(timer);
      timer.callback();
    },
    async answer(request, model) {
      assert.ok(request, "picker requested the CIF");
      models.set(model.data.cif, model.rendered);
      request.resolve({ok: true, json: async () => model.data});
      await settle();
    },
  };
}

test("Area hover previews the exact change without editing or opting in", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  assert.equal(mock.requests.length, 0, "closed cards do not fetch a structure");
  await mock.open(card);
  const model = fixture("a");
  await mock.answer(mock.requests.at(-1), model);
  const viewer = mock.viewers[0];
  const mode = card.control("granularity");
  mode.value = "area";
  mode.emit("change");
  card.stage.emit("pointerenter");
  viewer.setHover(viewer.displayed[0]);
  assert.match(card.control("preview").textContent, /add 3 atoms/i);
  assert.equal(card.control("value").value, "", "hover does not submit any picks");
  assert.equal(card.control("use").checked, false);

  card.stage.emit("pointerdown");
  viewer.pick(0);
  const selected = `${model.data.view_id}|0,2,4`;
  assert.equal(card.control("value").value, selected);
  assert.equal(card.control("use").checked, false, "each selection remains an unapproved draft");
  assert.match(card.control("summary").textContent, /3 atoms.*draft/i);
  viewer.setHover(viewer.displayed[0]);
  assert.match(card.control("preview").textContent, /remove 3 atoms/i);
  assert.equal(card.control("value").value, selected);
  card.stage.emit("pointerleave");
  assert.equal(card.control("preview").hidden, true);

  card.control("use").checked = true;
  card.control("use").emit("change");
  assert.match(card.control("summary").textContent, /3 atoms.*opted in/i);
  card.control("focus").emit("click");
  assert.deepEqual(viewer.framed, [0, 2, 4]);
  assert.equal(card.control("value").value, selected);
  assert.equal(card.control("use").checked, true, "framing picks does not change opt-in");
  card.control("undo").emit("click");
  assert.equal(card.control("value").value, "");
  assert.equal(card.control("use").checked, false, "undoing to no picks clears opt-in");
  assert.equal(card.control("summary").hidden, true);
});

test("camera controls and cancelled gestures cannot change an opted-in draft", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a");
  await mock.open(card);
  await mock.answer(mock.requests[0], model);
  const viewer = mock.viewers[0];
  viewer.pick(0);
  card.control("use").checked = true;
  card.control("use").emit("change");
  const base = {target: viewer.canvas, pointerType: "mouse", pointerId: 1, isPrimary: true,
    clientX: 20, clientY: 30, button: 0};
  const down = fields => card.stage.emit("pointerdown", {...base, ...fields});
  const up = fields => viewer.releaseOn(2, {type: "mouseup", ...base, ...fields});
  const unchanged = () => {
    assert.equal(card.control("value").value, `${model.data.view_id}|0`);
    assert.equal(card.control("use").checked, true);
  };
  for (const fields of [{button: 1}, {button: 2}, {ctrlKey: true}, {shiftKey: true}]) {
    down(fields);
    up(fields);
    unchanged();
  }
  down({});
  card.stage.emit("pointermove", {...base, clientX: 60});
  card.stage.emit("pointermove", base);
  up({});
  unchanged();
  for (const event of ["pointercancel", "contextmenu", "wheel"]) {
    down({});
    card.stage.emit(event, base);
    up({});
    unchanged();
  }
  down({pointerType: "touch"});
  down({pointerType: "touch", isPrimary: false, pointerId: 2});
  up({type: "touchend", touches: [], changedTouches: [{}]});
  unchanged();
  down({pointerType: "touch"});
  // Browsers dispatch pointerleave after a tap's pointerup, before touchend.
  card.stage.emit("pointerleave", {...base, pointerType: "touch", buttons: 0});
  up({type: "touchend", touches: [], changedTouches: [{}]});
  assert.equal(card.control("value").value, `${model.data.view_id}|0,2`, "a fresh single-finger tap still picks");
});

for (const [name, change] of [
  ["row serial", model => { model.rendered[0].serial = 90; }],
  ["unique row serial", model => { model.rendered[1].serial = 0; }],
  ["Cartesian coordinate", model => { model.rendered[0].x = 11; }],
  ["label chain", model => { model.rendered[0].lchain = "A"; }],
  ["reviewed view", model => { model.data.view_id = null; model.data.atoms = []; }],
]) {
  test(`missing or mismatched ${name} leaves the viewer read-only`, async () => {
    const card = makeCard("a");
    const mock = harness(card);
    const model = fixture("a");
    change(model);
    await mock.open(card);
    await mock.answer(mock.requests.at(-1), model);
    assert.equal(mock.viewers[0].modelName, model.data.cif, "the structure itself can still be viewed");
    assert.ok(!mock.viewers[0].clickable);
    assert.equal(card.control("opt-in").hidden, true);
    assert.equal(card.control("use").checked, false);
    assert.equal(card.control("value").value, "");
  });
}

test("a manual-only card cannot pick even if the response contains a matching manifest", async () => {
  const card = makeCard("a", "view");
  const mock = harness(card);
  await mock.open(card);
  await mock.answer(mock.requests.at(-1), fixture("a"));
  assert.ok(mock.viewers[0].modelName);
  assert.ok(!mock.viewers[0].clickable);
  assert.equal(card.control("opt-in").hidden, true);
  assert.equal(card.control("value").value, "");
});

test("a late response from a closed card cannot take the shared viewer", async () => {
  const a = makeCard("a");
  const b = makeCard("b");
  const mock = harness(a, b);
  await mock.open(a);
  await mock.open(b);
  assert.equal(a.detail.open, false);
  assert.equal(mock.requests[0].options.signal.aborted, true);
  await mock.answer(mock.requests[1], fixture("b"));
  await mock.answer(mock.requests[0], fixture("a"));
  assert.equal(mock.viewers.length, 1);
  assert.equal(mock.viewers[0].mount.parentNode, b.stage);
  assert.equal(mock.viewers[0].modelName, fixture("b").data.cif);
  assert.equal(a.control("value").value, "");
});

test("a failed structure request can be retried in place", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  await mock.open(card);
  mock.requests[0].reject(new Error("fixture network interruption"));
  await settle();
  assert.equal(card.detail.open, true);
  assert.equal(card.control("retry").hidden, false);
  assert.ok(card.control("status").textContent);
  assert.equal(card.control("use").checked, false);
  card.control("retry").emit("click");
  await settle();
  assert.equal(mock.requests.length, 2);
  await mock.answer(mock.requests[1], fixture("a"));
  assert.equal(card.control("retry").hidden, true);
  mock.viewers[0].pick(0);
  assert.equal(card.control("value").value, `${fixture("a").data.view_id}|0`);
});

test("a hung CIF request expires, ignores a late response, and can be retried", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  await mock.open(card);
  mock.expire();
  assert.equal(mock.requests[0].options.signal.aborted, true);
  assert.equal(card.control("retry").hidden, false);
  assert.match(card.control("status").textContent, /did not finish loading/i);
  await mock.answer(mock.requests[0], fixture("a"));
  assert.equal(mock.viewers.length, 0, "a late response is discarded even after its card remains open");
  card.control("retry").emit("click");
  await settle();
  await mock.answer(mock.requests[1], fixture("a"));
  assert.equal(mock.viewers.length, 1);
  assert.equal(card.control("retry").hidden, true);
});

test("switching cards reuses the viewer and restores the exact draft and camera", async () => {
  const a = makeCard("a");
  const b = makeCard("b");
  const mock = harness(a, b);
  const model = fixture("a");
  await mock.open(a);
  await mock.answer(mock.requests.at(-1), model);
  const viewer = mock.viewers[0];
  viewer.pick(2);
  a.control("use").checked = true;
  a.control("use").emit("change");
  const camera = [1, 2, 3, 4, 0, 0, 0, 1];
  viewer.setView(camera);
  const queuedClick = viewer.clickable.callback;
  const queuedAtom = viewer.displayed[0];
  await mock.open(b);
  await mock.answer(mock.requests.at(-1), fixture("b"));
  queuedClick(queuedAtom);
  assert.equal(a.control("value").value, `${model.data.view_id}|2`);
  assert.equal(a.control("use").checked, true);
  assert.match(a.control("summary").textContent, /1 atom.*opted in/i);
  assert.equal(b.control("value").value, "");
  const requestCount = mock.requests.length;
  await mock.open(a);
  if (mock.requests.length > requestCount) await mock.answer(mock.requests.at(-1), model);
  assert.equal(mock.viewers.length, 1);
  assert.equal(viewer.mount.parentNode, a.stage);
  assert.equal(viewer.modelName, model.data.cif);
  assert.deepEqual(viewer.getView(), camera);
  assert.equal(a.control("value").value, `${model.data.view_id}|2`);
  assert.equal(a.control("use").checked, true);
  a.none.checked = true;
  a.none.emit("change");
  assert.equal(a.control("use").checked, false);
  assert.match(a.control("summary").textContent, /1 atom.*draft/i);
});

test("reopening with a new view identity cannot restore stale serials or opt-in", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  await mock.open(card);
  await mock.answer(mock.requests.at(-1), fixture("a"));
  mock.viewers[0].pick(0);
  card.control("use").checked = true;
  card.control("use").emit("change");
  card.detail.open = false;
  await settle();
  const count = mock.requests.length;
  await mock.open(card);
  assert.equal(mock.requests.length, count + 1, "a reopened card checks the latest file, not a CIF cache");
  const next = fixture("a", {sha256: "e".repeat(64), view_id: "c".repeat(64)});
  await mock.answer(mock.requests.at(-1), next);
  assert.match(card.control("status").textContent, /selection expired/i);
  assert.equal(card.control("value").value, "");
  assert.equal(card.control("use").checked, false);
  assert.equal(card.control("summary").hidden, true);
  mock.viewers[0].pick(0);
  assert.equal(card.control("value").value, `${next.data.view_id}|0`);
  assert.equal(card.control("use").checked, false);
});

test("a server-retained draft hydrates only with its matching rendered view", async () => {
  const card = makeCard("a");
  const model = fixture("a");
  // Confirmation can be rendered again after a validation failure on another
  // card. Its retained value must still pass the viewer's binding checks.
  card.control("value").value = `${model.data.view_id}|2,4`;
  card.control("use").checked = true;
  const mock = harness(card);
  assert.equal(mock.requests.length, 0);
  await mock.open(card);
  await mock.answer(mock.requests.at(-1), model);
  assert.equal(card.control("value").value, `${model.data.view_id}|2,4`);
  assert.equal(card.control("use").checked, true);
  assert.match(card.control("summary").textContent, /2 atoms.*opted in/i);
  card.control("focus").emit("click");
  assert.deepEqual(mock.viewers[0].framed, [2, 4]);
});

test("a WebGL interruption can reuse the existing viewer without losing a valid draft", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a");
  await mock.open(card);
  await mock.answer(mock.requests.at(-1), model);
  mock.viewers[0].pick(2);
  card.control("use").checked = true;
  card.control("use").emit("change");
  mock.viewers[0].mount.emit("webglcontextlost");
  assert.equal(card.control("retry").hidden, false);
  assert.match(card.control("status").textContent, /interrupted/i);
  assert.equal(card.control("value").value, `${model.data.view_id}|2`);
  card.control("retry").emit("click");
  await settle();
  await mock.answer(mock.requests.at(-1), model);
  assert.equal(mock.viewers.length, 1);
  assert.equal(card.control("value").value, `${model.data.view_id}|2`);
  assert.equal(card.control("use").checked, true);
});

test("context-loss handling follows a detached render target across retry", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a");
  await mock.open(card);
  await mock.answer(mock.requests.at(-1), model);
  const viewer = mock.viewers[0];
  const oldCanvas = new Element("canvas");
  const replacement = new Element("canvas");
  viewer.pick(2);
  viewer.rendererCanvas = oldCanvas;
  card.control("reset").emit("click");
  // The vendored renderer can be offscreen, so the event does not reach the mount.
  oldCanvas.emit("webglcontextlost");
  assert.equal(card.control("retry").hidden, false);
  assert.equal(card.control("value").value, `${model.data.view_id}|2`);
  viewer.rendererCanvas = replacement;
  card.control("retry").emit("click");
  await settle();
  await mock.answer(mock.requests.at(-1), model);
  assert.equal(mock.viewers.length, 1);
  assert.equal(card.control("retry").hidden, true);
  oldCanvas.emit("webglcontextlost");
  assert.equal(card.control("retry").hidden, true, "released target no longer controls the picker");
  replacement.emit("webglcontextlost");
  assert.equal(card.control("retry").hidden, false);
  assert.equal(card.control("value").value, `${model.data.view_id}|2`);
});

test("a failed scene release cannot expose a new card on the old geometry", async () => {
  const a = makeCard("a");
  const b = makeCard("b");
  const mock = harness(a, b);
  const old = fixture("a");
  const next = fixture("b");
  await mock.open(a);
  await mock.answer(mock.requests.at(-1), old);
  const viewer = mock.viewers[0];
  viewer.pick(2);
  const clearModels = viewer.removeAllModels;
  const getCamera = viewer.getView;
  viewer.getView = function () { throw new Error("camera unavailable"); };
  viewer.removeAllModels = function () { throw new Error("old renderer unavailable"); };

  await mock.open(b);
  await mock.answer(mock.requests.at(-1), next);
  assert.equal(viewer.modelName, old.data.cif, "no new model is drawn until the old one can be cleared");
  assert.equal(b.stage.hidden, true, "old geometry is not exposed in the newly active card");
  assert.equal(b.control("retry").hidden, false);
  assert.equal(b.control("value").value, "");
  assert.equal(a.control("value").value, `${old.data.view_id}|2`);

  viewer.getView = getCamera;
  viewer.removeAllModels = clearModels;
  b.control("retry").emit("click");
  await settle();
  await mock.answer(mock.requests.at(-1), next);
  assert.equal(mock.viewers.length, 1);
  assert.equal(viewer.modelName, next.data.cif);
  assert.equal(b.stage.hidden, false);
  assert.equal(b.control("retry").hidden, true);
});

test("vendored 3Dmol preserves reviewed CIF atom row, label chain, and coordinates", () => {
  // Load the real bundled GLModel parser, without creating a renderer or
  // triggering the bundle's automatic document-ready viewer initialization.
  const scope = {module: {exports: {}}, exports: {}, TextEncoder, TextDecoder, navigator: {userAgent: "picker test"},
    document: {readyState: "loading", addEventListener() {}}, console: {log() {}, warn() {}, error() {}}};
  scope.window = scope;
  const vendor = readFileSync(new URL("../../website/vendor/3Dmol-min.js", import.meta.url), "utf8");
  runInNewContext(vendor, scope, {filename: "3Dmol-min.js"});

  const cif = gunzipSync(readFileSync(new URL("../fixtures/hotspot_preview/1YCR.cif.gz", import.meta.url))).toString("utf8");
  const model = new scope.module.exports.GLModel(0);
  model.addMolData(cif, "cif", {doAssembly: false, altLoc: "*"});
  const rendered = model.selectedAtoms({});
  const bySerial = new Map(rendered.map(atom => [atom.serial, atom]));

  // This archived fixture has a single flat atom-site loop with one row per
  // line. Read its own labels and coordinates instead of snapshotting 3Dmol's
  // outputs or treating its author sequence numbers as label numbers.
  const lines = cif.split(/\r?\n/).map(line => line.trim());
  const first = lines.indexOf("_atom_site.group_PDB");
  assert.ok(first >= 0, "fixture has an atom-site loop");
  const fields = [];
  for (let index = first; lines[index]?.startsWith("_atom_site."); index++) fields.push(lines[index]);
  const firstRow = first + fields.length;
  const field = name => {
    const index = fields.indexOf(`_atom_site.${name}`);
    assert.ok(index >= 0, `fixture has ${name}`);
    return index;
  };
  const [labelChain, labelSequence, x, y, z] = ["label_asym_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z"].map(field);
  const rows = lines.slice(firstRow, firstRow + rendered.length);
  assert.ok(rows.length > 0);
  assert.equal(bySerial.size, rows.length, "rendered row identifiers are unique");
  let authorAndLabelDiffer = false;
  rows.forEach((line, serial) => {
    assert.match(line, /^(?:ATOM|HETATM)\s/);
    const row = line.split(/\s+/);
    assert.equal(row.length, fields.length);
    const atom = bySerial.get(serial);
    assert.ok(atom, `atom-site row ${serial} survives model parsing`);
    assert.equal(atom.lchain, row[labelChain]);
    assert.deepEqual([atom.x, atom.y, atom.z], [x, y, z].map(column => Number(row[column])));
    authorAndLabelDiffer ||= atom.resi !== Number(row[labelSequence]);
  });
  assert.doesNotMatch(lines[firstRow + rows.length] ?? "", /^(?:ATOM|HETATM)\s/,
    "no CIF rows were silently dropped");
  assert.ok(authorAndLabelDiffer, "fixture exercises different author and label sequence numbers");
});
