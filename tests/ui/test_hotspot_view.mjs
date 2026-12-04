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
    ...["status", "summary", "list", "preview", "inspection", "evidence", "tools", "opt-in", "granularity-label", "radius-label", "value",
      "inspection-radius-label", "focus", "undo", "clear", "use", "reset", "retry"].map(key => [
      `[data-picker-${key}]`, new Element("div", {hidden: key !== "status", disabled: true}),
    ]),
    ["[data-picker-granularity]", new Element("select", {value: "atom"})],
    ["[data-picker-radius]", new Element("select", {value: "4"})],
    ["[data-picker-inspection-radius]", new Element("select", {value: "0"})],
  ]) detail.selectors.set(selector, element);
  return {detail, stage, none, control: key => detail.querySelector(`[data-picker-${key}]`),
    inspectSite(site) {
      const button = new Element("button", {dataset: {hotspotHighlight: JSON.stringify(site)}});
      card.appendChild(button);
      button.closest = () => button;
      card.emit("click", {target: button});
    }};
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
  const rendered = [...atoms.map(([serial, resi, atom, resn, x, y, z, lchain]) => ({
    serial, resi, atom, resn, x, y, z, lchain, chain: "Q", elem: atom.charAt(0),
  })),
    {serial: 7, x: 0.1, y: 0, z: 0, lchain: "A", chain: "A", resi: 9, resn: "SER", atom: "OG", elem: "O"}];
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
        mount, canvas, rendererCanvas: canvas, displayed: [], styles: [], shapes: new Set(), camera: view(),
        addModel(cif) {
          assert.ok(models.has(cif), "vendor received a registered mock model");
          this.modelName = cif;
          this.displayed = models.get(cif);
          return {selectedAtoms: () => this.displayed};
        },
        removeAllModels() { this.modelName = null; this.displayed = []; this.clickable = this.hoverable = null; },
        addSphere(sphere) { this.shapes.add(sphere); return sphere; },
        removeShape(sphere) { this.shapes.delete(sphere); },
        removeAllShapes() { this.shapes.clear(); }, removeAllLabels() {}, removeAllSurfaces() {},
        getCanvas() { return this.canvas; },
        getRenderer() { return {getContext: () => ({canvas: this.rendererCanvas})}; },
        getView() { return [...this.camera]; },
        setView(camera) { this.camera = [...camera]; },
        render() {}, resize() {}, zoom() {},
        zoomTo(selection) { this.framed = this.displayed.filter(selection.predicate ?? (() => true)).map(a => a.serial); },
        setStyle(selection, style) {
          const atoms = this.displayed.filter(selection.predicate ?? (() => true));
          for (const atom of atoms) atom.style = style;
          this.styles.push([style, atoms.map(a => a.serial)]);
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
          if (atom && this.clickable && (this.clickable.selection.predicate?.(atom) ?? true)) {
            this.clickable.callback(atom, this, event);
          }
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

test("reference evidence opens a read-only CIF and focuses the specified chain and atoms", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a", {view_id: null});
  const inspection = [...model.data.atoms];
  inspection.push([7, 7, "O", "ALA", 0.1, 0, 0, "A"]);
  model.data.atoms = [];
  model.data.inspection_atoms = inspection;
  const site = {sha256: model.data.sha256, chain: "B", title: "Named partner in a reference complex",
    positions: [{label_seq_id: 5, label_atom_ids: ["N"]}, {label_seq_id: 7, label_atom_ids: ["O"]}]};
  card.none.checked = true;
  card.inspectSite(site);
  assert.ok(card.detail.open);
  await mock.answer(mock.requests[0], model);
  const viewer = mock.viewers[0];
  assert.deepEqual(viewer.framed, [0, 5]);
  assert.match(card.control("evidence").textContent, /2 atoms highlighted.*chain B/);
  assert.equal(viewer.displayed[0].style.sphere.color, "#14765d");
  assert.equal(viewer.displayed.at(-1).style.sphere.color, "#97a5b4", "different label chain stays unhighlighted");
  assert.ok(card.none.checked);
  assert.equal(card.control("value").value, "");
  assert.equal(card.control("use").checked, false);
  assert.equal(card.control("use").disabled, true);

  card.inspectSite({...site, positions: [{label_seq_id: 5, label_atom_ids: ["CA"]}]});
  assert.deepEqual(viewer.framed, [2], "inspection-only residue annotations show the site's representative CA");
  assert.equal(viewer.displayed.find(a => a.serial === 5).style.sphere.color, "#97a5b4");
  card.control("reset").emit("click");
  assert.equal(card.control("evidence").hidden, true);
});

test("picking a highlighted contact shows the selected atom and keeps nearby context out of the draft", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a");
  const contacts = model.data.atoms.filter(row => row[0] === 0 || row[0] === 5);
  model.data.inspection_atoms = model.data.atoms = contacts;
  card.inspectSite({sha256: model.data.sha256, chain: "B", title: "Observed contacts",
    positions: contacts.map(row => ({label_seq_id: row[1], label_atom_ids: [row[2]]}))});
  await mock.answer(mock.requests[0], model);
  const viewer = mock.viewers[0];
  const mode = card.control("granularity");
  mode.value = "area";
  mode.emit("change");
  viewer.pick(0);
  assert.equal(card.control("value").value, model.data.view_id + "|0");
  assert.equal(viewer.displayed[0].style.sphere.color, "#ea781c");
  assert.equal(viewer.displayed.find(a => a.serial === 5).style.sphere.color, "#14765d");
  assert.equal(card.control("use").checked, false);
  card.control("undo").emit("click");
  assert.equal(viewer.displayed[0].style.sphere.color, "#14765d");
});

test("a newly arrived evidence row refreshes the view once and never shows a partial or stale match", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a");
  await mock.open(card);
  await mock.answer(mock.requests[0], model);
  const viewer = mock.viewers[0];
  viewer.pick(4);
  const draft = card.control("value").value;
  card.control("use").checked = true;
  const site = {sha256: model.data.sha256, chain: "B", title: "Reviewed pocket",
    positions: [{label_seq_id: 5, label_atom_ids: ["N", "CA"]}]};
  card.inspectSite(site);
  assert.equal(mock.requests.length, 2);
  model.data.inspection_atoms = model.data.atoms.filter(row => row[2] === "N");
  await mock.answer(mock.requests[1], model);
  assert.match(card.control("evidence").textContent, /complete site could not be matched/);
  assert.equal(card.control("value").value, draft);
  assert.ok(card.control("use").checked);

  const wrongFile = {...site, sha256: "0".repeat(64)};
  card.inspectSite(wrongFile);
  model.data.inspection_atoms = model.data.atoms;
  await mock.answer(mock.requests[2], model);
  assert.match(card.control("evidence").textContent, /complete site could not be matched/);
  assert.ok(viewer.displayed.every(a => a.style.sphere.color !== "#14765d"));
  card.inspectSite(site);
  assert.equal(mock.requests.length, 3);
  assert.deepEqual(viewer.framed, [0, 2]);
  assert.equal(card.control("value").value, draft);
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
    mock.viewers[0].pick(model.rendered[0].serial);
    assert.equal(card.control("inspection").hidden, false);
    assert.equal(card.control("opt-in").hidden, true);
    assert.equal(card.control("use").disabled, true);
    assert.equal(card.control("use").checked, false);
    assert.equal(card.control("value").value, "");
  });
}

test("a manual-only card can inspect an atom without changing the manual selection", async () => {
  const card = makeCard("a", "view");
  const mock = harness(card);
  await mock.open(card);
  await mock.answer(mock.requests.at(-1), fixture("a"));
  assert.ok(mock.viewers[0].modelName);
  mock.viewers[0].pick(0);
  assert.match(card.control("inspection").textContent, /Atom N\b/);
  assert.equal(card.control("opt-in").hidden, true);
  assert.equal(card.control("use").disabled, true);
  assert.equal(card.control("value").value, "");
});

test("an inspection is local to its rendered structure and never becomes a generation pick", async () => {
  const inspect = makeCard("unreviewed");
  const verified = makeCard("b");
  const mock = harness(inspect, verified);
  const model = fixture("x", {view_id: null, atoms: []});
  await mock.open(inspect);
  await mock.answer(mock.requests[0], model);
  const viewer = mock.viewers[0];
  const camera = [2, 4, 6, 8, 0, 0, 0, 1];
  viewer.setView(camera);
  const readout = inspect.control("inspection");
  const inspectAtom = viewer.clickable.callback;
  viewer.pick(2);
  assert.equal(readout.hidden, false);
  for (const literal of ["Atom CA", "Chain Q", "label B", "Residue ALA 5", "Element C"]) {
    assert.ok(readout.textContent.includes(literal), readout.textContent);
  }
  assert.equal(mock.requests.length, 1);
  assert.equal(inspect.control("value").value, "");
  assert.equal(inspect.control("use").checked, false);
  assert.equal(inspect.control("use").disabled, true);
  assert.equal(inspect.control("opt-in").hidden, true);
  assert.deepEqual(viewer.getView(), camera);
  viewer.pick(4);
  assert.match(readout.textContent, /Residue GLY 6/);
  assert.doesNotMatch(readout.textContent, /ALA/);
  viewer.pick(4);
  assert.equal(readout.hidden, true);
  viewer.pick(2);
  inspect.control("reset").emit("click");
  assert.equal(readout.hidden, true);
  viewer.pick(2);

  await mock.open(verified);
  await mock.answer(mock.requests.at(-1), fixture("b"));
  inspectAtom(model.rendered[2], viewer, {type: "mouseup", button: 0, target: viewer.canvas});
  assert.equal(readout.hidden, true);
  assert.equal(verified.control("value").value, "");
  viewer.pick(0);
  assert.equal(verified.control("value").value, `${"b".repeat(64)}|0`);
  assert.equal(verified.control("inspection").hidden, true);
});

test("the viewer inspection radius draws a temporary sphere independent of generation picks", async () => {
  const card = makeCard("unreviewed");
  const verified = makeCard("b");
  const mock = harness(card, verified);
  await mock.open(card);
  await mock.answer(mock.requests[0], fixture("x", {atoms: [], view_id: null}));
  const viewer = mock.viewers[0];
  const radius = card.control("inspection-radius");
  const chooseRadius = size => { radius.value = String(size); radius.emit("change"); };
  const camera = viewer.getView();

  assert.equal(card.control("inspection-radius-label").hidden, true);
  viewer.pick(2);
  assert.equal(card.control("inspection-radius-label").hidden, false);
  assert.equal(viewer.shapes.size, 0);
  for (const size of [2, 6]) {
    chooseRadius(size);
    assert.equal(viewer.shapes.size, 1);
    const [sphere] = viewer.shapes;
    assert.deepEqual([sphere.center.x, sphere.center.y, sphere.center.z], [1.5, 0, 0]);
    assert.equal(sphere.radius, size);
    assert.equal(sphere.clickable, false);
  }
  chooseRadius(0);
  assert.equal(viewer.shapes.size, 0);
  assert.equal(card.control("inspection").hidden, false);
  assert.equal(card.control("value").value, "");
  assert.equal(card.control("use").disabled, true);
  assert.deepEqual(viewer.getView(), camera);
  assert.equal(mock.requests.length, 1);
  chooseRadius(4);
  viewer.pick(2);
  assert.equal(viewer.shapes.size, 0);
  assert.equal(card.control("inspection-radius-label").hidden, true);
  viewer.pick(4);
  chooseRadius(8);
  const [replacement] = viewer.shapes;
  assert.deepEqual([replacement.center.x, replacement.center.y, replacement.center.z], [4, 0, 0]);
  card.control("reset").emit("click");
  assert.equal(viewer.shapes.size, 0);
  viewer.pick(4);
  chooseRadius(2);
  await mock.open(verified);
  await mock.answer(mock.requests.at(-1), fixture("b"));
  assert.equal(viewer.shapes.size, 0);
  viewer.pick(0);
  assert.equal(verified.control("value").value, `${"b".repeat(64)}|0`);
  assert.equal(verified.control("inspection-radius-label").hidden, true);
  assert.equal(card.control("value").value, "");
});

test("inspecting the partner in a verified structure preserves confirmed picks, styles, camera and undo", async () => {
  const card = makeCard("a");
  const mock = harness(card);
  await mock.open(card);
  const model = fixture("a");
  Object.assign(model.rendered[1], {atom: "QA", resi: 21});
  await mock.answer(mock.requests[0], model);
  const viewer = mock.viewers[0];
  viewer.pick(0);
  viewer.pick(2);
  const use = card.control("use");
  use.checked = true;
  use.emit("change");
  const camera = [1, 2, 3, 7, 0, 0, 0, 1];
  viewer.setView(camera);
  const baseline = viewer.displayed.map(atom => atom.style);
  const confirmed = `${model.data.view_id}|0,2`;
  const changeMode = mode => {
    const control = card.control("granularity");
    control.value = mode;
    control.emit("change");
  };
  const previousClick = viewer.clickable.callback;
  changeMode("inspect");
  card.stage.emit("pointerdown", {target: viewer.canvas, isPrimary: true, pointerId: 1,
    button: 0, pointerType: "mouse", clientX: 20, clientY: 30});
  previousClick(model.rendered[0], viewer, {type: "mouseup", button: 0, target: viewer.canvas});
  assert.equal(card.control("value").value, confirmed, "late pick callbacks cannot edit an inspection");
  viewer.pick(2);
  assert.match(card.control("inspection").textContent, /Atom QA \(label CA\)/);
  assert.match(card.control("inspection").textContent, /Residue ALA 21 \(label ALA 5\)/);
  viewer.pick(7);
  const info = card.control("inspection").textContent;
  assert.match(info, /Atom OG/);
  assert.match(info, /Chain A/);
  assert.match(info, /Residue SER 9/);
  assert.equal(viewer.displayed[1].style, baseline[1], "the first inspected atom regains its pick color");
  const radius = card.control("inspection-radius");
  radius.value = "4";
  radius.emit("change");
  assert.equal(viewer.shapes.size, 1);
  assert.equal(card.control("value").value, confirmed);
  assert.equal(use.checked, true);
  assert.equal(use.disabled, false);
  changeMode("atom");
  assert.equal(viewer.shapes.size, 0);
  assert.equal(card.control("inspection").hidden, true);
  assert.deepEqual(viewer.displayed.map(atom => atom.style), baseline);
  assert.deepEqual(viewer.getView(), camera);
  viewer.pick(7);
  assert.equal(card.control("value").value, confirmed, "the inspected partner cannot become a draft pick");
  assert.equal(use.checked, true);
  card.control("undo").emit("click");
  assert.equal(card.control("value").value, `${model.data.view_id}|0`, "undo targets the last actual pick");
  assert.equal(mock.requests.length, 1);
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

function parseVendoredCif(cif) {
  // Load the real bundled GLModel parser, without creating a renderer or
  // triggering the bundle's automatic document-ready viewer initialization.
  const scope = {module: {exports: {}}, exports: {}, TextEncoder, TextDecoder, navigator: {userAgent: "picker test"},
    document: {readyState: "loading", addEventListener() {}}, console: {log() {}, warn() {}, error() {}}};
  scope.window = scope;
  const vendor = readFileSync(new URL("../../website/vendor/3Dmol-min.js", import.meta.url), "utf8");
  runInNewContext(vendor, scope, {filename: "3Dmol-min.js"});

  const model = new scope.module.exports.GLModel(0);
  model.addMolData(cif, "cif", {doAssembly: false, altLoc: "*"});
  return model.selectedAtoms({});
}

for (const entry of ["1YCR", "reference_interfaces/1XQS", "reference_interfaces/4Y0Y"]) {
  test(`vendored 3Dmol preserves CIF atom rows, label chains, and coordinates for ${entry}`, () => checkArchiveRows(entry));
}

function checkArchiveRows(entry) {
  const archive = new URL(`../fixtures/hotspot_preview/${entry}.cif.gz`, import.meta.url);
  const cif = gunzipSync(readFileSync(archive)).toString("utf8");
  const rendered = parseVendoredCif(cif);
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
}

test("inspection distinguishes alternate-coordinate records by their row in the displayed CIF", async () => {
  // This input deliberately omits type_symbol. The two conformers have identical
  // displayed names and nonconsecutive deposited atom IDs, and a TER row is skipped.
  const cif = [
    "data_inspect", "loop_",
    ...["group_PDB", "id", "label_atom_id", "label_comp_id", "label_asym_id", "label_seq_id",
      "auth_atom_id", "auth_comp_id", "auth_asym_id", "auth_seq_id", "label_alt_id",
      "Cartn_x", "Cartn_y", "Cartn_z"].map(field => "_atom_site." + field),
    "ATOM 401 CA ALA P 5 QA ALA Q 21 A 1 2 3",
    "TER  707 .  .   . . .  .   . .  . 0 0 0",
    "ATOM 908 CA ALA P 5 QA ALA Q 21 B 2 2 3",
    "#", "",
  ].join("\n");
  const rendered = parseVendoredCif(cif);
  assert.deepEqual(Array.from(rendered, atom => atom.serial), [0, 2]);
  const card = makeCard("a");
  const mock = harness(card);
  const model = fixture("a", {cif, view_id: null, atoms: []});
  await mock.open(card);
  await mock.answer(mock.requests[0], {data: model.data, rendered});
  const viewer = mock.viewers[0];
  for (const [serial, expectedRow] of [[0, 1], [2, 3]]) {
    viewer.pick(serial);
    assert.equal(card.control("inspection").textContent,
      "Atom QA · Chain Q (label P) · Residue ALA 21 · Element unknown · Atom-table row " + expectedRow);
  }
  assert.equal(card.control("value").value, "");
  const site = {sha256: model.data.sha256, chain: "P", title: "Canonical conformer",
    positions: [{label_seq_id: 5, label_atom_ids: ["CA"]}]};
  const canonical = [2, 5, "CA", "ALA", 2, 2, 3, "P"];
  card.inspectSite(site);
  await mock.answer(mock.requests.at(-1), {data: {...model.data, inspection_atoms: [canonical]}, rendered});
  assert.deepEqual(Array.from(viewer.framed), [2], "highlight uses the verified conformer and label atom ID");
  assert.equal(card.control("value").value, "");
});
