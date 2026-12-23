import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import test from "node:test";
import {runInNewContext} from "node:vm";

const source = readFileSync(new URL("../../src/rfproteina/disease/structure_view.py", import.meta.url), "utf8");
const script = /^_VIEWER_SCRIPT = """\r?\n([\s\S]*?)^"""/m.exec(source)[1];
const shared = readFileSync(new URL("../../src/rfproteina/disease/secondary_structure.py", import.meta.url), "utf8");
const secondaryScript = /^SECONDARY_STRUCTURE_SCRIPT = r"""\r?\n([\s\S]*?)^"""/m.exec(shared)[1];
const settle = () => new Promise(resolve => setImmediate(resolve));
const names = ["disease", "complex", "binder", "af2", "af3", "af2c", "af3c"];
const palette = {H: 0xa23e78, E: 0x0072b2};

function element(value = "") {
  return {value, textContent: "", dataset: {}, attributes: {}, children: [],
    appendChild(child) { this.children.push(child); },
    replaceChildren(...children) { this.children = children; },
    getAttribute(key) { return this.attributes[key] ?? null; },
    setAttribute(key, val) { this.attributes[key] = String(val); },
    addEventListener(event, callback) { this[event] = callback; }};
}

function previewPanel(name) {
  const controls = new Map(["selection", "edits", "feedback", "apply", "undo", "redo", "discard", "download", "index", "count", "x", "y", "z"]
    .map(key => [".atom-" + key, element()]));
  if (name === "binder") controls.set(".atom-download-binder", element());
  for (const key of ["x", "y", "z"]) {
    const input = controls.get(".atom-" + key);
    input.focus = () => { input.focused = true; };
  }
  return {...element(), querySelector: key => controls.get(key)};
}

function viewer(atomsFor) {
  return {
    models: [], labels: [], shapes: [], fits: 0,
    clear() { this.models = []; this.shapes = []; },
    addShape(style) {
      const shape = {style, addCustom(mesh) { this.mesh = mesh; }, finalize() { this.ready = true; }};
      this.shapes.push(shape);
      return shape;
    },
    removeShape(shape) {
      assert.ok(this.shapes.includes(shape));
      this.shapes.splice(this.shapes.indexOf(shape), 1);
    },
    setViewStyle(style) { this.viewStyle = style; },
    setBackgroundColor(color, alpha) { this.background = [color, alpha]; },
    addModel(text) {
      const chains = text.endsWith("absent\n") ? ["A", "A", "L", "A"] : ["A", "B", "L", "A"];
      const model = {text, atoms: chains.map((lchain, serial) => ({
        atom: "CA", elem: "C", resn: "ALA", resi: 4, lchain, bonds: [0], serial, x: serial, y: 0, z: 0,
        altLoc: serial === 3 ? "B" : "",
      })), selectedAtoms() { return this.atoms; }};
      if (atomsFor) model.atoms = atomsFor(text);
      this.models.push(model);
      return model;
    },
    selectedAtoms(sel) {
      return (sel.model ? [sel.model] : this.models).flatMap(model => model.atoms)
        .filter(atom => (!sel.lchain || sel.lchain.includes(atom.lchain)) &&
          (!sel.altLoc || sel.altLoc.includes(atom.altLoc)) && (!sel.predicate || sel.predicate(atom)));
    },
    setStyle(sel, style) { this.selectedAtoms(sel).forEach(atom => { atom.style = style; }); },
    setHoverable(sel, enabled, enter, leave) { this.selectedAtoms(sel).forEach(atom => Object.assign(atom, {enter, leave})); },
    setClickable(sel, enabled, click) { this.selectedAtoms(sel).forEach(atom => { atom.click = click; }); },
    addLabel(text, style) { const label = {text, style}; this.labels.push(label); return label; },
    removeLabel(label) { this.labels.splice(this.labels.indexOf(label), 1); },
    getView() { return [0, 1, 2]; }, setView(value) { this.restored = value; },
    zoomTo(sel) { this.fits++; this.framed = this.selectedAtoms(sel); }, zoom() {}, render() {}, resize() {},
  };
}

function start(payloadFor = (_token, payload) => payload, atomsFor, editResponse, cellgemmaToken) {
  const stages = new Map();
  const viewers = new Map();
  const byId = new Map();
  const editRequests = [], downloads = [];
  for (const name of names) {
    const fields = new Map(["status", "hover", "detail", "reset", "models", "full"].map(key => [".atom-" + key, element()]));
    const detail = element();
    detail.setAttribute("aria-pressed", "false");
    fields.set(".atom-atomic-detail", detail);
    fields.set(".atom-atomic-legend", element());
    if (!name.startsWith("af")) fields.set(".atom-preview", previewPanel(name));
    const controls = {"[data-secondary-position]": element("0"), "[data-secondary-value]": element()};
    fields.set("[data-secondary-navigator]", {...element(), hidden: true, querySelector: selector => controls[selector]});
    const figure = {...element(), querySelector: key => fields.get(key),
      async requestFullscreen() { document.fullscreenElement = this; this.fullscreenchange(); }};
    const stage = {parentNode: figure, name, fields, style: {}};
    stages.set(name, stage);
    byId.set("atom-" + name, stage);
  }
  const picker = element("0"), colorMode = element("role");
  byId.set("atom-sample", picker);
  byId.set("atom-color-mode", colorMode);
  const cellgemmaLink = cellgemmaToken && {...element(), dataset: {structureToken: cellgemmaToken}};
  const cellgemmaReceipt = element();
  if (cellgemmaLink) byId.set("atom-cellgemma-result", cellgemmaLink);
  const representation = element("ribbons");
  byId.set("atom-representation", representation);
  const catalog = [0, 1].map(index => ({
    sample: String(index), title: "test", disease_token: "d" + index, complex_token: "c" + index,
    target_chains: ["B"], binder_chains: ["A"], disease_chains: ["B"],
    ...Object.fromEntries(names.slice(3).map(name => [name + "_token", name + index])),
    ...Object.fromEntries(names.slice(3).map(name => [name + "_detail", "Retrieved alignment"])),
  }));
  byId.set("atom-catalog", {textContent: JSON.stringify(catalog)});
  const legends = {"[data-role-colors]": [element()], "[data-secondary-colors]": [element()]};
  const document = {fullscreenEnabled: true,
    async exitFullscreen() {
      const figure = this.fullscreenElement;
      this.fullscreenElement = null;
      figure.fullscreenchange();
    },
    getElementById: id => byId.get(id),
    querySelector: selector => selector === "#screen-cellgemma-result > details" ? cellgemmaReceipt : element(),
    querySelectorAll: key => legends[key], body: element(),
    createElement(tag) {
      return tag === "a" ? {...element(), click() { downloads.push(this.download); }, remove() {}} : element();
    }};
  const requests = new Map();
  function fetch(path, options) {
    if (path.startsWith("/structure/edit/")) {
      const request = {path, options, edits: JSON.parse(options.body).edits};
      editRequests.push(request);
      return editResponse(request);
    }
    assert.ok(path.startsWith("/structure/view/"));
    const token = path.split("/").at(-1);
    assert.ok(!requests.has(token), "reuse downloads across panes");
    const code = token.startsWith("af") ? "E" : "H";
    return new Promise(resolve => requests.set(token, () => resolve({
      ok: true, json: async () => payloadFor(token, {
        cif: token, secondary_structure: [[0, 1, code, 0, 3], [3, 3, code, 0, 3]],
        secondary_residues: [[3, "1", "A", 4, [0, 0, 3, 3]], [1, "1", "B", 4, [1, 1]]],
      }),
    })));
  }
  const $3Dmol = {createViewer(stage) { const instance = viewer(atomsFor); viewers.set(stage.name, instance); return instance; },
    getColorFromStyle(atom, style) {
      assert.ok(style.colorscheme);
      return {getHex: () => style.colorscheme === "Jmol" ? 0xff0d0d : 0xa9a9a9};
    }};
  const window = {$3Dmol, addEventListener() {}};
  const URL = {createObjectURL: () => "blob:edit", revokeObjectURL() {}};
  runInNewContext(secondaryScript, {window, document});
  runInNewContext(script, {window, document, $3Dmol, fetch, URL, setTimeout: callback => callback()});
  return {stages, viewers, requests, picker, colorMode, legends, representation, editRequests, downloads,
    cellgemmaLink, cellgemmaReceipt};
}

function traceAtoms() {
  return ["A", "B"].flatMap((lchain, index) => Array.from("HHHHHHCCEEEE", (code, i) => ({
    lchain, code, serial: i + 12 * index, resi: i + 1, atom: "CA", elem: "C", altLoc: "", bonds: [],
    x: i * 3.7, y: index * 20, z: 0,
  })));
}
function tracePayload(token) {
  const atoms = traceAtoms();
  return {cif: token, secondary_structure: atoms.map(a => [a.serial, a.serial, a.code, 0, 0]),
    secondary_residues: atoms.map(a => [a.serial, "1", a.lchain, a.resi, [a.serial, a.serial]])};
}

test("the saved CellGemma link follows only its matched design and opens the existing receipt", () => {
  const {cellgemmaLink, cellgemmaReceipt, picker} = start(undefined, undefined, undefined, "c1");
  assert.equal(cellgemmaLink.hidden, true);
  picker.value = "1";
  picker.change();
  assert.equal(cellgemmaLink.hidden, false);
  cellgemmaLink.click();
  assert.equal(cellgemmaReceipt.open, true);
  picker.value = "0";
  picker.change();
  assert.equal(cellgemmaLink.hidden, true);
});

test("atom previews are reversible, local to one pane and preserve the camera and pin", async () => {
  const {stages, viewers, requests, representation, colorMode} = start(tracePayload, traceAtoms);
  const fields = stages.get("binder").fields, pane = viewers.get("binder");
  const panel = fields.get(".atom-preview");
  const control = key => panel.querySelector(".atom-" + key);
  assert.equal(panel.hidden, true);
  requests.forEach(release => release());
  await settle();
  assert.equal(panel.hidden, false);
  panel.open = true;
  panel.toggle();
  assert.equal(control("apply").disabled, true);
  assert.equal(pane.shapes.length, 0);
  assert.equal(representation.value, "ribbons");
  const [first, second] = pane.models[0].atoms;
  assert.ok(first.style.sphere);
  first.click(first);
  assert.equal(control("x").value, "0");
  control("x").value = "-1.25";
  control("z").value = "0.4";
  control("apply").click();
  assert.deepEqual([first.x, first.y, first.z], [-1.25, 0, 0.4]);
  assert.equal(pane.labels.length, 1);
  assert.equal(pane.labels[0].style.position.x, -1.25);
  assert.match(control("selection").textContent, /Original .*0, 0, 0/);
  assert.equal(viewers.get("complex").models[0].atoms[0].x, 0);
  assert.equal(viewers.get("af2").models[0].atoms[0].x, 0);
  const slider = fields.get("[data-secondary-navigator]").querySelector("[data-secondary-position]");
  slider.value = "2";
  slider.input();
  assert.equal(control("x").value, "3.7");
  control("y").value = "1";
  control("y").keydown({key: "Enter", preventDefault() {}});
  assert.equal(second.y, 1);
  assert.match(control("edits").textContent, /2 atoms moved/);
  colorMode.value = "secondary";
  colorMode.change();
  assert.ok(second.style.sphere);
  panel.open = false;
  panel.toggle();
  assert.equal(first.x, 0);
  assert.equal(second.y, 0);
  assert.equal(pane.shapes.length, 3);
  assert.equal(pane.labels[0].style.position.y, 0);
  panel.open = true;
  panel.toggle();
  assert.equal(first.x, -1.25);
  assert.equal(second.y, 1);
  fields.get(".atom-atomic-detail").click();
  assert.equal(pane.shapes.length, 0);
  control("undo").click();
  assert.equal(second.y, 0);
  assert.equal(control("y").value, "0");
  control("undo").click();
  assert.equal(first.x, 0);
  assert.equal(control("edits").textContent, "");
  assert.equal(control("undo").disabled, true);
  control("redo").click();
  assert.equal(first.x, -1.25);
  assert.equal(pane._atomPin, second);
  control("x").value = "4";
  control("apply").click();
  assert.equal(control("redo").disabled, true);
  control("discard").click();
  assert.equal(first.x, 0);
  assert.equal(second.x, 3.7);
  assert.equal(control("undo").disabled, true);
  assert.equal(control("discard").disabled, true);
  assert.equal(pane.fits, 1);
  assert.equal(requests.size, 6);
});

test("the preview slider reaches individual visible atoms and synchronizes with pins and groups", async () => {
  const {stages, viewers, requests} = start((token, payload) => ({
    ...payload, secondary_structure: [], secondary_residues: [],
    component_residues: [[0, "1", "A", "7", [0, 1], "ligand", "XYZ", "all"]],
  }), () => ["A", "A", "B", "A", "A"].map((lchain, serial) => ({
    atom: "C", elem: "C", serial, lchain, altLoc: serial === 3 ? "B" : "",
    x: serial, y: 0, z: 0, bonds: [],
  })));
  requests.forEach(release => release());
  await settle();
  const pane = viewers.get("binder"), fields = stages.get("binder").fields;
  const [first, second, , , last] = pane.models[0].atoms;
  const panel = fields.get(".atom-preview"), control = key => panel.querySelector(".atom-" + key);
  const index = control("index");
  const group = fields.get("[data-secondary-navigator]").querySelector("[data-secondary-position]");
  const select = n => { index.value = String(n); index.input(); };
  panel.open = true;
  panel.toggle();
  assert.equal(index.max, "3", "other chains and suppressed alternate locations stay excluded");
  assert.equal(index.value, "0");
  assert.equal(index.disabled, false);
  group.value = "1";
  group.input();
  assert.equal(pane._atomPin, first);
  assert.equal(index.value, "1");
  select(2);
  assert.equal(pane._atomPin, second);
  assert.equal(group.value, "1");
  assert.equal(control("count").textContent, "2 of 3");
  assert.match(index.getAttribute("aria-valuetext"), /2 of 3.*chain A.*XYZ 7/);
  control("x").value = "2.5";
  control("apply").click();
  assert.equal(second.x, 2.5);
  assert.equal(first.x, 0);
  select(3);
  assert.equal(pane._atomPin, last, "unannotated atoms remain selectable");
  assert.equal(group.value, "0");
  assert.equal(control("x").value, "4");
  first.click(first);
  assert.equal(index.value, "1");
  panel.open = false;
  panel.toggle();
  assert.equal(index.disabled, true);
  select(3);
  assert.equal(pane._atomPin, first);
  panel.open = true;
  panel.toggle();
  assert.equal(index.value, "1");
  control("discard").click();
  assert.equal(second.x, 1);
  assert.equal(index.max, "3");
  select(0);
  assert.equal(pane._atomPin, null);
  assert.equal(control("apply").disabled, true);
  assert.equal(index.getAttribute("aria-valuetext"), "No atom pinned");
  assert.equal(pane.fits, 1);
  assert.equal(requests.size, 6);
});

test("invalid and unchanged positions leave coordinates and history untouched", async () => {
  const {stages, viewers, requests} = start();
  requests.forEach(release => release());
  await settle();
  const pane = viewers.get("complex"), panel = stages.get("complex").fields.get(".atom-preview");
  const control = key => panel.querySelector(".atom-" + key);
  const atom = pane.models[0].atoms[0];
  atom.click(atom);
  panel.open = true;
  panel.toggle();
  assert.equal(control("apply").disabled, false);
  control("apply").click();
  assert.match(control("feedback").textContent, /unchanged/);
  control("x").value = "2";
  for (const value of ["", "  ", "-", "1e", "NaN", "0x10", "1e309", "1e99"]) {
    control("y").value = value;
    control("apply").click();
    assert.match(control("feedback").textContent, /finite number/);
    assert.equal(control("y").focused, true);
    assert.equal(atom.x, 0);
    assert.equal(atom.y, 0);
    assert.equal(control("undo").disabled, true);
  }
  atom.click(atom);
  assert.equal(control("apply").disabled, true);
  assert.equal(control("x").value, "");
  assert.equal(pane.labels.length, 0);
});

test("Enter validates and applies coordinates without submitting the enclosing form", async () => {
  const {stages, viewers, requests} = start();
  requests.forEach(release => release());
  await settle();
  const pane = viewers.get("complex"), panel = stages.get("complex").fields.get(".atom-preview");
  const control = key => panel.querySelector(".atom-" + key);
  const atom = pane.models[0].atoms[0];
  panel.open = true;
  panel.toggle();
  atom.click(atom);
  let prevented = 0;
  const pressEnter = () => control("x").keydown({key: "Enter", preventDefault: () => prevented++});
  control("x").value = "1e";
  pressEnter();
  assert.match(control("feedback").textContent, /finite number/);
  assert.equal(atom.x, 0);
  control("x").value = " -1.25e+2 ";
  control("y").value = "+.5";
  control("z").value = "2.";
  pressEnter();
  assert.deepEqual([atom.x, atom.y, atom.z], [-125, 0.5, 2]);
  assert.equal(prevented, 2);
});

test("switching models or designs drops preview edits and stale callbacks", async () => {
  const {stages, viewers, requests, picker} = start((token, payload) => ({
    ...payload, coordinate_models: [["4", [0, 3]], ["17", [4, 7]]],
    coordinate_model_atoms: {header: token + "\n", bodies: ["first\n", "second\n"]},
  }));
  requests.forEach(release => release());
  await settle();
  const fields = stages.get("binder").fields, pane = viewers.get("binder");
  const panel = fields.get(".atom-preview"), control = key => panel.querySelector(".atom-" + key);
  const select = fields.get(".atom-models").children[0].children[0];
  for (const change of [() => { select.value = "17"; select.change(); }, () => { picker.value = "1"; picker.change(); }]) {
    panel.open = true;
    panel.toggle();
    const old = pane.models[0].atoms[0];
    old.click(old);
    control("x").value = "8";
    control("apply").click();
    assert.equal(old.x, 8);
    change();
    old.click(old);
    assert.equal(panel.open, false);
    assert.equal(control("index").disabled, true);
    assert.equal(control("index").max, "0");
    assert.equal(control("x").value, "");
    assert.equal(control("undo").disabled, true);
    assert.equal(control("edits").textContent, "");
    assert.equal(pane._atomPin, null);
  }
  assert.equal(panel.hidden, true);
  requests.forEach(release => release());
  await settle();
  assert.equal(panel.hidden, false);
  assert.equal(pane.models[0].atoms[0].x, 0);
});

test("downloading from a filtered ensemble pane sends only applied source-row edits", async () => {
  let reply;
  const {stages, viewers, requests, editRequests, downloads} = start((token, payload) => ({
    ...payload, coordinate_models: [["4", [0, 3]], ["17", [4, 7]]],
    coordinate_model_atoms: {header: token + "\n", bodies: ["first\n", "second\n"]},
  }), undefined, () => new Promise(resolve => { reply = resolve; }));
  requests.forEach(release => release());
  await settle();
  const fields = stages.get("binder").fields, pane = viewers.get("binder");
  const panel = fields.get(".atom-preview"), control = key => panel.querySelector(".atom-" + key);
  const select = fields.get(".atom-models").children[0].children[0];
  select.value = "17";
  select.change();
  panel.open = true;
  panel.toggle();
  const download = control("download");
  assert.equal(download.disabled, true);
  const anchor = pane.models[0].atoms[0];
  anchor.click(anchor);
  control("y").value = "-3.25";
  control("apply").click();
  control("x").value = "88";
  assert.equal(download.disabled, false);
  const saving = download.click();
  assert.equal(download.disabled, true);
  assert.equal(editRequests.length, 1);
  const [request] = editRequests;
  assert.equal(request.path, "/structure/edit/c0", "a binder pane exports the source complex");
  assert.equal(request.options.method, "POST");
  assert.equal(request.options.headers["Content-Type"], "application/json");
  assert.deepEqual(request.edits, [{row: 4, original: [0, 0, 0], x: 0, y: -3.25, z: 0}]);
  reply({ok: true, headers: {get: () => "chemical/x-mmcif"}, blob: async () => "edited"});
  await saving;
  assert.deepEqual(downloads, ["edited-structure.cif"]);
  assert.equal(control("feedback").textContent, "Download started.");
  assert.equal(control("x").value, "88", "in-progress input survives a download");
  assert.equal(download.disabled, false);
  control("apply").click();
  control("undo").click();
  control("undo").click();
  assert.equal(download.disabled, true);
  control("redo").click();
  const pending = download.click();
  control("redo").click();
  assert.deepEqual([anchor.x, anchor.y, anchor.z], [88, -3.25, 0]);
  select.value = "4";
  select.change();
  const [, previousModel] = editRequests;
  assert.deepEqual(previousModel.edits, [{row: 4, original: [0, 0, 0], x: 0, y: -3.25, z: 0}]);
  reply({ok: true, headers: {get: () => "chemical/x-mmcif"}, blob: async () => "edited"});
  await pending;
  assert.deepEqual(downloads, ["edited-structure.cif", "edited-structure.cif"]);
  assert.equal(panel.open, false);
  assert.equal(control("feedback").textContent, "");
});

test("the binder pane can download the edited binder and the full complex from the same preview", async () => {
  let reply;
  const {stages, viewers, requests, editRequests, downloads} = start(
    undefined, undefined, () => new Promise(resolve => { reply = resolve; })
  );
  requests.forEach(release => release());
  await settle();
  const panel = stages.get("binder").fields.get(".atom-preview");
  const control = key => panel.querySelector(".atom-" + key);
  const binder = control("download-binder"), structure = control("download");
  panel.open = true;
  panel.toggle();
  assert.equal(binder.disabled, true);
  await binder.click();
  assert.equal(editRequests.length, 0);
  const atom = viewers.get("binder").models[0].atoms[0];
  atom.click(atom);
  control("z").value = "2.75";
  control("apply").click();
  assert.equal(binder.disabled, false);
  const saving = binder.click();
  assert.equal(binder.disabled, true);
  assert.equal(structure.disabled, true);
  await structure.click();
  assert.equal(editRequests.length, 1);
  assert.equal(editRequests[0].path, "/structure/edit/c0?scope=binder");
  assert.deepEqual(editRequests[0].edits, [{row: 0, original: [0, 0, 0], x: 0, y: 0, z: 2.75}]);
  const output = {ok: true, headers: {get: () => "chemical/x-mmcif"}, blob: async () => "edited"};
  reply(output);
  await saving;
  assert.equal(binder.disabled, false);
  assert.equal(structure.disabled, false);
  const savingStructure = structure.click();
  assert.equal(editRequests[1].path, "/structure/edit/c0");
  assert.deepEqual(editRequests[1].edits, editRequests[0].edits);
  reply(output);
  await savingStructure;
  assert.deepEqual(downloads, ["edited-binder.cif", "edited-structure.cif"]);
});

test("a refused download retains the preview and allows another attempt", async () => {
  let attempts = 0;
  const {stages, viewers, requests, downloads} = start(undefined, undefined, async () => {
    if (++attempts === 1) return {ok: false, status: 422, headers: {get: () => "text/plain; charset=utf-8"},
      text: async () => "An edit exceeds the PDB format's coordinate field width."};
    return {ok: true, headers: {get: () => "chemical/x-pdb"}, blob: async () => "edited"};
  });
  requests.forEach(release => release());
  await settle();
  const panel = stages.get("disease").fields.get(".atom-preview");
  const control = key => panel.querySelector(".atom-" + key);
  const atom = viewers.get("disease").models[0].atoms[1];
  panel.open = true;
  panel.toggle();
  atom.click(atom);
  control("x").value = "2";
  control("apply").click();
  await control("download").click();
  assert.match(control("feedback").textContent, /coordinate field width/);
  assert.equal(control("download").disabled, false);
  assert.equal(atom.x, 2);
  await control("download").click();
  assert.deepEqual(downloads, ["edited-structure.pdb"]);
});

test("standalone preview cameras preserve their margin and fit the shorter side without the shared helper", async () => {
  for (const [mode, scale] of [["atoms", 0.85], ["ribbons", 1.02]]) {
    const {viewers, stages, requests, representation} = start(tracePayload, traceAtoms);
    representation.value = mode;
    const sizes = [[600, 360], [180, 360], [0, 0]];
    const cameras = [];
    for (const [name, stage] of stages) {
      const [width, height] = sizes[cameras.length % sizes.length];
      stage.clientWidth = width;
      stage.clientHeight = height;
      const camera = {name, zoom: 1, expected: scale * (Math.min(1, width / height) || 1)};
      viewers.get(name).zoom = (value, duration) => {
        assert.equal(duration, 0);
        camera.zoom *= value;
      };
      cameras.push(camera);
    }
    requests.forEach(resolve => resolve());
    await settle();
    assert.equal(cameras.length, 7);
    for (const camera of cameras) assert.equal(camera.zoom, camera.expected, mode + " " + camera.name);
  }
});

test("all seven panes draw only their own ribbons and restore the original atoms without refetching", async () => {
  const {viewers, requests, picker, colorMode, representation} = start(tracePayload, traceAtoms);
  colorMode.value = "secondary";
  requests.forEach(resolve => resolve());
  await settle();
  for (const [name, pane] of viewers) {
    const retrieved = name.startsWith("af");
    assert.equal(pane.shapes.length, retrieved ? 6 : 3, name);
    assert.equal(pane.shapes.filter(s => s.style.opacity < 1).length, retrieved ? 3 : 0);
    for (const shape of pane.shapes) {
      assert.ok(shape.ready);
      const {vertexArr, normalArr, faceArr} = shape.mesh;
      assert.equal(vertexArr.length, normalArr.length);
      assert.ok(normalArr.every(v => Math.abs(Math.hypot(v.x, v.y, v.z) - 1) < 1e-6));
      assert.ok(faceArr.length && faceArr.every(i => i >= 0 && i < vertexArr.length));
      assert.ok(vertexArr.every(v => [v.x, v.y, v.z].every(Number.isFinite)));
      if (name === "binder") assert.ok(vertexArr.every(v => v.y < 5));
      if (name === "disease") assert.ok(vertexArr.every(v => v.y > 15));
      for (let i = 0; i < faceArr.length; i += 3) {
        const y = faceArr.slice(i, i + 3).map(j => vertexArr[j].y);
        assert.ok(Math.max(...y) - Math.min(...y) < 5, "no face crosses between chains");
      }
    }
  }
  const pane = viewers.get("binder"), atom = pane.models[0].atoms[0];
  assert.ok(atom.style.clicksphere);
  atom.click(atom);
  assert.equal(pane._atomPin, atom);
  const shapes = pane.shapes.slice();
  const width = shape => Math.max(...shape.mesh.vertexArr.map(v => Math.hypot(v.y, v.z)));
  const sheet = shapes.find(shape => shape.style.color === palette.E);
  assert.ok(width(sheet) > 1.8, "strand arrow flares before tapering");
  assert.ok(width(shapes.find(shape => shape.style.color === palette.H)) > 1.1);
  assert.ok(width(shapes.find(shape => shape.style.color === 0x687886)) < 0.9);
  representation.value = "both";
  representation.change();
  assert.ok(atom.style.stick && atom.style.sphere);
  assert.equal(pane.shapes.length, 3);
  assert.ok(pane.shapes.every(s => !shapes.includes(s)));
  colorMode.value = "role";
  colorMode.change();
  assert.deepEqual(pane.shapes.map(s => s.style.color), [0xa9a9a9]);
  representation.value = "atoms";
  representation.change();
  assert.equal(pane.shapes.length, 0);
  assert.equal(atom.style.sphere.colorscheme, "darkgreenCarbon");
  assert.equal(pane._atomPin, atom);
  assert.equal(pane.fits, 1);
  assert.equal(requests.size, 6);
  representation.value = "ribbons";
  representation.change();
  assert.equal(pane.shapes.length, 1);
  picker.value = "1";
  picker.change();
  assert.equal(pane.shapes.length, 0);
});

test("Default is local to one pane and restores the display, pin and camera", async () => {
  const {stages, viewers, requests, representation, colorMode} = start(tracePayload, traceAtoms);
  const stage = stages.get("binder"), pane = viewers.get("binder");
  const toggle = stage.fields.get(".atom-atomic-detail"), legend = stage.fields.get(".atom-atomic-legend");
  const slider = stage.fields.get("[data-secondary-navigator]").querySelector("[data-secondary-position]");
  assert.equal(toggle.hidden, true);
  colorMode.value = "secondary";
  requests.forEach(release => release());
  await settle();
  assert.equal(toggle.hidden, false);
  assert.equal(toggle.getAttribute("aria-pressed"), "false");
  assert.equal(legend.hidden, true);
  const [first, second] = pane.models[0].atoms;
  first.click(first);
  toggle.click();
  assert.equal(toggle.getAttribute("aria-pressed"), "true");
  assert.match(stage.style.background, /radial-gradient/);
  assert.deepEqual(pane.background, [0x070e1b, 0]);
  assert.equal(pane.viewStyle.style, "ambientOcclusion");
  assert.equal(legend.hidden, false);
  assert.deepEqual(pane.shapes.map(s => s.style.color), [0xff8a6c, 0x2bbabe, 0x50b9d6]);
  assert.ok(pane.shapes.every(s => s.style.opacity === 1));
  assert.equal(first.style.sphere.radius, 0.47, "the pinned residue stays full size");
  assert.equal(second.style.sphere.radius, 0.17, "slimmer atoms leave the backbone readable");
  assert.equal(second.style.clicksphere.radius, first.style.sphere.radius, "the hit target stays full size");
  assert.equal(first.style.sphere.colorfunc(first), 0xffc144);
  assert.equal(second.style.stick.colorfunc(second), 0xc6d6e3);
  assert.equal(pane.models[0].atoms[12].style.sphere, undefined, "other chains stay hidden");
  assert.equal(viewers.get("complex").background, undefined);
  assert.ok(viewers.get("complex").models[0].atoms[0].style.clicksphere);
  slider.value = "2";
  slider.input();
  assert.equal(first.style.sphere.colorfunc(first), 0xc6d6e3);
  assert.equal(second.style.sphere.colorfunc(second), 0xffc144);
  assert.equal(first.style.sphere.radius, 0.17);
  assert.equal(second.style.sphere.radius, 0.47);
  const full = stage.fields.get(".atom-full");
  full.click();
  full.click();
  assert.equal(pane.viewStyle.style, "ambientOcclusion");
  toggle.click();
  assert.equal(toggle.getAttribute("aria-pressed"), "false");
  assert.equal(legend.hidden, true);
  assert.equal(stage.style.background, "");
  assert.deepEqual(pane.background, [0xffffff, 1]);
  assert.equal(pane.viewStyle.style, undefined);
  assert.equal(pane._atomPin, second);
  assert.equal(slider.value, "2");
  assert.ok(second.style.clicksphere);
  assert.equal(pane.shapes[0].style.color, palette.H);
  assert.equal(representation.value, "ribbons");
  assert.equal(pane.fits, 1);
  assert.equal(requests.size, 6);
});

test("Default works without ribbons and keeps overlays translucent across design changes", async () => {
  const {stages, viewers, requests, picker, representation} = start();
  const pane = viewers.get("af2c"), fields = stages.get("af2c").fields;
  const toggle = fields.get(".atom-atomic-detail");
  requests.forEach(release => release());
  await settle();
  toggle.click();
  const [own, retrieved] = pane.models;
  const style = own.atoms[0].style;
  assert.ok(style.stick && style.sphere);
  for (const [elem, expected] of [["N", 0x3989ff], ["O", 0xff4b4f], ["S", 0xffbd24]]) {
    assert.equal(style.stick.colorfunc({elem}), expected);
  }
  assert.equal(retrieved.atoms[0].style.stick.opacity, 0.6);
  assert.equal(fields.get(".atom-atomic-legend").hidden, true);
  retrieved.atoms[0].click(retrieved.atoms[0]);
  assert.equal(retrieved.atoms[0].style.stick.colorfunc(retrieved.atoms[0]), 0xffc144);
  assert.equal(own.atoms[0].style.stick.colorfunc(own.atoms[0]), 0xc6d6e3);
  picker.value = "1";
  picker.change();
  assert.equal(toggle.hidden, true);
  requests.forEach((release, token) => { if (token.endsWith("1")) release(); });
  await settle();
  assert.equal(toggle.hidden, false);
  assert.equal(pane._atomPin, null);
  const next = pane.models[0].atoms[0];
  assert.equal(next.style.stick.colorfunc(next), 0xc6d6e3);
  representation.value = "atoms";
  representation.change();
  assert.equal(next.style.stick.colorfunc(next), 0xc6d6e3);
  toggle.click();
  assert.equal(next.style.stick.colorscheme, "darkgreenCarbon");
  assert.equal(pane.models[1].atoms[0].style.stick.colorscheme, "blueCarbon");
});

test("alternate ribbons enlarge all three cross sections and leave the overlay translucent", async () => {
  const {stages, viewers, requests, colorMode} = start(tracePayload, traceAtoms);
  colorMode.value = "secondary";
  requests.forEach(release => release());
  await settle();
  const pane = viewers.get("af2"), toggle = stages.get("af2").fields.get(".atom-atomic-detail");
  const widths = () => pane.shapes.filter(s => s.style.opacity === 1)
    .map(s => Math.max(...s.mesh.vertexArr.map(v => Math.hypot(v.y, v.z))));
  const initial = widths();
  assert.equal(initial.length, 3);
  toggle.click();
  assert.equal(pane.shapes.filter(s => s.style.opacity === 0.48).length, 3);
  const enlarged = widths();
  for (let i = 0; i < 3; i++) assert.ok(Math.abs(enlarged[i] / initial[i] - 1.15) < 1e-6);
  toggle.click();
  assert.deepEqual(widths(), initial);
});

test("ribbon normals follow tapered edges across mesh boundaries without shifting the trace", () => {
  const window = {}, pane = viewer();
  runInNewContext(secondaryScript, {window});
  const profile = "hhhhhhccssssssc";
  const groups = Array.from({length:151}, (_,i) => {
    const atom = {serial:i, atom:"CA", elem:"C", ss:profile[i%profile.length], x:3.6*i, y:0, z:0};
    return {atom, members:[atom], anchor:i, number:i, chain:"A", modelId:1};
  });
  const original = structuredClone(groups);
  window.rfSecondaryStructure.drawRibbons(pane, null, {}, {groups, color:()=>0x00aa88});
  assert.deepEqual(groups,original);
  const meshes = pane.shapes.map(shape=>shape.mesh);
  assert.ok(meshes.length>1, "Exercise the 16-bit index boundary");
  // The first cross-section is shared with a separate flat end cap.
  const stride = meshes[0].vertexArr.findIndex(point=>point.x>0)/2;
  assert.ok(Number.isInteger(stride) && stride>2);
  const positions=[], normals=[];
  for (const {vertexArr,normalArr} of meshes) {
    assert.ok(vertexArr.length<65536);
    if (positions.length) {
      assert.deepEqual(positions.slice(-stride),Array.from(vertexArr.slice(0,stride)));
      assert.deepEqual(normals.slice(-stride),Array.from(normalArr.slice(0,stride)));
    }
    positions.push(...vertexArr.slice(stride));
    normals.push(...normalArr.slice(stride));
  }
  for (let i=stride; i<positions.length-2*stride; i++) {
    const a=positions[i-stride], b=positions[i+stride], n=normals[i];
    assert.ok(Math.abs(Math.hypot(n.x,n.y,n.z)-1)<1e-6);
    const dot = (b.x-a.x)*n.x+(b.y-a.y)*n.y+(b.z-a.z)*n.z;
    assert.ok(Math.abs(dot)<1e-6, "Normal must be perpendicular along the strip at vertex " + i);
  }
});

test("opaque ribbons batch many colors without altering vertices, faces or normals", () => {
  const window = {}, pane = viewer();
  runInNewContext(secondaryScript, {window});
  const groups = Array.from({length:172}, (_,i) => {
    const atom = {serial:i, atom:"CA", elem:"C", ss:"h", x:3.6*i, y:Math.sin(i/3), z:0};
    return {atom, members:[atom], anchor:i, number:i, chain:"A", modelId:1};
  });
  const color = a => a.serial % 71;
  const draw = opacity => window.rfSecondaryStructure.drawRibbons(pane, null, {}, {groups,color,opacity});
  const old = draw(1), separate = pane.shapes.slice();
  assert.equal(separate.length, 71);
  old.remove();
  assert.equal(pane.shapes.length, 0);
  window.$3Dmol = {CC:{color: value => ({value})}};
  const blended = draw(0.38);
  assert.equal(pane.shapes.length, separate.length);
  assert.ok(pane.shapes.every(s => s.style.opacity === 0.38 && !s.mesh.colorArr));
  blended.remove();
  const packed = draw(1);
  assert.ok(pane.shapes.length > 1 && pane.shapes.length <= 3);
  let source = 0;
  for (const {mesh,ready} of pane.shapes) {
    const {vertexArr,normalArr,colorArr,faceArr} = mesh;
    assert.ok(ready && vertexArr.length <= 64000);
    assert.equal(vertexArr.length,normalArr.length);
    assert.equal(vertexArr.length,colorArr.length);
    let start = 0, face = 0;
    while (start < vertexArr.length) {
      const {style, mesh: original} = separate[source++];
      const end = start + original.vertexArr.length;
      assert.deepEqual(vertexArr.slice(start,end),original.vertexArr);
      assert.deepEqual(normalArr.slice(start,end),original.normalArr);
      assert.ok(colorArr.slice(start,end).every(c => c.value === style.color));
      for (const i of original.faceArr) assert.equal(faceArr[face++],start+i);
      start = end;
    }
    assert.equal(faceArr.length,face);
  }
  assert.equal(source, separate.length);
  packed.remove();
  assert.equal(pane.shapes.length, 0);
});

test("traces break at numbering gaps, missing anchors, model boundaries and coordinate jumps", () => {
  const window = {};
  runInNewContext(secondaryScript, {window});
  const secondary = window.rfSecondaryStructure;
  for (const reason of ["number", "missing", "model", "jump", "hidden", "not CA"]) {
    const pane = viewer(traceAtoms), model = pane.addModel("trace");
    const data = tracePayload("trace");
    const visibleAtoms = model.atoms.slice(0, 3);
    if (reason === "number") data.secondary_residues[1][3] = 99;
    if (reason === "missing") data.secondary_residues[1][0] = 32;
    if (reason === "model") data.secondary_residues[1][1] = "2";
    if (reason === "jump") model.atoms[1].x = 20;
    if (reason === "hidden") visibleAtoms.splice(1, 1);
    if (reason === "not CA") model.atoms[1].atom = "N";
    secondary.applyView(model, data);
    assert.equal(secondary.drawRibbons(pane, model, data, {visibleAtoms}), null, reason);
    assert.equal(pane.shapes.length, 0);
  }
});

test("full screen adds shading to just the enlarged view and preserves camera and pins", async () => {
  const {stages, viewers, requests} = start(tracePayload, traceAtoms);
  requests.forEach(resolve => resolve());
  await settle();
  const pane = viewers.get("binder"), atom = pane.models[0].atoms[0];
  const button = stages.get("binder").fields.get(".atom-full");
  atom.click(atom);
  button.click();
  assert.equal(button.textContent, "Exit full screen");
  assert.equal(pane.viewStyle.style, "ambientOcclusion");
  assert.equal(viewers.get("complex").viewStyle, undefined);
  button.click();
  assert.equal(button.textContent, "Full screen");
  assert.equal(pane.viewStyle.style, undefined);
  assert.equal(pane._atomPin, atom);
  assert.equal(pane.fits, 1);
});

test("zero-occupancy sites do not float beside ribbons, but the atomic view preserves them", async () => {
  const {viewers, representation, requests} = start(token => {
    const data = tracePayload(token);
    data.secondary_residues.splice(1, 1);
    return data;
  }, traceAtoms);
  requests.forEach(resolve => resolve());
  await settle();
  const [isolated, unobserved, observed] = viewers.get("binder").models[0].atoms;
  assert.ok(isolated.style.sphere);
  assert.equal(Object.keys(unobserved.style).length, 0);
  assert.ok(observed.style.clicksphere);
  representation.value = "atoms";
  representation.change();
  assert.ok(unobserved.style.sphere);
});

test("a large continuous trace splits into bounded meshes with a seamless join", () => {
  const window = {};
  runInNewContext(secondaryScript, {window});
  const secondary = window.rfSecondaryStructure;
  const pane = viewer(() => Array.from({length: 660}, (_, serial) => ({
    serial, x: 3.8 * serial, y: 0, z: 0, lchain: "A", atom: "CA", elem: "C",
  })));
  const model = pane.addModel("long");
  const data = {secondary_structure: [[0, 659, "C", 1, 0]],
    secondary_residues: model.atoms.map((a, i) => [i, "1", "A", i + 1, [i, i]])};
  secondary.applyView(model, data);
  const layer = secondary.drawRibbons(pane, model, data);
  assert.equal(pane.shapes.length, 2);
  const [first, last] = pane.shapes.map(s => s.mesh);
  assert.ok(first.vertexArr.length < 64000);
  assert.ok(first.faceArr.every(i => i < first.vertexArr.length));
  assert.deepEqual(first.vertexArr.slice(-12), last.vertexArr.slice(0, 12));
  layer.remove();
  assert.equal(pane.shapes.length, 0);
});

test("broad ribbon faces are subdivided and join continuously across GPU batches", () => {
  const window = {};
  runInNewContext(secondaryScript, {window});
  const secondary = window.rfSecondaryStructure;
  const pane = viewer(() => Array.from({length: 148}, (_, serial) => ({
    serial, x: 3.8 * serial, y: 0, z: 0, lchain: "A", atom: "CA", elem: "C",
  })));
  const model = pane.addModel("wide");
  const data = {secondary_structure: [[0, 147, "H", 1, 0]],
    secondary_residues: model.atoms.map((a, i) => [i, "1", "A", i + 1, [i, i]])};
  secondary.applyView(model, data);
  const layer = secondary.drawRibbons(pane, model, data);
  assert.ok(pane.shapes.length > 1);
  const [first, second] = pane.shapes.map(s => s.mesh);
  const start = second.vertexArr[0].x;
  const ring = second.vertexArr.filter(v => v.x === start);
  assert.deepEqual(first.vertexArr.slice(-ring.length), ring);
  assert.deepEqual(first.normalArr.slice(-ring.length), second.normalArr.slice(0, ring.length));
  // No long triangle spanning the entire 2.52 Å face.
  for (const [i, v] of ring.entries()) {
    const next = ring[(i + 1) % ring.length];
    assert.ok(Math.hypot(next.y-v.y, next.z-v.z) < 0.5);
  }
  for (const {mesh} of pane.shapes) {
    assert.ok(mesh.vertexArr.length < 65536);
    assert.ok(mesh.faceArr.every(i => i >= 0 && i < mesh.vertexArr.length));
  }
  layer.remove();
  assert.equal(pane.shapes.length, 0);
});

test("all result panes color their own model's residues while preserving camera and atom visibility", async () => {
  const {stages, viewers, requests, colorMode, legends} = start();
  assert.equal(requests.size, 6);
  requests.forEach(release => release());
  await settle();
  for (const [name, instance] of viewers) {
    assert.equal(instance.fits, 1, name + " was drawn");
    assert.equal(instance.models.length, name.startsWith("af") ? 2 : 1);
    assert.equal(stages.get(name).fields.get(".atom-models").hidden, true);
  }
  const overlay = viewers.get("af2c"), [own, retrieved] = overlay.models;
  assert.equal(own.atoms[0].style.stick.colorscheme, "darkgreenCarbon");
  assert.equal(retrieved.atoms[0].style.stick.colorscheme, "blueCarbon");
  assert.equal(viewers.get("binder").models[0].atoms[1].style.stick, undefined);
  colorMode.value = "secondary";
  colorMode.change();
  assert.equal(legends["[data-role-colors]"][0].hidden, true);
  assert.equal(legends["[data-secondary-colors]"][0].hidden, false);
  assert.equal(own.atoms[0].style.stick.colorfunc(own.atoms[0]), palette.H);
  assert.equal(retrieved.atoms[0].style.stick.colorfunc(retrieved.atoms[0]), palette.E);
  assert.equal(retrieved.atoms[0].style.stick.opacity, 0.6);
  assert.equal(retrieved.atoms[2].style.stick.colorfunc(retrieved.atoms[2]), 0xa9a9a9);
  const readout = stages.get("af2c").fields.get(".atom-hover");
  retrieved.atoms[0].click(retrieved.atoms[0]);
  assert.match(readout.textContent, /Retrieved model.*E · Sheet strand \(CIF annotation\)/);
  assert.equal(overlay.labels.length, 1);
  assert.equal(overlay._atomPin, retrieved.atoms[0]);
  assert.equal(overlay.labels[0].style.position.x, retrieved.atoms[0].x);
  own.atoms[0].enter(own.atoms[0]);
  assert.match(readout.textContent, /This run.*H · Helix \(CIF annotation\)/);
  own.atoms[0].leave();
  assert.match(readout.textContent, /Retrieved model.*E · Sheet strand \(CIF annotation\)/);
  colorMode.value = "role";
  colorMode.change();
  assert.equal(retrieved.atoms[0].style.stick.colorscheme, "blueCarbon");
  assert.equal(overlay.fits, 1);
  own.atoms[0].click(own.atoms[0]);
  assert.equal(overlay.labels.length, 1);
  assert.equal(overlay._atomPin, own.atoms[0]);
  assert.equal(overlay.labels[0].style.position.x, own.atoms[0].x);
  own.atoms[0].click(own.atoms[0]);
  assert.equal(overlay.labels.length, 0);
  assert.equal(readout.textContent, "");
  retrieved.atoms[2].click(retrieved.atoms[2]);
  assert.equal(overlay.labels.length, 0, "unassigned atoms keep their textual inspection only");
  assert.equal(requests.size, 6);
  stages.get("af2c").fields.get(".atom-reset").click();
  assert.deepEqual(overlay.restored, [0, 1, 2]);
});

test("late data from the previous sample cannot overwrite a newer view or its assignments", async () => {
  const {viewers, requests, picker} = start();
  picker.value = "1";
  picker.change();
  const releaseSample = index => requests.forEach((resolve, token) => { if (token.endsWith(index)) resolve(); });
  releaseSample("1");
  await settle();
  releaseSample("0");
  await settle();
  for (const instance of viewers.values()) {
    assert.equal(instance.fits, 1);
    assert.ok(instance.models.every(model => model.text.endsWith("1")));
  }
});

test("overlay model switches isolate both layers, atom callbacks, navigation and camera bounds", async () => {
  const {stages, viewers, requests, picker, colorMode} = start((token, payload) => {
    if (token.endsWith("1")) return payload;
    const ids = token.startsWith("af") ? ["3", "8"] : ["9", "27"];
    return {...payload,
      coordinate_models: [[ids[0], [0, 3]], [ids[1], [4, 7]]],
      coordinate_model_atoms: {header: token + "\n", bodies: ["first\n", "second\n"]},
      secondary_structure: [[0, 1, "H", 0, 3], [4, 5, "E", 0, 3]],
      secondary_residues: [[0, ids[0], "A", 4, [0, 0]], [1, ids[0], "B", 4, [1, 1]],
        [4, ids[1], "A", 4, [4, 4]], [5, ids[1], "B", 4, [5, 5]]],
      component_residues: [[6, ids[1], "L", "305", [6, 6], "ligand", "GOL", "all"]],
    };
  });
  requests.forEach(release => release());
  await settle();
  const name = "af2c", fields = stages.get(name).fields, pane = viewers.get(name);
  const controls = fields.get(".atom-models");
  assert.equal(controls.hidden, false);
  const [own, retrieved] = controls.children.map(label => label.children[0]);
  assert.equal(controls.children[0].textContent, "Model from this run");
  assert.match(controls.children[2].textContent, /alignment recorded at retrieval/);
  assert.deepEqual(own.children.map(option => option.textContent), ["9", "27"]);
  assert.deepEqual(retrieved.children.map(option => option.textContent), ["3", "8"]);
  assert.equal(own.attributes["aria-describedby"], "atom-af2c-caption");
  const slider = fields.get("[data-secondary-navigator]").querySelector("[data-secondary-position]");
  const stale = pane.models[1].atoms[0];
  stale.click(stale);
  assert.match(fields.get(".atom-hover").textContent, /Retrieved model · Model 3.*Helix/);
  retrieved.value = "8";
  retrieved.change();
  assert.deepEqual(pane.models.map(model => model.text), ["c0\nfirst\n", "af2c0\nsecond\n"]);
  assert.equal(own.value, "9");
  assert.equal(fields.get(".atom-hover").textContent, "");
  assert.equal(slider.value, "0");
  assert.equal(pane.labels.length, 0);
  stale.enter(stale);
  stale.click(stale);
  assert.equal(pane._atomPin, null);
  assert.equal(fields.get(".atom-hover").textContent, "");
  const ligand = pane.models[1].atoms[2];
  assert.equal(ligand.serial, 6);
  ligand.click(ligand);
  assert.match(fields.get(".atom-hover").textContent, /Retrieved model · Model 8.*GOL 305.*Ligand \(HETATM\)/);
  assert.match(slider.attributes["aria-valuetext"], /Retrieved model · Model 8.*GOL 305/);
  colorMode.value = "secondary";
  colorMode.change();
  const atom = pane.models[1].atoms[0];
  assert.equal(atom.style.stick.colorfunc(atom), palette.E);
  const reference = pane.models[0].atoms[0];
  assert.equal(reference.style.stick.colorfunc(reference), palette.H);
  const otherPane = viewers.get("binder");
  assert.equal(otherPane.models[0].text, "c0\nfirst\n");
  assert.equal(otherPane.fits, 1);
  own.value = "27";
  own.change();
  assert.deepEqual(pane.models.map(model => model.text), ["c0\nsecond\n", "af2c0\nsecond\n"]);
  assert.deepEqual(new Set(pane.framed), new Set([...pane.models[0].atoms.slice(0, 2), ...pane.models[1].atoms]));
  assert.equal(pane.fits, 3);
  assert.equal(requests.size, 6);
  picker.value = "1";
  picker.change();
  own.value = "9";
  own.change();
  assert.equal(controls.hidden, true);
  assert.equal(controls.children.length, 0);
  assert.equal(pane.models.length, 0, "a detached selector cannot reopen an earlier sample");
});

test("model selector remains operable when a selected model has no atoms in the pane's chain", async () => {
  const {stages, viewers, requests} = start((token, payload) => token === "d0" ? {
    ...payload, coordinate_models: [["4", [0, 3]], ["17", [4, 7]]],
    coordinate_model_atoms: {header: token + "\n", bodies: ["first\n", "absent\n"]},
  } : payload);
  requests.forEach(release => release());
  await settle();
  const fields = stages.get("disease").fields, pane = viewers.get("disease");
  const controls = fields.get(".atom-models"), select = controls.children[0].children[0];
  assert.equal(controls.children.length, 1);
  assert.equal(select.value, "4");
  select.value = "17";
  select.change();
  assert.equal(pane.models.length, 0);
  assert.equal(fields.get(".atom-status").textContent, "This view has no atoms to draw.");
  assert.equal(stages.get("disease").hidden, true);
  assert.equal(controls.hidden, false);
  select.value = "4";
  select.change();
  assert.equal(pane.models[0].text, "d0\nfirst\n");
  assert.equal(stages.get("disease").hidden, false);
  assert.equal(pane.fits, 2);
});

test("invalid ensemble metadata leaves the canvas empty and a valid next design still draws", async () => {
  const models = [["1", [0, 3]], ["2", [4, 7]]];
  const table = {header: "data_ensemble\n", bodies: ["first\n", "second\n"]};
  for (const invalid of [
    {coordinate_models: models},
    {coordinate_model_atoms: table},
    {coordinate_models: models, coordinate_model_atoms: {...table, bodies: ["first\n"]}},
    {coordinate_models: [["1", [0, 3]], ["2", [3, 7]]], coordinate_model_atoms: table},
    {coordinate_models: [["1", [0, 1]], ["2", [2, 5]]], coordinate_model_atoms: table},
  ]) {
    const {stages, viewers, requests, picker} = start((token, payload) =>
      token === "d0" ? {...payload, ...invalid} : payload);
    requests.forEach(release => release());
    await settle();
    const pane = viewers.get("disease"), fields = stages.get("disease").fields;
    assert.equal(pane.models.length, 0, "never falls back to the full coordinate table");
    assert.equal(pane.fits, 0);
    assert.equal(fields.get(".atom-status").textContent, "This structure could not be loaded.");
    assert.equal(fields.get("[data-secondary-navigator]").hidden, true);
    picker.value = "1";
    picker.change();
    requests.forEach((resolve, token) => { if (token.endsWith("1")) resolve(); });
    await settle();
    assert.equal(pane.models[0].text, "d1");
    assert.equal(fields.get(".atom-models").hidden, true);
    assert.equal(pane.fits, 1);
  }
});

test("a ligand is inspectable in each visible layer and retains its own author identity", async () => {
  const {stages, viewers, requests, colorMode} = start((token, payload) => ({
    ...payload, component_residues: [[2, "1", "L", token.startsWith("af") ? "20C" : "100A",
      [2, 2], "ligand", "ATP", "all"]],
  }));
  requests.forEach(release => release());
  await settle();
  colorMode.value = "secondary";
  colorMode.change();
  const complex = viewers.get("complex");
  const ownLigand = complex.models[0].atoms[2];
  assert.equal(ownLigand.style.stick.colorfunc(ownLigand), 0xff0d0d);
  ownLigand.click(ownLigand);
  assert.deepEqual(complex.labels.map(label => label.text), ["ATP · Ligand"]);
  const hover = stages.get("complex").fields.get(".atom-hover");
  assert.match(hover.textContent, /ATP 100A.*Ligand \(HETATM\)/);
  assert.doesNotMatch(hover.textContent, /helix|sheet|coil/i);
  const slider = name => stages.get(name).fields.get("[data-secondary-navigator]").querySelector("[data-secondary-position]");
  assert.equal(slider("complex").value, "3");
  assert.equal(slider("binder").max, "1", "a hidden ligand stays out of the binder pane");
  const overlay = viewers.get("af2c"), position = slider("af2c");
  position.value = position.max;
  position.input();
  assert.equal(overlay._atomPin, overlay.models[1].atoms[2]);
  assert.match(position.attributes["aria-valuetext"], /Retrieved model.*ATP 20C.*Ligand \(HETATM\)/);
  assert.equal(complex.fits, 1);
});

test("overlay camera bounds contain exactly the visible atoms from both models", async () => {
  const {viewers, requests} = start();
  requests.forEach(release => release());
  await settle();
  for (const name of ["af2", "af3", "af2c", "af3c"]) {
    const pane = viewers.get(name);
    const [own, retrieved] = pane.models;
    const visible = name.endsWith("c") ? own.atoms.slice(0, 2) : own.atoms.slice(0, 1);
    assert.deepEqual(new Set(pane.framed), new Set([...visible, ...retrieved.atoms]), name);
  }
});

test("each pane's residue control pins its visible model and follows pointer inspection", async () => {
  const {stages, viewers, requests, colorMode} = start();
  requests.forEach(resolve => resolve());
  await settle();
  const lengths = {disease: 1, complex: 2, binder: 1, af2: 3, af3: 3, af2c: 4, af3c: 4};
  for (const [name, count] of Object.entries(lengths)) {
    const root = stages.get(name).fields.get("[data-secondary-navigator]");
    const slider = root.querySelector("[data-secondary-position]");
    assert.equal(root.hidden, false, name);
    assert.equal(slider.max, String(count), "available residues in " + name);
    assert.equal(slider.attributes["aria-describedby"], "atom-" + name + "-caption");
  }
  const name = "af2";
  const overlay = viewers.get(name);
  const [own, retrieved] = overlay.models;
  const fields = stages.get(name).fields;
  const slider = fields.get("[data-secondary-navigator]").querySelector("[data-secondary-position]");
  function select(i) { slider.value = String(i); slider.input(); }
  select(1);
  assert.equal(overlay._atomPin, own.atoms[0], "fallback to a visible member when preferred alternate B is hidden");
  assert.match(slider.attributes["aria-valuetext"], /This run.*Chain A.*label 4.*H · Helix/);
  assert.match(fields.get(".atom-hover").textContent, /This run.*H · Helix/);
  assert.equal(overlay.labels.length, 1);
  select(2);
  assert.equal(overlay._atomPin, retrieved.atoms[3], "the same residue in the retrieved layer uses its visible anchor");
  assert.match(slider.attributes["aria-valuetext"], /Retrieved model.*Chain A.*E · Sheet/);
  assert.match(fields.get(".atom-hover").textContent, /Retrieved model.*E · Sheet/);
  assert.equal(overlay.labels.length, 1);
  retrieved.atoms[1].click(retrieved.atoms[1]);
  assert.equal(slider.value, "3");
  assert.match(slider.attributes["aria-valuetext"], /Retrieved model.*Chain B/);
  retrieved.atoms[0].click(retrieved.atoms[0]);
  assert.equal(slider.value, "2", "nonrepresentative members map to their residue");
  colorMode.value = "secondary";
  colorMode.change();
  assert.equal(slider.value, "2");
  assert.equal(overlay.fits, 1, "inspecting and recoloring preserve camera");
  select(0);
  assert.equal(overlay.labels.length, 0);
  assert.equal(fields.get(".atom-hover").textContent, "");
});

test("unassigned secondary colors are explained independently of the keyboard index", async () => {
  const {stages, requests, colorMode} = start((token, payload) => ({
    ...payload,
    secondary_structure: token.startsWith("c") ? [[1, 1, "H", 0, 3]] : [],
    secondary_residues: [],
  }));
  const status = name => stages.get(name).fields.get(".atom-status").textContent;
  colorMode.value = "secondary";
  colorMode.change();
  assert.equal(status("binder"), "Loading atoms…");
  requests.forEach(resolve => resolve());
  await settle();
  assert.match(status("binder"), /No protein secondary-structure assignment/);
  assert.match(status("af2"), /No protein secondary-structure assignment/);
  assert.doesNotMatch(status("complex"), /No protein/);
  assert.doesNotMatch(status("af2c"), /No protein/);
  for (const stage of stages.values()) assert.equal(stage.fields.get("[data-secondary-navigator]").hidden, true);
  colorMode.value = "role";
  colorMode.change();
  assert.doesNotMatch(status("binder"), /No protein/);
});

test("switching designs clears the visible atoms and their readout during a slow load", async () => {
  const {viewers, stages, requests, picker, colorMode} = start();
  requests.forEach(resolve => resolve());
  await settle();
  const pane = viewers.get("af2c");
  const oldAtom = pane.models[1].atoms[0];
  const hover = stages.get("af2c").fields.get(".atom-hover");
  const root = stages.get("af2c").fields.get("[data-secondary-navigator]");
  const slider = root.querySelector("[data-secondary-position]");
  oldAtom.click(oldAtom);
  assert.match(hover.textContent, /Retrieved model/);
  picker.value = "1";
  picker.change();
  colorMode.value = "secondary";
  colorMode.change();
  for (const instance of viewers.values()) assert.equal(instance.models.length, 0);
  assert.equal(pane.labels.length, 0);
  assert.equal(root.hidden, true);
  assert.equal(slider.value, "0");
  assert.equal(slider.disabled, true);
  slider.input();
  oldAtom.enter(oldAtom);
  assert.equal(hover.textContent, "");
  assert.equal(hover.dataset.pinned, "");
  requests.forEach((resolve, token) => { if (token.endsWith("1")) resolve(); });
  await settle();
  assert.equal(pane.models[1].text, "af2c1");
  assert.equal(root.hidden, false);
  assert.equal(slider.value, "0");
});
