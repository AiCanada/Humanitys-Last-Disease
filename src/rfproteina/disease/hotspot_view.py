"""The browser's opt-in atom picker for a registered inference input."""

from __future__ import annotations

from html import escape

from rfproteina.disease.secondary_structure import (
    ATOMIC_DETAIL_LEGEND,
    SECONDARY_STRUCTURE_LEGEND,
    SECONDARY_STRUCTURE_SCRIPT,
)

PICKER_STYLE = """
.hotspot-picker { margin: 0.7rem 0; padding: 0.6rem 0.8rem; border: 1px solid #ccd8e2;
  border-radius: 8px; background: #f7fafc; }
.hotspot-picker summary { color: #18455d; cursor: pointer; font-weight: 700; }
.hotspot-picker summary:focus-visible { outline: 2px solid #176b9a; outline-offset: 3px; }
.hotspot-picker-summary { display: inline-block; margin-left: 0.45rem; padding: 0.1rem 0.35rem; border-radius: 5px;
  background: #e7f0f7; color: #314959; font-size: 0.85rem; font-weight: 600; }
.hotspot-picker-summary[hidden] { display: none; }
.hotspot-picker-stage { position: relative; height: clamp(280px, 56vh, 620px); overflow: hidden;
  margin: 0.6rem 0; border: 1px solid #ccd8e2; border-radius: 7px; background: #fff; touch-action: none; }
.hotspot-picker-mount { position: absolute; inset: 0; }
.hotspot-picker-tooltip { position: absolute; z-index: 2; top: 0; left: 0; pointer-events: none;
  user-select: none; box-sizing: border-box; width: max-content; max-width: min(23rem, calc(100% - 16px));
  padding: 7px 10px; border-radius: 7px; border: 1px solid #7191a8; background: #10293df5;
  color: #fff; font: 500 13px/1.45 system-ui, sans-serif; overflow-wrap: anywhere; text-wrap: balance;
  box-shadow: 0 3px 10px #071a2a33; }
.hotspot-picker-snapshot { position: absolute; inset: 0; width: 100%; height: 100%; padding: 0; margin: 0;
  border: 0; background: white; color: #18455d; cursor: pointer; }
.hotspot-picker-snapshot canvas { width: 100%; height: calc(100% - 2rem); object-fit: contain; display: block; }
[data-picker-loading] { margin-left: .6rem; }
[data-picker-grid] .hotspot-downloads { display: grid; align-items: start; gap: 12px;
  grid-template-columns: repeat(auto-fit, minmax(min(100%, 380px), 1fr)); }
[data-picker-grid] .hotspot-card { min-width: 0; margin: 0; padding: 10px; overflow-wrap: anywhere; }
[data-picker-grid] .hotspot-picker { padding: .5rem; }
[data-picker-grid] .hotspot-picker-stage { height: clamp(255px, 41vh, 435px); }
.hotspot-picker-list { max-height: 12rem; overflow: auto; }
.hotspot-card:not(:has([data-edit-recommended])) [data-picker-edit-recommended] { display: none; }
.hotspot-card button[data-picker-toggle-recommended][aria-pressed="true"],
button[data-hotspot-select-recommended][aria-pressed="true"],
button[data-picker-show-all][aria-pressed="true"] { color: white; background: #155877; }
.hotspot-picker-display, .hotspot-picker-legend { display: flex; flex-wrap: wrap; gap: .35rem 1rem;
  align-items: center; color: #364857; font-size: .85rem; }
.hotspot-picker-display { margin-top: .5rem; }
.hotspot-picker-display [hidden], .hotspot-picker-legend[hidden] { display: none; }
.hotspot-picker-display label { display: inline-flex; align-items: center; gap: .4rem; margin: 0;
  font-weight: 600; color: #18455d; cursor: pointer; }
.hotspot-picker-display input { margin: 0; width: 1rem; height: 1rem; accent-color: #176b9a; }
.hotspot-picker-tools, .hotspot-picker-list { display: flex; flex-wrap: wrap; gap: 0.45rem; align-items: center; }
.hotspot-picker .hotspot-picker-tools[hidden], .hotspot-picker .hotspot-picker-list[hidden],
.hotspot-picker .hotspot-picker-use[hidden], .hotspot-picker .hotspot-picker-granularity[hidden],
.hotspot-picker .hotspot-picker-radius[hidden], .hotspot-picker button[hidden] { display: none; }
.hotspot-picker .hotspot-picker-granularity { display: inline-flex; gap: 0.35rem; align-items: center; }
.hotspot-picker .hotspot-picker-radius { display: inline-flex; gap: 0.35rem; align-items: center; }
.hotspot-picker .hotspot-picker-tools select { width: auto; margin: 0; }
.hotspot-picker .hotspot-picker-tools button, .hotspot-picker .hotspot-picker-list button,
.hotspot-picker-display button[data-picker-atomic] {
  margin: 0; padding: 3px 8px; color: #1c3c51; background: #e7f0f7; border-radius: 6px; font-size: 0.85rem; }
.hotspot-picker-display button[data-picker-atomic][aria-pressed="true"] { color: white; background: #155877; }
.hotspot-picker-display button[data-picker-atomic]:focus-visible { outline: 2px solid #176b9a; outline-offset: 2px; }
.hotspot-picker .hotspot-picker-list button { color: #703813; background: #ffeddb; }
.hotspot-picker .hotspot-picker-list { list-style: none; margin: 0.5rem 0; padding: 0; }
.hotspot-picker .hotspot-picker-use { display: block; margin-top: 0.5rem; }
.hotspot-picker-status, .hotspot-picker-help { font-size: 0.9rem; color: #364857; }
.hotspot-picker-preview { color: #235744; font-size: 0.9rem; margin: 0.45rem 0; }
"""


def render_hotspot_picker(
    selector: str, token: str, *, manual: bool, draft: str = "", use_draft: bool = False, without: bool = False,
) -> str:
    key = escape(selector, quote=True)
    endpoint = f"/structure/hotspot/{escape(token, quote=True)}/{key}"
    mode = "view" if manual else "pick"
    label = "View 3D atoms and manual hotspots" if manual else "View 3D atoms and pick hotspots"
    serials = draft.partition("|")[2]
    count = len(serials.split(",")) if serials else 0
    retained = count > 0
    opt_in_visibility = "" if retained else " hidden"
    checked = " checked" if retained and use_draft else ""
    without_checked = " checked" if without else ""
    disabled = "" if retained else " disabled"
    badge = ""
    if retained:
        atoms = "atom" if count == 1 else "atoms"
        decision = "Opted in" if use_draft else "Draft"
        badge = f"{count} {atoms} picked · {decision}"
    status = (
        "Selection retained. Open the viewer to inspect it."
        if retained else "Open to load the downloaded CIF."
    )
    return f"""
<div class="hotspot-picker-display">
  <label><input type="checkbox" name="hotspot_none" value="{key}"{without_checked}> Generate without hotspots</label>
  <label data-picker-display hidden><input type="checkbox" data-picker-ribbons autocomplete="off" checked>
    Show protein ribbons</label>
  <button type="button" data-picker-atomic aria-pressed="false" hidden>Alternate Display</button>
</div>
<details class="hotspot-picker" data-hotspot-picker="{endpoint}" data-hotspot-picker-mode="{mode}">
  <summary>{label}<span class="hotspot-picker-summary" data-picker-summary{opt_in_visibility}>{badge}</span></summary>
  <p class="hotspot-picker-help">Drag to rotate and scroll to zoom.</p>
  <div class="hotspot-picker-legend" data-picker-legend hidden>{SECONDARY_STRUCTURE_LEGEND}</div>
  <div class="hotspot-picker-legend" data-picker-atomic-legend hidden>{ATOMIC_DETAIL_LEGEND}</div>
  <div class="hotspot-picker-stage" role="img" aria-label="3D view of the downloaded CIF"
    aria-describedby="atom-tooltip-{key}" hidden>
    <span id="atom-tooltip-{key}" class="hotspot-picker-tooltip" data-picker-tooltip role="tooltip" hidden></span>
  </div>
  <p class="hotspot-picker-status" role="status" data-picker-status>{status}</p>
  <p id="hotspot-inspection-{key}" class="hotspot-picker-status" role="status" data-picker-inspection hidden></p>
  <p class="hotspot-picker-status" role="status" data-picker-evidence hidden></p>
  <button type="button" data-picker-retry hidden>Retry 3D view</button>
  <div class="hotspot-picker-tools" data-picker-tools hidden>
    <label class="hotspot-picker-granularity" data-picker-granularity-label hidden>Click action
      <select data-picker-granularity>
        <option value="atom">Atom</option><option value="residue">Residue</option><option value="area">Area</option>
        <option value="inspect">Inspect / edit hotspots</option>
      </select>
    </label>
    <label class="hotspot-picker-radius" data-picker-radius-label hidden>Area radius
      <select data-picker-radius>
        <option value="2">2 Å</option><option value="3">3 Å</option><option value="4" selected>4 Å</option>
        <option value="5">5 Å</option><option value="6">6 Å</option><option value="8">8 Å</option>
      </select>
    </label>
    <label class="hotspot-picker-radius" data-picker-inspection-radius-label hidden>Region around atom
      <select data-picker-inspection-radius>
        <option value="0">Atom only</option><option value="2">2 Å radius</option>
        <option value="4">4 Å radius</option><option value="6">6 Å radius</option><option value="8">8 Å radius</option>
      </select>
    </label>
    <button type="button" data-picker-reset>Reset view</button>
    <button type="button" data-picker-add aria-describedby="hotspot-inspection-{key}"
      hidden disabled>Add/set hotspot</button>
    <button type="button" data-picker-remove aria-describedby="hotspot-inspection-{key}"
      hidden disabled>Remove selected hotspots</button>
    <button type="button" data-picker-focus hidden disabled>Focus picks</button>
    <button type="button" data-picker-undo hidden disabled>Undo</button>
    <button type="button" data-picker-clear disabled>Clear picked atoms</button>
  </div>
  <p class="hotspot-picker-preview" data-picker-preview hidden></p>
  <ul class="hotspot-picker-list" aria-label="Picked atoms by CIF label sequence ID" data-picker-list hidden></ul>
  <label class="hotspot-picker-use" data-picker-opt-in{opt_in_visibility}><input type="checkbox"
    name="hotspot_pick_use_{key}" value="yes" data-picker-use{checked}{disabled}>
    Use picked atoms for this structure</label>
  <input type="hidden" name="hotspot_pick_{key}" value="{escape(draft, quote=True)}" data-picker-value>
</details>
"""


PICKER_SCRIPT = SECONDARY_STRUCTURE_SCRIPT + r"""
(function () {
  const libraryUrl = "/viewer/3dmol.js";
  const secondary = window.rfSecondaryStructure;
  const contextStyle = {stick: {radius: 0.10, color: "#97a5b4"}, sphere: {scale: 0.22, color: "#97a5b4"}};
  const eligibleStyle = {stick: {radius: 0.13, color: "#3381aa"}, sphere: {scale: 0.32, color: "#3381aa"}};
  const ribbonContext = {stick: {radius: 0.05, color: "#c5d0da"}, sphere: {scale: 0.10, color: "#c5d0da"}};
  const ribbonEligible = {stick: {radius: 0.09, color: "#5097bb"}, sphere: {scale: 0.23, color: "#5097bb"}};
  const pickedStyle = {stick: {radius: 0.13, color: "#ea781c"}, sphere: {scale: 0.52, color: "#ea781c"}};
  const inspectedStyle = {stick: {radius: 0.10, color: "#7b4aa8"}, sphere: {scale: 0.36, color: "#7b4aa8"}};
  const evidenceStyle = {stick: {radius: 0.16, color: "#14765d"}, sphere: {scale: 0.44, color: "#14765d"}};
  // Preview changes only color. Changing sphere sizes would change the atom
  // hit by 3Dmol's raycast between hovering and clicking.
  const addStyle = {stick: {radius: 0.13, color: "#16815e"}, sphere: {scale: 0.32, color: "#16815e"}};
  const ribbonAdd = {stick: {radius: 0.09, color: "#16815e"}, sphere: {scale: 0.23, color: "#16815e"}};
  const removeStyle = {stick: {radius: 0.13, color: "#a23b58"}, sphere: {scale: 0.52, color: "#a23b58"}};
  let loadingLibrary;
  let active, comparing = false;
  const panes = [], slots = [], pendingLoads = new Set();
  const maxViewers = 6;
  let runningLoads = 0, clock = 0;
  const compare = document.querySelector?.("[data-picker-show-all]");
  const panel = compare?.closest("[data-hotspot-preview]");
  const loadingStatus = panel?.querySelector("[data-picker-loading]");
  const hex64 = /^[0-9a-f]{64}$/;
  const serialPattern = /^(0|[1-9][0-9]*)$/;
  const draftStorageName = "rfd4.hotspot-drafts.v1";
  const maxStoredDrafts = 16;
  const maxDraftStorageLength = 256 * 1024;
  const loadTimeoutMs = 25000;

  function library() {
    if (window.$3Dmol) return Promise.resolve(window.$3Dmol);
    if (!loadingLibrary) {
      loadingLibrary = new Promise(function (resolve, reject) {
        const script = document.createElement("script");
        script.src = libraryUrl;
        function unavailable() {
          clearTimeout(timer);
          script.remove();
          reject(new Error("The local 3D viewer could not load."));
        }
        const timer = setTimeout(unavailable, loadTimeoutMs);
        script.onload = function () {
          clearTimeout(timer);
          if (window.$3Dmol) resolve(window.$3Dmol);
          else unavailable();
        };
        script.onerror = unavailable;
        document.head.appendChild(script);
      }).catch(function (error) {
        loadingLibrary = null;
        throw error;
      });
    }
    return loadingLibrary;
  }

  function acquireSlot(pane, stage) {
    // Reuse the mount as well as the renderer. The vendor installs its
    // pointer handlers and resize observers on the original mount.
    let slot = slots.find(candidate => !candidate.owner);
    if (!slot && slots.length >= maxViewers) {
      // Background downloads must not park the structure currently being edited.
      slot = slots.filter(candidate => candidate.owner !== active)
        .reduce((a, b) => a.used < b.used ? a : b);
      slot.owner.park();
    }
    if (!slot) {
      const mount = document.createElement("div");
      mount.className = "hotspot-picker-mount";
      slot = {mount, hasScene: false, offscreen: null, atomic: false};
      slot.lost = event => {
        event.preventDefault();
        slot.owner?.contextLost();
      };
      mount.addEventListener("webglcontextlost", slot.lost, true);
      slots.push(slot);
    }
    stage.appendChild(slot.mount);
    if (!slot.viewer) {
      try {
        slot.viewer = window.$3Dmol.createViewer(slot.mount, {
          backgroundColor: "white", antialias: true, hoverDuration: 24,
        });
        if (slot.viewer) pacePointerUpdates(slot);
      } finally {
        if (!slot.viewer) slot.mount.remove();
      }
    }
    if (!slot.viewer) throw new Error("3D graphics are unavailable in this browser.");
    slot.owner = pane;
    slot.used = ++clock;
    return slot;
  }

  function pacePointerUpdates(slot) {
    // 3Dmol updates the camera and calls show() for every raw drag event.
    // Keep all camera updates, but draw only the last position in each frame.
    const viewer = slot.viewer;
    if (!window.requestAnimationFrame || !viewer.show || typeof viewer.isDragging !== "boolean") return;
    const show = viewer.show.bind(viewer);
    viewer.show = function (...args) {
      if (!viewer.isDragging) {
        slot.dragFrame = null;
        return show(...args);
      }
      if (!slot.dragFrame) {
        const ticket = {};
        slot.dragFrame = ticket;
        requestAnimationFrame(() => {
          if (slot.dragFrame !== ticket) return;
          slot.dragFrame = null;
          if (slot.hasScene && slot.owner) show(...args);
        });
      }
      return viewer;
    };
    // A delayed area hover can fire while rotating. Avoid raycasting the
    // moving scene or putting a preview underneath a drag.
    if (viewer.handleHoverSelection) {
      const hover = viewer.handleHoverSelection.bind(viewer);
      viewer.handleHoverSelection = function (...args) {
        if (!viewer.isDragging && slot.hasScene && slot.owner) return hover(...args);
      };
    }
  }

  function resizeSlot(slot) {
    const viewer = slot.viewer;
    viewer.resize();
    // The vendor may draw into an OffscreenCanvas and blit to the DOM canvas.
    // Events from the offscreen render target do not reach our mounted element.
    const canvas = viewer.getRenderer?.()?.getContext?.()?.canvas;
    const offscreen = canvas && canvas !== viewer.getCanvas?.() ? canvas : null;
    if (offscreen === slot.offscreen) return;
    slot.offscreen?.removeEventListener("webglcontextlost", slot.lost);
    slot.offscreen = offscreen;
    offscreen?.addEventListener("webglcontextlost", slot.lost);
  }

  function clearScene(slot) {
    slot.dragFrame = null;
    if (!slot.hasScene) return;
    const viewer = slot.viewer;
    try {
      viewer.setHover(null);
    } finally {
      viewer.removeAllShapes();
      viewer.removeAllModels();
      slot.hasScene = false;
    }
  }

  function pumpLoads() {
    // Let interactions run between successive parses. A bad file must not
    // hold up every other download or start an unbounded burst of fetches.
    while (comparing && pendingLoads.size && runningLoads < 2) {
      const pane = pendingLoads.values().next().value;
      pendingLoads.delete(pane);
      if (!pane.details.open) continue;
      runningLoads++;
      Promise.resolve(pane.load()).finally(() => {
        runningLoads--;
        requestAnimationFrame(pumpLoads);
      });
    }
    if (loadingStatus) {
      const left = pendingLoads.size + runningLoads;
      loadingStatus.textContent = comparing && left ? "Loading " + left + " remaining…" : "";
    }
  }

  function parseSerials(value) {
    const tokens = value.split(",");
    if (!tokens.every(function (token) { return serialPattern.test(token); })) return null;
    const numbers = tokens.map(Number);
    const serials = new Set(numbers);
    if (!numbers.every(Number.isSafeInteger) || serials.size !== numbers.length) return null;
    return serials;
  }

  function parseDraft(value) {
    const parts = value.split("|");
    if (parts.length !== 2 || !hex64.test(parts[0])) return null;
    const serials = parseSerials(parts[1]);
    return serials ? {id: parts[0], serials} : null;
  }

  function encodeSerials(serials) {
    return Array.from(serials).sort((a, b) => a - b).join(",");
  }

  function localDrafts(storage) {
    try {
      const raw = storage.getItem(draftStorageName);
      if (!raw || raw.length > maxDraftStorageLength) return [];
      const entries = JSON.parse(raw);
      if (!Array.isArray(entries)) return [];
      return entries.filter(row => Array.isArray(row) && row.length === 2 &&
        typeof row[0] === "string" && typeof row[1] === "string").slice(-maxStoredDrafts);
    } catch (_) {
      return [];
    }
  }

  function readLocalDraft(key, accepts) {
    if (!key) return null;
    try {
      const entry = localDrafts(window.localStorage).find(([id]) => id === key);
      const serials = entry && parseSerials(entry[1]);
      return serials && Array.from(serials).every(accepts) ? serials : null;
    } catch (_) {
      return null;
    }
  }

  function saveLocalDraft(key, serials) {
    if (!key) return false;
    try {
      const storage = window.localStorage;
      const entries = localDrafts(storage).filter(([id]) => id !== key);
      const row = [key, serials];
      const saved = Boolean(serials) && JSON.stringify([row]).length <= maxDraftStorageLength;
      if (saved) entries.push(row);
      const recent = entries.slice(-maxStoredDrafts);
      let raw = JSON.stringify(recent);
      while (raw.length > maxDraftStorageLength) {
        recent.shift();
        raw = JSON.stringify(recent);
      }
      if (recent.length) storage.setItem(draftStorageName, raw);
      else storage.removeItem(draftStorageName);
      return saved;
    } catch (_) {
      return false;
    }
  }

  function matchAtoms(rows, atoms) {
    const rendered = new Map();
    for (const atom of atoms) {
      rendered.set(atom.serial, rendered.has(atom.serial) ? null : atom);
    }
    const matched = new Map();
    for (const row of rows) {
      if (!Array.isArray(row) || row.length !== 8) return null;
      const [serial, residue, name, component, x, y, z, chain] = row;
      const atom = rendered.get(serial);
      if (!Number.isSafeInteger(serial) || serial < 0 || matched.has(serial) || !Number.isSafeInteger(residue) ||
          residue < 1 || typeof name !== "string" || !/^[A-Z][A-Z0-9]{0,3}$/.test(name) ||
          typeof component !== "string" ||
          typeof chain !== "string" || !chain || !atom || atom.lchain !== chain) return null;
      const point = [x, y, z];
      const parsed = [atom.x, atom.y, atom.z];
      if (!point.every(Number.isFinite) || !parsed.every(Number.isFinite)) return null;
      if (point.some(function (coordinate, index) { return Math.abs(coordinate - parsed[index]) > 1e-5; })) return null;
      matched.set(serial, row);
    }
    return matched;
  }

  function displayField(value) {
    if (typeof value === "number") return Number.isFinite(value) ? String(value) : "";
    if (typeof value !== "string") return "";
    const text = value.trim();
    return text === "." || text === "?" ? "" : text;
  }

  function siteSerials(rows, site) {
    if (!Array.isArray(site.positions) || !site.positions.length) return null;
    // Index the requested labels once. A complete site should only need
    // one pass over the rendered rows, even when it spans many positions.
    const requested = new Map();
    let count = 0;
    for (const position of site.positions) {
      if (!position || !Number.isSafeInteger(position.label_seq_id) || !Array.isArray(position.label_atom_ids) ||
          !position.label_atom_ids.length) return null;
      const names = requested.get(position.label_seq_id) || new Map();
      for (const name of position.label_atom_ids) {
        if (!names.has(name)) count++;
        names.set(name, false);
      }
      requested.set(position.label_seq_id, names);
    }
    const serials = new Set();
    for (const [serial, number, name, , , , , chain] of rows.values()) {
      const names = requested.get(number);
      if (chain !== site.chain || !names?.has(name)) continue;
      if (names.get(name)) return null;
      names.set(name, true);
      serials.add(serial);
    }
    return serials.size === count ? serials : null;
  }

  function describeAtom(atom, labelRow) {
    function withLabel(display, label) {
      if (display && label && display !== label) return display + " (label " + label + ")";
      return display || label || "unknown";
    }
    const name = withLabel(displayField(atom.atom), labelRow ? labelRow[2] : "");
    const chain = withLabel(displayField(atom.chain), displayField(atom.lchain));
    const displayedResidue = [displayField(atom.resn), displayField(atom.resi)].filter(Boolean).join(" ");
    const residue = withLabel(displayedResidue, labelRow ? labelRow[3] + " " + labelRow[1] : "");
    const element = displayField(atom.elem);
    // The vendored CIF reader stores the zero-based row within the displayed atom table,
    // including its offset past skipped TER records. The deposited atom ID is a separate field.
    const row = Number.isSafeInteger(atom.serial) && atom.serial >= 0 && atom.serial < Number.MAX_SAFE_INTEGER ?
      " · Atom-table row " + (atom.serial + 1) : "";
    const assignment = secondary.describe(atom);
    return "Atom " + name + " · Chain " + chain + " · Residue " + residue +
      " · Element " + (element && element.toUpperCase() !== "X" ? element : "unknown") + row +
      (assignment ? " · " + assignment : "");
  }

  function wire(details) {
    const card = details.closest("[data-hotspot-selector]");
    if (!card) return;
    const stage = details.querySelector(".hotspot-picker-stage");
    const tooltip = details.querySelector("[data-picker-tooltip]");
    const display = card.querySelector("[data-picker-display]");
    const showRibbons = card.querySelector("[data-picker-ribbons]");
    const legend = details.querySelector("[data-picker-legend]");
    const atomicButton = card.querySelector("[data-picker-atomic]");
    const atomicLegend = details.querySelector("[data-picker-atomic-legend]");
    const help = details.querySelector(".hotspot-picker-help");
    const status = details.querySelector("[data-picker-status]");
    const inspection = details.querySelector("[data-picker-inspection]");
    const evidenceStatus = details.querySelector("[data-picker-evidence]");
    const inspectionRadius = details.querySelector("[data-picker-inspection-radius]");
    const inspectionRadiusLabel = details.querySelector("[data-picker-inspection-radius-label]");
    const addHotspots = details.querySelector("[data-picker-add]");
    const removeHotspots = details.querySelector("[data-picker-remove]");
    const summary = details.querySelector("[data-picker-summary]");
    const retry = details.querySelector("[data-picker-retry]");
    const list = details.querySelector("[data-picker-list]");
    const hoverHint = details.querySelector("[data-picker-preview]");
    const tools = details.querySelector("[data-picker-tools]");
    const optIn = details.querySelector("[data-picker-opt-in]");
    const granularity = details.querySelector("[data-picker-granularity]");
    const granularityLabel = details.querySelector("[data-picker-granularity-label]");
    const radius = details.querySelector("[data-picker-radius]");
    const radiusLabel = details.querySelector("[data-picker-radius-label]");
    const focus = details.querySelector("[data-picker-focus]");
    const undo = details.querySelector("[data-picker-undo]");
    const clear = details.querySelector("[data-picker-clear]");
    const use = details.querySelector("[data-picker-use]");
    const value = details.querySelector("[data-picker-value]");
    const none = card.querySelector('input[name="hotspot_none"]');
    const canPick = details.dataset.hotspotPickerMode === "pick";
    let eligible = new Map();
    let residueMembers = null, cells = null;
    let inspectionRows = new Map(), highlighted = new Set(), evidenceSite = null, displayedDigest = null;
    let focusEvidence = false;
    const history = [];
    let picked = new Set();
    let hoverSerial = null;
    let hovered = new Set();
    let hoverRemoves = false;
    let pointerInside = false;
    let pointer = null, tooltipFrame = null;
    let press = null;
    let inspected = null;
    let inspectionRegion = null;
    let modelAtoms = [], inspectionSerials = [];
    let ribbonModel = null, ribbonData = null, ribbons = null;
    let atomic = false;
    const viewMarks = new Set();
    let viewNotice = "";
    let storageKey = null, reviewingSaved = false;
    let editingManualList = false, clearedManualList = false;
    let interactionMode = null;
    let identity = null, viewId = null, savedView = null, savedSlab = null, request = null, rendered = false;
    let binding = 0;
    let slot, viewer, snapshot, pendingEdit, opened = false;
    const evidence = card.querySelector("[data-hotspot-evidence]");
    const evidenceToggle = card.querySelector("[data-picker-evidence-toggle]");
    const pane = {details, contextLost, park, load, open, setLayout, ensureLive};
    panes.push(pane);
    let hydrating = false, baseDirty = true, repaintTicket = null, fastPaint = false;
    const markers = [], previewMarkers = [], inspectionMarkers = [];
    let markersDirty = true;
    const atomBySerial = new Map();
    const pickButtons = new Map();

    function ownsViewer() { return rendered && slot?.owner === pane; }

    function setLayout() {
      if (evidenceToggle && evidence) {
        evidence.hidden = comparing;
        evidenceToggle.hidden = !comparing;
        evidenceToggle.setAttribute("aria-expanded", String(!evidence.hidden));
      }
      if (ownsViewer()) resizeSlot(slot);
    }

    function touchViewer() {
      if (!ownsViewer()) return;
      slot.used = ++clock;
      active = pane;
    }

    function eligibleAtom(atom) { return eligible.has(atom.serial); }
    function positionedAtom(atom) {
      return Number.isFinite(atom.x) && Number.isFinite(atom.y) && Number.isFinite(atom.z);
    }
    function pickedAtom(atom) { return (viewId ? picked : viewMarks).has(atom.serial); }
    function previewAtom(atom) { return hovered.has(atom.serial); }
    function evidenceAtom(atom) { return highlighted.has(atom.serial); }
    function atomDescription(atom) {
      return describeAtom(atom, eligible.get(atom.serial) || inspectionRows.get(atom.serial));
    }

    function clearInspection(repaint) {
      if (!inspected) return;
      if (repaint && inspectionRegion) viewer.removeShape(inspectionRegion);
      markersDirty = true;
      inspectionRegion = null;
      inspectionRadius.value = "0";
      inspectionRadiusLabel.hidden = true;
      inspected = null;
      inspectionSerials = [];
      updateHotspotButtons();
      inspection.hidden = true;
      inspection.textContent = "";
    }

    function updateHotspotButtons() {
      const selected = viewId ? picked : viewMarks;
      const show = interactionMode === "inspect";
      addHotspots.hidden = removeHotspots.hidden = !show;
      addHotspots.disabled = !inspectionSerials.some(serial => !selected.has(serial));
      removeHotspots.disabled = !inspectionSerials.some(serial => selected.has(serial));
    }

    function updateViewMarks(edited = false, restored = false) {
      markersDirty = true;
      const count = viewMarks.size;
      const saved = edited && saveLocalDraft(storageKey, encodeSerials(viewMarks));
      status.textContent = count ? count + (count === 1 ? " atom marked" : " atoms marked") +
        " in this view. " + viewNotice : viewNotice;
      if (restored) status.textContent += " Saved marks restored.";
      else if (saved) status.textContent += " Marks saved in this browser.";
      updateHotspotButtons();
      paintAtoms();
    }

    function editInspectedHotspots(button) {
      if (button.disabled || !ownsViewer() || !details.open || interactionMode !== "inspect") return;
      const selected = viewId ? picked : viewMarks;
      if (viewId) rememberPicks();
      for (const serial of inspectionSerials) {
        if (button === removeHotspots) selected.delete(serial);
        else selected.add(serial);
      }
      if (viewId) updateDraft(true);
      else updateViewMarks(true);
      if (button.disabled && document.activeElement === button) inspectionRadius.focus();
    }

    function showInspectionRegion() {
      if (!ownsViewer() || !details.open || !inspected) return;
      if (inspectionRegion) viewer.removeShape(inspectionRegion);
      inspectionRegion = null;
      const radius = Number(inspectionRadius.value);
      const hasRadius = [2, 4, 6, 8].includes(radius);
      inspectionSerials = [];
      if (!viewId || eligibleAtom(inspected)) {
        inspectionSerials = hasRadius ? nearbySerials(inspected.serial, radius) : [inspected.serial];
      }
      updateHotspotButtons();
      if (hasRadius) {
        const {x, y, z} = inspected;
        inspectionRegion = viewer.addSphere({
          center: {x, y, z}, radius, color: "#7b4aa8", opacity: 0.18, clickable: false,
        });
        if (fastPaint) inspectionRegion.globj(viewer.modelGroup);
      }
      paintAtoms();
    }

    function updateSummary(count = parseDraft(value.value)?.serials.size || 0) {
      if (!summary) return;
      summary.hidden = !count;
      const decision = use.checked && !use.disabled ? "Opted in" : "Draft";
      summary.textContent = count ? count + (count === 1 ? " atom" : " atoms") + " picked · " + decision : "";
    }

    function updateMode() {
      const mode = interactionMode;
      radiusLabel.hidden = mode !== "area";
      updateHotspotButtons();
      if (mode === "inspect") {
        help.textContent = "Drag to rotate and scroll to zoom. Hover for atom details. " +
          "Click an atom and choose a region. " +
          "Use Add/set hotspot or remove picked atoms in the selected region." +
          (viewId ? " Hotspots must be on the eligible chain." : " Marks are local to this view.") +
          (editingManualList ? " Check Use picked atoms to apply your edits to the typed list." : "");
        return;
      }
      const instruction = mode === "area" ? "Click a blue atom to select within " + radius.value +
        " angstroms on the selected chain. Hover to preview." :
        mode === "residue" ? "Click a blue atom to select its residue." :
        "Click blue atoms to select them individually.";
      help.textContent = "Drag to rotate. Scroll to zoom. Hover for atom details. " +
        instruction + " Picks turn orange.";
      if (hoverSerial !== null) {
        if (mode === "area") showAreaPreview(hoverSerial);
        else clearAreaPreview();
      }
    }

    function serialsAt(serial) {
      if (granularity.value === "residue") {
        if (!residueMembers) {
          residueMembers = new Map();
          for (const [key, row] of eligible) {
            if (!residueMembers.has(row[1])) residueMembers.set(row[1], []);
            residueMembers.get(row[1]).push(key);
          }
        }
        return residueMembers.get(eligible.get(serial)[1]);
      }
      if (granularity.value !== "area") return [serial];
      return nearbySerials(serial, Number(radius.value));
    }

    function nearbySerials(serial, distance) {
      if (!Number.isFinite(distance) || distance < 0 || distance > 8) return [];
      // Build the grid only on the first area pick. A selectable view uses
      // the verified coordinates, while a read-only view uses displayed atoms.
      const cellSize = 8;
      const cell = n => Math.floor(n / cellSize);
      const key = (x, y, z) => x + "," + y + "," + z;
      if (!cells) {
        cells = new Map();
        for (const atom of modelAtoms) {
          const row = eligible.get(atom.serial);
          if (viewId ? !row : !positionedAtom(atom)) continue;
          const point = row ? {serial: atom.serial, x: row[4], y: row[5], z: row[6]} : atom;
          const id = key(cell(point.x), cell(point.y), cell(point.z));
          if (!cells.has(id)) cells.set(id, []);
          cells.get(id).push(point);
        }
      }
      const row = eligible.get(serial);
      const center = row ? {x: row[4], y: row[5], z: row[6]} : inspected;
      const {x, y, z} = center;
      const cutoff = distance ** 2;
      const nearby = [];
      // Search just the cells intersected by the bounding box. The exact
      // distance test (including points on the boundary) still decides each pick.
      const x0 = cell(x - distance), y0 = cell(y - distance), z0 = cell(z - distance);
      const nx = cell(x + distance) - x0, ny = cell(y + distance) - y0, nz = cell(z + distance) - z0;
      for (let i = 0; i <= nx; i++) {
        for (let j = 0; j <= ny; j++) {
          for (let k = 0; k <= nz; k++) {
            const points = cells.get(key(x0 + i, y0 + j, z0 + k));
            if (!points) continue;
            for (const point of points) {
              if ((point.x - x) ** 2 + (point.y - y) ** 2 + (point.z - z) ** 2 <= cutoff) {
                nearby.push(point.serial);
              }
            }
          }
        }
      }
      return nearby;
    }

    function rememberPicks(moved = null) {
      history.push({picks: new Set(picked), moved});
      if (history.length > 32) history.shift();
    }

    function updateRibbons() {
      // The renderer moves between cards. Restore the current card's appearance on every handoff.
      if (slot.atomic !== atomic) {
        secondary.atomicBackground(viewer, slot.mount, atomic);
        slot.atomic = atomic;
      }
      atomicButton.setAttribute("aria-pressed", String(atomic));
      // Ribbons are a separate layer. Keep atom selection, inspection shapes and the camera intact.
      ribbons?.remove();
      ribbons = null;
      if (showRibbons.checked) {
        ribbons = secondary.drawRibbons(viewer, ribbonModel, ribbonData,
          atomic ? secondary.atomicRibbons : {colorMode: "secondary"});
      }
      display.hidden = showRibbons.checked && !ribbons;
      legend.hidden = !ribbons || atomic;
      atomicLegend.hidden = !ribbons || !atomic;
      baseDirty = true;
    }

    function paintContext() {
      if (atomic) {
        const detail = secondary.paintAtomicLayer(viewer, {}, ribbons);
        // Keep selectable spheres blue and their hit geometry unchanged. Color bonds by element.
        if (viewId) {
          const selectable = style => ({sphere: style.sphere, stick: {...detail.stick, radius: style.stick.radius}});
          paintSelection(eligibleAtom, selectable(eligibleStyle), selectable(ribbonEligible));
        }
        return;
      }
      viewer.setStyle({}, contextStyle);
      if (ribbons) viewer.setStyle({predicate: atom => ribbons.atoms.has(atom)}, ribbonContext);
      if (viewId) paintSelection(eligibleAtom, eligibleStyle, ribbonEligible);
    }

    function paintSelection(predicate, style, thinStyle) {
      viewer.setStyle({predicate}, style);
      if (ribbons) viewer.setStyle({predicate: atom => predicate(atom) && ribbons.atoms.has(atom)}, thinStyle);
    }

    function removeMarkers(layer) {
      for (const batch of layer) batch.shape.removegl(viewer.modelGroup);
      layer.length = 0;
    }

    function syncMarkers(layer, serials, style) {
      // Keep untouched meshes on the GPU. A small tail batch absorbs new
      // clicks without adding a draw call per atom or remeshing the whole list.
      const batchSize = 64;
      const pending = new Set(serials);
      let keep = 0;
      for (const batch of layer) {
        if (batch.style !== style || batch.highlighted !== highlighted ||
            !batch.ids.every(id => pending.has(id))) {
          batch.shape.removegl(viewer.modelGroup);
          continue;
        }
        layer[keep++] = batch;
        for (const id of batch.ids) pending.delete(id);
      }
      layer.length = keep;
      if (!pending.size) return;
      if (layer.length && layer[keep - 1].ids.length < batchSize) {
        const tail = layer.pop();
        tail.shape.removegl(viewer.modelGroup);
        for (const id of tail.ids) pending.add(id);
      }
      const color = style.sphere.color;
      const remaining = Array.from(pending);
      for (let i = 0; i < remaining.length; i += batchSize) {
        const ids = remaining.slice(i, i + batchSize);
        const shape = new window.$3Dmol.GLShape({color, clickable: false});
        for (const serial of ids) {
          const atom = atomBySerial.get(serial);
          if (!atom) continue;
          // Overlays sit above any other marks without changing the hit surface.
          let radius = ribbonModel.getRadiusFromStyle(atom, style.sphere);
          if (highlighted.has(serial)) {
            radius = Math.max(radius, ribbonModel.getRadiusFromStyle(atom, evidenceStyle.sphere));
          }
          radius += layer === previewMarkers ? 0.075 : 0.035;
          shape.addSphere({center: {x: atom.x, y: atom.y, z: atom.z}, radius, color});
        }
        shape.globj(viewer.modelGroup);
        layer.push({shape, ids, style, highlighted});
      }
    }

    function paintMarkers() {
      if (markersDirty) {
        const selected = viewId ? picked : viewMarks;
        syncMarkers(markers, inspected ? Array.from(selected).filter(id => id !== inspected.serial) : selected,
          pickedStyle);
        syncMarkers(inspectionMarkers, inspected ? [inspected.serial] : [], inspectedStyle);
        markersDirty = false;
      }
      syncMarkers(previewMarkers, hovered, hoverRemoves ? removeStyle : addStyle);
      viewer.show();
    }

    function paintAtoms(rebuild = false) {
      if (!ownsViewer() || hydrating) return;
      if (baseDirty || !fastPaint) {
        markersDirty = true;
        paintContext();
        if (highlighted.size) viewer.setStyle({predicate: evidenceAtom}, evidenceStyle);
        baseDirty = false;
        rebuild = true;
      }
      if (fastPaint) {
        if (rebuild) viewer.render();
        if (!repaintTicket) {
          const ticket = {};
          repaintTicket = ticket;
          requestAnimationFrame(() => {
            if (!ownsViewer() || ticket !== repaintTicket) return;
            repaintTicket = null;
            paintMarkers();
          });
        }
        return;
      }
      // Compatibility with renderers that only implement model styles.
      if (picked.size || viewMarks.size) viewer.setStyle({predicate: pickedAtom}, pickedStyle);
      if (hovered.size) {
        if (hoverRemoves) viewer.setStyle({predicate: previewAtom}, removeStyle);
        else paintSelection(previewAtom, addStyle, ribbonAdd);
      }
      if (inspected) viewer.setStyle({predicate: atom => atom === inspected}, inspectedStyle);
      viewer.render();
    }

    function clearAreaPreview(repaint = true) {
      if (hoverSerial === null) return;
      hoverSerial = null;
      hovered.clear();
      hoverHint.hidden = true;
      hoverHint.textContent = "";
      if (repaint) paintAtoms();
    }

    function hideTooltip() {
      tooltipFrame = null;
      tooltip.hidden = true;
      tooltip.textContent = "";
    }

    function positionTooltip() {
      // Moving within one atom only translates the note. Never redraw the scene
      // or run a second hit test just to track the pointer.
      if (!pointer || tooltip.hidden || tooltipFrame) return;
      const ticket = {};
      tooltipFrame = ticket;
      requestAnimationFrame(() => {
        if (tooltipFrame !== ticket) return;
        tooltipFrame = null;
        const rect = stage.getBoundingClientRect();
        const x = pointer.x - rect.left - stage.clientLeft;
        const y = pointer.y - rect.top - stage.clientTop;
        const width = tooltip.offsetWidth, height = tooltip.offsetHeight;
        const left = x + 14 + width <= stage.clientWidth - 8 ? x + 14 : x - width - 14;
        const top = y + 18 + height <= stage.clientHeight - 8 ? y + 18 : y - height - 14;
        tooltip.style.transform = "translate(" + Math.max(8, left) + "px," + Math.max(8, top) + "px)";
      });
    }

    function trackPointer(event) {
      if (event.pointerType === "touch" || event.buttons || !Number.isFinite(event.clientX) ||
          !Number.isFinite(event.clientY)) return;
      pointer = {x: event.clientX, y: event.clientY};
      positionTooltip();
    }

    function resetHover() {
      pointer = null;
      hideTooltip();
      clearAreaPreview();
      if (ownsViewer()) viewer.setHover(null);
    }

    function leaveStage(event) {
      pointerInside = false;
      if (event.pointerType !== "touch") cancelPress();
      resetHover();
    }

    function modified(event) {
      return event.altKey || event.ctrlKey || event.metaKey || event.shiftKey;
    }

    function cancelPress() { press = null; }

    function beginPress(event) {
      resetHover();
      press = ownsViewer() && event.isPrimary && event.button === 0 && !modified(event) ?
        {id: event.pointerId, x: event.clientX, y: event.clientY} : null;
    }

    function movePress(event) {
      if (!press || press.id !== event.pointerId) return;
      // The vendor tests only the release coordinates. A drag can travel
      // across the molecule and still end exactly where it started.
      if (Math.abs(event.clientX - press.x) > 5 || Math.abs(event.clientY - press.y) > 5 || modified(event)) {
        cancelPress();
      }
    }

    function finishPress(event) {
      const started = press;
      cancelPress();
      if (!started || !event || modified(event) || !stage.contains(event.target)) return false;
      if (event.type === "touchend") return event.touches.length === 0 && event.changedTouches.length === 1;
      return event.type === "mouseup" && event.button === 0;
    }

    function showAreaPreview(serial) {
      hoverSerial = serial;
      const nearby = serialsAt(serial);
      const additions = nearby.filter(function (key) { return !picked.has(key); });
      const next = additions.length ? additions : nearby;
      if (hoverRemoves === !additions.length && next.length === hovered.size && next.every(id => hovered.has(id))) {
        return;
      }
      hoverRemoves = additions.length === 0;
      hovered = new Set(next);
      hoverHint.hidden = !hovered.size;
      const action = hoverRemoves ? "Click to remove " : "Click to add ";
      hoverHint.textContent = action + hovered.size + (hovered.size === 1 ? " atom." : " atoms.");
      paintAtoms();
    }

    function updateDraft(edited = false, remember = edited) {
      markersDirty = true;
      clearAreaPreview(false);
      const ordered = Array.from(picked, function (serial) { return [serial, eligible.get(serial)]; });
      ordered.sort(function (a, b) { return a[1][1] - b[1][1] || a[1][2].localeCompare(b[1][2]); });
      const buttons = [];
      for (const serial of pickButtons.keys()) if (!picked.has(serial)) pickButtons.delete(serial);
      for (const [serial, row] of ordered) {
        if (pickButtons.has(serial)) {
          buttons.push(pickButtons.get(serial));
          continue;
        }
        const caption = row[3] + " " + row[1] + " · " + row[2];
        const item = document.createElement("li");
        const remove = document.createElement("button");
        remove.type = "button";
        remove.textContent = caption + " \u00d7";
        remove.setAttribute("aria-label", "Remove " + caption);
        remove.addEventListener("click", function () {
          if (!ownsViewer() || !details.open) return;
          rememberPicks();
          picked.delete(serial);
          updateDraft(true);
          const next = list.querySelector("button");
          (next || details.querySelector("summary")).focus();
        });
        item.appendChild(remove);
        pickButtons.set(serial, item);
        buttons.push(item);
      }
      // Leave unchanged controls (and keyboard focus) in the document.
      if (list.insertBefore) {
        for (const child of Array.from(list.children)) {
          if (!picked.has(child.pickSerial)) child.remove();
        }
        buttons.forEach((item, index) => {
          item.pickSerial = ordered[index][0];
          if (list.children[index] !== item) list.insertBefore(item, list.children[index] || null);
        });
      } else list.replaceChildren(...buttons);
      const count = ordered.length;
      list.hidden = !count;
      clear.disabled = use.disabled = focus.disabled = !count;
      undo.disabled = !history.length;
      if (!count) use.checked = false;
      if (edited && editingManualList && none) {
        if (!count || clearedManualList) none.checked = !count;
        clearedManualList = !count;
      }
      if (edited) reviewingSaved = false;
      const serials = encodeSerials(picked);
      value.value = count && !reviewingSaved ? viewId + "|" + serials : "";
      status.textContent = count ? count + (count === 1 ? " atom picked." : " atoms picked.") : "No atoms picked.";
      if (reviewingSaved) status.textContent += " Saved draft restored for review. Check Use picked atoms to apply it.";
      else if (remember && saveLocalDraft(storageKey, serials)) status.textContent += " Draft saved in this browser.";
      updateSummary(count);
      if (edited) notifyDraft();
      updateHotspotButtons();
      paintAtoms();
    }

    function notifyDraft() {
      details.dispatchEvent?.(new Event("hotspot-picks-changed", {bubbles: true}));
    }

    function frame(selection) {
      if (!ownsViewer()) return;
      resetHover();
      resizeSlot(slot);
      // An empty 3Dmol selection includes the loose bounds of the custom meshes.
      // Fit the observed atoms, leaving a margin for the edges of the ribbons.
      const full = !selection.predicate;
      viewer.zoomTo(full ? {predicate: positionedAtom} : selection);
      const aspect = stage.clientWidth / stage.clientHeight || 1;
      viewer.zoom((full && ribbons ? 0.92 : 0.80) * Math.min(1, aspect), 0);
      if (!fastPaint) viewer.render();
    }

    function clearHighlight() {
      if (highlighted.size) baseDirty = true;
      highlighted = new Set();
      evidenceStatus.hidden = true;
      evidenceStatus.textContent = "";
    }

    function highlightEvidence() {
      const site = evidenceSite;
      if (!site || !ownsViewer()) return;
      clearInspection(true);
      clearHighlight();
      const serials = displayedDigest === site.sha256 ? siteSerials(inspectionRows, site) : null;
      evidenceStatus.hidden = false;
      if (!serials) {
        evidenceStatus.textContent = "The complete site could not be matched to the displayed CIF.";
        paintAtoms();
        if (!savedView) frame({});
        return;
      }
      highlighted = serials;
      baseDirty = true;
      paintAtoms();
      if (focusEvidence || !savedView) frame({predicate: evidenceAtom});
      focusEvidence = false;
      const count = serials.size;
      evidenceStatus.textContent = site.title + " · " + count + (count === 1 ? " atom" : " atoms") +
        " highlighted in the downloaded chain " + site.chain + ". Reset view to clear.";
    }

    function resetView() {
      if (!ownsViewer()) return;
      clearInspection(true);
      evidenceSite = null;
      clearHighlight();
      paintAtoms();
      frame(ribbons || interactionMode === "inspect" ? {} : {predicate: eligibleAtom});
    }

    function changeMode() {
      if (!ownsViewer()) return;
      const mode = eligible.size ? granularity.value : "inspect";
      if (mode === interactionMode) return;
      cancelPress();
      resetHover();
      clearInspection(true);
      // 3Dmol records clickability on each atom. Restore the smaller hit set
      // when leaving inspection so context atoms cannot intercept a pick.
      if (interactionMode === "inspect") viewer.setClickable({}, false);
      interactionMode = mode;
      const modeBinding = ++binding;
      function current() { return ownsViewer() && details.open && binding === modeBinding; }
      // Use the existing 3Dmol hover hit for both the readout and area preview.
      // Hovering a context atom is read-only, including on a view-only card.
      viewer.setHoverable({predicate: positionedAtom}, true, function (atom) {
        if (!current() || !pointerInside || viewer.isDragging) return;
        if (pointer) {
          tooltip.textContent = atomDescription(atom);
          tooltip.hidden = false;
          positionTooltip();
        }
        if (mode === "area" && eligibleAtom(atom)) showAreaPreview(atom.serial);
      }, function (atom) {
        if (!current()) return;
        hideTooltip();
        if (hoverSerial === atom.serial) clearAreaPreview();
      });
      if (mode === "inspect") {
        viewer.setClickable({predicate: positionedAtom}, true, function (atom, _viewer, event) {
          if (!current() || !finishPress(event)) return;
          const previous = inspected;
          clearInspection(true);
          if (atom !== previous) {
            inspected = atom;
            markersDirty = true;
            inspection.textContent = atomDescription(atom);
            inspection.hidden = false;
            inspectionRadiusLabel.hidden = false;
            showInspectionRegion();
            return;
          }
          paintAtoms();
        });
      } else {
        viewer.setClickable({predicate: eligibleAtom}, true, function (atom, _viewer, event) {
          if (!current() || !eligibleAtom(atom) || !finishPress(event)) return;
          const serials = serialsAt(atom.serial);
          if (!serials.length) return;
          rememberPicks();
          const remove = serials.every(function (serial) { return picked.has(serial); });
          for (const serial of serials) {
            if (remove) picked.delete(serial);
            else picked.add(serial);
          }
          updateDraft(true);
        });
      }
      updateMode();
      paintAtoms(true);
    }

    function discardDraft() {
      reviewingSaved = false;
      picked.clear();
      pickButtons.clear();
      history.length = 0;
      list.replaceChildren();
      list.hidden = true;
      value.value = "";
      use.checked = false;
      use.disabled = true;
      updateSummary(0);
      notifyDraft();
    }

    function draw(data) {
      // A typed list becomes editable only when every original atom maps to this verified CIF.
      const seed = !canPick && Array.isArray(data.manual_serials) && data.manual_serials.length ?
        new Set(data.manual_serials) : null;
      const token = (canPick || seed) && hex64.test(data.sha256) && hex64.test(data.view_id) ? data.view_id : null;
      const nextIdentity = hex64.test(data.sha256) ? data.sha256 + "|" + (token || "") : null;
      const differentView = !nextIdentity || nextIdentity !== identity;
      const hasFormDraft = Boolean(value.value);
      const draft = parseDraft(value.value);
      const stale = Boolean(value.value && (!draft || draft.id !== token ||
        (identity !== null && nextIdentity !== identity)));
      if (differentView) {
        savedView = savedSlab = null;
        showRibbons.checked = true;
        atomic = false;
        history.length = 0;
        viewMarks.clear();
        clearedManualList = false;
      }
      if (stale) discardDraft();
      identity = nextIdentity;

      stage.hidden = false;
      stage.setAttribute("role", "img");
      slot = acquireSlot(pane, stage);
      viewer = slot.viewer;
      resizeSlot(slot);
      // If a lost context prevented the prior teardown, don't attach another
      // structure until the old scene is cleared on the usable renderer.
      clearScene(slot);
      rendered = slot.hasScene = true;
      hydrating = true;
      const model = viewer.addModel(data.cif, "cif", {doAssembly: false, altLoc: "*"});
      const atoms = model.selectedAtoms({});
      if (!atoms.length) throw new Error("No atoms could be drawn from this CIF.");
      modelAtoms = atoms;
      for (const atom of atoms) atomBySerial.set(atom.serial, atom);
      const proto = window.$3Dmol.GLShape?.prototype;
      fastPaint = Boolean(proto?.globj && proto.removegl && proto.addSphere && viewer.modelGroup &&
        model.getRadiusFromStyle && viewer.show && window.requestAnimationFrame);
      secondary.applyView(model, data);
      ribbonModel = model;
      ribbonData = {secondary_residues: data.secondary_residues};
      updateRibbons();
      displayedDigest = data.sha256;
      inspectionRows = Array.isArray(data.inspection_atoms) ? matchAtoms(data.inspection_atoms, atoms) || new Map() :
        new Map();
      const matched = token ? matchAtoms(data.atoms, atoms) : null;
      const validSeed = seed && seed.size === data.manual_serials.length && matched &&
        Array.from(seed).every(serial => matched.has(serial));
      const usable = Boolean(matched && matched.size && (canPick || validSeed));
      eligible = usable ? matched : new Map();
      viewId = usable ? token : null;
      if (validSeed && !editingManualList) granularity.value = "inspect";
      editingManualList = Boolean(validSeed);
      const selector = card.dataset.hotspotSelector;
      storageKey = null;
      if (nextIdentity && hex64.test(selector)) {
        // A fresh manifest can issue a different view ID for the same file. Local
        // marks use the file digest, card and editing context, not that form token.
        if (usable) storageKey = [selector, data.sha256, "draft", validSeed ? encodeSerials(seed) : ""].join("|");
        else if (!token) storageKey = [selector, data.sha256, "marks", details.dataset.hotspotPickerMode].join("|");
      }
      const cannotRestore = !stale && draft && !Array.from(draft.serials).every(function (serial) {
        return eligible.has(serial);
      });
      if (cannotRestore || !usable) discardDraft();
      if (usable) {
        const saved = !hasFormDraft && !none?.checked && readLocalDraft(storageKey, serial => eligible.has(serial));
        reviewingSaved = Boolean(saved);
        if (reviewingSaved) use.checked = false;
        picked = !stale && !cannotRestore && draft ? draft.serials :
          saved || new Set(editingManualList && !none?.checked ? seed : []);
      }

      optIn.hidden = focus.hidden = undo.hidden = clear.hidden = granularityLabel.hidden = !usable;
      if (!usable) radiusLabel.hidden = true;
      changeMode();
      if (eligible.size) {
        updateDraft();
        if (stale || cannotRestore) {
          status.textContent = editingManualList ? "The previous edit expired. The verified typed hotspots are shown." :
            "The previous selection expired. Pick atoms again to apply them.";
        }
      } else {
        const notice = typeof data.notice === "string" && data.notice ? data.notice :
          "This structure is available to view, but not to pick for generation.";
        viewNotice = token ? "The rendered atoms did not match the verified snapshot. This view is read-only." : notice;
        const saved = differentView && readLocalDraft(storageKey, serial => {
          const atom = atomBySerial.get(serial);
          return atom && positionedAtom(atom);
        });
        if (saved) for (const serial of saved) viewMarks.add(serial);
        updateViewMarks(false, Boolean(saved));
      }
      tools.hidden = atomicButton.hidden = false;
      hydrating = false;
      paintAtoms(true);
      if (savedView) {
        // 3Dmol's camera array omits the clipping planes. A close-up on
        // another card must not slice through the restored model.
        if (savedSlab) viewer.setSlab?.(savedSlab.near, savedSlab.far);
        viewer.setView(savedView);
      }
      if (evidenceSite) highlightEvidence();
      else if (!savedView) resetView();
    }

    function saveAndClearModel() {
      if (!ownsViewer()) return;
      rendered = false;
      hydrating = false;
      repaintTicket = null;
      markersDirty = baseDirty = true;
      removeMarkers(markers);
      removeMarkers(inspectionMarkers);
      removeMarkers(previewMarkers);
      atomBySerial.clear();
      binding++;
      interactionMode = null;
      clearInspection(false);
      modelAtoms = [];
      eligible = new Map();
      residueMembers = cells = null;
      // clearScene releases all shapes at once, including the ribbon meshes.
      ribbons = ribbonModel = ribbonData = null;
      clearHighlight();
      inspectionRows = new Map();
      displayedDigest = null;
      clearAreaPreview(false);
      try {
        const camera = viewer.getView();
        const slab = viewer.getSlab?.();
        if (Array.isArray(camera) && camera.length === 8 && camera.every(Number.isFinite)) {
          savedView = camera.slice();
          savedSlab = Number.isFinite(slab?.near) && Number.isFinite(slab?.far) ?
            {near: slab.near, far: slab.far} : null;
        }
      } catch (_) {
        // A lost context can invalidate the current camera. Keep the last usable view.
      }
      try {
        clearScene(slot);
      } catch (_) {
        // Leave hasScene set until the next draw has successfully removed the model.
      }
    }

    function release() {
      pointer = null;
      hideTooltip();
      pendingLoads.delete(pane);
      pendingEdit = null;
      snapshot?.remove();
      snapshot = null;
      if (request) {
        const pending = request;
        request = null;
        clearTimeout(pending.timer);
        pending.abort.abort();
      }
      pointerInside = false;
      cancelPress();
      saveAndClearModel();
      if (slot) {
        slot.owner = null;
        slot.mount.remove();
        slot = viewer = null;
      }
      stage.hidden = true;
      display.hidden = legend.hidden = atomicLegend.hidden = true;
      tools.hidden = atomicButton.hidden = list.hidden = true;
    }

    function park() {
      // Keep every structure visible without exceeding browser context limits.
      // Reopening a snapshot always revalidates the file and the draft.
      const button = document.createElement("button");
      button.type = "button";
      button.className = "hotspot-picker-snapshot";
      const image = document.createElement("canvas");
      image.style.background = slot.mount.style.background;
      const source = viewer.getCanvas();
      const scale = Math.min(1, 900 / Math.max(1, source.width, source.height));
      image.width = Math.round(source.width * scale);
      image.height = Math.round(source.height * scale);
      const context = image.getContext("2d");
      if (context && image.width && image.height) {
        viewer.show();
        context.drawImage(source, 0, 0, image.width, image.height);
        button.appendChild(image);
      }
      const caption = document.createElement("span");
      caption.textContent = "Activate 3D view";
      button.appendChild(caption);
      release();
      snapshot = button;
      // An image role would hide the activation button from assistive technology.
      stage.setAttribute("role", "group");
      stage.appendChild(button);
      stage.hidden = false;
      button.addEventListener("click", () => {
        if (snapshot !== button || !details.open) return;
        active = pane;
        load();
      });
    }

    function unavailable(message) {
      release();
      const recovery = value.value ? " The existing selection is retained." :
        " You can still continue without using the 3D picker.";
      status.textContent = message + recovery;
      tools.hidden = true;
      retry.hidden = false;
    }

    function contextLost() {
      if (ownsViewer()) unavailable("The browser interrupted the 3D view. Retry to reopen it.");
    }

    function ensureLive() {
      if (!ownsViewer() && !request) load();
    }

    function editLocations() {
      const {choice, site, checked} = pendingEdit;
      pendingEdit = null;
      // Never transfer a partial match, a refreshed choice or an unchecked
      // decision that changed while the structure was loading.
      const valid = ownsViewer() && viewId && displayedDigest === site.sha256 &&
        card.contains(choice) && choice.value === site.choice && !choice.disabled && choice.checked === checked;
      const serials = valid && siteSerials(eligible, site);
      if (!serials?.size) {
        status.textContent = "This site could not be matched in full to editable atoms. The site was left unchanged.";
        return;
      }
      touchViewer();
      if (checked) {
        choice.checked = false;
        choice.dispatchEvent(new Event("change", {bubbles: true}));
      }
      rememberPicks(checked ? choice.value : null);
      for (const serial of serials) picked.add(serial);
      evidenceSite = null;
      clearHighlight();
      clearInspection(true);
      granularity.value = "atom";
      changeMode();
      updateDraft(true, false);
      status.textContent += " Click atoms to add or remove them." +
        (use.checked ? "" : " Check Use picked atoms to apply these edits.");
    }

    function load() {
      if (!details.open || (!comparing && active !== pane) || request) return;
      pendingLoads.delete(pane);
      snapshot?.remove();
      snapshot = null;
      saveAndClearModel();
      display.hidden = legend.hidden = atomicLegend.hidden = true;
      status.textContent = "Loading downloaded CIF…";
      tools.hidden = atomicButton.hidden = true;
      retry.hidden = true;
      const ticket = {abort: new AbortController()};
      request = ticket;
      function current() { return (comparing || active === pane) && details.open && request === ticket; }
      ticket.timer = setTimeout(function () {
        if (current()) unavailable("The downloaded CIF view did not finish loading.");
      }, loadTimeoutMs);
      const loading = fetch(details.dataset.hotspotPicker, {cache: "no-store", signal: ticket.abort.signal})
        .then(function (response) {
          if (!response.ok) throw new Error("The downloaded CIF is unavailable.");
          return response.json();
        });
      return Promise.all([library(), loading]).then(function (result) {
        if (!current()) return;
        const data = result[1];
        if (!data || typeof data.cif !== "string" || !data.cif.trim() || !Array.isArray(data.atoms)) {
          throw new Error("The downloaded CIF view could not be read.");
        }
        draw(data);
        if (pendingEdit) editLocations();
      }).catch(function (error) {
        if (current()) unavailable(error.message || "The downloaded CIF view could not be loaded.");
      }).finally(function () {
        clearTimeout(ticket.timer);
        if (request === ticket) request = null;
      });
    }

    function open() {
      if (!details.open) {
        if (opened) release();
        if (active === pane) active = null;
        opened = false;
        return;
      }
      if (opened) return;
      opened = true;
      if (comparing) {
        if (!active) active = pane;
        pendingLoads.add(pane);
        status.textContent = "Waiting for 3D view…";
        pumpLoads();
        return;
      }
      if (active && active !== pane) {
        active.details.open = false;
        active.open();
      }
      active = pane;
      load();
    }

    // Evidence markup can be replaced while a literature search is in progress.
    // Delegate within this card so a refreshed row opens only its own CIF.
    card.addEventListener("click", function (event) {
      const edit = event.target.closest?.("[data-hotspot-edit]");
      if (edit?.dataset.hotspotEdit && card.contains(edit) && canPick) {
        const choice = edit.closest("li")?.querySelector("[data-hotspot-choice]");
        let site;
        try { site = JSON.parse(edit.dataset.hotspotEdit); } catch (_) { return; }
        if (!choice || choice.disabled || !site || choice.value !== site.choice || !hex64.test(site.sha256) ||
            typeof site.chain !== "string" || !Array.isArray(site.positions)) return;
        pendingEdit = {site, choice, checked: choice.checked};
        details.open = true;
        details.querySelector("summary").focus();
        if (!opened) open();
        else if (ownsViewer()) editLocations();
        else ensureLive();
        return;
      }
      const button = event.target.closest?.("[data-hotspot-highlight]");
      if (!button || !card.contains(button)) return;
      let site;
      try { site = JSON.parse(button.dataset.hotspotHighlight); } catch (_) { return; }
      if (!site || !hex64.test(site.sha256) || typeof site.chain !== "string" || typeof site.title !== "string" ||
          !Array.isArray(site.positions) || !site.positions.length) return;
      evidenceSite = site;
      focusEvidence = true;
      details.open = true;
      details.querySelector("summary").focus();
      if (!opened) open();
      else if (ownsViewer() && displayedDigest === site.sha256 && siteSerials(inspectionRows, site)) {
        highlightEvidence();
      } else {
        // A view opened before discovery completed may lack the mapped atom rows.
        release();
        load();
      }
    });
    details.addEventListener("toggle", open);
    card.addEventListener("change", function (event) {
      // Undo owns the checkbox only until a subsequent manual decision.
      // Keep IDs in history because polling can replace the evidence nodes.
      const input = event.target;
      if (input !== none && !input.hasAttribute("data-hotspot-choice")) return;
      for (const step of history) {
        if (input === none || step.moved === input.value) step.moved = null;
      }
    });
    card.querySelector("[data-picker-edit-recommended]")?.addEventListener("click", () => {
      card.querySelector("[data-edit-recommended]")?.click();
    });
    evidenceToggle?.addEventListener("click", function () {
      evidence.hidden = !evidence.hidden;
      evidenceToggle.setAttribute("aria-expanded", String(!evidence.hidden));
    });
    details.addEventListener("focusin", touchViewer);
    stage.addEventListener("pointerdown", touchViewer);
    retry.addEventListener("click", load);
    showRibbons.addEventListener("change", function () {
      if (!ownsViewer()) return;
      updateRibbons();
      paintAtoms();
    });
    atomicButton.addEventListener("click", function () {
      if (!ownsViewer()) return;
      atomic = !atomic;
      updateRibbons();
      paintAtoms();
    });
    stage.addEventListener("pointerenter", function (event) {
      // A queued vendor hover may have fired after pointerleave. Clear its
      // native hit too, so re-entering on the same atom still shows a preview.
      resetHover();
      pointerInside = event.pointerType !== "touch";
      trackPointer(event);
    });
    stage.addEventListener("pointerleave", leaveStage);
    stage.addEventListener("pointerdown", beginPress);
    stage.addEventListener("pointermove", event => {
      movePress(event);
      trackPointer(event);
    });
    stage.addEventListener("pointercancel", () => {
      cancelPress();
      resetHover();
    });
    stage.addEventListener("contextmenu", cancelPress, true);
    stage.addEventListener("wheel", () => {
      cancelPress();
      resetHover();
    }, {passive: true});
    details.querySelector("[data-picker-reset]").addEventListener("click", resetView);
    for (const button of [addHotspots, removeHotspots]) {
      button.addEventListener("click", function () { editInspectedHotspots(button); });
    }
    inspectionRadius.addEventListener("change", showInspectionRegion);
    focus.addEventListener("click", function () { if (picked.size) frame({predicate: pickedAtom}); });
    granularity.addEventListener("change", changeMode);
    radius.addEventListener("change", updateMode);
    undo.addEventListener("click", function () {
      if (!history.length) return;
      const previous = history.pop();
      picked = previous.picks;
      const choice = previous.moved && Array.from(card.querySelectorAll("[data-hotspot-choice]"))
        .find(input => input.value === previous.moved);
      if (choice && !choice.checked && !choice.disabled && !none?.checked) {
        choice.checked = true;
        choice.dispatchEvent(new Event("change", {bubbles: true}));
      }
      updateDraft(true);
      if (undo.disabled) granularity.focus();
    });
    clear.addEventListener("click", function () {
      if (!picked.size) return;
      rememberPicks();
      picked.clear();
      updateDraft(true);
      undo.focus();
    });
    use.addEventListener("change", function () {
      if (use.checked && none) none.checked = false;
      if (use.checked && reviewingSaved && ownsViewer()) {
        reviewingSaved = false;
        updateDraft();
      } else updateSummary();
    });
    if (none) none.addEventListener("change", function () {
      clearedManualList = false;
      if (none.checked) use.checked = false;
      updateSummary();
    });
    updateSummary();
    open();
  }

  document.querySelectorAll("details[data-hotspot-picker]").forEach(wire);
  compare?.addEventListener("click", function () {
    comparing = !comparing;
    compare.setAttribute("aria-pressed", String(comparing));
    compare.textContent = comparing ? "Single structure" : "Show all structures (" + panes.length + ")";
    panel.toggleAttribute("data-picker-grid", comparing);
    pendingLoads.clear();
    if (!comparing && !active) active = panes.find(p => p.details.open);
    for (const pane of panes) {
      pane.setLayout();
      pane.details.open = comparing || active === pane;
      pane.open();
    }
    if (!comparing && active) active.ensureLive();
    pumpLoads();
  });
}());
"""
