"""The browser's opt-in atom picker for a registered inference input."""

from __future__ import annotations

from html import escape

PICKER_STYLE = """
.hotspot-picker { margin: 0.7rem 0; padding: 0.6rem 0.8rem; border: 1px solid #ccd8e2;
  border-radius: 8px; background: #f7fafc; }
.hotspot-picker summary { color: #18455d; cursor: pointer; font-weight: 700; }
.hotspot-picker summary:focus-visible { outline: 2px solid #176b9a; outline-offset: 3px; }
.hotspot-picker-summary { display: inline-block; margin-left: 0.45rem; padding: 0.1rem 0.35rem; border-radius: 5px;
  background: #e7f0f7; color: #314959; font-size: 0.85rem; font-weight: 600; }
.hotspot-picker-summary[hidden] { display: none; }
.hotspot-picker-stage { position: relative; height: clamp(280px, 49vh, 500px); overflow: hidden;
  margin: 0.6rem 0; border: 1px solid #ccd8e2; border-radius: 7px; background: #fff; touch-action: none; }
.hotspot-picker-mount { position: absolute; inset: 0; }
.hotspot-picker-tools, .hotspot-picker-list { display: flex; flex-wrap: wrap; gap: 0.45rem; align-items: center; }
.hotspot-picker .hotspot-picker-tools[hidden], .hotspot-picker .hotspot-picker-list[hidden],
.hotspot-picker .hotspot-picker-use[hidden], .hotspot-picker .hotspot-picker-granularity[hidden],
.hotspot-picker .hotspot-picker-radius[hidden], .hotspot-picker button[hidden] { display: none; }
.hotspot-picker .hotspot-picker-granularity { display: inline-flex; gap: 0.35rem; align-items: center; }
.hotspot-picker .hotspot-picker-radius { display: inline-flex; gap: 0.35rem; align-items: center; }
.hotspot-picker .hotspot-picker-tools select { width: auto; margin: 0; }
.hotspot-picker .hotspot-picker-tools button, .hotspot-picker .hotspot-picker-list button {
  margin: 0; padding: 3px 8px; color: #1c3c51; background: #e7f0f7; border-radius: 6px; font-size: 0.85rem; }
.hotspot-picker .hotspot-picker-list button { color: #703813; background: #ffeddb; }
.hotspot-picker .hotspot-picker-list { list-style: none; margin: 0.5rem 0; padding: 0; }
.hotspot-picker .hotspot-picker-use { display: block; margin-top: 0.5rem; }
.hotspot-picker-status, .hotspot-picker-help { font-size: 0.9rem; color: #364857; }
.hotspot-picker-preview { color: #235744; font-size: 0.9rem; margin: 0.45rem 0; }
"""


def render_hotspot_picker(
    selector: str, token: str, *, manual: bool, draft: str = "", use_draft: bool = False,
) -> str:
    key = escape(selector, quote=True)
    endpoint = f"/structure/hotspot/{escape(token, quote=True)}/{key}"
    mode = "view" if manual else "pick"
    label = "View 3D atoms" if manual else "View 3D atoms and pick hotspots"
    draft = "" if manual else draft
    serials = draft.partition("|")[2]
    count = len(serials.split(",")) if serials else 0
    retained = count > 0
    opt_in_visibility = "" if retained else " hidden"
    checked = " checked" if retained and use_draft else ""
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
<details class="hotspot-picker" data-hotspot-picker="{endpoint}" data-hotspot-picker-mode="{mode}">
  <summary>{label}<span class="hotspot-picker-summary" data-picker-summary{opt_in_visibility}>{badge}</span></summary>
  <p class="hotspot-picker-help">Drag to rotate and scroll to zoom.</p>
  <div class="hotspot-picker-stage" role="img" aria-label="3D view of the downloaded CIF" hidden></div>
  <p class="hotspot-picker-status" role="status" data-picker-status>{status}</p>
  <p class="hotspot-picker-status" role="status" data-picker-inspection hidden></p>
  <p class="hotspot-picker-status" role="status" data-picker-evidence hidden></p>
  <button type="button" data-picker-retry hidden>Retry 3D view</button>
  <div class="hotspot-picker-tools" data-picker-tools hidden>
    <label class="hotspot-picker-granularity" data-picker-granularity-label hidden>Click action
      <select data-picker-granularity>
        <option value="atom">Atom</option><option value="residue">Residue</option><option value="area">Area</option>
        <option value="inspect">Inspect</option>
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


PICKER_SCRIPT = r"""
(function () {
  const libraryUrl = "/viewer/3dmol.js";
  const contextStyle = {stick: {radius: 0.10, color: "#97a5b4"}, sphere: {scale: 0.22, color: "#97a5b4"}};
  const eligibleStyle = {stick: {radius: 0.13, color: "#3381aa"}, sphere: {scale: 0.32, color: "#3381aa"}};
  const pickedStyle = {stick: {radius: 0.13, color: "#ea781c"}, sphere: {scale: 0.52, color: "#ea781c"}};
  const inspectedStyle = {stick: {radius: 0.10, color: "#7b4aa8"}, sphere: {scale: 0.36, color: "#7b4aa8"}};
  const evidenceStyle = {stick: {radius: 0.16, color: "#14765d"}, sphere: {scale: 0.44, color: "#14765d"}};
  // Preview changes only color. Changing sphere sizes would change the atom
  // hit by 3Dmol's raycast between hovering and clicking.
  const addStyle = {stick: {radius: 0.13, color: "#16815e"}, sphere: {scale: 0.32, color: "#16815e"}};
  const removeStyle = {stick: {radius: 0.13, color: "#a23b58"}, sphere: {scale: 0.52, color: "#a23b58"}};
  let loadingLibrary;
  let active, mount, viewer;
  let offscreenContextCanvas = null;
  let hasScene = false;
  const hex64 = /^[0-9a-f]{64}$/;
  const serialPattern = /^(0|[1-9][0-9]*)$/;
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

  function acquireViewer(stage) {
    // 3Dmol sets up listeners and observers on its container once. Move that
    // same container between cards instead of changing it or allocating more
    // WebGL contexts as structures are opened.
    if (!mount) {
      mount = document.createElement("div");
      mount.className = "hotspot-picker-mount";
      mount.addEventListener("webglcontextlost", handleContextLoss, true);
    }
    stage.appendChild(mount);
    if (!viewer) {
      try {
        viewer = window.$3Dmol.createViewer(mount, {
          backgroundColor: "white", antialias: true, hoverDuration: 160,
        });
      } finally {
        if (!viewer) mount.replaceChildren();
      }
    }
    if (!viewer) throw new Error("3D graphics are unavailable in this browser.");
    return viewer;
  }

  function handleContextLoss(event) {
    event.preventDefault();
    if (active) active.contextLost();
  }

  function resizeViewer() {
    viewer.resize();
    // The vendor may draw into an OffscreenCanvas and blit to the DOM canvas.
    // Events from the offscreen render target do not reach our mounted element.
    const canvas = viewer.getRenderer?.()?.getContext?.()?.canvas;
    const offscreen = canvas && canvas !== viewer.getCanvas?.() ? canvas : null;
    if (offscreen === offscreenContextCanvas) return;
    offscreenContextCanvas?.removeEventListener("webglcontextlost", handleContextLoss);
    offscreenContextCanvas = offscreen;
    offscreenContextCanvas?.addEventListener("webglcontextlost", handleContextLoss);
  }

  function clearScene() {
    if (!hasScene) return;
    try {
      viewer.setHover(null);
    } finally {
      viewer.removeAllShapes();
      viewer.removeAllModels();
      hasScene = false;
    }
  }

  function parseDraft(value) {
    const parts = value.split("|");
    if (parts.length !== 2 || !hex64.test(parts[0])) return null;
    const tokens = parts[1].split(",");
    if (!tokens.every(function (token) { return serialPattern.test(token); })) return null;
    const numbers = tokens.map(Number);
    const serials = new Set(numbers);
    if (!numbers.every(Number.isSafeInteger) || serials.size !== numbers.length) return null;
    return {id: parts[0], serials: serials};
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
    const serials = new Set();
    for (const position of site.positions) {
      if (!position || !Number.isSafeInteger(position.label_seq_id) || !Array.isArray(position.label_atom_ids) ||
          !position.label_atom_ids.length) return null;
      const names = new Set(position.label_atom_ids);
      const seen = new Set();
      for (const [serial, number, name, , , , , chain] of rows.values()) {
        if (chain !== site.chain || number !== position.label_seq_id || !names.has(name)) continue;
        if (seen.has(name)) return null;
        seen.add(name);
        serials.add(serial);
      }
      if (names.size !== seen.size) return null;
    }
    return serials;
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
    return "Atom " + name + " · Chain " + chain + " · Residue " + residue +
      " · Element " + (element && element.toUpperCase() !== "X" ? element : "unknown") + row;
  }

  function wire(details) {
    const card = details.closest("[data-hotspot-selector]");
    if (!card) return;
    const stage = details.querySelector(".hotspot-picker-stage");
    const help = details.querySelector(".hotspot-picker-help");
    const status = details.querySelector("[data-picker-status]");
    const inspection = details.querySelector("[data-picker-inspection]");
    const evidenceStatus = details.querySelector("[data-picker-evidence]");
    const inspectionRadius = details.querySelector("[data-picker-inspection-radius]");
    const inspectionRadiusLabel = details.querySelector("[data-picker-inspection-radius-label]");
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
    let inspectionRows = new Map(), highlighted = new Set(), evidenceSite = null, displayedDigest = null;
    let focusEvidence = false;
    const history = [];
    let picked = new Set();
    let hoverSerial = null;
    let hovered = new Set();
    let hoverRemoves = false;
    let pointerInside = false;
    let press = null;
    let inspected = null;
    let inspectionRegion = null;
    let interactionMode = null;
    let identity = null, viewId = null, savedView = null, request = null, rendered = false;
    let binding = 0;
    const pane = {details: details, release: release, contextLost: contextLost};

    function ownsViewer() { return active === pane && rendered; }

    function eligibleAtom(atom) { return eligible.has(atom.serial); }
    function pickedAtom(atom) { return picked.has(atom.serial); }
    function previewAtom(atom) { return hovered.has(atom.serial); }
    function evidenceAtom(atom) { return highlighted.has(atom.serial); }

    function clearInspection(repaint) {
      if (!inspected) return;
      if (repaint) {
        if (inspectionRegion) viewer.removeShape(inspectionRegion);
        const style = pickedAtom(inspected) ? pickedStyle : evidenceAtom(inspected) ? evidenceStyle :
          eligibleAtom(inspected) ? eligibleStyle : contextStyle;
        viewer.setStyle({predicate: atom => atom === inspected}, style);
      }
      inspectionRegion = null;
      inspectionRadius.value = "0";
      inspectionRadiusLabel.hidden = true;
      inspected = null;
      inspection.hidden = true;
      inspection.textContent = "";
    }

    function showInspectionRegion() {
      if (!ownsViewer() || !details.open || !inspected) return;
      if (inspectionRegion) viewer.removeShape(inspectionRegion);
      inspectionRegion = null;
      const radius = Number(inspectionRadius.value);
      if ([2, 4, 6, 8].includes(radius)) {
        const {x, y, z} = inspected;
        inspectionRegion = viewer.addSphere({
          center: {x, y, z}, radius, color: "#7b4aa8", opacity: 0.18, clickable: false,
        });
      }
      viewer.render();
    }

    function updateSummary() {
      if (!summary) return;
      const draft = parseDraft(value.value);
      const count = draft ? draft.serials.size : 0;
      summary.hidden = !count;
      const decision = use.checked && !use.disabled ? "Opted in" : "Draft";
      summary.textContent = count ? count + (count === 1 ? " atom" : " atoms") + " picked · " + decision : "";
    }

    function updateMode() {
      const mode = interactionMode;
      radiusLabel.hidden = mode !== "area";
      if (mode === "inspect") {
        help.textContent = "Drag to rotate and scroll to zoom. Click any atom to inspect it. Click it again to clear.";
        return;
      }
      const instruction = mode === "area" ? "Click a blue atom to select within " + radius.value +
        " angstroms on the selected chain. Hover to preview." :
        mode === "residue" ? "Click a blue atom to select its residue." :
        "Click blue atoms to select them individually.";
      help.textContent = "Drag to rotate. Scroll to zoom. " + instruction + " Picks turn orange.";
      if (hoverSerial !== null) {
        if (mode === "area") showAreaPreview(hoverSerial);
        else clearAreaPreview();
      }
    }

    function serialsAt(serial) {
      if (granularity.value === "residue") {
        const residue = eligible.get(serial)[1];
        return Array.from(eligible.keys()).filter(function (key) { return eligible.get(key)[1] === residue; });
      }
      if (granularity.value !== "area") return [serial];
      const center = eligible.get(serial);
      const cutoff = Number(radius.value) ** 2;
      const nearby = [];
      for (const [key, point] of eligible) {
        const distanceSquared = (point[4] - center[4]) ** 2 + (point[5] - center[5]) ** 2 + (point[6] - center[6]) ** 2;
        if (distanceSquared <= cutoff) nearby.push(key);
      }
      return nearby;
    }

    function rememberPicks() {
      history.push(new Set(picked));
      if (history.length > 32) history.shift();
    }

    function paintAtoms() {
      if (!ownsViewer()) return;
      viewer.setStyle({predicate: eligibleAtom}, eligibleStyle);
      if (highlighted.size) viewer.setStyle({predicate: evidenceAtom}, evidenceStyle);
      if (picked.size) viewer.setStyle({predicate: pickedAtom}, pickedStyle);
      if (hovered.size) viewer.setStyle({predicate: previewAtom}, hoverRemoves ? removeStyle : addStyle);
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

    function resetHover() {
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
      hoverRemoves = additions.length === 0;
      hovered = new Set(hoverRemoves ? nearby : additions);
      hoverHint.hidden = !hovered.size;
      const action = hoverRemoves ? "Click to remove " : "Click to add ";
      hoverHint.textContent = action + hovered.size + (hovered.size === 1 ? " atom." : " atoms.");
      paintAtoms();
    }

    function updateDraft() {
      clearAreaPreview(false);
      const ordered = Array.from(picked, function (serial) { return [serial, eligible.get(serial)]; });
      ordered.sort(function (a, b) { return a[1][1] - b[1][1] || a[1][2].localeCompare(b[1][2]); });
      list.replaceChildren();
      for (const [serial, row] of ordered) {
        const caption = row[3] + " " + row[1] + " · " + row[2];
        const item = document.createElement("li");
        const remove = document.createElement("button");
        remove.type = "button";
        remove.textContent = caption + " \u00d7";
        remove.setAttribute("aria-label", "Remove " + caption);
        remove.addEventListener("click", function () {
          rememberPicks();
          picked.delete(serial);
          updateDraft();
          const next = list.querySelector("button");
          (next || details.querySelector("summary")).focus();
        });
        item.appendChild(remove);
        list.appendChild(item);
      }
      const count = ordered.length;
      list.hidden = !count;
      clear.disabled = use.disabled = focus.disabled = !count;
      undo.disabled = !history.length;
      if (!count) use.checked = false;
      value.value = count ? viewId + "|" + Array.from(picked).sort(function (a, b) { return a - b; }).join(",") : "";
      status.textContent = count ? count + (count === 1 ? " atom picked." : " atoms picked.") : "No atoms picked.";
      updateSummary();
      paintAtoms();
    }

    function frame(selection) {
      if (!ownsViewer()) return;
      resetHover();
      resizeViewer();
      viewer.zoomTo(selection);
      viewer.zoom(0.80, 0);
      viewer.render();
    }

    function clearHighlight() {
      if (highlighted.size && ownsViewer()) viewer.setStyle({predicate: evidenceAtom}, contextStyle);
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
      frame(interactionMode === "inspect" ? {} : {predicate: eligibleAtom});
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
      if (interactionMode === "area") viewer.setHoverable({predicate: eligibleAtom}, false);
      interactionMode = mode;
      const modeBinding = ++binding;
      function current() { return ownsViewer() && details.open && binding === modeBinding; }
      if (mode === "inspect") {
        viewer.setClickable({predicate: atom => Number.isFinite(atom.x) && Number.isFinite(atom.y) &&
          Number.isFinite(atom.z)}, true, function (atom, _viewer, event) {
          if (!current() || !finishPress(event)) return;
          const previous = inspected;
          clearInspection(true);
          if (atom !== previous) {
            inspected = atom;
            viewer.setStyle({predicate: candidate => candidate === atom}, inspectedStyle);
            inspection.textContent = describeAtom(atom, eligible.get(atom.serial) || inspectionRows.get(atom.serial));
            inspection.hidden = false;
            inspectionRadiusLabel.hidden = false;
          }
          viewer.render();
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
          updateDraft();
        });
        if (mode === "area") {
          viewer.setHoverable({predicate: eligibleAtom}, true, function (atom) {
            if (current() && pointerInside && eligibleAtom(atom)) showAreaPreview(atom.serial);
          }, function (atom) {
            if (current() && hoverSerial === atom.serial) clearAreaPreview();
          });
        }
      }
      updateMode();
      viewer.render();
    }

    function discardDraft() {
      picked.clear();
      history.length = 0;
      list.replaceChildren();
      list.hidden = true;
      value.value = "";
      use.checked = false;
      use.disabled = true;
      updateSummary();
    }

    function draw(data) {
      const token = canPick && hex64.test(data.sha256) && hex64.test(data.view_id) ? data.view_id : null;
      const nextIdentity = hex64.test(data.sha256) ? data.sha256 + "|" + (token || "") : null;
      const draft = parseDraft(value.value);
      const stale = Boolean(value.value && (!draft || draft.id !== token ||
        (identity !== null && nextIdentity !== identity)));
      if (!nextIdentity || nextIdentity !== identity) {
        savedView = null;
        history.length = 0;
      }
      if (stale) discardDraft();
      identity = nextIdentity;

      stage.hidden = false;
      const created = acquireViewer(stage);
      resizeViewer();
      // If a lost context prevented the prior teardown, don't attach another
      // structure until the old scene is cleared on the usable renderer.
      clearScene();
      rendered = hasScene = true;
      const model = created.addModel(data.cif, "cif", {doAssembly: false, altLoc: "*"});
      const atoms = model.selectedAtoms({});
      if (!atoms.length) throw new Error("No atoms could be drawn from this CIF.");
      viewer.setStyle({}, contextStyle);
      displayedDigest = data.sha256;
      inspectionRows = Array.isArray(data.inspection_atoms) ? matchAtoms(data.inspection_atoms, atoms) || new Map() :
        new Map();
      const matched = token ? matchAtoms(data.atoms, atoms) : null;
      const usable = Boolean(matched && matched.size);
      eligible = usable ? matched : new Map();
      viewId = usable ? token : null;
      const cannotRestore = !stale && draft && !Array.from(draft.serials).every(function (serial) {
        return eligible.has(serial);
      });
      if (cannotRestore || !usable) discardDraft();
      else picked = !stale && draft ? draft.serials : new Set();

      optIn.hidden = focus.hidden = undo.hidden = clear.hidden = granularityLabel.hidden = !usable;
      if (!usable) radiusLabel.hidden = true;
      changeMode();
      if (eligible.size) {
        updateDraft();
        if (stale || cannotRestore) {
          status.textContent = "The previous selection expired. Pick atoms again to apply them.";
        }
      } else {
        const notice = typeof data.notice === "string" && data.notice ? data.notice :
          "This structure is available to view, but not to pick for generation.";
        status.textContent = !canPick ? "The manual hotspot entry is active. This view does not change it." :
          token ? "The rendered atoms did not match the verified snapshot. This view is read-only." : notice;
      }
      tools.hidden = false;
      if (savedView) {
        viewer.setView(savedView);
        viewer.render();
      }
      if (evidenceSite) highlightEvidence();
      else if (!savedView) resetView();
    }

    function saveAndClearModel() {
      if (!ownsViewer()) return;
      rendered = false;
      binding++;
      interactionMode = null;
      clearInspection(false);
      clearHighlight();
      inspectionRows = new Map();
      displayedDigest = null;
      clearAreaPreview(false);
      try {
        const camera = viewer.getView();
        if (Array.isArray(camera) && camera.length === 8 && camera.every(Number.isFinite)) savedView = camera;
      } catch (_) {
        // A lost context can invalidate the current camera. Keep the last usable view.
      }
      try {
        clearScene();
      } catch (_) {
        // Leave hasScene set until the next draw has successfully removed the model.
      }
    }

    function release() {
      if (request) {
        const pending = request;
        request = null;
        clearTimeout(pending.timer);
        pending.abort.abort();
      }
      pointerInside = false;
      cancelPress();
      saveAndClearModel();
      stage.hidden = true;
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

    function load() {
      if (!details.open || active !== pane || request) return;
      saveAndClearModel();
      status.textContent = "Loading downloaded CIF…";
      tools.hidden = true;
      retry.hidden = true;
      const ticket = {abort: new AbortController()};
      request = ticket;
      function current() { return active === pane && details.open && request === ticket; }
      ticket.timer = setTimeout(function () {
        if (current()) unavailable("The downloaded CIF view did not finish loading.");
      }, loadTimeoutMs);
      const loading = fetch(details.dataset.hotspotPicker, {cache: "no-store", signal: ticket.abort.signal})
        .then(function (response) {
          if (!response.ok) throw new Error("The downloaded CIF is unavailable.");
          return response.json();
        });
      Promise.all([library(), loading]).then(function (result) {
        if (!current()) return;
        const data = result[1];
        if (!data || typeof data.cif !== "string" || !data.cif.trim() || !Array.isArray(data.atoms)) {
          throw new Error("The downloaded CIF view could not be read.");
        }
        draw(data);
      }).catch(function (error) {
        if (current()) unavailable(error.message || "The downloaded CIF view could not be loaded.");
      }).finally(function () {
        clearTimeout(ticket.timer);
        if (request === ticket) request = null;
      });
    }

    function open() {
      if (!details.open) {
        if (active === pane) {
          release();
          active = null;
        }
        return;
      }
      if (active === pane) return;
      if (active) {
        active.release();
        active.details.open = false;
      }
      active = pane;
      load();
    }

    // Evidence markup can be replaced while a literature search is in progress.
    // Delegate within this card so a refreshed row opens only its own CIF.
    card.addEventListener("click", function (event) {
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
      if (active !== pane) open();
      else if (ownsViewer() && displayedDigest === site.sha256 && siteSerials(inspectionRows, site)) {
        highlightEvidence();
      } else {
        // A view opened before discovery completed may lack the mapped atom rows.
        release();
        load();
      }
    });
    details.addEventListener("toggle", open);
    retry.addEventListener("click", load);
    stage.addEventListener("pointerenter", function () {
      // A queued vendor hover may have fired after pointerleave. Clear its
      // native hit too, so re-entering on the same atom still shows a preview.
      resetHover();
      pointerInside = true;
    });
    stage.addEventListener("pointerleave", leaveStage);
    stage.addEventListener("pointerdown", beginPress);
    stage.addEventListener("pointermove", movePress);
    stage.addEventListener("pointercancel", cancelPress);
    stage.addEventListener("contextmenu", cancelPress, true);
    stage.addEventListener("wheel", cancelPress, {passive: true});
    details.querySelector("[data-picker-reset]").addEventListener("click", resetView);
    inspectionRadius.addEventListener("change", showInspectionRegion);
    focus.addEventListener("click", function () { if (picked.size) frame({predicate: pickedAtom}); });
    granularity.addEventListener("change", changeMode);
    radius.addEventListener("change", updateMode);
    undo.addEventListener("click", function () {
      if (!history.length) return;
      picked = history.pop();
      updateDraft();
      if (undo.disabled) granularity.focus();
    });
    clear.addEventListener("click", function () {
      if (!picked.size) return;
      rememberPicks();
      picked.clear();
      updateDraft();
      undo.focus();
    });
    use.addEventListener("change", function () {
      if (use.checked && none) none.checked = false;
      updateSummary();
    });
    if (none) none.addEventListener("change", function () {
      if (none.checked) use.checked = false;
      updateSummary();
    });
    updateSummary();
    open();
  }

  document.querySelectorAll("details[data-hotspot-picker]").forEach(wire);
}());
"""
