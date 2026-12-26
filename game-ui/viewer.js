(() => {
  // Only the software-rendered ARM64 guest supplies this factory.
  const canvasViewer = typeof window !== "undefined" && typeof window.humanCanvasViewer === "function"
    ? window.humanCanvasViewer : null;
  function createMolViewer(mol, target, options, dedicated = false) {
    if (canvasViewer) return canvasViewer(mol, target, options);
    if (window.StructureLighting) return window.StructureLighting.createViewer(mol, target, options, dedicated);
    return mol.createViewer(target, options);
  }

  // Read-only display groups. Indexed views use the same atom-site rows as the ribbons.
  const localCodes = new Map([["h", "H"], ["s", "E"], ["c", "C"]]);
  const protein = new Set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC PYL MSE".split(" "));

  // Indexed views use original atom-site row numbers, even on a later frame.
  // Walk the visible atoms rather than expanding potentially sparse ranges.
  function assignedRows(atoms, rows) {
    const ranges = [], assigned = new Map();
    if (!Array.isArray(rows)) return assigned;
    for (const row of rows) {
      if (!Array.isArray(row) || row.length !== 5) continue;
      const [anchor, modelId, chain, number, spans] = row;
      if (!Number.isSafeInteger(anchor) || typeof modelId !== "string" || typeof chain !== "string" ||
          !Number.isSafeInteger(number) || !Array.isArray(spans) || !spans.length || spans.length % 2 ||
          !spans.every((n, i) => Number.isSafeInteger(n) && n >= 0 &&
            (i === 0 || (i % 2 ? n >= spans[i - 1] : n > spans[i - 1])))) continue;
      const residue = {modelId, chain, number, insertion: "", order: ranges.length};
      for (let i = 0; i < spans.length; i += 2) ranges.push({start: spans[i], end: spans[i + 1], residue});
    }
    ranges.sort((a, b) => a.start - b.start);
    if (!ranges.length || ranges.some((r, i) => i && r.start <= ranges[i - 1].end)) return assigned;
    const sorted = atoms.filter(a => Number.isSafeInteger(a.serial)).sort((a, b) => a.serial - b.serial);
    let i = 0;
    for (const atom of sorted) {
      while (i < ranges.length && atom.serial > ranges[i].end) i++;
      if (i === ranges.length) break;
      const {start, residue} = ranges[i];
      if (atom.serial >= start && (!atom.lchain || atom.lchain === residue.chain)) assigned.set(atom, residue);
    }
    return assigned;
  }

  function adjacent(left, right) {
    if (left.modelId !== right.modelId || left.chain !== right.chain) return false;
    if (left.number + 1 === right.number) return !right.insertion;
    if (left.number !== right.number || !/^[A-Z]$/.test(right.insertion)) return false;
    return left.insertion ? right.insertion.charCodeAt(0) === left.insertion.charCodeAt(0) + 1 : right.insertion === "A";
  }

  function residueNumber(value) {
    // Local CIF label identifiers may be strings. Never coerce missing markers to zero.
    if (typeof value === "string" && /^[+-]?\d+$/.test(value.trim())) value = Number(value);
    return Number.isSafeInteger(value) ? value : null;
  }

  function buildMarkGroups(atoms, data, secondary) {
    const byAtom = new Map(), segments = [], groups = new Map(), local = new Map();
    const assigned = data == null ? null : assignedRows(atoms, data.secondary_residues);
    for (const atom of atoms) {
      if (byAtom.has(atom)) continue;
      let residue = assigned?.get(atom) ?? null;
      const chain = residue?.chain ?? String((assigned && atom.lchain) || atom.chain || "").trim();
      let code = residue && secondary?.get(atom)?.code;
      const number = residueNumber(atom.resi);
      if (!residue && number !== null) {
        const modelId = String(atom.model ?? "");
        const insertion = String(atom.icode ?? "").trim().replace(/^[.?]$/, "");
        const key = JSON.stringify([modelId, chain, number, insertion, atom.resn, !!atom.hetflag]);
        if (!local.has(key)) local.set(key, {modelId, chain, number, insertion, order: local.size});
        residue = local.get(key);
        // Only direct file views use 3Dmol's own labels. A missing assignment
        // in an indexed view must stay missing, even if 3Dmol defaults to coil.
        if (!assigned && !atom.hetflag && protein.has(atom.resn)) code = localCodes.get(atom.ss);
      }
      byAtom.set(atom, {chain, residue, segment: null});
      if (!residue || !["H", "E", "C"].includes(code)) continue;
      if (!groups.has(residue)) groups.set(residue, {residue, code, atoms: []});
      const group = groups.get(residue);
      if (code !== group.code) group.code = null;
      group.atoms.push(atom);
    }

    let previous, segment;
    for (const group of [...groups.values()].sort((a, b) => a.residue.order - b.residue.order)) {
      const {residue, code, atoms: members} = group;
      if (!code) continue;
      if (!previous || previous.code !== code || !adjacent(previous.residue, residue) ||
          previous.atoms.some(a => a.ssend) || members.some(a => a.ssbegin)) {
        segment = {code, chain: residue.chain, start: residue.number, end: residue.number, atoms: []};
        segments.push(segment);
      }
      segment.end = residue.number;
      for (const atom of members) {
        segment.atoms.push(atom);
        byAtom.get(atom).segment = segment;
      }
      previous = group;
    }
    return {segments, byAtom};
  }

  function elementOf(atom) {
    return String(atom.elem || "").trim().toUpperCase();
  }

  function residueLabel(residue) {
    return String(residue.number) + residue.insertion;
  }

  function selectMarks(index, selected, {whole, limit, element, chain, names, first, last, rules = {}}) {
    const groups = new Map();
    if (whole) groups.set(null, {limit, element, matches: []});
    else for (const segment of selected) {
      const rule = rules[segment.code];
      groups.set(segment, {limit: rule?.limit ?? limit, element: rule?.element ?? element, matches: []});
    }
    for (const [atom, info] of index.byAtom) {
      const group = groups.get(whole ? null : info.segment);
      if (!group || (group.limit && group.matches.length >= group.limit)) continue;
      if (group.element && elementOf(atom) !== group.element) continue;
      if (chain && info.chain !== chain) continue;
      if (names.size && !names.has(String(atom.atom || "").trim().toUpperCase())) continue;
      if (first !== null && (!info.residue || info.residue.number < first)) continue;
      if (last !== null && (!info.residue || info.residue.number > last)) continue;
      group.matches.push(atom);
    }
    const atoms = new Set(), segments = new Set(), residues = new Set(), chains = new Set(), elements = new Set();
    const included = {H: 0, E: 0, C: 0};
    const perSegment = new Map();
    let skipped = 0;
    for (const [segment, group] of groups) {
      const cap = segment && rules[segment.code]?.maxGroups;
      if (cap && included[segment.code] >= cap) continue;
      if (group.limit && group.matches.length < group.limit) { skipped++; continue; }
      if (!group.matches.length) continue;
      if (segment) {
        included[segment.code]++;
        perSegment.set(segment, group.matches.length);
      }
      for (const atom of group.matches) {
        const info = index.byAtom.get(atom);
        atoms.add(atom);
        if (info.segment) segments.add(info.segment);
        if (info.residue) residues.add(info.residue);
        if (info.chain) chains.add(info.chain);
        if (elementOf(atom)) elements.add(elementOf(atom));
      }
    }
    return {atoms, skipped, included, perSegment, counts: [segments.size, residues.size, chains.size, elements.size]};
  }

  if (typeof document === "undefined") {
    module.exports = {build: buildMarkGroups, selectMarks};
    return;
  }

  const el = id => document.getElementById(id);
  const stage = el("stage");
  const scene = stage.closest(".scene");
  const workspace = scene.parentElement;
  const panel = el("workspace-panel");
  const host = el("molecule"), axes = el("axes");
  const axisButtons = [...axes.parentElement.querySelectorAll("[data-view-axis]")];
  const spin = el("spin"), autoSpin = el("auto-spin");
  const zoomIn = el("zoom-in"), zoomOut = el("zoom-out");
  const resetButtons = [el("reset"), el("reset-view"), el("dynamic-reset")];
  const hint = el("viewer-hint"), status = el("viewer-status");
  const style = el("display-style"), speed = el("speed");
  const fullscreen = el("fullscreen"), sceneFullscreen = el("scene-fullscreen");
  const pageView = el("page-view"), scenePage = el("scene-page");
  const structureButtons = [el("scene-edit-structure"), el("viewer-edit-structure"), el("structure-mode")];
  const displayStatus = el("display-status");
  const reticle = el("reticle"), reticleToggle = el("reticle-toggle");
  const home = el("home"), homeMenu = el("home-menu");
  const secondary = window.rfSecondaryStructure;
  const movie = window.gameMovie;
  const picking = el("pick-enable");
  const pickMode = el("mark-pick");
  const batch = el("mark-batch");
  const whole = el("mark-model");
  const kinds = [...el("mark-kinds").querySelectorAll("input")];
  const segmentNames = { H: "Helix", E: "Sheet strand", C: "Coil" };
  const ruleControls = new Map();
  const previewButton = el("mark-3d");
  const markPageSize = 40;
  const frameIndex = el("frame-index");
  const framePlay = el("frame-play");
  const frameRate = el("frame-rate");
  const frameSelect = el("frame-select");
  const frameStart = el("frame-start");
  const frameEnd = el("frame-end");
  const rangeReset = el("frame-range-reset");
  const rangeStatus = el("frame-range-status");
  const modelSelect = el("viewer-model");
  const frameLoop = el("frame-loop");
  const layers = el("display-layers");
  const ribbonColors = el("ribbon-colors");
  const movieMode = el("movie-mode");
  const angle = el("turn-angle");
  const snapshotButtons = document.querySelectorAll("[data-snapshot]");
  const snapshotStatus = el("snapshot-status");
  const coarsePointer = matchMedia("(pointer: coarse)");
  const desktopPointer = matchMedia("(pointer: fine)");
  const motion = matchMedia("(prefers-reduced-motion: reduce)");
  const cameraZ = 150;
  const defaultFit = 0.88;
  const homeZoom = 0.95 / defaultFit;
  const pose = [-0.25, 0.21, 0.215];
  pose.push(Math.sqrt(1 - pose.reduce((sum, value) => sum + value * value, 0)));
  const palette = {
    C: { color: "#52e2d2", radius: 0.275 },
    N: { color: "#82b4ff", radius: 0.29 },
    O: { color: "#ffad59", radius: 0.31 },
    H: { color: "#dcecfa", radius: 0.17 },
  };

  let viewer;
  let activeModel;
  let activeAtoms;
  let initialView;
  let initialSlab;
  let viewScale = 1;
  let fitDistance = 0;
  let detailAxis = 0;
  let magnification = 0;
  let lastViewZ;
  let fitPadding;
  let fitPoints;
  let updatingFit = false;
  let cage;
  let reduced = document.documentElement.classList.contains("display-still");
  let spinning = !motion.matches && !reduced && !canvasViewer;
  let rotationFrame;
  let resumeRotation;
  let payload = null;
  let modelRoles = null;
  let source = null;
  let ribbons;
  let frameIds = [];
  let currentFrame = 0;
  let playRange = null;
  let playTimer;
  let capture;
  let marks = [];
  let undo = [];
  let redo = [];
  let markPage = 0;
  let markIndex;
  let previewAtoms = new Set();
  let previewTimer;
  const segmentChecks = new Map();
  let inEditor = false;
  let loading = true;
  let initialized = false;
  let pendingPreview;
  let savingImage = false;
  let snapshotTimer;
  let expandedView = false;
  let wideView = false;
  let pageMargins;
  let enteringFullscreen = false;
  let fullscreenTrigger = sceneFullscreen;
  let draft = null, viewTools;
  let startingCamera, startingSlab, startingStyle, startingOptics, startingAxis;

  // Results can draw before both the main canvas and the initial file finish.
  // A failed canvas must also settle the request so check() can report it.
  function previewSettled() {
    return initialized && (!loading || !activeModel || !!canvasViewer);
  }

  function cancelPreview(button) {
    if (!button || pendingPreview?.button === button) pendingPreview?.finish(false);
  }

  function waitForPreview(button) {
    cancelPreview();
    if (previewSettled()) return;
    const page = button.ownerDocument;
    const frame = page.defaultView.frameElement;
    const action = button.onclick;
    const label = window.gameLocale?.original(button) ?? button.textContent;
    button.disabled = true;
    button.setAttribute("aria-busy", "true");
    button.textContent = "Loading…";
    return new Promise(resolve => {
      const cancel = () => finish(false);
      function finish(accepted) {
        pendingPreview = null;
        page.defaultView?.removeEventListener("pagehide", cancel);
        button.removeAttribute("aria-busy");
        button.textContent = label;
        if (button.onclick === action) button.disabled = false;
        resolve(accepted && button.isConnected && button.onclick === action &&
          (!frame || (frame.isConnected && !frame.hidden && frame.contentDocument === page)));
      }
      pendingPreview = {button, finish};
      page.defaultView.addEventListener("pagehide", cancel, {once: true});
    });
  }

  function updateSnapshots() {
    for (const button of snapshotButtons) button.disabled = loading || !activeModel || movie.recording || savingImage;
    for (const button of structureButtons) {
      if (button) button.disabled = loading || !activeModel || movie.recording || !!canvasViewer || !window.StructureEditor;
    }
    if (pendingPreview && previewSettled()) pendingPreview.finish(true);
  }

  function setLoading(value) {
    loading = value;
    movie.setLoading(value);
    updateSnapshots();
    updateMarkControls();
  }

  async function downloadImage() {
    if (loading || !activeModel || movie.recording || savingImage) return;
    savingImage = true;
    updateSnapshots();
    clearTimeout(snapshotTimer);
    snapshotStatus.dataset.error = "false";
    snapshotStatus.textContent = "Preparing PNG…";
    try {
      if (!draft && previewButton.ariaPressed === "true") setPreview(false);
      if (viewTools) {
        const ok = await viewTools.download();
        snapshotStatus.textContent = viewTools.message;
        snapshotStatus.dataset.error = String(!ok);
        return;
      }
      const source = host.querySelector("canvas");
      if (!source?.width || !source.height) throw new Error("No view");
      // 3Dmol may composite onto a 2D display canvas from a separate WebGL surface.
      // The displayed canvas is the same source used by the MP4 recorder.
      const image = document.createElement("canvas");
      image.width = source.width;
      image.height = source.height;
      const context = image.getContext("2d", { alpha: false });
      context.fillStyle = "#0c1827";
      context.fillRect(0, 0, image.width, image.height);
      // Copy the rendered pixels before WebGL can clear the drawing buffer.
      viewer.render();
      context.drawImage(source, 0, 0);
      const blob = await new Promise(resolve => image.toBlob(resolve, "image/png"));
      if (!blob?.size) throw new Error("PNG encoding failed");
      const link = document.createElement("a");
      const url = URL.createObjectURL(blob);
      link.href = url;
      link.download = "atomic-view.png";
      setTimeout(() => URL.revokeObjectURL(url), 30000);
      link.click();
      snapshotStatus.textContent = `PNG ready · ${image.width} × ${image.height}`;
    } catch {
      snapshotStatus.dataset.error = "true";
      snapshotStatus.textContent = "Could not capture the 3D view. Check WebGL and try again.";
    } finally {
      savingImage = false;
      updateSnapshots();
      snapshotTimer = setTimeout(() => { snapshotStatus.textContent = ""; }, 5000);
    }
  }
  for (const button of snapshotButtons) button.addEventListener("click", downloadImage);
  updateSnapshots();

  function cameraHint() {
    if (magnification) return magnification+"× · Pan with two fingers";
    return coarsePointer.matches ? "Drag to rotate · Pinch to zoom" : "Drag to rotate · Scroll to zoom · Arrow keys to rotate";
  }
  function updateControls() {
    const live = Boolean(activeModel);
    const locked = !live || movie.recording;
    updateSnapshots();
    updateMarkControls();
    for (const button of [spin, zoomIn, zoomOut, ...axisButtons, ...resetButtons, style, speed, autoSpin, picking,
      angle, el("dynamic-spin"), movieMode, el("mark-color"), layers, ribbonColors]) button.disabled = locked;
    if (draft) for (const control of [spin,autoSpin,speed,angle,el("dynamic-spin"),picking,el("mark-color"),layers,ribbonColors])
      control.disabled = true;
    autoSpin.checked = el("dynamic-spin").checked = live && spinning && !draft;
    updateFrameControls();
    host.inert = movie.recording;
    stage.dataset.mode = live ? "live" : "still";
    if (live) stage.tabIndex = 0;
    else stage.removeAttribute("tabindex");

    spin.dataset.active = String(live && spinning);
    spin.title = spinning ? "Pause rotation" : "Resume rotation";
    spin.setAttribute("aria-label", spin.title);
    window.previewArt.drawIcon(spin.querySelector("canvas"), spinning ? "pause" : "play");
    status.dataset.rotation = live && spinning && !draft ? "moving" : "paused";
    status.lastElementChild.textContent = live ? (spinning && !draft ? "Auto-rotating" : "Rotation paused") : "Static view";
    hint.textContent = !live ? "Interactive viewer unavailable" : movie.recording ? movie.phase
      : picking.checked && pickMode.value === "segment" ? "Click an atom to select its segment"
      : picking.checked ? "Select an atom to toggle its highlight" : cameraHint();
    displayStatus.textContent = live ? "" : "3D controls require WebGL. Showing the static cage.";
    if (draft) showActivity(draft);
    viewTools?.lock(locked);
    syncRotation();
  }

  // Suspend only automatic rotation. The user's spin preference, playback,
  // manual camera controls and the MP4 recorder keep their own state.
  function stopRotationFrame() {
    if (rotationFrame !== undefined) cancelAnimationFrame(rotationFrame);
    rotationFrame = undefined;
  }

  function syncRotation() {
    stopRotationFrame();
    if (viewTools?.orbiting || viewTools?.previewWindow) return;
    if (!activeModel || !spinning || document.hidden || resumeRotation !== undefined || window.StructureEditor?.active) return;
    const axis = {x: 0.17, y: 1, z: 0.09};
    const degrees = Number(speed.value);
    let last = performance.now();
    function turn(now) {
      rotationFrame = requestAnimationFrame(turn);
      // Combine 25 ms steps between paints, without catching up after a pause.
      const steps = Math.floor((now - last) / 25);
      if (steps < 1) return;
      last += steps * 25;
      viewer.rotate(degrees * steps, axis);
      viewTools?.camera.keepVisible();
    }
    // Check the finished desktop or mobile layout once, outside the draw loop.
    rotationFrame = requestAnimationFrame(now => {
      rotationFrame = undefined;
      if (getComputedStyle(scene).visibility === "visible") turn(now);
    });
  }

  const layout = new MutationObserver(syncRotation);
  layout.observe(panel, {attributeFilter: ["data-maximized", "data-fill-window"]});
  // The fallback for full screen also runs inside a replaceable iframe.
  // Only observe its host, never the contents of the embedded document.
  layout.observe(el("workflow-steps"), {subtree: true, attributeFilter: ["data-fill-window"]});
  layout.observe(workspace, {attributeFilter: ["data-panel", "class", "data-viewer-expanded"]});
  window.addEventListener("resize", syncRotation);
  document.addEventListener("fullscreenchange", syncRotation);

  function yieldToScroll() {
    if (rotationFrame === undefined && resumeRotation === undefined) return;
    if (el("workflow-frame")?.hidden) return;
    stopRotationFrame();
    clearTimeout(resumeRotation);
    resumeRotation = setTimeout(() => {
      resumeRotation = undefined;
      syncRotation();
    }, 180);
  }

  // Nested lists and scrollbar drags fire scroll events without a wheel event.
  // Workflow documents need their own listeners across the iframe boundary.
  function watchWorkflowScroll(target) {
    target.addEventListener("wheel", yieldToScroll, {capture: true, passive: true});
    target.addEventListener("scroll", yieldToScroll, {capture: true, passive: true});
  }
  watchWorkflowScroll(panel);

  function setRotation(value) {
    if (value === spinning) return;
    clearTimeout(resumeRotation);
    resumeRotation = undefined;
    spinning = value;
    updateControls();
  }

  const metadataByFrame = new WeakMap();
  function siteMetadata(atoms) {
    if (!metadataByFrame.has(atoms)) {
      const pair = Array.isArray(source), file = pair ? source[currentFrame] : source;
      const io = window.StructureIO;
      let sites;
      try {
        const doc = file ? (file.document ??= io.read(file.text,file.format)) :
          payload && io.read(payload.pdb || payload.cif,payload.pdb ? "pdb" : "cif");
        if (doc) sites = io.sourceSites(doc,pair ? 0 : currentFrame,atoms).matched;
      } catch {
        // An unmappable file can still be displayed. Do not assign its
        // values to unrelated atoms or mistake a parser default for data.
      }
      metadataByFrame.set(atoms,sites || new Map());
    }
    return metadataByFrame.get(atoms);
  }
  function styleModel(model, atoms) {
    if (!viewTools) ribbons?.remove();
    ribbons = null;
    const polymer = atoms.some((atom) => atom.atom === "CA" && !atom.hetflag);
    style.querySelector('[value="cartoon"]').disabled = !polymer;
    if (!polymer && style.value === "cartoon") style.value = "auto";
    const mode = style.value === "auto" ? (polymer && atoms.length > 900 ? "cartoon" : "ball") : style.value;
    const space = document.querySelector(".space");
    const canDrawRibbon = mode === "alternate" && payload && atoms.some(atom => secondary.get(atom));
    if (viewTools) {
      viewTools.state.style = style.value;
      ribbons = viewTools.paint(model,atoms,{data:payload,roles:modelRoles,marks,layers:layers.value,ribbonColors:ribbonColors.value});
    } else if (mode === "alternate") {
      secondary.atomicBackground(viewer, space, true);
      if (canDrawRibbon && layers.value !== "atoms") {
        const { scale, opacity } = secondary.atomicRibbons;
        const palette = ribbonColors.value === "atomic" ? secondary.atomicRibbons.palette : undefined;
        ribbons = secondary.drawRibbons(viewer, model, payload, { scale, opacity, palette, visibleAtoms: atoms });
      }
      secondary.paintAtomicLayer(viewer, { model }, ribbons, new Set(marks));
      if (ribbons && layers.value === "ribbons" && !picking.checked) {
        viewer.setStyle({ model, predicate: atom => ribbons.atoms.has(atom) && !secondary.component(atom) }, {});
      }
    } else {
      space.style.background = "";
      viewer.setViewStyle({});
      viewer.setBackgroundColor(0x070e1b, 0);
      styleAtoms(model, mode);
    }
    const nativePalette = !viewTools || viewTools.colorMode==="default";
    el("ribbon-options").hidden = !canDrawRibbon && !(mode==="alternate" && !nativePalette && viewTools.polymer);
    ribbonColors.hidden = document.querySelector('label[for="ribbon-colors"]').hidden = !nativePalette;
    el("atomic-legend").hidden = !ribbons || mode !== "alternate" || !nativePalette;
    fitPadding = viewTools ? viewTools.displayRadius() : ribbons || mode === "cartoon" || mode === "space" ? 3.5 : 0.7;
    el("atomic-legend").dataset.palette = ribbonColors.value;
    model.setClickable({}, picking.checked, pickMark);
    if (marks.length) {
      const highlighted = new Set(marks);
      model.setStyle({ predicate: atom => highlighted.has(atom) },
        { sphere: { color: el("mark-color").value, radius: 0.62 } }, true);
    }
    if (inEditor && !movie.recording && previewButton.ariaPressed === "true") {
      model.setStyle({ predicate: atom => previewAtoms.has(atom) },
        { sphere: { color: "#56d7ff", radius: 0.58 } }, true);
    }
    const option = style.querySelector(`[value="${mode}"]`);
    const display = window.gameLocale?.original(option) ?? option.textContent;
    el("specimen-detail").textContent = `${atoms.length.toLocaleString()} atoms · ${display}`;
  }

  function styleAtoms(model, mode) {
    if (mode === "cartoon") {
      model.setStyle({}, { cartoon: { color: "#68ded1" } });
      model.setStyle({ hetflag: true }, { stick: { radius: 0.12 } }, true);
    } else if (mode === "space" || mode === "line") {
      const shape = mode === "space" ? "sphere" : "line";
      model.setStyle({}, { [shape]: {} });
      for (const [elem, { color }] of Object.entries(palette)) {
        model.setStyle({ elem }, { [shape]: { color } });
      }
    } else {
      model.setStyle({}, { sphere: { scale: 0.21 }, stick: { radius: 0.078 } });
      for (const [elem, sphere] of Object.entries(palette)) {
        model.setStyle({ elem }, { sphere, stick: { radius: 0.078, colorscheme: { prop: "elem", map: { [elem]: sphere.color } } } });
      }
    }
  }

  function validAtoms(model) {
    const atoms = model.selectedAtoms({});
    if (!atoms.length || !atoms.every(({ x, y, z }) => Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z))) {
      throw new Error("The file does not contain readable atomic coordinates.");
    }
    return atoms;
  }

  function scaleView(view, ratio) {
    if (ratio === 1) return view;
    const scaled = [...view];
    scaled[3] = cameraZ - (cameraZ - view[3]) / ratio;
    return scaled;
  }

  function updateZoomLimits() {
    const distance = cameraZ - initialView[3];
    // setZoomLimits redraws the entire scene. During rotation syncZoom
    // enforces the moving boundaries with a single camera update instead.
    if (fitDistance || detailAxis) viewer.setZoomLimits(1, Number.MAX_VALUE);
    else viewer.setZoomLimits(Math.max(5, distance * 0.4) / viewScale, distance * 3 / viewScale);
  }

  function measureFitPoints() {
    const count = activeAtoms.reduce((n, atom) => n + (atom.symmetries?.length || 0), activeAtoms.length);
    const points = new Float64Array(3 * count);
    let i = 0;
    const include = ({x, y, z}) => {
      points[i++] = x + initialView[0];
      points[i++] = y + initialView[1];
      points[i++] = z + initialView[2];
    };
    for (const atom of activeAtoms) {
      include(atom);
      atom.symmetries?.forEach(include);
    }
    return i === points.length ? points : points.subarray(0, i);
  }

  function viewportFitDistance(view, circular = false) {
    const width = host.clientWidth;
    const height = host.clientHeight;
    if (!width || !height) return 0;

    const { Matrix4, Quaternion } = window.$3Dmol;
    const points = fitPoints ??= measureFitPoints();
    const rotation = new Matrix4().setRotationFromQuaternion(new Quaternion(...view.slice(4))).elements;
    // 3Dmol uses a vertical 20° field of view. The full canvas remains
    // the basis for projection even if only part of it is free.
    const halfFov = Math.tan(Math.PI / 18);
    const vertical = halfFov * Math.min(.94, (pageMargins?.height || height) / height);
    const horizontal = halfFov * Math.min(width * .94, pageMargins?.width || width) / height;
    const radial = circular ? 2 * halfFov * window.previewArt.reticleRadius(width, height) / height : 0;
    const ortho = viewTools?.state.projection === "orthographic";
    const paddingX = fitPadding * Math.hypot(ortho ? 0 : 1, 1 / horizontal);
    const paddingY = fitPadding * Math.hypot(ortho ? 0 : 1, 1 / vertical);
    const dx = view[0] - initialView[0];
    const dy = view[1] - initialView[1];
    const dz = view[2] - initialView[2];

    // For camera distance d, every atom must satisfy |x| <= (d - z) * tan(FOV/2).
    // Bound both axes and pad for spheres and ribbons so rotating cannot cut them.
    let distance = 5;
    for (let i = 0; i < points.length; i += 3) {
      const x = points[i] + dx;
      const y = points[i + 1] + dy;
      const z = points[i + 2] + dz;
      const px = x * rotation[0] + y * rotation[4] + z * rotation[8];
      const py = x * rotation[1] + y * rotation[5] + z * rotation[9];
      const pz = ortho ? 0 : x * rotation[2] + y * rotation[6] + z * rotation[10];
      // The outer ring is circular. A diagonal can cross it well before the
      // canvas edge. Use projected atom positions, reserving padding for the viewport.
      if (circular) {
        distance = Math.max(distance, pz + Math.sqrt(px * px + py * py) / radial);
        continue;
      }
      distance = Math.max(distance, pz + Math.abs(px) / horizontal + paddingX,
        pz + Math.abs(py) / vertical + paddingY);
    }
    return distance;
  }

  function inHomeView() {
    return !expandedView && !home.hidden && !homeMenu.hidden && Boolean(home.closest("#workspace-panel"));
  }

  // The first step still expands the drawing at the outer ring. Once
  // enlarged, a deliberate zoom or two-finger pan releases the fit lock.
  function prepareZoom(factor,pinch) {
    if (draft || wideView || expandedView) return factor;
    // Recalled bookmarks and a returning editor can bring a magnified
    // lens into the dock. Zoom out through the lens before fitting again.
    if (detailAxis) {
      if (factor>1) setWideView(true);
      return factor;
    }
    const oldScale = host.clientHeight/viewer.getPerceivedDistance();
    viewer.zoom(factor);
    // The first button tap that opens page view is still a whole view.
    // A pinch can continue across that transition without losing its span.
    if (!wideView || !pinch) return 0;
    const newScale = host.clientHeight/viewer.getPerceivedDistance();
    return factor*oldScale/newScale;
  }

  function detailZoom(ratio,axis) {
    if (draft) return;
    const changeLimits = !fitDistance && !!axis!==!!detailAxis;
    detailAxis = axis;
    setDetailHint(ratio);
    if (changeLimits && initialView) updateZoomLimits();
  }

  function setDetailHint(ratio) {
    // The camera reports scale relative to fit, including the narrow lens.
    // Limit text changes while the fingers are moving.
    const next = ratio>1.32 ? Math.round(10*ratio)/10 : 0;
    if (next===magnification) return;
    magnification = next;
    workspace.toggleAttribute("data-viewer-detail",!!next);
    if (activeModel && !draft && !movie.recording && !picking.checked) hint.textContent = cameraHint();
  }

  function clearDetail() {
    detailAxis = 0;
    setDetailHint(1);
  }

  function changeZoom(factor) {
    if (viewTools) viewTools.camera.zoom(factor);
    else viewer.zoom(factor);
  }

  function syncZoom(pose = viewer?.getView()) {
    if (!initialView || updatingFit || draft) return;
    if (detailAxis) {
      const axis = window.StructureView.shortAxis(host.clientWidth,host.clientHeight);
      if (!axis || axis===detailAxis) return;
      const view = viewTools.camera.reframe(pose,cameraZ-pose[3],detailAxis,axis);
      detailAxis = axis;
      viewer.setView(view);
      return;
    }
    const isHome = inHomeView();
    const desktopHome = isHome && desktopPointer.matches;
    const zoomLimit = wideView || expandedView || desktopHome ? viewportFitDistance(pose) : 0;
    const distance = cameraZ - initialView[3];
    // Fit the actual projected bounds on desktop. Preserve the user's
    // zoom ratio on panel transitions and leave the Home reticle untouched.
    const dockFit = !isHome && !zoomLimit && desktopPointer.matches && viewTools ? viewportFitDistance(initialView) : 0;
    const dockedScale = isHome ? homeZoom : dockFit ? Math.min(1.65,distance/(dockFit*1.11)) : 1;
    // Give the touch viewer a closer starting view when the structure fits the reticle.
    const touchFit = coarsePointer.matches && !zoomLimit ? viewportFitDistance(initialView, true) : 0;
    const scale = zoomLimit ? distance / (zoomLimit * 1.12) : touchFit
      ? Math.min(1.12, Math.max(dockedScale, distance / (touchFit * 1.12))) : dockedScale;
    const far = 3 * distance / scale;
    const needsClamp = zoomLimit && (pose[3] > cameraZ - zoomLimit || pose[3] < cameraZ - far);
    if (!needsClamp && scale === viewScale && zoomLimit === fitDistance) return;
    // Keep the user's rotation, pan and relative zoom when switching views.
    const view = scaleView(pose, scale / viewScale);
    if (zoomLimit) view[3] = Math.max(cameraZ - far, Math.min(view[3], cameraZ - zoomLimit));
    const changeLimits = !zoomLimit || !fitDistance;
    fitDistance = zoomLimit;
    viewScale = scale;
    updatingFit = true;
    try {
      if (changeLimits) updateZoomLimits();
      viewer.setView(view);
    } finally {
      updatingFit = false;
    }
  }

  function showModel(model, name, data = null, file = null, roles = null) {
    const atoms = validAtoms(model);
    clearDetail();
    stopPlayback();
    movie.cancel();
    viewTools?.clear();
    payload = data;
    modelRoles = roles;
    source = file;
    currentFrame = 0;
    angle.value = 0;
    el("angle-label").value = "0°";
    frameIds = data ? secondary.modelIds(data) : Array.from({ length: model.getNumFrames() }, (_, i) => i + 1);
    el("viewer-models").hidden = el("frame-browser").hidden = frameIds.length < 2;
    const choices = document.createDocumentFragment();
    frameIds.forEach((id, i) => choices.append(new Option(data ? "Model " + id : "Frame " + (i + 1), i)));
    modelSelect.replaceChildren(choices.cloneNode(true));
    frameSelect.replaceChildren(choices);
    frameIndex.max = Math.max(0, frameIds.length - 1);
    movieMode.querySelector('[value="frames"]').disabled = frameIds.length < 2;
    movieMode.value = "turn";
    resetFrameRange();
    updateFrames();
    resetMarks();
    styleModel(model, atoms);
    initialView = undefined;
    fitPoints = undefined;
    if (activeModel) viewer.removeModel(activeModel);
    activeModel = model;
    activeAtoms = atoms;
    viewer.setZoomLimits(0, Number.MAX_VALUE);
    if (viewTools) viewTools.zoomTo();
    else viewer.zoomTo();
    initialSlab = viewer.getSlab();
    if (viewTools) { viewTools.slab = null; viewTools.fitSlab(); }
    // Fit the rendered spheres and ribbons with space for the initial rotation.
    viewer.zoom(defaultFit);
    const view = viewer.getView();
    initialView = [...view.slice(0, 4), ...pose];
    lastViewZ = initialView[3];
    fitDistance = 0;
    viewScale = 1;
    viewer.setView(initialView);
    updateZoomLimits();
    syncZoom();
    viewer.render();

    for (const label of document.querySelectorAll("#viewer-caption, #specimen-title, .active-file")) {
      label.translate = !data && name === "Synthetic atomic cage";
      label.textContent = name;
    }
    updateControls();
  }

  function repaint() {
    clearTimeout(previewTimer);
    if (draft) return draft.canvas?.draw();
    styleModel(activeModel, activeAtoms);
    viewer.render();
  }

  function setPreview(active, redraw = true) {
    clearTimeout(previewTimer);
    previewButton.ariaPressed = String(active);
    previewButton.textContent = active ? "Hide preview" : "Preview in 3D";
    if (redraw && activeModel) repaint();
  }
  previewButton.onclick = () => setPreview(previewButton.ariaPressed !== "true");

  // Index on entry to Manual Edits, never during normal playback or capture.
  function updateMarkControls() {
    const locked = !activeModel || loading || movie.recording || !inEditor || !!draft;
    batch.disabled = pickMode.disabled = locked;
    el("undo-mark").disabled = locked || !undo.length;
    el("redo-mark").disabled = locked || !redo.length;
    el("clear-marks").disabled = locked || !marks.length;
    el("marks").inert = locked;
    if (!locked && !markIndex) prepareSegments();
  }

  function resetMarks() {
    marks = [];
    undo = [];
    redo = [];
    setPreview(false, false);
    markIndex = null;
    segmentChecks.clear();
    previewAtoms.clear();
    el("mark-options").replaceChildren();
    listMarks();
  }

  function prepareRules() {
    const table = el("mark-rules");
    ruleControls.clear();
    table.querySelectorAll("label, input, select").forEach(node => node.remove());
    for (const kind of kinds) {
      const code = kind.value;
      const field = (key, description) => {
        const input = document.createElement(key === "element" ? "select" : "input");
        input.id = "mark-" + code + "-" + key;
        input.disabled = kind.disabled;
        input.setAttribute("aria-label", segmentNames[code] + " " + description);
        if (key !== "element") {
          input.type = "number";
          input.min = input.step = "1";
          input.placeholder = key === "groups" ? "All" : "Auto";
        } else {
          input.append(new Option("Auto", ""), new Option("All", "*"));
          for (const opt of el("mark-element").options) if (opt.value) input.append(opt.cloneNode(true));
        }
        input.addEventListener("input", () => {
          if (input.value && !kind.checked && !kind.indeterminate) checkKind(kind, true);
        });
        return input;
      };
      const label = document.createElement("label");
      label.textContent = {H: "Helix", E: "Sheet", C: "Coil"}[code];
      const groups = field("groups", "segment limit");
      const limit = field("limit", "atoms per segment");
      const element = field("element", "element");
      label.htmlFor = groups.id;
      table.append(label, groups, limit, element);
      ruleControls.set(code, {groups, limit, element});
    }
  }

  function checkKind(kind, checked) {
    for (const [segment, check] of segmentChecks) if (segment.code === kind.value) check.checked = checked;
  }

  function clearRules() {
    for (const {groups, limit, element} of ruleControls.values()) groups.value = limit.value = element.value = "";
  }

  function prepareSegments() {
    const atoms = activeAtoms;
    markIndex = buildMarkGroups(atoms, source ? null : payload, secondary);
    const {segments, byAtom} = markIndex;
    const populate = (id, values) => {
      const select = el(id);
      const options = [...new Set(values.filter(Boolean))].sort().map(value =>
        new Option(secondary.displayId(value), value));
      select.replaceChildren(select.options[0], ...options);
    };
    populate("mark-element", atoms.map(elementOf));
    populate("mark-chain", [...byAtom.values()].map(info => info.chain));
    const options = document.createDocumentFragment();
    for (const segment of segments) {
      const label = document.createElement("label");
      label.className = "mark-check";
      const checkbox = document.createElement("input");
      checkbox.type = "checkbox";
      const {code, chain} = segment;
      const start = residueLabel(byAtom.get(segment.atoms[0]).residue);
      const end = residueLabel(byAtom.get(segment.atoms.at(-1)).residue);
      const range = start === end ? start : start + "–" + end;
      const name = [segmentNames[code], chain, range].filter(Boolean).map(secondary.displayId).join(" · ");
      label.dataset.count = segment.atoms.length === 1 ? "1 atom" : segment.atoms.length.toLocaleString() + " atoms";
      label.append(checkbox, name);
      options.append(label);
      segmentChecks.set(segment, checkbox);
    }
    el("mark-options").replaceChildren(options);
    for (const kind of kinds) {
      const count = segments.filter(s => s.code === kind.value).length;
      kind.disabled = !count;
      kind.dataset.total = count;
      kind.nextElementSibling.textContent = count.toLocaleString();
    }
    whole.disabled = pickMode.options[1].disabled = !segments.length;
    if (!segments.length) pickMode.value = "atom";
    el("mark-unassigned").hidden = Boolean(segments.length);
    prepareRules();
    resetBatch();
  }

  function resetBatch() {
    if (previewButton.ariaPressed === "true") setPreview(false);
    clearRules();
    for (const check of segmentChecks.values()) check.checked = false;
    whole.checked = whole.disabled;
    for (const id of ["mark-element", "mark-chain", "mark-limit", "mark-first", "mark-last", "mark-names"]) {
      el(id).value = "";
    }
    previewBatch();
  }

  function previewBatch() {
    if (!markIndex) return;
    const selected = new Set();
    const counts = {H: 0, E: 0, C: 0};
    for (const [segment, checkbox] of segmentChecks) {
      if (!checkbox.checked) continue;
      selected.add(segment);
      counts[segment.code]++;
    }
    for (const kind of kinds) {
      const count = counts[kind.value];
      kind.checked = count > 0 && count === Number(kind.dataset.total);
      kind.indeterminate = count > 0 && !kind.checked;
    }
    el("mark-kinds").hidden = el("mark-segments").hidden = el("mark-custom").hidden = whole.checked;
    el("mark-limit-label").textContent = whole.checked ? "Atom count" : "Atoms per segment";
    const numeric = ["mark-limit", "mark-first", "mark-last"].map(el);
    const [limit, first, last] = numeric.map(input => input.value === "" ? null : input.valueAsNumber);
    const rules = {};
    let customized = 0;
    if (!whole.checked) {
      for (const [code, controls] of ruleControls) {
        const {groups, limit: amount, element} = controls;
        if (!counts[code]) continue;
        numeric.push(groups, amount);
        if (groups.value || amount.value || element.value) customized++;
        rules[code] = {
          maxGroups: groups.value ? groups.valueAsNumber : null,
          limit: amount.value ? amount.valueAsNumber : null,
          element: element.value === "*" ? "" : element.value || null,
        };
      }
    }
    el("mark-custom-count").textContent = customized ? " · " + customized + " active" : "";
    el("mark-limit-help").hidden = whole.checked || (limit === null && !Object.values(rules).some(rule => rule.limit));
    const names = new Set(el("mark-names").value.toUpperCase().split(/[\s,]+/).filter(Boolean));
    let error = "";
    if (numeric.some(input => !input.validity.valid || (input.value && !Number.isSafeInteger(input.valueAsNumber)))) {
      error = "Use whole numbers. Group and atom counts must be positive.";
    } else if (first !== null && last !== null && first > last) {
      error = "First residue must be at or before the last residue.";
    } else if (!names.size && el("mark-names").value.trim()) {
      error = "Enter atom names separated by commas.";
    }
    const empty = !whole.checked && !selected.size;
    const result = error || empty ? {atoms: new Set(), counts: [0, 0, 0, 0]} :
      selectMarks(markIndex, selected, {whole: whole.checked, limit, first, last, names, rules,
        element: el("mark-element").value, chain: el("mark-chain").value});
    previewAtoms = result.atoms;
    const matched = result.counts[0];
    const limited = !whole.checked && !error && matched < selected.size;
    el("mark-chosen").textContent = limited
      ? "(" + matched + " of " + selected.size + " checked)" : "(" + selected.size + ")";
    for (const kind of kinds) {
      const total = kind.dataset.total;
      const included = result.included?.[kind.value] || 0;
      const showMatches = counts[kind.value] && !whole.checked && !error;
      kind.nextElementSibling.textContent = showMatches ? included + " / " + total : total;
      kind.nextElementSibling.title = showMatches ? "Matching / available segments" : "Available segments";
    }
    for (const [segment, check] of segmentChecks) {
      const total = segment.atoms.length.toLocaleString();
      const text = check.checked && !whole.checked && !error
        ? (result.perSegment?.get(segment) || 0).toLocaleString() + " / " + total
        : total + (segment.atoms.length === 1 ? " atom" : " atoms");
      if (check.parentElement.dataset.count !== text) check.parentElement.dataset.count = text;
    }
    const message = el("mark-preview");
    message.dataset.error = String(Boolean(error || (!empty && !previewAtoms.size)));
    message.textContent = error || (empty ? "Choose one or more groups above." :
      previewAtoms.size.toLocaleString() + (previewAtoms.size === 1 ? " atom selected" : " atoms selected") +
        (result.skipped ? (whole.checked ? " · too few matches" : " · " + result.skipped + " too small") : ""));
    ["segment", "residue", "chain", "element"].forEach((key, i) => {
      el("mark-" + key + "-count").textContent = result.counts[i].toLocaleString();
    });
    updateBatchButtons();
    if (previewButton.ariaPressed === "true") {
      if (previewButton.disabled) setPreview(false);
      else {
        clearTimeout(previewTimer);
        previewTimer = setTimeout(repaint, 90);
      }
    }
  }

  function updateBatchButtons() {
    const overlap = marks.reduce((n, atom) => n + Number(previewAtoms.has(atom)), 0);
    previewButton.disabled = !previewAtoms.size;
    el("mark-overlap").textContent = previewAtoms.size
      ? (previewAtoms.size - overlap).toLocaleString() + " new · " + overlap.toLocaleString() + " marked" : "";
    el("mark-add").disabled = overlap === previewAtoms.size;
    el("mark-remove").disabled = !overlap;
  }

  batch.addEventListener("input", event => {
    const kind = event.target;
    if (kinds.includes(kind)) checkKind(kind, kind.checked);
    previewBatch();
  });
  el("mark-defaults").onclick = () => { clearRules(); previewBatch(); };
  el("mark-reset").onclick = resetBatch;
  el("mark-add").onclick = () => changeMarks([...new Set([...marks, ...previewAtoms])]);
  el("mark-remove").onclick = () => changeMarks(marks.filter(atom => !previewAtoms.has(atom)));
  pickMode.onchange = () => {
    picking.checked = true;
    if (pickMode.value === "segment") {
      whole.checked = false;
      previewBatch();
    }
    refreshPicking();
  };

  function pickMark(atom) {
    if (!inEditor || loading || movie.recording || !picking.checked) return;
    if (pickMode.value === "atom") return toggleMark(atom);
    const check = segmentChecks.get(markIndex?.byAtom.get(atom)?.segment);
    if (!check) {
      hint.textContent = "No segment label on this atom. Try Toggle atom.";
      return;
    }
    whole.checked = false;
    check.checked = !check.checked;
    previewBatch();
    const segmentName = window.gameLocale?.original(check.parentElement) ?? check.parentElement.textContent;
    hint.textContent = segmentName + (check.checked ? " selected" : " deselected");
    if (!previewButton.disabled && previewButton.ariaPressed !== "true") setPreview(true);
  }

  function listMarks() {
    el("mark-status").textContent = marks.length ? marks.length + " marked · select a row to remove it" : "No atoms marked.";
    updateBatchButtons();
    const pages = Math.ceil(marks.length / markPageSize);
    markPage = Math.max(0, Math.min(markPage, pages - 1));
    el("mark-pages").hidden = pages <= 1;
    el("mark-prev").disabled = !markPage;
    el("mark-next").disabled = markPage >= pages - 1;
    el("mark-page").textContent = (markPage + 1) + " / " + pages;
    const start = markPage * markPageSize;
    el("marks").replaceChildren(...marks.slice(start, start + markPageSize).map(atom => {
      const control = document.createElement("button");
      control.type = "button";
      control.className = "result-button";
      const {chain, residue} = markIndex.byAtom.get(atom);
      const name = [chain, atom.resn, residue && residueLabel(residue), atom.atom || atom.elem].filter(Boolean).join(" ");
      control.textContent = (atom.index + 1) + " · " + secondary.displayId(name) + " ×";
      control.onclick = () => toggleMark(atom);
      return control;
    }));
  }
  el("mark-prev").onclick = () => { markPage--; listMarks(); el("marks").scrollTop = 0; };
  el("mark-next").onclick = () => { markPage++; listMarks(); el("marks").scrollTop = 0; };

  function changeMarks(next, remember = true) {
    if (batch.disabled) return;
    setPreview(false, false);
    if (remember) {
      undo.push(marks);
      if (undo.length > 64) undo.shift();
      redo = [];
    }
    marks = next;
    listMarks();
    updateMarkControls();
    repaint();
  }
  function toggleMark(atom) {
    if (!inEditor || movie.recording) return;
    changeMarks(marks.includes(atom) ? marks.filter(mark => mark !== atom) : [...marks, atom]);
  }
  function editing(active) {
    if (draft) return;
    if (active === inEditor) return;
    if (!active) setPreview(false, false);
    inEditor = active;
    picking.checked = active && !movie.recording;
    refreshPicking();
  }
  function refreshPicking() {
    if (!activeModel || movie.recording) return;
    if (picking.checked) {
      stopPlayback();
      spinning = false;
      if (["line", "cartoon", "auto"].includes(style.value)) style.value = "alternate";
    }
    repaint();
    updateControls();
  }
  picking.onchange = refreshPicking;
  el("mark-color").onchange = repaint;
  el("clear-marks").onclick = () => changeMarks([]);
  function stepHistory(from, to) {
    if (!from.length || batch.disabled) return;
    to.push(marks);
    changeMarks(from.pop(), false);
  }
  el("undo-mark").onclick = () => stepHistory(undo, redo);
  el("redo-mark").onclick = () => stepHistory(redo, undo);

  function updateFrameControls() {
    const locked = !activeModel || movie.recording || !!draft || frameIds.length < 2;
    for (const control of [frameIndex, frameRate, frameLoop, frameSelect, modelSelect, frameStart, frameEnd]) {
      control.disabled = locked;
    }
    rangeReset.disabled = locked || playRange?.count === frameIds.length;
    framePlay.disabled = el("frame-prev").disabled = el("frame-next").disabled = locked || !playRange;
  }
  function resetFrameRange() {
    frameStart.min = frameEnd.min = 1;
    frameStart.max = frameEnd.max = Math.max(1, frameIds.length);
    frameStart.value = 1;
    frameEnd.value = Math.max(1, frameIds.length);
    applyFrameRange();
  }
  function applyFrameRange() {
    stopPlayback();
    // Endpoints are one-based positions in file order, independent of the
    // model identifiers in a coordinate file. The viewer uses zero-based indices.
    const start = frameStart.valueAsNumber;
    const end = frameEnd.valueAsNumber;
    const multiple = frameIds.length > 1;
    const valid = n => Number.isInteger(n) && n >= 1 && n <= frameIds.length;
    const ordered = end > start;
    const error = !multiple ? "" : !valid(start) || !valid(end)
      ? "Enter whole frame numbers from 1 to " + frameIds.length + "."
      : !ordered ? "The end frame must follow the start frame." : "";
    frameStart.setAttribute("aria-invalid", String(multiple && !valid(start)));
    frameEnd.setAttribute("aria-invalid", String(multiple && (!valid(end) || (valid(start) && !ordered))));
    playRange = multiple && !error ? {first: start - 1, last: end - 1, count: end - start + 1} : null;
    rangeStatus.dataset.error = String(Boolean(error));
    rangeStatus.textContent = playRange ? "Forward · " + start + " → " + end + " · " + playRange.count + " saved frames" : error;
    if (playRange && (currentFrame < playRange.first || currentFrame > playRange.last)) showFrame(playRange.first);
    updateFrameControls();
    movie.refresh();
  }
  for (const field of [frameStart, frameEnd]) {
    field.oninput = field.onchange = applyFrameRange;
  }
  rangeReset.onclick = resetFrameRange;

  function updateFrames() {
    frameIndex.value = currentFrame;
    modelSelect.selectedIndex = frameSelect.selectedIndex = currentFrame;
    el("frame-status").textContent = frameIds.length > 1
      ? "Frame " + (currentFrame + 1) + " of " + frameIds.length
      : "Single model · Open a multi-model file to play frames.";
  }
  function stopPlayback() {
    clearTimeout(playTimer);
    playTimer = null;
    framePlay.textContent = "Play frames";
  }
  function frameAt(index) {
    if (currentFrame === index) return;
    const pose = viewer.getView();
    if (payload) {
      const next = secondary.addModel(viewer, payload, frameIds[index], {});
      try { activeAtoms = validAtoms(next); } catch (error) { viewer.removeModel(next); throw error; }
      viewer.removeModel(activeModel);
      activeModel = next;
    } else {
      // 3Dmol changes in-memory frames synchronously. No trajectory URL is supplied.
      activeModel.setFrame(index);
      try { activeAtoms = validAtoms(activeModel); } catch (error) { activeModel.setFrame(currentFrame); throw error; }
    }
    resetMarks();
    currentFrame = index;
    updateMarkControls();
    fitPoints = undefined;
    updateFrames();
    repaint();
    viewer.setView(pose);
  }
  function showFrame(index) {
    if (draft) { updateFrames(); return false; }
    try {
      frameAt(index);
      return true;
    } catch {
      stopPlayback();
      updateFrames();
      el("frame-status").textContent = "This frame could not be displayed.";
      return false;
    }
  }
  function seek(index) {
    stopPlayback();
    if (index >= 0 && index < frameIds.length) showFrame(index);
  }
  // The scrubber and model menus can inspect the whole file. Stepping or
  // resuming outside the playback interval re-enters at the nearest loop edge.
  function nextFrame(step) {
    const {first, last} = playRange;
    const next = currentFrame + step;
    return next >= first && next <= last ? next : step > 0 ? first : last;
  }
  frameIndex.oninput = () => seek(Number(frameIndex.value));
  for (const control of [frameSelect, modelSelect]) control.onchange = () => seek(control.selectedIndex);
  el("frame-prev").onclick = () => seek(nextFrame(-1));
  el("frame-next").onclick = () => seek(nextFrame(1));
  const fps = () => Math.max(1, Math.min(60, Math.round(frameRate.valueAsNumber || 4)));
  frameRate.onchange = () => { frameRate.value = fps(); };
  framePlay.onclick = () => {
    if (playTimer) return stopPlayback();
    framePlay.textContent = "Pause frames";
    const atEnd = () => !frameLoop.checked && currentFrame === playRange.last;
    function advance(first = false) {
      // Only an explicit Play can restart from the end after Repeat is turned off.
      if (!first && atEnd()) return stopPlayback();
      if (!showFrame(nextFrame(1))) return;
      if (atEnd()) return stopPlayback();
      playTimer = setTimeout(advance, 1000 / fps());
    }
    advance(true);
  };
  angle.oninput = () => {
    el("angle-label").value = angle.value + "°";
    setRotation(false);
    lastViewZ = initialView[3];
    viewer.setView(initialView);
    viewer.rotate(Number(angle.value), "y");
  };
  el("dynamic-spin").onchange = event => setRotation(event.target.checked);

  function connectRecorder() {
    // Reuse a single square render surface. Fitting each file here leaves the
    // open model, its frame range, camera and annotations untouched.
    let studio, studioTools;
    movie.connect({
      describe(text) { hint.textContent = text; },
      get canvas() { return host.querySelector("canvas"); },
      get canRecord() { return !draft && (movieMode.value !== "frames" || Boolean(playRange)); },
      get frameCount() { return movieMode.value === "frames" && playRange ? playRange.count : 0; },
      get highResolution() { return Boolean(viewTools); },
      get smoothing() {
        const samples = viewTools?.material.samples;
        return !!samples && !samples.failed;
      },
      backdrop(context,size) { return viewTools?.backgroundPaint(context,size,size); },
      begin(size,smooth) {
        if (!activeModel) return false;
        if (previewButton.ariaPressed === "true") setPreview(false);
        stopPlayback();
        const range = movieMode.value === "frames" ? playRange : null;
        capture = {view:viewer.getView(),spinning,frame:currentFrame,range,size,smooth,style:style.value};
        spinning = false;
        updateControls();
      },
      generation(text, format, size) {
        if (!studio) {
          // A separate stage keeps its lighting and background off the page.
          const holder = document.createElement("div");
          const side = viewTools ? Math.ceil(720/Math.max(2,devicePixelRatio)) : size;
          holder.style.cssText = `position:fixed;left:0;top:0;visibility:hidden;pointer-events:none;width:${side}px;height:${side}px`;
          const surface = document.createElement("div");
          surface.style.cssText = "width:100%;height:100%;position:relative";
          holder.append(surface);
          document.body.append(holder);
          studio = createMolViewer(window.$3Dmol, surface, {
            nomouse: true, backgroundAlpha: 0, antialias: true, disableFog: true,
          },!!viewTools);
          if (viewTools) studioTools = new window.StructureView(studio,surface);
        }
        if (studioTools && !capture.studio) {
          capture.studio = true;
          Object.assign(studioTools.state,viewTools.state,{style:"auto"});
          studioTools.lighting();
        }
        studio.removeAllModels();
        const model = studio.addModelsAsFrames(text, format);
        if (model.getNumFrames() !== 1) throw new Error("Expected a single model.");
        const atoms = validAtoms(model);
        const polymer = atoms.some(atom => atom.atom === "CA" && !atom.hetflag);
        styleAtoms(model, polymer && atoms.length > 900 ? "cartoon" : "ball");
        if (studioTools) studioTools.zoomTo();
        else studio.zoomTo();
        studio.zoom(defaultFit);
        studio.setView([...studio.getView().slice(0, 4), ...capture.view.slice(4)]);
        studio.render();
        return studioTools ? studioTools.movieFrame(size,capture.smooth) : studio.getCanvas();
      },
      async turn(delta, offset) {
        const clip = capture;
        if (capture.range) {
          const index = capture.range.first + offset;
          // A held pose must also be drawn on the current WebGL buffer.
          if (index === currentFrame) viewer.render();
          else frameAt(index);
        } else {
          // rotate() redraws the displayed canvas immediately.
          viewer.rotate(delta, "y");
        }
        const ready = viewTools?.surface.wait();
        if (ready && !await ready) throw Error("Movie surface interrupted");
        if (capture!==clip) return;
        if (viewTools && style.value!==clip.style) throw Error("Movie style unavailable");
        return viewTools?.movieFrame(clip.size,clip.smooth) || this.canvas;
      },
      end() {
        if (capture.studio) studioTools.finishMovie();
        studio?.removeAllModels();
        viewTools?.finishMovie();
        showFrame(capture.frame);
        viewer.setView(capture.view);
        spinning = capture.spinning;
        capture = null;
        updateControls();
      },
    });
  }

  let drawnRotation, drawnDensity;
  function drawCompass(rotation,force=false) {
    if (axes.parentElement.hidden) return;
    if (!force && drawnRotation && drawnDensity===devicePixelRatio && rotation.every((n,i)=>n===drawnRotation[i])) return;
    drawnRotation = rotation.slice();
    drawnDensity = devicePixelRatio;
    window.previewArt.drawAxes(axes,rotation,axisButtons);
    for (const button of axisButtons) {
      const axis = button.dataset.viewAxis;
      const {current,reverse} = window.previewArt.axisView(axis,rotation);
      const facing = current ? (reverse ? "+" : "−") : "";
      if (button.dataset.facing===facing) continue;
      button.dataset.facing = facing;
      if (current) button.setAttribute("aria-current","true");
      else button.removeAttribute("aria-current");
      button.title = current ? "Switch from "+facing+axis+" to "+(reverse ? "−" : "+")+axis : "View from +"+axis;
      button.setAttribute("aria-label",button.title);
    }
  }
  function layoutCompass() {
    drawCompass(viewer?.getView().slice(4) || pose,true);
  }
  const compassResize = new ResizeObserver(layoutCompass);
  compassResize.observe(axes);
  if (axisButtons.length) compassResize.observe(axisButtons[0]);
  for (const button of axisButtons) {
    button.addEventListener("pointerdown",()=>setRotation(false));
    button.addEventListener("click",()=>{
      if (!activeModel || movie.recording || draft?.canvas?.drag || viewTools?.exporting) return;
      setRotation(false);
      const view = viewer.getView();
      const {pose} = window.previewArt.axisView(button.dataset.viewAxis,view.slice(4));
      const base = viewTools?.framingBase();
      view.splice(4,4,...pose);
      viewTools?.camera.constrain(view);
      viewer.setView(view);
      if (base && !wideView && !expandedView) viewTools.keepFramed(base);
    });
  }

  async function initialize() {
    drawCompass(pose);
    try {
      if (!window.$3Dmol) return false;
      // Let the rest of the UI start while the initial viewer asset loads.
      const reply = await fetch("assets/cage.json");
      if (!reply.ok) return false;
      cage = await reply.json();
      viewer = createMolViewer(window.$3Dmol, host, { backgroundAlpha: 0, antialias: true, disableFog: true }, true);
      if (!canvasViewer && window.StructureView) {
        viewTools = new window.StructureView(viewer,host,{redraw:repaint,select:style,background:document.querySelector(".space"),
          picking:()=>picking.checked,pause:()=>setRotation(false),siteMetadata,prepareZoom,detailZoom,
          suspend:()=>{
            const playing = !!playTimer, model = activeModel;
            stopRotationFrame();
            stopPlayback();
            return ()=>{
              syncRotation();
              if (playing && model===activeModel && !playTimer && !document.hidden)
                playTimer = setTimeout(()=>{ playTimer = null; framePlay.onclick(); },1000/fps());
            };
          }});
        viewTools.controls(el("view-controls"));
        // A fullscreen or page-wide canvas extends behind the header.
        // Keep the key beside the buttons where it fits, or below the row.
        const header = scene.querySelector(".scene-header");
        const controls = header.querySelector(".orbit-controls");
        const legend = viewTools.keyBox;
        let keyFrame;
        const positionKey = () => {
          keyFrame = undefined;
          const frame = stage.getBoundingClientRect();
          const bar = header.getBoundingClientRect();
          // Compare the height before the strip takes its own row so a
          // resize near the threshold cannot repeatedly switch layouts.
          const style = getComputedStyle(stage);
          const compact = frame.width<=520 || frame.height+parseFloat(style.marginTop)<=310;
          const inline = compact && style.position==="relative";
          const strip = inline && workspace.dataset.draft==="editing";
          const ordinary = inline && !strip;
          const title = el("viewer-title");
          const heading = title.getBoundingClientRect();
          const besideTitle = ordinary && heading.width>=161 && heading.height>=16;
          let room = 0;
          if (besideTitle) {
            const label = document.createRange();
            label.selectNodeContents(title);
            room = Math.floor(heading.right - label.getBoundingClientRect().right - 10);
          }
          legend.toggleAttribute("data-caption",besideTitle && room<190);
          legend.toggleAttribute("data-compact",compact);
          legend.toggleAttribute("data-strip",strip);
          const ruler = Math.max(56,Math.min(124,frame.width*.19)+14);
          legend.style.setProperty("--ruler-slot",ruler+"px");
          let top = strip ? -24 : 10, right = strip ? 0 : 12;
          let slot = "";
          if (besideTitle) {
            top = Math.round(heading.top-frame.top+(heading.height-18)/2);
            right = Math.floor(frame.right-heading.right);
            slot = Math.min(320,room<190 ? Math.floor(heading.width) : room)+"px";
          } else if (ordinary) {
            // At high zoom a short window may have no title line. Use
            // the margin beside the render square.
            const edge = host.getBoundingClientRect().left-frame.left;
            const width = Math.min(frame.width,Math.max(124,Math.floor(edge)-6));
            top = 1;
            right = frame.width-width;
            slot = width+"px";
          } else if (!strip && bar.bottom > frame.top + 1) {
            const buttons = controls.getBoundingClientRect();
            const readout = stage.querySelector(".se-readout")?.getBoundingClientRect();
            if (readout?.width && buttons.left - Math.max(frame.left + 271, readout.right) >= legend.offsetWidth + 24) {
              right = Math.ceil(frame.right - buttons.left) + 12;
            } else {
              top = Math.ceil(bar.bottom - frame.top) + 8;
              right = Math.max(right, Math.ceil(frame.right - bar.right) + 2);
            }
          }
          legend.style.setProperty("--view-tools-width", Math.max(148, Math.floor(bar.width) - 4) + "px");
          legend.style.width = slot;
          legend.toggleAttribute("data-slim",ordinary);
          legend.style.top = top + "px";
          legend.style.right = right + "px";
          viewTools.fitKey();
        };
        const keySize = new ResizeObserver(() => { keyFrame ??= requestAnimationFrame(positionKey); });
        for (const target of [stage, header, controls, legend, viewTools.key, el("viewer-title")]) keySize.observe(target);
      }
      let size = "", resizeFrame;
      const resize = () => {
        resizeFrame = undefined;
        const { clientWidth, clientHeight } = host;
        const next = [clientWidth, clientHeight, devicePixelRatio].join("/");
        if (clientWidth && clientHeight && size !== next) {
          if (viewTools) viewTools.resize();
          else viewer.resize();
        }
        size = next;
      };
      new ResizeObserver(() => {
        if (!size || movie.recording) resize();
        else resizeFrame ??= requestAnimationFrame(resize);
      }).observe(host);
      viewer.setViewChangeCallback(view => {
        if (viewTools?.orbiting) return;
        viewTools?.updateScale();
        const zoomingIn = view[3] > lastViewZ + 0.001;
        lastViewZ = view[3];
        if (draft) {
          draft.canvas?.overlay();
          drawCompass(view.slice(4));
          return;
        }
        if (updatingFit) return;
        if (viewTools?.framing) {
          drawCompass(view.slice(4));
          return;
        }
        // Only a zoom gesture can expand the page. Rotation, resize and
        // fitting a new structure must leave the workspace in place.
        if (zoomingIn && initialView && !detailAxis && !expandedView && !wideView && !movie.recording &&
            cameraZ - view[3] < Math.max(fitDistance, viewportFitDistance(view, true))) {
          setWideView(true);
        } else if (expandedView || wideView || detailAxis || (inHomeView() && desktopPointer.matches)) {
          syncZoom(view);
        }
        drawCompass(view.slice(4));
      });
      const model = viewer.addModel();
      model.addAtoms(cage);
      showModel(model, "Synthetic atomic cage");
      connectRecorder();
      return true;
    } catch {
      activeModel = activeAtoms = undefined;
      return false;
    } finally {
      initialized = true;
      updateControls();
    }
  }

  const ready = initialize();

  function showActivity(editor) {
    const label = editor.editing ? "Editing" : "Resume editing";
    const entry = structureButtons[0];
    entry.querySelector("span").textContent = label;
    entry.title = label;
    entry.setAttribute("aria-label",label);
    structureButtons[1].textContent = label;
    hint.textContent = editor.editing ? editor.find("hint").textContent : "Editing paused · Resume editing to make changes";
    workspace.dataset.draft = editor.editing ? "editing" : "paused";
    // The drawing layer and its parent share the same camera shortcuts.
    // Keep one Tab stop and restore the parent as the layer is hidden.
    if (stage.dataset.mode === "live") stage.tabIndex = editor.editing ? -1 : 0;
    stage.dataset.interaction = editor.editing ? editor.mode : "camera";
    // Native fullscreen contains the scene only. Move the same controls
    // alongside the model and put them back on exit without recreating fields.
    const dock = expandedView && editor.editing ? scene : el("edit-structure");
    if (editor.dialog.parentElement !== dock) dock.append(editor.dialog);
  }
  window.StructureEditor?.connect({
    stage, gl:host, dock:el("edit-structure"),
    waitForPreview, cancelPreview,
    canDisplay: () => !canvasViewer && window.StructureLighting.canDisplay(),
    get viewer() { return viewer; },
    get tools() { return viewTools; },
    layers: () => ({layers:layers.value,ribbonColors:ribbonColors.value}),
    check() {
      if (!viewer || !activeModel || loading || movie.recording || canvasViewer) throw Error("The interactive viewer is unavailable.");
    },
    begin(editor) {
      stopPlayback();
      stopRotationFrame();
      startingCamera = viewer.getView().slice();
      startingOptics = viewTools?.camera.save();
      startingAxis = window.StructureView.shortAxis(host.clientWidth,host.clientHeight);
      startingSlab = viewTools?.slab || viewer.getSlab();
      startingStyle = style.value;
      draft = editor;
      clearDetail();
      inEditor = picking.checked = false;
      setPreview(false,false);
      activeModel.setClickable({},false);
      activeModel.hide();
      if (!viewTools) ribbons?.remove();
      ribbons = null;
      viewTools?.clear({keepBookmarks:editor.options.main});
      viewer.setZoomLimits(0,Number.MAX_VALUE);
      if (wideView) setWideView(false);
      if (editor.options.slab) viewer.setSlab(editor.options.slab.near,editor.options.slab.far);
      movie.refresh();
      updateControls();
      el("viewer-caption").textContent = editor.options.name;
    },
    activity:showActivity,
    end(saved,options,failed,fullView) {
      const slab = viewer.getSlab();
      draft = null;
      delete workspace.dataset.draft;
      delete stage.dataset.interaction;
      const pose = viewTools?.frameView() || viewer.getView().slice();
      const optics = viewTools?.camera.save();
      structureButtons[0].querySelector("span").textContent = "Edit Structure";
      structureButtons[0].title = structureButtons[1].textContent = "Edit Structure";
      structureButtons[0].setAttribute("aria-label","Edit Structure");
      activeModel.show();
      if (["difference","focus"].includes(style.value) || failed) style.value = startingStyle;
      viewTools?.finish(style.value);
      el("viewer-caption").textContent = el("specimen-title").textContent;
      try {
        if (saved || (!options.main && options.data && !failed)) {
          const data = saved ? saved.data : options.data;
          const file = saved ? {name:saved.name, document:saved.document, text:saved.content, format:saved.format} : null;
          const model = secondary.addModel(viewer,data,undefined,{});
          showModel(model,saved?.name || options.name,data,file,options.roles);
          if (options.frame && frameIds[options.frame] !== undefined) frameAt(options.frame);
          viewTools?.restoreSlab();
          // A partial Results preview can return to a larger source. Keep
          // its pivot and orientation. Widen only an already whole view.
          const range = fullView ? initialSlab : slab;
          viewer.setSlab(range.near,range.far);
          viewTools?.fitSlab();
          viewTools?.camera.restore(optics,cameraZ-pose[3]);
          if (optics?.lens>1) viewTools.camera.constrain(pose,cameraZ-pose[3]);
          lastViewZ = pose[3];
          viewer.setView(pose);
          if (fullView) viewTools?.keepFramed(viewer.getPerceivedDistance());
        } else {
          repaint();
          viewTools?.restoreSlab();
          viewer.setSlab(startingSlab.near,startingSlab.far);
          viewTools?.fitSlab();
          const returned = startingOptics?.base ? window.StructureView.matchFraming(startingCamera.slice(),
            cameraZ-startingCamera[3],startingAxis,window.StructureView.shortAxis(host.clientWidth,host.clientHeight))
            : startingCamera;
          viewTools?.camera.restore(startingOptics,cameraZ-returned[3]);
          if (startingOptics?.lens>1) viewTools.camera.constrain(returned,cameraZ-returned[3]);
          lastViewZ = returned[3];
          viewer.setView(returned);
          updateZoomLimits();
        }
      } finally {
        movie.refresh();
        updateControls();
      }
    },
  });
  for (const button of structureButtons.slice(0,2)) button?.addEventListener("click", () => {
    if (!activeModel || loading || movie.recording) return;
    try {
      const file = Array.isArray(source) ? source[currentFrame] : source;
      window.StructureEditor.open({
        name: file?.name || el("specimen-title").textContent, frame: Array.isArray(source) ? 0 : currentFrame,
        document:file ? file.document || window.StructureIO.read(file.text,file.format) : null,
        main:true, data:payload, roles:modelRoles, rendered:activeAtoms, marks, viewSize:[host.clientWidth,host.clientHeight],
      });
    } catch (error) {
      displayStatus.textContent = error.message;
      hint.textContent = error.message;
    }
  });
  async function load(text, format, name, current = () => true, roles = null) {
    if (!await ready) throw new Error("The interactive viewer is unavailable.");
    if (!current()) return;
    let model;
    try {
      const file = typeof text === "string" ? {text,format,name} : null;
      let data = file ? null : text;
      if (file && window.StructureIO && (/_human_bond\.|REMARK 950 HUMAN BOND /.test(text) ||
          (format === "cif" && /_atom_site\.pdbx_PDB_model_num/i.test(text)))) {
        try {
          file.document = window.StructureIO.read(text,format);
          if (file.document.models.length > 1 || file.document.overrides.size) data = window.StructureIO.display(file.document);
        } catch (error) {
          // Keep ordinary third-party files viewable even when their site
          // mapping is ambiguous. Never silently drop an editor override.
          if (/_human_bond\.|REMARK 950 HUMAN BOND /i.test(text)) throw error;
        }
      }
      model = data ? secondary.addModel(viewer, data, undefined, {}) : viewer.addModelsAsFrames(text, format);
      showModel(model, name, data, file, roles);
    } catch {
      if (model && model !== activeModel) viewer.removeModel(model);
      throw new Error("The file does not contain readable atomic coordinates.");
    }
  }

  // The two frames are independent views. Preserve every supplied coordinate
  // and bond and never create a path, alignment or intermediate structure.
  async function loadPair(start, end, current = () => true) {
    if (!await ready) throw new Error("The interactive viewer is unavailable.");
    if (!current()) return;
    let first, last;
    try {
      first = viewer.addModelsAsFrames(start.text, start.format);
      last = viewer.addModelsAsFrames(end.text, end.format);
      if (first.getNumFrames() !== 1 || last.getNumFrames() !== 1) {
        throw new Error("Choose one model in each file. Open multi-model files through Structures.");
      }
      validAtoms(first);
      const atoms = validAtoms(last);
      viewer.removeModel(last);
      last = null;
      first.addFrame(atoms);
      showModel(first, start.name + " → " + end.name, null, [start,end]);
      for (const control of [frameSelect, modelSelect]) {
        control.options[0].text = "Start · " + start.name;
        control.options[1].text = "End · " + end.name;
      }
    } finally {
      if (last) viewer.removeModel(last);
      if (first && first !== activeModel) viewer.removeModel(first);
    }
  }

  async function showCage(current = () => true) {
    if (!await ready || !current()) return;
    const model = viewer.addModel();
    model.addAtoms(cage);
    showModel(model, "Synthetic atomic cage");
  }

  function resetView() {
    if (draft) return draft.canvas?.fit(false,true);
    detailZoom(1,0);
    viewTools?.camera.restore();
    angle.value = 0;
    el("angle-label").value = "0°";
    reticleToggle.checked = reticleToggle.defaultChecked;
    updateReticle();
    setRotation(false);
    if (!expandedView && wideView) setWideView(false);
    viewTools?.restoreSlab();
    viewer.setSlab(initialSlab.near, initialSlab.far);
    viewTools?.fitSlab();
    syncZoom();
    const view = scaleView(initialView, viewScale);
    lastViewZ = view[3];
    viewer.setView(view);
  }

  spin.addEventListener("click", () => setRotation(!spinning));
  zoomIn.addEventListener("click", () => changeZoom(1.17));
  zoomOut.addEventListener("click", () => changeZoom(1 / 1.17));
  for (const button of resetButtons) button.addEventListener("click", resetView);
  autoSpin.addEventListener("change", () => setRotation(autoSpin.checked));
  speed.addEventListener("change", updateControls);
  for (const control of [layers, ribbonColors]) control.addEventListener("change", repaint);
  style.addEventListener("change", () => { if (!viewTools) repaint(); });
  function updateReticle() {
    reticle.hidden = expandedView || wideView || !reticleToggle.checked;
  }
  reticleToggle.addEventListener("change", updateReticle);
  el("axis-toggle").addEventListener("change", (event) => {
    axes.parentElement.hidden = !event.target.checked;
    if (event.target.checked && activeModel) drawCompass(viewer.getView().slice(4),true);
  });

  // Keep the full drawing buffer and its pixel density. Translate the
  // actual canvas so picking and projection use the same client rect.
  // A pinned window changes framing. A brief hover never moves the model.
  function updateMargins() {
    pageMargins = null;
    if (!wideView || expandedView) return;
    const bounds = selector => document.querySelector(selector).getBoundingClientRect();
    const header = bounds(".scene-header"), footer = bounds(".hud-footer");
    const hint = bounds(".scene-foot");
    let left = bounds(".rail").right + 10;
    let top = header.bottom + 10;
    let bottom = Math.min(footer.top, hint.top || innerHeight) - 8;
    let right = innerWidth - Math.min(38, innerWidth * .04);
    let axisRight = 8, axisBottom = innerHeight - footer.top + 8;
    if (workspace.dataset.panel === "open" && widePin.offsetHeight) {
      const pin = widePin.getBoundingClientRect();
      const panel = widePanel.getBoundingClientRect();
      const fixed = widePin.ariaPressed === "true";
      if (getComputedStyle(widePin).order === "1") {
        bottom = Math.min(bottom, (fixed ? panel : pin).top - 8);
        axisBottom = innerHeight - (fixed ? panel : pin).top + 9;
        axisRight = innerWidth - panel.right;
      } else if (fixed) {
        right = panel.left - 10;
        axisRight = innerWidth - right;
      } else top = Math.max(top, pin.bottom + 8);
    }
    // The axes normally sit beside the hint. Without that space, use
    // whichever side of the axes leaves the larger drawing area.
    const dial = axes.parentElement;
    if (dial.offsetWidth) {
      const beside = innerWidth - axisRight - dial.offsetWidth - 7;
      const above = innerHeight - axisBottom - dial.offsetHeight - 7;
      if (right > beside && bottom > above) {
        if (beside - left >= above - top) right = beside;
        else bottom = above;
      }
    }
    // When the legend would leave only a shallow strip, fit in the
    // wider space on either side. Its right edge follows the toolbar.
    const key = viewTools?.keyBox;
    if (key?.offsetHeight) {
      const below = Math.max(top, header.bottom + key.offsetHeight + 16);
      const keyRight = Math.min(innerWidth - 12, header.right - 2);
      const start = Math.min(...[viewTools.key, viewTools.scale].filter(e => e.offsetWidth).map(e => e.offsetLeft));
      const before = Math.min(right, keyRight - key.offsetWidth + start - 8);
      const spaceRight = right - header.right - 8;
      const spaceLeft = before - left;
      if (bottom - below >= 175 || Math.max(spaceRight, spaceLeft) <= Math.max(60, bottom - below)) {
        top = below;
      } else if (spaceLeft >= spaceRight) {
        right = before;
      } else {
        left = header.right + 8;
      }
    }
    pageMargins = {width: Math.max(1, right - left), height: Math.max(1, bottom - top)};
    const x = Math.round((left + right - innerWidth) / 2);
    const y = Math.round((top + bottom - innerHeight) / 2);
    stage.style.setProperty("--page-center", x + "px " + y + "px");
    stage.style.setProperty("--page-right", Math.round(axisRight) + "px");
    stage.style.setProperty("--page-bottom", Math.round(axisBottom) + "px");
  }

  const widePin = el("wide-pin"), widePanel = el("workspace-panel");
  // Layout changes can move the pin under a stationary pointer. Wait for
  // actual movement to preview, and a fresh visit after a click to unpin.
  let waitForPinExit = false;
  widePin.addEventListener("pointermove", event => {
    if (wideView && !expandedView && !waitForPinExit && !event.buttons && event.pointerType !== "touch") {
      widePanel.toggleAttribute("data-peek", true);
    }
  });
  widePin.addEventListener("pointerleave", () => { waitForPinExit = false; });
  widePanel.addEventListener("pointerleave", () => widePanel.removeAttribute("data-peek"));
  widePin.addEventListener("click", event => {
    waitForPinExit = event.detail > 0 && widePin.matches(":hover");
    widePanel.removeAttribute("data-peek");
    widePin.setAttribute("aria-pressed", String(widePin.ariaPressed !== "true"));
    updateMargins();
    syncZoom();
  });

  const pageResize = new ResizeObserver(() => {
    if (!wideView || expandedView) return;
    updateMargins();
    syncZoom();
  });

  function setWideView(value) {
    wideView = value && !draft;
    if (!wideView && !expandedView && detailAxis) {
      clearDetail();
      viewTools?.camera.restore();
      // Return to a centred whole view without losing the chosen angle.
      const view = scaleView(initialView,viewScale);
      view.splice(4,4,...viewer.getView().slice(4));
      lastViewZ = view[3];
      viewer.setView(view);
    }
    workspace.toggleAttribute("data-viewer-wide", wideView && !expandedView);
    if (!wideView) widePin.setAttribute("aria-pressed", "false");
    waitForPinExit = false;
    widePanel.removeAttribute("data-peek");
    pageResize.disconnect();
    if (wideView && !expandedView) {
      // A wheel gesture can arrive while the tab panel still holds the
      // initial keyboard focus. Give focus to the newly enlarged drawing.
      if (widePanel.contains(document.activeElement)) stage.focus({preventScroll: true});
      for (const target of [stage, scene, widePin, widePanel, axes.parentElement, workspace.querySelector(".rail"),
        scene.querySelector(".scene-header"), scene.querySelector(".scene-foot")]) pageResize.observe(target);
      if (viewTools) pageResize.observe(viewTools.keyBox);
    }
    updateMargins();
    const label = wideView ? "Restore viewer size" : "Expand across page";
    pageView.hidden = scenePage.hidden = !desktopPointer.matches && !wideView;
    pageView.textContent = scenePage.title = label;
    scenePage.setAttribute("aria-label", label);
    for (const button of [pageView, scenePage]) button.setAttribute("aria-pressed", String(wideView));
    window.previewArt.drawIcon(scenePage.querySelector("canvas"), wideView ? "narrow" : "widen");
    updateReticle();
    syncZoom();
  }
  for (const button of [pageView, scenePage]) button.addEventListener("click", () => setWideView(!wideView));
  setWideView(false);

  function syncFullscreen() {
    const expanded = document.fullscreenElement === scene || workspace.hasAttribute("data-viewer-expanded");
    if (expanded === expandedView) return;
    expandedView = expanded;
    if (draft) showActivity(draft);
    setWideView(wideView);
    const label = expanded ? "Exit full screen" : "Full screen";
    fullscreen.textContent = label;
    sceneFullscreen.title = label;
    sceneFullscreen.setAttribute("aria-label", label);
    window.previewArt.drawIcon(sceneFullscreen.querySelector("canvas"), expanded ? "close" : "viewer");
    (expanded ? sceneFullscreen : fullscreenTrigger).focus({ preventScroll: true });
    // Moving the editor between docks can change the container query
    // without a resize notification in WebKit. Reposition the hit areas
    // even when the camera is stationary.
    requestAnimationFrame(layoutCompass);
  }

  function leaveExpandedView() {
    delete workspace.dataset.viewerExpanded;
    syncFullscreen();
  }

  async function toggleFullscreen(event) {
    if (enteringFullscreen) return;
    if (workspace.hasAttribute("data-viewer-expanded")) {
      leaveExpandedView();
      return;
    }
    if (document.fullscreenElement === scene) {
      try { await document.exitFullscreen(); }
      catch { displayStatus.textContent = "Press Escape to leave full screen."; }
      return;
    }
    fullscreenTrigger = event.currentTarget;
    if (document.fullscreenEnabled) {
      enteringFullscreen = true;
      try {
        await scene.requestFullscreen();
        return;
      } catch { /* Use the viewport when native fullscreen is denied. */ }
      finally { enteringFullscreen = false; }
    }
    workspace.dataset.viewerExpanded = "";
    syncFullscreen();
  }

  for (const button of [fullscreen, sceneFullscreen]) button.addEventListener("click", toggleFullscreen);
  document.addEventListener("fullscreenchange", syncFullscreen);
  const homeVisibility = new MutationObserver(() => {
    if (wideView && !expandedView) setWideView(false);
    else syncZoom();
  });
  for (const panel of [home, homeMenu]) homeVisibility.observe(panel, {attributeFilter: ["hidden"]});
  // Stacked windows move Home without toggling hidden. Set its camera limits
  // before the first zoom, even if rotation is paused and no resize has fired.
  homeVisibility.observe(el("tab-home"), {attributeFilter: ["aria-selected"]});
  document.addEventListener("keydown", event => {
    if (event.key !== "Escape" || (!expandedView && !wideView) || document.querySelector("dialog[open]")) return;
    if (!expandedView && (getComputedStyle(scene).visibility === "hidden" ||
        event.target.closest("#ai-search, input, textarea, select"))) return;
    event.stopPropagation();
    if (!expandedView) {
      event.preventDefault();
      setWideView(false);
    } else if (workspace.hasAttribute("data-viewer-expanded")) {
      event.preventDefault();
      leaveExpandedView();
    }
  }, true);
  host.addEventListener("pointerdown", () => {
    if (!activeModel || movie.recording) return;
    if (!draft) setRotation(false);
    stage.focus({ preventScroll: true });
  });

  stage.addEventListener("keydown", (event) => {
    if (!activeModel || movie.recording) return;
    const turn = { ArrowLeft: [-10, "y"], ArrowRight: [10, "y"], ArrowUp: [-10, "x"], ArrowDown: [10, "x"] }[event.key];
    if (Array.isArray(turn)) {
      setRotation(false);
      if (event.shiftKey && viewTools) viewTools.camera.pan(event.key);
      else {
        viewer.rotate(...turn);
        viewTools?.camera.keepVisible();
      }
    } else if (event.key === "+" || event.key === "=") changeZoom(1.17);
    else if (event.key === "-" || event.key === "−") changeZoom(1 / 1.17);
    else if (event.key === "0") resetView();
    else return;
    event.preventDefault();
  });

  document.addEventListener("visibilitychange", () => {
    if (document.hidden) stopPlayback();
    updateControls();
  });
  coarsePointer.addEventListener("change", updateControls);
  desktopPointer.addEventListener("change", () => setWideView(false));
  function pauseMotion() {
    stopPlayback();
    if (capture) capture.spinning = false;
    setRotation(false);
  }
  motion.addEventListener("change", event => { if (event.matches) pauseMotion(); });
  window.addEventListener("display-preferences", () => {
    const next = document.documentElement.classList.contains("display-still");
    if (next && !reduced) pauseMotion();
    reduced = next;
  });
  // Results already open in a workflow can outlive its embedded scripts.
  // Supply the same editor to older pages without a running renderer.
  function showSavedStructureViews(root, catalog, picker) {
    const page = root.ownerDocument;
    const { $3Dmol: mol, rfSecondaryStructure: display } = page.defaultView;
    const source = root.querySelector('script[src$="/viewer/3dmol.js"]');
    const title = root.querySelector(".atom-title");
    if (!source || !title || title.textContent || root.querySelector(".atom-stage canvas")) return;
    const endpoint = new URL("../structure/view/", source.src);
    if (endpoint.origin !== location.origin) return;
    const representation = root.querySelector("#atom-representation");
    const colors = root.querySelector("#atom-color-mode");
    if (!representation || !colors) return;
    // Archived reports predate the selected options in live Results.
    // Keep any explicit choice, including reports offering atoms alone.
    for (const [field,value] of [[representation,"both"],[colors,"role"]]) {
      if (![...field.options].some(option=>option.defaultSelected) &&
        [...field.options].some(option=>option.value===value)) field.value = value;
    }
    const scenes = [];
    const resize = new ResizeObserver(entries => {
      for (const { target } of entries) {
        const scene = scenes.find(item => item.stage === target);
        scene?.home?.resize();
      }
    });
    for (const name of ["disease", "complex", "binder"]) {
      const stage = root.querySelector("#atom-" + name);
      if (!stage) continue;
      const figure = stage.closest("figure");
      const scene = { name, stage, status: figure.querySelector(".atom-status"), hover: figure.querySelector(".atom-hover") };
      scene.edit = figure.querySelector(".atom-edit-structure") || page.createElement("button");
      if (!scene.edit.isConnected) {
        scene.edit.type = "button";
        scene.edit.className = "atom-edit-structure";
        scene.edit.textContent = "Edit Structure";
        figure.querySelector(".atom-reset").before(scene.edit);
      }
      figure.querySelector(".atom-reset").addEventListener("click", () => {
        scene.home?.restore();
      });
      scenes.push(scene);
      resize.observe(stage);
    }

    function draw(scene, item, data) {
      const { name, stage, status, hover } = scene;
      const viewer = scene.viewer ??= createMolViewer(mol, stage, { backgroundColor: "white", antialias: true });
      window.StructureView?.previewLighting(viewer, false, stage);
      const model = display.addModel(viewer, data, undefined, { altLoc: "*" });
      const chains = name === "disease" ? item.disease_chains : name === "binder" ? item.binder_chains : null;
      const selection = { predicate: atom => !chains || chains.includes(atom.lchain || atom.chain) };
      const atoms = model.selectedAtoms(selection);
      viewer.setStyle({}, {});
      if (!atoms.length) {
        status.textContent = "This view has no atoms to draw.";
        return;
      }
      const roles = name==="disease" ? {target:item.disease_chains} :
        {target:item.target_chains,binder:item.binder_chains};
      const roleColor = window.StructureView.roleColors(roles,atoms)?.get ||
        (atom=>mol.getColorFromStyle(atom,{colorscheme:"orangeCarbon"}).getHex());
      let ribbon;
      scene.paint = () => {
        ribbon?.remove();
        ribbon = representation.value === "atoms" ? null : display.drawRibbons(viewer, model, data, {
          visibleAtoms: atoms, colorMode: colors.value, roleColor,
        });
        const colorfunc = atom => colors.value === "role" ? roleColor(atom) :
          display.get(atom)?.color ?? mol.getColorFromStyle(atom, { colorscheme: "Jmol" }).getHex();
        viewer.setStyle(selection, { stick: { radius: 0.12, colorfunc }, sphere: { scale: 0.24, colorfunc } });
        if (ribbon && representation.value === "ribbons") {
          const covered = atom => ribbon.atoms.has(atom) && !display.component(atom);
          viewer.setStyle({ predicate: atom => covered(atom) || ribbon.unobserved.has(atom) }, {});
          viewer.setStyle({ predicate: atom => covered(atom) && atom.atom === "CA" }, { clicksphere: { radius: 1.65 } });
        }
        viewer.render();
      };
      const describe = atom => [atom.chain, atom.resn, atom.resi, atom.atom, display.describe(atom)].filter(Boolean).join(" · ");
      let pinned;
      scene.edit.disabled = !window.StructureEditor?.canDisplay;
      scene.edit.onclick = async () => {
        try {
          await window.StructureEditor.open({
            name: item.sample + " · " + name, data, rendered:model.selectedAtoms({}), annotations:display, chains, pin:pinned,
            roles:colors.value==="role" ? roles : null,
            view:viewer.getView().slice(), slab:viewer.getSlab(), optics:scene.home?.optics?.(),
            viewSize:[scene.stage.clientWidth,scene.stage.clientHeight],
            binderUrl:name === "binder" ? new URL("../copy/" + encodeURIComponent(item.complex_token) + "?scope=binder", endpoint) : null,
          }, scene.edit);
        } catch (error) { status.textContent = error.message; }
      };
      viewer.setHoverable(selection, true, atom => {
        if (!pinned) hover.textContent = describe(atom);
      }, () => { if (!pinned) hover.textContent = ""; });
      viewer.setClickable(selection, true, atom => {
        viewer.removeAllLabels();
        pinned = pinned === atom ? null : atom;
        if (pinned) display.addLabel(viewer, atom);
        hover.textContent = pinned ? describe(pinned) : "";
        viewer.render();
      });
      scene.home?.resetLens?.();
      viewer.zoomTo(selection);
      scene.home = window.StructureView.previewFrame(viewer,stage,1,atoms);
      scene.paint();
      status.textContent = atoms.length + (atoms.length === 1 ? " atom. " : " atoms. ") +
        "Point at a residue or component to inspect it.";
    }

    let pending;
    function show() {
      pending?.abort();
      const { signal } = pending = new AbortController();
      const item = catalog[picker?.value || 0];
      title.textContent = [item.sample, item.title].filter(Boolean).join(" — ");
      // The combined view and the third view share one saved file.
      const files = new Map();
      for (const scene of scenes) {
        cancelPreview(scene.edit);
        scene.edit.onclick = null;
        scene.edit.disabled = true;
        scene.viewer?.clear();
        scene.viewer?.render();
        scene.paint = scene.home = null;
        scene.hover.textContent = "";
        const token = scene.name === "disease" ? item.disease_token : item.complex_token;
        if (!mol || !display || !token) {
          scene.status.textContent = !token ? "This view has no atoms to draw." : "The 3D viewer did not load.";
          continue;
        }
        scene.status.textContent = "Loading atoms…";
        if (!files.has(token)) {
          files.set(token, fetch(new URL(encodeURIComponent(token), endpoint), { signal, cache: "no-store" })
            .then(response => {
              if (!response.ok) throw Error("Unavailable structure");
              return response.json();
            }));
        }
        files.get(token).then(data => {
          if (!signal.aborted) draw(scene, item, data);
        }).catch(() => {
          if (!signal.aborted) scene.status.textContent = "This structure could not be loaded.";
        });
      }
    }
    // The primary legend can travel with the figures to the active report.
    const roleLegends = root.querySelectorAll("[data-role-colors]");
    const secondaryLegends = root.querySelectorAll("[data-secondary-colors]");
    function styleViews() {
      const byRole = colors.value === "role";
      for (const node of roleLegends) node.hidden = !byRole;
      for (const node of secondaryLegends) node.hidden = byRole;
      for (const scene of scenes) scene.paint?.();
    }
    colors.addEventListener("change", styleViews);
    representation.addEventListener("change", styleViews);
    styleViews();
    picker?.addEventListener("change", show);
    page.defaultView.addEventListener("pagehide", () => {
      pending?.abort();
      resize.disconnect();
    }, { once: true });
    show();
  }
  window.gameViewer = { load, loadPair, showCage, editing, setLoading, watchWorkflowScroll, showSavedStructureViews };
})();
