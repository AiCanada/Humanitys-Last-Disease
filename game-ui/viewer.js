(() => {
  const stage = document.getElementById("stage");
  const scene = stage.closest(".scene");
  const workspace = scene.parentElement;
  const host = document.getElementById("molecule");
  const axes = document.getElementById("axes");
  const spin = document.getElementById("spin");
  const zoomIn = document.getElementById("zoom-in");
  const zoomOut = document.getElementById("zoom-out");
  const reset = document.getElementById("reset");
  const hint = document.getElementById("viewer-hint");
  const status = document.getElementById("viewer-status");
  const style = document.getElementById("display-style");
  const speed = document.getElementById("speed");
  const autoSpin = document.getElementById("auto-spin");
  const resetButton = document.getElementById("reset-view");
  const fullscreen = document.getElementById("fullscreen");
  const sceneFullscreen = document.getElementById("scene-fullscreen");
  const pageView = document.getElementById("page-view");
  const scenePage = document.getElementById("scene-page");
  const displayStatus = document.getElementById("display-status");
  const reticle = document.getElementById("reticle");
  const reticleToggle = document.getElementById("reticle-toggle");
  const el = id => document.getElementById(id);
  const home = el("home");
  const homeMenu = el("home-menu");
  const secondary = window.rfSecondaryStructure;
  const movie = window.gameMovie;
  const picking = el("pick-enable");
  const frameIndex = el("frame-index");
  const framePlay = el("frame-play");
  const frameRate = el("frame-rate");
  const frameSelect = el("frame-select");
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
  let initialView;
  let initialSlab;
  let viewScale = 1;
  let fitDistance = 0;
  let fitPadding;
  let fitPoints;
  let updatingFit = false;
  let cage;
  let spinning = !motion.matches;
  let payload = null;
  let ribbons;
  let frameIds = [];
  let currentFrame = 0;
  let playTimer;
  let capture;
  let marks = [];
  let undo = [];
  let inEditor = false;
  let loading = true;
  let savingImage = false;
  let snapshotTimer;
  let expandedView = false;
  let wideView = false;
  let enteringFullscreen = false;
  let fullscreenTrigger = sceneFullscreen;

  function updateSnapshots() {
    for (const button of snapshotButtons) button.disabled = loading || !activeModel || movie.recording || savingImage;
  }

  function setLoading(value) {
    loading = value;
    movie.setLoading(value);
    updateSnapshots();
  }

  async function downloadImage() {
    if (loading || !activeModel || movie.recording || savingImage) return;
    savingImage = true;
    updateSnapshots();
    clearTimeout(snapshotTimer);
    snapshotStatus.dataset.error = "false";
    snapshotStatus.textContent = "Preparing PNG…";
    try {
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

  function updateControls() {
    const live = Boolean(activeModel);
    const locked = !live || movie.recording;
    updateSnapshots();
    for (const button of [spin, zoomIn, zoomOut, reset, style, speed, autoSpin, resetButton, picking,
      angle, el("dynamic-spin"), movieMode, el("mark-color"), el("dynamic-reset"), layers, ribbonColors]) button.disabled = locked;
    autoSpin.checked = el("dynamic-spin").checked = live && spinning;
    for (const control of [frameIndex, framePlay, frameRate, frameLoop, frameSelect, modelSelect, el("frame-prev"), el("frame-next")]) {
      control.disabled = locked || frameIds.length < 2;
    }
    host.inert = movie.recording;
    stage.dataset.mode = live ? "live" : "still";
    if (live) stage.tabIndex = 0;
    else stage.removeAttribute("tabindex");

    spin.dataset.active = String(live && spinning);
    spin.title = spinning ? "Pause rotation" : "Resume rotation";
    spin.setAttribute("aria-label", spin.title);
    window.previewArt.drawIcon(spin.querySelector("canvas"), spinning ? "pause" : "play");
    status.dataset.rotation = live && spinning ? "moving" : "paused";
    status.lastElementChild.textContent = live ? (spinning ? "Auto-rotating" : "Rotation paused") : "Static view";
    hint.textContent = !live ? "Interactive viewer unavailable" : movie.recording ? "Recording MP4"
      : picking.checked ? "Select an atom to toggle its highlight"
        : coarsePointer.matches ? "Drag to rotate · Pinch to zoom" : "Drag to rotate · Scroll to zoom · Arrow keys to rotate";
    displayStatus.textContent = live ? "" : "3D controls require WebGL. Showing the static cage.";
    viewer?.spin(live && spinning && !document.hidden ? [0.17, 1, 0.09] : false, Number(speed.value));
  }

  function setRotation(value) {
    if (value === spinning) return;
    spinning = value;
    updateControls();
  }

  function styleModel(model, atoms) {
    ribbons?.remove();
    ribbons = null;
    const polymer = atoms.some((atom) => atom.atom === "CA" && !atom.hetflag);
    style.querySelector('[value="cartoon"]').disabled = !polymer;
    if (!polymer && style.value === "cartoon") style.value = "auto";
    const mode = style.value === "auto" ? (polymer && atoms.length > 900 ? "cartoon" : "ball") : style.value;
    const space = document.querySelector(".space");
    const canDrawRibbon = mode === "alternate" && payload && atoms.some(atom => secondary.get(atom));
    el("ribbon-options").hidden = !canDrawRibbon;
    if (mode === "alternate") {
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
    }
    if (mode === "cartoon") {
      model.setStyle({}, { cartoon: { color: "#68ded1" } });
      model.setStyle({ hetflag: true }, { stick: { radius: 0.12 } }, true);
    } else if (mode === "space" || mode === "line") {
      const shape = mode === "space" ? "sphere" : "line";
      model.setStyle({}, { [shape]: {} });
      for (const [elem, { color }] of Object.entries(palette)) {
        model.setStyle({ elem }, { [shape]: { color } });
      }
    } else if (mode !== "alternate") {
      model.setStyle({}, { sphere: { scale: 0.21 }, stick: { radius: 0.078 } });
      for (const [elem, sphere] of Object.entries(palette)) {
        model.setStyle({ elem }, { sphere, stick: { radius: 0.078, colorscheme: { prop: "elem", map: { [elem]: sphere.color } } } });
      }
    }
    el("atomic-legend").hidden = !ribbons;
    fitPadding = ribbons || mode === "cartoon" || mode === "space" ? 3.5 : 0.7;
    el("atomic-legend").dataset.palette = ribbonColors.value;
    model.setClickable({}, picking.checked, toggleMark);
    if (marks.length) {
      const highlighted = new Set(marks);
      model.setStyle({ predicate: atom => highlighted.has(atom) },
        { sphere: { color: el("mark-color").value, radius: 0.62 } }, true);
    }
    const display = style.querySelector(`[value="${mode}"]`).textContent;
    document.getElementById("specimen-detail").textContent = `${atoms.length.toLocaleString()} atoms · ${display}`;
  }

  function validAtoms(model) {
    const atoms = model.selectedAtoms({});
    if (atoms.length === 0 || !atoms.every(({ x, y, z }) => [x, y, z].every(Number.isFinite))) {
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
    if (fitDistance) viewer.setZoomLimits(1, Number.MAX_VALUE);
    else viewer.setZoomLimits(Math.max(5, distance * 0.4) / viewScale, distance * 3 / viewScale);
  }

  function measureFitPoints() {
    const points = [];
    const include = ({x, y, z}) => points.push(x + initialView[0], y + initialView[1], z + initialView[2]);
    for (const atom of activeModel.selectedAtoms({})) {
      include(atom);
      atom.symmetries?.forEach(include);
    }
    return new Float64Array(points);
  }

  function viewportFitDistance(view) {
    const width = host.clientWidth;
    const height = host.clientHeight;
    if (!width || !height) return 0;

    const { Matrix4, Quaternion } = window.$3Dmol;
    const points = fitPoints ??= measureFitPoints();
    const rotation = new Matrix4().setRotationFromQuaternion(new Quaternion(...view.slice(4))).elements;
    // 3Dmol uses a vertical 20° field of view. Reserve space at all four edges.
    const vertical = 0.94 * Math.tan(Math.PI / 18);
    const horizontal = vertical * width / height;
    const paddingX = fitPadding * Math.hypot(1, 1 / horizontal);
    const paddingY = fitPadding * Math.hypot(1, 1 / vertical);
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
      const pz = x * rotation[2] + y * rotation[6] + z * rotation[10];
      distance = Math.max(distance, pz + Math.abs(px) / horizontal + paddingX,
        pz + Math.abs(py) / vertical + paddingY);
    }
    return distance;
  }

  function inHomeView() {
    return !expandedView && !home.hidden && !homeMenu.hidden && Boolean(home.closest("#workspace-panel"));
  }

  function syncZoom(pose = viewer?.getView()) {
    if (!initialView || updatingFit) return;
    const isHome = inHomeView();
    const desktopHome = isHome && desktopPointer.matches;
    const zoomLimit = wideView || expandedView || desktopHome ? viewportFitDistance(pose) : 0;
    const scale = zoomLimit ? (cameraZ - initialView[3]) / (zoomLimit * 1.12) : isHome ? homeZoom : 1;
    const far = 3 * (cameraZ - initialView[3]) / scale;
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

  function showModel(model, name, data = null) {
    const atoms = validAtoms(model);
    stopPlayback();
    movie.cancel();
    payload = data;
    marks = [];
    undo = [];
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
    movieMode.lastElementChild.disabled = frameIds.length < 2;
    movieMode.value = "turn";
    updateFrames();
    listMarks();
    styleModel(model, atoms);
    initialView = undefined;
    fitPoints = undefined;
    if (activeModel) viewer.removeModel(activeModel);
    activeModel = model;
    viewer.setZoomLimits(0, Number.MAX_VALUE);
    viewer.zoomTo();
    initialSlab = viewer.getSlab();
    // Fit the rendered spheres and ribbons with space for the initial rotation.
    viewer.zoom(defaultFit);
    const view = viewer.getView();
    initialView = [...view.slice(0, 4), ...pose];
    fitDistance = 0;
    viewScale = 1;
    viewer.setView(initialView);
    updateZoomLimits();
    syncZoom();
    viewer.render();

    document.getElementById("viewer-caption").textContent = name;
    document.getElementById("specimen-title").textContent = name;
    for (const label of document.querySelectorAll(".active-file")) label.textContent = name;
    updateControls();
  }

  function repaint() {
    styleModel(activeModel, activeModel.selectedAtoms({}));
    viewer.render();
  }

  function listMarks() {
    el("mark-status").textContent = marks.length ? marks.length + " marked · select a row to remove it" : "No atoms marked.";
    el("undo-mark").disabled = !undo.length;
    el("clear-marks").disabled = !marks.length;
    el("marks").replaceChildren(...marks.map(atom => {
      const control = document.createElement("button");
      control.type = "button";
      control.className = "result-button";
      const name = [atom.chain, atom.resn, atom.resi, atom.atom || atom.elem].filter(Boolean).join(" ");
      control.textContent = (atom.index + 1) + " · " + secondary.displayId(name) + " ×";
      control.onclick = () => toggleMark(atom);
      return control;
    }));
  }

  function changeMarks(next, remember = true) {
    if (movie.recording) return;
    if (remember) {
      undo.push(marks);
      if (undo.length > 64) undo.shift();
    }
    marks = next;
    listMarks();
    repaint();
  }
  function toggleMark(atom) {
    if (!inEditor || movie.recording) return;
    changeMarks(marks.includes(atom) ? marks.filter(mark => mark !== atom) : [...marks, atom]);
  }
  function editing(active) {
    if (active === inEditor) return;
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
  el("undo-mark").onclick = () => { if (undo.length && !movie.recording) changeMarks(undo.pop(), false); };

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
      try { validAtoms(next); } catch (error) { viewer.removeModel(next); throw error; }
      viewer.removeModel(activeModel);
      activeModel = next;
    } else {
      // 3Dmol changes in-memory frames synchronously. No trajectory URL is supplied.
      activeModel.setFrame(index);
      try { validAtoms(activeModel); } catch (error) { activeModel.setFrame(currentFrame); throw error; }
    }
    marks = [];
    undo = [];
    listMarks();
    currentFrame = index;
    fitPoints = undefined;
    updateFrames();
    repaint();
    viewer.setView(pose);
  }
  function showFrame(index) {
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
    showFrame((index + frameIds.length) % frameIds.length);
  }
  frameIndex.oninput = () => seek(Number(frameIndex.value));
  frameSelect.onchange = () => seek(frameSelect.selectedIndex);
  modelSelect.onchange = () => seek(modelSelect.selectedIndex);
  el("frame-prev").onclick = () => seek(currentFrame - 1);
  el("frame-next").onclick = () => seek(currentFrame + 1);
  const fps = () => Math.max(1, Math.min(60, Math.round(frameRate.valueAsNumber || 4)));
  frameRate.onchange = () => { frameRate.value = fps(); };
  framePlay.onclick = () => {
    if (playTimer) return stopPlayback();
    framePlay.textContent = "Pause frames";
    const atEnd = () => !frameLoop.checked && currentFrame === frameIds.length - 1;
    function advance(first = false) {
      // Only an explicit Play can restart from the end after Repeat is turned off.
      if (!first && atEnd()) return stopPlayback();
      if (!showFrame((currentFrame + 1) % frameIds.length)) return;
      if (atEnd()) return stopPlayback();
      playTimer = setTimeout(advance, 1000 / fps());
    }
    advance(true);
  };
  angle.oninput = () => {
    el("angle-label").value = angle.value + "°";
    setRotation(false);
    viewer.setView(initialView);
    viewer.rotate(Number(angle.value), "y");
  };
  el("dynamic-spin").onchange = event => setRotation(event.target.checked);

  function connectRecorder() {
    movie.connect({
      canvas: host.querySelector("canvas"),
      get frameCount() { return movieMode.value === "frames" ? frameIds.length : 0; },
      begin() {
        if (!activeModel) return false;
        stopPlayback();
        capture = { view: viewer.getView(), spinning, frame: currentFrame };
        spinning = false;
        updateControls();
      },
      turn(delta, phase) {
        if (movieMode.value === "frames") {
          const index = Math.floor(phase * frameIds.length);
          // A held pose must also be drawn on the current WebGL buffer.
          if (index === currentFrame) viewer.render();
          else frameAt(index);
        } else {
          // rotate() redraws the displayed canvas immediately.
          viewer.rotate(delta, "y");
        }
      },
      end() {
        showFrame(capture.frame);
        viewer.setView(capture.view);
        spinning = capture.spinning;
        capture = null;
        updateControls();
      },
    });
  }

  async function initialize() {
    window.previewArt.drawAxes(axes, pose);
    try {
      const probe = new OffscreenCanvas(1, 1);
      const gl = probe.getContext("webgl2");
      if (!window.$3Dmol || !gl) return false;
      gl.getExtension("WEBGL_lose_context")?.loseContext();
      const reply = await fetch("assets/cage.json");
      if (!reply.ok) return false;
      cage = await reply.json();
      viewer = window.$3Dmol.createViewer(host, { backgroundAlpha: 0, antialias: true, disableFog: true });
      new ResizeObserver(() => {
        if (host.clientWidth && host.clientHeight) viewer.resize();
      }).observe(host);
      viewer.setViewChangeCallback(view => {
        if (updatingFit) return;
        // Compare against the previous orientation's fit. Rotating or
        // resizing the window alone must never open the page overlay.
        if (!wideView && inHomeView() && desktopPointer.matches && fitDistance &&
            cameraZ - view[3] < fitDistance - 0.001 && !movie.recording) {
          setWideView(true);
        } else if (expandedView || wideView || (inHomeView() && desktopPointer.matches)) {
          syncZoom(view);
        }
        window.previewArt.drawAxes(axes, view.slice(4));
      });
      const model = viewer.addModel();
      model.addAtoms(cage);
      showModel(model, "Synthetic atomic cage");
      connectRecorder();
      return true;
    } catch {
      activeModel = undefined;
      return false;
    } finally {
      updateControls();
    }
  }

  const ready = initialize();

  async function load(text, format, name) {
    if (!await ready) throw new Error("The interactive viewer is unavailable.");
    let model;
    try {
      const data = typeof text === "string" ? null : text;
      model = data ? secondary.addModel(viewer, data, undefined, {}) : viewer.addModelsAsFrames(text, format);
      showModel(model, name, data);
    } catch {
      if (model && model !== activeModel) viewer.removeModel(model);
      throw new Error("The file does not contain readable atomic coordinates.");
    }
  }

  async function showCage() {
    if (!await ready) return;
    const model = viewer.addModel();
    model.addAtoms(cage);
    showModel(model, "Synthetic atomic cage");
  }

  function resetView() {
    angle.value = 0;
    el("angle-label").value = "0°";
    reticleToggle.checked = reticleToggle.defaultChecked;
    updateReticle();
    setRotation(false);
    if (!expandedView && wideView) setWideView(false);
    viewer.setSlab(initialSlab.near, initialSlab.far);
    syncZoom();
    viewer.setView(scaleView(initialView, viewScale));
  }

  spin.addEventListener("click", () => setRotation(!spinning));
  zoomIn.addEventListener("click", () => viewer.zoom(1.17));
  zoomOut.addEventListener("click", () => viewer.zoom(1 / 1.17));
  reset.addEventListener("click", resetView);
  resetButton.addEventListener("click", resetView);
  el("dynamic-reset").addEventListener("click", resetView);
  autoSpin.addEventListener("change", () => setRotation(autoSpin.checked));
  speed.addEventListener("change", updateControls);
  style.addEventListener("change", repaint);
  layers.addEventListener("change", repaint);
  ribbonColors.addEventListener("change", repaint);
  function updateReticle() {
    reticle.hidden = expandedView || wideView || !reticleToggle.checked;
  }
  reticleToggle.addEventListener("change", updateReticle);
  document.getElementById("axis-toggle").addEventListener("change", (event) => {
    axes.parentElement.hidden = !event.target.checked;
    if (event.target.checked && activeModel) window.previewArt.drawAxes(axes, viewer.getView().slice(4));
  });

  function passThroughControls(event) {
    if (event.buttons) return;
    // The transparent WebGL canvas covers the page. Leave native scrolling,
    // text entry and clicks to any controls under the pointer.
    const overControls = document.elementsFromPoint(event.clientX, event.clientY)
      .some(item => item.matches(".rail, .panel, .window-layer, .masthead, .hud-footer, #ai-panel, .orbit-controls"));
    stage.toggleAttribute("data-pass-through", overControls);
  }

  function setWideView(value) {
    wideView = value && desktopPointer.matches;
    const overlay = wideView && !expandedView;
    // Keep the button clickable even if the mouse stays still after expanding.
    const overButton = overlay && document.querySelector(".orbit-controls:hover, #page-view:hover");
    workspace.toggleAttribute("data-viewer-wide", overlay);
    stage.toggleAttribute("data-pass-through", Boolean(overButton));
    if (overlay) document.addEventListener("pointermove", passThroughControls);
    else document.removeEventListener("pointermove", passThroughControls);
    const label = wideView ? "Restore viewer size" : "Expand across page";
    pageView.hidden = scenePage.hidden = !desktopPointer.matches;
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
    setWideView(wideView);
    const label = expanded ? "Exit full screen" : "Full screen";
    fullscreen.textContent = label;
    sceneFullscreen.title = label;
    sceneFullscreen.setAttribute("aria-label", label);
    window.previewArt.drawIcon(sceneFullscreen.querySelector("canvas"), expanded ? "close" : "viewer");
    (expanded ? sceneFullscreen : fullscreenTrigger).focus({ preventScroll: true });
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

  fullscreen.addEventListener("click", toggleFullscreen);
  sceneFullscreen.addEventListener("click", toggleFullscreen);
  document.addEventListener("fullscreenchange", syncFullscreen);
  const homeVisibility = new MutationObserver(() => {
    if (wideView && !expandedView) setWideView(false);
    else syncZoom();
  });
  homeVisibility.observe(home, {attributeFilter: ["hidden"]});
  homeVisibility.observe(homeMenu, {attributeFilter: ["hidden"]});
  document.addEventListener("keydown", event => {
    if (event.key !== "Escape" || (!expandedView && !wideView) || document.querySelector("dialog[open]")) return;
    if (!expandedView && event.target.closest("#ai-search, input, textarea, select")) return;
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
    setRotation(false);
    stage.focus({ preventScroll: true });
  });

  stage.addEventListener("keydown", (event) => {
    if (!activeModel || movie.recording) return;
    const turn = { ArrowLeft: [-10, "y"], ArrowRight: [10, "y"], ArrowUp: [-10, "x"], ArrowDown: [10, "x"] }[event.key];
    if (Array.isArray(turn)) {
      setRotation(false);
      viewer.rotate(...turn);
    } else if (event.key === "+" || event.key === "=") viewer.zoom(1.17);
    else if (event.key === "-" || event.key === "−") viewer.zoom(1 / 1.17);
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
  motion.addEventListener("change", (event) => {
    if (!event.matches) return;
    stopPlayback();
    if (capture) capture.spinning = false;
    setRotation(false);
  });
  window.gameViewer = { load, showCage, editing, setLoading };
})();
