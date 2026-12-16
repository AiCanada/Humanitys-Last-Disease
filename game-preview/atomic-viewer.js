(() => {
  const elements = {
    C: { color: "#52e2d2", radius: 0.275 },
    N: { color: "#82b4ff", radius: 0.29 },
    O: { color: "#ffad59", radius: 0.31 },
    H: { color: "#dcecfa", radius: 0.17 },
  };

  function buildStructure() {
    const atoms = [];
    function addAtom([x, y, z, elem = "C"]) {
      const index = atoms.length;
      const atom = { x: x * 1.1, y, z, index, elem, color: elements[elem].color, bonds: [], bondOrder: [] };
      atoms.push(atom);
      return atom;
    }

    function bond(first, second) {
      first.bonds.push(second.index);
      first.bondOrder.push(1);
      second.bonds.push(first.index);
      second.bondOrder.push(1);
    }

    // Start with the vertices of a truncated octahedron and attach asymmetric terminal groups.
    const core = new Map();
    for (const zeroAxis of [0, 1, 2]) {
      const firstAxis = (zeroAxis + 1) % 3;
      const secondAxis = (zeroAxis + 2) % 3;
      for (const firstSize of [1, 2]) {
        for (const firstSign of [-1, 1]) {
          for (const secondSign of [-1, 1]) {
            const position = [0, 0, 0];
            position[firstAxis] = firstSign * firstSize;
            position[secondAxis] = secondSign * (3 - firstSize);
            core.set(position.join(","), { position, atom: addAtom(position) });
          }
        }
      }
    }

    const vertices = Array.from(core.values());
    for (const [index, first] of vertices.entries()) {
      for (const second of vertices.slice(index + 1)) {
        const distanceSquared = first.position.reduce((sum, value, axis) => sum + (value - second.position[axis]) ** 2, 0);
        if (distanceSquared === 2) bond(first.atom, second.atom);
      }
    }

    const groups = [
      [[0, -2, 1], [0.10, -2.98, 1.58, "N"], [0.88, -3.63, 1.65, "O"], [-0.69, -3.23, 2.08, "H"]],
      [[-2, -1, 0], [-2.87, -1.65, 0.22], [-3.65, -1.27, 0.77, "O"], [-3.00, -2.51, -0.19, "H"]],
      [[-2, 0, -1], [-3.02, 0.09, -1.60, "N"], [-3.15, 0.96, -2.08, "H"]],
      [[-1, 0, 2], [-1.57, 0.19, 2.94, "N"], [-0.99, 0.64, 3.60, "H"]],
      [[0, 2, -1], [0.12, 2.94, -1.59], [1.04, 3.23, -1.91, "O"], [-0.61, 3.64, -1.63, "H"]],
      [[1, 2, 0], [1.73, 2.79, 0.57, "N"], [2.55, 2.37, 0.91, "H"]],
      [[2, 0, 1], [2.93, -0.30, 1.57], [3.53, 0.39, 2.08, "O"], [3.24, -1.22, 1.54, "H"]],
      [[1, 0, -2], [1.49, -0.77, -2.81, "N"], [1.49, -1.72, -2.57, "H"]],
    ];
    // Each branch is a stem attached to a cage vertex, followed by the stem's terminal atoms.
    for (const [anchor, stem, ...terminals] of groups) {
      const branch = addAtom(stem);
      bond(core.get(anchor.join(",")).atom, branch);
      for (const terminal of terminals) bond(branch, addAtom(terminal));
    }
    return atoms;
  }

  const structure = buildStructure();
  const bonds = structure.reduce((sum, atom) => sum + atom.bonds.length, 0) / 2;
  document.getElementById("specimen-count").textContent = `${structure.length} atoms · ${bonds} bonds`;

  const stage = document.getElementById("atom-stage");
  const host = document.getElementById("atom-model");
  const axisCanvas = document.getElementById("axes");
  const status = document.getElementById("view-status");
  const help = document.getElementById("viewer-help");
  const spin = document.getElementById("toggle-spin");
  const zoomOut = document.getElementById("zoom-out");
  const zoomIn = document.getElementById("zoom-in");
  const reset = document.getElementById("reset-view");
  const controls = [spin, zoomOut, zoomIn, reset];
  const reducedMotion = matchMedia("(prefers-reduced-motion: reduce)");
  const touch = matchMedia("(pointer: coarse)");
  const startRotation = [-0.25, 0.21, 0.215];
  startRotation.push(Math.sqrt(1 - startRotation.reduce((sum, value) => sum + value ** 2, 0)));

  let viewer;
  let initialView;
  let attempted = false;
  let contextLost = false;
  let autoRotate = true;

  function startViewer() {
    attempted = true;
    if (!window.$3Dmol) return;

    // 3Dmol uses a bitmap renderer for its visible canvas when OffscreenCanvas is available.
    const probe = typeof OffscreenCanvas === "function" ? new OffscreenCanvas(1, 1) : document.createElement("canvas");
    const context = probe.getContext("webgl2");
    if (!context) return;
    context.getExtension("WEBGL_lose_context")?.loseContext();

    try {
      viewer = window.$3Dmol.createViewer(host, { antialias: true, backgroundAlpha: 0, disableFog: true });
      const model = viewer.addModel();
      model.addAtoms(structure);
      for (const [elem, style] of Object.entries(elements)) {
        model.setStyle({ elem }, { sphere: style, stick: { radius: 0.078 } });
      }
      viewer.zoomTo();
      viewer.zoom(0.88);
      initialView = [...viewer.getView().slice(0, 4), ...startRotation];
      viewer.setView(initialView);
      viewer.setZoomLimits(14, 78);
      viewer.setViewChangeCallback((view) => window.previewArt.drawAxes(axisCanvas, view.slice(4)));
      viewer.render();
    } catch (error) {
      viewer = undefined;
      host.replaceChildren();
      console.warn("The interactive atomic view could not start.", error);
    }
  }

  function updateView() {
    if (!attempted && !reducedMotion.matches) startViewer();
    const live = Boolean(viewer && !contextLost && !reducedMotion.matches);
    const rotating = live && autoRotate;
    stage.dataset.view = live ? "live" : "static";
    if (live) stage.tabIndex = 0;
    else stage.removeAttribute("tabindex");
    for (const control of controls) control.disabled = !live;

    spin.querySelector("span").textContent = autoRotate ? "Pause" : "Resume";
    spin.title = autoRotate ? "Pause rotation" : "Resume rotation";
    spin.setAttribute("aria-label", spin.title);
    window.previewArt.drawIcon(spin.querySelector("canvas"), autoRotate ? "pause" : "play");

    status.dataset.state = live ? (rotating ? "rotating" : "paused") : "static";
    status.lastElementChild.textContent = live ? (rotating ? "Auto-rotating" : "Rotation paused") : "Static view";
    if (live) help.textContent = touch.matches ? "Drag to rotate · Pinch to zoom" : "Drag to rotate · Scroll to zoom";
    else help.textContent = reducedMotion.matches ? "Reduced motion enabled" : "WebGL unavailable";

    viewer?.spin(rotating && !document.hidden ? [0.17, 1, 0.09] : false, 0.36);
    if (!live) window.previewArt.drawAxes(axisCanvas, startRotation);
  }

  function setRotation(enabled) {
    if (autoRotate === enabled) return;
    autoRotate = enabled;
    updateView();
  }

  function resetView() {
    setRotation(false);
    viewer.setView(initialView);
  }

  spin.addEventListener("click", () => setRotation(!autoRotate));
  zoomOut.addEventListener("click", () => viewer.zoom(1 / 1.17));
  zoomIn.addEventListener("click", () => viewer.zoom(1.17));
  reset.addEventListener("click", resetView);

  host.addEventListener("pointerdown", () => {
    if (stage.dataset.view !== "live") return;
    setRotation(false);
    stage.focus({ preventScroll: true });
  });

  stage.addEventListener("keydown", (event) => {
    if (stage.dataset.view !== "live") return;
    const turns = { ArrowLeft: [-10, "y"], ArrowRight: [10, "y"], ArrowUp: [-10, "x"], ArrowDown: [10, "x"] };
    const turn = turns[event.key];
    if (Array.isArray(turn)) {
      setRotation(false);
      viewer.rotate(...turn);
    } else if (event.key === "+" || event.key === "=") viewer.zoom(1.17);
    else if (event.key === "-" || event.key === "−") viewer.zoom(1 / 1.17);
    else if (event.key === "0") resetView();
    else return;
    event.preventDefault();
  });

  host.addEventListener("webglcontextlost", () => {
    contextLost = true;
    updateView();
  }, true);

  const size = new ResizeObserver(() => {
    if (stage.dataset.view === "live") viewer.resize();
    else window.previewArt.drawAxes(axisCanvas, startRotation);
  });
  size.observe(host);
  size.observe(axisCanvas);
  reducedMotion.addEventListener("change", updateView);
  touch.addEventListener("change", updateView);
  document.addEventListener("visibilitychange", updateView);
  updateView();
})();
