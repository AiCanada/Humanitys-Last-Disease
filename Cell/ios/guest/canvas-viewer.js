
// UTM SE has no accelerated WebGL surface. Keep the workspace's 3Dmol parser,
// selections, styles and atom identities. Only projection and drawing use 2D.
(() => {
  if (location.origin !== "http://127.0.0.1:4181") return;
  const representation = document.getElementById("display-style");
  if (representation) {
    representation.querySelector('[value="cartoon"]').textContent = "Backbone trace";
    representation.value = "auto";
  }
  const camera = 150;
  const tanHalfFov = Math.tan(Math.PI / 18);
  const css = color => typeof color === "number" ? "#" + (color & 0xffffff).toString(16).padStart(6, "0") : color;
  const vdw = { H: 1.2, C: 1.7, N: 1.55, O: 1.52, S: 1.8, P: 1.8 };

  window.humanCanvasViewer = (mol, host, options = {}) => {
    const canvas = host.ownerDocument.createElement("canvas");
    canvas.style.cssText = "display:block;width:100%;height:100%;touch-action:none";
    canvas.dataset.renderer = "cpu";
    const ctx = canvas.getContext("2d", { willReadFrequently: true });
    host.append(canvas);
    const models = new Set(), shapes = new Set(), labels = [], spheres = new Map();
    let view = [0, 0, 0, 0, 0, 0, 0, 1], near = 1, far = Infinity, serial = 0;
    let changed, hits = [], background = options.backgroundColor, hovered;
    let slab = { near: -Infinity, far: Infinity };

    function addModel(text, format, settings = {}) {
      const model = new mol.GLModel(serial++);
      if (text !== undefined) model.addMolData(text, format, settings);
      models.add(model);
      return model;
    }

    function selected(selection, fn) {
      const { model, ...filter } = selection;
      for (const current of models) if (!model || model === current) fn(current, filter);
    }

    function fit(selection = {}) {
      const atoms = [];
      selected(selection, (m, filter) => {
        for (const atom of m.selectedAtoms(filter)) atoms.push(atom);
      });
      if (!atoms.length) return;
      const center = [0, 0, 0];
      for (const a of atoms) {
        center[0] -= a.x; center[1] -= a.y; center[2] -= a.z;
      }
      for (let i = 0; i < 3; i++) view[i] = center[i] / atoms.length;
      let radius = 1;
      for (const a of atoms) radius = Math.max(radius, Math.hypot(a.x + view[0], a.y + view[1], a.z + view[2]));
      view[3] = camera - (radius + 0.8) / (tanHalfFov * Math.min(1, canvas.width / canvas.height));
      slab = { near: -radius - 5, far: radius + 5 };
    }

    const colorFor = (atom, style) => css(mol.getColorFromStyle(atom, style).getHex());
    // Reuse small shaded sprites on each rotation. Per-atom gradients are
    // expensive inside an interpreted guest, especially with a long trajectory.
    function sphereImage(color) {
      if (spheres.has(color)) return spheres.get(color);
      const image = host.ownerDocument.createElement("canvas");
      image.width = image.height = 64;
      const paint = image.getContext("2d");
      const shade = paint.createRadialGradient(22, 19, 1, 31, 31, 33);
      shade.addColorStop(0, "rgba(255,255,255,0.65)");
      shade.addColorStop(0.4, "rgba(255,255,255,0)");
      shade.addColorStop(0.76, "rgba(1,17,33,0.2)");
      shade.addColorStop(1, "rgba(1,17,33,0.69)");
      paint.fillStyle = color;
      paint.beginPath();
      paint.arc(32, 32, 31.5, 0, Math.PI * 2);
      paint.fill();
      paint.fillStyle = shade;
      paint.fill();
      if (spheres.size >= 96) spheres.delete(spheres.keys().next().value);
      spheres.set(color, image);
      return image;
    }

    function draw() {
      const w = canvas.width, h = canvas.height, f = h / (2 * tanHalfFov);
      const matrix = new mol.Matrix4().setRotationFromQuaternion(new mol.Quaternion(...view.slice(4))).elements;
      function project(p) {
        const x = p.x + view[0], y = p.y + view[1], z = p.z + view[2];
        const depth = matrix[2] * x + matrix[6] * y + matrix[10] * z;
        const distance = camera - view[3] - depth;
        if (!(distance > 0.05) || depth < slab.near || depth > slab.far) return null;
        const k = f / distance;
        return { x: w / 2 + k * (matrix[0] * x + matrix[4] * y + matrix[8] * z),
          y: h / 2 - k * (matrix[1] * x + matrix[5] * y + matrix[9] * z), z: depth, k };
      }
      ctx.clearRect(0, 0, w, h);
      if (background !== undefined) {
        ctx.fillStyle = css(background);
        ctx.fillRect(0, 0, w, h);
      }
      ctx.lineCap = "round";
      const items = [];
      hits = [];
      for (const model of models) {
        const atoms = model.selectedAtoms({});
        const points = atoms.map(project);
        let previous;
        for (let i = 0; i < atoms.length; i++) {
          const atom = atoms[i], p = points[i], s = atom.style || {};
          const backbone = s.cartoon && atom.atom === "CA" && !atom.hetflag;
          if (!p) { if (backbone) previous = undefined; continue; }
          const sphere = s.sphere;
          const radius = sphere ? (sphere.radius ?? (vdw[atom.elem] || 1.5) * (sphere.scale ?? 1)) :
            backbone ? 0.38 : s.stick ? s.stick.radius ?? 0.12 : 0;
          const r = Math.max(0.75, radius * p.k);
          if (radius || s.line || s.clicksphere) {
            hits.push({ ...p, atom, model, r: Math.max(5, r, (s.clicksphere?.radius || 0) * p.k) });
          }
          if (radius) items.push({ z: p.z, p, r, color: colorFor(atom, sphere || s.cartoon || s.stick) });
          if (backbone) {
            // A trace is a display guide. Never join chains, gaps or distant sites.
            if (previous && previous.atom.chain === atom.chain && previous.atom.lchain === atom.lchain &&
                previous.atom.resi + 1 === atom.resi) {
              const b = previous.atom;
              const d = Math.hypot(atom.x - b.x, atom.y - b.y, atom.z - b.z);
              if (d >= 2.5 && d <= 4.5) items.push({ p, q: previous.p, z: (p.z + previous.p.z) / 2,
                width: Math.max(1, 0.34 * (p.k + previous.p.k)), color: colorFor(atom, s.cartoon) });
            }
            previous = { atom, p };
          }
          const bond = s.stick || s.line;
          if (!bond) continue;
          const color = colorFor(atom, bond);
          for (const j of atom.bonds || []) {
            const end = points[j], style = atoms[j]?.style;
            if (!end || !(style?.line || style?.stick)) continue;
            const q = { x: (p.x + end.x) / 2, y: (p.y + end.y) / 2 };
            items.push({ p, q, color, z: (3 * p.z + end.z) / 4,
              width: s.stick ? Math.max(1, 2 * p.k * (s.stick.radius ?? 0.12)) : 1 });
          }
        }
      }
      // Indexed ribbons come from the same secondary-structure data as WebGL.
      for (const shape of shapes) for (const mesh of shape.meshes) {
        const points = mesh.vertexArr.map(project);
        for (let i = 0; i < mesh.faceArr.length; i += 3) {
          const p = points[mesh.faceArr[i]], q = points[mesh.faceArr[i + 1]], t = points[mesh.faceArr[i + 2]];
          if (p && q && t) items.push({ p, q, t, color: css(shape.color), z: (p.z + q.z + t.z) / 3 });
        }
      }
      items.sort((a, b) => a.z - b.z);
      for (const { p, q, t, color, width, r } of items) {
        ctx.beginPath();
        if (!q) {
          ctx.drawImage(sphereImage(color), p.x - r, p.y - r, r * 2, r * 2);
        } else if (t) {
          ctx.fillStyle = color;
          ctx.moveTo(p.x, p.y); ctx.lineTo(q.x, q.y); ctx.lineTo(t.x, t.y);
          ctx.closePath(); ctx.fill();
        } else {
          ctx.strokeStyle = color; ctx.lineWidth = width;
          ctx.moveTo(p.x, p.y); ctx.lineTo(q.x, q.y); ctx.stroke();
        }
      }
      for (const label of labels) {
        const p = project(label.position);
        if (!p) continue;
        ctx.font = (label.fontSize || 13) + "px sans-serif";
        ctx.fillStyle = css(label.backgroundColor);
        ctx.fillRect(p.x, p.y - 22, ctx.measureText(label.text).width + 10, 22);
        ctx.fillStyle = css(label.fontColor);
        ctx.fillText(label.text, p.x + 5, p.y - 6);
      }
    }

    function resize() {
      canvas.width = Math.max(1, host.clientWidth);
      canvas.height = Math.max(1, host.clientHeight);
      // The home panel can finish laying out after the first camera fit.
      // Give the workspace the final aspect ratio before drawing.
      update();
    }
    function update() {
      changed?.(view.slice());
      draw();
    }
    function rotate(degrees, axis) {
      if (typeof axis === "string") axis = { [axis]: 1 };
      const { x = 0, y = 0, z = 0 } = axis;
      const half = degrees * Math.PI / 360, factor = Math.sin(half) / (Math.hypot(x, y, z) || 1);
      const q = new mol.Quaternion(x * factor, y * factor, z * factor, Math.cos(half));
      q.multiply(new mol.Quaternion(...view.slice(4)));
      q.normalize();
      view.splice(4, 4, q.x, q.y, q.z, q.w);
      update();
    }
    function zoom(factor) {
      if (!(factor > 0)) return;
      view[3] = camera - Math.max(near, Math.min(far, (camera - view[3]) / factor));
      update();
    }

    function hit(e) {
      const rect = canvas.getBoundingClientRect();
      const x = (e.clientX - rect.left) * canvas.width / rect.width;
      const y = (e.clientY - rect.top) * canvas.height / rect.height;
      let result;
      for (const p of hits) {
        if ((!result || p.z > result.z) && Math.hypot(p.x - x, p.y - y) <= p.r) result = p;
      }
      return result;
    }
    function listen() {
      const pointers = new Map();
      const gap = () => {
        const [a, b] = pointers.values();
        return Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY);
      };
      let start;
      canvas.onpointerdown = e => {
        canvas.setPointerCapture(e.pointerId);
        pointers.set(e.pointerId, e);
        start = pointers.size === 1 ? e : null;
      };
      canvas.onpointermove = e => {
        const prev = pointers.get(e.pointerId);
        if (!prev) {
          const picked = hit(e);
          if (hovered !== picked?.atom) {
            hovered?.unhover_callback?.(hovered, api, e);
            hovered = picked?.atom;
            hovered?.hover_callback?.(hovered, api, e);
          }
          return;
        }
        if (pointers.size === 2) {
          const before = gap();
          pointers.set(e.pointerId, e);
          if (before > 0) zoom(gap() / before);
        } else if (pointers.size === 1) {
          const dx = e.clientX - prev.clientX, dy = e.clientY - prev.clientY;
          if (start && Math.hypot(e.clientX - start.clientX, e.clientY - start.clientY) < 4) return;
          start = null;
          pointers.set(e.pointerId, e);
          rotate(Math.hypot(dx, dy) / 2, { x: dy, y: dx });
        }
      };
      canvas.onpointerup = e => {
        if (start?.pointerId === e.pointerId) {
          const a = hit(e)?.atom;
          if (a?.clickable) a.callback?.(a, api, e);
        }
        pointers.delete(e.pointerId);
        start = null;
      };
      canvas.onlostpointercapture = canvas.onpointercancel = e => { pointers.delete(e.pointerId); start = null; };
      canvas.addEventListener("wheel", e => {
        e.preventDefault();
        zoom(Math.exp(-Math.sign(e.deltaY) * 0.15));
      }, { passive: false });
    }

    const api = {
      addModel, addModelsAsFrames: (text, format) => addModel(text, format, { multimodel: true, frames: true }),
      removeModel: m => models.delete(m), removeAllModels: () => models.clear(),
      setStyle: (query, style) => selected(query, (model, filter) => model.setStyle(filter, style)),
      setClickable: (query, ...args) => selected(query, (model, filter) => model.setClickable(filter, ...args)),
      setHoverable: (query, ...args) => selected(query, (model, filter) => model.setHoverable(filter, ...args)),
      addShape(options) {
        const shape = { ...options, meshes: [], addCustom(m) { this.meshes.push(m); }, finalize() {} };
        shapes.add(shape);
        return shape;
      },
      removeShape: shape => shapes.delete(shape),
      addLabel: (text, style) => labels.push({ text, ...style }), removeAllLabels: () => { labels.length = 0; },
      setViewStyle() {}, // Ambient occlusion is specific to the WebGL renderer.
      setBackgroundColor: (color, alpha) => { background = alpha ? color : undefined; },
      getSlab: () => ({ ...slab }), setSlab: (near, far) => { slab = { near, far }; },
      setZoomLimits: (min, max) => { near = min; far = max; },
      setViewChangeCallback: callback => { changed = callback; },
      setView: pose => { view = pose.slice(); update(); }, getView: () => view.slice(),
      getCanvas: () => canvas, rotate, zoom, zoomTo: fit, resize, render: draw,
    };
    resize();
    if (!options.nomouse) listen();
    return api;
  };
})();
