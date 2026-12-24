// A working copy of one coordinate model. IDs are source rows, not WebGL
// indices. Added atoms have negative IDs which are never reused by history.
(() => {
  const add = (a, b) => a.map((x, i) => x + b[i]);
  const sub = (a, b) => a.map((x, i) => x - b[i]);
  const mul = (a, n) => a.map(x => x * n);
  const dot = (a, b) => a.reduce((sum, x, i) => sum + x * b[i], 0);
  const cross = ([a,b,c], [x,y,z]) => [b*z - c*y, c*x - a*z, a*y - b*x];
  const norm = a => Math.hypot(...a);
  const unit = a => {
    const n = norm(a);
    if (!(n > 1e-9)) throw Error("Choose a nonzero direction.");
    return mul(a, 1 / n);
  };
  const center = atoms => mul(atoms.reduce((sum, a) => add(sum, a.p), [0,0,0]), 1 / Math.max(1, atoms.length));
  const radians = degrees => degrees * Math.PI / 180;
  const degrees = radians => radians * 180 / Math.PI;
  const distance = (a, b) => norm(sub(a, b));
  function rotate(p, origin, axis, angle) {
    const v = sub(p, origin), n = unit(axis), cos = Math.cos(radians(angle)), sin = Math.sin(radians(angle));
    return add(origin, add(add(mul(v, cos), mul(cross(n, v), sin)), mul(n, dot(n, v) * (1 - cos))));
  }
  function measure(atoms) {
    const [a, b, c, d] = atoms.map(atom => atom.p);
    if (atoms.length === 2) return distance(a, b);
    if (atoms.length !== 3 && atoms.length !== 4) return null;
    const first = sub(a, b), axis = sub(c, b);
    if (norm(first) < 1e-8 || norm(axis) < 1e-8) return null;
    if (!d) return degrees(Math.atan2(norm(cross(first, axis)), dot(first, axis)));
    const n = unit(axis), last = sub(d, c);
    const v = sub(first, mul(n, dot(first, n))), w = sub(last, mul(n, dot(last, n)));
    if (norm(v) < 1e-8 || norm(w) < 1e-8) return null;
    return degrees(Math.atan2(dot(cross(n, v), w), dot(v, w)));
  }
  const vector = {add, sub, mul, dot, cross, unit, norm, center, rotate, distance, radians};
  const elements = new Set(("H HE LI BE B C N O F NE NA MG AL SI P S CL AR K CA SC TI V CR MN FE CO NI CU ZN " +
    "GA GE AS SE BR KR RB SR Y ZR NB MO TC RU RH PD AG CD IN SN SB TE I XE CS BA LA CE PR ND PM SM EU GD TB " +
    "DY HO ER TM YB LU HF TA W RE OS IR PT AU HG TL PB BI PO AT RN FR RA AC TH PA U NP PU AM CM BK CF ES FM " +
    "MD NO LR RF DB SG BH HS MT DS RG CN NH FL MC LV TS OG D T").split(" "));
  function checkIdentity({element, name, chain, seq, comp}) {
    if (!elements.has(element)) throw Error("Choose a valid element.");
    if (!/^[a-zA-Z0-9][a-zA-Z0-9'*+-]{0,7}$/.test(name) || !/^[a-zA-Z0-9]{1,8}$/.test(comp) ||
        !/^[a-zA-Z0-9_-]{0,16}$/.test(chain) || !Number.isSafeInteger(seq) || Math.abs(seq) > 2147483647)
      throw Error("Check the atom name, chain, residue and number.");
  }
  const edge = (a, b) => a < b ? a + ":" + b : b + ":" + a;
  const ends = key => key.split(":").map(Number);
  const residue = a => JSON.stringify([a.chain, a.seq, a.ins || ""]);
  const samePosition = (a, b) => a.every((v, i) => v === b[i]);
  const identity = ["name", "element", "chain", "seq", "comp"];
  const sameAtom = (a, b) => a === b || (a && b && a.fragment === b.fragment &&
    samePosition(a.p, b.p) && identity.every(k => a[k] === b[k]));

  // Inverse patches keep a long series of small edits independent of the
  // number of unmodified atoms. A transaction also owns its selection.
  class Graph {
    constructor(atoms, bonds = new Map()) {
      this.original = new Map(atoms.map(a => [a.id, a]));
      this.initialBonds = new Map(bonds);
      this.next = -1;
      this.reset();
    }
    reset() {
      this.revision = (this.revision || 0) + 1;
      this.topology = (this.topology || 0) + 1;
      this.atoms = new Map(this.original);
      this.bonds = new Map(this.initialBonds);
      this.selected = new Set();
      this.undo = [];
      this.redo = [];
      this.saved = null;
    }
    get dirty() { return this.saved !== (this.undo.at(-1) || null); }
    markSaved() { this.saved = this.undo.at(-1) || null; }
    get selection() { return Array.from(this.selected, id => this.atoms.get(id)).filter(Boolean); }
    // A deletion clears the selection. Keep reporting the surviving side
    // of a severed edge until another atom is selected or history changes.
    get disconnected() {
      const change = this.undo.at(-1), result = [];
      if (!change || this.selected.size) return result;
      const removed = new Map(change.atoms.filter(([,old,a])=>old && !a).map(([id,a])=>[id,a]));
      for (const [key,old,n] of change.bonds) {
        if (!old || n) continue;
        const [i,j] = ends(key);
        if (removed.has(i) && this.atoms.has(j)) result.push([this.atoms.get(j),removed.get(i)]);
        if (removed.has(j) && this.atoms.has(i)) result.push([this.atoms.get(i),removed.get(j)]);
      }
      return result;
    }
    get fragment() {
      const list = this.selection, group = list[0]?.fragment;
      return group && list.every(a => a.fragment === group) ? group : null;
    }
    members(fragment) { return [...this.atoms.values()].filter(a => a.fragment === fragment); }
    select(id, mode = "atom", extend = false) {
      const atom = this.atoms.get(id);
      if (!atom) return;
      let list = [atom];
      if (mode === "chain" || mode === "residue" || mode === "segment") {
        const chain = [...this.atoms.values()].filter(a => a.chain === atom.chain);
        list = chain;
        if (mode === "residue") list = chain.filter(a => residue(a) === residue(atom));
        if (mode === "segment") {
          if (atom.fragment) list = this.members(atom.fragment);
          else {
            const residues = [...new Map(chain.map(a => [residue(a), a])).values()].sort((a,b) => a.seq - b.seq);
            const contiguous = (a, b) => a && b && a.ss === b.ss && b.seq - a.seq <= 1;
            let start = residues.findIndex(a => residue(a) === residue(atom)), end = start;
            while (contiguous(residues[start - 1], residues[start])) start--;
            while (contiguous(residues[end], residues[end + 1])) end++;
            const keys = new Set(residues.slice(start, end + 1).map(residue));
            list = chain.filter(a => keys.has(residue(a)));
          }
        }
      }
      if (!extend && mode !== "multiple") this.selected.clear();
      const remove = list.every(a => this.selected.has(a.id));
      for (const a of list) {
        if (remove) this.selected.delete(a.id);
        else this.selected.add(a.id);
      }
    }
    // Only the first change to a key needs an inverse, even if a drag or
    // fragment replacement touches the same bond more than once.
    commit(atoms, bonds = new Map(), selected = this.selected) {
      const patch = {atoms: [], bonds: [], before: this.selected, after: new Set(selected)};
      for (const [id, a] of atoms) {
        if (a && (a.p.length !== 3 || !a.p.every(x => Number.isFinite(Math.fround(x)))))
          throw Error("Enter three finite coordinates.");
        const old = this.atoms.get(id);
        if (!sameAtom(a, old)) patch.atoms.push([id, old, a]);
        if (!a) patch.after.delete(id);
      }
      if (this.atoms.size + patch.atoms.reduce((n, [,old,a]) => n + Number(!!a) - Number(!!old), 0) < 1)
        throw Error("Keep at least one atom in the view.");
      for (const [key, order] of bonds) {
        const old = this.bonds.get(key);
        if (order !== old) patch.bonds.push([key, old, order]);
      }
      if (!patch.atoms.length && !patch.bonds.length) return;
      patch.before = new Set(patch.before);
      this.apply(patch, true);
      this.undo.push(patch);
      this.redo = [];
    }
    apply(patch, forward) {
      this.revision++;
      if (patch.bonds.length || patch.atoms.some(([,a,b]) => !a || !b)) this.topology++;
      // Restoring a deleted key with Map.set alone would move it to the
      // end of the atom slider. Source row IDs ascend, then new IDs descend.
      const restore = patch.atoms.some(([id, old, a]) => forward ? id >= 0 && a && !old : old && !a);
      for (const type of ["atoms", "bonds"]) {
        for (const change of patch[type]) {
          const value = change[forward ? 2 : 1];
          if (value == null) this[type].delete(change[0]);
          else this[type].set(change[0], value);
        }
      }
      if (restore) {
        this.atoms = new Map([...this.atoms].sort(([i],[j]) =>
          i < 0 && j < 0 ? j-i : i >= 0 && j >= 0 ? i-j : i < 0 ? 1 : -1));
      }
      this.selected = new Set(forward ? patch.after : patch.before);
    }
    step(forward) {
      const patch = (forward ? this.redo : this.undo).pop();
      if (!patch) return;
      this.apply(patch, forward);
      (forward ? this.undo : this.redo).push(patch);
    }
    // Jump through existing transactions only. The destination owns its
    // selection, and returning to the end must still be possible afterward.
    seek(index) {
      if (!Number.isInteger(index) || index<0 || index>this.undo.length+this.redo.length)
        throw new RangeError("Choose an available history step.");
      while (this.undo.length>index) this.step(false);
      while (this.undo.length<index) this.step(true);
    }
    checkpoint(index) {
      const n = this.undo.length, total = n+this.redo.length;
      if (!(Number.isInteger(index) && index>=0 && index<=total)) return null;
      const step = index===0 ? null : index<=n ? this.undo[index-1] : this.redo[total-index];
      let label = "Original";
      if (step) {
        const added = step.atoms.some(([,before,after])=>!before && after);
        const removed = step.atoms.some(([,before,after])=>before && !after);
        label = added && removed ? "Replacement" : added ? "Added" : removed ? "Deleted" :
          !step.atoms.length ? "Connections" :
          step.atoms.some(([,a,b])=>!samePosition(a.p,b.p)) ? "Position" : "Properties";
      }
      return {label, count:step ? step.atoms.length || step.bonds.length : 0,
        saved:!!step && step===this.saved, current:index===n};
    }
    move(transform, atoms = this.selection) {
      this.commit(new Map(atoms.map(a => [a.id, {...a, p: transform(a.p)}])));
    }
    change(fields) {
      const [a] = this.selection;
      if (this.selected.size !== 1) throw Error("Select one atom.");
      const atom = {...a, ...fields};
      checkIdentity(atom);
      this.commit(new Map([[atom.id, atom]]));
    }
    insert(fields) {
      checkIdentity(fields);
      const id = this.next--;
      this.commit(new Map([[id, {...fields, id}]]), new Map(), [id]);
    }
    bond(order) {
      if (this.selected.size !== 2) throw Error("Select two atoms.");
      if (![0,1,2,3].includes(order)) throw Error("Choose a bond order.");
      const key = edge(...this.selected);
      if (!order && !this.bonds.get(key)) throw Error("These atoms have no bond.");
      this.commit(new Map(), new Map([[key, order]]));
    }
    remove(ids = this.selected) { this.replace(ids, [], []); }
    replace(ids, atoms, bonds) {
      const updates = new Map(Array.from(ids, id => [id, null])), links = new Map();
      if (ids.size) for (const key of this.bonds.keys()) {
        if (ends(key).some(id => ids.has(id))) links.set(key, null);
      }
      for (const a of atoms) updates.set(a.id, a);
      for (const [a,b,order] of bonds) links.set(edge(a,b), order);
      this.commit(updates, links, atoms.map(a => a.id));
    }
    duplicate(offset = [4,0,0]) {
      const mapping = new Map(), groups = new Map(), labels = new Map();
      const chains = new Set(this.chains);
      for (const atom of this.atoms.values()) chains.add(atom.chain);
      const atoms = this.selection.map(a => {
        const id = this.next--;
        mapping.set(a.id, id);
        if (!labels.has(a.chain)) labels.set(a.chain, nextChain(chains));
        if (a.fragment && !groups.has(a.fragment)) groups.set(a.fragment, {...a.fragment, attachment: null, end:""});
        const slot = a.slot && a.fragment?.end === "N" && !a.slot.strand ?
          {...a.slot,position:a.slot.position+a.fragment.length} : a.slot;
        return {...a, id, p: add(a.p, offset), chain: labels.get(a.chain), fragment: groups.get(a.fragment), slot};
      });
      const bonds = [];
      for (const [key, order] of this.bonds) {
        const [a,b] = ends(key);
        if (mapping.has(a) && mapping.has(b)) bonds.push([mapping.get(a), mapping.get(b), order]);
      }
      this.replace(new Set(), atoms, bonds);
    }
    changedAtoms() {
      return [...this.atoms.values()].filter(a => !sameAtom(a, this.original.get(a.id)));
    }
  }

  function nextChain(taken) {
    const letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
    let n = 0;
    while (true) {
      const label = letters[n % letters.length] + (n < letters.length ? "" : Math.floor(n / letters.length));
      if (!taken.has(label)) { taken.add(label); return label; }
      n++;
    }
  }

  // Local, deliberately heuristic checks. Coordinates are never corrected.
  const radii = {H:.31, D:.31, B:.84, C:.76, N:.71, O:.66, F:.57, P:1.07, S:1.05, CL:1.02, BR:1.2, I:1.39, SE:1.2};
  const valence = {H:1, D:1, C:4, N:4, O:2, F:1, CL:1, BR:1, I:1};
  // Visit local pairs once, including pairs with an unselected neighbour.
  function* contacts(atoms,focus,range) {
    const grid = new Map(), cell = a => a.p.map(x => Math.floor(x / range));
    const ids = new Set(focus.map(a => a.id));
    for (const atom of atoms.values()) {
      const key = cell(atom).join(",");
      if (!grid.has(key)) grid.set(key, []);
      grid.get(key).push(atom);
    }
    for (const a of focus) {
      const [x,y,z] = cell(a);
      for (let i=-1; i<=1; i++) for (let j=-1; j<=1; j++) for (let k=-1; k<=1; k++) {
        for (const b of grid.get([x+i,y+j,z+k].join(",")) || []) {
          if (a.id === b.id || (ids.has(b.id) && a.id > b.id) || (a.alt && b.alt && a.alt !== b.alt)) continue;
          const d = distance(a.p,b.p);
          if (d <= range) yield [a,b,d];
        }
      }
    }
  }
  function inspect(graph, focus = graph.selection) {
    const selected = new Set(focus.map(a => a.id)), warnings = new Map(), lengths = [];
    const report = (kind, atom, other, value) => {
      if (!warnings.has(kind)) warnings.set(kind, {kind, atom, other, value, count: 0});
      warnings.get(kind).count++;
    };
    const degree = new Map(), neighbors = new Map();
    if (!focus.length) {
      for (const [atom,other] of graph.disconnected || []) report("Connection removed",atom,other);
      return {warnings:[...warnings.values()], lengths};
    }
    for (const [key, order] of graph.bonds) {
      const [i,j] = ends(key);
      if (!selected.has(i) && !selected.has(j)) continue;
      const a = graph.atoms.get(i), b = graph.atoms.get(j);
      if (!a || !b) continue;
      const d = distance(a.p,b.p);
      if (!order) {
        if (graph.initialBonds.get(key)) report("Connection removed", a, b, d);
        continue;
      }
      if (lengths.length < 5) lengths.push({a,b,order,d});
      const sum = radii[a.element] + radii[b.element];
      if (!sum) report("Bond length check unavailable", a,b);
      else if (d < sum*.63 || d > sum*1.32) report("Unusual bond length", a,b,d);
      for (const [from, to] of [[a,b],[b,a]]) {
        degree.set(from.id, (degree.get(from.id) || 0) + order);
        if (!selected.has(from.id)) continue;
        const near = neighbors.get(from.id) || [];
        if (near.length < 8) {
          for (const other of near) {
            const angle = measure([other, from, to]);
            if (angle != null && angle < 55) report("Unusual bond angle", from, to, angle);
          }
          near.push(to);
          neighbors.set(from.id, near);
        }
      }
    }
    for (const a of focus) {
      if (!degree.get(a.id)) report("No connected atoms", a);
      if (degree.has(a.id) && !valence[a.element]) report("Bond order check unavailable",a);
      else if (degree.get(a.id) > valence[a.element]) report("Check bond orders", a);
    }
    for (const [a,b,d] of contacts(graph.atoms,focus,2)) {
      if (!graph.bonds.get(edge(a.id,b.id)) && d < Math.min(2,(radii[a.element] || .75)+(radii[b.element] || .75))*.88)
        report("Possible overlap",a,b,d);
    }
    return {warnings: [...warnings.values()], lengths};
  }
  window.StructureModel = {Graph, vector, measure, elements, edge, ends, nextChain, inspect, identity, sameAtom, residue,
    contacts, radii};
})();
