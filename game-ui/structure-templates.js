// Geometric starting poses, with no energy minimization or implicit repairs.
(() => {
  const {vector, nextChain, residue, edge, ends} = window.StructureModel;
  const {add, sub, mul, dot, cross, unit, center, radians, rotate} = vector;
  // Heavy side chains from the ideal CCD coordinates in Biotite 1.6.0
  // (structure.info.residue). In each residue's CA frame, x points toward
  // C, z is x cross (N - CA), y is z cross x. Keep aromatic Kekulé orders.
  const residues = {
    A: ["ALA",{"CB":[-0.509,-0.721,-1.249]},[["CA","CB",1]]],
    R: ["ARG",{"CB":[-0.575,-0.782,-1.191],"CG":[-0.118,-0.275,-2.568],"CD":[-0.671,-1.121,-3.713],"NE":[-2.115,-1.108,-3.716],"CZ":[-2.885,-1.805,-4.664],"NH1":[-4.274,-1.763,-4.627],"NH2":[-2.254,-2.548,-5.656]},[["CA","CB",1],["CB","CG",1],["CG","CD",1],["CD","NE",1],["NE","CZ",1],["CZ","NH1",1],["CZ","NH2",2]]],
    N: ["ASN",{"CB":[-0.51,-0.722,-1.25],"CG":[-2.011,-0.83,-1.191],"OD1":[-2.615,-0.375,-0.241],"ND2":[-2.684,-1.432,-2.191]},[["CA","CB",1],["CB","CG",1],["CG","OD1",2],["CG","ND2",1]]],
    D: ["ASP",{"CB":[-0.51,-0.722,-1.249],"CG":[-2.012,-0.83,-1.188],"OD1":[-2.612,-0.377,-0.243],"OD2":[-2.682,-1.43,-2.184]},[["CA","CB",1],["CB","CG",1],["CG","OD1",2],["CG","OD2",1]]],
    C: ["CYS",{"CB":[-0.511,-0.72,-1.248],"SG":[-2.325,-0.719,-1.248]},[["CA","CB",1],["CB","SG",1]]],
    Q: ["GLN",{"CB":[-0.511,-0.721,-1.248],"CG":[-2.04,-0.719,-1.248],"CD":[-2.544,-1.43,-2.477],"OE1":[-1.756,-1.891,-3.275],"NE2":[-3.868,-1.552,-2.691]},[["CA","CB",1],["CB","CG",1],["CG","CD",1],["CD","OE1",2],["CD","NE2",1]]],
    E: ["GLU",{"CB":[-0.509,-0.721,-1.25],"CG":[-2.034,-0.831,-1.188],"CD":[-2.537,-1.541,-2.419],"OE1":[-1.755,-1.92,-3.259],"OE2":[-3.852,-1.752,-2.583]},[["CA","CB",1],["CB","CG",1],["CG","CD",1],["CD","OE1",2],["CD","OE2",1]]],
    G: ["GLY",{},[]],
    H: ["HIS",{"CB":[-0.523,-0.795,-1.203],"CG":[-0.459,-2.289,-0.995],"ND1":[0.643,-2.982,-1.356],"CD2":[-1.366,-3.123,-0.473],"CE1":[0.433,-4.269,-1.061],"NE2":[-0.787,-4.367,-0.523]},[["CA","CB",1],["CB","CG",1],["CG","ND1",1],["CG","CD2",2],["ND1","CE1",2],["CD2","NE2",1],["CE1","NE2",1]]],
    I: ["ILE",{"CB":[-0.511,-0.72,-1.248],"CG1":[-2.041,-0.721,-1.247],"CG2":[-0.002,-2.163,-1.248],"CD1":[-2.552,-1.441,-2.495]},[["CA","CB",1],["CB","CG1",1],["CB","CG2",1],["CG1","CD1",1]]],
    L: ["LEU",{"CB":[-0.51,-0.719,-1.249],"CG":[-2.04,-0.719,-1.249],"CD1":[-2.551,-1.438,-2.499],"CD2":[-2.551,-1.44,-0.001]},[["CA","CB",1],["CB","CG",1],["CG","CD1",1],["CG","CD2",1]]],
    K: ["LYS",{"CB":[-0.51,-0.721,-1.25],"CG":[-2.035,-0.83,-1.188],"CD":[-2.546,-1.551,-2.438],"CE":[-4.07,-1.66,-2.376],"NZ":[-4.56,-2.353,-3.576]},[["CA","CB",1],["CB","CG",1],["CG","CD",1],["CD","CE",1],["CE","NZ",1]]],
    M: ["MET",{"CB":[-0.512,-0.72,-1.249],"CG":[-2.04,-0.72,-1.249],"SD":[-2.646,-1.574,-2.73],"CE":[-4.434,-1.424,-2.472]},[["CA","CB",1],["CB","CG",1],["CG","SD",1],["SD","CE",1]]],
    F: ["PHE",{"CB":[-0.511,-0.722,-1.247],"CG":[-2.017,-0.721,-1.247],"CD1":[-2.709,0.314,-1.845],"CD2":[-2.708,-1.761,-0.652],"CE1":[-4.091,0.314,-1.844],"CE2":[-4.09,-1.758,-0.649],"CZ":[-4.781,-0.722,-1.247]},[["CA","CB",1],["CB","CG",1],["CG","CD1",2],["CG","CD2",1],["CD1","CE1",1],["CD2","CE2",2],["CE1","CZ",2],["CE2","CZ",1]]],
    P: ["PRO",{"CB":[-0.538,-0.618,-1.308],"CG":[-1.788,0.215,-1.661],"CD":[-1.898,1.267,-0.537]},[["N","CD",1],["CA","CB",1],["CB","CG",1],["CG","CD",1]]],
    S: ["SER",{"CB":[-0.51,-0.72,-1.248],"OG":[-1.939,-0.719,-1.249]},[["CA","CB",1],["CB","OG",1]]],
    T: ["THR",{"CB":[-0.511,-0.719,-1.249],"OG1":[-0.034,-0.046,-2.415],"CG2":[-2.041,-0.717,-1.25]},[["CA","CB",1],["CB","OG1",1],["CB","CG2",1]]],
    W: ["TRP",{"CB":[-0.51,-0.722,-1.247],"CG":[-2.017,-0.721,-1.246],"CD1":[-2.815,0.214,-1.787],"CD2":[-2.888,-1.742,-0.663],"NE1":[-4.127,-0.124,-1.592],"CE2":[-4.206,-1.314,-0.905],"CE3":[-2.659,-2.932,0.031],"CZ2":[-5.268,-2.092,-0.456],"CZ3":[-3.717,-3.68,0.463],"CH2":[-5.019,-3.265,0.222]},[["CA","CB",1],["CB","CG",1],["CG","CD1",2],["CG","CD2",1],["CD1","NE1",1],["CD2","CE2",2],["CD2","CE3",1],["NE1","CE2",1],["CE2","CZ2",1],["CE3","CZ3",2],["CZ2","CH2",2],["CZ3","CH2",1]]],
    Y: ["TYR",{"CB":[-0.51,-0.721,-1.248],"CG":[-2.017,-0.721,-1.248],"CD1":[-2.707,0.316,-1.847],"CD2":[-2.707,-1.761,-0.653],"CE1":[-4.088,0.319,-1.848],"CE2":[-4.088,-1.76,-0.648],"CZ":[-4.783,-0.72,-1.249],"OH":[-6.141,-0.721,-1.248]},[["CA","CB",1],["CB","CG",1],["CG","CD1",2],["CG","CD2",1],["CD1","CE1",1],["CD2","CE2",2],["CE1","CZ",2],["CE2","CZ",1],["CZ","OH",1]]],
    V: ["VAL",{"CB":[-0.51,-0.72,-1.248],"CG1":[-2.04,-0.72,-1.249],"CG2":[0.0,0.0,-2.497]},[["CA","CB",1],["CB","CG1",1],["CB","CG2",1]]],
  };
  const defaults = {helix: 12, coil: 6, strand: 6, sheet: 6};
  const axes = [[1,0,0], [0,1,0], [0,0,1]];
  function frame(origin, x, y) {
    x = unit(x);
    const z = unit(cross(x, y));
    y = cross(z,x);
    return {
      project(p) { return [x,y,z].map(v => dot(sub(p, origin), v)); },
      place(p) { return [x,y,z].reduce((q, v, i) => add(q, mul(v, p[i])), origin); },
    };
  }
  const backbone = ({N, CA, C}) => frame(CA, sub(C,CA), sub(N,CA));
  const align = (from, to) => p => to.place(from.project(p));

  // Fourth point from three positions, a bond length, angle and dihedral.
  function point(a,b,c,length,angle,torsion) {
    const x = unit(sub(c,b)), z = unit(cross(sub(b,a), x)), y = cross(z,x);
    const theta = radians(angle), phi = radians(torsion);
    const radial = add(mul(y, Math.cos(phi)), mul(z, Math.sin(phi)));
    return add(c, mul(add(mul(x, -Math.cos(theta)), mul(radial, Math.sin(theta))), length));
  }
  function angles(kind, curvature, i) {
    if (kind === "helix") return [-57,-47];
    if (kind === "coil") return [-78 + curvature * Math.sin(i * 1.2), 145 - curvature * Math.cos(i*.85)];
    return [-135,135];
  }
  function next(r, psi, phi) {
    const N = point(r.N, r.CA, r.C, 1.329, 116.2, psi);
    const CA = point(r.CA, r.C, N, 1.458, 121.7, 180);
    return {N, CA, C: point(r.C, N, CA, 1.525, 111.2, phi)};
  }
  function chainShape({kind, length, curvature}) {
    let r = {N: [-.527,1.36,0], CA: [0,0,0], C: [1.525,0,0]};
    const chain = [];
    for (let i=0; i<length; i++) {
      const psi = angles(kind, curvature, i)[1];
      chain.push({...r, O: point(r.N,r.CA,r.C,1.231,120.8,psi+180)});
      r = next(r, psi, angles(kind, curvature, i+1)[0]);
    }
    return {chain, after: r};
  }
  function attachment(graph, atom, end, removed) {
    if (!atom) throw Error("Select a residue at the requested chain end.");
    const chain = [...graph.atoms.values()].filter(a => !removed.has(a.id) && a.chain === atom.chain && !a.het);
    const terminal = chain.reduce((n, a) => (end === "C" ? Math.max : Math.min)(n,a.seq), atom.seq);
    if (terminal !== atom.seq) throw Error("Select a residue at the requested chain end.");
    const row = chain.filter(a => residue(a) === residue(atom) && (!a.alt || !atom.alt || a.alt === atom.alt));
    const sites = {};
    for (const key of ["N","CA","C","O"]) {
      const matching = row.filter(a => a.name === key);
      if (matching.length > 1 || (!matching.length && key !== "O"))
        throw Error("Attachment needs one unambiguous N, CA and C at the chain end.");
      sites[key] = matching[0];
    }
    if (end === "C" && row.some(a => a.name === "OXT"))
      throw Error("This end has an OXT atom. Review the terminal atoms before attaching.");
    return {id: sites[end].id, chain: atom.chain, seq: atom.seq, end,
      coords: Object.fromEntries(Object.entries(sites).map(([key, a]) => [key, a?.p]))};
  }
  function validate(options) {
    const {kind, length, strands, sequence, code, curvature, offset, rotation} = options;
    if (!Object.hasOwn(defaults, kind) || !Number.isSafeInteger(length) || length < 1 ||
        !Number.isSafeInteger(strands) || strands < (kind === "sheet" ? 2 : 1))
      throw Error("Enter a positive residue count and at least two strands for a sheet.");
    if (![curvature,...offset,...rotation].every(Number.isFinite)) throw Error("Enter valid placement values.");
    if (!residues[code] || [...sequence].some(c => !residues[c])) throw Error("Use standard one-letter residue codes.");
    if (sequence && sequence.length !== length && sequence.length !== length * strands)
      throw Error("Enter a sequence for one strand or the full structure.");
    // Even four heavy atoms and their connectivity need at least this
    // much space in a writable coordinate file. Check before allocating.
    const size = letter => 4 + Object.keys(residues[letter][1]).length;
    const count = sequence ? [...sequence].reduce((sum,c)=>sum+size(c),0) * (sequence.length === length ? strands : 1) :
      length * strands * size(code);
    if (count * 48 > 12 * 1024 * 1024) throw Error("The template exceeds the structure file capacity.");
  }
  function preview(graph, input, resize = false) {
    const options = {kind:"helix", code:"A", sequence:"", curvature:30, parallel:false,
      offset:[0,0,0], rotation:[0,0,0], end:"", ...input};
    options.length ??= defaults[options.kind];
    options.strands = options.kind === "sheet" ? options.strands ?? 3 : 1;
    options.sequence = options.sequence.toUpperCase().replace(/\s/g,"");
    validate(options);
    const {kind, length, strands, parallel, rotation, offset, sequence, code, end} = options;
    const old = resize ? graph.fragment : null;
    if (resize && !old) throw Error("Select an inserted structure to resize it.");
    // Anchor residue positions at the attached end. A resize retains the
    // stable IDs of surviving atoms, including the target of a later link.
    const previous = old ? graph.members(old).sort((a,b) =>
      a.slot.strand-b.slot.strand || a.slot.position-b.slot.position) : [];
    const removed = new Set(previous.map(a => a.id));
    const slotKey = slot => [slot.strand,slot.position,slot.name].join(":");
    const existing = new Map(previous.map(a => [slotKey(a.slot),a]));
    const chains = new Set(graph.chains || []);
    for (const atom of graph.atoms.values()) if (!removed.has(atom.id)) chains.add(atom.chain);
    const selected = graph.selection;
    if (end && !old && new Set(selected.map(a=>a.chain)).size !== 1)
      throw Error("Select a residue at the requested chain end.");
    const terminal = end && selected.reduce((chosen,a)=>
      !chosen || (end === "C" ? a.seq > chosen.seq : a.seq < chosen.seq) ? a : chosen,null);
    const link = old ? old.attachment : end ? attachment(graph, terminal, end, removed) : null;
    if (link && !graph.atoms.has(link.id)) throw Error("The attachment atom is missing.");
    const fragment = {...options, attachment: link};
    const atoms = [], bonds = [], {chain, after} = chainShape(options);
    const first = chain[0], last = chain.at(-1);
    const midpoint = mul(add(first.CA, last.CA), .5);
    // Orient the strand axis horizontally. Reversing a strand is a proper
    // 180 degree rotation, so it cannot invert side-chain chirality.
    const direction = kind === "sheet" && length > 2 ? sub(chain[2].CA,first.CA) :
      length === 1 ? sub(first.C,first.CA) : sub(last.CA,first.CA);
    const across = kind === "sheet" ? sub(first.O, first.C) : Math.abs(unit(direction)[1]) < .95 ? axes[1] : axes[2];
    const basis = frame(midpoint, direction, across);
    let id = graph.next;
    const labels = new Map(previous.map(a => [a.slot.strand,a.chain]));
    for (let s=0; s<strands; s++) {
      const chainId = !s && link ? link.chain : labels.get(s) ?? nextChain(chains);
      chains.add(chainId);
      const start = s || !link ? 1 : link.end === "C" ? link.seq+1 : link.seq-length;
      let prev;
      for (let i=0; i<length; i++) {
        const letter = sequence ? sequence[(s*length+i) % sequence.length] : code;
        const [comp, side, links] = residues[letter], r = chain[i], local = backbone(r);
        const positions = {...r};
        for (const [key,p] of Object.entries(side)) positions[key] = local.place(p);
        const ids = {};
        for (const [name, pos] of Object.entries(positions)) {
          const [x,y,z] = basis.project(pos), sign = !parallel && s%2 ? -1 : 1;
          const p = [sign*x, y + (s-(strands-1)/2)*4.8, sign*z];
          const slot = {strand:s,position:!s && link?.end === "N" ? i-length : i,name,letter};
          const prior = existing.get(slotKey(slot));
          const keep = prior?.slot.letter === letter;
          const atomId = keep || (prior && Object.hasOwn(r,name)) ? prior.id : id--;
          const fields = keep ? prior : {name, element:name[0], chain:chainId, seq:start+i, comp};
          atoms.push({...fields, id:atomId, p, fragment, slot, ss:kind === "helix" ? "h" : kind === "coil" ? "c" : "s"});
          ids[name] = atomId;
        }
        for (const [a,b,n] of [["N","CA",1],["CA","C",1],["C","O",2],...links]) bonds.push([ids[a],ids[b],n]);
        if (prev != null) bonds.push([prev,ids.N,1]);
        if (link && !s && ((link.end === "C" && !i) || (link.end === "N" && i === length-1)))
          bonds.push([link.id, link.end === "C" ? ids.N : ids.C, 1]);
        prev = ids.C;
      }
    }
    const triad = (list, last) => {
      const segment = list.filter(a => !a.slot.strand);
      const position = (last ? segment.at(-1) : segment[0])?.slot.position;
      const points = Object.fromEntries(segment.filter(a => a.slot.position === position).map(a => [a.slot.name,a.p]));
      if (!points.N || !points.CA || !points.C) throw Error("Resizing needs an intact backbone.");
      return backbone(points);
    };
    let orient = p => p, origin = center(atoms);
    if (previous.length) {
      const tail = link?.end === "N";
      orient = align(triad(atoms,tail), triad(previous,tail));
      origin = center(previous);
      const retained = new Set(atoms.map(a=>a.id));
      const generated = new Map(bonds.map(bond=>[edge(bond[0],bond[1]),bond]));
      for (const [key,order] of graph.bonds) {
        const [a,b] = ends(key);
        if (!removed.has(a) && !removed.has(b)) continue;
        if ((removed.has(a) && !retained.has(a)) || (removed.has(b) && !retained.has(b))) {
          if (order && removed.has(a) !== removed.has(b))
            throw Error("Remove the external bond before resizing past its atom.");
          continue;
        }
        if (generated.has(key)) generated.get(key)[2] = order;
        else bonds.push([a,b,order]);
      }
    } else if (link) {
      const r = link.coords;
      const phi = angles(kind, options.curvature, 0)[0];
      const psi = r.O ? window.StructureModel.measure([r.N,r.CA,r.C,r.O].map(p => ({p}))) + 180 :
        angles(kind, options.curvature, 0)[1];
      const from = link.end === "C" ? first : after;
      const to = link.end === "C" ? next(r,psi,phi) : r;
      const map = align(backbone(from), backbone(to));
      orient = p => map(basis.place(sub(p, [0,-(strands-1)*2.4,0])));
      origin = r[link.end];
    } else {
      const target = center(selected.length ? selected : [...graph.atoms.values()]);
      const shift = sub(target,origin);
      orient = p => add(p,shift);
      origin = target;
    }
    const sameShape = old?.kind === kind && (kind !== "coil" || old.curvature === options.curvature) &&
      (kind !== "sheet" || old.parallel === parallel);
    for (const a of atoms) {
      const prior = sameShape && graph.atoms.get(a.id);
      a.p = prior ? prior.p : orient(a.p);
      rotation.forEach((angle, i) => { if (angle) a.p = rotate(a.p, origin, axes[i], angle); });
      a.p = add(a.p, offset);
    }
    return {atoms, bonds, removed, fragment, apply() {
      graph.replace(removed, atoms, bonds);
      graph.next = id;
    }};
  }
  window.StructureTemplates = {defaults, residues, preview};
})();
