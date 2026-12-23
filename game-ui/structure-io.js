// Browser-only structure I/O. Keep all source rows (including unshown atoms,
// other models and alternate locations) separate from the editable projection.
(() => {
  const {Graph, edge, ends, identity, sameAtom, contacts, radii} = window.StructureModel;
  const axes = ["x","y","z"];
  const textValue = s => !s || s === "." || s === "?" ? "" :
    /^['"]/.test(s) ? s.slice(1,-1) : s;
  const number = s => s ? Number(s.replace(/\(\d+\)$/, "")) : NaN;
  const quote = value => {
    const s = String(value);
    if (!s) return ".";
    if (!/[\s#'"]|^(?:_|;|\$|data_|save_|loop_|stop_|global_)/i.test(s)) return s;
    if (!s.includes("'") && !s.includes("\n")) return "'" + s + "'";
    if (!s.includes('"') && !s.includes("\n")) return '"' + s + '"';
    throw Error("This identifier cannot be written safely.");
  };
  const pdbError = "This edit does not fit PDB. Use Download mmCIF.";
  const invalid = "The coordinate table could not be read safely.";
  const siteFields = ("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id " +
    "label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv " +
    "pdbx_formal_charge auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num").split(" ");
  const identityFields = {
    element:["type_symbol"], name:["label_atom_id","auth_atom_id"], comp:["label_comp_id","auth_comp_id"],
    seq:["label_seq_id","auth_seq_id"], chain:["label_asym_id","auth_asym_id"],
  };
  const orders = ["","sing","doub","trip"];
  const bonded = type => /^(covale|disulf|modres|metalc)/i.test(type);
  const lower = s => s.toLowerCase();

  // CIF quotes may contain the quote character except immediately before
  // whitespace. Semicolon-delimited text can include arbitrary loop syntax.
  function* tokens(text) {
    const re = /(?:^;[^\n]*\n[\s\S]*?^;(?=\s|$))|(?:'[^'\n]*(?:'(?!\s|$)[^'\n]*)*'(?=\s|$))|(?:"[^"\n]*(?:"(?!\s|$)[^"\n]*)*"(?=\s|$))|#[^\n]*|\S+/gm;
    for (const match of text.matchAll(re)) {
      if (match[0][0] !== "#") yield {s:match[0], start:match.index, end:match.index + match[0].length};
    }
  }
  function tables(text) {
    const result = new Map(), iterator = tokens(text);
    let token, blocks = 0;
    const advance = () => token = iterator.next().value;
    const keep = new Set(["_atom_site","_atom_site_anisotrop","_struct_conn","_human_bond"]);
    const category = s => lower(s.split(".")[0]);
    const keyword = /^(?:_|data_|save_|loop_$|global_$|stop_$)/i;
    advance();
    while (token) {
      const start = token.start;
      if (/^data_/i.test(token.s)) blocks++;
      if (lower(token.s) === "loop_") {
        const tags = [];
        advance();
        while (token?.s.startsWith("_")) { tags.push(token.s); advance(); }
        if (!tags.length) throw Error(invalid);
        const name = category(tags[0]), rows = [];
        let end = start, n = 0;
        while (token && !keyword.test(token.s)) {
          if (keep.has(name)) {
            if (!(n % tags.length)) rows.push([]);
            rows.at(-1).push(token.s);
          }
          end = token.end;
          n++;
          advance();
        }
        if (!keep.has(name)) continue;
        if (n % tags.length || result.has(name) || tags.some(tag => category(tag) !== name)) throw Error(invalid);
        result.set(name, {start, end, fields:tags.map(s => s.slice(name.length+1)), rows});
      } else if (token.s.startsWith("_")) {
        const name = category(token.s), field = token.s.slice(name.length+1);
        advance();
        if (!token || keyword.test(token.s)) throw Error(invalid);
        if (keep.has(name)) {
          if (!result.has(name)) result.set(name, {start, fields:[], rows:[[]], single:true});
          const table = result.get(name);
          if (!table.single || (table.end && text.slice(table.end, start).replace(/#[^\n]*/g,"").trim()))
            throw Error(invalid);
          table.fields.push(field);
          table.rows[0].push(token.s);
          table.end = token.end;
        }
        advance();
      } else advance();
    }
    if (blocks !== 1 || !result.get("_atom_site")?.rows.length) throw Error(invalid);
    for (const table of result.values()) {
      const lookup = new Map(table.fields.map((name,i) => [lower(name),i]));
      table.get = (row,name) => textValue(row[lookup.get(lower(name))]);
    }
    return result;
  }
  function parseCif(text) {
    const source = tables(text), site = source.get("_atom_site"), ids = new Map();
    const atoms = site.rows.map((row,id) => {
      const get = key => site.get(row,key);
      const siteId = get("id") || String(id+1);
      if (ids.has(siteId)) throw Error("Atom identifiers must be unique. Check the source file.");
      ids.set(siteId,id);
      return {id, site:siteId, model:get("pdbx_PDB_model_num") || "1", p:axes.map(k => number(get("Cartn_"+k))),
        name:get("label_atom_id") || get("auth_atom_id"), element:get("type_symbol").toUpperCase(),
        seq:Number(get("label_seq_id") || get("auth_seq_id")) || 0, comp:get("label_comp_id") || get("auth_comp_id"),
        chain:get("label_asym_id") || get("auth_asym_id"), ins:get("pdbx_PDB_ins_code"), alt:get("label_alt_id"),
        het:get("group_PDB") === "HETATM", occupancy:get("occupancy"), b:get("B_iso_or_equiv"), charge:get("pdbx_formal_charge")};
    });
    const bonds = new Map(), connections = source.get("_struct_conn"), partners = new Map();
    if (connections) {
      // Match only unique sites. Unresolvable records (e.g. symmetry mates)
      // stay in the original table and are not used for editing.
      const index = new Map(), bySequence = new Map();
      for (const a of atoms) {
        const key = JSON.stringify([a.chain,a.name]);
        if (!index.has(key)) index.set(key,[]);
        index.get(key).push(a);
        const seq = key + site.get(site.rows[a.id],"label_seq_id");
        if (!bySequence.has(seq)) bySequence.set(seq,[]);
        bySequence.get(seq).push(a);
      }
      for (const row of connections.rows) {
        const get = k => connections.get(row,k);
        if ([1,2].some(i=>!["","1_555"].includes(get("ptnr"+i+"_symmetry")))) {
          partners.set(row,[]);
          continue;
        }
        const matches = [1,2].map(i => {
          const prefix = "ptnr"+i+"_";
          const key = JSON.stringify([get(prefix+"label_asym_id"),get(prefix+"label_atom_id")]);
          const seq = get(prefix+"label_seq_id");
          const alt = get("pdbx_"+prefix+"label_alt_id"), model = get("pdbx_"+prefix+"PDB_model_num");
          const ins = get("pdbx_"+prefix+"PDB_ins_code");
          const subset = seq ? bySequence.get(key+seq) : index.get(key);
          return (subset || []).filter(a => (!alt || alt === a.alt) && (!model || model === a.model) && (!ins || ins === a.ins) &&
            ["label_seq_id","auth_seq_id","label_comp_id","auth_asym_id"].every(field =>
              !get(prefix+field) || get(prefix+field) === site.get(site.rows[a.id],field)));
        });
        // An incomplete identifier may resolve to several residues in one
        // frame. Do not turn those ambiguous rows into a mesh of new bonds.
        const byFrame = matches.map(list=>{
          const groups = new Map();
          for (const atom of list) {
            if (!groups.has(atom.model)) groups.set(atom.model,new Map());
            const group = groups.get(atom.model);
            group.set(atom.alt,group.has(atom.alt) ? null : atom);
          }
          return groups;
        });
        const pairs = [];
        for (const [model,first] of byFrame[0]) for (const a of first.values()) {
          const second = byFrame[1].get(model);
          if (!a || !second) continue;
          const candidates = a.alt ? [second.get(a.alt),second.get("")] : second.values();
          for (const b of candidates) {
            if (!b || a.id === b.id) continue;
            pairs.push([a.id,b.id]);
            if (bonded(get("conn_type_id")))
              bonds.set(edge(a.id,b.id), Math.max(1,orders.indexOf(lower(get("pdbx_value_order")).slice(0,4))));
          }
        }
        partners.set(row,pairs);
      }
    }
    const overrides = new Map(), table = source.get("_human_bond");
    for (const row of table?.rows || []) {
      const [a,b] = [1,2].map(i => ids.get(table.get(row,"atom_id_"+i)));
      const raw = table.get(row,"value_order");
      if (a == null || b == null || a === b || atoms[a].model !== atoms[b].model || !/^[0-3]$/.test(raw))
        throw Error("Check the bond records in this structure.");
      if (overrides.has(edge(a,b))) throw Error("A bond is listed more than once.");
      overrides.set(edge(a,b),Number(raw));
    }
    return {text,format:"cif",source,atoms,bonds,overrides,partners};
  }
  function parsePdb(text) {
    const lines = text.split(/\r\n|\n|\r/), atoms = [], lookup = new Map(), bonds = new Map(), overrides = new Map();
    const records = new Map(), frames = [], connections = [], remarks = [];
    let frame = -1;
    for (const [lineIndex,line] of lines.entries()) {
      if (line.startsWith("MODEL ")) {
        frame = frames.length;
        frames.push(line.slice(6).trim() || String(frame+1));
      } else if (line.startsWith("ENDMDL")) frame = -1;
      else if (/^(ATOM  |HETATM)/.test(line)) {
        if (!frames.length) frames.push("1");
        const ordinal = Math.max(0,frame), id = atoms.length;
        const serial = Number(line.slice(6,11)), name = line.slice(12,16).trim();
        if (!Number.isSafeInteger(serial) || serial < 1 || !name || lookup.has(ordinal+":"+serial)) throw Error(invalid);
        const inferred = line.slice(12,14).trim().replace(/^\d/, "") || name[0];
        const atom = {id, site:String(id+1), model:frames[ordinal], ordinal, serial, name,
          element:(line.slice(76,78).trim() || inferred).toUpperCase(), chain:line.slice(21,22).trim(),
          seq:Number(line.slice(22,26)), comp:line.slice(17,20).trim(), alt:line.slice(16,17).trim(),
          ins:line.slice(26,27).trim(), p:[30,38,46].map(i => number(line.slice(i,i+8).trim())),
          het:line.startsWith("HETATM"), occupancy:line.slice(54,60).trim(), b:line.slice(60,66).trim(),
          charge:line.slice(78,80).trim().replace(/^(\d)([+-])$/,"$2$1")};
        atoms.push(atom);
        records.set(lineIndex,id);
        lookup.set(ordinal+":"+serial,id);
      } else if (line.startsWith("CONECT")) connections.push({line,frame,lineIndex});
      else if (line.startsWith("REMARK 950 HUMAN BOND ")) remarks.push(line);
      else if (/^(ANISOU|SIGATM|SIGUIJ)/.test(line)) {
        const id = lookup.get(Math.max(0,frame)+":"+Number(line.slice(6,11)));
        if (id != null) records.set(lineIndex,id);
      }
    }
    if (!atoms.length || new Set(frames).size !== frames.length) throw Error(invalid);
    for (const {line,frame} of connections) {
      for (const m of frame < 0 ? frames.keys() : [frame]) {
        const a = lookup.get(m+":"+Number(line.slice(6,11))), counts = new Map();
        if (a == null) continue;
        for (let i=11; i<31; i+=5) {
          const field = line.slice(i,i+5).trim();
          const b = field && lookup.get(m+":"+Number(field));
          if (!field || b == null || a === b) continue;
          counts.set(b, (counts.get(b) || 0)+1);
        }
        for (const [b,n] of counts) bonds.set(edge(a,b), Math.min(3,Math.max(n,bonds.get(edge(a,b)) || 0)));
      }
    }
    for (const line of remarks) {
      const [, , , ,m,x,y,n,extra] = line.trim().split(/\s+/);
      const a = lookup.get((Number(m)-1)+":"+x), b = lookup.get((Number(m)-1)+":"+y);
      if (extra || a == null || b == null || a === b || !/^[0-3]$/.test(n) || overrides.has(edge(a,b)))
        throw Error("Check the bond records in this structure.");
      overrides.set(edge(a,b),Number(n));
    }
    return {text,format:"pdb",lines,records,atoms,bonds,overrides};
  }
  function read(text, format) {
    const doc = (format === "pdb" ? parsePdb : parseCif)(text.replace(/^\uFEFF/,""));
    doc.models = [...new Set(doc.atoms.map(a => a.model))];
    if (doc.atoms.some(a => !a.p.every(x => Number.isFinite(Math.fround(x))) || !Number.isSafeInteger(a.seq)))
      throw Error(invalid);
    return doc;
  }
  const pointKey = p => p.map(x => x.toFixed(4)).join(",");
  // 3Dmol may omit alternate locations, and its per-atom records do not
  // consistently carry occupancy. Associate by model, coordinates and site
  // identity, never by position in a filtered display list.
  function sourceSites(doc, frame, rendered) {
    const model = doc.models[frame];
    if (!model) throw Error("The active model is unavailable.");
    const candidates = doc.atoms.filter(a => a.model === model);
    const sites = new Map(), matched = new Map();
    for (const a of candidates) {
      const key = pointKey(a.p);
      if (!sites.has(key)) sites.set(key,[]);
      sites.get(key).push(a);
    }
    for (const atom of rendered) {
      const matching = sites.get(pointKey([atom.x,atom.y,atom.z]));
      if (!matching?.length) continue;
      const ordinal = matching.findIndex(a => doc.format === "pdb" ? a.serial === atom.serial : a.id === atom.serial);
      const named = matching.findIndex(a=>a.name === atom.atom && (!atom.altLoc || a.alt === atom.altLoc.trim()));
      const [a] = matching.splice(ordinal >= 0 ? ordinal : Math.max(0,named),1);
      matched.set(atom,a);
    }
    return {model,candidates,matched};
  }
  function workingCopy(doc, frame, rendered = [], chains = null, marked = [], annotations = window.rfSecondaryStructure) {
    const {model,candidates,matched} = sourceSites(doc,frame,rendered);
    const byIndex = new Map(), labels = new Map(), marks = new Set(marked), secondary = new Map();
    const highlighted = new Set(), assignments = new Map();
    for (const [atom,a] of matched) {
      byIndex.set(atom.index,a.id);
      labels.set(a.id,atom.lchain || atom.chain);
      // Each Results document indexes its own rendered atoms in a WeakMap.
      // Look up the source assignment before switching to working-copy IDs.
      const assignment = annotations?.get(atom);
      if (assignment || atom.ss) secondary.set(a.id,assignment?.ss || atom.ss);
      if (assignment) assignments.set(a.id,assignment);
      if (marks.has(atom)) highlighted.add(a.id);
    }
    const atoms = chains ? candidates.filter(a => chains.includes(doc.format === "pdb" ? labels.get(a.id) || a.chain : a.chain)) : candidates;
    if (!atoms.length) throw Error("This view has no editable atoms.");
    const valid = new Set(atoms.map(a => a.id)), bonds = new Map();
    for (const atom of rendered) {
      const a = byIndex.get(atom.index);
      if (!valid.has(a)) continue;
      (atom.bonds || []).forEach((index,i) => {
        const b = byIndex.get(index);
        if (valid.has(b) && a !== b) bonds.set(edge(a,b), atom.bondOrder?.[i] || 1);
      });
    }
    for (const map of [doc.bonds,doc.overrides]) for (const [key,n] of map) {
      if (ends(key).every(id => valid.has(id))) bonds.set(key,n);
    }
    const graph = new Graph(atoms.map(a=>secondary.has(a.id) ? {...a,ss:secondary.get(a.id)} : a),bonds);
    graph.chains = new Set(candidates.map(a => a.chain));
    graph.highlighted = highlighted;
    graph.assignments = assignments;
    graph.model = model;
    return graph;
  }
  function merge(doc, graph) {
    const atoms = new Map(), bonds = new Map(), overrides = new Map();
    let site = 0, serial = 0;
    const ids = new Set();
    for (const a of doc.atoms) {
      ids.add(a.site);
      if (/^\d+$/.test(a.site) && Number.isSafeInteger(+a.site)) site = Math.max(site,+a.site);
      serial = Math.max(serial, a.serial || 0);
      const current = graph.original.has(a.id) ? graph.atoms.get(a.id) : a;
      if (current) atoms.set(a.id,current);
    }
    if (!Number.isSafeInteger(site + graph.atoms.size + 1)) site = 0;
    for (const [id,a] of graph.atoms) if (id < 0) {
      do { site++; } while (ids.has(String(site)));
      atoms.set(id,{...a, model:graph.model, site:String(site), serial:++serial});
    }
    for (const [key,n] of doc.bonds) if (ends(key).every(i => atoms.has(i))) bonds.set(key,n);
    for (const [key,n] of doc.overrides) if (ends(key).every(i => atoms.has(i))) overrides.set(key,n);
    // Carry moved bonds across changes in the distance-based drawing heuristic.
    for (const [key,n] of graph.bonds) {
      if (graph.initialBonds.get(key) !== n || ends(key).some(id => !sameAtom(graph.original.get(id),atoms.get(id))))
        overrides.set(key,n);
    }
    // A new close contact must not silently turn into a bond on reopening.
    // Use the bundled viewer's radii plus its tolerance and PDB rounding.
    const changed = graph.changedAtoms();
    if (changed.length) {
      const radius = element => window.$3Dmol?.bondLength?.(element[0]+element.slice(1).toLowerCase()) ??
        radii[element] ?? .77;
      for (const [a,b,d] of contacts(graph.atoms,changed,5)) {
        if (d > radius(a.element)+radius(b.element)+.252) continue;
        const key = edge(a.id,b.id);
        if (!graph.bonds.has(key)) overrides.set(key,0);
      }
    }
    for (const [key,n] of overrides) {
      if (n) bonds.set(key,n);
      else bonds.delete(key);
    }
    return {atoms,bonds,overrides};
  }
  const rowText = row => row.map(v => v.startsWith(";") ? "\n"+v+"\n" : v).join(" ").trim();
  const header = (name,fields) => "loop_\n"+fields.map(f => name+"."+f).join("\n")+"\n";
  function loop(name, fields, rows) {
    return rows.length ? header(name,fields) + rows.map(rowText).join("\n") + "\n" : "";
  }
  function atomFields(a, entity = ".") {
    const values = {
      group_pdb:a.het ? "HETATM" : "ATOM", id:a.site, label_alt_id:a.alt || ".", label_entity_id:entity,
      pdbx_pdb_ins_code:a.ins || "?", occupancy:a.occupancy || "1.00", b_iso_or_equiv:a.b || "0.00",
      pdbx_formal_charge:a.charge || "?", pdbx_pdb_model_num:a.model,
    };
    for (const k of identity) for (const f of identityFields[k]) values[f] = a[k];
    axes.forEach((k,i) => values["cartn_"+k] = a.p[i]);
    return values;
  }
  const atomRow = (a, fields, entity) => {
    const values = atomFields(a,entity);
    return fields.map(field => quote(values[lower(field)] ?? "."));
  };
  function updateRow(a,original,row,fields,entities) {
    if (sameAtom(a,original)) return row;
    const patch = {};
    for (const k of identity) if (a[k] !== original[k]) {
      for (const field of identityFields[k]) patch[field] = a[k];
    }
    if (a.chain !== original.chain) patch.label_entity_id = entities.get(a.chain) || ".";
    axes.forEach((k,i) => { if (a.p[i] !== original.p[i]) patch["cartn_"+k] = a.p[i]; });
    return fields.map((f,i) => Object.hasOwn(patch,lower(f)) ? quote(patch[lower(f)]) : row[i]);
  }
  function connections(doc, data) {
    const old = doc.source?.get("_struct_conn");
    const fields = old?.fields.slice() || ["id","conn_type_id"];
    const partners = ["label_asym_id","label_comp_id","label_seq_id","label_atom_id","auth_seq_id","auth_asym_id"];
    const required = ["pdbx_value_order", ...[1,2].flatMap(i => [
      ...partners.map(field => "ptnr"+i+"_"+field),
      "pdbx_ptnr"+i+"_label_alt_id","pdbx_ptnr"+i+"_PDB_ins_code","pdbx_ptnr"+i+"_PDB_model_num",
    ])];
    const known = new Set(fields.map(lower));
    for (const field of required) if (!known.has(lower(field))) fields.push(field);
    const rows = [], written = new Set(), ids = new Set(old?.rows.map(row=>old.get(row,"id")));
    function pair(a,b,order,row = [],duplicate = false) {
      const values = {};
      for (const [i,atom] of [[1,a],[2,b]]) {
        const prefix = "ptnr"+i+"_", site = doc.source?.get("_atom_site");
        const oldSite = site?.rows[atom.id], original = doc.atoms[atom.id];
        for (const field of partners) {
          const k = field.endsWith("seq_id") ? "seq" : field.endsWith("asym_id") ? "chain" :
            field.endsWith("atom_id") ? "name" : "comp";
          if (!row.length || original?.[k] !== atom[k])
            values[prefix+field] = oldSite && original[k] === atom[k] ? site.get(oldSite,field) || "." : atom[k];
        }
        if (!row.length) {
          values["pdbx_"+prefix+"label_alt_id"] = atom.alt || ".";
          values["pdbx_"+prefix+"pdb_ins_code"] = atom.ins || "?";
        }
        values["pdbx_"+prefix+"pdb_model_num"] = atom.model;
      }
      if (order) values.pdbx_value_order = orders[order];
      if (!row.length || duplicate) {
        let id;
        do { id = "edit"+(++serial); } while (ids.has(id));
        values.id = id;
        if (!row.length) values.conn_type_id = "covale";
        ids.add(id);
      }
      return fields.map((field,i) => Object.hasOwn(values,lower(field)) ? quote(values[lower(field)]) : row[i] ?? ".");
    }
    let serial = 0;
    for (const row of old?.rows || []) {
      const pairs = doc.partners.get(row);
      const covalent = bonded(old.get(row,"conn_type_id"));
      const change = key => covalent && data.overrides.has(key) &&
        data.overrides.get(key) !== (doc.overrides.get(key) ?? doc.bonds.get(key));
      const affected = pairs.some(([i,j]) => !data.atoms.has(i) || !data.atoms.has(j) ||
        [i,j].some(k => identity.some(f => doc.atoms[k][f] !== data.atoms.get(k)[f])) ||
        change(edge(i,j)));
      if (!affected) {
        rows.push(fields.map((_,i) => row[i] ?? "."));
        if (covalent) for (const ids of pairs) written.add(edge(...ids));
        continue;
      }
      let used = false;
      for (const [i,j] of pairs) {
        const a = data.atoms.get(i), b = data.atoms.get(j), key = edge(i,j);
        if (!a || !b || (covalent && data.overrides.get(key) === 0)) continue;
        rows.push(pair(a,b,change(key) ? data.overrides.get(key) : null,row,used));
        used = true;
        if (covalent) written.add(key);
      }
    }
    for (const [key,order] of data.bonds) {
      if (written.has(key) || (!data.overrides.has(key) && doc.format === "cif")) continue;
      const [a,b] = ends(key).map(id => data.atoms.get(id));
      rows.push(pair(a,b,order));
    }
    return loop("_struct_conn",fields,rows);
  }
  function writeCif(doc,data,model) {
    const source = doc.source, site = source?.get("_atom_site"), entities = new Map();
    const fields = site?.fields.slice() || siteFields.slice();
    const known = new Set(fields.map(lower));
    if (!known.has("id")) fields.push("id");
    // A sparse coordinate table may use only author labels. Add a field
    // only if no existing column can represent the corresponding edit.
    for (const [key,names] of Object.entries(identityFields)) {
      if (names.some(name=>known.has(name))) continue;
      for (const atom of data.atoms.values()) if (atom[key] !== doc.atoms[atom.id]?.[key]) {
        fields.push(names[0]);
        break;
      }
    }
    for (const a of doc.atoms) {
      const entity = site?.get(site.rows[a.id],"label_entity_id");
      if (entity) entities.set(a.chain,entity);
    }
    const rows = [];
    let output = [...data.atoms.values()];
    // Readers enumerate frames by the first occurrence of their model ID.
    // If the user replaced all the original sites, or removed the leading
    // site of an interleaved frame, keep that frame in its original slot.
    // All rows before its first source site belong to unaffected models.
    const first = doc.atoms.findIndex(a=>a.model === model);
    if (first >= 0 && output[first]?.model !== model) {
      const active = output.filter(a=>a.model === model);
      if (!active.length) throw Error(invalid);
      output = output.slice(0,first).concat(active,output.slice(first).filter(a=>a.model !== model));
    }
    for (const atom of output) {
      const row = site?.rows[atom.id];
      if (!row) rows.push(atomRow(atom,fields,entities.get(atom.chain)));
      else {
        const edited = updateRow(atom,doc.atoms[atom.id],row,site.fields,entities);
        const additional = fields.slice(site.fields.length);
        rows.push(additional.length ? [...edited,...atomRow(atom,additional)] : edited);
      }
    }
    const overrides = doc.format === "cif" ? data.overrides : new Map([...data.bonds,...data.overrides]);
    const links = Array.from(overrides, ([key,n]) =>
      [...ends(key).map(i => quote(data.atoms.get(i).site)),String(n)]);
    const replacements = new Map([
      ["_atom_site",loop("_atom_site",fields,rows)], ["_struct_conn",connections(doc,data)],
      ["_human_bond",loop("_human_bond",["atom_id_1","atom_id_2","value_order"],links)],
    ]);
    const aniso = source?.get("_atom_site_anisotrop");
    if (aniso) {
      const alive = new Map(Array.from(data.atoms.values(),a => [a.site,a]));
      const kept = [];
      for (const row of aniso.rows) {
        const atom = alive.get(aniso.get(row,"id"));
        if (atom) kept.push(updateRow(atom, doc.atoms[atom.id], row, aniso.fields.map(f => f.replace(/^pdbx_/i,"")), entities));
      }
      replacements.set("_atom_site_anisotrop",loop("_atom_site_anisotrop",aniso.fields,kept));
    }
    let text = source ? doc.text : "data_edited\n#\n";
    // Replace only the affected loops. Preserve unrecognized categories,
    // quoted tokens, multiline strings, annotations and original row order.
    for (const [name,table] of [...(source || [])].sort((a,b) => b[1].start-a[1].start)) {
      if (!replacements.has(name)) continue;
      text = text.slice(0,table.start) + replacements.get(name) + text.slice(table.end);
      replacements.delete(name);
    }
    if (doc.format === "pdb") {
      const metadata = [], tensors = [];
      for (const [i,line] of doc.lines.entries()) {
        if (!line || /^(ATOM  |HETATM|CONECT|MODEL |END|REMARK 950 HUMAN BOND )/.test(line)) continue;
        const id = doc.records.get(i);
        if (id == null) metadata.push(line);
        else if (data.atoms.has(id)) {
          const atom = data.atoms.get(id);
          if (line.startsWith("ANISOU")) {
            const tensor = Array.from({length:6},(_,j)=>line.slice(28+j*7,35+j*7).trim());
            if (tensor.every(v=>/^[+-]?\d+$/.test(v))) {
              tensors.push([atom.site,...tensor.map(v=>String(Number(v)/10000))]);
              continue;
            }
          }
          metadata.push(pdbAtom(atom,line,doc.atoms[id]));
        }
      }
      if (tensors.length) text += loop("_atom_site_anisotrop",[
        "id","U[1][1]","U[2][2]","U[3][3]","U[1][2]","U[1][3]","U[2][3]",
      ],tensors);
      if (metadata.length) text += "_human_pdb_header.records\n;\n"+metadata.map(line => " "+line).join("\n")+"\n;\n#\n";
    }
    for (const value of replacements.values()) if (value) text += "\n#\n"+value+"#\n";
    return text;
  }
  function fixed(value, width, right = true) {
    const s = String(value);
    if (s.length > width || !/^[ -~]*$/.test(s)) throw Error(pdbError);
    return right ? s.padStart(width) : s.padEnd(width);
  }
  function pdbAtom(a, old, original) {
    if (old && sameAtom(a,original)) return old;
    if (!Number.isSafeInteger(a.serial) || a.serial < 1 || !Number.isInteger(a.seq) ||
        !a.name || !a.comp || !a.element) throw Error(pdbError);
    let line = old || (a.het ? "HETATM" : "ATOM  ")+fixed(a.serial,5);
    const put = (start, value) => {
      line = line.padEnd(start," ").slice(0,start) + value + line.slice(start+value.length);
    };
    if (!old || original.name !== a.name || original.element !== a.element) {
      const pad = a.name.length < 4 && a.element.length < 2 && !/^\d/.test(a.name);
      put(12, fixed((pad ? " " : "")+a.name,4,false));
      put(76, fixed(a.element,2));
    }
    if (!old || original.comp !== a.comp) put(17,fixed(a.comp,3));
    if (!old || original.chain !== a.chain) put(21,fixed(a.chain,1));
    if (!old || original.seq !== a.seq) put(22,fixed(a.seq,4));
    if (!old || /^(ATOM  |HETATM)/.test(old)) a.p.forEach((v,i) => {
      if (!old || original.p[i] !== v) put(30+8*i,fixed(v.toFixed(3),8));
    });
    if (!old) {
      put(16,fixed(a.alt || "",1));
      put(26,fixed(a.ins || "",1));
      if (![a.occupancy,a.b,a.charge].every(v=>!v || Number.isFinite(Number(v)))) throw Error(pdbError);
      put(54,fixed(Number(a.occupancy || "1").toFixed(2),6));
      put(60,fixed(Number(a.b || "0").toFixed(2),6));
      const n = Number(a.charge || 0);
      if (n) put(78,fixed(Math.abs(n)+(n < 0 ? "-" : "+"),2));
    }
    return line;
  }
  function pdbLinks(atoms,bonds,model,changed) {
    const links = new Map(), lines = [];
    for (const [key,n] of bonds) {
      const [a,b] = ends(key).map(id => atoms.get(id));
      if (a.model !== model || !n) continue;
      for (const [x,y] of [[a,b],[b,a]]) {
        if (changed && !changed.has(x.serial)) continue;
        if (!links.has(x.serial)) links.set(x.serial,[]);
        links.get(x.serial).push(fixed(y.serial,5).repeat(n));
      }
    }
    for (const [serial,neighbors] of links) {
      let line = "";
      for (const group of neighbors) {
        // Repeated targets specify the order. Keep each set on one line.
        if (line.length+group.length > 20) {
          lines.push("CONECT"+fixed(serial,5)+line);
          line = "";
        }
        line += group;
      }
      if (line) lines.push("CONECT"+fixed(serial,5)+line);
    }
    return lines;
  }
  function writePdb(doc,data) {
    const {atoms,bonds,overrides} = data, multi = doc.models.length > 1 || doc.models[0] !== "1";
    if (doc.format !== "pdb") {
      let serial = 0;
      for (const [id,a] of atoms) atoms.set(id,{...a, serial:++serial});
    }
    const lines = [], remarks = [];
    for (const [key,n] of overrides) {
      const [a,b] = ends(key).map(id => atoms.get(id));
      remarks.push("REMARK 950 HUMAN BOND "+[doc.models.indexOf(a.model)+1,a.serial,b.serial,n].join(" "));
    }
    if (doc.format !== "pdb") {
      for (const remark of remarks) lines.push(remark);
      for (const model of doc.models) {
        if (multi && !/^\d{1,4}$/.test(model)) throw Error(pdbError);
        if (multi) lines.push("MODEL     "+fixed(model,4));
        for (const a of atoms.values()) if (a.model === model) lines.push(pdbAtom(a));
        lines.push(...pdbLinks(atoms,bonds,model));
        if (multi) lines.push("ENDMDL");
      }
      return [...lines,"END",""].join("\n");
    }
    // Preserve the original order, line endings, header and unaffected
    // CONECT text. A global CONECT can span repeated serials in an ensemble.
    // Only the affected serials need model-specific replacement records.
    const changed = new Set();
    for (const key of new Set([...doc.bonds.keys(),...bonds.keys()])) {
      if (doc.bonds.get(key) !== bonds.get(key)) {
        for (const id of ends(key)) changed.add((atoms.get(id) || doc.atoms[id]).serial);
      }
    }
    let frame = 0, flushed = false, emitted = false;
    const flush = () => {
      if (flushed) return;
      const model = doc.models[frame];
      for (const a of atoms.values()) if (a.id < 0 && a.model === model) lines.push(pdbAtom(a));
      for (const line of pdbLinks(atoms,bonds,model,changed)) lines.push(line);
      flushed = true;
    };
    for (const [i,line] of doc.lines.entries()) {
      if (line.startsWith("MODEL ")) flushed = false;
      if (line.startsWith("REMARK 950 HUMAN BOND ")) continue;
      if (line.startsWith("CONECT") && changed.has(Number(line.slice(6,11)))) continue;
      if (!emitted && /^(ATOM  |HETATM|MODEL )/.test(line)) {
        for (const remark of remarks) lines.push(remark);
        emitted = true;
      }
      if (/^END|^MASTER/.test(line) || (i === doc.lines.length-1 && !line)) flush();
      if (line.startsWith("ENDMDL")) frame++;
      if (doc.records.has(i)) {
        const id = doc.records.get(i);
        if (atoms.has(id)) lines.push(pdbAtom(atoms.get(id),line,doc.atoms[id]));
      } else lines.push(line);
    }
    flush();
    return lines.join(doc.text.includes("\r\n") ? "\r\n" : "\n");
  }
  function write(doc,graph,format) {
    const data = merge(doc,graph);
    return format === "pdb" ? writePdb(doc,data) : writeCif(doc,data,graph.model);
  }
  // The same frame map is used by the main viewer for local ensembles and
  // edited files. The source stays in memory and is never posted on open.
  function display(doc) {
    const spans = new Map(), bodies = new Map();
    for (const a of doc.atoms) {
      if (!spans.has(a.model)) {
        spans.set(a.model,[]);
        bodies.set(a.model,[]);
      }
      const ranges = spans.get(a.model);
      if (ranges.at(-1) === a.id-1) ranges[ranges.length-1]++;
      else ranges.push(a.id,a.id);
      bodies.get(a.model).push(rowText(atomRow(a,siteFields))+"\n");
    }
    const head = "data_local\n"+header("_atom_site",siteFields);
    const chunks = Array.from(bodies.values(),rows => rows.join(""));
    const data = {cif:head+chunks[0], component_bonds:Array.from(new Map([...doc.bonds,...doc.overrides]),
      ([key,n]) => [...ends(key),n])};
    if (chunks.length > 1) {
      data.coordinate_models = [...spans];
      data.coordinate_model_atoms = {header:head,bodies:chunks};
    }
    return data;
  }
  function fromAtoms(rendered) {
    const bonds = new Map(), atoms = rendered.map((a,id) => {
      for (const [i,to] of (a.bonds || []).entries()) bonds.set(edge(id,to),a.bondOrder?.[i] || 1);
      return {id,site:String(id+1), model:"1", p:[a.x,a.y,a.z], chain:a.chain || "A", seq:a.resi || 1,
        element:a.elem.toUpperCase(), name:a.atom || a.elem+(id+1), comp:a.resn || "CAG", het:true};
    });
    return {atoms,format:"generated",models:["1"],bonds,overrides:new Map(bonds)};
  }
  window.StructureIO = {read,sourceSites,workingCopy,write,display,fromAtoms};
})();
