// A recovery record is local to this origin and keyed by the original
// document, model and editable subset. Never store a path, a URL, the
// source document, a file handle or a server session in this database.
(() => {
  "use strict";
  // A downloaded draft can cross browser profiles and addresses. Include
  // only committed changes and view settings. The original is required.
  const fileLimit = 32 * 1024 * 1024;
  const scopes = ["atom","multiple","residue","chain","segment"];
  const isRecord = value => !!value && typeof value==="object" && !Array.isArray(value);
  const tooLarge = () => new DOMException("Draft too large.", "QuotaExceededError");
  const atomKeys = new Set(["id","p","site","model","ordinal","serial","name","element","seq","comp",
    "chain","ins","alt","het","occupancy","b","charge","ss","slot","fragment"]);
  function checkFields(value, depth=0) {
    ensure(depth<=5);
    if (value==null || typeof value==="boolean") return;
    if (typeof value==="number") return ensure(Number.isFinite(value));
    if (typeof value==="string") return ensure(value.length<=65536 && !/[\u0000-\u001f]/.test(value));
    if (Array.isArray(value)) {
      ensure(value.length<=32);
      for (const item of value) checkFields(item,depth+1);
      return;
    }
    ensure(isRecord(value) && Object.keys(value).length<=128);
    for (const [key,field] of Object.entries(value)) {
      ensure(!["__proto__","prototype","constructor"].includes(key));
      checkFields(field,depth+1);
    }
  }

  async function fileDigest(contents) {
    const bytes = new TextEncoder().encode(JSON.stringify(contents));
    if (bytes.length>fileLimit) throw tooLarge();
    const sum = await crypto.subtle.digest("SHA-256",bytes);
    return Array.from(new Uint8Array(sum),n=>n.toString(16).padStart(2,"0")).join("");
  }

  async function downloadDraft(graph, source, scope, view) {
    const record = pack(graph);
    ensure(record.steps.length && scopes.includes(scope));
    const refs = new Map();
    const atomValue = value => {
      if (!value) return null;
      const atom = Object.fromEntries(Object.entries(value).filter(([key])=>atomKeys.has(key)));
      if (atom.fragment) {
        if (!refs.has(atom.fragment)) refs.set(atom.fragment,refs.size);
        atom.fragment = refs.get(atom.fragment);
      }
      return atom;
    };
    const steps = record.steps.map(step=>({
      before:[...step.before], after:[...step.after], bonds:step.bonds,
      atoms:step.atoms.map(([id,atom])=>[id,atomValue(atom)]),
    }));
    const payload = {source,scope,view,fragments:[...refs.keys()],
      history:{...record,selected:[...record.selected],steps}};
    const sha256 = await fileDigest(payload);
    const blob = new Blob([JSON.stringify({format:"human-editor-draft",version:1,sha256,payload})],
      {type:"application/json"});
    if (blob.size>fileLimit) throw tooLarge();
    return blob;
  }

  async function readDraft(base, source, file) {
    if (file.size>fileLimit) throw tooLarge();
    const envelope = JSON.parse(new TextDecoder("utf-8",{fatal:true}).decode(await file.arrayBuffer()));
    ensure(envelope?.format==="human-editor-draft" && envelope.version===1 && isRecord(envelope.payload));
    const {payload} = envelope;
    // A checksum detects damaged files. It does not authenticate a sender.
    ensure(typeof envelope.sha256==="string" && envelope.sha256===await fileDigest(payload));
    if (payload.source!==source) throw new DOMException("Wrong source.", "NotFoundError");
    const {history,fragments,scope,view} = payload;
    ensure(scopes.includes(scope) && Array.isArray(fragments) && Array.isArray(history?.steps) &&
      typeof history.originalWasClean==="boolean");
    checkFields(view);
    for (const fragment of fragments) {
      ensure(isRecord(fragment) && typeof fragment.kind==="string");
      checkFields(fragment);
    }
    function selection(ids) {
      ensure(Array.isArray(ids) && ids.every(Number.isSafeInteger));
      const set = new Set(ids);
      ensure(set.size===ids.length);
      return set;
    }
    history.selected = selection(history.selected);
    for (const step of history.steps) {
      ensure(isRecord(step) && Array.isArray(step.atoms));
      step.before = selection(step.before);
      step.after = selection(step.after);
      for (const row of step.atoms) {
        ensure(Array.isArray(row) && row.length===2);
        const atom = row[1];
        if (atom===null) continue;
        ensure(isRecord(atom) && Object.keys(atom).every(key=>atomKeys.has(key)));
        checkFields(atom);
        for (const [field,value] of Object.entries(atom)) {
          if (field!=="p" && field!=="slot" && value!=null) ensure(typeof value!=="object");
        }
        if (atom.slot!=null) ensure(isRecord(atom.slot) && Number.isSafeInteger(atom.slot.position));
        if (atom.fragment!=null) {
          ensure(Number.isSafeInteger(atom.fragment) && atom.fragment>=0 && atom.fragment<fragments.length &&
            atom.slot);
          atom.fragment = fragments[atom.fragment];
        }
      }
    }
    return {graph:rebuild(base,history),scope,view};
  }


  const preference = "human-enable-editor-recovery";
  const database = "human-editor-recovery";
  const maxHeaderSelection = 1024;
  const conflict = () => new DOMException("The recovery record changed.", "InvalidStateError");
  const invalid = () => new DOMException("Invalid edit history.", "DataError");
  function ensure(ok) { if (!ok) throw invalid(); }

  async function sourceKey(doc, graph, chains) {
    // The same file may be opened from a different location. Two files with
    // the same name or a different frame must never receive each other's edits.
    const connections = [...graph.initialBonds].sort(([a],[b])=>a<b ? -1 : a>b ? 1 : 0);
    const scope = JSON.stringify([doc.format,graph.model,chains ? Array.from(chains).sort() : null,
      [...graph.original.keys()],connections]);
    const content = doc.text ?? JSON.stringify(doc.atoms);
    const bytes = await new Blob([scope,"\n",content]).arrayBuffer();
    const digest = await crypto.subtle.digest("SHA-256",bytes);
    return Array.from(new Uint8Array(digest),n=>n.toString(16).padStart(2,"0")).join("");
  }

  // Store only the forward side of committed transactions. Partial drags
  // live in the display map and never enter the history. Structured cloning
  // keeps sets ordered and shared object references intact.
  function pack(graph) {
    const forward = rows => rows.map(([key,,next])=>[key,next]);
    const steps = [...graph.undo,...graph.redo.slice().reverse()].map(change=>({
      atoms:forward(change.atoms), bonds:forward(change.bonds), before:change.before, after:change.after,
    }));
    return {version:1,steps,cursor:graph.undo.length,next:graph.next,selected:new Set(graph.selected),
      originalWasClean:graph.saved === null};
  }

  function rebuild(base, record) {
    // Replay on a fresh graph. A broken record must never leave the active
    // document partially changed. Reconstruct inverses from the actual source.
    const {Graph,edge,ends} = window.StructureModel;
    ensure(record?.version===1 && Array.isArray(record.steps) && record.steps.length);
    const {steps,cursor,next,selected} = record;
    ensure(Number.isSafeInteger(cursor) && cursor>=0 && cursor<=steps.length && Number.isSafeInteger(next) && next<0);
    const graph = new Graph([...base.original.values()],base.initialBonds);
    const selection = set => {
      ensure(set instanceof Set);
      for (const id of set) ensure(graph.atoms.has(id));
      return new Set(set);
    };
    const entries = rows => {
      ensure(Array.isArray(rows) && rows.every(row=>Array.isArray(row) && row.length===2));
      const map = new Map(rows);
      ensure(map.size===rows.length);
      return map;
    };
    // Start counting references only when a deletion actually occurs. A
    // long history should not require a full graph scan per deletion.
    let references;
    const count = (key,delta) => {
      for (const id of ends(key)) references.set(id,(references.get(id) || 0)+delta);
    };
    for (const change of steps) {
      ensure(change && typeof change === "object");
      const atoms = entries(change.atoms), bonds = entries(change.bonds);
      graph.selected = selection(change.before);
      for (const [id,atom] of atoms) {
        ensure(Number.isSafeInteger(id) && (id<0 ? id>next : base.original.has(id)));
        if (atom===null) {
          ensure(graph.atoms.has(id));
          if (!references) {
            references = new Map();
            for (const key of graph.bonds.keys()) count(key,1);
          }
          continue;
        }
        ensure(atom?.id===id && Array.isArray(atom.p) && atom.p.length===3 && atom.p.every(Number.isFinite));
        ensure(["name","element","chain","comp"].every(field=>typeof atom[field]==="string") &&
          Number.isSafeInteger(atom.seq));
        if (atom.fragment) ensure(atom.slot && typeof atom.fragment==="object" && typeof atom.slot==="object");
      }
      for (const [key,value] of bonds) {
        ensure(typeof key === "string");
        const [a,b] = ends(key);
        ensure(Number.isSafeInteger(a) && Number.isSafeInteger(b) && a!==b && edge(a,b)===key &&
          (value===null || [0,1,2,3].includes(value)));
        if (value!==null) for (const id of [a,b]) ensure(atoms.has(id) ? atoms.get(id) : graph.atoms.has(id));
        if (references && (value!==null)!==graph.bonds.has(key)) count(key,value===null ? -1 : 1);
      }
      if (references) for (const [id,atom] of atoms) if (atom===null) ensure(!references.get(id));
      ensure(change.after instanceof Set);
      const index = graph.undo.length;
      graph.commit(atoms,bonds,change.after);
      ensure(graph.undo.length===index+1);
      selection(change.after);
    }
    while (graph.undo.length>cursor) graph.step(false);
    graph.selected = selection(selected);
    graph.next = next;
    // A previously saved destination might no longer exist. Never infer a
    // successful save, or reuse a registration, from a recovery record.
    if (!record.originalWasClean || !cursor) graph.saved = {};
    for (const key of ["chains","highlighted","assignments","model"]) graph[key] = base[key];
    graph.revision += base.revision;
    graph.topology += base.topology;
    return graph;
  }

  // Small metadata lives separately so opening a large file does not read
  // a second copy of the edit history. Every write or removal compares the
  // observed version inside the very same read-write transaction.
  function access(key, action="inspect", expected=null, value=null) {
    return new Promise((resolve,reject)=>{
      const opening = indexedDB.open(database,1);
      let blocked = false;
      opening.onblocked = () => { blocked = true; reject(); };
      opening.onerror = () => reject(opening.error);
      opening.onupgradeneeded = () => {
        opening.result.createObjectStore("heads");
        opening.result.createObjectStore("changes");
      };
      opening.onsuccess = () => {
        const db = opening.result;
        try {
          if (blocked) return;
          const inspect = action==="inspect";
          const tx = db.transaction(inspect ? ["heads"] : ["heads","changes"],
            inspect || action==="read" ? "readonly" : "readwrite",{durability:"strict"});
          let result, failure;
          tx.oncomplete = () => resolve(result);
          tx.onabort = () => reject(failure || tx.error);
          const heads = tx.objectStore("heads");
          const get = heads.get(key);
          get.onsuccess = () => {
            try {
              const current = get.result || null;
              if (inspect) { result = current; return; }
              if ((current?.token ?? null)!==(expected?.token ?? null)) throw conflict();
              const changes = tx.objectStore("changes");
              if (action==="read") {
                const data = changes.get(key);
                data.onsuccess = () => { result = data.result; };
              } else if (action==="delete") {
                heads.delete(key);
                changes.delete(key);
                result = null;
              } else {
                // Claiming a restored draft invalidates an older window's
                // write token, even when no further edits have been made yet.
                if (action!=="write" && !current) throw conflict();
                const meta = action==="claim" ? current : {...value.meta,time:Date.now()};
                result = {...meta,token:crypto.randomUUID()};
                heads.put(result,key);
                if (action==="write") changes.put(value.data,key);
              }
            } catch (error) { failure = error; tx.abort(); }
          };
        } catch (error) { reject(error); }
        finally { db.close(); }
      };
    });
  }

  class Recovery {
    constructor(editor) {
      this.editor = editor;
      this.root = editor.find("recovery");
      this.state = editor.find("recovery-state");
      this.note = editor.find("recovery-note");
      this.date = editor.find("recovery-date");
      this.remember = editor.find("recovery-remember");
      this.remember.checked = false;
      this.remember.onchange = () => this.rememberChoice(this.remember.checked);
      this.onHide = () => { if (document.hidden) this.viewChanged(true); };
      document.addEventListener("visibilitychange",this.onHide);
      window.addEventListener("pagehide",this.onHide);
      this.root.open = false;
      this.paint("checking");
      this.lookup();
    }
    async lookup() {
      try {
        if (!crypto.subtle || !crypto.randomUUID || !window.indexedDB) throw Error();
        this.head = null;
        // No database and no explicit opt-in yet. Do not open storage or
        // hash a file merely because a user looked at it.
        if (!indexedDB.databases || (await indexedDB.databases()).some(item=>item.name===database)) {
          if (this.closed) return;
          this.head = await access(await this.key());
        }
        if (this.closed) return;
        this.paint(this.head ? "found" : "off");
        if (this.head) this.root.open = true;
        else this.autoEnable();
      } catch (error) { this.problem(error); }
    }
    key() {
      const {doc,graph,options} = this.editor;
      return this.digest ??= sourceKey(doc,graph,options.chains);
    }
    paint(state,problem) {
      if (this.closed) return;
      this.root.dataset.state = state;
      this.state.textContent = {
        checking:"Checking…", found:"Draft available", off:"Off", ready:"On",
        writing:"Updating…", stored:"Up to date", failed:"Check recovery",
      }[state];
      const note = problem || (state==="found" ?
        "A local draft matches this file and model. Restoring here stops updates to that draft in other windows." :
        this.enabled ? "Completed edits, selection, view and history stay here until you save or discard. Download a separate backup." :
        "Keep edits, camera and history in this browser. Reopen the same file and model here to recover them.");
      // Do not repeat a live-region announcement on each selection or edit.
      if (note!==this.explanation) this.note.textContent = this.explanation = note;
      const time = new Date(Number.isFinite(this.head?.time) ? this.head.time : NaN);
      this.date.hidden = !Number.isFinite(+time);
      if (!this.date.hidden) {
        this.date.dateTime = time.toISOString();
        this.date.textContent = time.toLocaleString(document.documentElement.lang || "en");
      }
      const summary = this.editor.find("recovery-summary");
      const counts = [this.head?.undo,this.head?.redo,this.head?.selection];
      summary.hidden = !counts.every(n=>Number.isSafeInteger(n) && n>=0);
      if (!summary.hidden) {
        summary.querySelectorAll("b").forEach((node,i)=>node.textContent=counts[i].toLocaleString());
      }
      this.remember.parentElement.hidden = !this.enabled;
      const visible = state==="checking" ? [] : state==="found" ? ["recover","forget"] :
        state==="failed" ? ["retry",...(this.head ? ["forget"] : [])] :
        this.enabled ? ["disable"] : ["enable"];
      for (const control of this.root.querySelectorAll("button[data-recovery]")) {
        const action = control.dataset.recovery;
        control.hidden = action!=="export" && action!=="import" && !visible.includes(action);
      }
      this.updateTransfer();
    }
    updateTransfer() {
      const {graph} = this.editor;
      const checking = this.root.dataset.state==="checking";
      this.root.querySelector("[data-recovery=export]").disabled = checking || !(graph.undo.length || graph.redo.length);
      this.root.querySelector("[data-recovery=import]").disabled = checking;
    }
    problem(error) {
      if (this.closed) return;
      let message = "Local recovery is unavailable. Save or download a copy before leaving.";
      if (error?.name==="InvalidStateError") {
        this.head = null;
        this.owned = this.enabled = false;
        message = "Another window changed this draft. Your edits are still here. Save a separate copy.";
      } else if (error?.name==="DataError") {
        message = "This draft could not be restored. The open document is unchanged.";
      } else if (error?.name==="QuotaExceededError") {
        message = "Local storage is full. Save or download a copy before leaving.";
      }
      this.failed = true;
      this.paint("failed",message);
      if (this.enabled || this.head || error?.name==="InvalidStateError") this.root.open = true;
    }
    // Camera motion can generate many paints. Let the camera settle, then
    // update only the small header. Never reserialize a long history per frame.
    viewChanged(immediate=false) {
      if (!this.enabled || this.failed || this.closed || !this.editor.graph?.dirty ||
          this.editor.inserting || this.editor.canvas?.drag) return;
      clearTimeout(this.viewTimer);
      if (immediate) this.changed();
      else this.viewTimer = setTimeout(()=>this.changed(),300);
    }
    dispose() {
      this.closed = true;
      clearTimeout(this.viewTimer);
      document.removeEventListener("visibilitychange",this.onHide);
      window.removeEventListener("pagehide",this.onHide);
      this.remember.onchange = null;
      this.editor.find("draft-file").onchange = null;
    }
    get canKeep() {
      return !this.closed && !this.failed && this.root.dataset.state!=="checking" &&
        (!this.head || this.owned) && this.editor.graph?.dirty;
    }
    async keep() {
      if (!this.canKeep) return false;
      this.editor.canvas.tools.flushSlides();
      this.enabled = true;
      this.changed(true);
      // A queued edit can follow an in-flight write. Wait for the last
      // strict transaction, including its version check, before closing.
      while (this.writing) await this.writing;
      return this.owned && !!this.head && !this.failed;
    }
    autoEnable() {
      if (this.head || this.closed || this.failed) return;
      try {
        if (localStorage.getItem(preference)!=="on") return;
      } catch { return; }
      this.remember.checked = this.enabled = true;
      this.paint("ready");
      this.changed();
    }
    rememberChoice(on) {
      try {
        if (on) localStorage.setItem(preference,"on");
        else localStorage.removeItem(preference);
        this.remember.checked = on;
      } catch {
        this.remember.checked = !on;
        this.editor.announce("The browser could not change your recovery preference.",true);
      }
    }
    // Close and retry always write the entire record. Do not let an
    // intervening pointer or camera event downgrade a queued confirmation.
    changed(forceWrite=false) {
      if (!this.closed) this.updateTransfer();
      if (!this.enabled || this.closed || this.failed || this.restoring) return;
      clearTimeout(this.viewTimer);
      if (this.writing) {
        this.again = Math.max(this.again || 0,forceWrite ? 2 : 1);
        return;
      }
      const {graph} = this.editor;
      if (!graph.dirty && !this.head) return;
      this.writing = this.write(graph,forceWrite).finally(()=>{
        this.writing = null;
        const again = this.again;
        this.again = 0;
        if (again) this.changed(again===2);
      });
    }
    async write(graph,forceWrite) {
      try {
        const {dirty,revision} = graph;
        const view = this.editor.canvas?.tools.draftView() || this.head?.view;
        const scope = this.editor.get("scope");
        const meta = {view,scope,undo:graph.undo.length,redo:graph.redo.length,selection:graph.selected.size};
        // Small selection changes need only a header update. Compare in
        // order, since two selections of equal size can give different readings.
        const saved = this.snapshot;
        const sameGraph = dirty && !forceWrite && this.head && saved?.graph===graph && saved.revision===revision;
        const ids = Array.from(graph.selected);
        const sameSelection = sameGraph && saved.ids.length===ids.length && saved.ids.every((id,i)=>id===ids[i]);
        const update = sameGraph && (sameSelection || ids.length<=maxHeaderSelection);
        if (update && ids.length<=maxHeaderSelection) meta.ids = ids;
        if (sameSelection && this.head.scope===scope && JSON.stringify(this.head.view)===JSON.stringify(view)) {
          if (this.root.dataset.state==="writing") this.paint("stored");
          return;
        }
        this.paint("writing");
        const data = dirty && !update ? pack(graph) : null;
        const action = !dirty ? "delete" : update ? "view" : "write";
        this.head = await access(await this.key(),action,this.head,{data,meta});
        this.snapshot = this.head ? {graph,revision,ids} : null;
        this.owned = !!this.head;
        if (this.enabled && !this.again) this.paint(this.head ? "stored" : "ready");
      } catch (error) { this.problem(error); }
    }
    async clear(forget=false) {
      this.enabled = false;
      clearTimeout(this.viewTimer);
      await this.writing;
      if (this.head && (this.owned || forget)) {
        this.head = await access(await this.key(),"delete",this.head);
        this.snapshot = null;
        this.owned = false;
      }
      this.failed = false;
      this.paint(this.head ? "found" : "off");
    }
    restore(restored, scope, view) {
      const editor = this.editor;
      let camera = false;
      // refresh() also requests a write. Do not pair the incoming history
      // with the outgoing camera while the new view is being installed.
      this.restoring = true;
      try {
        editor.graph = restored;
        editor.saved = null;
        editor.saveFields(false);
        if (scopes.includes(scope)) editor.set("scope",scope);
        editor.setMode("select");
        editor.refresh();
        try { camera = !!view && editor.canvas.tools.restoreDraftView(view); }
        catch { /* Optional camera metadata must not prevent history recovery. */ }
        if (!camera) editor.canvas.fit();
      } finally { this.restoring = false; }
      editor.announce(view && !camera ? "Draft restored. The saved view was unavailable, so the structure was fitted to the screen." :
        "Local draft restored. Save a copy to keep it.");
    }
    async transfer(file) {
      const editor = this.editor;
      const ask = text => confirm((window.gameLocale || window.parent.gameLocale)?.translate(text) ?? text);
      if (!crypto.subtle) {
        editor.announce("Draft files require a secure browser connection or localhost.",true);
        return;
      }
      editor.canvas.tools.flushSlides();
      const graph = editor.graph;
      try {
        const key = await this.key();
        if (this.closed || editor.graph!==graph) return;
        if (!file) {
          const blob = await downloadDraft(graph,key,editor.get("scope"),editor.canvas.tools.draftView());
          if (this.closed || editor.graph!==graph) return;
          const url = URL.createObjectURL(blob), link = document.createElement("a");
          link.href = url;
          link.download = "working-copy.human-draft.json";
          link.click();
          setTimeout(()=>URL.revokeObjectURL(url),30000);
          editor.announce("Draft download prepared. Keep the original file to reopen it.");
          return;
        }
        const draft = await readDraft(graph,key,file);
        if (this.closed || editor.graph!==graph) return;
        if ((graph.dirty || graph.redo.length || editor.saved || this.owned) &&
            !ask("Replace the current working copy and its undo history with this draft?")) return;
        // An unclaimed browser draft belongs to its original window. Import
        // replaces only the working copy, without claiming or deleting it.
        this.restore(draft.graph,draft.scope,draft.view);
        if (this.enabled) this.changed(true);
      } catch (error) {
        const message = error.name==="QuotaExceededError" ? "Draft files must be 32 MB or smaller." :
          error.name==="NotFoundError" ? "Open the same original file, model and selection of chains before loading this draft." :
          file ? "This draft could not be restored. The open document is unchanged." :
          "Could not prepare a draft. Save a copy before leaving.";
        editor.announce(message,true);
      }
    }
    async act(action) {
      const editor = this.editor;
      const ask = text => confirm((window.gameLocale || window.parent.gameLocale)?.translate(text) ?? text);
      if (action==="enable") {
        this.enabled = true;
        this.paint("ready");
        this.changed();
      } else if (action==="disable" || action==="forget") {
        if (this.head || this.writing) {
          if (!ask("Delete this local recovery draft? The open document will stay unchanged.")) return;
        }
        await this.clear(action==="forget");
        if (action==="disable" && this.remember.checked) this.rememberChoice(false);
        if (action==="forget") this.autoEnable();
      } else if (action==="retry") {
        this.failed = false;
        this.digest = null;
        if (this.enabled) {
          this.paint("ready");
          this.changed(true);
        } else {
          this.paint("checking");
          await this.lookup();
        }
      } else if (action==="recover") {
        if ((editor.graph.dirty || editor.graph.redo.length || editor.saved) &&
            !ask("Replace the current working copy and its undo history with this draft?")) return;
        const key = await this.key(), data = await access(key,"read",this.head);
        let restored;
        try { restored = rebuild(editor.graph,data); } catch { throw invalid(); }
        // Older records keep the entire selection in the history. An
        // incomplete optional header must never prevent undo or recovery.
        const ids = this.head.ids;
        if (Array.isArray(ids) && ids.length<=maxHeaderSelection && ids.length===this.head.selection &&
            new Set(ids).size===ids.length && ids.every(id=>restored.atoms.has(id)))
          restored.selected = new Set(ids);
        this.head = await access(key,"claim",this.head);
        this.snapshot = {graph:restored,revision:restored.revision,ids:[...restored.selected]};
        this.owned = true;
        this.restore(restored,this.head.scope,this.head.view);
        this.enabled = true;
        try { this.remember.checked = localStorage.getItem(preference)==="on"; } catch { /* Per edit only. */ }
        this.paint("stored");
      }
    }
  }
  window.StructureRecovery = Object.assign(Recovery,{sourceKey,pack,rebuild,downloadDraft,readDraft});
})();
