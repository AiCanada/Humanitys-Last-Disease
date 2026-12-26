// One working copy. The desktop docks its controls alongside the main scene.
// Standalone Results supplies its own viewport and dialog.
(() => {
  const {vector, edge, measure, inspect, elements} = window.StructureModel;
  const {add, sub, mul, center, unit, rotate} = vector;
  const templates = window.StructureTemplates, io = window.StructureIO;
  const xyz = ["X","Y","Z"], basis = [[1,0,0],[0,1,0],[0,0,1]];
  const pdbHint = "PDB rounds coordinates to 0.001 Å. Use mmCIF for full precision and annotations.";
  const deviceCopies = window.deviceStructureCopies;
  const copyHint = deviceCopies
    ? "Save in Edited structures on this device. Download a backup before clearing app data."
    : "Save a new copy on the connected H.U.M.A.N service. The original stays unchanged.";
  const round = n => Number(n.toFixed(5));
  const label = a => [a.chain, a.comp, String(a.seq)+(a.ins || ""), a.name, a.alt].filter(Boolean).join(" ");
  const button = (action, text, cls = "", title = "") =>
    '<button type="button" data-action="'+action+'" class="'+cls+'"'+(title ? ' title="'+title+'" aria-label="'+title+'"' : "")+'>'+text+'</button>';
  const field = (name, caption, value = "", extra = "") =>
    '<label><span>'+caption+'</span><input autocomplete="off" data-field="'+name+'" value="'+value+'" '+extra+'></label>';
  const numeric = (name,caption,value,min = "") =>
    field(name,caption,value,'type="number" step="any" '+(min !== "" ? 'min="'+min+'"' : ""));
  const select = (name, caption, items) => '<label><span>'+caption+'</span><select data-field="'+name+'">'+
    items.map(([value,label]) => '<option value="'+value+'">'+label+'</option>').join("")+'</select></label>';
  const coords = (key,values = [0,0,0]) => '<div class="se-row se-xyz">'+
    xyz.map((c,i) => numeric(key+c,c,values[i])).join("")+'</div>';
  const path = d => '<svg width="17" height="17" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="'+d+'"/></svg>';
  const icons = {
    select:"M4 3l15 9-7 1-3 7z", move:"M12 2v20M2 12h20M9 5l3-3 3 3M9 19l3 3 3-3M5 9l-3 3 3 3M19 9l3 3-3 3",
    rotate:"M20 7v5h-5M4 17v-5h5M5 8a8 8 0 0 1 15 4M4 12a8 8 0 0 0 15 4",
    camera:"M3 7h4l2-3h6l2 3h4v13H3zM16 13a4 4 0 1 1-8 0 4 4 0 1 1 8 0",
    fit:"M3 9V3h6m6 0h6v6m0 6v6h-6m-6 0H3v-6M8 8h8v8H8z",
    focus:"M12 2v5m0 10v5M2 12h5m10 0h5M20 12a8 8 0 1 1-16 0 8 8 0 1 1 16 0M11 12h2",
    undo:"M9 5l-6 6 6 6M3 11h10q8 0 8 8", redo:"M15 5l6 6-6 6M21 11h-10q-8 0-8 8",
    full:"M3 9V3h6M15 3h6v6M21 15v6h-6M9 21H3v-6", close:"M5 5l14 14M19 5L5 19",
    panel:"M3 4h18v16H3zM14 4v16", edit:"M4 20l1-5L17 3l4 4L9 19zM14 6l4 4",
  };
  const iconButton = (action, title) => button(action, path(icons[action]), "se-icon", title);
  function layout(docked) {
    return '<header><div class="se-head"><div class="se-title">'+path(icons.edit)+
      '<strong id="se-title">Edit Structure</strong></div><span class="se-file" translate="no"></span>'+
      '<span class="se-dirty">Unsaved</span><div class="se-actions">'+
      '<button type="button" data-action="language" translate="no"></button>'+
      iconButton("undo","Undo")+iconButton("redo","Redo")+button("reset","Reset")+
      (docked ? button("close","Finish","se-primary") :
        iconButton("full","Full screen")+iconButton("panel","Toggle editing panel")+iconButton("close","Close editor"))+
      '</div></div><p class="se-language-error" role="alert" translate="no">'+
      '<span lang="fr-CA">Français indisponible. Réessayez.</span> / <span lang="en">French unavailable. Try again.</span>'+
      '</p></header><div class="se-body"><div class="se-viewport">'+
      '<div class="se-toolbar"><div class="se-actions" role="group" aria-label="Interaction mode">'+
      ["select","move","rotate","camera"].map((id,i) =>
        button(id, path(icons[id])+"<span>"+["Select","Move","Rotate","Camera"][i]+"</span>","se-mode",
          ["Select","Move","Rotate","Camera"][i])).join("")+
      '</div><div class="se-actions se-framing">'+
      button("fit",path(icons.fit)+"<span>Fit all</span>","","Fit all")+
      button("focus",path(icons.focus)+"<span>Focus</span>","","Focus")+'</div></div>'+
      '<div class="se-drawing" tabindex="0" role="group" aria-label="Editable structure">'+
      '<div class="se-gl"></div><svg class="se-gizmo" aria-hidden="true"></svg>'+
      '<div class="se-readout" translate="no"></div><div class="se-preview-label" hidden>Placement preview</div>'+
      '<div class="se-inspect"><strong class="se-measure"></strong><div class="se-lengths"></div>'+
      '<div class="se-warnings"></div></div></div><div class="se-hint"></div></div>'+
      '<aside class="se-panel"><div class="se-scroll"><div class="se-views"></div>'+
      '<details class="se-group se-recovery"><summary><span>Local recovery</span>'+
      '<span class="se-recovery-state"></span></summary><div>'+
      '<p class="se-recovery-note" role="status"></p><time class="se-recovery-date" translate="no" hidden></time>'+
      '<div class="se-recovery-summary" hidden>'+["Undo","Redo","Selected"].map(key=>
        '<span><span>'+key+'</span> <b translate="no"></b></span>').join("")+'</div>'+
      '<label class="se-recovery-future" hidden><input type="checkbox" class="se-recovery-remember">'+
        '<span>Enable recovery for future edits in this browser</span></label>'+
      '<div class="se-row">'+[["enable","Enable for this edit"],["recover","Restore draft"],
        ["retry","Check again"],["disable","Turn off recovery"],["forget","Delete draft"]].map(([key,text])=>
          '<button type="button" data-action="recovery" data-recovery="'+key+'" class="'+
          (key==="recover" ? "se-primary" : key==="forget" ? "se-danger" : "")+'" hidden>'+text+'</button>').join("")+
      '</div><div class="se-transfer">'+
      '<p>Move edits, history and view to another browser. Keep the original file. Draft files are unencrypted.</p>'+
      '<div class="se-row"><button type="button" data-action="recovery" data-recovery="export">Download draft</button>'+
      '<button type="button" data-action="recovery" data-recovery="import">Open draft file</button></div>'+
      '<input type="file" class="se-draft-file" accept=".json,application/json" hidden>'+
      '</div></div></details>'+
      '<div class="se-tabs">'+button("selection","Edit atoms")+button("insert","Insert Structure")+
      '</div><div class="se-selection">'+
      '<details class="se-group se-select-group" open><summary>Selection</summary><div>'+
      '<div class="se-row se-pick">'+select("scope","Select by",[["atom","Atom"],["multiple","Multiple atoms"],["residue","Residue"],
        ["chain","Chain"],["segment","Segment"]])+button("clear","Clear")+'</div>'+
      '<div class="se-row se-index">'+button("prev","‹","","Previous atom")+
      '<input type="range" min="0" step="1" value="0" data-field="index" aria-label="Atom in view">'+
      button("next","›","","Next atom")+'</div><p class="se-selected"></p></div></details>'+
      '<details class="se-group se-transform" open><summary>Transform</summary><div>'+
      '<div class="se-section se-rotation" hidden><div class="se-row">'+select("axis","Rotation axis",
        [["X","X"],["Y","Y"],["Z","Z"],["custom","Custom axis"]])+numeric("angle","Angle (°)",15)+'</div>'+
      '<div class="se-custom" hidden>'+coords("axis",[1,0,0])+'</div>'+button("turn","Rotate selection","se-primary")+'</div>'+
      '<div class="se-section"><div class="se-line"><strong>Position (Å)</strong><small class="se-center"></small></div>'+
      coords("at")+button("apply","Set position","se-primary")+'</div></div></details>'+
      '<details class="se-group se-atoms"><summary>Atoms &amp; Bonds</summary><div>'+
      '<div class="se-section"><div class="se-row">'+field("element","Element","C",'list="se-elements" maxlength="2"')+
      '<datalist id="se-elements">'+[...elements].map(e => '<option value="'+e+'"></option>').join("")+'</datalist>'+
      field("name","Atom name","C",'maxlength="8"')+field("chain","Chain","A",'maxlength="16"')+'</div>'+
      '<div class="se-row">'+field("comp","Residue","ALA",'maxlength="8"')+numeric("seq","Number",1)+'</div>'+
      '<div class="se-row">'+button("change","Edit atom")+button("add","Add atom")+'</div></div>'+
      '<div class="se-section"><div class="se-line"><strong>Bonds</strong><small class="se-pair"></small></div>'+
      '<div class="se-row">'+select("order","Order",[[1,"Single"],[2,"Double"],[3,"Triple"]])+
      button("bond","Set bond")+button("unlink","Remove")+'</div></div>'+
      '<div class="se-section se-row">'+button("duplicate","Duplicate")+button("delete","Delete","se-danger")+'</div>'+
      '</div></details><details class="se-group se-measurements"><summary>Measurements</summary><div>'+
      '<p>Pick 2, 3 or 4 atoms in order to measure a distance, angle or torsion.</p>'+
      '<div class="se-values"></div><p class="se-limit">Local geometry estimates only. Energy and stereochemistry checks unavailable.</p>'+
      '</div></details>'+
      '</div><div class="se-insert" hidden>'+insertionLayout()+'</div></div>'+
      '<footer class="se-footer"><p class="se-status" role="status"></p>'+
      '<details class="se-group se-history"><summary><span>History &amp; Save</span>'+
      '<span class="se-cursor" translate="no" hidden></span></summary><div>'+
      '<p class="se-steps" translate="no"></p>'+
      '<div class="se-timeline" hidden>'+
      '<input type="range" data-field="timeline" aria-label="Review history" min="0" max="0" step="1">'+
      '<div class="se-row"><select data-field="checkpoint" aria-label="Edit history" translate="no"></select>'+
      '<input type="number" inputmode="numeric" data-field="step" aria-label="Step number" min="0" max="0" step="1" hidden>'+
      button("jump","Go to step")+'</div><p class="se-step-note" translate="no" hidden></p></div>'+
      '<div class="se-row">'+button("pdb","Download PDB")+button("cif","Download mmCIF")+'</div>'+
      button("binder","Download edited binder only")+'</div></details><div class="se-save-fields" hidden>'+
      '<div class="se-row">'+field("copy","Copy name","","maxlength=80")+select("format","Format",[["cif","mmCIF"],["pdb","PDB"]])+'</div>'+
      '<p>'+copyHint+'</p>'+
      '<p class="se-format-hint" hidden>'+pdbHint+'</p></div>'+
      '<p class="se-scope" hidden>Regular downloads and saved copies include all chains and models.</p>'+
      '<div class="se-row">'+button("save","Save to Structures","se-primary")+button("discard","Discard","se-danger")+'</div>'+
      '</footer></aside></div>';
  }
  function insertionLayout() {
    return '<div class="se-row">'+select("kind","Template",[["helix","Alpha helix"],["coil","Coil"],["strand","Beta strand"],
      ["sheet","Beta sheet"]])+numeric("length","Residues",12,1)+'</div><div class="se-sheet se-row" hidden>'+
      numeric("strands","Strands",3,2)+select("arrangement","Arrangement",[["anti","Antiparallel"],["parallel","Parallel"]])+
      '</div><div class="se-coil" hidden>'+numeric("curvature","Curvature (°)",30)+'</div>'+
      '<div class="se-row">'+select("code","Residue",Object.entries(templates.residues).map(([code,[name]])=>[code,name]))+
      field("sequence","Sequence (optional)","","spellcheck=false")+'</div>'+
      select("end","Placement",[["","Independent"],["C","Attach to C-terminus"],["N","Attach to N-terminus"]])+
      '<div class="se-section"><strong>Offset (Å)</strong>'+coords("shift")+
      '<strong>Orientation (°)</strong>'+coords("pose")+'</div>'+
      '<p class="se-size"></p><div class="se-row">'+button("place","Insert","se-primary")+button("cancel","Cancel")+'</div>'+
      '<div class="se-resize se-section">'+button("resize","Resize selected structure")+'</div>'+
      '<p>Geometric template with heavy atoms. Review the placement and connections before saving.</p>';
  }
  const locale = () => {
    try { return window.gameLocale || window.parent.gameLocale; } catch { return null; }
  };
  const translate = text => locale()?.translate(text) ?? text;
  const asElement = (selector, root = document) => root.querySelector(selector);
  class Editor {
    constructor(host) {
      this.host = host;
      const dialog = this.dialog = document.createElement(host ? "div" : "dialog");
      dialog.id = "structure-editor";
      dialog.classList.toggle("se-docked", !!host);
      // The dock is a named group inside the active workspace panel. A
      // standalone editor keeps its native modal dialog semantics.
      if (host) dialog.setAttribute("role","group");
      dialog.setAttribute("aria-labelledby","se-title");
      dialog.innerHTML = '<div class="se-surface">'+layout(!!host)+'</div>';
      this.surface = dialog.firstElementChild;
      this.drawing = asElement(".se-drawing",dialog);
      this.find = cls => cls === "drawing" ? this.drawing :
        asElement(".se-"+cls,dialog) || asElement(".se-"+cls,this.drawing);
      if (host) {
        this.drawing.classList.add("se-overlay");
        this.drawing.querySelector(".se-gl").remove();
        this.find("hint").hidden = true;
      }
      this.field = name => asElement('[data-field="'+name+'"]',dialog);
      this.action = name => asElement('[data-action="'+name+'"]',dialog);
      this.action("pdb").title = pdbHint;
      this.find("history").addEventListener("toggle",()=>this.history());
      this.set = (key,value) => this.field(key).value = value;
      this.get = key => this.field(key).value.trim();
      this.touch = window.matchMedia?.("(pointer: coarse)");
      this.touch?.addEventListener("change", () => { if (this.graph) this.updateHint(); });
      // A virtual keyboard or a fold can change the panel's scrollport
      // after the browser has already focused the file name.
      window.addEventListener("resize", () => {
        if (this.editing && this.find("save-fields").contains(document.activeElement)) this.revealSave();
      });
      dialog.addEventListener("click", e => {
        const control = e.target.closest("[data-action]");
        if (!control || control.disabled || this.busy) return;
        if (control.dataset.recovery) return this.recoveryAction(control);
        this.run(control.dataset.action).catch(e=>this.error(e));
      });
      dialog.addEventListener("input", e => {
        if (this.busy) return;
        if (e.target.closest(".se-timeline")) {
          this.stepInput(e.target.type==="select-one" ? +e.target.value : e.target.valueAsNumber);
          return;
        }
        if (e.target === this.field("scope")) {
          this.updateHint();
          this.recovery?.viewChanged();
        }
        if (e.target === this.field("axis")) this.find("custom").hidden = this.get("axis") !== "custom";
        if (e.target === this.field("format")) {
          this.find("format-hint").hidden = this.get("format") !== "pdb";
          this.revealSave();
        }
        if (e.target === this.field("index")) this.browse(0);
        if (!this.inserting || !this.find("insert").contains(e.target)) return;
        if (e.target === this.field("kind")) this.set("length",templates.defaults[this.get("kind")]);
        if (e.target === this.field("end")) this.setTriple("shift",this.get("end") ? [0,0,0] : this.independent());
        if (e.target === this.field("sequence") && this.get("sequence")) {
          const size = this.get("sequence").replace(/\s/g,"").length;
          if (this.get("kind") !== "sheet" || size !== this.field("strands").valueAsNumber * this.field("length").valueAsNumber)
            this.set("length",size);
        }
        this.updatePreview();
      });
      // A platform Back request can close a group of dialogs without a
      // cancellable event. Only release() may end a standalone edit.
      dialog.addEventListener("cancel",e=>{
        if (!e.cancelable || e.target!==dialog) return;
        e.preventDefault();
        if (!this.question && !this.canvas?.tools.previewWindow) this.escape();
      });
      if (!host) dialog.addEventListener("close",()=>{
        if (this.graph && !dialog.open) {
          dialog.showModal();
          this.find("drawing").focus({preventScroll:true});
        }
      });
      // Do not intercept inputs, shortcuts in other panels, or a confirmation.
      document.addEventListener("keydown", e=>{
        if (this.editing && !this.question && !this.canvas?.tools.previewWindow &&
            (!host || dialog.contains(e.target) ||
            host.stage.contains(e.target) || e.target === document.body)) this.key(e);
      },true);
      document.addEventListener("fullscreenchange",()=>this.fullscreenLabel());
      window.addEventListener("game-language-change",()=>this.language());
      this.warnOnExit = event => {
        event.preventDefault();
        event.returnValue = true;
      };
    }
    syncExitWarning() {
      // Pausing keeps the working copy. A completed save, undo to the
      // saved state or closing the editor must release the browser guard.
      if (this.graph && (this.graph.dirty || this.inserting || this.canvas?.drag))
        window.addEventListener("beforeunload",this.warnOnExit);
      else window.removeEventListener("beforeunload",this.warnOnExit);
    }
    open(options) {
      if (this.graph) {
        if (options.main) return this.resume();
        return this.close(true).then(done => { if (done) this.open(options); }).catch(error => this.error(error));
      }
      this.host?.check();
      const {data,rendered,frame = 0,chains,name,marks,document:source} = options;
      const doc = source || (data ? io.read(data.pdb || data.cif, data.pdb ? "pdb" : "cif") : io.fromAtoms(rendered));
      const graph = io.workingCopy(doc,frame,rendered,chains,marks,options.annotations);
      const atoms = [...graph.atoms.values()];
      const first = options.pin ? atoms.find(a => a.p.every((v,i)=>Math.abs(v-options.pin[["x","y","z"][i]]) < .0001)) :
        graph.atoms.get(graph.highlighted.values().next().value);
      graph.select((first || atoms[0]).id);
      this.options = options;
      this.graph = graph;
      this.doc = doc;
      this.editing = true;
      this.saved = null;
      const dialog = this.dialog;
      (this.host?.dock || document.fullscreenElement || document.body).append(dialog);
      if (this.host) this.host.gl.parentElement.append(this.drawing);
      dialog.classList.remove("se-collapsed","se-fill");
      this.language();
      this.find("history").open = false;
      this.saveFields(false);
      this.action("binder").hidden = !options.binderUrl;
      this.find("scope").hidden = !options.chains;
      this.set("copy",name.replace(/\.(?:pdb|mmcif|cif)(?:\.gz|\.zst)?$/i,"").replace(/[^\p{L}\p{N}_ -]/gu," ").trim().slice(0,60)+" edited");
      this.set("format",doc.format === "pdb" ? "pdb" : "cif");
      this.set("scope","atom");
      this.set("axis","X");
      this.find("custom").hidden = true;
      this.find("status").textContent = "";
      // An older running server may still be serving its original bundle.
      this.find("recovery").hidden = !window.StructureRecovery;
      if (window.StructureRecovery) this.recovery = new window.StructureRecovery(this);
      try {
        if (this.host) this.host.begin(this);
        else dialog.showModal();
        window.dispatchEvent(new Event("structure-editor-open"));
        this.canvas ??= new window.StructureCanvas(this.drawing,this);
        this.canvas.begin(options);
        this.canvas.viewer.resize();
        this.selectTab(false);
        this.setMode("select");
        this.refresh();
        if (!options.main && !options.view) this.canvas.fit(false,true);
        // With embedded Results the pose belongs to an iframe. The bundled
        // viewer checks instanceof Array and ignores arrays from other windows.
        else if (options.view) this.canvas.viewer.setView(Array.from(options.view));
        this.canvas.tools.resizeFrame();
        if (!this.canvas.inFrame()) this.canvas.fit();
        this.fullscreenLabel();
        this.find("drawing").focus({preventScroll:true});
      } catch (error) {
        this.release(null,false,true);
        throw error;
      }
    }
    resume() {
      if (this.host) window.dispatchEvent(new Event("structure-editor-open"));
      this.drawing.focus({preventScroll:true});
    }
    setEditing(value) {
      if (!this.graph || !this.host || this.editing === value) return;
      if (!value && this.canvas?.drag) this.canvas.cancel();
      if (!value) this.recovery?.viewChanged(true);
      this.editing = value;
      this.dialog.inert = !value;
      this.drawing.hidden = !value;
      this.host.activity(this);
      this.canvas?.overlay();
    }
    ask() {
      const question = this.question = document.createElement("dialog");
      question.className = "se-question";
      const keep = !this.inserting && this.recovery?.canKeep;
      question.innerHTML = '<form method="dialog"><strong id="se-confirm-title">Unsaved changes</strong>'+
        '<p>'+(this.inserting ? "Cancel the placement preview and discard any unsaved edits?" :
          "Save a copy before leaving the editor?")+'</p><div class="se-choices">'+
        '<button value="cancel" autofocus>Cancel</button><button value="discard">Discard</button>'+
        (keep ? '<button value="keep" aria-describedby="se-keep-note">'+translate("Keep draft")+'</button>' : "")+
        (this.inserting ? "" : '<button value="save">Save copy</button>')+'</div></form>';
      question.setAttribute("aria-labelledby","se-confirm-title");
      if (!this.inserting) {
        const fields = this.find("save-fields").cloneNode(true);
        fields.hidden = false;
        const format = fields.querySelector('[data-field="format"]');
        format.value = this.get("format");
        const hint = () => fields.querySelector(".se-format-hint").hidden = format.value !== "pdb";
        format.onchange = hint;
        hint();
        question.querySelector(".se-choices").before(fields);
        if (this.options.chains) fields.append(this.find("scope").cloneNode(true));
        if (keep) {
          const note = document.createElement("p");
          note.id = "se-keep-note";
          note.textContent = "Keep draft stores your edits and view in this browser. Reopen the same file and model to resume.";
          fields.after(note);
        }
      }
      (document.fullscreenElement || document.body).append(question);
      question.showModal();
      return new Promise(resolve => {
        const finish = () => {
          if (this.question !== question) return;
          if (question.returnValue === "save") {
            for (const field of question.querySelectorAll("[data-field]")) this.set(field.dataset.field,field.value);
          }
          this.question = null;
          question.remove();
          resolve(question.returnValue);
        };
        // The dialog stops blocking input before the browser delivers
        // "close". Release a cancelled prompt right away so a second file
        // choice can ask again, even in the same animation frame.
        const cancel = event => {
          event.preventDefault();
          question.close("cancel");
          finish();
        };
        question.addEventListener("cancel",cancel);
        question.addEventListener("keydown",event=>{
          if (event.key==="Escape" && !event.defaultPrevented) {
            event.stopPropagation();
            cancel(event);
          }
        });
        question.addEventListener("submit",event => {
          if (event.submitter?.value === "cancel") cancel(event);
        });
        question.addEventListener("close",finish,{once:true});
      });
    }
    async close(switching = false, discard = false) {
      if (this.busy || this.question || this.canvas?.drag) return false;
      let keep = false;
      if (!discard && (this.graph.dirty || this.inserting)) {
        const answer = await this.ask();
        if (answer === "save") {
          this.saveFields(true);
          try { await this.export("save"); }
          catch (error) {
            this.resume();
            this.error(error);
            this.field("copy").select();
            return false;
          }
        } else if (answer === "keep" && this.recovery) {
          this.busy = true;
          this.dialog.setAttribute("aria-busy","true");
          try { keep = await this.recovery.keep(); }
          catch (error) { this.recovery.problem(error); }
          finally {
            this.dialog.removeAttribute("aria-busy");
            this.busy = false;
          }
          if (!keep) {
            this.resume();
            this.find("recovery").open = true;
            this.announce("The draft could not be confirmed. Your edits are still open.",true);
            return false;
          }
        } else if (answer === "discard") discard = true;
        else return false;
      }
      const saved = discard || keep ? null : this.saved;
      if (saved && this.host) {
        // Resolve the confirmed copy before releasing the draft or its undo history.
        try {
          saved.document = io.read(saved.content,saved.format);
          saved.data = io.display(saved.document);
        } catch (error) {
          this.resume();
          this.error(error);
          return false;
        }
      }
      if (!keep && (this.recovery?.enabled || this.recovery?.owned)) {
        this.busy = true;
        try { await this.recovery.clear(); }
        catch (error) {
          this.recovery.problem(error);
          if (!confirm(translate("A local recovery draft may remain in this browser. Close anyway?"))) return false;
        } finally { this.busy = false; }
      }
      if (document.fullscreenElement === this.surface) await document.exitFullscreen();
      this.release(saved,switching);
      return true;
    }
    release(saved,switching,failed = false) {
      this.recovery?.dispose();
      this.recovery = null;
      const fullView = !failed && this.host && this.options.chains && !!this.canvas?.tools.framingBase();
      this.canvas?.clear();
      this.editing = false;
      this.dialog.inert = this.drawing.hidden = false;
      if (this.host) {
        this.dialog.remove();
        this.drawing.remove();
      } else this.dialog.close();
      const options = this.options;
      this.graph = this.options = this.doc = this.preview = this.saved = null;
      this.historyStamp = null;
      this.syncExitWarning();
      this.host?.end(saved,options,failed,fullView);
      window.dispatchEvent(new CustomEvent("structure-editor-close",{detail:{switching}}));
    }
    fullscreenLabel() {
      if (this.host) return;
      const expanded = document.fullscreenElement === this.surface || this.dialog.classList.contains("se-fill");
      const title = expanded ? "Exit full screen" : "Full screen";
      this.action("full").title = title;
      this.action("full").setAttribute("aria-label",title);
    }
    language() {
      if (!this.graph) return;
      const toggle = this.action("language"), fr = document.documentElement.lang === "fr-CA";
      toggle.hidden = !locale()?.select;
      toggle.textContent = fr ? "EN" : "FR";
      toggle.title = fr ? "English" : "Français";
      toggle.lang = fr ? "en" : "fr-CA";
      toggle.setAttribute("aria-label",toggle.textContent + " · " + toggle.title);
      this.find("file").textContent = this.options.name+"  ·  "+translate("Model")+" "+this.graph.model;
      this.history();
      this.readout();
      if (this.canvas && this.editing) this.feedback();
    }
    readout() {
      const {atoms,selected} = this.graph;
      const count = selected.size === 1 ? translate("1 selected") :
        selected.size.toLocaleString(document.documentElement.lang || "en")+" "+translate("selected");
      this.find("readout").textContent = atoms.size.toLocaleString(document.documentElement.lang || "en")+" "+
        translate("atoms")+"   /   "+count;
      const atom = this.graph.selection.at(-1);
      this.find("selected").textContent = !atom ? "No atoms selected" :
        selected.size === 1 ? label(atom)+"  ·  "+atom.element : count+"  ·  "+label(atom);
      const preview = this.preview;
      this.find("size").textContent = preview ? preview.atoms.length+" "+translate("atoms")+" · "+
        preview.bonds.reduce((sum,[,,order])=>sum+Number(order>0),0)+" "+translate("bonds") : "";
    }
    saveFields(visible) {
      if (visible) this.find("history").open = false;
      this.find("save-fields").hidden = !visible;
      this.find("format-hint").hidden = this.get("format") !== "pdb";
      this.action("save").textContent = visible ? "Save copy" : "Save to Structures";
      if (visible) this.revealSave();
    }
    revealSave() {
      if (this.saveFrame) return;
      this.saveFrame = requestAnimationFrame(() => {
        this.saveFrame = 0;
        if (!this.editing || this.question || this.find("save-fields").hidden) return;
        const nearest = {behavior:"instant",block:"nearest",inline:"nearest"};
        this.find("footer").scrollIntoView(nearest);
        // On very short screens the whole footer may not fit at once.
        const status = this.find("status");
        if (status.dataset.error === "true") status.scrollIntoView(nearest);
        else if (this.find("save-fields").contains(document.activeElement)) document.activeElement.scrollIntoView(nearest);
      });
    }
    announce(message,error = false) {
      const status = this.find("status");
      status.textContent = message;
      status.dataset.error = String(error);
      if (error && !this.find("save-fields").hidden) this.revealSave();
    }
    error(e) { this.announce(e.message || "The edit could not be applied.",true); }
    async recoveryAction(control,file) {
      if (this.inserting || this.canvas.drag) {
        this.announce("Finish or cancel the preview or drag before restoring.",true);
        return;
      }
      const action = control.dataset.recovery;
      if (action==="import" && !file) {
        const picker = this.find("draft-file"), owner = this.recovery;
        picker.value = "";
        picker.onchange = () => {
          const selected = picker.files?.[0];
          picker.value = "";
          if (selected && !this.busy && this.recovery===owner) void this.recoveryAction(control,selected);
        };
        picker.click();
        return;
      }
      this.busy = true;
      try {
        if (action==="import" || action==="export") await this.recovery.transfer(file);
        else await this.recovery.act(action);
      }
      catch (error) { this.recovery.problem(error); }
      finally {
        this.busy = false;
        if (control.hidden) this.find("recovery").querySelector("summary").focus({preventScroll:true});
      }
    }
    triple(key) { return xyz.map(c => this.field(key+c).valueAsNumber); }
    setTriple(key,values) {
      xyz.forEach((c,i)=>this.set(key+c,key === "at" ? values[i] : round(values[i])));
    }
    axis() {
      const name = this.get("axis");
      if (name !== "custom") return basis[xyz.indexOf(name)];
      const values = this.triple("axis");
      if (!values.every(Number.isFinite)) throw Error("Choose a nonzero direction.");
      return unit(values);
    }
    setMode(mode) {
      this.mode = mode;
      this.find("drawing").dataset.mode = mode;
      for (const node of this.dialog.querySelectorAll(".se-mode"))
        node.setAttribute("aria-pressed",String(node.dataset.action === mode));
      this.find("rotation").hidden = mode !== "rotate";
      if (mode === "move" || mode === "rotate") this.find("transform").open = true;
      this.updateHint();
      this.canvas.overlay();
    }
    updateHint() {
      const hints = this.touch?.matches ? {
        select:this.get("scope") === "multiple" ? "Tap atoms to add or remove · Drag an axis to move" :
          "Tap to select · Drag an axis to move",
        move:"Drag to move · A second finger cancels",
        rotate:"Drag to rotate · A second finger cancels",
        camera:"Drag to orbit · Pinch to zoom",
      } : {
        select:"Click to select · Shift-click to extend · Drag an axis to move",
        move:"Drag the selection or an axis · Esc cancels a drag",
        rotate:"Drag to rotate · Pick an axis or use the angle controls",
        camera:"Drag to orbit · Right-drag to zoom · Scroll to zoom",
      };
      this.find("hint").textContent = hints[this.mode];
      this.host?.activity(this);
    }
    pick(id,extend) {
      this.graph.select(id,this.get("scope"),extend);
      this.refresh();
    }
    browse(step) {
      const list = [...this.graph.atoms.keys()], field = this.field("index");
      const i = (field.valueAsNumber + step + list.length) % list.length;
      field.value = i;
      if (this.get("scope") !== "multiple") this.graph.selected.clear();
      this.graph.select(list[i],this.get("scope"));
      this.refresh(true,false);
    }
    history() {
      const graph = this.graph;
      if (!graph) return;
      const index = graph.undo.length, total = index+graph.redo.length;
      this.find("steps").textContent = translate("Undo")+" "+index+"  ·  "+translate("Redo")+" "+graph.redo.length;
      const marker = this.find("cursor");
      marker.hidden = !total;
      marker.textContent = total ? index+" / "+total : "";
      marker.style.setProperty("--position",total ? (index/total*100)+"%" : "0%");
      const controls = this.find("timeline");
      controls.hidden = !total || this.inserting;
      if (controls.hidden || !this.find("history").open) return;
      const range = this.field("timeline"), choices = this.field("checkpoint"), exact = this.field("step");
      const long = total>250;
      range.max = exact.max = total;
      choices.hidden = long;
      exact.hidden = !long;
      const lang = document.documentElement.lang;
      const stamp = this.historyStamp;
      if (stamp?.graph===graph && stamp.revision===graph.revision && stamp.saved===graph.saved && stamp.lang===lang)
        return;
      this.historyStamp = {graph,revision:graph.revision,saved:graph.saved,lang};
      // Native menus work with a keyboard, touch or a screen reader.
      // For long histories, allow direct numeric entry with bounded DOM.
      choices.replaceChildren();
      if (!long) {
        const options = document.createDocumentFragment();
        for (let i=0;i<=total;i++) options.append(new Option(this.stepLabel(i,true),String(i)));
        choices.append(options);
      }
      this.stepInput(index);
    }
    stepLabel(index,compact=false) {
      const step = this.graph.checkpoint(index);
      if (!step) return "";
      return [index,translate(step.label)+(step.count>1 ? " ×"+step.count : ""),
        step.saved && translate("Saved"),step.current && (compact ? "✓" : translate("Current"))]
        .filter(v=>v!==false).join(" · ");
    }
    stepInput(index) {
      const range = this.field("timeline"), choices = this.field("checkpoint"), exact = this.field("step");
      const summary = this.stepLabel(index);
      this.action("jump").disabled = !summary || index===this.graph.undo.length;
      const note = this.find("step-note");
      note.hidden = !choices.hidden && !!summary;
      note.textContent = summary || translate("Choose an available history step.");
      if (!summary) return;
      range.value = index;
      range.setAttribute("aria-valuetext",summary);
      if (!choices.hidden) choices.value = index;
      if (exact.valueAsNumber!==index) exact.value = index;
    }
    refresh(sync = true,follow = true) {
      this.syncExitWarning();
      this.recovery?.changed();
      const graph = this.graph, selection = graph.selection, count = selection.length, atom = selection.at(-1);
      this.find("dirty").hidden = !graph.dirty;
      this.action("undo").disabled = !graph.undo.length || this.inserting;
      this.action("redo").disabled = !graph.redo.length || this.inserting;
      this.action("reset").disabled = !graph.undo.length || this.inserting;
      this.action("discard").disabled = !graph.dirty && !this.inserting;
      this.history();
      for (const key of ["clear","delete","duplicate","apply","turn"]) this.action(key).disabled = !count;
      this.action("focus").disabled = !this.preview && !count;
      this.action("change").disabled = count !== 1;
      const pair = count === 2 ? graph.bonds.get(edge(...graph.selected)) || 0 : null;
      this.action("unlink").disabled = !pair;
      this.action("bond").disabled = count !== 2;
      this.find("pair").textContent = count !== 2 ? "Select two atoms" : ["No bond","Single","Double","Triple"][pair];
      this.readout();
      this.find("center").textContent = count > 1 ? "Selection center" : "";
      if (sync) {
        this.announce("");
        this.field("index").max = graph.atoms.size-1;
        if (atom && follow) this.set("index",[...graph.atoms.keys()].indexOf(atom.id));
        if (atom) for (const key of ["name","chain","seq","element","comp"]) this.set(key,atom[key]);
        if (pair) this.set("order",pair);
      }
      if (atom) this.setTriple("at",center(selection));
      this.feedback();
      this.canvas.draw();
    }
    feedback() {
      const graph = this.graph, selected = graph.selection, preview = this.preview;
      const value = measure(selected);
      const type = ["","","Distance","Bond angle","Torsion"][selected.length];
      this.find("measure").textContent = preview || !type ? "" : translate(type)+"  "+
        (value == null ? translate("Unavailable") : value.toFixed(3)+(selected.length === 2 ? " Å" : "°"));
      let data = graph, focus = selected;
      if (preview) {
        const atoms = new Map(graph.atoms), bonds = new Map(graph.bonds);
        for (const id of preview.removed) atoms.delete(id);
        for (const a of preview.atoms) atoms.set(a.id,a);
        for (const [a,b,n] of preview.bonds) bonds.set(edge(a,b),n);
        data = {atoms,bonds,initialBonds:graph.initialBonds};
        focus = preview.atoms;
      }
      const {warnings,lengths} = inspect(data,focus);
      this.find("lengths").textContent = lengths.slice(0,3).map(({a,b,d})=>a.name+"–"+b.name+" "+d.toFixed(3)+"\u00a0Å").join("   ·   ");
      this.find("warnings").replaceChildren(...warnings.map(({kind,atom,other,value,count})=>{
        const row = document.createElement("div");
        row.textContent = translate(kind)+" · "+label(atom)+(other ? " / "+label(other) : "")+
          (value != null ? "  "+value.toFixed(2)+(kind.includes("angle") ? "°" : " Å") : "")+(count > 1 ? "  ×"+count : "");
        return row;
      }));
      this.find("values").textContent = [this.find("measure").textContent,this.find("lengths").textContent,
        this.find("warnings").textContent].filter(Boolean).join(" · ");
    }
    selectTab(insert) {
      this.inserting = insert;
      this.syncExitWarning();
      this.preview = null;
      this.resizing = false;
      this.find("selection").hidden = insert;
      this.find("insert").hidden = !insert;
      this.find("preview-label").hidden = true;
      this.action("selection").setAttribute("aria-pressed",String(!insert));
      this.action("insert").setAttribute("aria-pressed",String(insert));
      this.find("scroll").scrollTop = 0;
      for (const key of ["pdb","cif","save","binder"]) this.action(key).disabled = insert;
    }
    independent() {
      const atoms = [...this.graph.atoms.values()], c = center(this.graph.selection.length ? this.graph.selection : atoms);
      const right = atoms.reduce((x,a)=>Math.max(x,a.p[0]),c[0]);
      return [right-c[0]+15,0,0];
    }
    beginPreview(resize) {
      this.selectTab(true);
      this.resizing = resize;
      const old = this.graph.fragment;
      const settings = resize ? old : {kind:"helix",length:12,strands:3,curvature:30,code:"A",sequence:"",end:""};
      for (const key of ["kind","length","strands","curvature","code","sequence","end"]) this.set(key,settings[key]);
      this.set("arrangement",settings.parallel ? "parallel" : "anti");
      this.setTriple("shift",resize ? [0,0,0] : this.independent());
      this.setTriple("pose",[0,0,0]);
      this.field("end").disabled = resize;
      this.find("resize").hidden = resize || !old;
      this.action("place").textContent = resize ? "Apply resize" : "Insert";
      this.setMode("move");
      this.updatePreview();
      this.canvas.fit();
    }
    updatePreview(dragging = false) {
      const kind = this.get("kind");
      this.find("sheet").hidden = kind !== "sheet";
      this.find("coil").hidden = kind !== "coil";
      let error;
      try {
        this.preview = templates.preview(this.graph,{
          kind, length:this.field("length").valueAsNumber, curvature:this.field("curvature").valueAsNumber,
          strands:this.field("strands").valueAsNumber, parallel:this.get("arrangement") === "parallel",
          offset:this.triple("shift"), rotation:this.triple("pose"), code:this.get("code"),
          sequence:this.get("sequence"), end:this.get("end"),
        },this.resizing);
      } catch (e) { this.preview = null; error = e; }
      this.find("preview-label").hidden = !this.preview;
      this.action("place").disabled = !this.preview;
      if (dragging && this.preview) this.canvas.drawPreview(this.preview);
      else this.refresh();
      if (error) this.error(error);
    }
    key(e) {
      if (e.defaultPrevented || this.busy) return;
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        this.escape();
        return;
      }
      if (e.target.closest('input:not([type="range"]),textarea') || this.canvas.drag || this.inserting) return;
      const mod = e.ctrlKey || e.metaKey, key = e.key.toLowerCase();
      const action = key === "delete" ? "delete" : !mod ? "" : key === "y" || (key === "z" && e.shiftKey) ? "redo" :
        key === "z" ? "undo" : "";
      if (action) {
        e.preventDefault();
        e.stopPropagation();
        this.action(action).click();
      }
    }
    escape() {
      if (this.busy) return;
      if (this.canvas.drag) this.canvas.cancel();
      else if (this.dialog.classList.contains("se-fill")) this.action("full").click();
      else if (this.inserting) this.action("cancel").click();
      else if (!this.find("save-fields").hidden) this.saveFields(false);
      else if (this.graph.selected.size) this.action("clear").click();
      else this.action("close").click();
    }
    async run(action) {
      const graph = this.graph;
      if (this.canvas.drag) this.canvas.cancel();
      if (["select","move","rotate","camera"].includes(action)) return this.setMode(action);
      if (["pdb","cif","binder","save"].includes(action)) return this.export(action);
      switch (action) {
        case "close": return this.close();
        case "language":
          await locale().select(document.documentElement.lang === "fr-CA" ? "en" : "fr-CA");
          this.language();
          return;
        case "panel": this.dialog.classList.toggle("se-collapsed"); return;
        case "full":
          try {
            if (this.dialog.classList.contains("se-fill")) this.dialog.classList.remove("se-fill");
            else if (document.fullscreenElement === this.surface) await document.exitFullscreen();
            else await this.surface.requestFullscreen();
          } catch { this.dialog.classList.add("se-fill"); }
          this.fullscreenLabel();
          return;
        case "fit": case "focus": return this.canvas.fit(action === "focus");
        case "prev": case "next": return this.browse(action === "prev" ? -1 : 1);
        case "clear": graph.selected.clear(); break;
        case "undo": case "redo": graph.step(action === "redo"); break;
        case "jump":
          if (this.inserting) return;
          graph.seek(this.field("step").valueAsNumber);
          this.refresh();
          this.field("timeline").focus({preventScroll:true});
          return;
        case "reset": {
          const atoms = new Map([...graph.atoms.keys()].map(id=>[id,null]));
          const bonds = new Map([...graph.bonds.keys()].map(key=>[key,null]));
          for (const [id,a] of graph.original) atoms.set(id,a);
          for (const [key,n] of graph.initialBonds) bonds.set(key,n);
          graph.commit(atoms,bonds,[]);
          break;
        }
        case "discard":
          if (!confirm(translate("Discard all edits and restore the original structure?"))) return;
          return this.close(false,true);
        case "apply": {
          const position = this.triple("at"), delta = sub(position,center(graph.selection));
          graph.move(p=>graph.selected.size === 1 ? position : add(p,delta));
          break;
        }
        case "turn": {
          const origin = center(graph.selection), direction = this.axis(), angle = this.field("angle").valueAsNumber;
          graph.move(p=>rotate(p,origin,direction,angle));
          break;
        }
        case "change": case "add": {
          const fields = {name:this.get("name"),element:this.get("element").toUpperCase(),chain:this.get("chain"),
            comp:this.get("comp").toUpperCase(),seq:this.field("seq").valueAsNumber};
          if (action === "add") graph.insert({...fields,p:this.triple("at")});
          else graph.change(fields);
          break;
        }
        case "delete": graph.remove(); break;
        case "duplicate": graph.duplicate(); break;
        case "bond": case "unlink": graph.bond(action === "bond" ? Number(this.get("order")) : 0); break;
        case "insert": case "resize":
          if (action !== "insert" || !this.inserting) this.beginPreview(action === "resize");
          return;
        case "place": this.preview.apply(); this.selectTab(false); break;
        case "selection": case "cancel": this.selectTab(false); this.setMode("select"); break;
      }
      this.refresh();
      if (["discard","reset","cancel","selection"].includes(action)) this.canvas.fit();
    }
    async requestCopy({binder, name, format, content}) {
      if (!binder && deviceCopies) return deviceCopies.save(name,format,content);
      const endpoint = binder ? this.options.binderUrl : "/api/structures/save";
      const payload = binder ? {version:2,model:this.graph.model,cif:content} : {name,format,content};
      const response = await fetch(endpoint, {method:"POST", headers:{"Content-Type":"application/json","X-Game-UI":"1"},
        body:JSON.stringify(payload), redirect:"error", mode:"same-origin"});
      if (!response.ok) {
        if (response.status === 409) throw Error("That name already exists. Choose another name.");
        if (response.status === 413) throw Error("The edited copy exceeds the 12 MiB structure limit.");
        if (response.status === 422 && !binder) {
          const details = await response.json().catch(()=>null);
          if (details?.error) throw Error(details.error);
        }
        throw Error(binder ? "The service could not verify the registered binder chains." :
          "The copy could not be saved. Check the name, structure and service.");
      }
      if (!binder) return response.json();
      if (!response.headers.get("Content-Type")?.includes("mmcif")) throw Error("The binder could not be downloaded.");
      return response.blob();
    }
    async export(action) {
      const save = action === "save", binder = action === "binder", form = this.find("save-fields");
      if (save && form.hidden) {
        this.saveFields(true);
        this.field("copy").select();
        return;
      }
      const name = this.get("copy"), format = save ? this.get("format") : binder ? "cif" : action;
      if (save && !name) throw Error("Enter a copy name.");
      const {doc,graph,options} = this;
      if (binder && graph.changedAtoms().some(a => !options.chains.includes(a.chain)))
        throw Error("Binder-only export requires every edit to stay on a registered binder chain.");
      let content;
      try { content = io.write(doc,graph,format); }
      catch (error) {
        if (format === "pdb") {
          this.set("format","cif");
          this.find("format-hint").hidden = true;
        }
        throw error;
      }
      let file;
      if (save || binder) {
        this.busy = true;
        this.dialog.setAttribute("aria-busy","true");
        this.announce("Preparing copy…");
        try {
          const result = await this.requestCopy({binder,name,format,content});
          if (save) {
            if (!result?.name) throw Error("The service did not confirm the copy.");
            graph.markSaved();
            this.history();
            this.syncExitWarning();
            this.saved = {name:result.name,content,format};
            this.find("dirty").hidden = true;
            this.action("discard").disabled = true;
            this.saveFields(false);
            this.announce("Saved to Edited structures · "+result.name);
            if (this.recovery?.enabled || this.recovery?.owned) {
              try {
                await this.recovery.clear();
                this.recovery.autoEnable();
              }
              catch (error) {
                this.recovery.problem(error);
                this.announce("Copy saved. A recovery draft may still be stored in this browser.",true);
              }
            }
            window.dispatchEvent(new Event("structure-saved"));
            return;
          }
          file = result;
        } finally {
          this.dialog.removeAttribute("aria-busy");
          this.busy = false;
        }
      } else {
        file = new Blob([content],{type:format === "pdb" ? "chemical/x-pdb" : "chemical/x-mmcif"});
      }
      const url = URL.createObjectURL(file), link = document.createElement("a");
      link.href = url;
      link.download = (binder ? "edited-binder" : name || "edited-structure")+"."+format;
      link.click();
      setTimeout(()=>URL.revokeObjectURL(url),30000);
      // A browser can cancel a download after link.click(). Only an
      // acknowledged save may clear the guard against losing changes.
      this.announce("Download prepared.");
    }
  }
  let editor, host;
  window.StructureEditor = {
    connect(bridge) { host = bridge; },
    get canDisplay() { return host?.canDisplay?.() ?? window.StructureLighting.canDisplay(); },
    open(options, previewButton) {
      const start = () => (editor ??= new Editor(host)).open(options);
      const waiting = previewButton && host?.waitForPreview?.(previewButton);
      return waiting ? waiting.then(accepted => accepted && start()) : start();
    },
    cancelPreview(button) { host?.cancelPreview?.(button); },
    get active() { return !!editor?.graph; },
    get editing() { return !!editor?.editing; },
    setEditing(value) { editor?.setEditing(value); },
    beforeSwitch() { return editor?.graph ? editor.close(true) : true; },
  };
})();
