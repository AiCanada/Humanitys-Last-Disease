// The editor owns only its working models. The camera and GL context belong
// to the main scene (or to the dialog when Results is opened on its own).
(() => {
  const {vector,ends} = window.StructureModel;
  const {center, sub, mul, add, dot, rotate} = vector;
  const axes = [[1,0,0],[0,1,0],[0,0,1]];
  const xyz = p => ({x:p[0],y:p[1],z:p[2]});
  const colors = ["#ff867c","#70ebaf","#7dbbff"];
  function properties(atom) {
    return {...xyz(atom.p),elem:atom.element,atom:atom.name,chain:atom.chain,resi:atom.seq,
      resn:atom.comp,hetflag:!!atom.het,altLoc:atom.alt,icode:atom.ins || "",
      ss:atom.ss || "c",b:atom.b,occupancy:atom.occupancy};
  }
  const point = (e,rect) => [e.clientX-rect.left,e.clientY-rect.top];
  function renderAtoms(list, bonds) {
    const index = new Map();
    const atoms = list.map((atom,i) => {
      index.set(atom.id,i);
      return {...properties(atom),index:i,serial:i,editId:atom.id,bonds:[],bondOrder:[]};
    });
    for (const [link,n] of bonds) {
      if (!n) continue;
      const [a,b] = ends(link).map(id => index.get(id));
      if (a == null || b == null) continue;
      atoms[a].bonds.push(b);
      atoms[b].bonds.push(a);
      atoms[a].bondOrder.push(n);
      atoms[b].bondOrder.push(n);
    }
    return atoms;
  }
  // Screen-space labels may coincide even though their 3D axes are
  // perpendicular. Vary only the length of each projected ray. Near a
  // viewport edge, translate the entire control and keep the actual
  // selection marker fixed. The rays retain their exact drag directions.
  function handleLayout(origin,projection,scale,width,height,head=0,foot=0,compact=false) {
    const [x,y] = origin;
    const gap = 30;
    const edge = compact ? 13 : 14;
    const shortest = compact ? 24 : Math.max(24,Math.min(32,(height-head-foot-28.1)/2));
    const near = (a,b,r) => (a[0]-b[0])**2 + (a[1]-b[1])**2 < r*r;
    const rays = projection.map(axis=>{
      const length = Math.hypot(...axis);
      const axial = length < .05*scale;
      const unit = axial ? [0,1] : mul(axis,1/length);
      const wanted = axial ? 55 : 45+25*Math.min(1,length/scale);
      return [wanted,shortest,shortest+31,shortest+62].map(radius=>({tip:mul(unit,radius),cost:(wanted-radius)**2}));
    });
    let best, score = Infinity;
    for (const a of rays[0]) for (const b of rays[1]) {
      if (near(a.tip,b.tip,gap)) continue;
      for (const c of rays[2]) {
        const cost = a.cost+b.cost+c.cost;
        if (cost>=score || near(a.tip,c.tip,gap) || near(b.tip,c.tip,gap)) continue;
        const tips = [a.tip,b.tip,c.tip];
        const left = 15-Math.min(0,...tips.map(p=>p[0]));
        const right = width-15-Math.max(0,...tips.map(p=>p[0]));
        const top = edge+head-Math.min(0,...tips.map(p=>p[1]));
        const bottom = height-edge-foot-Math.max(0,...tips.map(p=>p[1]));
        if (left>right || top>bottom) continue;
        const u = Math.min(right,Math.max(left,x)), v = Math.min(bottom,Math.max(top,y));
        function consider(cx,cy) {
          const shift = (x-cx)**2+(y-cy)**2;
          const total = cost + 4*shift + (shift>0 ? 350 : 0);
          if (total>=score || cx<left || cx>right || cy<top || cy>bottom) return false;
          if (shift && tips.some(t=>near(t,[x-cx,y-cy],23))) return false;
          best = {anchor:[cx,cy],tips};
          score = total;
          return true;
        }
        if (!consider(u,v) && cost+4*((x-u)**2+(y-v)**2)+350<score) {
          // A displaced label must not cover the real selection handle.
          for (const [dx,dy] of tips) {
            consider(x-dx-24,v); consider(x-dx+24,v);
            consider(u,y-dy-24); consider(u,y-dy+24);
          }
        }
        if (!score) return best;
      }
    }
    if (!best && (head || foot)) {
      // Near-parallel axes sometimes need a shorter first arm. Try that
      // with a one-pixel margin around each badge before using more space.
      if (!compact) return handleLayout(origin,projection,scale,width,height,head,foot,true);
      return handleLayout(origin,projection,scale,width,height);
    }
    return best || {anchor:origin,tips:rays.map(r=>r[0].tip)};
  }

  class Canvas {
    constructor(root, editor) {
      this.editor = editor;
      this.root = root;
      this.gl = editor.host?.gl || root.querySelector(".se-gl");
      this.svg = root.querySelector(".se-gizmo");
      this.viewer = editor.host?.viewer || window.StructureLighting.createViewer(window.$3Dmol,this.gl,
        {backgroundAlpha:0,disableFog:true});
      this.tools = editor.host?.tools || new window.StructureView(this.viewer,this.gl,{redraw:()=>this.draw()});
      this.tools.controls(editor.find("views"),true);
      this.panels = [
        ...root.querySelectorAll(".se-readout,.se-inspect,.se-preview-label"),this.tools.keyBox,
        editor.host?.stage.querySelector(".axis"),editor.host?.stage.closest(".scene")?.querySelector(".orbit-controls"),
      ].filter(Boolean);
      if (!editor.host) {
        root.addEventListener("keydown",event=>{
          if (!event.shiftKey || event.altKey || event.ctrlKey || event.metaKey || !event.key.startsWith("Arrow")) return;
          this.tools.camera.pan(event.key);
          event.preventDefault();
        });
        this.viewer.setViewChangeCallback(() => {
          if (this.tools.orbiting) return;
          this.tools.updateScale();
          this.overlay();
        });
        this.resize = new ResizeObserver(() => {
          if (this.tools.orbiting || !root.clientWidth || !root.clientHeight) return;
          this.tools.resize();
          this.overlay();
        });
        this.resize.observe(root);
      }
      const input = this.gl.parentElement;
      input.addEventListener("pointerdown", e => { if (editor.editing) this.down(e); }, true);
      input.addEventListener("pointermove", e => this.move(e));
      input.addEventListener("pointerup", e => this.up(e));
      const cancel = e => { if (this.drag?.pointer === e.pointerId) this.cancel(); };
      input.addEventListener("lostpointercapture", cancel);
      input.addEventListener("pointercancel", cancel);
      // 3Dmol also listens for native touch events. Canceling pointerdown
      // alone leaves its orbit gesture active during a coordinate drag.
      input.addEventListener("touchstart", e => {
        if (editor.editing && editor.mode !== "camera") { e.stopPropagation(); e.preventDefault(); }
      }, {capture:true, passive:false});
      input.addEventListener("mousedown", e => {
        if (editor.editing && editor.mode !== "camera" && !e.button) { e.preventDefault(); e.stopImmediatePropagation(); }
      }, true);
    }
    begin(options) {
      this.tools.begin(this,options);
    }
    originalAtoms() {
      const {original,initialBonds} = this.editor.graph;
      return renderAtoms([...original.values()],initialBonds);
    }
    remove(key) {
      if (this[key]) this.viewer.removeModel(this[key]);
      this[key] = null;
    }
    clear() {
      this.drag?.events?.abort();
      this.drag = null;
      this.tools.clear();
      for (const key of ["model","ghost","moving"]) this.remove(key);
      this.rendered = this.dynamic = this.previewAtoms = this.removed = null;
      this.tools.editor = null;
      this.svg.replaceChildren();
    }
    // Reuse the working model and its adjacency lists across picks and moves.
    syncModel() {
      const {graph,preview} = this.editor;
      const removed = preview?.removed.size ? preview.removed : null;
      if (!this.model || this.topology !== graph.topology || this.removed !== removed) {
        this.remove("model");
        const list = [...graph.atoms.values()].filter(a => !removed?.has(a.id));
        this.model = this.viewer.addModel();
        this.model.addAtoms(renderAtoms(list,graph.bonds));
        this.rendered = this.model.selectedAtoms({});
        this.model.setClickable({},true,()=>{});
        this.topology = graph.topology;
        this.removed = removed;
      } else if (this.revision !== graph.revision || this.moving) {
        for (const atom of this.rendered) Object.assign(atom,properties(graph.atoms.get(atom.editId)));
      }
      this.revision = graph.revision;
    }
    draw() {
      const {graph,preview} = this.editor;
      if (!graph) return;
      const viewer = this.viewer;
      this.syncModel();
      this.remove("moving");
      const {data,roles} = this.editor.options;
      this.tools.paint(this.model,this.rendered,{graph,preview,data,roles,...this.editor.host?.layers()});
      if (preview) {
        this.drawPreview(preview);
      } else this.remove("ghost");
      viewer.render();
      this.overlay();
    }
    drawPreview(preview) {
      if (!this.ghost || !this.drag?.preview || this.previewAtoms.length !== preview.atoms.length) {
        this.remove("ghost");
        this.ghost = this.viewer.addModel();
        const bonds = new Map(preview.bonds.map(([i,j,n])=>[window.StructureModel.edge(i,j),n]));
        this.ghost.addAtoms(renderAtoms(preview.atoms,bonds));
        this.previewAtoms = this.ghost.selectedAtoms({});
      } else {
        this.previewAtoms.forEach((a,i)=>Object.assign(a,xyz(preview.atoms[i].p)));
      }
      this.ghost.setStyle({}, {sphere:{radius:.44,color:"#96ffdf",opacity:.73},stick:{radius:.18,color:"#65ffcd",opacity:.77}});
    }
    fit(selection = false, reset = false) {
      const {viewer,editor} = this;
      if (reset) {
        viewer.setView([0,0,0,0,0,0,0,1]);
        viewer.rotate(-24,"x");
        viewer.rotate(28,"y");
      }
      const {graph,preview} = editor;
      if (selection && preview) return this.frame({model:this.ghost});
      if (selection && graph.selected.size) {
        return this.frame({model:this.model,predicate:a=>graph.selected.has(a.editId)});
      }
      this.frame({model:[this.model,this.ghost,this.tools.visibleOriginal].filter(Boolean)});
    }
    fitChanges() {
      const {changes,visibleOriginal} = this.tools;
      if (this.drag || !changes?.size || this.editor.preview) return;
      this.frame({model:[this.model,visibleOriginal].filter(Boolean),predicate:a=>changes.has(a.editId)});
    }
    frame(target) {
      const {viewer} = this;
      // Center and fit the very same points. A moved or deleted position
      // can live entirely outside the working copy's bounds.
      const visible = viewer.selectedAtoms(target);
      if (!visible.length) return;
      this.tools.restoreSlab();
      this.tools.zoomTo(target);
      // Include the visible shell and keep the handles and measurements clear.
      const distance = this.tools.frameDistance(visible,.89,.82);
      this.tools.adjusted = null;
      if (distance>0) viewer.zoom(Math.min(2,viewer.getPerceivedDistance()/distance));
      this.tools.fitSlab();
      viewer.render();
      this.overlay();
    }
    project(points) {
      const rect = this.gl.getBoundingClientRect();
      return this.viewer.modelToScreen(points.map(xyz)).map(p => [p.x-rect.left-scrollX,p.y-rect.top-scrollY]);
    }
    basis(pos) {
      const v = this.viewer.getView(), {Matrix4,Quaternion} = window.$3Dmol;
      const m = new Matrix4().setRotationFromQuaternion(new Quaternion(...v.slice(4))).elements;
      const right = [m[0],m[4],m[8]], down = [-m[1],-m[5],-m[9]], out = [m[2],m[6],m[10]];
      const depth = p=>dot(out,[p[0]+v[0],p[1]+v[1],p[2]+v[2]]);
      const {near,far} = this.viewer.getSlab();
      const distance = this.viewer.getPerceivedDistance();
      const perspective = this.tools.state.projection==="perspective";
      const shown = p=>{
        const z = depth(p);
        return z>=-far && z<=-near && (!perspective || z<distance-1);
      };
      if (!pos) return {shown,depth};
      const [origin,step] = this.project([pos,add(pos,right)]);
      const scale = Math.max(.001,Math.abs(step[0]-origin[0]));
      const offset = sub(origin,[this.gl.clientWidth/2,this.gl.clientHeight/2]);
      const inverse = perspective ? 1/Math.max(1,distance-depth(pos)) : 0;
      const projection = axes.map((_,i)=>add(mul([right[i],down[i]],scale),mul(offset,out[i]*inverse)));
      return {origin,right,down,out,scale,inverse,projection,shown};
    }
    inFrame() {
      const rect = this.gl.getBoundingClientRect();
      if (!rect.width || !rect.height) return true;
      // A deep close-up may contain a visible bond or sphere edge without
      // a single projected centre. Keep the lens when opening the editor.
      if (this.tools.camera.keepVisible()) return true;
      const {shown} = this.basis();
      const points = [...this.editor.graph.atoms.values()].map(a=>a.p);
      return this.project(points).some(([x,y],i)=>x>=0 && x<rect.width && y>=0 && y<rect.height && shown(points[i]));
    }
    // Header text wraps differently with the locale and the size of the
    // selection. Read all bounds together, before writing the SVG.
    handles(origin,projection,scale) {
      const box = this.root.getBoundingClientRect();
      let head = 0, foot = 0;
      for (const node of this.panels) {
        const r = node.getBoundingClientRect();
        if (!r.width || !r.height || r.bottom<=box.top || r.top>=box.bottom ||
            r.right<=box.left || r.left>=box.right) continue;
        if (r.top+r.bottom < box.top+box.bottom) head = Math.max(head,r.bottom-box.top);
        else foot = Math.max(foot,box.bottom-r.top);
      }
      // A pair of opposing handles needs at least 76 px including borders.
      const ratio = Math.min(1,Math.max(0,box.height-76)/Math.max(1,head+foot));
      return handleLayout(origin,projection,scale,box.width,box.height,head*ratio,foot*ratio);
    }
    overlay() {
      const {graph,preview,mode} = this.editor;
      if (!this.model || !graph) return;
      const selection = preview?.atoms ?? this.drag?.live ?? graph.selection;
      if (!this.editor.editing || !selection.length || mode === "camera" || !this.root.clientWidth)
        return this.svg.replaceChildren();
      const pos = this.drag?.centroid ?? center(selection);
      const {origin,projection,scale,shown} = this.basis(pos);
      const [x,y] = origin;
      if (![x,y].every(Number.isFinite) || !shown(pos)) return this.svg.replaceChildren();
      let paths = "";
      if (selection.length >= 2 && selection.length <= 4 && !preview) {
        const points = this.project(selection.map(a=>a.p));
        paths += '<polyline points="'+points.map(p=>p.join(",")).join(" ")+'" fill="none" stroke="#ffdc94" stroke-dasharray="4 3" stroke-width="2"/>';
      }
      const attachment = preview?.fragment.attachment;
      if (attachment) {
        const link = preview.bonds.find(([i,,order])=>i === attachment.id && order);
        const target = link && preview.atoms.find(a=>a.id === link[1]);
        if (target) {
          const points = this.project([graph.atoms.get(attachment.id).p,target.p]);
          paths += '<polyline points="'+points.map(p=>p.join(",")).join(" ")+
            '" fill="none" stroke="#ffdc94" stroke-dasharray="4 3" stroke-width="3"/>';
        }
      }
      const {anchor,tips} = this.handles(origin,projection,scale);
      const [u,v] = anchor;
      this.tips = tips;
      if (Math.hypot(u-x,v-y)>8) {
        paths += '<path d="M'+x+' '+y+'L'+u+' '+v+'" stroke="#ffdc89" stroke-width="1.5" stroke-dasharray="3 3"/>';
      }
      // Draw the shortest arm last. A long line can pass under another
      // label but it must never receive a pointer intended for that label.
      const order = [0,1,2].sort((i,j)=>Math.hypot(...tips[j])-Math.hypot(...tips[i]));
      for (const i of order) {
        const [dx,dy] = add(anchor,tips[i]);
        paths += '<g data-axis="'+i+'" style="color:'+colors[i]+'"><path d="M'+u+' '+v+'L'+dx+' '+dy+
          '" stroke="currentColor" stroke-width="2.5"/><circle cx="'+dx+'" cy="'+dy+'" r="12"/><text x="'+dx+
          '" y="'+dy+'">'+ "XYZ"[i] +'</text></g>';
      }
      this.svg.innerHTML = paths+'<circle data-axis="-1" cx="'+x+'" cy="'+y+'" r="6" fill="#ffdc89" stroke="#081a25" stroke-width="2"/>';
    }
    hit(e) {
      const rect = this.gl.getBoundingClientRect(), [x,y] = point(e,rect);
      const {shown,depth} = this.basis();
      if (["surface","mesh"].includes(this.tools.state.style) && this.tools.surface.shapes.length) {
        const center = this.viewer.getView().slice(0,3).map(n=>-n);
        const {origin,right,down,out,scale} = this.basis(center);
        const offset = add(mul(right,(x-origin[0])/scale),mul(down,(y-origin[1])/scale));
        const ortho = this.tools.state.projection === "orthographic";
        // The orthographic near plane may be in front of the camera when
        // zoomed in. Start beyond it so a visible front face remains pickable.
        const eye = mul(out,ortho ? Math.max(1,1-this.viewer.getSlab().near) : this.viewer.getPerceivedDistance());
        const start = add(center,eye);
        const atom = this.tools.surface.pick(ortho ? add(start,offset) : start,
          ortho ? mul(eye,-1) : sub(offset,eye),shown);
        if (atom) return atom.editId;
      }
      const visible = atom=>shown([atom.x,atom.y,atom.z]);
      const hit = this.viewer.targetedObjects(2*x/rect.width-1,1-2*y/rect.height,this.rendered)
        .find(hit=>hit.clickable && visible(hit.clickable));
      if (hit?.clickable) return hit.clickable.editId;
      const list = this.rendered.filter(visible).map(a=>this.editor.graph.atoms.get(a.editId));
      let dist = 9, id, z = -Infinity;
      this.project(list.map(a=>a.p)).forEach(([u,v],i)=>{
        const d = Math.hypot(u-x,v-y);
        if (d < dist-.25 || (d<=dist && depth(list[i].p)>z)) { dist = d; id = list[i].id; z = depth(list[i].p); }
      });
      return id;
    }
    down(e) {
      const {editor,root} = this, {graph,preview,mode} = editor;
      if (mode === "camera" || e.button !== 0 || editor.busy) return;
      e.stopPropagation();
      e.preventDefault();
      if (e.pointerType === "touch" && !e.isPrimary) return this.cancel();
      if (this.drag) return;
      root.focus({preventScroll:true});
      const handle = e.target.closest("[data-axis]");
      const axis = handle ? Number(handle.dataset.axis) : -1;
      if (editor.inserting && !preview) return;
      if (!handle && !preview) {
        const id = this.hit(e);
        if (id != null && (mode === "select" || !graph.selected.has(id) || e.shiftKey)) {
          editor.pick(id,e.shiftKey || e.ctrlKey || e.metaKey);
        }
        if (mode === "select") return;
      }
      const atoms = preview?.atoms ?? graph.selection;
      if (!atoms.length) return;
      const transform = mode === "rotate" ? "rotate" : "move";
      try {
        this.drag = {x:e.clientX,y:e.clientY,pointer:e.pointerId,origin:center(atoms),atoms,axis,transform,
          direction:axis >= 0 ? axes[axis] : transform === "rotate" ? editor.axis() : null,
          preview, offset:editor.triple("shift"), angles:editor.triple("pose"), basis:this.basis(center(atoms)),
          tip:this.tips?.[axis]};
        root.setPointerCapture(e.pointerId);
        this.watchGesture(this.drag);
        editor.syncExitWarning();
      } catch (error) { this.cancel(); editor.error(error); }
    }
    watchGesture(drag) {
      // A tab switch or a renderer replacement can consume the final
      // pointer event. Never commit the last preview when the view returns.
      const doc=this.root.ownerDocument;
      const gl=this.viewer.getRenderer().getContext();
      const events=drag.events=new AbortController();
      const options={signal:events.signal};
      const cancel=()=>{ if (this.drag===drag) this.cancel(); };
      doc.addEventListener("visibilitychange",()=>{ if (doc.hidden) cancel(); },options);
      doc.defaultView.addEventListener("pagehide",cancel,options);
      doc.defaultView.addEventListener("blur",cancel,options);
      gl.canvas.addEventListener("webglcontextlost",cancel,options);
    }
    move(e) {
      const drag = this.drag;
      if (!drag || e.pointerId !== drag.pointer) return;
      const change = [e.clientX-drag.x,e.clientY-drag.y];
      if (!drag.moved && Math.hypot(...change)<2) return;
      drag.change = change;
      drag.frame ??= requestAnimationFrame(()=>this.flush(drag));
    }
    // Freeze surrounding geometry for the gesture. Rebuild moving geometry
    // only when a bond must stretch across the selection boundary.
    startMotion(drag) {
      const {graph} = this.editor;
      this.tools.interaction(true);
      if (drag.preview) return;
      this.tools.surface.hide();
      this.tools.clearArrows();
      this.tools.ribbon?.remove();
      this.tools.ribbon = null;
      const connected = new Set(graph.selected), bonds = new Map();
      for (const [key,n] of graph.bonds) {
        const [a,b] = ends(key);
        if (!n || (!connected.has(a) && !connected.has(b))) continue;
        if (graph.selected.has(a) || graph.selected.has(b)) {
          connected.add(a);
          connected.add(b);
          bonds.set(key,n);
        }
      }
      const current = a=>graph.selected.has(a.editId);
      if (["cartoon","ribbon","hybrid","backbone","alternate","cut","glass"].includes(this.tools.state.style)) {
        this.model.setStyle({},{line:{color:0x6898a7}});
        this.model.setStyle({predicate:a=>!a.bonds?.length},{sphere:{radius:.24,color:0x789caf}});
      }
      this.model.setStyle({predicate:current},{});
      this.moving = this.viewer.addModel();
      this.moving.addAtoms(renderAtoms(Array.from(connected,id=>graph.atoms.get(id)),bonds));
      this.dynamic = this.moving.selectedAtoms({});
      // Lines alone disappear entirely for large sets of isolated points.
      drag.style = this.dynamic.length>1800 ? {line:{color:0xffcf68},sphere:{radius:.27,color:0xffcf68}} :
        {sphere:{scale:.29,colorfunc:a=>current(a)?0xffcf68:0x74bfbf},stick:{radius:.135,color:0xffcf68}};
      // With no stationary neighbors the whole buffer undergoes a single
      // rigid transform. Keep a mesh in the original coordinate frame for
      // the gesture. A bond crossing the selection boundary must still be
      // redrawn so its stationary end stays attached.
      if (connected.size===drag.atoms.length && this.moving.globj && this.viewer.modelGroup) {
        this.moving.setStyle({},drag.style);
        this.moving.globj(this.viewer.modelGroup,this.viewer.getRenderer().supportedExtensions());
        const node=this.moving.renderedMolObj;
        if (node?.matrixAutoUpdate && node.matrix?.elements?.length===16 && node.matrix.elements.set)
          drag.drawable=node;
      }
    }
    positionModel(drag,delta,angle) {
      const {origin,direction,atoms}=drag;
      const rotating=drag.transform==="rotate";
      const [x,y,z]=rotating ? axes.map(p=>rotate(p,[0,0,0],direction,angle)) : axes;
      // Make private working positions once. Always map the original points
      // so a long gesture never accumulates rounding or changes history.
      drag.live ??= atoms.map(a=>{
        const live={...a,p:a.p.slice()};
        this.editor.graph.atoms.set(a.id,live);
        return live;
      });
      drag.centroid=rotating ? origin : add(origin,delta);
      for (let i=0;i<atoms.length;i++) {
        const source=atoms[i].p, p=drag.live[i].p;
        if (rotating) {
          const a=source[0]-origin[0],b=source[1]-origin[1],c=source[2]-origin[2];
          for (let j=0;j<3;j++) p[j]=origin[j]+(a*x[j]+b*y[j]+c*z[j]);
        } else {
          for (let j=0;j<3;j++) p[j]=source[j]+delta[j];
        }
      }
      const node=drag.drawable;
      if (node && node===this.moving.renderedMolObj) {
        const shift=rotating ? rotate([0,0,0],origin,direction,angle) : delta;
        node.matrixAutoUpdate=false;
        node.matrix.elements.set([...x,0,...y,0,...z,0,...shift,1]);
        node.matrixWorldNeedsUpdate=true;
        return;
      }
      for (const a of this.dynamic) Object.assign(a,xyz(this.editor.graph.atoms.get(a.editId).p));
      this.moving.setStyle({},drag.style);
    }
    flush(drag) {
      if (drag!==this.drag || !drag.change) return;
      cancelAnimationFrame(drag.frame);
      drag.frame = null;
      if (!drag.moved) this.startMotion(drag);
      drag.moved = true;
      const {axis,transform,direction,tip,atoms,basis,change} = drag;
      drag.change = null;
      const {editor} = this;
      const {right,down,out,scale,inverse,projection} = basis;
      let delta;
      if (axis<0) delta = add(mul(right,change[0]/scale),mul(down,change[1]/scale));
      else {
        const pixels = dot(tip,change)/Math.hypot(...tip);
        const projected = Math.hypot(...projection[axis]);
        const denominator = projected<scale*.12 ? scale : Math.max(scale*.08,projected+pixels*out[axis]*inverse);
        delta = mul(direction,pixels/denominator);
      }
      const angle = (change[0]-change[1])*.7;
      if (drag.preview) {
        if (transform === "move") editor.setTriple("shift",add(drag.offset,delta));
        else editor.setTriple("pose",add(drag.angles,mul(direction,angle)));
        editor.updatePreview(true);
      } else {
        this.positionModel(drag,delta,angle);
        editor.setTriple("at",drag.centroid);
      }
      const now = performance.now();
      // A rigid move of the entire scene preserves every distance and
      // angle. Partial moves still need live feedback about fixed points.
      const relativeMotion=drag.preview || atoms.length!==editor.graph.atoms.size;
      if (relativeMotion && (!drag.feedbackAt || now-drag.feedbackAt>100)) {
        editor.feedback();
        drag.feedbackAt = now;
      }
      // A full render rebuilds hit lists for the entire scene. Pointer
      // capture prevents picking during a gesture, so after setting up the
      // scene, update only the moving model until release or cancellation.
      const model = drag.preview ? this.ghost : this.moving;
      if (drag.drawn && model?.globj && this.viewer.modelGroup) {
        model.globj(this.viewer.modelGroup,this.viewer.getRenderer().supportedExtensions());
        this.viewer.show();
      } else {
        this.viewer.render();
        drag.drawn = true;
      }
    }
    up(e) {
      const drag = this.drag;
      if (!drag || e.pointerId !== drag.pointer) return;
      this.flush(drag);
      drag.events.abort();
      this.drag = null;
      if (!drag.moved) return this.editor.syncExitWarning();
      this.tools.interaction(false);
      if (drag.preview) { this.editor.updatePreview(); return; }
      const graph = this.editor.graph, moved = new Map();
      for (const a of drag.atoms) {
        moved.set(a.id,graph.atoms.get(a.id));
        graph.atoms.set(a.id,a);
      }
      graph.commit(moved);
      this.editor.refresh();
    }
    cancel() {
      const drag = this.drag;
      if (!drag) return;
      this.drag = null;
      drag.events?.abort();
      cancelAnimationFrame(drag.frame);
      if (this.root.hasPointerCapture(drag.pointer)) this.root.releasePointerCapture(drag.pointer);
      if (!drag.moved) return this.editor.syncExitWarning();
      if (drag.preview) {
        this.editor.setTriple("shift",drag.offset);
        this.editor.setTriple("pose",drag.angles);
      } else {
        for (const a of drag.atoms) this.editor.graph.atoms.set(a.id,a);
      }
      this.tools.interaction(false);
      if (drag.preview) this.editor.updatePreview();
      else this.editor.refresh();
    }
  }
  Canvas.handleLayout = handleLayout;
  window.StructureCanvas = Canvas;
})();
