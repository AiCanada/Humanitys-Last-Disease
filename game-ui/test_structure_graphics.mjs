import {test} from "node:test";
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {runInNewContext} from "node:vm";

globalThis.window=globalThis;
for (const name of ["model","io","lighting","view","canvas"]) await import("./structure-"+name+".js");
const {Graph,edge}=StructureModel;
const {ViewState,coloring,editMap,editSummary,traceGroups,surfaceSite,wireBatches}=StructureView;

test("only complete and finite recovery views can replace a live camera",()=>{
  const state={pose:[1,2,3,50,0,0,0,1],projection:"perspective",axis:1,near:-50,far:50,
    distance:100,optics:{base:0,lens:1}};
  assert.ok(StructureView.validCamera(state));
  assert.ok(StructureView.validCamera({...state,projection:"orthographic",axis:.42,
    optics:{base:25,lens:19.2},pose:[1,2,3,50,Math.SQRT1_2,0,Math.SQRT1_2,0]}));
  for(const bad of [null,{},...[
    {pose:state.pose.slice(1)},{pose:[0,0,0,1,0,0,0,0]},{pose:[NaN,0,0,1,0,0,0,1]},
    {projection:"unknown"},{axis:0},{axis:2},{axis:"1"},{distance:-1},{near:51},{far:Infinity},
    {optics:null},{optics:{base:0,lens:33}},{optics:{base:-10,lens:1}},
  ].map(v=>({...state,...v}))]) assert.equal(StructureView.validCamera(bad),false);
});

test("a rigid selection follows its pivot without accumulating error or changing the originals",()=>{
  const {vector}=StructureModel;
  const atoms=[[1,2,5],[7,-9,-4],[-20,0,87],[4,8,6]].map((p,id)=>Object.freeze({id,p:Object.freeze(p)}));
  const graph=new Graph(atoms);
  const node={matrixAutoUpdate:true,matrix:{elements:new Float32Array(16)}};
  const canvas=Object.assign(Object.create(StructureCanvas.prototype),{
    editor:{graph},moving:{renderedMolObj:node,setStyle(){assert.fail("rebuilding a rigid group");}},
  });
  const drag={atoms,origin:vector.center(atoms),transform:"rotate",drawable:node,direction:[-3,.729,2]};
  for (const angle of [90,-180,45,360,10,-720,140.05,0]) {
    canvas.positionModel(drag,[0,0,0],angle);
    assert.deepEqual(drag.centroid,drag.origin);
    assert.equal(node.matrixAutoUpdate,false);
    assert.equal(node.matrixWorldNeedsUpdate,true);
    const e=node.matrix.elements;
    for (const atom of atoms) {
      assert.equal(graph.original.get(atom.id),atom);
      const p=graph.atoms.get(atom.id).p;
      const reference=vector.rotate(atom.p,drag.origin,drag.direction,angle);
      assert.ok(vector.distance(p,reference)<1e-10);
      const actual=p.map((_,j)=>atom.p[0]*e[j]+atom.p[1]*e[4+j]+atom.p[2]*e[8+j]+e[12+j]);
      assert.ok(vector.distance(p,actual)<1e-5);
    }
  }
  for (const a of atoms) assert.deepEqual(graph.atoms.get(a.id).p,a.p);
});

test("a boundary connection keeps its fixed end in place on every drag frame",()=>{
  const atoms=[[2,7,4],[0,0,1],[9,5,2]].map((p,id)=>({id,p}));
  const graph=new Graph(atoms,new Map([[edge(0,1),1],[edge(1,2),1]]));
  graph.selected=new Set([0,1]);
  let styles=0;
  const moving={
    addAtoms(list) {this.list=list;},selectedAtoms(){return this.list;},
    setStyle(){styles++;},globj(){assert.fail("A stationary neighbor cannot share the moving transform");},
  };
  const canvas=Object.assign(Object.create(StructureCanvas.prototype),{
    editor:{graph},viewer:{modelGroup:{},addModel:()=>moving},model:{setStyle(){}},
    tools:{state:{style:"ball"},interaction(){},surface:{hide(){}},clearArrows(){}},
  });
  const drag={atoms:graph.selection,origin:StructureModel.vector.center(graph.selection),transform:"move"};
  canvas.startMotion(drag);
  assert.equal(drag.drawable,undefined);
  for(const delta of [[2,-1,4],[8,12,1],[0,0,0]]) {
    canvas.positionModel(drag,delta,0);
    for (const a of canvas.dynamic) {
      const original=atoms[a.editId];
      const p=graph.selected.has(a.editId)?StructureModel.vector.add(original.p,delta):original.p;
      assert.deepEqual([a.x,a.y,a.z],p);
      assert.deepEqual(graph.atoms.get(a.editId).p,p);
    }
    assert.equal(graph.atoms.get(2),atoms[2]);
    assert.equal(graph.undo.length,0);
  }
  assert.equal(styles,3);
});

function loadCompass() {
  const win={};
  runInNewContext(readFileSync(new URL("./assets/instruments.js",import.meta.url),"utf8"),{
    window:win,devicePixelRatio:2.625,document:{querySelectorAll:()=>[],getElementById:()=>{}},
    ResizeObserver:class { observe(){} },
  });
  return win.previewArt;
}

test("the six views of the compass face the requested axis and handle either quaternion sign",()=>{
  const {axisView}=loadCompass();
  const start = [.5,.5,.5,.5];
  for (const [index,axis] of ["X","Y","Z"].entries()) {
    const {current,pose} = axisView(axis,start);
    assert.equal(current,false);
    const out = ([x,y,z,w])=>[2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)];
    for (const sign of [1,-1]) {
      const opposite = axisView(axis,pose.map(v=>v*sign));
      assert.ok(opposite.current && opposite.reverse);
      assert.ok(Math.abs(out(pose)[index]-1)<1e-9);
      assert.ok(Math.abs(out(opposite.pose)[index]+1)<1e-9);
      const again=axisView(axis,opposite.pose);
      assert.ok(again.current && !again.reverse);
      assert.deepEqual(again.pose,pose);
    }
  }
});

test("touch zoom uses a continuous lens, preserves scale on fold and limits both ends",()=>{
  for (const base of [4,35,135,2600]) for (const axis of [1,.91,.4]) {
    let distance=base/axis, lens=1;
    for (const [factor,ratio] of [[1.3,1.3],[2,2.6],[4,10.4],[10,32],[2,32],[.25,8],[.125,1],[.01,1/3],[3,1]]) {
      const result=StructureView.zoomFrame(base,distance,lens,factor,axis);
      ({distance,lens}=result);
      assert.ok(distance>=Math.max(1,base*.6/axis) && lens>=1);
      assert.ok(Math.abs(result.ratio-ratio)<1e-10);
      const fov=StructureView.zoomFov(20,lens);
      const scale=base*Math.tan(Math.PI/18)/(distance*axis*Math.tan(fov*Math.PI/360));
      assert.ok(Math.abs(scale-ratio)<1e-10);
      if (ratio<=1.3) assert.equal(fov,20);
    }
  }
  for (const factor of [NaN,Infinity,0,-1]) assert.equal(StructureView.zoomFrame(10,10,1,factor,1),null);
});

test("a touch close-up stays on a visible point without moving any coordinates or changing depth",()=>{
  const pts = [{x:0,y:0,z:99},{x:5,y:6,z:4},{x:40,y:7,z:-10}].map(Object.freeze);
  const basis=[1,0,0,0,0,1,0,0,0,0,1,0], slab={near:-20,far:20};
  for (const ortho of [true,false]) {
    const pose=[0,0,0,140,0,0,0,1];
    const keep=()=>StructureView.retainDetail(pts,2,pose,basis,10,2,.5,ortho,slab);
    assert.equal(keep(),1);
    const h=Math.tan(Math.PI/180)*(ortho?10:6);
    assert.ok(Math.abs((pts[1].x+pose[0])/h-.37)<1e-10);
    assert.ok(Math.abs((pts[1].y+pose[1])/h-.6)<1e-10);
    assert.deepEqual(pose.slice(2),[0,140,0,0,0,1]);
    const prior=pose.slice();
    assert.equal(keep(),1);
    assert.deepEqual(pose,prior);
  }
});

test("a close-up can pan across the rendered sphere without catching on the pick radius",()=>{
  const basis=[1,0,0,0,0,1,0,0,0,0,1,0], slab={near:-10,far:10};
  const model={getRadiusFromStyle:(atom,s)=>atom.radius*s.scale};
  for (const ortho of [true,false]) for(const sign of [-1,1]) {
    const style={sphere:{scale:.5},clicksphere:{radius:9}};
    const atom=Object.freeze({x:sign*.35,y:0,z:1,radius:1,style});
    const view=[0,0,0,45,0,0,0,1];
    const keep=()=>StructureView.retainDetail([atom],0,view,basis,10,2,.5,ortho,slab,model);
    keep();
    assert.equal(view[0],0);
    view[0]+=sign*.35;
    keep();
    const limit=.37*Math.tan(Math.PI/180)*(ortho?10:9);
    assert.ok(Math.abs(sign*(view[0]+atom.x)-limit-.4)<1e-10);
    style.sphere.hidden=true;
    keep();
    assert.ok(Math.abs(sign*(view[0]+atom.x)-limit)<1e-10);
    assert.deepEqual(view.slice(1),[0,0,45,0,0,0,1]);
  }
});

test("panning along a rendered stick uses only visible endpoints in a partial preview",()=>{
  const basis=[1,0,0,0,0,1,0,0,0,0,1,0], slab={near:-10,far:10};
  const point=(index,x,z,bonds)=>Object.freeze({index,x,y:0,z,bonds,style:{stick:{radius:.12}}});
  const a=point(8,-3,-1,[20]),b=point(20,3,1,[8]),other=point(14,3,1,[9]);
  const connected=[a,b], partial=[a,other];
  for(const ortho of [true,false]) for(const offset of [-2,-.1,0,.1,2]) {
    const view=[offset,.15,0,45,0,0,0,1], before=view.slice();
    const keep=list=>StructureView.retainDetail(list,1,view,basis,10,2,.5,ortho,slab);
    assert.equal(keep(connected),0);
    assert.deepEqual(view,before);
    keep(partial);
    assert.ok(Math.abs(view[0]-offset)>.6);
    assert.deepEqual(view.slice(2),before.slice(2));
  }
  b.style.stick.hidden=true;
  const view=[0,0,0,45,0,0,0,1];
  StructureView.retainDetail(connected,1,view,basis,10,2,.5,true,slab);
  assert.ok(Math.abs(view[0])>2);
});

test("orientation letters match the handles and stay separated at the display edges",()=>{
  const labels=[],noop=()=>{},win={previewArt:loadCompass()};
  const ctx={setTransform:noop,clearRect:noop,translate:noop,stroke:noop,fill:noop,
    arc:noop,beginPath:noop,moveTo:noop,lineTo:noop,
    fillText(label,x,y) { labels.push({label,x,y,color:this.fillStyle}); }};
  const canvas={getContext:()=>ctx,clientWidth:0,clientHeight:0};
  win.previewArt.drawAxes(canvas,[0,0,0,1]);
  assert.equal(labels.length,0);
  const hues={X:"#ff867c",Y:"#70ebaf",Z:"#7dbbff"};
  for (const [width,height,diameter] of [[54,54,24],[56,54,24],[82,30,24],[80,39,24],[80,42,24],
    [90,42,28],[90,66,28],[96,41,28],[96,62,28],[96,82,28],[116,76,36],[140,92,44]]) {
    Object.assign(canvas,{clientWidth:width,clientHeight:height});
    const buttons=["X","Y","Z"].map(()=>({offsetWidth:diameter,style:{}}));
    for (let i=0;i<360;i++) {
      const a=i*Math.PI/180, b=i*Math.PI/15;
      const q=[Math.sin(a)*Math.cos(b),Math.sin(a)*Math.sin(b),0,Math.cos(a)];
      win.previewArt.drawAxes(canvas,q,buttons);
      const points=buttons.map(button=>button.style.translate.split(" ").map(parseFloat));
      for (const [j,[x,y]] of points.entries()) {
        assert.ok(Math.abs(x)<=(width-diameter)/2 && Math.abs(y)<=(height-diameter)/2);
        for (const [u,v] of points.slice(j+1)) {
          assert.ok(Math.hypot(x-u,y-v)>=diameter);
          assert.ok(Math.max(Math.abs(x-u),Math.abs(y-v))>=diameter);
        }
      }
    }
  }
  for (const [width,height] of [[42,39],[44,41],[60,57],[75,72]]) {
    Object.assign(canvas,{clientWidth:width,clientHeight:height});
    // Include both an edge-on axis and exact overlap of projected tips.
    for (let deg=0;deg<360;deg+=5) for (const axis of [0,1,2]) {
      const rad=deg*Math.PI/360,view=[0,0,0,Math.cos(rad)];
      view[axis]=Math.sin(rad);
      labels.length=0;
      win.previewArt.drawAxes(canvas,view);
      assert.equal(canvas.width,width*2);
      assert.equal(canvas.height,height*2);
      assert.deepEqual(Object.fromEntries(labels.map(p=>[p.label,p.color])),hues);
      for (const p of labels) {
        assert.ok(Math.abs(p.x)<=width/2-6 && Math.abs(p.y)<=height/2-6);
        for (const q of labels) if (p!==q) assert.ok(Math.hypot(p.x-q.x,p.y-q.y)>=11);
      }
    }
  }
});

function display(accept=()=>true) {
  const calls=[];
  const doc={createElement(tag) {
    assert.equal(tag,"canvas");
    return {ownerDocument:doc,getContext(api,settings) {
      calls.push({api,settings,canvas:this});
      if (accept(api,settings)) return {isContextLost:()=>false};
      return null;
    }};
  }};
  const target={ownerDocument:doc};
  const mol={createViewer(element,config) {
    assert.equal(element,target);
    assert.ok("OffscreenCanvas" in window);
    return config;
  }};
  return {calls,create:(options,dedicated)=>StructureLighting.createViewer(mol,target,options,dedicated)};
}

test("the editor requests the fastest WebGL 2 device on the first paintable canvas",()=>{
  const previous=Object.getOwnPropertyDescriptor(window,"OffscreenCanvas");
  const {create,calls}=display();
  const config=create({backgroundAlpha:0});
  assert.equal(calls.length,1);
  assert.equal(calls[0].api,"webgl2");
  assert.deepEqual(calls[0].settings,{alpha:true,premultipliedAlpha:true,depth:true,
    antialias:true,preserveDrawingBuffer:true,powerPreference:"high-performance"});
  assert.equal(calls[0].canvas,config.canvas);
  assert.deepEqual([config.rows,config.cols,config.row,config.col],[1,1,0,0]);
  assert.equal(config.precision,"highp");
  assert.equal(config.upscale,true);
  assert.equal(config.backgroundAlpha,0);
  assert.deepEqual(Object.getOwnPropertyDescriptor(window,"OffscreenCanvas"),previous);
  const preview={backgroundAlpha:1};
  assert.equal(create(preview,false),preview);
  assert.equal(calls.length,1,"small previews share the library context");
});

test("hidden viewports keep their last allocated buffers and resume when both dimensions return",()=>{
  const calls=[];
  const viewer={WIDTH:300,HEIGHT:250,updateSize(){calls.push([this.WIDTH,this.HEIGHT]);},
    show(flag){calls.push(flag);return this;}};
  const mol={createViewer:()=>viewer};
  const created=StructureLighting.createViewer(mol,{ownerDocument:{}},{},false);
  assert.equal(created,viewer);
  created.updateSize();
  for (const [WIDTH,HEIGHT] of [[0,780],[380,0],[0,0]]) {
    Object.assign(created,{WIDTH,HEIGHT});
    created.updateSize();
    created.show("unavailable");
  }
  assert.deepEqual(calls,[[300,250]]);
  Object.assign(created,{WIDTH:812,HEIGHT:644});
  created.updateSize();
  assert.equal(created.show("ready"),viewer);
  assert.deepEqual(calls,[[300,250],[812,644],"ready"]);
});

test("try compatible WebGL 2 settings before falling back to WebGL 1",()=>{
  for (const [accept,n] of [
    [(_,attrs)=>!attrs.powerPreference,2],
    [(_,attrs)=>!attrs.antialias,3],
    [api=>{ if (api==="webgl2") throw Error("disabled"); return true; },4],
  ]) {
    const {create,calls}=display(accept);
    const config=create({});
    assert.equal(calls.length,n);
    assert.ok(calls.every(c=>c.canvas===config.canvas));
    assert.equal(calls.at(-1).api,n===4 ? "webgl" : "webgl2");
  }
  assert.throws(()=>display(()=>false).create({}),/3D graphics are unavailable/);
});

test("preview and editor capabilities are independent and temporary probe contexts are released",()=>{
  const sample=(shared,direct)=>{
    const calls=[];
    const probe=api=>({isContextLost:()=>false,getExtension:()=>({loseContext:()=>calls.push("release "+api)})});
    const doc={defaultView:{OffscreenCanvas:class {
      getContext(api) { calls.push("offscreen "+api); return shared ? probe("offscreen") : null; }
    }},createElement:()=>({getContext(api) {
      if (api==="bitmaprenderer") return {};
      calls.push(api);
      return api===direct ? probe("display") : null;
    }})};
    const target={ownerDocument:doc}, mol={createViewer:(_,options)=>options};
    return {calls,edit:()=>StructureLighting.canDisplay(doc),preview:()=>StructureLighting.createViewer(mol,target,{},false)};
  };
  const shared=sample(true,"webgl2");
  for (let i=0;i<3;i++) {
    assert.deepEqual(shared.preview(),{});
    assert.ok(shared.edit());
  }
  assert.deepEqual(shared.calls,["offscreen webgl2","release offscreen","webgl2","release display"]);
  const legacy=sample(false,"webgl");
  assert.equal(legacy.preview().upscale,false);
  assert.equal(legacy.calls.at(-1),"webgl");
  assert.ok(legacy.edit());
  assert.ok(!legacy.calls.includes("release display"),"retain the live display context");
  const partial=sample(true,null);
  assert.deepEqual(partial.preview(),{});
  assert.equal(partial.edit(),false);
  const blocked=sample(false,null);
  assert.throws(blocked.preview,/3D graphics are unavailable/);
  assert.equal(blocked.edit(),false);
});

test("a replacement renderer gets a fresh canvas, material hooks and a fresh, optional GPU label",()=>{
  const {create,calls}=display();
  const config=create({});
  let device="ANGLE (NVIDIA, NVIDIA GeForce RTX 4060 Laptop GPU (0x000028E0) Direct3D11 vs_5_0 ps_5_0, D3D11)";
  const build=()=>{};
  const renderer=()=>({buildProgram:build,isWebGL1:()=>false,getContext:()=>({
    getExtension:()=>device && {UNMASKED_RENDERER_WEBGL:23},getParameter:()=>device,
  })});
  let gpu=renderer(),count=0;
  const viewer={getConfig:()=>config,getRenderer:()=>gpu,setupRenderer() {
    assert.equal(this,viewer);
    assert.ok(config.canvas);
    gpu=renderer();
  }};
  const lights=new StructureLighting(viewer,()=>{ count++;assert.notEqual(gpu.buildProgram,build); });
  assert.equal(lights.adapter,"NVIDIA GeForce RTX 4060 Laptop GPU");
  device=null;
  delete config.canvas;
  viewer.setupRenderer();
  assert.equal(count,1);
  assert.equal(lights.adapter,"");
  assert.equal(lights.available,true);
  assert.notEqual(calls[0].canvas,config.canvas);
  assert.equal(calls[1].settings.powerPreference,"high-performance");
});

test("saved styles contain only validated presentation data and leave framing, files and export options out",()=>{
  const {captureStyle,readStyle}=StructureView;
  const state=Object.assign(new ViewState(),{projection:"orthographic",selection:[1,2],
    filename:"private.txt",resolution:4096,annotations:true,showScale:false,transparent:true});
  const probe=s=>readStyle(JSON.stringify(s));
  for(const lighting of ["studio","scientific","gallery","softbox","soft","daylight","dramatic","illustration"]) {
    state.update("lighting",lighting);
    const saved=captureStyle(state);
    assert.deepEqual(probe(saved),saved);
    for(const key of ["projection","selection","filename","resolution","annotations","showScale","transparent",
      "fine","smooth","bookmarks","camera","previousStyle"]) assert.equal(Object.hasOwn(saved,key),false,key);
    state.update("material","metal");
    state.update("tint","#43eAF0");
    state.update("colorScale","viridis");
    const custom=captureStyle(state);
    assert.equal(custom.lighting,"custom");
    assert.equal(custom.tint,"#43eAF0");
    assert.deepEqual(probe(custom),custom);
    assert.equal(saved.lighting,lighting);
  }
  const saved=captureStyle(state);
  const legacy={...saved};
  delete legacy.cast;
  delete legacy.softness;
  assert.deepEqual(probe(legacy),{...saved,cast:0,softness:40});
  for (const key of Object.keys(saved)) {
    const partial={...saved};
    delete partial[key];
    assert.equal(probe(partial),null,key);
  }
  for(const bad of [{style:"__proto__"},{lighting:"constructor"},{material:"toString"},
      {color:["chain"]},{colorScale:"<svg>"},{background:null},{guides:0},{roughness:11},
      {exposure:"0"},{key:-1},{tint:"#54321"},{tint:"#ee88ee00"},{cut:0},{opacity:96},
      {original:4.5},{showKey:"false"},{layered:null},{azimuth:360},{unknown:true},
      {cast:101},{softness:-1},{cast:"10"},{softness:30.5}])
    assert.equal(probe({...saved,...bad}),null,JSON.stringify(bad));
  for (const invalid of [null,"", "{","[]","null",1," ".repeat(2049)+JSON.stringify(saved)])
    assert.equal(readStyle(invalid),null);
});

test("lighting presets switch all lights together without changing the camera, display or export",()=>{
  const state=new ViewState();
  assert.equal(state.style,"alternate");
  state.update("style","glass");
  state.update("resolution","4096");
  state.update("projection","orthographic");
  state.update("lighting","illustration");
  assert.equal(state.cel,true);
  assert.equal(state.background,"paper");
  state.update("rim",65);
  assert.equal(state.lighting,"custom");
  assert.equal(state.cel,false);
  state.update("lighting","dramatic");
  assert.equal(state.background,"ink");
  state.update("smooth",false);
  state.update("lighting","soft");
  assert.equal(state.bounce,84);
  assert.equal(state.smooth,true);
  state.update("bounce",48);
  assert.equal(state.lighting,"custom");
  state.update("lighting","softbox");
  assert.deepEqual([state.material,state.cast,state.softness],["satin",78,56]);
  state.update("softness",0);
  assert.equal(state.lighting,"custom");
  state.update("lighting","studio");
  assert.deepEqual([state.cast,state.softness],[0,40]);
  assert.equal(state.bounce,0);
  assert.equal(state.rim,new ViewState().rim);
  assert.equal(state.projection,"orthographic");
  assert.equal(state.resolution,"4096");
  assert.equal(state.style,"glass");
});

test("the light disc reaches the entire front hemisphere and preserves direction at the pole",()=>{
  const {lampAngles}=StructureView;
  assert.deepEqual(lampAngles(0,0,178),{azimuth:178,tilt:0});
  assert.deepEqual(lampAngles(.5,0,0),{azimuth:0,tilt:45});
  assert.deepEqual(lampAngles(0,-1,30),{azimuth:90,tilt:90});
  assert.deepEqual(lampAngles(-2,0,30),{azimuth:180,tilt:90});
  for(let tilt=5;tilt<=90;tilt+=5)for(let azimuth=0;azimuth<360;azimuth++) {
    const a=azimuth*Math.PI/180;
    assert.deepEqual(lampAngles(tilt/90*Math.cos(a),-tilt/90*Math.sin(a),0),{azimuth,tilt});
  }
});

test("the light camera is finite, right handed and stable through both poles and the horizon",()=>{
  const {lampBasis,lampBounds}=StructureLighting;
  const dot=(a,b)=>a.reduce((sum,x,i)=>sum+x*b[i],0);
  for(let tilt=0;tilt<=90;tilt+=5) for(let azimuth=0;azimuth<360;azimuth++) {
    const a=azimuth*Math.PI/180, b=tilt*Math.PI/180;
    const [u,v,w]=lampBasis([Math.sin(b)*Math.cos(a),Math.sin(b)*Math.sin(a),Math.cos(b)]);
    for(const axis of [u,v,w]) assert.ok(Math.abs(dot(axis,axis)-1)<1e-12);
    for(const pair of [[u,v],[v,w],[w,u]]) assert.ok(Math.abs(dot(...pair))<1e-12);
    const cross=u.map((_,i)=>u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3]);
    assert.ok(dot(cross,w)>1-1e-12);
  }
  assert.equal(lampBounds([]),null);
  assert.equal(lampBounds([{x:NaN,y:1,z:1}]),null);
  assert.deepEqual(lampBounds([{x:11,y:4,z:20}]),{x:11,y:4,z:20,radius:3.5});
  assert.deepEqual(lampBounds([{x:-3,y:4,z:10},{x:3,y:12,z:10}]),{x:0,y:8,z:10,radius:8.5});
});

test("material, exposure and light position are per viewer and reset with a preset",()=>{
  const renderer={buildProgram:(fragment,vertex,values)=>values,isWebGL1:()=>false};
  const state=new ViewState();
  const paint=new StructureLighting({getRenderer:()=>renderer});
  const code=renderer.buildProgram("original","varying vec3 vLightFront;",{directionalLightDirection:{}},{});
  const vars=code.studioSurface.value;
  state.update("lighting","gallery");
  paint.update(state);
  assert.equal(state.material,"ceramic");
  assert.deepEqual(vars,[1,.28,0,1]);
  state.update("material","metal");
  state.update("exposure",10);
  state.update("tilt",0);
  paint.update(state);
  assert.equal(state.lighting,"custom");
  assert.equal(paint.key[2],1);
  assert.deepEqual(vars,[1,.34,.85,2]);
  state.update("material","unlit");
  paint.update(state);
  assert.equal(vars[0],2);
  assert.equal(Math.hypot(...paint.contact.slice(0,3)),0);
  state.update("lighting","studio");
  paint.update(state);
  assert.deepEqual(vars,[0,.4,0,1]);
  assert.ok(Math.abs(Math.hypot(...paint.key.slice(0,3))-1)<1e-10);
  assert.deepEqual(state,new ViewState());
});

test("material hooks are scoped to one WebGL2 context and update lighting without recompiling",()=>{
  const build=(fragment,vertex,values,flags)=>({fragment,vertex,values,flags});
  const old={buildProgram:build,isWebGL1:()=>true};
  const gpu={buildProgram:build,isWebGL1:()=>false};
  let renderer=old;
  const lights=new StructureLighting({getRenderer:()=>renderer});
  assert.equal(lights.available,false);
  assert.equal(old.buildProgram,build);
  renderer=gpu;
  const state=new ViewState();
  lights.update(state,false);
  assert.equal(lights.available,true);
  assert.equal(old.buildProgram,build);
  const program=gpu.buildProgram("original","varying vec3 vLightFront;",{directionalLightDirection:{}},{});
  assert.match(program.fragment,/studioColor/);
  const prev=program.values.studioKey.value.slice();
  state.update("azimuth",5);
  lights.update(state,false);
  assert.notDeepEqual(program.values.studioKey.value,prev);
  const unknown=gpu.buildProgram("another","shader",{}, {});
  assert.equal(unknown.fragment,"another");
  const uniforms={projinv:{},radius:{},total_strength:{}};
  const shadows=gpu.buildProgram("uniform sampler2D depthmap;","varying highp vec2 vTexCoords;",uniforms,{});
  assert.match(shadows.fragment,/horizon/);
  assert.equal(shadows.values,uniforms);
  assert.equal(gpu.buildProgram("other depth pass","varying highp vec2 vTexCoords;",uniforms,{}).fragment,
    "other depth pass");
  const unsupported=gpu.buildProgram("other geometry","new format",{directionalLightDirection:{}},{fragdepth:true});
  assert.equal(unsupported.fragment,"other geometry");
});

test("the depth pass binds the new light only on changes and restores its previous program",()=>{
  const events=[];
  const ctx={
    useProgram:program=>events.push(program.id),
    getUniformLocation:(program,name)=>({program,name}),
    uniform4fv:(loc,vec)=>events.push([loc.name,...vec]),
  };
  const prior={id:"previous"};
  const gpu={isWebGL1:()=>false,getContext:()=>ctx,_currentProgram:prior,
    buildProgram:()=>({id:"depth"}),setShading:pass=>events.push(pass)};
  const light=new StructureLighting({getRenderer:()=>gpu});
  const state=new ViewState();
  light.update(state);
  assert.ok(light.contacts);
  gpu.buildProgram("uniform sampler2D depthmap;","varying highp vec2 vTexCoords;",
    {projinv:{},total_strength:{},radius:{}},{});
  gpu.setShading("first");
  const initial=events[1];
  assert.deepEqual(events,["depth",["contactLight",...light.contact],"previous","first"]);
  assert.ok(Math.hypot(...initial.slice(1,4))>0);
  state.update("fill",20);
  light.update(state);
  gpu.setShading("next");
  assert.deepEqual(events.slice(4),["next"]);
  state.update("occlusion",0);
  light.update(state);
  gpu.setShading("only");
  assert.deepEqual(events.slice(-4),["depth",[...initial.slice(0,4),1],"previous","only"]);
  state.update("key",0);
  light.update(state);
  assert.equal(Math.hypot(...light.contact.slice(0,3)),0);
  state.update("lighting","scientific");
  assert.equal(state.contact,0);
  light.update(state);
  ctx.uniform4fv=()=>{throw Error("simulated upload failure");};
  assert.throws(()=>gpu.setShading("unreachable"),/simulated upload failure/);
  assert.equal(events.at(-1),"previous");
});

test("display targets invalidate on replacement, size and context loss without touching shared renderers",()=>{
  const calls=[];
  const canvas=new EventTarget();
  const gl={canvas,bindTexture(){},bindFramebuffer(){},framebufferTexture2D(){},clearDepth(){}};
  const make=(props={})=>({
    isWebGL1:()=>false,getContext:()=>gl,rows:1,cols:1,
    _viewportWidth:200,_viewportHeight:140,buildProgram(){},
    initFrameBuffer() {
      calls.push("init");
      this._AOshader={};
      this._depthTexture={};
      this._targetTexture={};
      this._fb={};
    },
    setFrameBuffer() {
      calls.push("allocate");
      this._shadingTexture={};
      this._scratchTexture={};
    },
    clearShading(){ calls.push("clear"); },
    ...props,
  });
  const attach=gpu=>new StructureLighting({getRenderer:()=>gpu,getConfig:()=>({canvas})});
  const gpu=make();
  const draw=()=>{ gpu.initFrameBuffer(); gpu.setFrameBuffer(); };
  draw(); // Stock renderer before installing the depth shader.
  attach(gpu);
  gpu.setFrameBuffer();
  draw();
  draw();
  assert.deepEqual(calls.splice(0),["init","allocate","allocate","init","allocate","clear"]);
  gpu._viewportWidth++;
  draw();
  gpu._viewportHeight++;
  draw();
  gpu.setFrameBuffer();
  assert.deepEqual(calls.splice(0),["allocate","allocate","clear"]);
  for (const slot of ["_fb","_depthTexture","_shadingTexture","_scratchTexture","_targetTexture"]) {
    gpu[slot]={};
    gpu.setFrameBuffer();
    gpu.setFrameBuffer();
    assert.deepEqual(calls.splice(0),["allocate","clear"],slot);
  }
  canvas.dispatchEvent(new Event("webglcontextlost"));
  draw();
  assert.deepEqual(calls.splice(0),["init","allocate"]);
  // With a visibility pass, replace the stock shader even when no resize
  // callback runs between installation and the very first drawing call.
  const lit=make({setShading(){},_currentProgram:null});
  lit.initFrameBuffer();
  lit.setFrameBuffer();
  const stock=lit._AOshader;
  attach(lit);
  lit.setFrameBuffer();
  assert.notEqual(lit._AOshader,stock);
  const first=lit._AOshader;
  lit.initFrameBuffer();
  lit.setFrameBuffer();
  assert.equal(lit._AOshader,first);
  assert.deepEqual(calls.splice(0),["init","allocate","init","allocate","clear"]);
  for (const options of [{rows:2},{cols:2},{_bitmap:{}},{isWebGL1:()=>true},{clearShading:null}]) {
    const other=make(options);
    const init=other.initFrameBuffer, set=other.setFrameBuffer;
    attach(other);
    assert.equal(other.initFrameBuffer,init);
    assert.equal(other.setFrameBuffer,set);
  }
});

test("clear transparent pixels to black and present the composited layer exactly once",()=>{
  const events=[];
  const gpu={
    isWebGL1:()=>false,buildProgram:()=>{},
    setClearColorHex(color,alpha) {events.push([color,alpha]);},
    setBlending(enabled) {events.push(["blend",enabled]);},
    renderFrameBuffertoScreen() {events.push("present");},
  };
  const material=new StructureLighting({getConfig:()=>({canvas:{}}),getRenderer:()=>gpu});
  material.update(new ViewState());
  gpu.setClearColorHex(0x0c1827,0);
  gpu.setClearColorHex(0xffffff,1);
  gpu.renderFrameBuffertoScreen();
  assert.deepEqual(events,[[0,0],[0xffffff,1],["blend",false],"present"]);
});

test("Results previews reuse their own lighting program while switching paper and studio",()=>{
  const build=(fragment,vertex,values)=>values;
  const create=()=>{
    const gpu={buildProgram:build,isWebGL1:()=>false};
    const view={getRenderer:()=>gpu};
    StructureView.previewLighting(view);
    const values=gpu.buildProgram("original","varying vec3 vLightFront;",{directionalLightDirection:{}},{});
    return {gpu,view,values};
  };
  const a=create(), b=create(), active=a.gpu.buildProgram;
  assert.equal(a.values.studioLayer.value[3],1);
  StructureView.previewLighting(a.view,true);
  assert.equal(a.gpu.buildProgram,active);
  assert.equal(a.values.studioLayer.value[3],0);
  assert.equal(b.values.studioLayer.value[3],1);
  assert.notDeepEqual(a.values.studioKey.value,b.values.studioKey.value);
});

test("closing a fullscreen preview resumes missing samples only on visible, unfinished cards",()=>{
  const requested=[],lights=[];
  let notify,focused=false;
  const doc={
    defaultView:{IntersectionObserver:class {
      constructor(callback){ notify=callback; }
      observe(){}
    }},
    documentElement:{matches:()=>false},
    scrollingElement:{scrollTop:240},
    querySelector:()=>null,
    querySelectorAll:()=>cards,
  };
  const cards=[0,1,2].map(()=>({ownerDocument:doc}));
  const button={ownerDocument:doc,getClientRects:()=>[{}],focus(){ focused=true; }};
  const original=window.StructureLighting;
  try {
    window.StructureLighting=class {
      constructor({id}) {
        lights.push(this);
        this.samples={queue:()=>requested.push(id),cancel(){}};
      }
      update(){}
    };
    cards.forEach((stage,id)=>StructureView.previewLighting({id,setBackgroundColor(){}},false,stage));
    const close=StructureView.previewReturn(button);
    doc.fullscreenElement={contains:node=>node===cards[0]};
    doc.scrollingElement.scrollTop=0;
    notify(cards.map((target,i)=>({target,isIntersecting:i!==2})));
    lights[0].samples.refined=true;
    assert.equal(lights[1].canRefine(),false);
    requested.length=0;
    doc.fullscreenElement=null;
    close();
    assert.deepEqual(requested,[1]);
    assert.ok(focused);
    assert.equal(doc.scrollingElement.scrollTop,240);
    lights[1].samples.refined=true;
    close();
    assert.deepEqual(requested,[1]);
    assert.equal(lights[2].canRefine(),false);
    lights[2].samples.resumeRefinement=true;
    assert.equal(lights[2].canRefine(),true);
    close();
    assert.deepEqual(requested,[1,2]);
  } finally {
    window.StructureLighting=original;
  }
});

test("a lost context recovers its own previews and a page resume refreshes the entire visible set",()=>{
  const doc=new EventTarget(), win=new EventTarget(), stages=[],calls=[];
  let redraw;
  win.requestAnimationFrame=fn=>{ redraw=fn; return 1; };
  win.cancelAnimationFrame=()=>{ redraw=null; };
  Object.assign(doc,{defaultView:win,documentElement:{matches:()=>false},querySelectorAll:()=>stages});
  const shared=new EventTarget(), separate=new EventTarget(), lost=new Set();
  const previous=window.StructureLighting;
  try {
    window.StructureLighting=null;
    for (const [id,canvas] of [shared,shared,separate].entries()) {
      const stage={ownerDocument:doc,setAttribute(){},clientWidth:200,clientHeight:200};
      const gpu={getContext:()=>({canvas}),isLost:()=>lost.has(canvas)};
      stages.push(stage);
      StructureView.previewLighting({getRenderer:()=>gpu,setBackgroundColor(){},
        show:()=>calls.push("show"+id),resize:()=>calls.push("resize"+id)},false,stage);
    }
    lost.add(shared);
    shared.dispatchEvent(new Event("webglcontextlost"));
    redraw();
    assert.deepEqual(calls.splice(0),["resize0","resize1"]);
    lost.clear();
    doc.dispatchEvent(new Event("visibilitychange"));
    lost.add(separate);
    separate.dispatchEvent(new Event("webglcontextlost"));
    redraw();
    assert.deepEqual(calls.splice(0),["show0","show1","resize2"]);
    lost.clear();
    stages[0].clientHeight=0;
    doc.dispatchEvent(new Event("visibilitychange"));
    redraw();
    assert.deepEqual(calls,["show1","show2"]);
  } finally {
    window.StructureLighting=previous;
  }
});

test("orthographic scale uses CSS pixels and is independent of orientation and translation",()=>{
  function camera(components) {
    return {modelToScreen:sites=>sites.map(({x,y,z})=>({x:135+x*components[0]+y*components[1]+z*components[2]}))};
  }
  const front=StructureView.scaleBar(camera([10,0,0]),800);
  assert.deepEqual(front,{label:"10 Å",pixels:100});
  assert.deepEqual(StructureView.scaleBar(camera([6,0,-8]),800),front);
  assert.deepEqual(StructureView.scaleBar(camera([0,20,0]),800),{label:"5 Å",pixels:100});
  assert.deepEqual(StructureView.scaleBar(camera([0,0,1000]),800),{label:"0.1 Å",pixels:100});
  assert.deepEqual(StructureView.scaleBar(camera([10,0,0]),320),{label:"5 Å",pixels:50});
  assert.equal(StructureView.scaleBar(camera([0,0,0]),800),null);
  assert.equal(StructureView.scaleBar(camera([10,0,0]),0),null);
});

test("XYZ labels follow projected axes and stay separately selectable at the edges",()=>{
  for (const projection of [
    [[.92,0],[0,-1],[.48,-.075]], // X and Z used to hit the same label
    [[.7,0],[0,-1],[.7,0]],
    [[1,0],[0,-1],[0,0]],
    [[-.7,.3],[-.35,-.9],[.6,-.37]],
    [[-.168,-.331],[-.5,-.783],[-.849,.527]],
  ]) for (const [width,height,head,foot] of [[188,181,39,30],[219,180,17,30],[650,670,44,98]]) {
    for (const x of [0, width/2, width-1]) for (const y of [0, height/2, height-1]) {
      const origin=Object.freeze([x,y]);
      const {anchor,tips}=StructureCanvas.handleLayout(origin,projection,1,width,height,head,foot);
      assert.equal(tips.length,3);
      tips.forEach(([dx,dy],i)=>{
        const [a,b]=projection[i];
        if (a || b) {
          assert.ok(Math.abs(dx*b-dy*a)<1e-8);
          assert.ok(dx*a+dy*b>0);
        } else assert.ok(dx===0 && dy>0);
        const u=anchor[0]+dx, v=anchor[1]+dy;
        assert.ok(u>=12 && u<=width-12 && v>=head+12 && v<=height-foot-12);
        assert.ok(Math.hypot(u-x,v-y)>=23);
        for (const [p,q] of tips.slice(0,i)) assert.ok(Math.hypot(dx-p,dy-q)>=30);
      });
    }
  }
});

test("Results resizes the current pose and resets to the original fit on the new short edge",()=>{
  for (const width of [0,220,660]) {
    const stage={clientWidth:width,clientHeight:400};
    let calls=0, current=Object.freeze([1,2,3,10,0,0,0,1]);
    const viewer={
      getView:()=>current,
      getPerceivedDistance:()=>150-current[3],
      zoom(scale) { current=Object.freeze([1,2,3,150-this.getPerceivedDistance()/scale,0,0,0,1]); },
      setView(view) { current=Object.freeze(view); calls++; },
    };
    const camera=StructureView.previewFrame(viewer,stage,.85);
    const initial=140/.85;
    const axis=()=>Math.min(1,stage.clientWidth/stage.clientHeight)||1;
    const extent=()=>viewer.getPerceivedDistance()*axis();
    assert.ok(Math.abs(extent()-initial)<1e-8);
    const close=Object.freeze([9,3,1,150-40/axis(),0,.6,0,.8]);
    current=close;
    camera.resize();
    assert.equal(calls,0);
    stage.clientWidth=0;
    camera.resize();
    assert.equal(current,close);
    for (const w of [190,960,340,180,890,280]) {
      stage.clientWidth=w;
      camera.resize();
      assert.ok(Math.abs(extent()-40)<1e-8);
      assert.deepEqual(current.slice(0,3),close.slice(0,3));
      assert.deepEqual(current.slice(4),close.slice(4));
    }
    camera.restore();
    assert.ok(Math.abs(extent()-initial)<1e-8);
    assert.deepEqual(current.slice(0,3),[1,2,3]);
    assert.deepEqual(current.slice(4),[0,0,0,1]);
  }
});

test("a tall edit canvas preserves short-axis scale, pan, quaternion and intentional close-ups",()=>{
  const {shortAxis,matchFraming}=StructureView;
  assert.equal(shortAxis(0,100),0);
  assert.equal(shortAxis(90,0),0);
  const wide=shortAxis(800,600), tall=shortAxis(560,752);
  const original=Object.freeze([3,4,-1,119.25,0,-Math.SQRT1_2,0,Math.SQRT1_2]);
  for (const from of [0,wide,shortAxis(600,600)]) assert.equal(matchFraming(original,30.75,from,wide),original);
  for (const d of [3,30.75,180]) {
    const start=[...original];
    start[3]=150-d;
    const next=matchFraming(start,d,wide,tall);
    assert.ok(Math.abs((150-next[3])*tall-d)<1e-9);
    assert.deepEqual(next.slice(0,3),original.slice(0,3));
    assert.deepEqual(next.slice(4),original.slice(4));
    const restored=matchFraming(next,150-next[3],tall,wide);
    assert.ok(Math.abs(restored[3]-start[3])<1e-9);
  }
});

test("the full outer edge fits perspective and parallel planes, including rotated off-center objects",()=>{
  const view=[-2,0,0,0], identity=[1,0,0,0,0,1,0,0,0,0,1,0];
  const yaw=[0,0,-1,0,0,1,0,0,1,0,0,0];
  const base={aspect:1,fov:90,orthographic:false,radius:1,fillX:1,fillY:1};
  const d=(atoms,options={},matrix=identity)=>StructureView.framedDistance(atoms,view,matrix,{...base,...options});
  const points=[{x:5,y:1,z:2},{p:[2,-4,0]}];
  assert.ok(Math.abs(d(points)-(5+Math.SQRT2))<1e-9);
  assert.ok(Math.abs(d(points,{orthographic:true})-5)<1e-9);
  assert.ok(Math.abs(d(points,{aspect:.5})-(8+Math.sqrt(5)))<1e-9);
  assert.ok(Math.abs(d(points,{fillY:.5,orthographic:true})-10)<1e-9);
  assert.ok(Math.abs(d(points,{},yaw)-(4+Math.SQRT2))<1e-9);
  assert.equal(d([]),0);
  assert.equal(d(points,{aspect:0}),0);
});

test("switching projection keeps the pivot at the same scale for wide, square and tall canvases",()=>{
  for (const aspect of [1,2.1,.75]) {
    const fov=StructureView.orthographicFov(20,aspect);
    const width=700*aspect, distance=110;
    const ortho=width/(2*distance*Math.tan(fov*Math.PI/180));
    const perspective=700/(2*distance*Math.tan(10*Math.PI/180));
    assert.ok(Math.abs(ortho-perspective)<1e-8);
  }
});

test("Results colors follow recorded roles across labels, working copies and partial views",()=>{
  const atoms = [
    {elem:"C",lchain:"B",chain:"A"}, {elem:"C",chain:"unknown"},
    {elem:"C",chain:"A"}, {elem:"C",chain:"10"},
  ].map(Object.freeze);
  assert.equal(StructureView.roleColors(null,atoms),null);
  assert.equal(StructureView.roleColors({target:[],binder:[]},atoms),null);
  const roles = {target:["A","10"],binder:["B"]};
  assert.equal(StructureView.resultColorMode(roles,atoms),"role");
  assert.equal(StructureView.resultColorMode(null,atoms),"default");
  assert.equal(StructureView.resultColorMode({byChain:true},[atoms[0]]),"default");
  assert.equal(StructureView.resultColorMode({byChain:true},[atoms[0],atoms[2]]),"chain");
  assert.equal(StructureView.resultColorMode({byChain:true,...roles},atoms),"role");
  const chains = coloring("chain",[atoms[0],atoms[2]]);
  assert.deepEqual(chains.legend.map(([name])=>name),["A","B"]);
  assert.notEqual(chains.get(atoms[0]),chains.get(atoms[2]));
  const colors = StructureView.roleColors(roles,atoms);
  assert.deepEqual(atoms.map(colors.get),[0x006400,0xffa500,0xa9a9a9,0xa9a9a9]);
  assert.deepEqual(colors.legend,[["Disease",0xa9a9a9],["Binder",0x006400],["Other",0xffa500]]);
  assert.equal(colors.get({elem:"C",chain:"B"}),0x006400);
  assert.deepEqual(StructureView.roleColors(roles,[atoms[0]]).legend,[["Binder",0x006400]]);
  assert.deepEqual(StructureView.roleColors(roles,atoms.slice(2)).legend,[["Disease",0xa9a9a9]]);
  assert.deepEqual(StructureView.roleColors(roles,atoms.toReversed()).legend,colors.legend);
});

test("chain labels have 128 stable swatches and distinguish blank IDs, zero and literal dashes",()=>{
  const sample=Array.from({length:128},(_,i)=>({chain:"ID"+i}));
  const colors=coloring("chain",sample);
  assert.equal(new Set(colors.legend.map(([,c])=>c)).size,128);
  assert.deepEqual(colors.legend.slice(0,8).map(([,c])=>c),
    [0x59d9c9,0xffa178,0x8eafff,0xd29afa,0xeccd71,0xa1e0a4,0xf18da0,0x7bcdef]);
  assert.deepEqual(coloring("chain",sample.reverse()).legend,colors.legend);
  const blank=coloring("chain",[{}, {chain:" "},{chain:"–"},{chain:0},{chain:"Chain"}]);
  assert.deepEqual(blank.legend.map(([s])=>s),["","0","Chain","–"]);
  assert.equal(blank.get({}),blank.get({chain:" "}));
  assert.notEqual(blank.get({}),blank.get({chain:"–"}));
});

test("a dense figure key preserves selection and accounts for every omitted label",()=>{
  const layout=StructureView.legendLayout;
  const entries=[["Selection 2",0xffcf68],...Array.from({length:200},(_,i)=>["Series-"+i,i])];
  for (const max of [80,104,210,363,970]) {
    for (const count of [0,1,4,13,42,83,100,122,201]) {
      const {rows,omitted}=layout(entries.slice(0,count),max,12,t=>t.length*7);
      assert.ok(rows.length<=3 && rows.every(r=>r.width<=max));
      const items=rows.flatMap(r=>r.items);
      if (count) assert.equal(items[0].name,"Selection 2");
      if (omitted) assert.equal(items.pop().name,"+"+omitted);
      assert.deepEqual(items.map(({name,color})=>[name,color]),entries.slice(0,count-omitted));
    }
  }
});

test("residue order restarts per chain, groups alternate sites and distinguishes insertions",()=>{
  const atoms=[{resi:8},{resi:8,altLoc:"A"},{resi:8,icode:"A"},{resi:310},
    {chain:"B",resi:-3},{chain:"B",resi:0},{resi:1,hetflag:true},{}].map(a=>({chain:"A",...a}));
  const c=coloring("order",atoms);
  assert.deepEqual(c.legend.map(([s])=>s),["First residue","Midpoint","Last residue","Unavailable"]);
  assert.deepEqual(atoms.map(c.get),[0,0,1,2,0,2,3,3].map(i=>c.legend[i][1]));
  assert.equal(coloring("order",[atoms[0]]).get(atoms[0]),c.legend[1][1]);
  assert.deepEqual(coloring("order",[atoms.at(-1)]).legend,[c.legend[3]]);
});

test("all continuous scales share their colors with the key and can reverse without corrupting later draws",()=>{
  const state = new ViewState();
  const atoms = Array.from({length:33},(_,i)=>({b:i-16,occupancy:i/32,resi:i+1}));
  const missing = {};
  const scales = {
    classic:[0x6189ef,0x9cd8a1,0xfe795f],
    viridis:[0x440154,0x21918c,0xfde725],
    inferno:[0x000004,0xbc3754,0xfcffa4],
    gray:[0x3b3b3b,0x989898,0xf4f4f4],
  };
  const Y = rgb => [16,8,0].reduce((sum,shift,i)=>{
    const c = (rgb>>shift & 255)/255;
    return sum+[.2126,.7152,.0722][i]*(c<=.04045 ? c/12.92 : ((c+.055)/1.055)**2.4);
  },0);
  assert.equal(state.colorScale,"classic");
  for (const [name,expected] of Object.entries(scales)) {
    state.update("colorScale",name);
    for (const mode of ["b","occupancy","order"]) {
      const draw = reverse=>{
        state.update("reverseScale",reverse);
        const mapped = coloring(mode,[...atoms,missing],null,null,null,state);
        assert.deepEqual(mapped.legend.slice(0,3).map(e=>e[1]),reverse ? [...expected].reverse() : expected);
        assert.equal(mapped.get(missing),mapped.legend[3][1]);
        const colors = atoms.map(mapped.get);
        assert.deepEqual([colors[0],colors[16],colors[32]],mapped.legend.slice(0,3).map(e=>e[1]));
        assert.deepEqual([mapped.stops[0],mapped.stops.at(-1)],[colors[0],colors[32]]);
        return colors;
      };
      const colors = draw(false);
      if (name!=="classic") assert.ok(colors.every((c,i)=>!i || Y(c)>Y(colors[i-1])),name);
      assert.deepEqual(draw(true),[...colors].reverse());
      assert.deepEqual(draw(false),colors);
    }
  }
});

test("numeric keys keep distinct values and a separate missing swatch for narrow and constant ranges",()=>{
  for (const [min,max] of [[1.001,1.0011],[1,1+Number.EPSILON],[-1e308,1e308],[0,1e-308]]) {
    const atoms=[{b:min},{b:max},{}], c=coloring("b",atoms);
    const nums=c.legend.slice(0,-1).map(([s])=>+s);
    assert.ok(nums.length>=2 && nums.every((n,i)=>Number.isFinite(n) && (!i || nums[i-1]<n)));
    assert.deepEqual([nums[0],nums.at(-1)],[min,max]);
    assert.deepEqual(atoms.map(c.get),[0x6189ef,0xfe795f,c.legend.at(-1)[1]]);
    assert.equal(c.legend.at(-1)[0],"Unavailable");
  }
  for (const a of [{},{occupancy:0}]) assert.equal(coloring("occupancy",[a]).stops,null);
});

test("16× export turns on smoothing and follows an explicit switch back to standard rendering",()=>{
  const state=new ViewState();
  assert.equal(state.fine,false);
  state.update("smooth",false);
  state.update("fine",true);
  assert.equal(state.smooth,true);
  state.update("lighting","daylight");
  assert.equal(state.fine,true);
  state.update("smooth",false);
  assert.equal(state.fine,false);
  assert.equal(state.smooth,false);
});

test("single color works for a neutral model or a custom tint and preserves the selected color",()=>{
  const state=new ViewState();
  state.update("color","solid");
  state.update("tint","#4b819e");
  state.update("lighting","daylight");
  const tint=coloring(state.color,[],null,null,state.tint);
  assert.equal(tint.get({elem:"O"}),0x4b819e);
  assert.equal(tint.get({elem:"C"}),0x4b819e);
  assert.deepEqual(tint.legend,[["#4B819E",0x4b819e]]);
  assert.equal(coloring("solid",[],null,null,"#000000").get({}),0);
});

test("source properties follow the selected frame and alternate sites, not display order",()=>{
  const point={p:[1,2,3],name:"X",model:"2"};
  const atoms=[{...point,id:0,model:"1",b:"99",occupancy:"0.3"},
    {...point,id:1,alt:"A",b:"12",occupancy:"0.4"},
    {...point,id:2,alt:"B",b:"42",occupancy:"0.6"}];
  const doc={format:"cif",models:["1","2"],atoms};
  const displayed=["B","A"].map(altLoc=>({x:1,y:2,z:3,atom:"X",altLoc,b:0}));
  const {matched}=StructureIO.sourceSites(doc,1,displayed);
  assert.equal(matched.get(displayed[0]),atoms[2]);
  assert.equal(matched.get(displayed[1]),atoms[1]);
  const b=coloring("b",displayed,null,matched);
  assert.deepEqual(b.legend.map(([key])=>key),["12","27","42"]);
  assert.equal(b.get(displayed[0]),b.legend[2][1]);
  assert.equal(b.get(displayed[1]),b.legend[0][1]);
  assert.deepEqual(coloring("occupancy",displayed,null,matched).legend.map(([s])=>s),["0.4","0.5","0.6"]);
  assert.equal(displayed[0].b,0);
  assert.throws(()=>StructureIO.sourceSites(doc,2,displayed),/unavailable/);
});

test("unknown values remain visibly unavailable and zero is a real measurement",()=>{
  const missing=[undefined,null,"",".","?","NaN","Infinity"].map(occupancy=>({occupancy}));
  const zero={occupancy:"0.00"};
  const c=coloring("occupancy",[...missing,zero]);
  assert.deepEqual(c.legend.map(([s])=>s),["0","Unavailable"]);
  for (const atom of missing) assert.equal(c.get(atom),c.legend[1][1]);
  assert.notEqual(c.get(zero),c.legend[1][1]);
  const sites=new Map([[zero,{occupancy:undefined}]]);
  assert.deepEqual(coloring("occupancy",[zero],null,sites).legend.map(([s])=>s),["Unavailable"]);
});

test("comparison reflects movement, identity, deletion, insertion and bond-only edits across undo",()=>{
  const atoms=[0,1,2,3,4,5].map(id=>({id,name:"X"+id,p:[id,0,0]}));
  const graph=new Graph(atoms,new Map([[edge(3,4),1]]));
  const rev=graph.revision;
  graph.select(0);
  assert.equal(graph.revision,rev);
  graph.move(()=>[0,3,4]);
  const rev2=graph.revision;
  assert.ok(rev2>rev);
  graph.commit(new Map([[1,{...atoms[1],name:"Z"}],[2,null],[-1,{id:-1,p:[0,4,1]}]]),new Map([[edge(3,4),2]]));
  const changes=editMap(graph);
  const summary=editSummary(graph,changes);
  assert.deepEqual(summary.counts,{Unchanged:1,Moved:1,Modified:3,Added:1,Deleted:1});
  assert.equal(summary.maximum,5);
  assert.equal(changes.get(2),"Deleted");
  assert.equal(changes.get(-1),"Added");
  const rev3=graph.revision;
  graph.step(false);
  assert.ok(graph.revision>rev3);
  assert.deepEqual([...editMap(graph)],[[0,"Moved"]]);
  graph.step(false);
  assert.equal(editMap(graph).size,0);
  graph.step(true);
  graph.step(true);
  assert.deepEqual(editSummary(graph,editMap(graph)),summary);
  graph.reset();
  assert.equal(editMap(graph).size,0);
});

test("live traces omit zero-occupancy anchors, prefer blank alternates and respect broken edges",()=>{
  const atoms=["CA","CA","C","N","CA","CA"].map((atom,i)=>({
    atom,chain:"A",elem:atom==="N"?"N":"C",serial:i,editId:i,resi:i<3?1:i===5?3:2,occupancy:i===5?"0":"1"
  }));
  atoms[0].altLoc="A";
  const graph={bonds:new Map([[edge(2,3),0]])};
  const groups=traceGroups(atoms,graph);
  assert.equal(groups.length,2);
  assert.equal(groups[0].anchor,1);
  assert.equal(groups[1].breakBefore,true);
  graph.bonds.set(edge(2,3),1);
  assert.ok(!traceGroups(atoms,graph)[1].breakBefore);
});

test("picking uses the closest visible triangle in either winding and rejects clipped or missed rays",()=>{
  const triangle=(z,offset)=>({vertexArr:[[0,0],[1,0],[0,1]].map(([x,y],i)=>({x,y,z,atomid:i+offset})),faceArr:[0,1,2]});
  const near=triangle(3,0), far=triangle(-1,3);
  far.faceArr.reverse();
  const pick=(x,y,filter=()=>true)=>surfaceSite([far,near],[x,y,6],[0,0,-1],filter);
  assert.equal(pick(.1,.1),0);
  assert.equal(pick(.75,.1),1);
  assert.equal(pick(.1,.75),2);
  assert.equal(pick(.1,.75,p=>p[2]<0),5);
  assert.equal(pick(.8,.8),undefined);
  assert.equal(pick(.1,.1,()=>false),undefined);
  assert.equal(surfaceSite([near],[0,0,0],[0,0,-1],()=>true),undefined);
});

test("mesh wire triangles keep site identities and smoothed normals across 16-bit batches",()=>{
  const vertexArr=[{x:0,y:0,z:0},{x:1,y:0,z:0},{x:0,y:1,z:0}];
  const mesh={vertexArr,faceArr:Array.from({length:60003},(_,i)=>i%3)};
  const parts=[...wireBatches(mesh)];
  assert.deepEqual(parts.map(b=>b.vertexArr.length),[60000,3]);
  assert.deepEqual(parts[1].faceArr,[0,1,2]);
  assert.equal(parts[1].vertexArr[0],vertexArr[0]);
  assert.deepEqual(parts[1].normalArr[1],{x:0,y:0,z:1});
  assert.equal(mesh.vertexArr.length,3);
});
