import {test} from "node:test";
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {runInNewContext} from "node:vm";

globalThis.window=globalThis;
for (const name of ["model","io","lighting","view","canvas"]) await import("./structure-"+name+".js");
const {Graph,edge}=StructureModel;
const {ViewState,coloring,editMap,editSummary,traceGroups,surfaceSite,wireBatches}=StructureView;

test("orientation letters match the handles and stay separated at the display edges",()=>{
  const labels=[],noop=()=>{},win={};
  const ctx={setTransform:noop,clearRect:noop,translate:noop,stroke:noop,fill:noop,
    arc:noop,beginPath:noop,moveTo:noop,lineTo:noop,
    fillText(label,x,y) { labels.push({label,x,y,color:this.fillStyle}); }};
  runInNewContext(readFileSync(new URL("./assets/instruments.js",import.meta.url),"utf8"),{
    window:win,devicePixelRatio:2.625,document:{querySelectorAll:()=>[],getElementById:noop},
    ResizeObserver:class { observe(){} },
  });
  const canvas={getContext:()=>ctx,clientWidth:0,clientHeight:0};
  win.previewArt.drawAxes(canvas,[0,0,0,1]);
  assert.equal(labels.length,0);
  const hues={X:"#ff867c",Y:"#70ebaf",Z:"#7dbbff"};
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
  state.update("lighting","studio");
  assert.equal(state.bounce,0);
  assert.equal(state.rim,new ViewState().rim);
  assert.equal(state.projection,"orthographic");
  assert.equal(state.resolution,"4096");
  assert.equal(state.style,"glass");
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
