// Real WebGL rendering and export checks. Run against the isolated smoke-editor.py library.
import assert from 'node:assert/strict';
import {readFile,writeFile} from 'node:fs/promises';
import {join,basename} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from './smoke-browser.mjs';

const [,,binary,port="4194"] = process.argv;
const proof=process.argv.find(arg=>arg.startsWith("--proof="))?.slice(8);
const webgl1Only=process.argv.includes("--webgl1");
const webglDisabled=process.argv.includes("--no-webgl");
const sampling=process.argv.includes("--sampling");
const longVideo=process.argv.includes("--long-video");
const video=longVideo || process.argv.includes("--video");
const materials=process.argv.includes("--materials");
const shadowCheck=process.argv.includes("--shadows");
const precision=process.argv.includes("--precision");
const motionCheck=process.argv.includes("--motion");
const savedStyles=process.argv.includes("--styles");
const editorAccess=process.argv.includes("--editor-access");
const axe=process.argv.find(arg=>arg.startsWith("--axe="))?.slice(6);
assert.ok(!editorAccess || (axe && ![savedStyles,webglDisabled,webgl1Only,video,materials,sampling,proof].some(Boolean)),
  "Use --editor-access --axe=<path> [--readability] in a separate WebGL 2 session.");
const proofFile=tag=>proof.replace(/\.png$/i,"")+tag+".png";
assert.ok(binary && /^\d+$/.test(port),"Usage: node smoke-views.mjs <browser executable> [fixture port] [--proof=gallery.png|--sampling|--video|--long-video|--materials|--styles|--shadows|--precision|--motion] [--system-gpu] [--webgl1|--no-webgl]");
assert.ok(!precision || ![motionCheck,shadowCheck,editorAccess,savedStyles,materials,webglDisabled,webgl1Only,video,sampling,proof].some(Boolean),
  "The precision checks need their own WebGL 2 session.");
assert.ok(!motionCheck || ![shadowCheck,editorAccess,savedStyles,materials,webglDisabled,webgl1Only,video,sampling,proof].some(Boolean),
  "Use a separate WebGL 2 session for the group gesture audit.");
assert.ok(!shadowCheck || ![editorAccess,savedStyles,materials,webglDisabled,webgl1Only,video,sampling].some(Boolean),
  "Use a separate WebGL 2 session for the shadow and depth audit.");
assert.ok(!(savedStyles && (sampling || video || materials || proof || webglDisabled)),"Use a separate session for the saved style audit.");
assert.ok(!(video && (sampling || proof || webgl1Only || webglDisabled)),"The video audit needs its own WebGL 2 session.");
assert.ok(!(materials && (sampling || video || webgl1Only || webglDisabled)),"Use a separate WebGL 2 session for the material audit.");
assert.ok(!(sampling && (proof || webgl1Only || webglDisabled)),"The sampling audit needs its own WebGL 2 session.");
assert.ok(!(webglDisabled && webgl1Only),"Choose one fallback mode.");
assert.ok(!(proof && (webgl1Only || webglDisabled)),"The proof gallery uses the full WebGL 2 test.");
const origin = "http://127.0.0.1:"+port;
const fixture = await (await fetch(origin+"/editor-test-fixture")).json();
assert.ok(fixture.temporary && fixture.source && Number.isInteger(fixture.results));
const styles = ["alternate","auto","ball","stick","space","line","cartoon","ribbon","backbone",
  "hybrid","surface","glass","mesh","cut","focus","difference"];

function page() {
  const one = css => document.querySelector(css);
  const el = id => document.getElementById(id);
  const area = () => one("#structure-editor .structure-views") || one("#view-controls");
  function reveal(node) {
    if (!node) throw Error("No matching control");
    for (let p=node.parentElement;p;p=p.parentElement) if (p.tagName==="DETAILS") p.open = true;
    if (node.disabled || !node.getClientRects().length) throw Error("Unavailable control "+node.outerHTML.slice(0,140));
    return node;
  }
  function change(node,value) {
    reveal(node);
    if (node.type==="checkbox") {
      if (node.checked!==value) node.click();
    } else {
      node.value = value;
      if (node.value!==String(value)) throw Error("Unavailable value "+value);
      node.dispatchEvent(new Event("input",{bubbles:true}));
      node.dispatchEvent(new Event("change",{bubbles:true}));
    }
  }
  const view = name => reveal(area().querySelector('[data-style="'+name+'"]')).click();
  const field = name => area().querySelector('[data-view="'+name+'"]');
  const configure = (name,value) => change(field(name),value);
  const action = name => reveal(one('#structure-editor [data-action="'+name+'"]')).click();
  const edit = name => one('#structure-editor [data-field="'+name+'"]');
  const coords = () => ["atX","atY","atZ"].map(k=>edit(k).valueAsNumber);
  const message = () => area().querySelector(".sv-status").textContent;
  const choice = () => area().querySelector('[data-style][aria-pressed="true"]').dataset.style;
  const current = () => el("molecule")?.querySelector("canvas") || one(".se-gl canvas");
  const point = node => {const r=node.getBoundingClientRect();return [r.left+r.width/2,r.top+r.height/2];};
  const handle = () => one('.se-gizmo > circle');
  const stats = source => {
    const image = document.createElement("canvas");
    image.width = image.height = 176;
    const context = image.getContext("2d");
    context.drawImage(source,0,0,176,176);
    const rgba = context.getImageData(0,0,176,176).data;
    let pixels=0,bright=0,color=0,hash=0,left=176,right=-1,top=176,bottom=-1;
    for (let i=0;i<rgba.length;i+=4) {
      if (rgba[i+3]<20) continue;
      pixels++;
      const x=(i/4)%176,y=Math.floor(i/704);
      left=Math.min(left,x);right=Math.max(right,x);
      top=Math.min(top,y);bottom=Math.max(bottom,y);
      const maximum=Math.max(rgba[i],rgba[i+1],rgba[i+2]);
      if (maximum>45) bright++;
      if (maximum-Math.min(rgba[i],rgba[i+1],rgba[i+2])>20) color++;
      hash = (Math.imul(31,hash)+rgba[i]*1009+rgba[i+1]*17+rgba[i+2]+i)>>>0;
    }
    return {width:source.width,height:source.height,pixels,bright,color,hash,corner:rgba[3],
      span:Math.hypot(right-left,bottom-top)};
  };
  const snapshot = () => stats(current());
  const state = () => ({choice:choice(),message:message(),title:el("specimen-title")?.textContent,
    dirty:one(".se-dirty")?.hidden===false,editor:el("workspace")?.dataset.draft,details:one(".se-status")?.textContent,
    selected:one(".se-selected")?.textContent,notice:el("viewer-hint")?.textContent});
  const traceSamples = (pair,denominator=4) => {
    const viewer=current()._3dmol_viewer, renderer=viewer.getRenderer(), render=renderer.render;
    const base=Array.from(viewer.camera.projectionMatrix.elements), offsets=[];
    renderer.render=function(scene,camera) {
      const p=camera.projectionMatrix.elements, c=base[15]===1?12:8;
      const x=Math.round((p[c]-base[c])*current().width*denominator/base[c+3]);
      const y=Math.round((p[c+1]-base[c+1])*current().height*denominator/base[c+3]);
      const result=render.apply(this,arguments);
      if (x || y) {
        offsets.push([x,y]);
        if (pair && offsets.length===2) queueMicrotask(pair);
      }
      return result;
    };
    return {offsets, stop:()=>{renderer.render=render;}};
  };
  const savePng = (denominator=4) => {
    const trace=traceSamples(null,denominator);
    try {
      reveal(area().querySelector(".sv-save")).click();
      return trace.offsets;
    } finally { trace.stop(); }
  };
  // Compare a transparent PNG with its viewport at the same presentation
  // size. Count the opacity of the dark illustration strokes as well as
  // mean brightness so an export cannot quietly lose its outlines.
  const strokes = source => {
    const tile = document.createElement("canvas");
    tile.width = tile.height = 472;
    const context = tile.getContext("2d");
    context.imageSmoothingQuality = "high";
    context.drawImage(source,0,0,tile.width,tile.height);
    const pixels = context.getImageData(0,0,tile.width,tile.height).data;
    let light=0, dark=0, total=0;
    for (let i=0; i<pixels.length; i+=4) {
      const weight=pixels[i+3]/255;
      const y=pixels[i]*.2126+pixels[i+1]*.7152+pixels[i+2]*.0722;
      light+=y*weight;
      if (y<68) dark+=weight;
      total+=weight;
    }
    return {light:light/total,dark:dark/total};
  };
  const imageStats = async (data,measure) => {
    const bytes = Uint8Array.from(atob(data),c=>c.charCodeAt(0));
    const image = await createImageBitmap(new Blob([bytes],{type:"image/png"}));
    const result = stats(image);
    if (measure==="viridis") {
      // Decode the downloaded PNG. Find five published scale colors
      // on one row near the title, in order and at equal spacing.
      const canvas=document.createElement("canvas");
      canvas.width=image.width;
      canvas.height=Math.ceil(image.height*.16);
      const context=canvas.getContext("2d");
      context.drawImage(image,0,0);
      const {width,height}=canvas;
      const pixels=context.getImageData(0,0,width,height).data;
      const anchors=[[68,1,84],[59,82,139],[33,145,140],[94,201,98],[253,231,37]];
      result.band=0;
      for (let y=0;y<height;y++) {
        const hits=[];
        for (let x=0;x<width && hits.length<anchors.length;x++) {
          const p=(y*width+x)*4;
          if (pixels[p+3]===255 && anchors[hits.length].every((c,i)=>Math.abs(c-pixels[p+i])<=4)) hits.push(x);
        }
        if (hits.length!==5 || hits[4]-hits[0]<width*.25) continue;
        const d=(hits[4]-hits[0])/4;
        if (hits.every((hit,i)=>Math.abs(hit-hits[0]-i*d)<d*.13)) result.band++;
      }
    } else if (measure) result.strokes=strokes(image);
    image.close();
    return result;
  };
  const openViewer = tab=>{
    const item = el("tab-"+tab);
    if (item.ariaSelected==="true") return;
    if (item.ariaExpanded!=="true") item.click();
    else one('.window-pick[aria-controls="'+tab+'"]').click();
  };
  Object.assign(window,{one,el,reveal,change,view,field,configure,action,edit,coords,message,choice,
    current,point,handle,snapshot,state,area,savePng,imageStats,openViewer,traceSamples,stats});
}

// Count storage operations on the real GL context. A render can legitimately
// create unrelated textures for a new representation. Measure after warming it.
function frameTargetProbe() {
  const canvas=current(), viewer=canvas._3dmol_viewer, renderer=viewer.getRenderer();
  const gl=renderer.getContext(), dpr=renderer.devicePixelRatio;
  const w=parseFloat(canvas.style.width), h=parseFloat(canvas.style.height);
  const position=()=>JSON.stringify([Array.from(viewer.camera.projectionMatrix.elements),viewer.getView()]);
  const draw=(delta=0)=>{ renderer.setSize(w+delta,h); viewer.show(); };
  const methods=["texImage2D","createTexture","createFramebuffer","createBuffer"];
  const counts=methods.map(()=>0), originals=methods.map(key=>gl[key]);
  const measure=callback=>{
    counts.fill(0);
    callback();
    return counts.slice();
  };
  draw();
  const width=canvas.width, height=canvas.height, pose=position();
  const pixels=()=>{
    const data=new Uint8Array(width*height*4);
    gl.readPixels(0,0,width,height,gl.RGBA,gl.UNSIGNED_BYTE,data);
    return data;
  };
  const before=pixels();
  try {
    methods.forEach((key,i)=>{
      gl[key]=function(...args){ counts[i]++; return originals[i].apply(this,args); };
    });
    const same=measure(()=>{ viewer.show(); draw(); viewer.show(); });
    const changed=measure(()=>{ draw(-16); });
    const narrow=canvas.width;
    const repeat=measure(()=>{ draw(-16); viewer.show(); });
    const restored=measure(()=>{ draw(); });
    const after=pixels();
    let major=0, visible=0;
    for (let i=0;i<before.length;i+=4) {
      if (before[i+3]>64) visible++;
      if (Math.abs(before[i]-after[i])>32 || Math.abs(before[i+1]-after[i+1])>32 ||
          Math.abs(before[i+2]-after[i+2])>32 || Math.abs(before[i+3]-after[i+3])>32) major++;
    }
    return {same,changed,repeat,restored,major,visible,error:gl.getError(),
      resized:narrow<width && Math.abs(width-narrow-16*dpr)<=1,
      restoredSize:canvas.width===width && canvas.height===height, stationary:position()===pose};
  } finally {
    methods.forEach((key,i)=>{ gl[key]=originals[i]; });
  }
}

// Separate geometric sheets make the expected coverage and which
// fragments are visible independent of the surface triangulation.
async function sheetProbe(){
  const wait=()=>new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(done)));
  const v=current()._3dmol_viewer,r=v.getRenderer(),gl=r.getContext();
  const draw=layers=>{
    v.removeAllShapes();
    for (const [z,color,opacity] of layers) {
      const vertexArr=[[-3,-3],[3,-3],[3,3],[-3,3]].map(([x,y])=>({x,y,z}));
      const shape=v.addShape({opacity});
      shape.addCustom({vertexArr,normalArr:vertexArr.map(()=>({x:0,y:0,z:1})),
        faceArr:[0,1,2,0,2,3],colorArr:vertexArr.map(()=>$3Dmol.CC.color(color))});
      shape.color=undefined;
    }
    v.render();
    const a=new Uint8Array(4);
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER,r._fb);
    try {gl.readPixels(Math.floor(gl.drawingBufferWidth/2)+5,Math.floor(gl.drawingBufferHeight/2)+1,1,1,gl.RGBA,gl.UNSIGNED_BYTE,a);}
    finally {gl.bindFramebuffer(gl.READ_FRAMEBUFFER,null)}
    const err=gl.getError();
    if(err)throw Error("Sheet rendering error "+err);
    return [...a];
  };
  configure("lighting","scientific");
  configure("smooth",false);await wait();
  v.removeAllModels();v.removeAllShapes();
  const ret=[];
  for (const projection of ["perspective","orthographic"]) {
    configure("projection",projection);await wait();
    const d=v.getView()[3]+v.getPerceivedDistance()-36;
    v.setView([0,0,0,d,0,0,0,1]);v.setSlab(-8,8);
    const a=[2,0xf01812,.32],b=[-2,0x1022ef,.32],o=[0,0x17ec60,1],c=[-4,0xe5ea10,.19];
    ret.push({projection,a:draw([a]),b:draw([b]),c:draw([c]),ab:draw([a,b]),ba:draw([b,a]),abc:draw([a,b,c]),o:draw([o]),ao:draw([a,o]),bo:draw([b,o]),abo:draw([b,o,a])});
  }
  // Releasing the targets and refusing a new one must fall back to
  // nearest-face rendering, with the same camera and no global failure.
  configure("layered",false);
  const red=[2,0xf01812,.32],blue=[-2,0x1022ef,.32];
  const first=draw([red]),pose=v.getView().slice();
  const create=gl.createFramebuffer;
  let refused=0;
  try {
    gl.createFramebuffer=()=>{refused++;return null;};
    configure("layered",true);
    const fallback=draw([red,blue]);
    return {cases:ret,first,fallback,refused,stationary:pose.every((x,i)=>x===v.getView()[i])};
  } finally {
    gl.createFramebuffer=create;
  }
}

async function idleProbe(interrupt=false) {
  const viewer=current()._3dmol_viewer, renderer=viewer.getRenderer(), gl=renderer.getContext();
  const pause=()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
  const position=()=>JSON.stringify([Array.from(viewer.camera.projectionMatrix.elements),viewer.getView()]);
  configure("smooth",false);
  await pause();
  viewer.show();
  const ordinary=snapshot(), before=position();
  let stopped=false, firstPairHidden=false;
  const trace=traceSamples(()=>{
    firstPairHidden=snapshot().hash===ordinary.hash;
    if (!interrupt) return;
    // Invalidate the in-progress image before the second animation frame.
    configure("smooth",false);
    stopped=true;
  });
  try {
    configure("smooth",true);
    const start=performance.now();
    while (performance.now()-start<8000 && (interrupt?!stopped:trace.offsets.length<4)) await pause();
    await pause();
    const after=snapshot();
    return {offsets:trace.offsets, firstPairHidden, stationary:position()===before, changed:after.hash!==ordinary.hash,
      visible:after.bright>100, error:gl.getError(), winding:gl.getParameter(gl.FRONT_FACE)===gl.CCW};
  } finally {
    trace.stop();
    configure("smooth",true);
  }
}

// At the end of the disposable main page, isolate the light from all
// representation and picking code with a symmetric three-sphere scene.
async function shadowProbe() {
  const frame=()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r())));
  const viewer=current()._3dmol_viewer;
  const renderer=viewer.getRenderer();
  const gl=renderer.getContext();
  viewer.removeAllModels();
  viewer.removeAllShapes();
  // The two equal spheres are receivers. A third, raised sphere casts a shadow.
  for (const x of [-2,2,0]) viewer.addSphere({center:{x,y:0,z:x?0:2.6},radius:x?2:1.1,color:0x9cc4ed});
  const paint=async (angle,strength)=>{
    configure("contact",strength);configure("azimuth",angle);await frame();
    const {drawingBufferWidth:w,drawingBufferHeight:h}=gl;
    const data=new Uint8Array(w*h*4);
    // Read before FXAA, whose luminance-dependent filter moves silhouette samples.
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER,renderer._fb);
    try { gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,data); }
    finally { gl.bindFramebuffer(gl.READ_FRAMEBUFFER,null); }
    if (gl.getError()!==gl.NO_ERROR) throw Error("Failed to read the shadow pass");
    return data;
  };
  configure("lighting","studio");
  configure("occlusion",0);
  await frame();
  const result=[];
  for (const projection of ["perspective","orthographic"]) {
    configure("projection",projection);
    for (const flipped of [false,true]) {
      const d=viewer.getView()[3]+viewer.getPerceivedDistance()-32;
      viewer.setView([0,0,0,d,...(flipped ? [0,0,1,0] : [0,0,0,1])]);
      viewer.setSlab(-8,8);
      viewer.render();
      await frame();
      for(const angle of [0,180]){
        const normal=await paint(angle,0),shaded=await paint(angle,100);
        let left=0,right=0,alpha=0,light=0,covered=0,brightest=null;
        for(let i=0;i<normal.length;i+=4) {
          if (normal[i+3]!==shaded[i+3])alpha++;
          if (!normal[i+3]) continue;
          covered++;
          const delta=normal[i+1]-shaded[i+1];
          if (delta<0) {
            light++;
            if (!brightest || -delta>brightest.increase) {
              brightest={increase:-delta,x:i/4%gl.drawingBufferWidth,y:Math.floor(i/4/gl.drawingBufferWidth),
                before:[...normal.slice(i,i+4)],after:[...shaded.slice(i,i+4)]};
            }
          }
          if(delta<4) continue;
          if (i/4%gl.drawingBufferWidth<gl.drawingBufferWidth/2) left++; else right++;
        }
        result.push({projection,flipped,angle,left,right,alpha,light,covered,brightest,
          size:[gl.drawingBufferWidth,gl.drawingBufferHeight],distance:viewer.getPerceivedDistance(),fov:viewer.fov});
      }
    }
  }
  return result;
}

await withBrowser(binary,async({call,events,waitFor,profile})=>{
  const errors=[],posts=[];
  let attached=false;
  events.on("Runtime.exceptionThrown",({params:{exceptionDetails:e}})=>errors.push(e.exception?.description || e.text));
  events.on("Runtime.consoleAPICalled",({params:e})=>{
    if (e.type==="error") errors.push(e.args.map(arg=>arg.value || arg.description).join(" "));
  });
  events.on("Log.entryAdded",({params:{entry:e}})=>{
    if (e.level==="error" || (e.source==="rendering" && /INVALID_|CONTEXT_LOST/.test(e.text))) errors.push(e.text);
  });
  events.on("Network.requestWillBeSent",({params:{request:r}})=>{
    if (r.method!=="POST") return;
    const {pathname,origin:site}=new URL(r.url);
    if (site===origin && pathname==="/api/workflow" && !attached) {
      assert.deepEqual(JSON.parse(r.postData),{owner:"disease"});
      attached=true;
    } else if (site===origin && pathname==="/api/directories") {
      const data=JSON.parse(r.postData);
      assert.ok(Object.keys(data).every(key=>["out_dir","download_dir","query","pick","paths_only"].includes(key)));
      assert.doesNotMatch(r.postData,/grid\.pdb|depth\.pdb|ATOM |HETATM|_atom_site/i);
    } else posts.push(pathname);
  });
  for (const domain of ["Runtime","Page","Network","Log"]) await call(domain+".enable");
  await call("Browser.setDownloadBehavior",{behavior:"allow",downloadPath:profile,eventsEnabled:true});
  await call("Page.bringToFront");
  const run = async expression=>(await call("Runtime.evaluate",{
    expression,awaitPromise:true,returnByValue:true,userGesture:true,
  },60000)).result.value;
  const diagnostic = async()=>JSON.stringify(await run(`one("[data-style][aria-pressed=true]") ? state() :
    [location.pathname, el("viewer-status")?.textContent, one(".atom-missing")?.textContent]`))+"\n"+errors.join("\n");
  const check = async expression=>{
    if (!await run("!!("+expression+")")) assert.fail(expression+"\n"+await diagnostic());
  };
  const until = async (expression,timeout=20000)=>{
    const end=Date.now()+timeout;
    do {
      if (await run("!!("+expression+")")) return;
      await delay(50);
    } while(Date.now()<end);
    assert.fail("Waiting for "+expression+"\n"+await diagnostic());
  };
  const frames = async()=>run("new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve(true))))");
  const bookmark = name=>run('reveal(area().querySelector("[data-bookmark='+name+']")).click()');
  const resize = async(width,height,deviceScaleFactor=1)=>{
    await call("Emulation.setDeviceMetricsOverride",{width,height,deviceScaleFactor,mobile:false});
    await frames();
  };
  const go = async url=>{
    const loaded=waitFor("Page.loadEventFired",35000);
    await call("Page.navigate",{url});
    await loaded;
    await run("("+page.toString()+")()");
  };
  const render = async style=>{
    await run("view("+JSON.stringify(style)+")");
    await until('!message().includes("Building")');
    await frames();
    const actual = await run("({style:choice(),stats:snapshot(),message:message()})");
    assert.equal(actual.style,style,JSON.stringify(actual)+" "+errors.join("\n"));
    const {bright,color,pixels} = actual.stats;
    assert.ok(bright>35 && bright>pixels*.35 && color>12,style+" rendered empty or unlit "+JSON.stringify(actual));
    return actual.stats;
  };
  async function interruptDisplay() {
    const capture = () => run(`(()=>{
      const v=current()._3dmol_viewer, r=v.getRenderer();
      return {style:choice(), pose:v.getView(), lighting:field('lighting').value,
        data:snapshot(), error:r.getContext().getError(), legacy:r.isWebGL1(),
        occlusion:r._AOEnabled, outlines:r._outlineEnabled};
    })()`);
    const {data,...before}=await capture();
    assert.equal(before.error,0,before.style+" before context interruption");
    await run('window.interrupted=current();interrupted._3dmol_viewer.getRenderer().getContext().getExtension("WEBGL_lose_context").loseContext();true');
    await until('current() && current()!==interrupted && current()._3dmol_viewer && !current()._3dmol_viewer.getRenderer().isLost()');
    await frames();
    const {data:restored,...after}=await capture();
    await run('delete window.interrupted');
    assert.deepEqual(after,before,before.style+" renderer and camera");
    for (const k of ["width","height","corner"]) assert.equal(restored[k],data[k],before.style+" "+k);
    for (const k of ["pixels","bright","color"]) {
      assert.ok(Math.abs(restored[k]-data[k])<=Math.max(8,data[k]*.02),
        before.style+" "+k+" changed after context loss "+JSON.stringify({data,restored}));
    }
  }
  async function checkPan(label) {
    const pose = () => run("current()._3dmol_viewer.getView()");
    const before = await pose();
    const step = async direction => {
      await run('reveal(area().querySelector("[data-pan=Arrow'+direction+']")).click()');
      await frames();
      return pose();
    };
    for (const [out,back] of [["Left","Right"],["Up","Down"]]) {
      const moved = await step(out);
      assert.ok(moved.slice(0,3).some((v,i)=>Math.abs(v-before[i])>1e-5),label+" pan "+out);
      assert.deepEqual(moved.slice(3),before.slice(3),label+" pan preserves zoom and orientation");
      const returned = await step(back);
      assert.ok(returned.every((v,i)=>Math.abs(v-before[i])<1e-5),label+" reverse "+out+" pan");
    }
    console.log(label+" panned in four directions and returned to its starting camera.");
  }
  async function checkFrameTargets(label) {
    const data=await run("("+frameTargetProbe+")()");
    const details=label+" "+JSON.stringify(data);
    assert.deepEqual(data.same,[0,0,0,0],details);
    assert.deepEqual(data.changed,[4,2,0,0],details);
    assert.deepEqual(data.repeat,[0,0,0,0],details);
    assert.deepEqual(data.restored,[4,2,0,0],details);
    assert.ok(data.resized && data.restoredSize && data.stationary && !data.error,details);
    // A few edge samples can vary even on identical draws on real GPUs.
    assert.ok(data.visible>1000 && data.major<=Math.max(16,data.visible*.0005),details);
    console.log(label+" kept its camera and image with no new render targets on same-size draws.");
  }

  async function checkRenderer(surface) {
    const stats = await run(`(()=>{
      const renderer=current()._3dmol_viewer.getRenderer();
      const gl=renderer.getContext(), attributes=gl.getContextAttributes();
      const info=gl.getExtension("WEBGL_debug_renderer_info");
      const clear=Array.from(gl.getParameter(gl.COLOR_CLEAR_VALUE));
      return {version:gl.getParameter(gl.VERSION),power:attributes.powerPreference,
        clear,premultiplied:attributes.premultipliedAlpha,
        driver:info ? gl.getParameter(info.UNMASKED_RENDERER_WEBGL) : gl.getParameter(gl.RENDERER),
        precision:renderer.getPrecision(), antialias:attributes.antialias,
        ambientOcclusion:gl.getAttachedShaders(renderer._AOshader).some(s=>gl.getShaderSource(s).includes("horizon")),
        contactShadows:gl.getUniformLocation(renderer._AOshader,"contactLight")!==null,
        direct:gl.canvas===current(), renderScale:current().width/current().clientWidth};
    })()`);
    console.log(surface,stats);
    assert.match(stats.version,/^WebGL 2/);
    assert.equal(stats.precision,"highp");
    assert.equal(stats.power,"high-performance");
    assert.equal(stats.direct,true);
    assert.deepEqual(stats.clear,[0,0,0,0]);
    assert.equal(stats.premultiplied,true);
    assert.equal(stats.ambientOcclusion,true);
    assert.equal(stats.contactShadows,true);
    assert.ok(stats.renderScale>=1.99);
    const expanded=await run('area().querySelector(".sv-lighting").open');
    await run('area().querySelector(".sv-lighting").open=true');
    await frames();
    const label=selector=>'area().querySelector(".sv-lighting '+selector+'").textContent';
    assert.equal(await run(label(".sv-api")),"WebGL 2");
    assert.equal(await run(label(".sv-renderer span")),"Advanced lighting");
    await check('!field("contact").parentElement.hidden');
    await check('field("smooth").checked && !field("smooth").parentElement.hidden');
    const device=await run(label(".sv-renderer b"));
    if (/NVIDIA|Intel|AMD/.test(stats.driver)) assert.match(device,/NVIDIA|Intel|AMD/);
    assert.doesNotMatch(device,/\(0x[0-9a-f]+\)|Direct3D\d+/i);
    if (!expanded) await run('area().querySelector(".sv-lighting").open=false');
  }
  // Optional local proof sheets from the actual WebGL frames. Exclude the
  // control panels and manipulation handles, just as a clean PNG does.
  function captureTile(i,large) {
    const [cols,width,height,margin] = large ? [3,620,572,62] : [4,360,330,36];
    if (!i) {
      window.sheet=document.createElement("canvas");
      sheet.width=cols*width;
      sheet.height=(large?2:4)*height;
      const context=sheet.getContext("2d");
      context.fillStyle="#101c2a";
      context.fillRect(0,0,sheet.width,sheet.height);
    }
    const ctx=sheet.getContext("2d"), x=i%cols*width,y=Math.floor(i/cols)*height;
    const canvas=current(), factor=Math.min((width-2)/canvas.width,(height-margin)/canvas.height);
    const w=canvas.width*factor,h=canvas.height*factor;
    const cx=x+width*.5,cy=y+(height-margin)*.5;
    const background=field("background").value;
    if (background==="midnight") {
      const gradient=ctx.createRadialGradient(cx,cy,0,cx,cy,width*.64);
      gradient.addColorStop(0,"#263952");
      gradient.addColorStop(1,"#070e1b");
      ctx.fillStyle=gradient;
    } else ctx.fillStyle=one(".scene").style.getPropertyValue("--studio-bg");
    ctx.fillRect(x,y,width-2,height-2);
    // Avoid a single large bilinear shrink of the GPU surface. Thin
    // wireframe strokes can disappear between the sampled pixels.
    let source=canvas;
    const tileW=Math.round(w),tileH=Math.round(h);
    for (const ratio of [8,4,2]) {
      if (tileW*ratio>=canvas.width) continue;
      const pass=document.createElement("canvas");
      pass.width=tileW*ratio;
      pass.height=tileH*ratio;
      pass.getContext("2d").drawImage(source,0,0,pass.width,pass.height);
      source=pass;
    }
    ctx.imageSmoothingQuality="high";
    ctx.drawImage(source,Math.round(cx-tileW/2),Math.round(cy-tileH/2),tileW,tileH);
    ctx.font=large?"600 20px system-ui":"600 13px system-ui";
    ctx.fillStyle=background==="paper" ? "#223349" : "#e5f7ff";
    ctx.fillText(area().querySelector(".sv-current").textContent,x+(large?23:16),y+height-(large?42:16));
    if (large) {
      ctx.font="500 15px system-ui";
      ctx.fillStyle=background==="paper" ? "#4c6379" : "#abccda";
      ctx.fillText(["lighting","color"].map(k=>field(k).selectedOptions[0].textContent).join("   ·   "),x+23,y+height-18);
    }
  }
  const tile=(index,large)=>run("("+captureTile.toString()+")("+index+","+large+")");
  async function saveSheet(file) {
    await writeFile(file,Buffer.from(await run('sheet.toDataURL().split(",")[1]'),"base64"),{flag:"wx"});
    await run("delete window.sheet");
  }
  const grid=[[-3,1],[3,-1],[-1,-3],[1,3]];
  const printGrid=[
    [-9,-15],[7,-13],[-1,-11],[15,-9],[-13,-7],[3,-5],[-5,-3],[11,-1],
    [-11,1],[5,3],[-3,5],[13,7],[-15,9],[1,11],[-7,13],[9,15],
  ];
  async function stillImage(interrupt=false) {
    const result=await run("("+idleProbe+")("+interrupt+")");
    assert.deepEqual(result,{offsets:interrupt?grid.slice(0,2):grid,firstPairHidden:true,stationary:true,changed:!interrupt,
      visible:true,error:0,winding:true},"Still image sampling, interruption and camera restoration");
  }
  async function gallery(editor) {
    const hashes=new Set();
    let combinations=0;
    for (const style of styles) {
      if (style==="difference" && !editor) {
        await check('area().querySelector("[data-style=difference]").disabled');
        continue;
      }
      const result=await render(style);
      if (proof && editor) {
        await stillImage();
        await tile(styles.indexOf(style),false);
      }
      if (editor) {
        const lights=new Set([result.hash]);
        for (const preset of ["scientific","illustration","dramatic","daylight","gallery","softbox","soft"]) {
          await run('configure("lighting","'+preset+'")');
          await frames();
          if (preset==="soft") {
            await stillImage();
            await check('!field("bounce").disabled && area().querySelector(".sv-bounce-error").hidden');
          }
          const lit=await run("snapshot()");
          assert.ok(lit.bright>35 && lit.color>12,style+" unlit with "+preset);
          lights.add(lit.hash);
        }
        assert.equal(lights.size,8,"Lighting presets should be distinct for "+style);
        combinations+=lights.size;
        await run('configure("lighting","studio")');
      }
      hashes.add(result.hash);
      if (editor) await check('el("stage") ? current()===window.initialCanvas && !state().dirty : !state().dirty');
    }
    assert.equal(hashes.size,styles.length-(editor ? 0 : 1),"Every view should produce a distinct image on this fixture");
    if (proof && editor) await saveSheet(proof);
    if (editor) console.log(combinations,"view and lighting combinations passed.");
    console.log((editor?"Editor":"Atomic Viewer")+" graphics:",hashes.size,"distinct images. All presets rendered.");
  }
  async function presentation() {
    // Save a clean presentation without the active gold atom highlight.
    await run('action("clear")');
    const variants = [
      ["ribbon","soft","order"],["surface","dramatic","solid"],["cartoon","illustration","chain"],
      ["space","daylight","chain"],["cut","scientific","element"],["mesh","studio","order"]
    ];
    assert.equal(new Set(variants.map(([,lighting])=>lighting)).size,6);
    for (const [i,[style,lighting,color]] of variants.entries()) {
      await render(style);
      await run('configure("lighting","'+lighting+'");configure("color","'+color+'")');
      if (color==="solid") await run('area().querySelectorAll("[data-tint]")[1].click()');
      await frames();
      await check('snapshot().bright>100 && !state().dirty');
      await stillImage();
      await tile(i,true);
      if (!i) await png("4096",false,false,".ribbon");
      if (color==="solid") await run('area().querySelector("[data-tint]").click()');
      await run('configure("color","default");configure("lighting","studio")');
    }
    await saveSheet(proofFile(".lighting"));
    await run('change(edit("index"),0)');
  }
  async function png(edge,transparent,annotations,tag="",samplePositions=webgl1Only?[]:grid,measure=false) {
    await run('configure("resolution",'+JSON.stringify(edge)+');configure("transparent",'+transparent+
      ');configure("annotations",'+annotations+')');
    const before=await run('snapshot()');
    const ready=waitFor("Browser.downloadWillBegin",25000);
    const done=new Promise(resolve=>{
      function onDownload({params}) {
        if (params.state==="completed") {
          events.off("Browser.downloadProgress",onDownload);
          resolve(params.guid);
        }
      }
      events.on("Browser.downloadProgress",onDownload);
    });
    const fine=samplePositions===printGrid;
    assert.deepEqual(await run(fine?"savePng(16)":"savePng()"),samplePositions,"PNG sample positions");
    const {params:{guid,suggestedFilename}}=await ready.catch(async e=>{throw Error(e.message+" "+await diagnostic());});
    assert.equal(await Promise.race([done,delay(12000,null,{ref:false})]),guid);
    assert.equal(suggestedFilename,"atomic-view.png");
    const file=await readFile(join(profile,basename(suggestedFilename)));
    if (proof && annotations) await writeFile(proofFile(tag+".annotated"),file,{flag:"wx"});
    if (proof && tag && !annotations) await writeFile(proofFile(tag),file,{flag:"wx"});
    assert.equal(file.toString("ascii",1,4),"PNG");
    const image=await run("imageStats("+JSON.stringify(file.toString("base64"))+","+JSON.stringify(measure)+")");
    const width=edge==="screen"?before.width:Math.round(+edge*before.width/Math.max(before.width,before.height));
    const height=edge==="screen"?before.height:Math.round(+edge*before.height/Math.max(before.width,before.height));
    assert.equal(image.width,width);
    assert.equal(image.height,height);
    assert.equal(image.corner,transparent?0:255);
    assert.ok(image.bright>100 && image.color>50,JSON.stringify(image));
    await check('message().includes("'+width+' × '+height+'")');
    if (fine) await check('message().includes("16×") && area().querySelector(".sv-fine-error").hidden');
    const after=await run("snapshot()");
    assert.deepEqual([after.width,after.height],[before.width,before.height]);
    console.log("PNG",image.width,"×",image.height,transparent?"transparent":"opaque",annotations?"annotated":"clean");
    return image;
  }

  const mouse = (type,[x,y],buttons=1) => call("Input.dispatchMouseEvent",{
    type,x,y,buttons,button:"left",clickCount:1,
  });
  async function checkSliders() {
    const values = {azimuth:242,key:87,fill:31,rim:48,gloss:59,occlusion:68,contact:81,bounce:53,outline:21,depth:4};
    const commit = async changes=>{
      const viewer=current()._3dmol_viewer;
      const camera=viewer.getView().slice(), renderer=viewer.getRenderer();
      const render=renderer.render;
      let paints=0;
      renderer.render=function(...args) { paints++; return render.apply(this,args); };
      try {
        configure("azimuth",12);
        for (const [key,value] of Object.entries(changes)) configure(key,value);
        await new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r())));
      } finally { renderer.render=render; }
      const cameraMoved=viewer.getView().some((n,i)=>n!==camera[i]);
      const incorrect=[];
      for (const [key,value] of Object.entries(changes)) {
        const fields=document.querySelectorAll('[data-view="'+key+'"]');
        for (const control of fields) {
          const label=value+(key==="azimuth"?"°":"%");
          if (control.valueAsNumber!==value || control.nextElementSibling.value!==label) incorrect.push(key);
          if (control.getAttribute("aria-valuetext")!==label || control.labels.length!==1 ||
              control.labels[0].control!==control || control.nextElementSibling.htmlFor.value!==control.id) incorrect.push(key);
        }
      }
      return {paints,cameraMoved,incorrect,preset:field("lighting").value};
    };
    await frames();
    const changed=await run("("+commit+")("+JSON.stringify(values)+")");
    assert.deepEqual(changed,{paints:1,cameraMoved:false,incorrect:[],preset:"custom"});
    await run('configure("gloss",4);configure("lighting","daylight")');
    await frames();
    await check('field("lighting").value==="daylight" && field("gloss").valueAsNumber===18');
    await run('configure("key",0)');
    await frames();
    await check('field("contact").disabled');
    await run('configure("lighting","studio")');
    await frames();
    await check('!field("contact").disabled && !state().dirty');
  }
  async function dragSample(size) {
    await run('action("move"); action("fit")');
    await frames();
    const before=await run("coords()");
    const pixels=await run("current().width");
    const from=await run("point(handle())");
    await mouse("mousePressed",from);
    await mouse("mouseMoved",[from[0]+4,from[1]]);
    await frames();
    await check("current().width<=current().clientWidth+1");
    // Measure displayed frames in the browser while the real handle owns
    // pointer capture. CI and software GL timings are reported separately.
    await run('window.times=[];window.ticking=true;requestAnimationFrame(function record(t){if(ticking){times.push(t);requestAnimationFrame(record)}});true');
    for (let i=1;i<=42;i++)
      await mouse("mouseMoved",[from[0]+4+i,from[1]+12*Math.sin(i/5)]);
    await frames();
    const times=await run("window.ticking=false;times");
    await mouse("mouseReleased",[from[0]+46,from[1]+12*Math.sin(42/5)],0);
    await frames();
    assert.equal(await run("current().width"),pixels,"Full resolution must be restored after motion");
    assert.notDeepEqual(await run("coords()"),before);
    await check('state().dirty');
    await run('action("undo")');
    assert.deepEqual(await run("coords()"),before);
    await check('!state().dirty');
    assert.ok(times.length>1,"The drag must paint intermediate frames");
    const ms=times.slice(1).map((t,i)=>t-times[i]).sort((a,b)=>a-b);
    const fps = (times.length-1)*1000/(times.at(-1)-times[0]);
    console.log(size,"atoms,",times.length,"frames during drag,",fps.toFixed(1),"fps, median",
      ms[Math.floor(ms.length/2)].toFixed(1),"ms, p95",ms[Math.floor(ms.length*.95)].toFixed(1),"ms");
  }
  // Some browsers allow offscreen WebGL 2 in preview canvases even when
  // direct rendering is unavailable. Cover both cases in disposable pages.
  function denyOffscreen() {
    if (!window.OffscreenCanvas) return;
    const get = OffscreenCanvas.prototype.getContext;
    OffscreenCanvas.prototype.getContext = function(api,...options) {
      return api.includes("webgl") ? null : get.call(this,api,...options);
    };
  }
  function inspectUnavailable(doc) {
    const figures = ["disease","complex","binder"].map(name=>doc.getElementById("atom-"+name)?.closest("figure"));
    const count = selector=>figures.filter(fig=>fig.querySelector(selector)?.getClientRects().length).length;
    if (!figures.every(fig=>fig && /^(?:\d+ atoms\.|The 3D viewer did not load\.)/.test(
      fig.querySelector(".atom-status").textContent))) return;
    const warning = doc.querySelector(".atom-missing");
    return {canvases:count(".atom-stage canvas"), edits:count(".atom-edit-structure:enabled"),
      resets:count(".atom-reset"), notes:count(".atom-preview-only"), stages:count(".atom-stage"),
      missing:!warning.hidden && warning.textContent.includes("WebGL"),
      help:!!doc.querySelector(".atom-view-help").getClientRects().length,
      active:!!doc.querySelector("dialog[open]"), styles:!doc.getElementById("atom-representation").disabled};
  }
  const standalone = "http://127.0.0.1:"+fixture.results+"/";
  const embedded = 'el("workflow-frame")?.contentDocument';
  async function unavailable(doc,previews) {
    const probe = "("+inspectUnavailable+")("+doc+")";
    await until(doc+'?.getElementById("atom-complex") && '+probe,35000);
    const n=previews?3:0;
    assert.deepEqual(await run(probe),{canvases:n,edits:0,resets:n,notes:n,stages:n,
      missing:!previews,help:previews,active:false,styles:previews});
  }
  await resize(1440,900);
  if (webglDisabled) {
    const block=await call("Page.addScriptToEvaluateOnNewDocument",{source:"("+denyOffscreen+")()"});
    await go(origin+"/#viewer");
    await until('el("viewer-status").textContent.trim()==="Static view"');
    await check('["webgl","webgl2"].every(api=>!document.createElement("canvas").getContext(api))');
    await check('["viewer-edit-structure","scene-edit-structure","display-style","viewer-png","spin"].every(id=>el(id).disabled)');
    await check('el("stage").dataset.mode==="still" && !el("stage").hasAttribute("tabindex")');
    await unavailable(embedded,false);
    await go(standalone);
    await unavailable("document",false);
    await call("Page.removeScriptToEvaluateOnNewDocument",block);
    await go(standalone);
    const previews = await run('!!(window.OffscreenCanvas && new OffscreenCanvas(1,1).getContext("webgl2"))');
    await unavailable("document",previews);
    attached=false;
    await go(origin+"/#viewer");
    await unavailable(embedded,previews);
    assert.deepEqual(posts,[]);
    assert.deepEqual(errors,[]);
    console.log("Static main viewer and unavailable Results passed. Independent previews available:",previews);
    return;
  }
  if (webgl1Only) await call("Page.addScriptToEvaluateOnNewDocument",{source:"("+denyOffscreen+")()"});
  await go(origin+"/#viewer");
  await until('el("specimen-detail").textContent.includes("2,133") && !el("viewer-edit-structure").disabled',35000);
  await run('if(el("auto-spin").checked) el("auto-spin").click();window.initialCanvas=current();true');
  await check('choice()==="alternate" && el("display-style").selectedOptions[0].textContent==="Default"');
  if (savedStyles) {
    const {styleAudit}=await import("./smoke-styles.mjs");
    await styleAudit({run,until,frames,render,check,standalone,go,webgl1Only,stillImage});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (webgl1Only) {
    await check('current()._3dmol_viewer.getRenderer().isWebGL1()');
    await check('area().dataset.renderer==="standard" && one(".sv-material").hidden');
    await check('field("lighting").querySelector("[value=gallery]").disabled');
    await check('field("lighting").querySelector("[value=softbox]").disabled && field("cast").parentElement.hidden && field("softness").parentElement.hidden');
    await check('field("lighting").querySelector("[value=softbox]").disabled && field("cast").parentElement.hidden');
    await check('field("lighting").querySelector("[value=soft]").disabled && field("bounce").disabled');
    await check('area().querySelector(".sv-api").textContent==="WebGL 1"');
    await check('area().querySelector(".sv-renderer span").textContent==="Standard lighting"');
    await check('field("occlusion").parentElement.hidden');
    await check('field("contact").parentElement.hidden');
    await check('area().querySelector(".sv-fine").hidden');
    await check('field("smooth").parentElement.hidden');
    await render("glass");
    await check('field("layered").parentElement.hidden && !area().querySelector(".sv-surface small").hidden');
    await render("ribbon");
    await bookmark("A");
    await run('el("viewer-edit-structure").click()');
    await until('state().editor==="editing" && handle()');
    await check('area().querySelector("[data-bookmark=A] canvas")');
    for (const style of ["ball","line","cartoon","surface","glass","mesh","difference"]) await render(style);
    await check('current()===window.initialCanvas && !state().dirty && field("occlusion").parentElement.hidden');
    await render("ribbon");
    await interruptDisplay();
    await render("difference");
    await png("screen",true,false);
    await run('action("close")');
    await go(standalone);
    await until('one("#atom-complex canvas") && el("atom-complex").closest("figure").querySelector(".atom-edit-structure:enabled")');
    await check('one("#atom-complex canvas")._3dmol_viewer.getRenderer().isWebGL1()');
    await run('el("atom-complex").closest("figure").querySelector(".atom-edit-structure").click()');
    await until('one("dialog#structure-editor[open] .se-gl canvas")');
    await render("ribbon");
    await check('field("smooth").parentElement.hidden && one(".sv-material").hidden');
    await run('action("close")');
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    console.log("WebGL 1 fallback, standard materials, editing and transparent export passed.");
    return;
  }
  await check('area().dataset.renderer==="studio" && !one(".sv-material").hidden');
  await checkRenderer("Main renderer");
  if (precision) {
    const {precisionAudit}=await import("./smoke-precision.mjs");
    await precisionAudit({run,until,resize,render,check,frames,styles,interruptDisplay,stillImage});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (motionCheck) {
    const {motionAudit}=await import("./smoke-motion.mjs");
    await motionAudit({run,check,frames,mouse,until,openPoints,resize,call});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (shadowCheck) {
    const {shadowAudit}=await import("./smoke-shadows.mjs");
    await shadowAudit({run,until,frames,render,styles,check,png,interruptDisplay,stillImage,standalone,go,printGrid});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (editorAccess) {
    const {editorAudit}=await import("./smoke-editor-access.mjs");
    await editorAudit({run,until,frames,render,check,call,origin,stillImage,resize,axe,go,standalone});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (materials) {
    const {materialAudit}=await import("./smoke-materials.mjs");
    await materialAudit({run,until,frames,render,styles,check,resize,call,mouse,png,proof,standalone,go});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (video) {
    const {videoAudit}=await import("./smoke-video.mjs");
    await videoAudit({run,until,frames,render,check,resize,call,longVideo});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  if (sampling) {
    const {samplingAudit}=await import("./smoke-sampling.mjs");
    await resize(1366,820);
    await samplingAudit({run,until,frames,render,styles});
    assert.deepEqual(errors,[]);
    assert.deepEqual(posts,[]);
    assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
    return;
  }
  const scales = new Map(), legend = 'Array.from(area().querySelectorAll(".sv-legend span"),node=>node.textContent)';
  for (const mode of ["occupancy","b"]) {
    await run('configure("color","'+mode+'")');
    const labels = await run(legend);
    assert.ok(labels.some(n=>Number.isFinite(parseFloat(n))),"Read "+mode+" from the source table");
    scales.set(mode,labels);
    await check('one(".sv-key").getClientRects().length && one(".sv-key").textContent.includes(field("color").selectedOptions[0].textContent)');
    await run('configure("showKey",false)');
    await check('!one(".sv-key").getClientRects().length');
    await run('configure("showKey",true)');
    await check('el("atomic-legend").hidden');
  }
  await run('configure("color","default")');
  await check('!el("atomic-legend").hidden');
  await gallery(false);
  // Use the same decoder on both sides. Chromium can downsample a
  // WebGL canvas differently from a PNG even for identical source pixels.
  const viewportInk=()=>run('imageStats(current().toDataURL("image/png").split(",")[1],true).then(s=>s.strokes)');
  async function checkIndirect(projection) {
    // Compare the same direct light and four offsets. A different preset
    // or an antialiased silhouette alone would not prove a bounce.
    await run('configure("projection","'+projection+'");configure("smooth",false);configure("lighting","soft")');
    await check('field("smooth").checked && !field("bounce").disabled && field("bounce").valueAsNumber===84');
    await frames();
    await stillImage();
    const pose=await run("current()._3dmol_viewer.getView()");
    await run(`
      window.readBouncePixels=()=>{
        const src=current(), canvas=document.createElement("canvas");
        canvas.width=src.width; canvas.height=src.height;
        const context=canvas.getContext("2d");
        context.drawImage(src,0,0);
        return context.getImageData(0,0,src.width,src.height).data;
      };
      window.bounced=readBouncePixels();true`);
    const reference=await viewportInk();
    const exported=await png("screen",true,false,"",grid,true);
    assert.ok(Math.abs(reference.light-exported.strokes.light)<0.2,JSON.stringify({reference,result:exported.strokes}));
    await run('configure("bounce",0)');
    await frames();
    await stillImage();
    const result=await run(`(()=>{
      const direct=readBouncePixels();
      let raised=0,dimmed=0,alpha=0,visible=0;
      for (let i=0;i<direct.length;i+=4) {
        if (direct[i+3]!==bounced[i+3]) alpha++;
        if (direct[i+3]!==255) continue;
        visible++;
        const diff=bounced[i]+bounced[i+1]+bounced[i+2]-direct[i]-direct[i+1]-direct[i+2];
        if (diff>10) raised++;
        if (diff<-10) dimmed++;
      }
      delete window.readBouncePixels;
      delete window.bounced;
      return {raised,dimmed,alpha,visible};
    })()`);
    assert.ok(result.raised>0.02*result.visible && result.visible>1000,JSON.stringify(result));
    assert.equal(result.alpha,0,"Indirect light changed coverage");
    assert.ok(result.dimmed<0.0001*result.visible,JSON.stringify(result));
    assert.deepEqual(await run("current()._3dmol_viewer.getView()"),pose);
    console.log("Indirect light and transparent export",projection,JSON.stringify(result));
  }
  await render("space");
  for (const projection of ["orthographic","perspective"]) await checkIndirect(projection);
  await run('configure("lighting","soft");configure("color","chain")');
  await render("ribbon");
  await png("4096",false,false,".bounce");
  const scalePose=await run("current()._3dmol_viewer.getView()");
  const colorHashes=new Set();
  await run('configure("color","order")');
  await frames();
  const draws=await run(`(function ribbonDraws() {
      const v=current()._3dmol_viewer,r=v.getRenderer(),gl=r.getContext();
      const render=r.renderBuffer;
      let calls=0, faces=0, transparent=0, geometry=new Set();
      r.renderBuffer=function(camera,lights,fog,m,b){
        if(m.shaderID==="lambertdouble"){
          calls++;faces+=b.faceidx/3;
          geometry.add(b.id);
          if(m.transparent)transparent++;
        }
        return render.apply(this,arguments);
      }
      try {v.show();}finally{r.renderBuffer=render}
      return {calls,meshes:geometry.size,faces,transparent,err:gl.getError()};
    })()`);
  assert.ok(draws.faces>0 && draws.calls>0 && draws.calls<=8 && draws.meshes<=4,JSON.stringify(draws));
  assert.equal(draws.transparent,0);
  assert.equal(draws.err,0);
  console.log("Opaque gradient ribbon",JSON.stringify(draws));
  for (const scale of ["classic","inferno","gray","viridis"]) {
    await run('configure("colorScale","'+scale+'")');
    await check('area().querySelector(".sv-legend[data-gradient]") && '+
      'getComputedStyle(area().querySelector(".sv-legend"),"::before").backgroundImage.startsWith("linear-gradient")');
    const swatches=()=>run('Array.from(area().querySelectorAll(".sv-legend span"),n=>n.style.getPropertyValue("--swatch")).slice(0,3)');
    const normal=await swatches();
    assert.equal(normal.length,3);
    await frames();
    colorHashes.add((await run("snapshot()")).hash);
    await run('configure("reverseScale",true)');
    await frames();
    assert.deepEqual(await swatches(),normal.reverse());
    colorHashes.add((await run("snapshot()")).hash);
    await run('configure("reverseScale",false)');
  }
  assert.equal(colorHashes.size,8,"Each scale and direction must change ribbon colors");
  assert.deepEqual(await run("current()._3dmol_viewer.getView()"),scalePose);
  await check('one(".sv-key strong").textContent==="Residue order · Viridis"');
  const scaleImage=await png("2048",false,true,".viridis",grid,"viridis");
  assert.ok(scaleImage.band>=3,"Missing or misaligned colors in the exported scale");
  console.log("Four scales in both directions, Viridis PNG rows",scaleImage.band);
  await check('!field("fine").checked && !area().querySelector(".sv-fine").hidden');
  await run('configure("smooth",false);configure("fine",true)');
  await check('field("fine").checked && field("smooth").checked');
  const print=await png("4096",false,true,".fine",printGrid,"viridis");
  assert.ok(print.band>=6,"16× PNG did not retain its scale");
  assert.deepEqual(await run("current()._3dmol_viewer.getView()"),scalePose);
  await run('configure("smooth",false)');
  await check('!field("fine").checked');
  await run('configure("smooth",true)');
  await run('configure("colorScale","classic")');
  await run('configure("color","default");configure("lighting","studio")');
  await check('area().querySelector(".sv-map").hidden && !area().querySelector(".sv-legend[data-gradient]")');
  for (const [style,light] of [["mesh","studio"],["cartoon","illustration"]]) {
    await render(style);
    await run('configure("lighting","'+light+'")');
    await stillImage();
    const before=await viewportInk();
    const exported=await png("4096",true,false,"",grid,true);
    await stillImage();
    const restored=await viewportInk();
    const detail=JSON.stringify({style,before,exported:exported.strokes,restored});
    assert.ok(before.dark>.01 && before.light>25,detail);
    for (const sample of [exported.strokes,restored]) {
      assert.ok(Math.abs(sample.light-before.light)<4,detail);
      assert.ok(Math.abs(sample.dark-before.dark)<.03,detail);
    }
    console.log("4K line weights",detail);
  }
  await run('configure("lighting","studio");configure("resolution","screen");configure("transparent",false)');
  await render("line");
  await checkFrameTargets("Main viewer");
  await stillImage(true);
  await stillImage();
  await render("hybrid");
  await checkPan("Main viewer");
  await bookmark("A");
  await check('area().querySelector("[data-bookmark=A] canvas")');
  await run('el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await check('choice()==="hybrid" && current()===window.initialCanvas && !one("dialog[open]")');
  await check('el("edit-structure").contains(one(".se-panel")) && el("stage").contains(handle())');
  const initial = await run("coords()");
  await render("alternate");
  await check('area().querySelector(".sv-legend span[style*=a23e78]")');
  // Check the visible part of the dock, including hit testing. A gallery
  // obscured by the fixed history toolbar still has non-empty client rects.
  function inspectDock() {
    const dock=one(".se-scroll");
    dock.scrollTop=0;
    const scroll=dock.getBoundingClientRect();
    const outside=node=>{
      const r=node.getBoundingClientRect();
      return r.top<scroll.top || r.bottom>scroll.bottom || r.left<scroll.left || r.right>scroll.right ||
        !node.contains(document.elementFromPoint(...point(node)));
    };
    const buttons=Array.from(area().querySelectorAll("[data-style]"));
    const missing=buttons.filter(outside).map(b=>b.dataset.style);
    const controls=["color","lighting"].map(field);
    const below=controls.filter(outside).map(node=>node.dataset.view);
    const accessible=buttons.concat(controls).every(node=>{
      if (outside(node)) node.scrollIntoView({block:"nearest",behavior:"instant"});
      return !outside(node);
    });
    dock.scrollTop=0;
    // A centered flex item can extend past the left edge without affecting
    // scrollWidth. Measure the labels against the actual button rectangles.
    const clipped=Array.from(one(".se-toolbar").querySelectorAll("button")).filter(button=>{
      const caption=button.querySelector("span");
      const rect=button.getBoundingClientRect();
      const label=caption?.getBoundingClientRect();
      return button.scrollWidth>button.clientWidth+1 || button.scrollHeight>button.clientHeight+1 ||
        (label?.width && (label.left<rect.left || label.right>rect.right ||
          label.top<rect.top || label.bottom>rect.bottom || caption.scrollWidth>caption.clientWidth+1));
    }).map(b=>b.dataset.action);
    return {missing,below,clipped,accessible,count:buttons.length,overflow:dock.scrollWidth-dock.clientWidth};
  }
  const dockSizes = [[1707,936],[1536,864],[1366,820],[1366,768],[1280,720],
    [1038,962],[1038,962,1.25],[834,1120],[1440,900]];
  for (const language of ["fr-CA","en"]) {
    await run('action("language")');
    await until('document.documentElement.lang==="'+language+'" && area().querySelector("[data-style=ribbon]").textContent==="'+
      (language==="en"?"Ribbon":"Ruban")+'"');
    for (const [width,height,scale=1] of dockSizes) {
      await resize(width,height,scale);
      const layout = await run("("+inspectDock.toString()+")()");
      const size=language+" "+width+" × "+height+" at "+scale+"×";
      assert.equal(layout.count,styles.length);
      assert.deepEqual(layout.clipped,[],"Toolbar labels must fit their buttons at "+size);
      assert.equal(layout.overflow,0,"Horizontal overflow at "+size);
      assert.ok(layout.accessible,"Check access to every view, color and lighting at "+size);
      if (language==="en" || height>=768) assert.deepEqual(layout.missing,[],"Gallery must clear the fixed toolbars at "+size);
      if (height>=(language==="en"?768:820)) assert.deepEqual(layout.below,[],"Check the color and lighting row at "+size);
      if (height===720) {
        await run('area().querySelector("[data-style=difference]").focus()');
        for (const control of ["color","lighting"]) {
          for (const type of ["keyDown","keyUp"]) {
            await call("Input.dispatchKeyEvent",{type,key:"Tab",code:"Tab",windowsVirtualKeyCode:9});
          }
          await frames();
          await check('document.activeElement===field("'+control+'") && document.elementFromPoint(...point(document.activeElement))===document.activeElement');
        }
        await run('document.activeElement.blur(); one(".se-scroll").scrollTop=0');
      }
    }
  }
  await check('current()===window.initialCanvas && !state().dirty');
  console.log("English and French view gallery, keyboard focus and toolbar clearance passed at "+dockSizes.length+" desktop sizes.");
  await gallery(true);
  if (proof) await presentation();
  await render("ribbon");
  const lightHashes = [];
  for (const name of ["scientific","illustration","dramatic","daylight","soft","gallery","softbox","studio"]) {
    await run('configure("lighting","'+name+'")');
    await frames();
    lightHashes.push((await run("snapshot()")).hash);
  }
  assert.equal(new Set(lightHashes).size,8,"Lighting presets must be visibly distinct");
  await checkSliders();
  assert.equal((await run("snapshot()")).hash,lightHashes.at(-1),"Restoring the studio preset");
  for (const [control,value] of [["azimuth",210],["gloss",80],["rim",5],["fill",20],["key",60],
      ["contact",95],["occlusion",0],["depth",75],["outline",55]]) {
    await run('configure("'+control+'",'+value+')');
    await frames();
    const hash=(await run("snapshot()")).hash;
    assert.notEqual(hash,lightHashes.at(-1),"Lighting control must change pixels: "+control);
    lightHashes.push(hash);
  }
  await run('configure("lighting","studio")');
  for (const name of ["element","chain","b","occupancy","edits","secondary","order","solid"]) {
    await run('configure("color","'+name+'")');
    await check('area().querySelector(".sv-legend").children.length>0 && !state().dirty');
    if (scales.has(name)) assert.deepEqual(await run(legend),scales.get(name));
  }
  await check('field("tint").getClientRects().length && area().querySelectorAll("[data-tint]").length===6');
  const pearl = (await run("snapshot()")).hash;
  await run('configure("tint","#5ec1e9")');
  await frames();
  assert.notEqual((await run("snapshot()")).hash,pearl);
  assert.deepEqual(await run(legend),["#5EC1E9"]);
  await run('area().querySelectorAll("[data-tint]")[1].click()');
  await check('field("tint").value==="#63cec2" && !state().dirty');
  await run('configure("color","default")');
  for (const style of ["space","stick","line","cartoon","surface","mesh","glass"]) {
    const lit = await render(style);
    await run('configure("azimuth",300)');
    await frames();
    assert.notEqual((await run("snapshot()")).hash,lit.hash,"Direction must affect "+style+" pixels");
    await run('configure("lighting","studio")');
  }
  await render("ribbon");
  const cameras = new Set();
  for (const name of ["front","rear","top","bottom","left","right","iso"]) {
    await run('reveal(area().querySelector("[data-camera='+name+']")).click()');
    await frames();
    const stats=await run("snapshot()");
    assert.ok(stats.bright>100);
    cameras.add(stats.hash);
  }
  assert.equal(cameras.size,7);
  assert.deepEqual(await run("coords()"),initial);
  const perspectiveSpan = (await run("snapshot()")).span;
  await run('configure("projection","orthographic")');
  await frames();
  const orthographicSpan = (await run("snapshot()")).span;
  assert.ok(Math.abs(1-orthographicSpan/perspectiveSpan)<.13,
    "Projection should preserve framing: "+perspectiveSpan+" vs "+orthographicSpan);
  await check('one(".sv-scale").getClientRects().length && one(".sv-scale").textContent.includes("Å")');
  const scale = await run('parseFloat(one(".sv-scale").style.getPropertyValue("--bar"))');
  assert.ok(scale>10 && scale<=124);
  await run('configure("showScale",false)');
  await check('!one(".sv-scale").getClientRects().length');
  await run('configure("showScale",true)');
  await render("surface");
  await checkFrameTargets("Orthographic editor");
  await checkPan("Orthographic editor");
  await stillImage();
  await run('view("cut");configure("cut",30)');
  await frames();
  const section = await run("snapshot()");
  await run('configure("cut",56)');
  await frames();
  const shallower=await run("snapshot()");
  assert.ok(shallower.bright<section.bright && shallower.bright>100,"The cutaway slider must clip real geometry");
  await run('view("glass");configure("opacity",18)');
  await frames();
  const light=await run("snapshot()");
  await check('field("layered").checked && field("layered").getClientRects().length && area().querySelector(".sv-surface small").hidden');
  await run('configure("layered",false)');
  await frames();
  assert.notEqual((await run("snapshot()")).hash,light.hash,"Layer blending did not change a folded surface");
  await run('configure("layered",true)');
  await stillImage();
  await png("4096",true,false,".layers");
  await run('configure("fine",true)');
  await png("2048",true,false,".fine-layers",printGrid);
  await run('configure("fine",false)');
  await check('field("layered").checked && field("layered").getClientRects().length && !state().dirty');
  await run('configure("opacity",80)');
  await frames();
  assert.notEqual((await run("snapshot()")).hash,light.hash);
  await run('configure("projection","perspective");view("ball");action("next");action("move")');
  await check('!one(".sv-scale").getClientRects().length');
  const old=await run("coords()");
  await run('change(edit("atX"),edit("atX").valueAsNumber+2);action("apply");view("difference")');
  const moved=await run("coords()");
  assert.equal(moved[0],old[0]+2);
  await check('area().querySelector(".sv-delta").textContent.includes("2.000 Å") && '+
    'area().querySelector(".sv-legend").textContent.includes("Moved1")');
  await check('one(".sv-key").textContent.includes("Moved1") && one(".sv-key").getClientRects().length');
  await frames();
  const withGuide=await run("snapshot()");
  await run('configure("guides",false)');
  await frames();
  assert.notEqual((await run("snapshot()")).hash,withGuide.hash);
  await run('configure("guides",true)');
  await run('configure("original",0)');
  await frames();
  const noGhost=await run("snapshot()");
  await run('configure("original",90)');
  await frames();
  assert.notEqual((await run("snapshot()")).hash,noGhost.hash);
  const angle=await run("current()._3dmol_viewer.getView()");
  await bookmark("B");
  await run('el("highlight-mode").click()');
  await check('state().editor==="paused" && current()===window.initialCanvas && !handle()');
  await run('el("hotspot-mode").click()');
  await check('state().editor==="paused" && !el("edit-hotspots").hidden');
  await run('openViewer("viewer")');
  await check('state().editor==="paused" && state().dirty && snapshot().bright>100');
  await run('el("scene-edit-structure").click()');
  await check('state().editor==="editing" && state().dirty && choice()==="difference" && handle()');
  await check('area().querySelectorAll(".sv-shot canvas").length===2');
  await run('configure("projection","orthographic");reveal(area().querySelector("[data-camera=right]")).click()');
  await bookmark("B");
  await check('state().dirty && choice()==="difference" && field("projection").value==="perspective"');
  assert.deepEqual(await run("current()._3dmol_viewer.getView()"),angle);
  assert.deepEqual(await run("coords()"),moved);
  await run('action("undo")');
  assert.deepEqual(await run("coords()"),old);
  await check('area().querySelector(".sv-delta").textContent==="No changes from the original" && field("guides").disabled');
  await run('action("insert");change(edit("kind"),"strand");change(edit("length"),7);openViewer("viewer")');
  await check('state().editor==="paused" && !state().dirty && snapshot().bright>100');
  await run('el("scene-edit-structure").click()');
  await check('edit("kind").value==="strand" && edit("length").value==="7" && !one(".se-preview-label").hidden');
  await run('action("cancel"); view("surface"); view("ribbon")');
  await delay(500);
  await check('choice()==="ribbon" && !state().dirty && snapshot().bright>100');
  console.log("Lighting, colors, camera, section depth, comparison, pause/resume and stale surface cancellation passed.");
  // Compare single passes so a delayed refinement cannot hide a missing
  // layer. The separate dirty-draft interruption retains live smoothing.
  await run('configure("smooth",false)');
  for (const style of styles) {
    await render(style);
    await interruptDisplay();
    await check('!state().dirty');
  }
  await run('configure("smooth",true)');
  console.log(styles.length+" editor views restored their pixels, materials and camera across context loss.");
  await run('view("ball");configure("color","chain");change(edit("scope"),"multiple");action("next");action("focus")');
  await check('one(".se-measure").textContent.includes("Å")');
  await png("screen",false,false);
  const clean=await png("2048",true,false);
  const labeled=await png("2048",true,true);
  assert.notEqual(clean.hash,labeled.hash);
  await png("4096",true,false);
  await run('configure("projection","orthographic")');
  await frames();
  await png("2048",true,true,".ortho");
  await run('configure("projection","perspective")');
  await run('configure("color","default");change(edit("scope"),"atom");change(edit("index"),0)');
  await dragSample(2133);
  await run('configure("projection","orthographic");action("camera")');
  await check('!handle() && !state().dirty');
  await run('action("select");action("fit")');
  await dragSample(2133);
  await run('action("close");openViewer("structures")');
  await check('!one(".sv-shot canvas")');
  // A larger offline scene of disconnected points checks interactive cost
  // without involving any network data, jobs, model inputs or saved structures.
  async function openPoints(depth) {
    const name=depth ? "depth.pdb" : "grid.pdb";
    await run('('+function(depth,name){
    const pdb=[];
    const stack=[[0,0,-2],[0,0,0],[0,0,2],[1,1,0],[-1,-1,0]];
    for (let i=0;i<(depth?stack.length:8192);i++) {
      const [x,y,z]=depth ? stack[i] : [i%32,(i>>5)%32,i>>10];
      const coord = n=>n.toFixed(3).padStart(8);
      pdb.push("HETATM"+String(i+1).padStart(5)+"  C   TST A"+String(i+1).padStart(4)+
        "    "+coord(x*3.8)+coord(y*3.8)+coord(z*3.8)+"  1.00 10.00           C  ");
    }
    const files=new DataTransfer();
    files.items.add(new File([pdb.join("\n")+"\nEND\n"],name));
    el("structure-file").files=files.files;
    el("structure-file").dispatchEvent(new Event("change"));
    }.toString()+')('+depth+','+JSON.stringify(name)+')');
    await until('el("specimen-title").textContent==='+JSON.stringify(name)+' && !el("scene-edit-structure").disabled');
  }
  await openPoints(false);
  await run('openViewer("viewer");configure("color","occupancy")');
  assert.deepEqual(await run(legend),["1"]);
  await run('configure("color","b")');
  assert.deepEqual(await run(legend),["10"]);
  await run('configure("color","default")');
  await run('el("scene-edit-structure").click();view("ball");change(edit("index"),4640)');
  await check('one(".se-readout").textContent.includes("8,192")');
  await dragSample(8192);
  await run('change(edit("scope"),"chain");change(edit("index"),0);action("move");action("fit")');
  await check('one(".se-readout").textContent.includes("8,192 selected")');
  await frames();
  const start=await run("point(handle())"), end=[start[0]+18,start[1]+9];
  await mouse("mousePressed",start);
  await mouse("mouseMoved",end);
  await frames();
  await check('snapshot().bright>100 && current().width<=current().clientWidth+1');
  await mouse("mouseReleased",end,0);
  await check('state().dirty');
  await run('action("undo")');
  await check('!state().dirty && snapshot().bright>100');
  console.log("The 8,192-point selection rendered during group motion and undo.");
  await run('action("close");openViewer("structures")');
  await openPoints(true);
  await run('el("scene-edit-structure").click();action("select");action("fit");view("surface")');
  await until('choice()==="surface" && !message().includes("Building")');
  for (const style of ["surface","mesh"]) {
    await render(style);
    for (const projection of ["orthographic","perspective"]) {
      await run('configure("projection","'+projection+'")');
      for (const [camera,z] of [["front",7.6],["rear",-7.6]]) {
        await run('reveal(area().querySelector("[data-camera='+camera+']")).click();change(edit("index"),1)');
        await frames();
        const [x,y]=await run('point(current())');
        await mouse("mousePressed",[x-14,y-12]);
        await mouse("mouseReleased",[x-14,y-12],0);
        await check('coords()[2]==='+z+' && !state().dirty');
      }
    }
  }
  console.log("Frontmost surface and mesh picks passed in both projections and opposing views.");
  async function checkComparison() {
    // The disconnected fixture allows one point to disappear without
    // also changing any neighbors. No files are saved or sent.
    const details = () => run(`(()=> {
      const v=current()._3dmol_viewer, rect=current().getBoundingClientRect();
      const atoms=v.selectedAtoms({predicate:a=>a.editId!=null});
      const pts=v.modelToScreen(atoms).map(p=>[(p.x-scrollX-rect.x)/rect.width,(p.y-scrollY-rect.y)/rect.height]);
      return {pts,selected:state().selected,xyz:coords(),pose:v.getView(),hash:snapshot().hash,
        canFit:!area().querySelector(".sv-frame-edits").disabled};
    })()`);
    const fit = async()=>{
      await run('reveal(area().querySelector(".sv-frame-edits")).click()');
      await frames();
      return details();
    };
    await run('view("difference");change(edit("scope"),"chain");change(edit("index"),0);configure("original",60)');
    assert.equal((await details()).canFit,false);
    await run('change(edit("atX"),edit("atX").valueAsNumber+60);action("apply")');
    for (const p of ["perspective","orthographic"]) {
      await run('configure("projection","'+p+'");action("fit")');
      await frames();
      for (const camera of ["front","iso","rear"]) {
        await run('reveal(area().querySelector("[data-camera='+camera+']")).click()');
        await frames();
        const {pts}=await details();
        assert.equal(pts.length,10);
        assert.ok(pts.flat().every(n=>n>.025 && n<.975),"Fit all must include both copies in "+p+" "+camera+" "+JSON.stringify(pts));
      }
    }
    await run('action("undo");change(edit("scope"),"atom");change(edit("index"),1);action("delete")');
    await check('state().dirty && area().querySelector(".sv-legend").textContent.includes("Deleted1")');
    await run('configure("original",0)');
    await frames();
    assert.equal((await details()).canFit,false,"A hidden deletion has no visible point to frame");
    await run('configure("original",60)');
    await frames();
    const removed=await fit();
    assert.equal(removed.pts.length,9);
    assert.ok(removed.pose.slice(0,3).every(n=>Math.abs(n)<.001),"Center the removed point");
    await run('action("undo");change(edit("index"),1);change(edit("atX"),2);action("apply")');
    for (const projection of ["perspective","orthographic"]) {
      await run('configure("projection","'+projection+'");action("fit")');
      const prior=await details(), after=await fit();
      assert.equal(prior.selected,after.selected);
      assert.deepEqual(after.xyz,prior.xyz);
      assert.ok(Math.abs(after.pose[0]+1)<.001 && after.pose[3]>prior.pose[3],"Frame both ends without changing selection");
      assert.deepEqual(after.pose.slice(4),prior.pose.slice(4));
      await run('configure("simplify",false)');
      await frames();
      const complete=await details();
      assert.notEqual(complete.hash,after.hash);
      assert.deepEqual(complete.pose,after.pose);
      await run('configure("simplify",true)');
    }
    await run('action("undo");action("fit")');
    await check('!state().dirty && field("simplify").parentElement.hidden');
    console.log("Frame changes, complete overlay bounds, simplified context and hidden deletions passed.");
  }
  await checkComparison();
  await run('configure("projection","perspective");configure("original",90)');
  await render("ball");
  await run('action("select");change(edit("scope"),"atom");change(edit("index"),1);configure("lighting","dramatic")');
  const beforeEdit=await run("coords()");
  await run('change(edit("atX"),edit("atX").valueAsNumber+0.5);action("apply")');
  await check("state().dirty");
  const draft='({coords:coords(),selected:state().selected,camera:current()._3dmol_viewer.getView(),'+
    'lighting:field("lighting").value,style:choice(),dirty:state().dirty})';
  const working=await run(draft);
  await bookmark("C");
  await run('window.beforeLoss=current();beforeLoss._3dmol_viewer.getRenderer().getContext().getExtension("WEBGL_lose_context").loseContext();true');
  await until('current() && current()!==beforeLoss && current()._3dmol_viewer && snapshot().bright>35');
  await checkRenderer("Restored renderer");
  await checkFrameTargets("Recovered editor");
  assert.deepEqual(await run(draft),working,"The edited structure and camera must survive a lost context");
  await check('area().querySelector("[data-bookmark=C] canvas")');
  await run('reveal(area().querySelector("[data-camera=top]")).click()');
  await bookmark("C");
  assert.deepEqual(await run(draft),working,"A recalled angle must preserve the edited selection and history");
  await run('action("undo")');
  await check("!state().dirty");
  assert.deepEqual(await run("coords()"),beforeEdit);
  await run('action("redo")');
  assert.deepEqual(await run("coords()"),working.coords);
  await run('action("undo");action("camera")');
  const eye=await run("current()._3dmol_viewer.getView()");
  const [cx,cy]=await run("point(current())");
  await mouse("mousePressed",[cx,cy]);
  await mouse("mouseMoved",[cx+50,cy-30]);
  await mouse("mouseReleased",[cx+50,cy-30],0);
  await until('current().width>=current().clientWidth*1.99');
  assert.notDeepEqual(await run("current()._3dmol_viewer.getView()"),eye,"Camera gestures on the replacement canvas");
  assert.deepEqual(await run("coords()"),beforeEdit);
  await dragSample(5);
  await render("surface");
  await stillImage();
  console.log("WebGL recovery preserved lighting, selection, draft, undo, redo, camera and pointer gestures.");
  await run('action("close");openViewer("viewer");if(el("auto-spin").checked) el("auto-spin").click()');
  await render("ball");
  const shadows=await run("("+shadowProbe+")()");
  assert.equal(shadows.length,8);
  for (const {angle,left,right,covered,alpha,light,...pose} of shadows) {
    const info=JSON.stringify({angle,left,right,covered,alpha,light,...pose});
    assert.ok(covered>1000 && (angle ? right : left)>covered*.03,"Missing shadow "+info);
    assert.ok((angle ? left : right)<covered*.001,"Shadow on wrong side "+info);
    assert.equal(alpha,0,"Shadow affected opacity "+info);
    assert.equal(light,0,"Shadow brightened primary color "+info);
  }
  console.log("Single-paint lighting and directional shadows passed under both projections and rotations.",
    JSON.stringify(shadows[0]));
  await go("about:blank");
  attached=false;
  await go(origin+"/#viewer");
  await until('el("specimen-detail").textContent.includes("2,133") && !el("viewer-edit-structure").disabled',35000);
  await run('if(el("auto-spin").checked) el("auto-spin").click();configure("smooth",false)');
  await render("glass");
  const sheets=await run("("+sheetProbe+")()");
  assert.deepEqual(sheets.cases.map(c=>c.projection),["perspective","orthographic"]);
  for (const {a,b,c,ab,ba,abc,ao,bo,o,abo} of sheets.cases) {
    const coverage=(...layers)=>255*(1-layers.reduce((x,y)=>x*(1-y[3]/255),1));
    assert.ok(Math.abs(a[3]-255*.32)<1 && Math.abs(b[3]-255*.32)<1 && Math.abs(c[3]-255*.19)<1);
    assert.ok(Math.abs(ab[3]-coverage(a,b))<=2 && Math.abs(abc[3]-coverage(a,b,c))<=2);
    assert.ok(ab[2]>a[2]+20 && ab[0]>b[0]+20,"Both faces contributed color");
    assert.deepEqual(ab,ba,"Drawing order affected the transparent layers");
    assert.deepEqual(bo,o,"Layer leaked through a solid face");
    assert.deepEqual(abo,ao,"Occluded layer altered the visible face");
  }
  assert.ok(sheets.stationary && sheets.refused===1 && sheets.first[3]>0);
  assert.deepEqual(sheets.fallback,sheets.first);
  await check('!area().querySelector(".sv-surface small").hidden && field("layered").parentElement.hidden');
  console.log("Transparent layers, order, coverage, solid depth and allocation fallback passed.");
  await go(standalone);
  await until('el("atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")');
  await run('el("atom-complex").closest("figure").querySelector(".atom-edit-structure").click()');
  await until('one("dialog#structure-editor[open] .se-gl canvas")');
  await render("ribbon");
  await checkRenderer("Standalone renderer");
  await run('configure("smooth",false)');
  await frames();
  await interruptDisplay();
  await run('configure("smooth",true)');
  await render("glass");
  await checkFrameTargets("Standalone editor");
  await checkPan("Standalone editor");
  await stillImage();
  await bookmark("A");
  // One local catalog request fails. The retry must use the active editor,
  // even with the controls collapsed, and leave the user's draft intact.
  await run(`window.beforeLocale=current();window.indexBeforeLocale=edit("index").value;
    const originalFetch=window.fetch;
    window.fetch=function(url,...args) {
      if (url==="/viewer/structure-editor.fr-CA.json") {
        window.fetch=originalFetch;
        return Promise.resolve(new Response("",{status:503}));
      }
      return originalFetch.call(this,url,...args);
    };true`);
  await run('action("panel")');
  await check('!one(".se-panel").getClientRects().length');
  await run('action("language")');
  await until('one(".se-language-error[role=alert]").getClientRects().length');
  await check('document.documentElement.lang==="en" && one(".se-language-error").innerText.includes("Français indisponible")');
  await run('action("panel");action("language")');
  await until('document.documentElement.lang==="fr-CA" && area().querySelector(".sv-current").textContent==="Surface transparente"');
  await check('!one(".se-language-error").getClientRects().length && current()===beforeLocale && edit("index").value===indexBeforeLocale && !state().dirty');
  await check('area().querySelector("[data-style=alternate]").textContent==="Par défaut"');
  await check('area().querySelector("[data-bookmark=A]").textContent==="Rappeler A"');
  await check('area().querySelector("[data-forget=A]").textContent==="Effacer A"');
  await check('area().querySelector("[data-bookmark=B]").textContent==="Retenir B"');
  await bookmark("A");
  await check('choice()==="glass" && current()===beforeLocale && !state().dirty');
  await check('field("layered").parentElement.textContent.includes("Combiner les surfaces superposées")');
  await check('field("fine").parentElement.textContent.includes("Lissage 16×")');
  await check('area().querySelector(".sv-renderer span").textContent==="Éclairage avancé"');
  await check('field("contact").parentElement.textContent.includes("Ombres de contact")');
  await check('field("smooth").parentElement.textContent.includes("Lissage 4×")');
  await check('area().querySelector(".sv-frame-edits").textContent==="Cadrer les modifications"');
  await check('field("simplify").parentElement.textContent.includes("Simplifier les atomes inchangés")');
  await check('field("bounce").labels[0].textContent==="Lumière indirecte" && field("lighting").querySelector("[value=soft]").textContent==="Indirect"');
  await check('field("color").querySelector("[value=order]").textContent==="Ordre des résidus"');
  await check('field("colorScale").labels[0].textContent.includes("Échelle de couleurs")');
  await check('field("reverseScale").labels[0].textContent.includes("Inverser les couleurs")');
  await check('field("colorScale").querySelector("[value=gray]").textContent==="Niveaux de gris"');
  await check('field("color").querySelector("[value=solid]").textContent==="Couleur unie"');
  // This renderer already has its standard resolve. Reject the optional
  // indirect shader and check that four-sample smoothing still works.
  await run(`window.bounceGL=current()._3dmol_viewer.getRenderer().getContext();
    window.newProgram=bounceGL.createProgram;
    configure("lighting","soft");
    window.refused=0;
    bounceGL.createProgram=()=>{ refused++; return null; };true`);
  try {
    await until('!area().querySelector(".sv-bounce-error").hidden');
    await check('refused===1 && !field("smooth").parentElement.hidden && field("bounce").disabled');
    await check('field("lighting").querySelector("[value=soft]").disabled && area().querySelector(".sv-bounce-error").textContent.includes("indisponible")');
  } finally { await run('bounceGL.createProgram=newProgram;true'); }
  await run('configure("lighting","studio")');
  await stillImage();
  console.log("Indirect light fallback kept four-sample smoothing active.");
  // Reject the optional half-float target, keeping the default frame
  // buffer and normal four-offset export intact.
  await stillImage();
  await run('configure("fine",true)');
  await check('field("fine").checked && field("smooth").checked && !area().querySelector(".sv-fine").hidden');
  await run(`window.printCamera=current()._3dmol_viewer.getView().slice();
    window.printGL=current()._3dmol_viewer.getRenderer().getContext();
    window.allocatePrint=printGL.texStorage2D;
    window.refusedPrint=0;
    printGL.texStorage2D=function(...args){
      if (args[2]===this.RGBA16F) {
        refusedPrint++;
        throw Error("Simulated half-float allocation failure");
      }
      return allocatePrint.apply(this,args);
    };true`);
  try {
    await png("screen",true,false,"",grid);
    await check('refusedPrint===1 && field("smooth").checked && field("fine").closest(".sv-fine").hidden');
    await check('!area().querySelector(".sv-fine-error").hidden && message().includes("4×")');
    assert.deepEqual(await run('current()._3dmol_viewer.getView()'),await run('printCamera'));
    await check('printGL.getError()===0 && !state().dirty');
  } finally { await run('printGL.texStorage2D=allocatePrint;true'); }
  console.log("A refused 16× smoothing buffer left a complete 4× PNG and a visible notice.");
  await run('configure("smooth",false)');
  await frames();
  // Reject just the new idle buffer. The regular image, controls, camera,
  // and one-pass PNG export must continue working in the same editor.
  await run(`window.samplingGL=current()._3dmol_viewer.getRenderer().getContext();
    window.priorMatrix=[...current()._3dmol_viewer.camera.projectionMatrix.elements];
    window.allocate=samplingGL.createFramebuffer;
    window.rejected=0;
    samplingGL.createFramebuffer=()=>{ rejected++; return null; };
    configure("smooth",true);true`);
  try {
    await until('!one(".sv-smoothing-note").hidden');
    await check('rejected===1 && field("smooth").parentElement.hidden && one(".sv-smoothing-note").textContent.includes("lissage 4×")');
    await check('priorMatrix.every((v,i)=>v===current()._3dmol_viewer.camera.projectionMatrix.elements[i])');
    await check('snapshot().bright>100 && samplingGL.getError()===0 && !state().dirty');
  } finally { await run('samplingGL.createFramebuffer=allocate;true'); }
  await png("screen",true,false,"",[]);
  console.log("Catalog failure, retry and recovery after a rejected smoothing buffer passed.");
  await run('action("close")');
  assert.deepEqual(posts,[],"Rendering and exports must stay local");
  assert.deepEqual(errors,[]);
  assert.equal((await (await fetch(origin+"/editor-test-fixture")).json()).source,fixture.source);
  console.log("Standalone Results, bilingual graphics controls and source integrity passed. No browser errors.");
},{highPerformance:!process.argv.includes("--system-gpu"),webgl1Only,webglDisabled});
