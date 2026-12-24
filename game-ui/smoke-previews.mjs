// Real Results previews on the disposable smoke-editor.py service.
// Only change the display. Context interruptions are confined to this browser.
import assert from 'node:assert/strict';
import {setTimeout as delay} from 'node:timers/promises';
import {withTestPage} from './smoke-page.mjs';

const [, , binary, port = '4194'] = process.argv;
assert.ok(binary && /^\d+$/.test(port), 'Usage: node smoke-previews.mjs <browser> [fixture port] [--touch]');
const origin = 'http://127.0.0.1:' + port;
const fixture = async () => (await fetch(origin + '/editor-test-fixture', {redirect: 'error'})).json();
const sandbox = await fixture();
assert.ok(sandbox.temporary && sandbox.source && Number.isInteger(sandbox.results), 'Start smoke-editor.py');
const touch = process.argv.includes('--touch');
const sizes = touch ? [[320, 640], [390, 844], [844, 390], [768, 1024]] :
  [[320, 349], [320, 640], [480, 320], [766, 525], [820, 620], [880, 718], [960, 594], [1038, 962], [1366, 820], [1800, 1046]];

// Read each jittered frame before presentation. Check the final image
// after any bitmap transfer, where the interpretation of alpha can change.
async function transparentEdges(stage) {
  const d=stage.ownerDocument, canvas=stage.querySelector("canvas"), v=canvas._3dmol_viewer;
  const r=v.getRenderer(),gl=r.getContext(),present=r.renderFrameBuffertoScreen;
  const {width:w,height:h}=canvas, pixels=new Uint8Array(w*h*4), sum=new Uint16Array(pixels.length);
  const offsets=[];
  r.renderFrameBuffertoScreen=function() {
    const offset=Math.round(v.camera.projectionMatrix.elements[8]*w*4);
    if (offset) {
      const prior=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING);
      gl.bindFramebuffer(gl.READ_FRAMEBUFFER,r._fb);
      try { gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,pixels); }
      finally { gl.bindFramebuffer(gl.READ_FRAMEBUFFER,prior); }
      offsets.push(offset);
      for (let i=0;i<pixels.length;i++) sum[i]+=pixels[i];
    }
    return present.apply(this,arguments);
  };
  try {
    v.show();
    for (let i=0; i<55 && offsets.length<4; i++) await new Promise(resolve=>setTimeout(resolve,85));
  } finally { r.renderFrameBuffertoScreen=present; }
  const copy=d.createElement("canvas");
  copy.width=w; copy.height=h;
  const ctx=copy.getContext("2d");
  ctx.drawImage(canvas,0,0);
  const front=ctx.getImageData(0,0,w,h).data;
  let count=0,max=0;
  for(let y=0;y<h;y++) for(let x=0;x<w;x++) {
    const i=(y*w+x)*4;
    if (sum[i+3]<64 || sum[i+3]>960) continue;
    const j=((h-1-y)*w+x)*4;
    let error=Math.abs(sum[i+3]/4-front[j+3]);
    for(let c=0;c<3;c++) error=Math.max(error,Math.abs(sum[i+c]/4-front[j+c]*front[j+3]/255));
    count++;
    max=Math.max(max,error);
  }
  return {count,max,offsets,error:gl.getError()};
}

// Sample the canvas at its drawing resolution. A painted background alone
// cannot satisfy this check, even if the browser created a valid context.
function inspect() {
  const d = document.getElementById('workflow-frame')?.contentDocument || document;
  const dark = d.documentElement.matches('.game-workflow:not(.classic)');
  const issues = [];
  const check = (ok, issue) => { if (!ok) issues.push(issue); };
  check(d.documentElement.scrollWidth <= d.documentElement.clientWidth + 1, 'document overflow');
  const grids = [...d.querySelectorAll('section.atom-views > .atom-grid')];
  check(grids.length === 3, 'primary and two paired rows');
  for (const grid of grids) {
    const figures = [...grid.children];
    const first = figures.at(0).getBoundingClientRect();
    const last = figures.at(-1).getBoundingClientRect();
    check(grid.scrollWidth <= grid.clientWidth + 1, 'row overflow');
    check(Math.abs(grid.getBoundingClientRect().right - last.right) < 1, 'unused final column');
    if (grid.clientWidth >= (figures.length === 3 ? 824 : 560)) {
      check(Math.abs(first.top - last.top) < 1 && first.right <= last.left, 'unaligned row');
    }
    check(figures.every(f => f.scrollWidth <= f.clientWidth + 1), 'figure overflow');
  }
  const stages = [...d.querySelectorAll('.atom-stage:not([hidden])')];
  check(stages.length === 3, 'expected three preview images');
  for (const stage of stages) {
    const figure = stage.closest('figure');
    const bounds = stage.getBoundingClientRect();
    const canvas = stage.querySelector('canvas');
    const width = canvas.width, height = canvas.height;
    const note = text => stage.id + ' ' + text;
    const tools = figure.querySelector('.atom-stage + .atom-tools');
    check(bounds.width > 90 && bounds.height > 90 && bounds.height <= bounds.width + 1, note('size'));
    check(tools.getBoundingClientRect().top >= bounds.bottom, note('order'));
    check(figure.querySelectorAll('.sv-orbit').length === 1, note('camera controls'));
    for (const control of figure.querySelectorAll('.atom-tools button, [data-secondary-position]')) {
      if (!control.offsetHeight || control.closest('details:not([open])')) continue;
      check(control.offsetWidth >= 24 && control.offsetHeight >= 24, note('target ' + control.className));
    }
    const image = d.createElement('canvas');
    image.width = width;
    image.height = height;
    const ctx = image.getContext('2d');
    canvas._3dmol_viewer.render();
    ctx.drawImage(canvas, 0, 0);
    const rgba = ctx.getImageData(0, 0, width, height).data;
    const detail = figure.querySelector('.atom-atomic-detail').getAttribute('aria-pressed') === 'true';
    check(rgba[3] === (dark || detail ? 0 : 255), note('backdrop'));
    let ink = 0, edge = 0;
    for (let pixel = 0; pixel < width * height; pixel++) {
      if (rgba[pixel * 4 + 3] <= 130 || rgba[pixel * 4] >= 238) continue;
      ink++;
      if (pixel < width || pixel >= (height - 1) * width || pixel % width === 0 || pixel % width === width - 1) edge++;
    }
    check(ink > 300 && !edge, note('image pixels ' + ink + ', touching border ' + edge));
  }
  return issues;
}

async function run(page, embedded) {
  const {evaluate, viewport, navigate, key} = page;
  const settle = () => evaluate('new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>requestAnimationFrame(()=>r(true)))))');
  const inner = body => evaluate(`(()=>{
    const frame=document.getElementById('workflow-frame'), d=frame?.contentDocument||document;
    const stage=d.getElementById('atom-disease'), panel=stage?.closest('figure');
    if (!panel) return null;
    const q=selector=>panel.querySelector(selector), view=id=>d.querySelector('#atom-'+id+' canvas')._3dmol_viewer.getView();
    ${body}
  })()`);
  const pose = () => inner('return view("disease")');
  const use = (selector, body, root='panel') =>
    inner('const control=' + root + '.querySelector(' + JSON.stringify(selector) + ');' + body);
  async function activate(selector, root='panel') {
    await use(selector, 'control.scrollIntoView({block:"center", inline:"nearest"});', root);
    await settle();
    const [x, y, hit] = await use(selector, `
      const box=control.getBoundingClientRect(), localX=box.left+box.width/2, localY=box.top+box.height/2;
      const doc=control.ownerDocument, host=doc===document ? null : frame.getBoundingClientRect();
      const x=localX+(host?.left||0), y=localY+(host?.top||0);
      return [x,y,control.contains(doc.elementFromPoint(localX,localY)) && (!host || document.elementFromPoint(x,y)===frame)];`, root);
    assert.ok(hit, selector + ' is obscured at ' + [x, y]);
    await page.click(x, y);
    await settle();
  }
  const same = (left, right) => assert.ok(left.every((v, i) => Math.abs(v-right[i]) < 1e-5),
    'camera changed ' + JSON.stringify({left, right}));
  async function interrupt() {
    // Don't call viewer.render() here. A redraw caused by the test can
    // conceal a blank viewport that a reader would actually be left with.
    const sample = () => inner(`
      const cards=[...d.querySelectorAll(".atom-stage:not([hidden])")];
      return cards.map(node=>{
        const canvas=node.querySelector("canvas"), v=canvas?._3dmol_viewer;
        if (!v) return null;
        const r=v.getRenderer(), gl=r.getContext();
        if (r.isLost()) return null;
        const image=d.createElement("canvas");
        image.width=image.height=128;
        const ctx=image.getContext("2d");
        ctx.drawImage(canvas,0,0,128,128);
        const pixels=ctx.getImageData(0,0,128,128).data;
        let ink=0;
        for (let i=0; i<pixels.length; i+=4) if (pixels[i+3]>120 && pixels[i]<230) ink++;
        return {id:node.id,pose:v.getView(),error:gl.getError(),ink,alpha:pixels[3],
          detail:r._AOEnabled, labels:v.labels.length, pinned:v._atomPin?.index??null,
          upgraded:r._programs.some(({program})=>gl.getUniformLocation(program,"studioKey")!==null)};
      });`);
    // Compare idle with idle. A replacement renderer immediately draws a
    // single pass, then resolves four samples on the next idle frames.
    // Also verify the first image so a delayed redraw cannot mask a blank.
    const stable = async () => {
      const first=await sample();
      assert.ok(first.every(x=>x?.ink>100 && x.upgraded && !x.error),JSON.stringify(first));
      await delay(350);
      let previous=await sample();
      for (let attempt=0;attempt<20;attempt++) {
        await delay(100);
        const current=await sample();
        if (current.every((x,i)=>x && x.ink===previous[i]?.ink)) return current;
        previous=current;
      }
      assert.fail(where+' preview did not settle');
    };
    const before=await stable();
    assert.equal(before.length,3);
    assert.ok(before.every(x=>x?.ink>100 && x.upgraded && !x.error), JSON.stringify(before));
    const interrupted=await inner(`
      const r=stage.querySelector("canvas")._3dmol_viewer.getRenderer();
      const lose=r.getContext().getExtension("WEBGL_lose_context");
      if (!lose) return false;
      d.defaultView.lostPreview=r;
      lose.loseContext();
      return true;`);
    assert.ok(interrupted, 'WebGL context interruption extension required');
    let recovered=false;
    for (let count=0; count<60 && !recovered; count++) {
      await delay(80);
      recovered=await inner(`
        return [...d.querySelectorAll(".atom-stage:not([hidden])")].every(node=>{
          const r=node.querySelector("canvas")?._3dmol_viewer?.getRenderer();
          return r && r!==d.defaultView.lostPreview && !r.isLost();
        });`);
    }
    assert.ok(recovered, where + ' preview did not recover automatically');
    await inner('delete d.defaultView.lostPreview');
    await settle();
    const after=await stable();
    for (const [i,{pose,ink,...expected}] of before.entries()) {
      const {pose:newPose,ink:painted,...actual}=after[i];
      assert.deepEqual(actual,expected,where + ' ' + expected.id + ' render state');
      same(pose,newPose);
      assert.ok(Math.abs(ink-painted)<=Math.max(4,ink*.02),where+' '+expected.id+' pixels '+ink+' → '+painted);
    }
    console.log(page.version,where,'preview context recovery, camera, labels, lighting and pixels passed');
  }
  async function checkLabel() {
    // The pin can be present in GLViewer yet have no visible pixels. Read
    // the front text layer before it is transferred to a shared bitmap.
    await inner(`
      stage.scrollIntoView({block:"center"});
      const v=stage.querySelector("canvas")._3dmol_viewer;
      const r=v.getRenderer(),gl=r.getContext(),paint=r.renderSprites;
      const log=d.defaultView.labelTest={shared:!!r._bitmap,visible:[],partial:[],restore(){r.renderSprites=paint;}};
      r.renderSprites=function(scene,camera,front) {
        if (!front || !scene.__webglSprites.length) return paint.apply(this,arguments);
        const w=gl.drawingBufferWidth,h=gl.drawingBufferHeight;
        const read=()=>{
          const rgba=new Uint8Array(w*h*4);
          gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,rgba);
          return rgba;
        };
        const before=read();
        const result=paint.apply(this,arguments);
        const after=read();
        let pixels=0, margin=Infinity;
        for (let i=0;i<before.length;i+=4) {
          if (Math.abs(after[i]-before[i])>8 || Math.abs(after[i+1]-before[i+1])>8 ||
              Math.abs(after[i+2]-before[i+2])>8) {
            const x=(i/4)%w, y=Math.floor((i/4)/w);
            margin=Math.min(margin,x,y,w-1-x,h-1-y);
            pixels++;
          }
        }
        const offset=Math.round(camera.projectionMatrix.elements[8]*w*4);
        const samples=offset && offset!==-1 ? log.partial : log.visible;
        samples.push({pixels,margin:pixels ? margin : 0,offset,error:gl.getError()});
        return result;
      };
      v.show();`);
    let result;
    for (let i=0; i<55; i++) {
      await delay(85);
      result=await inner('const {shared,visible,partial}=d.defaultView.labelTest; return {shared,visible,partial}');
      if (result.visible.some(v=>v.offset===-1)) break;
    }
    await inner('d.defaultView.labelTest.restore();delete d.defaultView.labelTest');
    const message='Missing visible label '+JSON.stringify(result);
    assert.ok(result.visible.some(v=>v.offset===0),message);
    assert.ok(result.visible.some(v=>v.offset===-1),'Missing refined bitmap '+message);
    assert.ok(result.visible.every(v=>v.pixels>80 && !v.error),message);
    assert.ok(result.visible.every(v=>v.margin>=2),'Clipped label '+JSON.stringify(result));
    assert.ok(result.partial.length>=3 && result.partial.every(v=>!v.pixels && !v.error),
      'The pin must not be painted onto incomplete frames '+JSON.stringify(result));
  }
  const initial = touch ? [390, 844] : [1366, 820];
  const where = embedded ? 'embedded' : 'standalone';
  await viewport(...initial, touch);
  await navigate((embedded ? origin : 'http://127.0.0.1:' + sandbox.results) + '/');
  let ready;
  for (let attempt=0; attempt<200; attempt++) {
    ready = await inner('return d.querySelectorAll(".atom-edit-structure:enabled").length === 3');
    if (ready) break;
    await delay(100);
  }
  assert.equal(ready, true, where + ' did not load');
  if (embedded) await evaluate('window.gameLocale.select("en")');
  await settle();
  const palette = `
    const carbon={};
    for (const atom of v.selectedAtoms({})) {
      if (atom.elem!=="C" || (editing && atom.editId==null)) continue;
      const style=atom.style.stick || atom.style.sphere;
      if (!style) continue;
      const chain=atom.lchain || atom.chain;
      (carbon[chain]??=new Set()).add(mol.getColorFromStyle(atom,style).getHex());
    }
    const labels=Object.fromEntries(Object.entries(carbon).map(([name,colors])=>[name,[...colors]]));
    const ribbons=[...new Set(v.shapes.filter(Boolean).map(s=>s.color.getHex()))].sort((a,b)=>a-b);`;
  const defaults = () => inner(`
    const v=d.querySelector('#atom-complex canvas')._3dmol_viewer, mol=d.defaultView.$3Dmol, editing=false;
    ${palette}
    return {representation:d.querySelector("#atom-representation").value, color:d.querySelector("#atom-color-mode").value,
      roles:!d.querySelector("[data-role-colors]").hidden,secondary:!d.querySelector("[data-secondary-colors]").hidden,
      ribbons,carbon:labels};
  `);
  const both = {representation:'both',color:'role',roles:true,secondary:false,
    ribbons:[0x006400,0xa9a9a9],carbon:{A:[0xa9a9a9],B:[0x006400]}};
  assert.deepEqual(await defaults(),both,where+' default carbon and ribbon colors');
  const switchView=(id,value)=>inner(`const n=d.getElementById("atom-${id}");
    n.value="${value}";n.dispatchEvent(new d.defaultView.Event('change',{bubbles:true}));`);
  await switchView("color-mode","secondary");
  assert.equal((await defaults()).secondary,true);
  await switchView("representation","atoms");
  assert.deepEqual((await defaults()).ribbons,[]);
  await switchView("color-mode","role");
  await switchView("representation","both");
  assert.deepEqual(await defaults(),both,where+' role colors after switching layers');
  async function screenCycle() {
    const state = () => inner(`
      const camera=stage.querySelector("canvas")._3dmol_viewer, pose=camera.getView();
      const zoom=camera.getPerceivedDistance()*Math.min(1,stage.clientWidth/stage.clientHeight);
      const rect=stage.getBoundingClientRect(), host=frame?.getBoundingClientRect();
      const scroll=frame?.closest('#panel-scroll')||d.scrollingElement;
      const full=q(".atom-full"), exit=full.getBoundingClientRect();
      return {native:d.fullscreenElement===panel, fallback:!!panel.closest("dialog.sv-window[open]"),
        expanded:panel.hasAttribute("data-fill-window"), host:!!frame?.hasAttribute("data-fill-window"),
        origin:host ? [host.left,host.top] : [0,0], camera:[...pose.slice(0,3),zoom,...pose.slice(4)],
        focus:d.activeElement===full, top:scroll.scrollTop, label:full.textContent,
        width:d.defaultView.innerWidth, height:d.defaultView.innerHeight, image:rect.height,
        visible:exit.bottom<=d.defaultView.innerHeight+1 && exit.top>=0 && panel.scrollWidth<=panel.clientWidth+1,
        same:d.defaultView.originalCanvas===stage.querySelector("canvas")};`);
    const native = await inner(`d.defaultView.originalCanvas=stage.querySelector("canvas");
      return !!d.fullscreenEnabled && typeof panel.requestFullscreen==="function";`);
    // Mobile WebKit can omit both methods. Check its real fallback as well
    // as a simulated rejection by a browser advertising native support.
    if (!touch || !page.version.startsWith('WebKit/')) assert.ok(native, 'Native fullscreen required');
    const supported = native ? 'native' : 'unsupported';
    for (const kind of ['missing','denied',supported]) {
      await inner(`
        delete d.fullscreenEnabled;
        delete panel.requestFullscreen;
        delete d.defaultView.declined;
        if ("${kind}"==="missing") Object.defineProperty(d,"fullscreenEnabled",{value:false,configurable:true});
        if ("${kind}"==="denied") {
          Object.defineProperty(d,"fullscreenEnabled",{value:true,configurable:true});
          panel.requestFullscreen=()=>{
            d.defaultView.declined=true;
            return Promise.reject(new Error("Fullscreen declined"));
          };
        }
        q(".atom-full").scrollIntoView({block:"center",inline:"nearest"});
      `);
      await settle();
      const start = await state();
      await activate('.atom-full');
      await delay(420);
      const open = await state();
      const details = JSON.stringify({where,kind,open});
      assert.equal(await inner('return !!d.defaultView.declined'),kind==='denied',details);
      assert.equal(open.native,kind==='native',details);
      assert.equal(open.fallback,kind!=='native',details);
      assert.equal(open.expanded,open.fallback,details);
      assert.equal(open.host,open.fallback && embedded,details);
      assert.ok(open.visible && open.same && open.origin.every(n=>Math.abs(n)<1),details);
      assert.equal(open.label,'Exit full screen');
      if (open.width>=460 && open.width/open.height>=1.1)
        assert.ok(Math.abs(open.image-open.height+24)<2,details);
      same(open.camera,start.camera);
      if (kind==='missing') await key('Escape');
      else await activate('.atom-full');
      await delay(430);
      const end = await state();
      assert.ok(!end.native && !end.fallback && !end.host && !end.expanded && end.focus && end.same,JSON.stringify(end));
      assert.equal(end.label,'Full screen');
      assert.ok(Math.abs(end.top-start.top)<2, 'Lost preview scroll position ' + JSON.stringify({start,end}));
      same(end.camera,start.camera);
    }
    await inner('delete d.defaultView.originalCanvas');
    console.log(page.version,where,supported + ', unavailable and denied fullscreen, camera, scroll and focus passed');
  }
  if (embedded && sandbox.gallery) {
    const gallery = () => inner(`
      const picks=[...d.querySelectorAll('.report-focus')], figures=[...d.querySelectorAll('.report-gallery figure')];
      return {active:picks.map(b=>b.ariaPressed==='true'), buttons:picks.map(b=>b.offsetHeight),
        tools:figures.map(f=>f.querySelector('.atom-edit-structure').offsetHeight>0),
        top:figures.map(f=>f.querySelector('.atom-stage').offsetTop),
        overflow:d.documentElement.scrollWidth-d.documentElement.clientWidth};`);
    async function select(index, wide=false) {
      const info = await gallery();
      const active = [0,1,2].map(i=>i===index);
      assert.deepEqual(info.active,active);
      assert.deepEqual(info.tools,wide ? [true,true,true] : active);
      assert.ok(info.buttons.every(n=>wide ? !n : n>=24),JSON.stringify(info));
      assert.ok(Math.max(...info.top)-Math.min(...info.top)<=1 && info.overflow<=1,JSON.stringify(info));
    }
    await select(0);
    if (touch) await activate('.report-focus:nth-child(2)','d');
    else {
      await inner('d.querySelector(".report-focus").focus()');
      await key('Tab');
      await key('Enter');
      await settle();
    }
    await select(1);
    await activate('#atom-binder canvas','d');
    await select(2);
    await activate('#atom-complex canvas','d');
    await select(1);
    await activate('[data-report-active] .sv-orbit','d');
    await activate('[data-report-active] .sv-orbit-controls button','d');
    const turned = await inner('return view("complex")');
    await interrupt();
    await select(1);
    if (touch) await viewport(1024,768,true);
    await activate('#panel-fullscreen','document');
    await delay(420);
    await select(1,true);
    await activate('#panel-fullscreen','document');
    await delay(420);
    if (touch) await viewport(...initial,true);
    await settle();
    await select(1);
    assert.ok(await inner('return !d.querySelector("#atom-complex").closest("figure").querySelector(".sv-orbit-controls").hidden'));
    same((await inner('return view("complex")')).slice(4),turned.slice(4));
    await activate('.report-focus','d');
    await screenCycle();
    await select(0);
    console.log(page.version,'saved report thumbnails, inspector, camera and wide panel passed');
    return;
  }
  const before = await pose();
  const other = await inner('return view("complex")');
  const expanded = () => inner('return q(".sv-orbit").getAttribute("aria-expanded")==="true" && !q(".sv-orbit-controls").hidden');
  const button = index => '.sv-orbit-controls button:nth-child(' + index + ')';
  if (!touch) {
    await use('.sv-orbit', 'control.focus()');
    await key('Enter');
    await settle();
    assert.ok(await expanded());
    await key('Tab');
    assert.ok(await use(button(1), 'return d.activeElement===control'));
    await key('Enter');
    await settle();
    const rotated = await pose();
    assert.ok(Math.abs(rotated[5] - before[5]) > .05);
    await key('Escape');
    assert.ok(!await expanded() && await use('.sv-orbit', 'return d.activeElement===control'));
    await key('Tab');
    assert.ok(await inner('return d.activeElement===stage'));
    await key('ArrowUp');
    assert.ok(Math.abs((await pose())[4] - rotated[4]) > .05);
    await key('ArrowDown');
    same(await pose(), rotated);
    await key('ArrowRight');
    same(await pose(), before);
    await key('ArrowLeft');
    same(await pose(), rotated);
    await key('=');
    assert.ok((await pose())[3] > rotated[3]);
    await key('-');
    same(await pose(), rotated);
    await key('0');
    same(await pose(), before);
    await key('ArrowLeft',true);
    const panned=await pose();
    assert.notDeepEqual(panned.slice(0,3),before.slice(0,3));
    same(panned.slice(3),before.slice(3));
    await key('ArrowRight',true);
    same(await pose(),before);
  }
  await activate('.sv-orbit');
  assert.ok(await expanded());
  const pan = direction=>activate('.sv-pan [data-pan=Arrow'+direction+']');
  for (const [first,second] of [['Left','Right'],['Up','Down']]) {
    await pan(first);
    const moved=await pose();
    assert.notDeepEqual(moved.slice(0,3),before.slice(0,3));
    same(moved.slice(3),before.slice(3));
    same(await inner('return view("complex")'),other);
    await pan(second);
    same(await pose(),before);
  }
  for (let i=1; i<=6; i+=2) {
    const axis = i===1 ? 5 : i===3 ? 4 : 3;
    await activate(button(i));
    assert.ok(Math.abs((await pose())[axis] - before[axis]) > .05, button(i));
    await activate(button(i+1));
    same(await pose(), before);
  }
  await activate(button(2));
  const rotated = await pose();
  await screenCycle();
  same(await pose(), rotated);
  same(await inner('return view("complex")'), other);
  await interrupt();
  // Toggle the actual default view and the host palette independently.
  await activate('.atom-atomic-detail');
  same(await pose(), rotated);
  await inner('stage.scrollIntoView({block:"center"})');
  await settle();
  const edges=await inner('return ('+transparentEdges+')(stage)');
  assert.deepEqual(edges.offsets,[3,-3,1,-1],JSON.stringify(edges));
  assert.ok(!edges.error && edges.count>80 && edges.max<=4,JSON.stringify(edges));
  same(await pose(), rotated);
  const pin = value => use('[data-secondary-position]', 'control.value='+value+';control.dispatchEvent(new Event("input"));');
  await pin(1);
  await settle();
  assert.ok(await inner('return !!stage.querySelector("canvas")._3dmol_viewer._atomLabel'));
  await interrupt();
  await checkLabel();
  // The WebGL label and DOM readout must follow a language change without
  // clearing a pin or marking the workflow draft as modified.
  for (const language of ["fr-CA","en"]) {
    await evaluate('window.gameLocale.select('+JSON.stringify(language)+',false)');
    await settle();
    const fr=language==="fr-CA";
    const [label,readout,roles]=await inner(`
      return [stage.querySelector("canvas")._3dmol_viewer._atomLabel?.text,q(".atom-hover").textContent,
              d.getElementById("atom-complex").closest("figure").querySelector(".atom-detail").textContent];`);
    assert.equal(label,fr ? "C · Pelote" : "C · Coil");
    assert.ok(readout.includes(fr ? "Chaîne A · THR 1 · CA · Élément C" : "chain A · THR 1 · CA · Element C"),readout);
    assert.equal(roles,fr ? "Maladie A · Liant B" : "Disease A · Binder B");
    assert.ok(await evaluate('window.dispatchEvent(new Event("beforeunload",{cancelable:true}))'),
      'Inspecting a preview must not create an unsaved draft');
    same(await pose(),rotated);
    if (fr) await checkLabel();
  }
  await pin(0);
  if (embedded) {
    await evaluate('document.getElementById("theme-switch").click()');
    await settle();
    same(await pose(), rotated);
  }
  const images = () => evaluate('(' + inspect + ')()');
  assert.deepEqual(await images(), [], where + ' detail');
  await activate('.atom-atomic-detail');
  await activate('.atom-reset');
  same(await pose(), before);
  same(await inner('return view("complex")'), other);
  let checks=0;
  for (const lang of embedded ? ['en','fr-CA'] : ['en']) {
    if (lang==='fr-CA') {
      await evaluate('window.gameLocale.select("fr-CA")');
      await evaluate('document.getElementById("theme-switch").click()');
      await settle();
      assert.equal(await use('.sv-orbit', 'return control.title'), 'Commandes de la caméra');
      assert.equal(await use(button(1), 'return control.getAttribute("aria-label")'), 'Pivoter vers la gauche');
        assert.equal(await use('[data-pan=ArrowLeft]','return control.title'),'Décaler la vue vers la gauche');
      assert.ok(await inner('return stage.getAttribute("aria-description").includes("flèches")'));
      assert.ok(await use('[data-secondary-navigator]', 'return control.textContent.includes("Examiner un résidu")'));
    }
    for (const [w,h] of sizes) {
      await viewport(w, h, touch);
      await settle();
      await delay(160);
      const errors = await images();
      assert.deepEqual(errors, [], [page.version, where, lang, w, h, ...errors].join(' '));
      checks++;
    }
  }
  await viewport(...initial, touch);
  await settle();
  if (!touch) {
    await inner('d.querySelector(".results-tabbed > input:checked").focus()');
    await key('Tab');
    await key('Tab', true);
    await settle();
    assert.ok(await inner(`const selected=d.querySelector(".results-tabbed > input:checked");
      return d.activeElement===selected && parseFloat(d.defaultView.getComputedStyle(selected.nextElementSibling).outlineWidth)>=2;`),
      'selected Results tab needs a visible focus ring');
  }
  await activate('#atom-complex ~ .atom-tools .atom-edit-structure','d');
  let editor;
  for (let i=0;i<80 && !editor;i++) {
    await delay(75);
    editor=await evaluate(`(()=>{
      const canvas=document.querySelector('#molecule canvas,#structure-editor .se-gl canvas');
      const v=canvas?._3dmol_viewer,mol=window.$3Dmol,editing=true;
      if (!v?.selectedAtoms({}).some(a=>a.editId!=null)) return null;
      ${palette}
      return {ribbons,carbon:labels,docked:!!document.querySelector('#structure-editor.se-docked')};
    })()`);
  }
  assert.deepEqual(editor,{carbon:both.carbon,ribbons:both.ribbons,docked:embedded},
    where+' role colors in Edit Structure');
  console.log(page.version, where, touch ? 'touch' : 'keyboard and mouse', checks, 'layouts,',
    checks*3, 'image checks, camera isolation, theme and reset passed');
}

for (const embedded of [true,false]) await withTestPage(binary, page=>run(page,embedded));
assert.deepEqual(await fixture(), sandbox, 'the temporary source was changed');
