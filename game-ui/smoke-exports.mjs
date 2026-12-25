// Use only the temporary library served by smoke-editor.py. Check real
// rendered files from both editor hosts, including failure and cancellation.
import assert from "node:assert/strict";
import {spawnSync} from "node:child_process";
import {mkdtempSync} from "node:fs";
import {writeFile, rm} from "node:fs/promises";
import {tmpdir} from "node:os";
import {join} from "node:path";
import {fileURLToPath} from "node:url";
import {setTimeout as delay} from "node:timers/promises";
import {withTestPage} from "./smoke-page.mjs";

const [browser,port="4194"] = process.argv.slice(2);
assert.ok(browser && /^\d{1,5}$/.test(port));
const origin="http://127.0.0.1:"+port;
const sandbox=async()=> (await fetch(origin+"/editor-test-fixture",{redirect:"error"})).json();
const fixture=await sandbox();
assert.ok(fixture.temporary && fixture.source && Number.isInteger(fixture.results),"Start smoke-editor.py");
const touch=process.argv.includes("--touch");
let printSheet;

function setup() {
  const q=s=>document.querySelector(s);
  const se=s=>q("#structure-editor "+s);
  const view=k=>se("[data-view="+k+"]"), turn=k=>se("[data-turn="+k+"]");
  const editor=k=>se("[data-action="+k+"]");
  const proof=s=>q("dialog.sv-proof[open] "+s);
  const frame=()=>q("#workflow-frame")?.contentDocument || document;
  const open=()=>{
    const button=frame()?.querySelector("#atom-complex ~ .atom-tools .atom-edit-structure:enabled");
    if(!button)return false;
    button.click();
    return true;
  };
  const reveal=n=>{
    for(let p=n.parentElement;p;p=p.parentElement)if(p.tagName==="DETAILS")p.open=true;
    n.scrollIntoView({block:"nearest",behavior:"instant"});
  };
  const change=(n,value)=>{
    if (n.disabled) throw Error("Disabled "+n.outerHTML.slice(0,64));
    n.value=value;
    if(n.value!==String(value))throw Error("Unavailable "+value);
    for(const type of ["input","change"])n.dispatchEvent(new Event(type,{bubbles:true}));
  };
  const mutate=()=>{
    const x=se("[data-field=atX]");
    for(const delta of [.25,.5]){
      x.value=String(x.valueAsNumber+delta);
      reveal(editor("apply"));
      editor("apply").click();
    }
    editor("undo").click();
    change(view("projection"),"orthographic");
    change(view("lighting"),"dramatic");
    se("[data-camera=left]").click();
    reveal(se(".sv-render"));
  };
  const state=()=>{
    const c=se(".se-gl canvas") || q("#molecule canvas"), viewer=c._3dmol_viewer;
    return {pose:viewer.getView().map(n=>+n.toFixed(5)),size:[c.width,c.height],slab:viewer.getSlab(),
      fov:viewer.fov,selected:se(".se-selected").textContent,x:se("[data-field=atX]").value,
      undo:!editor("undo").disabled,redo:!editor("redo").disabled,
      dirty:!se(".se-dirty").hidden,style:view("lighting").value,projection:view("projection").value};
  };
  const image=(ppi,alpha,shape="screen",annotated=false)=>{
    reveal(se(".sv-inspect"));
    change(view("resolution"),2048);
    change(view("density"),ppi);
    change(view("shape"),shape);
    if (view("transparent").checked!==alpha)view("transparent").click();
    if (view("annotations").checked!==annotated)view("annotations").click();
    se(".sv-inspect").click();
  };
  const preview=(format,size,transparent=false)=>{
    const action=se(".sv-render");
    reveal(action);
    change(turn("format"),format);
    change(turn("seconds"),2);
    change(turn("size"),size);
    if (turn("alpha").checked!==transparent)turn("alpha").click();
    action.click();
  };
  const files=new Map(), create=URL.createObjectURL, revoke=URL.revokeObjectURL;
  URL.createObjectURL=blob=>{
    const url=create.call(URL,blob);
    if(blob.type==="image/png"||blob.type==="video/mp4") files.set(url,blob);
    return url;
  };
  URL.revokeObjectURL=url=>{files.delete(url);revoke.call(URL,url);};
  const saved=()=>files.get(proof(".sv-file")?.href);
  const checkFile=async()=>{
    const a=proof(".sv-file"), blob=saved();
    if (!blob)return null;
    const info=proof(".sv-file-info").textContent;
    const bounds=[proof(".sv-dismiss"),a,...document.querySelectorAll(".sv-proof-tools button")].map(n=>{
      const b=n.getBoundingClientRect();
      return b.left>=-1 && b.top>=-1 && b.right<=innerWidth+1 && b.bottom<=innerHeight+1 && b.width>=24 && b.height>=24;
    });
    const result={info,size:blob.size,type:blob.type,name:a.download,fits:bounds.every(Boolean)};
    if (blob.type==="video/mp4") {
      const v=proof("video");
      return {...result,w:v.videoWidth,h:v.videoHeight,duration:v.duration,ready:v.readyState};
    }
    const raw=new Uint8Array(await blob.arrayBuffer());
    const buffer=new DataView(raw.buffer);
    const chunks={},ppi=[],animation=[];
    for(let offset=8;offset<raw.length;){
      const len=buffer.getUint32(offset),type=String.fromCharCode(...raw.slice(offset+4,offset+8));
      chunks[type]=(chunks[type]||0)+1;
      if(type==="pHYs")ppi.push(Math.round(buffer.getUint32(offset+8)*.0254));
      if(type==="acTL")animation.push(buffer.getUint32(offset+8));
      offset+=len+12;
    }
    const img=proof("img") || new Image();
    if(!img.src)img.src=a.href;
    await img.decode();
    const canvas=document.createElement("canvas");
    const w=canvas.width=img.naturalWidth,h=canvas.height=img.naturalHeight;
    const ctx=canvas.getContext("2d");
    ctx.drawImage(img,0,0);
    const pixels=ctx.getImageData(0,0,w,h).data;
    let ink=0,clear=0,fraction=0,hash=0;
    for(let i=0;i<pixels.length;i+=4){
      const alpha=pixels[i+3];
      if(!alpha)clear++;
      else if(alpha===255)ink++;
      else fraction++;
      hash=(Math.imul(hash,31)+pixels[i]+pixels[i+1]*17+pixels[i+2]*3+alpha)>>>0;
    }
    const edges=[0,0,0,0];
    for(let i=0;i<w;i++){
      edges[0]+=pixels[4*i+3];
      edges[1]+=pixels[4*(i+w*(h-1))+3];
    }
    for(let i=0;i<h;i++){
      edges[2]+=pixels[4*i*w+3];
      edges[3]+=pixels[4*(i*w+w-1)+3];
    }
    return {...result,w,h,chunks,ppi,animation,ink,clear,fraction,hash,edges};
  };
  const zoom=()=>{
    const img=proof("img"), stage=proof(".sv-proof-area");
    proof("[data-tool=actual]").click();
    const zoomed=img.width===img.naturalWidth && (stage.scrollLeft>0 || stage.scrollTop>0);
    const backgrounds=[];
    for(let i=0;i<3;i++){
      backgrounds.push(stage.dataset.matte);
      proof("[data-tool=matte]").click();
    }
    proof("[data-tool=fit]").click();
    return {zoomed,backgrounds,fits:img.width<=stage.clientWidth && img.height<=stage.clientHeight};
  };
  Object.assign(window,{q,se,editor,proof,view,turn,openExample:open,mutate,snapshot:state,
    image,preview,saved,checkFile,zoom,files});
  return true;
}

async function audit({evaluate,errors,navigate,key,viewport,version},embedded) {
  const label=version+" "+(embedded?"embedded":"standalone")+(touch?" touch":"");
  const run=async script=>{
    const reply=await evaluate("(async()=>{try{return {value:await ("+script+")}}catch(e){return {error:String(e),stack:e.stack}}})()");
    if (!reply || reply.error)assert.fail(label+" "+script+" "+JSON.stringify(reply)+" "+errors.join("\n"));
    return reply.value;
  };
  const wait=async expression=>{
    const begin=Date.now();
    do {
      if(await run("!!("+expression+")"))return;
      await delay(65);
    } while(Date.now()-begin<45000);
    const state=await run('[se(".sv-status")?.textContent,q("dialog.sv-proof")?.textContent.slice(0,220)]');
    assert.fail(label+" timed out "+expression+" "+JSON.stringify(state)+" "+errors.join("\n"));
  };
  await viewport(...(touch?[365,809,true]:[1380,875,false]));
  await navigate(embedded ? origin+"/" : "http://127.0.0.1:"+fixture.results+"/");
  assert.ok(await run("("+setup+")()"));
  await wait("openExample()");
  await wait('se(".se-gl canvas, .se-steps") && editor("apply") && !editor("apply").disabled');
  await delay(450);
  await run("mutate()");
  await wait('!se(".sv-render").disabled');
  await delay(510);
  const initial=await run("snapshot()");
  assert.ok(initial.dirty && initial.undo && initial.redo,JSON.stringify(initial));
  assert.equal(initial.projection,"orthographic");
  assert.equal(initial.style,"dramatic");
  const same=async reason=>{
    await delay(280);
    assert.ok(await run('!!q("dialog#structure-editor[open], #structure-editor.se-docked")'),"Editor closed with its preview");
    assert.deepEqual(await run("snapshot()"),initial,label+" "+reason);
  };
  const close=async(useEscape=false)=>{
    const url=await run('proof(".sv-file")?.href');
    if (useEscape)await key("Escape");
    else await run('proof(".sv-dismiss").click()');
    await wait('!q("dialog.sv-proof")');
    if(url)await wait("!files.has("+JSON.stringify(url)+")");
    await same("preview changed the draft or camera");
    assert.equal(await run('q(".se-question[open]")!==null'),false);
  };
  const file=async name=>{
    await wait('proof(".sv-file:not([hidden])") && (!proof("video") || proof("video").readyState>=2)');
    const f=await run("checkFile()");
    assert.ok(f?.fits && f.size>512,JSON.stringify(f));
    assert.equal(f.name,name);
    return f;
  };
  let hash;
  const printBytes=async()=>run(`(async()=>{
    const bytes=new Uint8Array(await saved().arrayBuffer());
    const parts=[];
    for(let i=0;i<bytes.length;i+=4096) parts.push(String.fromCharCode(...bytes.subarray(i,i+4096)));
    return btoa(parts.join(""));
  })()`);
  for(const ppi of ["auto",300,600]){
    await run("image("+JSON.stringify(ppi)+",true)");
    const f=await file("atomic-view.png");
    assert.equal(f.type,"image/png");
    assert.equal(Math.max(f.w,f.h),2048);
    assert.ok(f.ink>500 && f.fraction>500 && f.clear>500,JSON.stringify(f));
    assert.deepEqual(f.animation,[]);
    if(ppi!=="auto"){
      assert.deepEqual(f.ppi,[ppi]);
      assert.match(f.info,/ mm /);
    }
    hash??=f.hash;
    assert.equal(f.hash,hash,"Setting print metadata changed the picture");
    if(ppi===300 && !printSheet) printSheet={w:f.w,h:f.h,ppi,bytes:await printBytes()};
    assert.deepEqual(await run("zoom()"),{fits:true,zoomed:true,backgrounds:["grid","light","dark"]});
    await close(ppi===300);
  }
  console.log(label,"PNG decoded, same transparent pixels at default, 300 and 600 ppi. Fit, 100%, mattes and Escape passed.");
  for (const [shape,w,h] of [["wide",2048,1152],["story",1152,2048],["portrait",1638,2048],["square",2048,2048]]){
    await run('image(300,true,"'+shape+'",'+(shape!=="square")+')');
    const f=await file("atomic-view.png");
    assert.deepEqual([f.w,f.h],[w,h]);
    assert.deepEqual(f.edges,[0,0,0,0],shape+" cropped at an image edge");
    if(shape==="square")await run('proof("[data-tool=pin]").click()');
    await close();
  }
  await run('se("[data-camera=right]").click()');
  assert.notDeepEqual((await run("snapshot()")).pose,initial.pose);
  await run('se(".sv-match").click()');
  await same("pin recall");
  await run('image(300,true,"square")');
  await file("atomic-view.png");
  assert.equal(await run('proof(".sv-split-tools input").value'),"50");
  await run('proof("[data-tool=a]").click()');
  assert.equal(await run('proof(".sv-split-tools input").value'),"100");
  await run('proof("[data-tool=b]").click()');
  assert.equal(await run('proof(".sv-split-tools input").value'),"0");
  await run('proof("[data-tool=pin]").click()');
  assert.equal(await run('proof(".sv-divider")'),null);
  await close();
  await wait('files.size===0');
  console.log(label,"Annotated framing, transparent margins, A/B camera matching and resource cleanup passed.");
  await run('preview("png",512,true)');
  const animation=await file("atomic-turn.png");
  assert.deepEqual([animation.type,animation.w,animation.h,animation.chunks.fcTL,...animation.animation],
    ["image/png",512,512,48,48]);
  assert.ok(animation.ink>100 && animation.clear>100 && animation.fraction>100);
  await close();
  const mp4=await run('!turn("format").options[0].disabled');
  if(mp4) {
    await run('preview("mp4",720)');
    const movie=await file("atomic-turn.mp4");
    assert.deepEqual([movie.type,movie.w,movie.h,movie.duration],["video/mp4",720,720,2]);
    await close(true);
  }
  console.log(label,"48-frame transparent APNG decoded.",mp4?"MP4 decoded.":"MP4 unavailable on this platform.");
  await run('preview("png",720,true)');
  await wait('proof("progress")?.value>=1');
  await run('proof("[data-tool=pause]").click()');
  await delay(270);
  const n=await run('proof("progress").value');
  await delay(370);
  assert.equal(await run('proof("progress").value'),n,"Frames changed while paused");
  await run('proof("[data-tool=pause]").click()');
  await wait('proof("progress").value>'+n);
  await close(true);
  await run(`(window.normalAdd=StructureExport.Animation.prototype.add,
    StructureExport.Animation.prototype.add=()=>{throw new DOMException("Fixture","QuotaExceededError")},
    preview("png",512,true))`);
  await wait('!q(".sv-proof") && se(".sv-status").textContent.includes("128")');
  await run('(StructureExport.Animation.prototype.add=normalAdd,true)');
  await same("size cap error damaged the draft");
  await run('editor("redo").click()');
  await wait('editor("redo").disabled');
  assert.notEqual((await run("snapshot()")).x,initial.x);
  await run('editor("undo").click()');
  await same("undo after capture");
  assert.deepEqual(errors,[]);
  console.log(label,"Pause, resume, cancel, size cap, camera, ordered history and selection passed.");
}

for(const embedded of [true,false])
  await withTestPage(browser,page=>audit(page,embedded),{highPerformance:true});
assert.equal((await sandbox()).source,fixture.source);
assert.ok(printSheet?.bytes,"The 300 ppi export was not captured");
const folder=mkdtempSync(join(tmpdir(),"human-print-"));
const png=join(folder,"view.png");
try {
  await writeFile(png,Buffer.from(printSheet.bytes,"base64"));
  const wsl=png.replace(/\\/g,"/").replace(/^([A-Za-z]):/,"/mnt/$1").toLowerCase();
  const repoWsl=JSON.stringify(fileURLToPath(new URL("..",import.meta.url))
    .replace(/[\\/]+$/,"")
    .replace(/\\/g,"/")
    .replace(/^([A-Za-z]):/,(_,drive)=>"/mnt/"+drive.toLowerCase()));
  const check=spawnSync("wsl",["-e","bash","-lc",
    "cd "+repoWsl+" && .venv/bin/python -B game-ui/check_print_pdf.py "+JSON.stringify(wsl)],
    {encoding:"utf8"});
  assert.equal(check.status,0,(check.stdout||"")+(check.stderr||""));
  assert.match(check.stdout,new RegExp(printSheet.w+" x "+printSheet.h));
  console.log(check.stdout.trim());
} finally {
  await rm(folder,{recursive:true,force:true});
}
