// Optional H.264 audit for the isolated editor fixture. Decode the actual
// MP4 samples, including the frames between the two seekable endpoints.
import assert from "node:assert/strict";
import {setTimeout as delay} from "node:timers/promises";

async function decode() {
  const video=el("movie-preview");
  const bytes=await window.latestClip.blob.arrayBuffer();
  if (window.latestClip.url!==video.src) return null;
  delete window.latestClip;
  const header=new TextDecoder("latin1").decode(bytes.slice(0,16384));
  const data=new DataView(bytes);
  const cfg=header.indexOf("avcC"), at=header.indexOf("stco"), sizes=header.indexOf("stsz"), sync=header.indexOf("stss");
  const timing=header.indexOf("stts"), track=header.indexOf("mdhd");
  if (Math.min(cfg,at,sizes,sync,timing,track)<4 || data.getUint32(at+8)!==1 || data.getUint32(sizes+8)) return null;
  const count=data.getUint32(sizes+12), rate=data.getUint32(track+16), step=data.getUint32(timing+16);
  if (data.getUint32(timing+8)!==1 || data.getUint32(timing+12)!==count ||
      data.getUint32(track+20)!==count*step || rate!==24*step || !step) return null;
  const description=bytes.slice(cfg+4,cfg-4+data.getUint32(cfg-4));
  const codec="avc1."+Array.from(new Uint8Array(description,1,3),b=>b.toString(16).padStart(2,"0")).join("");
  const keys=new Set(Array.from({length:data.getUint32(sync+8)},(_,i)=>data.getUint32(sync+12+i*4)-1));
  const ctx=document.createElement("canvas").getContext("2d",{willReadFrequently:true});
  ctx.canvas.width=ctx.canvas.height=96;
  const images=[],errors=[];
  let offset=data.getUint32(at+12);
  const decoder=new VideoDecoder({
    error:e=>errors.push(e.message),
    output(frame) {
      try {
        ctx.clearRect(0,0,96,96);
        ctx.drawImage(frame,0,0,96,96);
        const rgba=ctx.getImageData(0,0,96,96).data;
        let ink=0,signature=0;
        for (let i=0;i<rgba.length;i+=4) {
          const delta=Math.abs(rgba[i]-rgba[0])+Math.abs(rgba[i+1]-rgba[1])+Math.abs(rgba[i+2]-rgba[2]);
          if (delta>80) ink++;
          signature=(Math.imul(signature,31)+delta)>>>0;
        }
        images.push({width:frame.displayWidth,height:frame.displayHeight,stamp:frame.timestamp,
          corner:Array.from(rgba.slice(0,4)),ink,signature});
      } finally { frame.close(); }
    }
  });
  try {
    decoder.configure({codec,description});
    for (let i=0;i<count;i++) {
      const length=data.getUint32(sizes+16+i*4);
      decoder.decode(new EncodedVideoChunk({type:keys.has(i)?"key":"delta",
        timestamp:Math.round(1e6*i*step/rate),data:new Uint8Array(bytes,offset,length)}));
      offset+=length;
      if (decoder.decodeQueueSize>8) await new Promise(r=>decoder.addEventListener("dequeue",r,{once:true}));
    }
    await decoder.flush();
  } finally { if (decoder.state!=="closed") decoder.close(); }
  return {complete:offset===bytes.byteLength,errors,codec,images,duration:video.duration};
}

function record(size,smooth,seconds,preference) {
  const menu=el("movie-size"),quality=el("movie-smooth"),duration=el("movie-duration");
  change(menu,size);
  change(quality,smooth);
  change(duration,"custom");
  change(el("movie-seconds"),seconds);
  change(el("movie-encoder"),preference);
  if (el("movie-encoder").selectedOptions[0]?.disabled) return false;
  const trace=traceSamples(), encoder=VideoEncoder.prototype.encode, frames=[];
  VideoEncoder.prototype.encode=function(frame,opts) {
    frames.push({longest:Math.max(current().width,current().height),samples:trace.offsets.length,stamp:frame.timestamp,
      index:el("frame-index").valueAsNumber,visible:current().clientWidth,busy:message().includes("Building")});
    trace.offsets.length=0;
    return encoder.call(this,frame,opts);
  };
  const previous=el("movie-preview").src, create=URL.createObjectURL;
  // Inspect the exact local blob handed to the preview, without a
  // separate fetch or a change to the page's content security policy.
  URL.createObjectURL=blob=>{
    const url=create.call(URL,blob);
    if (blob.type==="video/mp4") window.latestClip={blob,url};
    return url;
  };
  const desktop=()=>({w:current().width,h:current().height,pose:current()._3dmol_viewer.getView()});
  const before=desktop();
  window.readClip=()=>{
    trace.stop();
    URL.createObjectURL=create;
    VideoEncoder.prototype.encode=encoder;
    return {frames,before,after:desktop(),updated:el("movie-preview").src!==previous,status:el("movie-status").textContent};
  };
  el("movie-start").focus();
  el("movie-start").click();
  return gameMovie.recording && menu.disabled && quality.disabled && el("movie-encoder").disabled &&
    !el("movie-meter").hidden && document.activeElement===el("movie-pause");
}

export async function videoAudit({run,until,frames,render,check,resize,call,longVideo}) {
  const start=async(size,smooth,seconds=1,preference="no-preference")=>{
    assert.ok(await run("("+record+")(..."+JSON.stringify([size,smooth,seconds,preference])+")"),"Movie controls were not locked");
  };
  const progress=()=>run('el("movie-progress").value');
  const paused=async()=>{
    await check('gameMovie.recording && gameMovie.phase==="Recording paused." && el("viewer-hint").textContent===gameMovie.phase');
    const at=await progress();
    await delay(300);
    assert.equal(await progress(),at);
    return at;
  };
  const switchTabs=async()=>{
    const {targetId}=await call("Target.createTarget",{url:"about:blank",background:false});
    try {
      await until("document.hidden");
      await paused();
    } finally {
      await call("Page.bringToFront");
      await call("Target.closeTarget",{targetId});
    }
    await until("!document.hidden");
  };
  const space=async()=>{
    for (const type of ["keyDown","keyUp"]) {
      await call("Input.dispatchKeyEvent",{type,key:" ",code:"Space",windowsVirtualKeyCode:32});
    }
  };
  async function clip(size,smooth,still=false,seconds=1,preference="no-preference") {
    await start(size,smooth,seconds,preference);
    const count=seconds*24;
    if (seconds>1) {
      await until('el("movie-progress").value>=8');
      await space();
      const stopped=await paused();
      await switchTabs();
      assert.equal(await paused(),stopped,"Switching tabs cleared a manual pause");
      await check('document.activeElement===el("movie-pause") && el("movie-pause").textContent==="Resume recording"');
      await space();
      await until('el("movie-progress").value>'+stopped);
      await switchTabs();
      await until('gameMovie.phase==="Recording MP4"');
    }
    await until("!gameMovie.recording",Math.max(120000,seconds*30000));
    const result=await run("readClip()");
    assert.ok(result.updated,result.status);
    assert.deepEqual(result.after,result.before);
    assert.equal(result.frames.length,count);
    await check('el("movie-meter").hidden && el("movie-progress").max==='+count+' && document.activeElement===el("movie-start")');
    for (const [index,frame] of result.frames.entries()) {
      assert.ok(frame.longest>=size && !frame.busy,JSON.stringify(frame));
      assert.equal(frame.stamp,Math.round(1e6*index/24));
      assert.equal(frame.samples,smooth?4:0);
      assert.equal(frame.visible,result.frames[0].visible);
    }
    await until('el("movie-preview").readyState>=2 && el("movie-preview").currentSrc===el("movie-download").href');
    const out=await run("("+decode+")()");
    assert.ok(out?.complete,"Missing video samples");
    assert.deepEqual(out.errors,[]);
    assert.equal(out.duration,seconds);
    assert.equal(out.images.length,count);
    for (const [i,image] of out.images.entries()) {
      assert.equal(image.width,size);
      assert.equal(image.height,size);
      assert.equal(image.stamp,Math.round(1e6*i/24));
      assert.ok(image.ink>180 && image.corner.every(c=>c>225),JSON.stringify(image));
    }
    if (still) assert.deepEqual(result.frames.map(frame=>frame.index),Array.from({length:24},(_,i)=>Math.floor(i/8)));
    else assert.ok(new Set(out.images.map(image=>image.signature)).size>18*seconds,"Motion missing");
    console.log(result.status,out.codec,count,"frames decoded",smooth?"4×":"normal",preference);
  }
  await resize(1366,820);
  await render("ribbon");
  await run('configure("color","order");configure("colorScale","viridis");configure("lighting","daylight");openViewer("dynamics")');
  await until('!el("movie-start").disabled');
  await check('el("movie-size").value==="720" && !el("movie-smooth").checked');
  const available=await run('Array.from(el("movie-size").options).filter(o=>!o.disabled).map(o=>Number(o.value))');
  assert.deepEqual(available,[720,1080,1440,2160]);
  await frames();
  for (const size of available) await clip(size,size===1080||size===2160);
  await start(2160,true);
  await until('current().width>=2160');
  await run('el("movie-cancel").click()');
  const cancelled=await run("readClip()");
  assert.ok(!cancelled.updated && cancelled.frames.length<24);
  assert.deepEqual(cancelled.after,cancelled.before);
  await check('!el("movie-start").disabled && !el("movie-smooth").disabled && !el("movie-size").disabled');
  console.log("Cancelled high-resolution recording kept the previous clip and camera.");

  // A successful encoder flush can still yield an unreadable file.
  // Deliberately truncate this one test output before the playback check.
  await run(`window.validMux=window.packMP4;
    window.packMP4=Object.assign(data=>validMux(data).slice(0,24,"video/mp4"),validMux);
    window.validDownload=el("movie-download").href;`);
  await start(720,false);
  await until("!gameMovie.recording");
  const rejected=await run("readClip()");
  await run("window.packMP4=validMux;delete window.validMux");
  assert.equal(rejected.frames.length,24);
  assert.match(rejected.status,/failed its playback check/);
  assert.equal(rejected.updated,false);
  assert.deepEqual(rejected.after,rejected.before);
  await check('!el("movie-download").hidden && el("movie-download").href===validDownload && !el("movie-start").disabled');
  console.log("Undecodable MP4 refused. The earlier clip, download and camera survived.");

  if (longVideo) {
    await start(720,false,30);
    await run('el("movie-pause").click()');
    await paused();
    await run('el("movie-cancel").click()');
    const held=await run("readClip()");
    assert.ok(!held.updated && held.frames.length<720);
    assert.deepEqual(held.after,held.before);
    await check('!gameMovie.recording && !el("movie-start").disabled && !el("movie-download").hidden');
    const encoders=await run('Array.from(el("movie-encoder").options).filter(o=>!o.disabled).map(o=>o.value)');
    console.log("Supported H.264 preferences at 720 × 720",encoders);
    for (const encoder of encoders) await clip(720,false,false,30,encoder);
    console.log("Maximum duration, keyboard pause, tab switching, resume, exact timing and focus passed.");

    // Exercise the actual watchdog. Hold a completed flush without modifying
    // the frame stream or the clock, then deliver it after a new start.
    await run(`{
      const original=VideoEncoder.prototype.flush;
      VideoEncoder.prototype.flush=async function() {
        VideoEncoder.prototype.flush=original;
        await original.call(this);
        return new Promise(resolve=>{ window.finishLate=resolve; });
      };
    }`);
    await start(720,false);
    await until('window.finishLate && el("movie-pause").disabled');
    await check('el("movie-status").textContent==="Finalizing MP4…" && !el("movie-cancel").disabled');
    await until('!gameMovie.recording',65000);
    const stalled=await run("readClip()");
    assert.match(stalled.status,/45 seconds without progress/);
    assert.ok(!stalled.updated);
    assert.deepEqual(stalled.after,stalled.before);
    await check('!el("movie-download").hidden && !el("movie-start").disabled');
    await start(720,false);
    await run('el("movie-pause").click();finishLate();delete window.finishLate');
    await paused();
    await run('el("movie-cancel").click()');
    assert.ok(!(await run("readClip()")).updated);
    console.log("An encoder stall released the viewer and kept the last MP4. Late flush ignored.");
  }

  // Wait for asynchronous meshes on every imported frame. App and test
  // both use an inert stack of four points with three distinct positions.
  function openPoints() {
    openViewer("structures");
    const pdb=[];
    for (const i of [1,2,3]) {
      pdb.push("MODEL        "+i);
      const points=[[-3,0,0],[0,3,0],[0,-3,0],[i+1,0,1]];
      for (const [j,point] of points.entries()) {
        pdb.push("HETATM"+String(j+1).padStart(5)+"  C   TST A"+String(j+1).padStart(4)+
          "    "+point.map(v=>v.toFixed(3).padStart(8)).join("")+"  1.00 10.00           C  ");
      }
      pdb.push("ENDMDL");
    }
    const files=new DataTransfer();
    files.items.add(new File([pdb.join("\n")+"\nEND\n"],"movie-frames.pdb"));
    el("structure-file").files=files.files;
    el("structure-file").dispatchEvent(new Event("change"));
  }
  await run("("+openPoints+")()");
  await until('el("specimen-title").textContent==="movie-frames.pdb" && el("frame-select").length===3');
  await run('openViewer("viewer")');
  await frames();
  await run('configure("color","element");configure("lighting","daylight");if (el("auto-spin").checked) el("auto-spin").click()');
  await render("surface");
  await run('openViewer("dynamics");change(el("movie-mode"),"frames");change(el("frame-select"),2)');
  await until('el("frame-index").value==="2" && !message().includes("Building")');
  await frames();
  await clip(1440,true,true);
  await check('el("frame-index").value==="2" && choice()==="surface"');
  console.log("Three asynchronous surface frames completed in order. Source frame restored.");
}
