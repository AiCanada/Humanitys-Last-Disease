// Exercise the same controls in the main viewer, dock and standalone Results.
// Only run via smoke-views.mjs against the temporary editor fixture.
import assert from "node:assert/strict";

export async function styleAudit({run,until,frames,render,check,standalone,go,webgl1Only,stillImage}) {
  const saved="human-view-style-v1-";
  const pose=()=>run("current()._3dmol_viewer.getView().slice()");
  const viewport=()=>run("[current().width,current().height,...current()._3dmol_viewer.camera.projectionMatrix.elements]");
  const panel=async()=>{
    await run('reveal(area().querySelector(".sv-saved .sv-slot"));true');
    await frames();
    await check('area().querySelectorAll(".sv-slot").length===4');
  };
  const click=async selector=>{
    await run("reveal(area().querySelector("+JSON.stringify(selector)+")).click()");
    await frames();
  };
  const use=index=>click('[data-look="'+index+'"]');
  const clear=index=>click('[data-clear-look="'+index+'"]');
  const previous=()=>click(".sv-previous");
  const notice=async re=>assert.match(await run('area().querySelector(".sv-notice").textContent'),re);
  const hash=async()=>{
    if (!webgl1Only) await stillImage();
    return (await run("snapshot()")).hash;
  };
  const load=index=>run("localStorage.getItem('"+saved+index+"')");
  await run('openViewer("viewer")');
  await until('el("tab-viewer").ariaSelected==="true"');
  await frames();
  await panel();
  await check('area().querySelectorAll("[data-clear-look]:not([hidden])").length===0');
  await render("ribbon");
  await run('configure("color","order");configure("colorScale","inferno");configure("reverseScale",true)');
  if(!webgl1Only) await run('configure("lighting","gallery");configure("exposure",9);configure("roughness",22)');
  await use(1);
  await notice(/saved in this browser/);
  const first=JSON.parse(await load(1));
  assert.equal(first.style,"ribbon");
  assert.equal(first.colorScale,"inferno");
  assert.equal(first.reverseScale,true);
  assert.equal(first.material,webgl1Only ? "classic" : "ceramic");
  if(!webgl1Only) assert.equal(first.exposure,9);
  await check('area().querySelectorAll("[data-look] svg").length===1');
  await render("space");
  await run('configure("color","solid");configure("tint","#389782");configure("lighting","illustration")');
  await use(2);
  await run('configure("projection","orthographic");configure("showScale",false);configure("resolution","4096");'+
    'configure("transparent",true);configure("annotations",true);reveal(area().querySelector("[data-camera=right]")).click()');
  await frames();
  const view=await pose(),before=await hash(),frame=await viewport();
  await use(1);
  await check('choice()==="ribbon" && el("display-style").value==="ribbon" && field("color").value==="order"');
  await check('field("colorScale").value==="inferno" && field("reverseScale").checked');
  const after=await hash();
  assert.notEqual(before,after);
  assert.deepEqual(await viewport(),frame,"A paper and a dark style must share the same framing");
  await previous();
  assert.equal(await hash(),before);
  assert.deepEqual(await viewport(),frame);
  await previous();
  assert.equal(await hash(),after);
  assert.deepEqual(await pose(),view);
  await check('field("projection").value==="orthographic" && !field("showScale").checked && field("resolution").value==="4096"');
  await check('field("transparent").checked && field("annotations").checked');
  await run('el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await panel();
  await check('area().querySelectorAll("[data-look] svg").length===2');
  await run('action("next");action("move")');
  const original=await run("coords()");
  await run('change(edit("atX"),edit("atX").valueAsNumber+1);action("apply");view("difference")');
  const moved=await run("coords()"),selected=(await run("state()")).selected,angle=await pose();
  assert.notDeepEqual(moved,original);
  await use(3);
  await use(2);
  await check('choice()==="space" && field("tint").value==="#389782" && state().dirty');
  await previous();
  await check('choice()==="difference" && state().dirty');
  await use(1);
  assert.equal((await run("state()")).selected,selected);
  assert.deepEqual(await pose(),angle);
  assert.deepEqual(await run("coords()"),moved);
  await run('action("undo")');
  assert.deepEqual(await run("coords()"),original);
  await check("!state().dirty");
  await run('action("redo")');
  assert.deepEqual(await run("coords()"),moved);
  await run('action("undo");action("close");openViewer("viewer")');
  await until('!el("structure-editor") && el("tab-viewer").ariaSelected==="true"');
  await panel();
  const normal=await run("choice()");
  await use(3);
  await notice(/Start editing/);
  assert.equal(await run("choice()"),normal);
  console.log("Same pixels after A/B recall. Selection, camera, export and history stayed intact.");

  // A stale Clear confirmation must not delete a slot changed in another tab.
  await run('window.confirm=()=>false');
  await clear(1);
  assert.deepEqual(JSON.parse(await load(1)),first);
  await run('window.confirm=()=>{localStorage.setItem("'+saved+'1",localStorage.getItem("'+saved+'2"));return true}');
  await clear(1);
  await notice(/changed in another window/);
  assert.equal(await load(1),await load(2));
  await run('delete window.confirm;window.confirm=()=>true');
  await clear(1);
  assert.equal(await load(1),null);
  await check('document.activeElement.dataset.look==="1"');
  await run('delete window.confirm;localStorage.setItem("'+saved+'4","{")');
  await use(4);
  await notice(/changed in another window/);
  await check('area().querySelector(\'[data-look="4"]\').disabled');
  await run('window.confirm=()=>true');
  await clear(4);
  await run('delete window.confirm;window.originalSet=Storage.prototype.setItem;Storage.prototype.setItem=()=>{throw new DOMException("Full","QuotaExceededError")}');
  await use(4);
  await notice(/full or unavailable/);
  assert.equal(await load(4),null);
  await run('Storage.prototype.setItem=window.originalSet;delete window.originalSet');
  if(webgl1Only) {
    // Simulate a style saved by an earlier WebGL 2 session in this profile.
    await run('localStorage.setItem("'+saved+'4",'+JSON.stringify(JSON.stringify({...first,material:"metal"}))+')');
    await use(4);
    await notice(/changed in another window/);
    await use(4);
    await notice(/advanced lighting/);
    assert.equal(await run("choice()"),normal);
  }
  await run('Object.defineProperty(window,"localStorage",{configurable:true,get(){throw new DOMException("Blocked","SecurityError")}});true');
  await use(1);
  await notice(/this tab only/);
  await use(1);
  await notice(/Style applied/);
  console.log("Stale, cancelled, corrupt, blocked and full storage cases passed.");

  // Standalone Results runs on a separate origin. Reopen after a real reload.
  const openResults=async()=>{
    await go(standalone);
    await until('el("atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")');
    await run('el("atom-complex").closest("figure").querySelector(".atom-edit-structure").click()');
    await until('one("dialog#structure-editor[open] .se-gl canvas")');
    await panel();
  };
  await openResults();
  await check('!area().querySelector("[data-look] svg")');
  await render("cartoon");
  await run('configure("lighting","illustration")');
  await use(2);
  await run('action("close")');
  await openResults();
  await check('area().querySelectorAll("[data-look] svg").length===1');
  await use(2);
  await check('choice()==="cartoon" && field("lighting").value==="illustration" && !state().dirty');
  await run('action("close")');
  console.log("Standalone Results style restored after reload. Other origins stayed separate.");
}
