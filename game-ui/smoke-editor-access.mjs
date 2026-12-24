// Optional keyboard, appearance and accessibility checks for the real dock.
// Invoke through smoke-views.mjs --editor-access against smoke-editor.py.
import assert from "node:assert/strict";
import {installAudit} from "./smoke-axe.mjs";

function visibleEditorControl() {
  const active=document.activeElement, root=document.getElementById("structure-editor");
  if (!root.contains(active)) return null;
  const {x,y,width,height}=active.getBoundingClientRect();
  const hit=[.5,.1,.9].some(a=>[.5,.1,.9].some(b=>{
    const el=document.elementFromPoint(x+width*a,y+height*b);
    return !!el && active.contains(el);
  }));
  return {name:active.dataset.action || active.dataset.view || active.dataset.field || active.localName,
    hit,rect:[x,y,width,height].map(Math.round)};
}

export async function editorAudit({run,until,frames,render,check,call,origin,stillImage,resize,axe,go,standalone}) {
  const audit=await installAudit({evaluate:run,call},axe,origin);
  const size=process.argv.includes("--reflow") ? [320,640] :
    process.argv.includes("--phone") ? [390,844] : [1440,900];
  const issues=[];
  let stops=0;
  async function traverse(label) {
    await run('one("#structure-editor [data-action=language]").focus()');
    await check('document.activeElement.dataset.action==="language"');
    for(let i=0;i<280;i++) {
      for (const type of ["keyDown","keyUp"])
        await call("Input.dispatchKeyEvent",{type,key:"Tab",code:"Tab",windowsVirtualKeyCode:9});
      await frames();
      const active=await run("("+visibleEditorControl+")()");
      if (!active) {
        assert.ok(i>=30,"Unexpected exit from "+label+" after "+i+" stops");
        return;
      }
      if(!active.hit) issues.push({label,...active});
      stops++;
    }
    assert.fail("Focus did not leave the editor in "+label);
  }
  async function scan(id,selector) {
    if(selector) {
      await run('reveal(one('+JSON.stringify(selector)+')).scrollIntoView({block:"center",inline:"nearest",behavior:"instant"})');
      await frames();
    }
    await audit.check(id);
  }
  await run('openViewer("viewer")');
  await until('el("tab-viewer").ariaSelected==="true"');
  await render("ribbon");
  await run('configure("color","order");configure("lighting","gallery")');
  await run('reveal(area().querySelector("[data-look]")).click()');
  await run('el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await run('action("next");action("move")');
  await run('change(edit("atX"),edit("atX").valueAsNumber+1);action("apply")');
  await check("state().dirty");
  await resize(...size);
  await frames();
  await run('reveal(area().querySelector(".sv-slot"));reveal(area().querySelector(".sv-lamp"));true');
  await frames();
  const pose=()=>run('current()._3dmol_viewer.getView().slice()');
  // Capture what is on screen before requesting another render. Calling
  // show() between the switch and the check could repair a cleared canvas.
  const pixels=async()=> (await run("snapshot()")).hash;
  await run(`window.themeFrame=()=>{
    const canvas=current(),gl=canvas._3dmol_viewer.getRenderer().getContext();
    const {width,height}=canvas;
    const data=new Uint8Array(width*height*4);
    gl.readPixels(0,0,width,height,gl.RGBA,gl.UNSIGNED_BYTE,data);
    if (!data.length || gl.getError()) throw Error("Cannot read editor framebuffer");
    return {canvas,width,height,words:new Uint32Array(data.buffer)};
  };true`);
  const classic=()=>run('document.documentElement.classList.contains("classic")');
  for (const lang of ["en","fr-CA"]) {
    await run('gameLocale.select('+JSON.stringify(lang)+')');
    await until('document.documentElement.lang==='+JSON.stringify(lang));
    await frames();
    for(const light of [false,true]) {
      const label=[...size,lang,light?"light":"dark"].join("-");
      if(await classic()!==light) {
        await stillImage();
        const before=await pixels(), view=await pose();
        await run('window.themeStart=themeFrame();true');
        await run('el("theme-switch").click()');
        await frames();
        assert.equal(await classic(),light);
        assert.equal(await pixels(),before,"Theme changed the WebGL image");
        await run('new Promise(resolve=>setTimeout(()=>resolve(true),350))');
        await check(`(()=>{
          const a=themeStart,b=themeFrame();
          delete window.themeStart;
          return a.canvas===b.canvas && a.width===b.width && a.height===b.height &&
            b.words.every((value,i)=>value===a.words[i]);
        })()`);
        assert.equal(await pixels(),before,"Theme changed the settled WebGL image");
        assert.deepEqual(await pose(),view);
        await stillImage();
        assert.deepEqual(await pose(),view);
      }
      assert.equal(await run('getComputedStyle(el("structure-editor")).colorScheme'),light ? "light" : "dark");
      await check('state().dirty && field("lighting").value==="gallery" && choice()==="ribbon"');
      await scan(label+"-selection",".se-select-group summary");
      await scan(label+"-transform",".se-transform summary");
      await scan(label+"-views","#structure-editor .sv-gallery");
      await scan(label+"-styles","#structure-editor .sv-slot");
      await scan(label+"-lighting","#structure-editor .sv-angle");
      await scan(label+"-recovery",".se-recovery summary");
      await traverse(label);
      await scan(label+"-history","#structure-editor .se-timeline");
      await run('one(".se-history").open=false;reveal(one("#structure-editor .sv-turn select"));true');
      await until('one("#structure-editor .sv-render:enabled")');
      await scan(label+"-record","#structure-editor .sv-render");
      await scan(label+"-export","#structure-editor .sv-inspect");
      const beforePreview=await pose();
      for(const pinned of [false,true]){
        await run('reveal(one("#structure-editor .sv-inspect")).click()');
        await until('one(".sv-proof:modal .sv-file:not([hidden])")');
        await check('document.activeElement.classList.contains("sv-dismiss")');
        assert.equal(await run('!!one(".sv-proof input[type=range]")'),pinned);
        await scan(label+(pinned?"-comparison":"-png"));
        await run('one(".sv-proof [data-tool=pin]").click()');
        for (const type of ["keyDown","keyUp"])
          await call("Input.dispatchKeyEvent",{type,key:"Escape",code:"Escape",windowsVirtualKeyCode:27});
        await until('!one(".sv-proof") && state().dirty');
        assert.deepEqual(await pose(),beforePreview);
      }
      await run('action("close")');
      await until('one(".se-question:modal")');
      await check('document.activeElement.value==="cancel"');
      await scan(label+"-question");
      await run('one(".se-question button[value=cancel]").click()');
      await until('!one(".se-question") && state().dirty');
    }
  }
  await run('action("undo");action("close")');
  await until('!el("structure-editor")');
  console.log(JSON.stringify({stops,issues}));
  assert.deepEqual(issues,[],"Unreachable editor controls");
  audit.finish();

  // Browsers still deliver resize and theme events to collapsed previews.
  // The bundled renderer used to submit an incomplete framebuffer here.
  await go(standalone);
  await until('el("atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")');
  await run('window.sampleStage=el("atom-complex");window.initialStageCSS=sampleStage.style.cssText;sampleStage.scrollIntoView({block:"center"})');
  await frames();
  await run('window.sampleCanvas=sampleStage.querySelector("canvas");window.sampleViewer=sampleCanvas._3dmol_viewer;true');
  await run('sampleViewer.resize();sampleViewer.show();true');
  const stage=()=>run('({image:stats(sampleCanvas),camera:sampleViewer.getView().slice()})');
  const first=await stage();
  assert.ok(first.image.color>10 && first.image.width>40 && first.image.height>40,JSON.stringify(first));
  for(const dimension of ["height","width","both"]) {
    await run('sampleStage.style.cssText+='+JSON.stringify(dimension==="both" ? ";display:none!important;" :
      ";border:0!important;"+dimension+":0!important;min-"+dimension+":0!important;max-"+dimension+":0!important;overflow:hidden!important;")+
      ';sampleViewer.resize();sampleViewer.show();true');
    await frames();
    await check("!sampleStage.offsetWidth || !sampleStage.offsetHeight");
    await check("sampleViewer.getRenderer().getContext().getError()===0");
    await run('sampleStage.style.cssText=window.initialStageCSS;true');
    await frames();
    await until("sampleStage.offsetWidth && sampleStage.offsetHeight");
    await run('sampleViewer.resize();sampleViewer.show();true');
    assert.deepEqual(await stage(),first,"Preview changed across zero "+dimension);
  }
  console.log("Returned frame, camera and graphics context passed all three collapsed preview cases.");
}
