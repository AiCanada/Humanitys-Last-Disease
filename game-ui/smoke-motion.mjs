import assert from "node:assert/strict";

// Test a synthetic disconnected cloud. The first pointer move prepares
// the selection. Subsequent frames must keep real positions and the
// working copy in sync until release or cancel.
export async function motionAudit({run,check,frames,mouse,until,openPoints,resize,call}) {
  await resize(1440,900);
  await run('openViewer("structures")');
  await openPoints(false);
  await run('el("scene-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await run('view("ball");change(edit("scope"),"chain");change(edit("index"),0);action("move");action("fit")');
  await check('one(".se-readout").textContent.includes("8,192 selected")');
  await frames();
  await run(`window.preMotion=StructureCanvas.prototype.startMotion;
    StructureCanvas.prototype.startMotion=function(drag) {
      window.motionCanvas=this;
      return preMotion.call(this,drag);
    };
    window.drawProbe=(active)=>{
      const c=motionCanvas,g=c.editor.graph,m=c.moving;
      const model=active?m:c.model;
      const points=active?c.dynamic:c.rendered;
      const obj=model?.renderedMolObj, matrix=obj?.matrix?.elements;
      if (!matrix) throw Error("Missing scene transform");
      let max=0;
      for (let i=0; i<points.length; i++) {
        const a=points[i], expected=g.atoms.get(a.editId).p;
        for(let k=0;k<3;k++) {
          const diff=matrix[k]*a.x+matrix[k+4]*a.y+matrix[k+8]*a.z+matrix[k+12]-expected[k];
          max=Math.max(max,Math.abs(diff));
        }
      }
      return {max,size:points.length,visible:snapshot().bright,active:!!c.drag,dirty:g.dirty};
    };
    window.positions=()=>Array.from(motionCanvas.editor.graph.atoms.values()).map(a=>a.p);
    true`);
  const group=async(mode,cancel=false,prior=false)=>{
    await run('action("'+mode+'");action("fit")');
    await frames();
    const angle=await run('current()._3dmol_viewer.getView().slice()');
    const from=await run('point(handle())');
    const width=await run("current().width");
    const next=i=>[from[0]+i,from[1]+15*Math.sin(i/8)];
    await mouse("mousePressed",from);
    await mouse("mouseMoved",next(6));
    await frames();
    await check('current().width<=current().clientWidth+1 && !!motionCanvas.drag?.moved');
    const original=await run("motionCanvas.drag.atoms.map(a=>a.p)");
    const first=await run("drawProbe(true)");
    assert.equal(first.size,8192);
    assert.equal(first.dirty,prior);
    await run(`window.preUndo=motionCanvas.editor.graph.undo.slice();
      window.preRedo=motionCanvas.editor.graph.redo.slice();
      window.preSelection=Array.from(motionCanvas.editor.graph.selected);true`);
    assert.ok(first.max<1e-4 && first.visible>100,JSON.stringify(first));
    await run(`window.times=[];
      window.ticking=true;
      window.rawGL=current()._3dmol_viewer.getRenderer().getContext();
      window.beforeUpload=rawGL.bufferData;
      window.uploads={calls:0,bytes:0};
      rawGL.bufferData=function(...args){
        uploads.calls++;
        uploads.bytes+=args[1]?.byteLength||0;
        return beforeUpload.apply(this,args);
      };
      requestAnimationFrame(function record(t){if(ticking){times.push(t);requestAnimationFrame(record)}});
      true`);
    const count=cancel?8:42;
    for(let i=1;i<=count;i++) await mouse("mouseMoved",next(6+i));
    await frames();
    const {times,uploads}=await run('window.ticking=false;rawGL.bufferData=beforeUpload;({times,uploads})');
    const last=await run("drawProbe(true)");
    const ms=times.slice(1).map((t,i)=>t-times[i]).sort((a,b)=>a-b);
    const result={mode,cancel,frames:ms.length,median:+ms[Math.floor(ms.length/2)].toFixed(2),
      p95:+ms[Math.floor(ms.length*.95)].toFixed(2),uploads,...last};
    console.log(JSON.stringify(result));
    assert.deepEqual(uploads,{calls:0,bytes:0},"The geometry must stay resident after the first move");
    assert.ok(ms.length>1 && last.max<1e-4 && last.visible>100 && last.active,JSON.stringify(last));
    const beforeUp=await run("positions()");
    assert.notDeepEqual(beforeUp[0],original[0]);
    if (cancel==="pointercancel") {
      await run(`motionCanvas.root.dispatchEvent(new PointerEvent("pointercancel",{
        pointerId:motionCanvas.drag.pointer,pointerType:"mouse",bubbles:true
      }))`);
      await check("!motionCanvas.drag");
    } else if (cancel==="lostpointercapture") {
      await check("motionCanvas.root.hasPointerCapture(motionCanvas.drag.pointer)");
      await run("motionCanvas.root.releasePointerCapture(motionCanvas.drag.pointer)");
      await mouse("mouseMoved",next(6+count+1));
      await until("!motionCanvas.drag");
    } else if (cancel==="webglcontextlost") {
      await run('window.priorCanvas=current();rawGL.getExtension("WEBGL_lose_context").loseContext();true');
      await until('current() && current()!==priorCanvas && current()._3dmol_viewer && !current()._3dmol_viewer.getRenderer().isLost()');
      await frames();
      await check("!motionCanvas.drag");
    } else if (cancel==="background") {
      const {targetId}=await call("Target.createTarget",{url:"about:blank",background:false});
      try {
        await call("Target.activateTarget",{targetId});
        await until("document.hidden");
      } finally {
        await call("Target.closeTarget",{targetId});
        await call("Page.bringToFront");
      }
      await until("!document.hidden");
      await check("!motionCanvas.drag");
    } else if (cancel) await run("motionCanvas.cancel()");
    await mouse("mouseReleased",next(6+count),0);
    await frames();
    const end=await run("drawProbe(false)");
    assert.ok(end.max<1e-4 && !end.active && end.dirty===(prior || !cancel) && end.visible>100,JSON.stringify(end));
    assert.equal(await run("current().width"),width);
    assert.deepEqual(await run("current()._3dmol_viewer.getView()"),angle);
    if(!cancel){
      assert.deepEqual(await run("positions()"),beforeUp);
      await run('action("undo")');
      assert.deepEqual(await run("positions()"),original);
      await run('action("redo")');
      assert.deepEqual(await run("positions()"),beforeUp);
      await run('action("undo")');
    } else {
      await check(`[[preUndo,motionCanvas.editor.graph.undo],[preRedo,motionCanvas.editor.graph.redo],
        [preSelection,Array.from(motionCanvas.editor.graph.selected)]].every(([a,b])=>
          a.length===b.length && a.every((v,i)=>v===b[i]))`);
    }
    assert.deepEqual(await run("positions()"),original);
    await check('state().dirty==='+prior+' && !current()._3dmol_viewer.getRenderer().getContext().getError()');
  };
  await group("move");
  await group("rotate");
  await group("move",true);
  await group("rotate",true);
  await group("move","pointercancel");
  await group("rotate","lostpointercapture");
  const before=await run("positions()");
  await run('action("redo")');
  await check('state().dirty && motionCanvas.editor.graph.undo.length===1');
  await group("move","webglcontextlost",true);
  await group("rotate","background",true);
  await run('action("undo")');
  await check("!state().dirty");
  assert.deepEqual(await run("positions()"),before);
  await run('StructureCanvas.prototype.startMotion=preMotion;action("close");true');
  console.log("Group translation, rotation, cancellation and exact undo and redo passed.");
}
