import assert from "node:assert/strict";

// Compare the presented RGBA channels with the component sums of the
// individual passes before the canvas compositor or PNG encoding.
function auditMean(count) {
  const sampler=window.auditSamples;
  const {renderer,gl}=sampler;
  sampler.cancel();
  const {drawingBufferWidth:w,drawingBufferHeight:h}=gl;
  const sum=new Uint16Array(w*h*4),rgba=new Uint8Array(w*h*4);
  const present=renderer.renderFrameBuffertoScreen;
  const read=target=>{
    const prior=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING);
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER,target);
    gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,rgba);
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER,prior);
  };
  let n=0,wide=false;
  renderer.renderFrameBuffertoScreen=function(){
    if (sampler.pass) {
      read(this._fb);
      for (let i=0;i<sum.length;i++) sum[i]+=rgba[i];
      n++;
      wide=!!sampler.pending?.wide;
    }
    return present.apply(this,arguments);
  };
  let samples;
  try { samples=sampler.capture(count===16,true); }
  finally { renderer.renderFrameBuffertoScreen=present; }
  read(null);
  let visible=0,partial=0,ties=0,max=0,wrong=0,diff=[],alpha=0;
  for (let i=0;i<sum.length;i++) {
    if (i%4===3 && sum[i]) {
      visible++;
      if(sum[i]<n*255)partial++;
    }
    if (sum[i]%n===n/2) ties++;
    const expected=Math.round(sum[i]/n);
    if (rgba[i]===expected)continue;
    const error=Math.abs(rgba[i]-expected);
    if (diff.length<5)diff.push([i,sum[i],rgba[i],expected]);
    max=Math.max(max,error);
    wrong++;
    if(i%4===3)alpha++;
  }
  return {samples,n,w,h,wide,premul:sampler.premultiplied,visible,partial,ties,max,wrong,alpha,diff,error:gl.getError()};
}

function observeResources() {
  const r=current()._3dmol_viewer.getRenderer(), gl=r.getContext();
  const live=new Set();
  const allocate=gl.createBuffer,release=gl.deleteBuffer;
  let allocated=0,deleted=0;
  gl.createBuffer=function(){
    const buffer=allocate.apply(this,arguments);
    if (buffer) { allocated++; live.add(buffer); }
    return buffer;
  };
  gl.deleteBuffer=function(buffer){
    if (live.delete(buffer)) deleted++;
    return release.apply(this,arguments);
  };
  window.bufferCounts=()=>({allocated,deleted,held:live.size,groups:r.info.memory.geometries,
    error:gl.getError(),lost:gl.isContextLost()});
  window.endProbe=()=>{
    gl.createBuffer=allocate;
    gl.deleteBuffer=release;
  };
}

export async function precisionAudit({run,until,resize,render,check,frames,styles,interruptDisplay,stillImage}) {
  await resize(1040,705);
  await run(`window.readUpdate=StructureLighting.prototype.update;
    StructureLighting.prototype.update=function(...args){
      const result=readUpdate.apply(this,args);
      if (this.viewer===current()._3dmol_viewer) window.auditSamples=this.samples;
      return result;
    };
    configure("lighting","gallery");configure("color","order");configure("smooth",false);true`);
  await until("!!window.auditSamples");
  await run("StructureLighting.prototype.update=readUpdate;true");
  for (const style of ["ribbon","ball","glass","mesh","line","space"]) {
    await render(style);
    for(const count of [4,16]) {
      const res=await run("("+auditMean+")("+count+")");
      console.log(JSON.stringify({style,...res}));
      assert.ok(res.wide && res.premul && res.samples===count && res.n===count);
      assert.ok(res.visible>100 && res.partial>50 && res.ties>50);
      assert.equal(res.wrong,0,"Averaging error on "+style+" "+count+"×");
      assert.equal(res.error,0);
    }
  }
  // Losing the optional high-precision buffer must leave ordinary four-tap
  // antialiasing available. Avoid another rejected allocation on each frame.
  await run(`window.tex=window.auditSamples.gl.texStorage2D;
    window.refusals=0;
    auditSamples.gl.texStorage2D=function(...args) {
      if(args[2]===this.RGBA16F){refusals++;throw Error("Unsupported precision");}
      return tex.apply(this,args);
    }; true`);
  try {
    await stillImage();
    await stillImage();
    await check("refusals===1 && !auditSamples.failed && !auditSamples.gl.getError()");
  } finally {
    await run("auditSamples.gl.texStorage2D=tex;delete window.auditSamples;true");
  }
  await run('configure("smooth",false);el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await run('view("space");configure("lighting","studio");true');
  await frames();
  await run("("+observeResources+")()");
  let baseline;
  try {
    for (let i=0;i<8;i++) {
      await run('configure("lighting","softbox")');
      for(const v of styles) await render(v);
      await run('view("space");configure("lighting","studio")');
      await frames();
      const row=await run("bufferCounts()");
      console.log(JSON.stringify({cycle:i+1,...row}));
      assert.ok(row.deleted>0 && row.held>0 && !row.error && !row.lost);
      const counts=[row.held,row.groups];
      if (i===0) baseline=counts;
      else assert.deepEqual(counts,baseline,"Buffer growth after a full cycle");
      await check('!state().dirty && snapshot().bright>100');
    }
    await run('action("close")');
    await frames();
    const last=await run("bufferCounts()");
    assert.ok(!last.error && !last.lost && last.held<=baseline[0]);
  } finally { await run("endProbe()"); }
  await render("ribbon");
  await interruptDisplay();
  console.log("Exact RGBA means, low-memory fallback, eight view cycles and context recovery passed.");
}
