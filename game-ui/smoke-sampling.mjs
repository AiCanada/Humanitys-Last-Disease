// Optional --sampling audit for smoke-views.mjs. Uses the same isolated
// renderer and sample as the browser tests. No output images are uploaded.
import assert from 'node:assert/strict';

// Compare actual decoded files with 64 unfiltered, premultiplied renders.
// A regular 8 × 8 reference grid is independent of both export patterns.
async function comparePng(size) {
  const v=current()._3dmol_viewer, r=v.getRenderer(), g=r.getContext();
  const p=v.camera.projectionMatrix.elements, base=p.slice();
  const width=parseFloat(current().style.width), height=parseFloat(current().style.height);
  const w=size, h=size;
  const reference=new Uint16Array(w*h*4), raw=new Uint8Array(reference.length);
  function renderReference() {
    for (let y=0;y<8;y++) for (let x=0;x<8;x++) {
      for (let i=0;i<16;i+=4) {
        p[i]=base[i]+base[i+3]*(x-3.5)/(4*w);
        p[i+1]=base[i+1]+base[i+3]*(y-3.5)/(4*h);
      }
      r.render(v.scene,v.camera);
      g.bindFramebuffer(g.READ_FRAMEBUFFER,r._fb);
      try { g.readPixels(0,0,w,h,g.RGBA,g.UNSIGNED_BYTE,raw); }
      finally { g.bindFramebuffer(g.READ_FRAMEBUFFER,null); }
      for (let i=0;i<raw.length;i++) reference[i]+=raw[i];
    }
    p.set(base);
  }
  async function file(fine) {
    configure("fine",fine);
    const canvas=HTMLCanvasElement.prototype, link=HTMLAnchorElement.prototype;
    const encode=canvas.toBlob, click=link.click;
    let signal;
    const ready=new Promise(resolve=>{signal=resolve;});
    try {
      canvas.toBlob=function(done,...args) {
        return encode.call(this,blob=>{signal(blob);done(blob);},...args);
      };
      link.click=function(){
        if (this.download!=="atomic-view.png") throw Error("Unexpected download");
      };
      const passes=savePng(fine?16:4);
      if (passes.length!==(fine?16:4)) throw Error("Incorrect sample count "+passes.length);
      const blob=await ready;
      if (blob?.type!=="image/png") throw Error("Failed to capture PNG");
      const image=await createImageBitmap(blob);
      try {
        if (image.width!==w || image.height!==h) throw Error("PNG dimensions "+image.width+"x"+image.height);
        const tile=document.createElement("canvas");
        tile.width=w;
        tile.height=h;
        const context=tile.getContext("2d");
        context.drawImage(image,0,0);
        return context.getImageData(0,0,w,h).data;
      } finally { image.close(); }
    } finally {
      canvas.toBlob=encode;
      link.click=click;
    }
  }
  function difference(test) {
    let pixels=0,over32=0,over8=0,sum=0,squared=0,peak=0,alpha=0;
    for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
      const a=4*(w*y+x), b=4*(w*(h-1-y)+x);
      if (!reference[a+3] && !test[b+3]) continue;
      const opacity=test[b+3]/255;
      let delta=0;
      for (let k=0;k<3;k++) delta+=Math.abs(reference[a+k]/64-test[b+k]*opacity)/3;
      pixels++;
      sum+=delta;
      squared+=delta*delta;
      peak=Math.max(peak,delta);
      if (delta>32) over32++;
      if (delta>8) over8++;
      alpha+=Math.abs(reference[a+3]/64-test[b+3]);
    }
    return {pixels,sum,squared,over32,over8,peak,alpha};
  }
  try {
    configure("resolution","screen");
    configure("transparent",true);
    configure("annotations",false);
    configure("smooth",true);
    r.setSize(w/r.devicePixelRatio,h/r.devicePixelRatio);
    v.show();
    if (g.drawingBufferWidth!==w || g.drawingBufferHeight!==h) throw Error("Reference size mismatch");
    renderReference();
    const base4=difference(await file(false)), fine16=difference(await file(true));
    if (g.getError() || p.some((value,i)=>value!==base[i])) throw Error("Graphics state failed to recover");
    return {base4,fine16};
  } finally {
    p.set(base);
    r.setSize(width,height);
    v.show();
  }
}

function summary(results) {
  const total=key=>results.reduce((value,result)=>value+result[key],0);
  const pixels=total("pixels"), mean=n=>+(n/pixels).toFixed(4);
  return {cases:results.length,pixels,meanRgb:mean(total("sum")),rmsPixelError:+Math.sqrt(total("squared")/pixels).toFixed(4),
    meanAlpha:mean(total("alpha")),over32:total("over32"),over8:total("over8"),
    peak:+Math.max(...results.map(r=>r.peak)).toFixed(2)};
}

export async function samplingAudit({run,until,frames,render,styles}) {
  // Use a small enough backing store to make 64 independent GPU reads
  // per view practical. The separate export tests cover 2K and 4K.
  const size=688;
  const all=[];
  const measure=async (projection,style)=>{
    await render(style);
    const {base4,fine16}=await run("("+comparePng.toString()+")("+size+")");
    const info=projection+" "+style;
    assert.ok(base4.pixels>2000 && fine16.pixels>2000,"Blank output "+info);
    assert.ok(fine16.sum/fine16.pixels<base4.sum/base4.pixels,"Mean color error "+info);
    assert.ok(fine16.squared/fine16.pixels<base4.squared/base4.pixels,"Mean squared error "+info);
    console.log(JSON.stringify({projection,style,size,base4:summary([base4]),fine16:summary([fine16])}));
    all.push({base4,fine16});
  };
  for (const projection of ["perspective","orthographic"]) {
    await run('configure("projection","'+projection+'")');
    await frames();
    for (const style of styles) if (style!=="difference") await measure(projection,style);
  }
  const report=section=>console.log(section,JSON.stringify({base4:summary(all.map(x=>x.base4)),
    fine16:summary(all.map(x=>x.fine16))}));
  report("Ordinary views");
  await run('el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await run('action("move");change(edit("atX"),edit("atX").valueAsNumber+2);action("apply")');
  assert.equal(await run('state().dirty'),true);
  for (const projection of ["perspective","orthographic"]) {
    await run('configure("projection","'+projection+'")');
    await frames();
    await measure(projection,"difference");
  }
  await run('action("undo");action("close")');
  assert.equal(all.length,styles.length*2);
  report("All projections and representations");
}
