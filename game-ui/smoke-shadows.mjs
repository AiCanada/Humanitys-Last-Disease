// On a disposable canvas, compare actual WebGL depths against the two
// intersections of the camera ray with the mathematical sphere. Exercise
// the real lamp with simple receivers and occluders independent of the app.
import assert from "node:assert/strict";

function geometryTest() {
  const stage=document.createElement("div");
  stage.style.cssText="position:fixed;z-index:100;left:0;top:0;width:430px;height:336px";
  document.body.append(stage);
  const v=StructureLighting.createViewer($3Dmol,stage,{backgroundAlpha:0,disableFog:true});
  const lighting=new StructureLighting(v);
  const r=v.getRenderer(), gl=r.getContext();
  const state=new StructureView.ViewState();
  state.update("lighting","softbox");
  Object.assign(state,{occlusion:0,contact:0,smooth:false,cast:0});
  const w=gl.drawingBufferWidth,h=gl.drawingBufferHeight;
  const n=w*h;
  // Encode the depth texture into an RGBA8 target to read on WebGL 2.
  const program=gl.createProgram();
  function compile(type,code) {
    const shader=gl.createShader(type);
    gl.shaderSource(shader,"#version 300 es\n"+code);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(shader));
    gl.attachShader(program,shader);
    gl.deleteShader(shader);
  }
  compile(gl.VERTEX_SHADER,`void main() {
    vec2 p=vec2(gl_VertexID==1 ? 3.0 : -1.0,gl_VertexID==2 ? 3.0 : -1.0);
    gl_Position=vec4(p,0.0,1.0);
  }`);
  compile(gl.FRAGMENT_SHADER,`precision highp float;
    precision highp int;
    uniform highp sampler2D depthImage;
    out vec4 result;
    void main() {
      uint x=uint(texelFetch(depthImage,ivec2(gl_FragCoord.xy),0).r*16777215.0);
      result=vec4(float(x>>16),float((x>>8)&255u),float(x&255u),255.0)/255.0;
    }`);
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
  const target=gl.createFramebuffer(),image=gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D,image);
  gl.texStorage2D(gl.TEXTURE_2D,1,gl.RGBA8,w,h);
  gl.bindFramebuffer(gl.FRAMEBUFFER,target);
  gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,image,0);
  gl.bindFramebuffer(gl.FRAMEBUFFER,null);
  function pixels(depth) {
    const previous=gl.getParameter(gl.CURRENT_PROGRAM);
    const data=new Uint8Array(n*4);
    if(depth) {
      gl.bindFramebuffer(gl.FRAMEBUFFER,target);
      gl.useProgram(program);
      gl.activeTexture(gl.TEXTURE0);
      gl.bindTexture(gl.TEXTURE_2D,r._depthTexture);
      gl.uniform1i(gl.getUniformLocation(program,"depthImage"),0);
      gl.drawArrays(gl.TRIANGLES,0,3);
      gl.useProgram(previous);
    } else gl.bindFramebuffer(gl.FRAMEBUFFER,r._fb);
    gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,data);
    gl.bindFramebuffer(gl.FRAMEBUFFER,null);
    if (gl.getError()!==gl.NO_ERROR) throw Error("Depth or color readback failed");
    return data;
  }
  function camera(projection,d) {
    v.setCameraParameters({orthographic:projection==="orthographic",fov:36});
    const z=v.getView()[3]+v.getPerceivedDistance()-d;
    v.setView([0,0,0,z,0,0,0,1]);
    v.setSlab(-12,12);
    v.render();
  }
  const model=v.addModel();
  const blocker=v.addModel();
  function spheres(points,radius) {
    model.removeAtoms(model.selectedAtoms({}));
    model.addAtoms(points.map(([x,y,z],i)=>({elem:"C",serial:i+1,bonds:[],bondOrder:[],x,y,z})));
    model.setStyle({},{sphere:{color:0xdac784,radius}});
    lighting.bounds=StructureLighting.lampBounds(model.selectedAtoms({}));
    v.render();
  }
  const compare=[];
  lighting.update(state);
  for(const projection of ["perspective","orthographic"]) for(const distance of [14,32]) {
    const ortho=projection==="orthographic";
    camera(projection,distance);
    const p=v.camera.projectionMatrix.elements;
    const scale=ortho ? 1 : distance;
    for(const [fx,fy,span] of [[0,0,.195],[.77,.68,.195],[-.76,-.63,.195],[.4,.22,.51]]) {
      const radius=span*scale/p[5];
      const x=fx*scale/p[0],y=fy*scale/p[5];
      spheres([[x,y,0]],radius);
      const image=pixels(true);
      const object=v.scene.__webglObjects.find(i=>i.render&&i.opaque);
      const m=object.object._modelViewMatrix.elements;
      const center=[0,1,2].map(i=>m[i]*x+m[i+4]*y+m[12+i]);
      let covered=0,missed=0,extra=0,max=0,total=0;
      for(let row=0;row<h;row++) for(let col=0;col<w;col++) {
        const ux=(2*(col+.5)/w-1)/p[0], uy=(2*(row+.5)/h-1)/p[5];
        const dx=ortho ? 0 : ux, dy=ortho ? 0 : uy;
        const a=dx*dx+dy*dy+1;
        const ox=(ortho ? ux : 0)-center[0],oy=(ortho ? uy : 0)-center[1],oz=-center[2];
        const b=dx*ox+dy*oy-oz, c=ox*ox+oy*oy+oz*oz-radius*radius;
        const delta=b*b-a*c;
        const index=4*(row*w+col);
        const z=(65536*image[index]+256*image[index+1]+image[index+2])/16777215;
        if (delta<=0) { if(z<1) extra++; continue; }
        if (z===1) { missed++; continue; }
        const surface=(b+Math.sqrt(delta))/a;
        const ndc=2*z-1;
        const real=(p[14]-ndc*p[15])/(ndc*p[11]-p[10]);
        const error=Math.abs(real-surface)/radius;
        max=Math.max(max,error);
        total+=error;
        covered++;
      }
      compare.push({projection,distance,fx,fy,span,covered,missed,extra,max,average:total/covered});
    }
  }

  // Intersect a rounded cylinder as the union of its straight side and
  // two spheres. Casting in double precision also covers end-on views
  // with no side intersection, where a billboard can collapse to a line.
  const rods=[];
  for (const projection of ["perspective","orthographic"]) {
    const ortho=projection==="orthographic";
    const d=17;
    camera(projection,d);
    const proj=v.camera.projectionMatrix.elements;
    const scale=(ortho?1:d)/proj[5];
    const tests=[
      [[-.7,0,0],[.7,0,0],.08],
      [[-.25,.65,-.5],[.56,-.27,.48],.13],
      [[0,0,-.52],[0,0,.5],.12],
      [[0,0,.5],[0,0,-.52],.12],
      [[.04,.01,-.5],[.04,.01,.5],.1],
      [[.5,.1,-.12],[.5,.1,.3],.1],
      [[.12,.15,-.37],[-.08,-.1,.21],.19],
      [[-.83,.52,0],[-.76,-.38,0],.22],
      [[-.75,-.64,.16],[.74,.58,-.25],.018],
      [[-.53,-.53,.54],[.41,.5,.24],.07,0xff0000],
      [[0,0,-.17],[.00000001,0,.48],.13],
      [[0,.00003,.28],[0,-.00003,-.41],.14],
      [[.33,-.27,.43],[.331,-.271,-.25],.08],
      [[.13,.24,.6],[-.12,-.25,-.6],.13],
      [[-.34,-.61,0],[.26,.4,0],.32],
      [[-.44,.4,.37],[-.44,.4,.37],.1],
    ];
    for(const [id,[a,b,f,color=0xdac784]] of tests.entries()) {
      const radius=f*scale;
      model.removeAtoms(model.selectedAtoms({}));
      model.addAtoms([a,b].map(([x,y,z],i)=>({elem:"C",serial:i+1,bonds:[1-i],bondOrder:[1],x:x*scale,y:y*scale,z:z*scale})));
      model.setStyle({},{stick:{radius,color}});
      v.render();
      const image=pixels(true);
      const objects=v.scene.__webglObjects.filter(i=>i.render && i.opaque);
      const m=objects[0].object._modelViewMatrix.elements;
      const cameraPoint=([x,y,z])=>[0,1,2].map(i=>(m[i]*x+m[i+4]*y+m[i+8]*z)*scale+m[12+i]);
      const [ax,ay,az]=cameraPoint(a),[bx,by,bz]=cameraPoint(b);
      const length=Math.hypot(bx-ax,by-ay,bz-az);
      const den=length||1, sx=(bx-ax)/den, sy=(by-ay)/den, sz=(bz-az)/den;
      let covered=0,missed=0,extra=0,max=0,total=0;
      for(let row=0;row<h;row++) for(let col=0;col<w;col++) {
        const u=(2*(col+.5)/w-1)/proj[0],t=(2*(row+.5)/h-1)/proj[5];
        const dx=ortho ? 0 : u, dy=ortho ? 0 : t, ox=ortho ? u : 0, oy=ortho ? t : 0;
        const dl=dx*dx+dy*dy+1, along=dx*sx+dy*sy-sz;
        const ux=ax-ox,uy=ay-oy,vx=bx-ox,vy=by-oy;
        const k=ux*sx+uy*sy+az*sz;
        const A=dl-along*along;
        const ab=ux*dx+uy*dy-az,bb=vx*dx+vy*dy-bz;
        const ac=ux*ux+uy*uy+az*az-radius*radius,bc=vx*vx+vy*vy+bz*bz-radius*radius;
        const B=ab-k*along,C=ac-k*k;
        let near=Infinity;
        if (ab*ab>dl*ac) near=(ab-Math.sqrt(ab*ab-dl*ac))/dl;
        if (bb*bb>dl*bc) near=Math.min(near,(bb-Math.sqrt(bb*bb-dl*bc))/dl);
        if (A>1e-14 && B*B>A*C) {
          const hit=(B-Math.sqrt(B*B-A*C))/A;
          const s=hit*along-k;
          if (s>=0 && s<=length) near=Math.min(near,hit);
        }
        const index=4*(row*w+col);
        const z=(65536*image[index]+256*image[index+1]+image[index+2])/16777215;
        if (!Number.isFinite(near)) { if(z<1) extra++; continue; }
        if (z===1) { missed++; continue; }
        const ndc=2*z-1;
        const real=(proj[14]-ndc*proj[15])/(ndc*proj[11]-proj[10]);
        const error=Math.abs(real+near)/radius;
        max=Math.max(max,error);
        total+=error;
        covered++;
      }
      rods.push({projection,id,covered,missed,extra,max,average:total/covered,materials:objects.map(o=>o.opaque.shaderID)});
    }
  }
  gl.deleteFramebuffer(target);
  gl.deleteTexture(image);
  gl.deleteProgram(program);
  // A raised opaque sphere is wholly beyond the right or left edge of
  // the image. Its shadow should still land in the middle of the receiver.
  // A screen-only effect cannot distinguish it from an empty background.
  const cast=[];
  const tilt=70, z=5, shift=z*Math.tan(tilt*Math.PI/180);
  const points=[[shift,0,z]];
  spheres(points,.94);
  const receiver=v.addShape({});
  const vertexArr=[[-20,-20],[20,-20],[20,20],[-20,20]].map(([x,y])=>({x,y,z:0}));
  receiver.addCustom({vertexArr,normalArr:vertexArr.map(()=>({x:0,y:0,z:1})),faceArr:[0,1,2,0,2,3],
    colorArr:vertexArr.map(()=>$3Dmol.CC.color(0xe1cd94))});
  receiver.color=undefined;
  lighting.bounds=StructureLighting.lampBounds([...model.selectedAtoms({}),...vertexArr]);
  Object.assign(state,{tilt,fill:20,rim:0,gloss:0,key:139});
  v.setViewStyle({style:"ambientOcclusion",strength:1});
  const draw=(angle,strength,softness)=>{
    Object.assign(state,{azimuth:angle,cast:strength,softness});
    lighting.update(state);
    v.render();
    return pixels(false);
  };
  const diff=(a,b)=>{
    let total=0,alpha=0,changed=0;
    for(let i=0;i<a.length;i+=4) {
      if (a[i+3]!==b[i+3]) alpha++;
      const d=Math.abs(a[i+1]-b[i+1]);
      if(d>0) changed++;
      total+=d;
    }
    return {total,alpha,changed};
  };
  for(const projection of ["perspective","orthographic"]) for(const flipped of [false,true]) {
    camera(projection,17);
    v.setView([0,0,0,v.getView()[3],...(flipped?[0,0,1,0]:[0,0,0,1])]);
    v.setCameraParameters({orthographic:projection==="orthographic",fov:23});
    v.render();
    const view=v.getView().slice();
    const dir=flipped ? 180 : 0;
    const base=draw(dir,0,0),hard=draw(dir,100,0),soft=draw(dir,100,100);
    const other=draw(180-dir,100,40),otherBase=draw(180-dir,0,40);
    const repeat=draw(dir,100,0);
    const j=4*(Math.floor(h/2)*w+Math.floor(w/2))+1;
    const full=diff(base,hard);
    let xmin=w,ymin=h,xmax=0,ymax=0;
    for(let i=0;i<n;i++) if(base[i*4+1]-hard[i*4+1]>4) {
      xmin=Math.min(xmin,i%w);xmax=Math.max(xmax,i%w);
      ymin=Math.min(ymin,Math.floor(i/w)); ymax=Math.max(ymax,Math.floor(i/w));
    }
    cast.push({projection,flipped,full,center:base[j]-hard[j],soft:diff(hard,soft),redraw:diff(hard,repeat),
      away:diff(other,otherBase),box:[xmin,ymin,xmax,ymax],stable:view.every((a,i)=>a===v.getView()[i])});
  }
  // Contact and ambient occlusion read the camera depth buffer. An
  // off-screen caster and a caster hidden behind a nearer sphere are
  // absent from that buffer. The projected lamp can still see the hidden
  // caster. Compare each pair against the same scene without that caster.
  function place(caster,cover,radius=.55) {
    model.removeAtoms(model.selectedAtoms({}));
    blocker.removeAtoms(blocker.selectedAtoms({}));
    const add=(target,list,span)=>{
      if (!list) return;
      target.addAtoms(list.map(([x,y,z],i)=>({elem:"C",serial:i+1,bonds:[],bondOrder:[],x,y,z})));
      target.setStyle({},{sphere:{color:0xdac784,radius:span}});
    };
    add(model,caster,radius);
    add(blocker,cover,1.7);
    lighting.bounds=StructureLighting.lampBounds([
      ...model.selectedAtoms({}),...blocker.selectedAtoms({}),...vertexArr]);
  }
  function paint(kind) {
    Object.assign(state,{
      azimuth:0,softness:0,
      cast:kind==="cast"?100:0,
      contact:kind==="contact"?100:0,
      occlusion:kind==="occlusion"?160:0,
    });
    lighting.update(state);
    const shadows=state.cast||state.contact;
    v.setViewStyle({style:(state.occlusion||shadows)?"ambientOcclusion":"",
      strength:state.occlusion/100||(shadows?1:0)});
    v.render();
    return pixels(false);
  }
  camera("perspective",17);
  v.setView([0,0,0,v.getView()[3],0,0,0,1]);
  v.setCameraParameters({orthographic:false,fov:23});
  v.render();
  place(points,null,.94);
  const offContact=paint("contact"), offOcclusion=paint("occlusion");
  place(null,null);
  const screenOff={contact:diff(offContact,paint("contact")),occlusion:diff(offOcclusion,paint("occlusion"))};
  const cover=[[1.2,0,4.2]], hidden=[[1.2,0,1.5]];
  place(null,cover);
  const covered={cast:paint("cast"),contact:paint("contact"),occlusion:paint("occlusion")};
  place(hidden,cover);
  const screenHidden={
    cast:diff(covered.cast,paint("cast")),
    contact:diff(covered.contact,paint("contact")),
    occlusion:diff(covered.occlusion,paint("occlusion")),
  };
  blocker.removeAtoms(blocker.selectedAtoms({}));
  Object.assign(state,{occlusion:0,contact:0,cast:0,softness:0});
  v.setViewStyle({style:"ambientOcclusion",strength:1});
  const original=gl.texStorage2D;
  const normal=draw(180,0,45);
  gl.texStorage2D=()=>{throw Error("Injected allocation failure");};
  let failed;
  try { failed=draw(180,100,45); } finally {gl.texStorage2D=original;}
  const fallback=diff(normal,failed);
  const warning=lighting.lamp.failed;
  const failureCleanup=!lighting.lamp.depth && !lighting.lamp.target;
  const adapter=lighting.adapter;
  stage.remove();
  return {compare,rods,cast,fallback,warning,failureCleanup,adapter,w,h,screenOff,screenHidden};
}

function checkGeometry({compare,rods,cast,fallback,warning,failureCleanup,adapter,w,h,screenOff,screenHidden}) {
  assert.equal(compare.length,16);
  assert.equal(rods.length,32);
  for (const projection of ["perspective","orthographic"]) {
    const scenes=compare.filter(s=>s.projection===projection);
    assert.equal(scenes.length,8);
    for(const row of scenes) {
      const details=JSON.stringify(row);
      assert.ok(row.covered>w*h*.012 && row.missed+row.extra<=2,details);
      assert.ok(Number.isFinite(row.max) && row.max<.001 && row.average<.00001,details);
    }
    const sticks=rods.filter(s=>s.projection===projection);
    assert.equal(sticks.length,16);
    for(const row of sticks) {
      const details=JSON.stringify(row);
      assert.deepEqual(row.materials,["stickimposter"]);
      assert.ok(row.covered>w*h*.002 && row.missed+row.extra<=2,details);
      assert.ok(Number.isFinite(row.max) && row.max<.003 && row.average<.00003,details);
    }
    for (const [label,rows] of [["sphere",scenes],["stick",sticks]]) {
      const total=field=>rows.reduce((n,s)=>n+s[field],0);
      console.log(adapter,projection,label,"depths",{
        compared:total("covered"),missing:total("missed"),extra:total("extra"),
        peakRadiusError:Math.max(...rows.map(s=>s.max)),
      });
    }
  }
  assert.equal(cast.length,4);
  for (const row of cast) {
    const {full,center,soft,redraw,away,box:[l,b,r,t]}=row;
    const info=JSON.stringify(row);
    assert.ok(full.changed>w*h*.02 && center>5 && soft.total>0,info);
    assert.ok(l>0 && r<w-1 && b>0 && t<h-1 && Math.abs(l+r-w)<w*.05 && Math.abs(b+t-h)<h*.05,info);
    assert.ok(row.stable && !full.alpha && !soft.alpha && !redraw.alpha && !away.alpha,info);
    assert.equal(redraw.total,0,info);
    assert.equal(away.total,0,info);
  }
  assert.deepEqual(fallback,{total:0,alpha:0,changed:0});
  assert.ok(warning && failureCleanup);
  for (const [label,row] of [["off-screen contact",screenOff.contact],["off-screen occlusion",screenOff.occlusion],
    ["hidden contact",screenHidden.contact],["hidden occlusion",screenHidden.occlusion]]) {
    assert.deepEqual(row,{total:0,alpha:0,changed:0},label+" "+JSON.stringify(row));
  }
  assert.ok(screenHidden.cast.changed>20 && !screenHidden.cast.alpha,JSON.stringify(screenHidden.cast));
  console.log("Offscreen shadow reached the receiver in both projections and orientations. Allocation failure preserved direct lighting.");
  console.log(adapter,"screen-space contact and occlusion missed the off-screen caster and the caster behind the receiver. Projected pixels changed:",screenHidden.cast.changed);
}

export async function shadowAudit({run,until,frames,render,styles,check,png,interruptDisplay,stillImage,standalone,go,printGrid}) {
  checkGeometry(await run("("+geometryTest+")()"));
  const camera=()=>run("current()._3dmol_viewer.getView().slice()");
  const select=async (key,value)=>{
    await run("configure("+JSON.stringify(key)+","+JSON.stringify(value)+")");
    await frames();
  };
  const strength=()=>run(`(()=>{
    const r=current()._3dmol_viewer.getRenderer(),gl=r.getContext();
    return gl.getUniform(r._AOshader,gl.getUniformLocation(r._AOshader,"lampOptions"))[0];
  })()`);
  const checkLamp=async()=>{
    await select("lighting","softbox");
    await check('!field("cast").parentElement.hidden && !field("softness").parentElement.hidden');
    await check('field("cast").value==="78" && field("softness").value==="56" && field("material").value==="satin"');
    await check('field("lighting").value==="softbox" && area().querySelector(".sv-lamp-error").hidden');
    assert.ok(await strength()>.5,"Active lamp on "+await run("choice()"));
  };
  await run('openViewer("viewer")');
  await until('el("tab-viewer").ariaSelected==="true"');
  await frames();
  await render("space");
  await checkLamp();
  // Only change light settings, leaving material, color, AO and camera fixed.
  await select("smooth",false);
  const initial=await camera();
  await select("softness",0);
  const hash=()=>run("snapshot().hash");
  const hard=await hash();
  await select("softness",100);
  const soft=await hash();
  await select("cast",0);
  const off=await hash();
  await check('field("softness").parentElement.hidden');
  assert.equal(new Set([hard,soft,off]).size,3,"Shadow sliders affect the image separately");
  assert.equal(await strength(),0);
  await select("cast",78);
  assert.equal(await hash(),soft);
  await select("cast",0);
  await select("occlusion",0);
  await select("contact",0);
  await check('!current()._3dmol_viewer.getRenderer()._AOEnabled');
  const plain=await hash();
  await select("cast",78);
  await check('current()._3dmol_viewer.getRenderer()._AOEnabled');
  assert.ok(await strength()>.5);
  assert.notEqual(await hash(),plain);
  await select("material","unlit");
  await check('area().querySelector(".sv-direct").hidden');
  assert.deepEqual(await camera(),initial);
  await checkLamp();
  await select("key",0);
  await check('field("cast").disabled && field("softness").disabled');
  assert.equal(await strength(),0);
  await checkLamp();
  for (const style of styles) {
    if (style==="difference") continue;
    await render(style);
    const skipped=style==="cut";
    await check('field("cast").disabled==='+skipped+' && field("softness").disabled==='+skipped);
    if (skipped) assert.equal(await strength(),0);
    await check('area().querySelector(".sv-lamp-error").hidden && current()._3dmol_viewer.getRenderer().getContext().getError()===0');
  }
  await render("space");
  await interruptDisplay();
  await checkLamp();
  await select("smooth",true);
  await stillImage();
  await png("4096",true,false,".softbox");
  if (await run('!area().querySelector(".sv-fine").hidden')) {
    await select("fine",true);
    await png("2048",false,false,".softbox-print",printGrid);
  }
  await run('el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await render("difference");
  await checkLamp();
  await render("ribbon");
  await select("projection","orthographic");
  await select("smooth",false);
  await interruptDisplay();
  await checkLamp();
  await check('!state().dirty && field("projection").value==="orthographic"');
  await go(standalone);
  await until('el("atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")');
  await run('el("atom-complex").closest("figure").querySelector(".atom-edit-structure").click()');
  await until('one("dialog#structure-editor[open] .se-gl canvas")');
  await render("space");
  await checkLamp();
  await select("cast",0);
  await run(`window.rejectGL=current()._3dmol_viewer.getRenderer().getContext();
    window.storage2D=rejectGL.texStorage2D;
    window.rejectedLights=0;
    rejectGL.texStorage2D=function(...args) {
      if(args[2]===this.DEPTH_COMPONENT24) {
        rejectedLights++;
        throw Error("Refused shadow map");
      }
      return storage2D.apply(this,args);
    }; true`);
  try {
    await select("cast",100);
    await until('!area().querySelector(".sv-lamp-error").hidden');
    await check('field("cast").parentElement.hidden && field("lighting").querySelector("[value=softbox]").disabled');
    await check('rejectedLights===1 && snapshot().bright>100 && !state().dirty && !rejectGL.getError()');
  } finally {
    await run("rejectGL.texStorage2D=storage2D;delete window.storage2D;delete window.rejectGL;true");
  }
  await select("lighting","studio");
  await check('area().querySelector(".sv-lamp-error").hidden');
  await render("ribbon");
  console.log("Softbox controls, view changes, context recovery, PNGs and editor fallback passed.");
}
