// Inspect actual pixels and DOM controls in smoke-views.mjs --materials.
// Use normal browser inputs for light positioning and the deployed PNG path.
import assert from "node:assert/strict";
import {writeFile} from "node:fs/promises";

function palette() {
  const source=current(),canvas=document.createElement("canvas");
  canvas.width=source.width;
  canvas.height=source.height;
  const g=canvas.getContext("2d");
  g.drawImage(source,0,0);
  const data=g.getImageData(0,0,canvas.width,canvas.height).data;
  let total=0,exact=0,light=0;
  for(let i=0;i<data.length;i+=4) {
    if(data[i+3]!==255)continue;
    total++;
    const [r,g,b]=[data[i],data[i+1],data[i+2]];
    if(Math.max(Math.abs(r-57),Math.abs(g-167),Math.abs(b-204))<=1)exact++;
    light+=.2126*r+.7152*g+.0722*b;
  }
  return {total,exact,luminance:light/total};
}

function controlsInView(){
  const root=area();
  const lamp=reveal(root.querySelector(".sv-lamp"));
  lamp.scrollIntoView({block:"center",inline:"nearest",behavior:"instant"});
  const frame=lamp.getBoundingClientRect(), container=root.getBoundingClientRect();
  return {x:frame.left+frame.width/2,y:frame.top+frame.height/2,size:frame.width,
    hit:document.elementFromPoint(...point(lamp))===lamp,
    front:document.elementFromPoint(...point(lamp))?.className,
    outside:[lamp,...root.querySelectorAll(".sv-direct input,.sv-direct output,.sv-direct label")]
      .filter(n=>n.getClientRects().length && (n.getBoundingClientRect().right>container.right+1 ||
        n.getBoundingClientRect().left<container.left-1 || n.scrollWidth>n.clientWidth+2))
      .map(n=>n.dataset.view || n.textContent)};
}

export async function materialAudit({run,until,frames,render,styles,check,resize,call,mouse,png,proof,standalone,go}){
  const set=async (k,v)=>{
    await run('configure('+JSON.stringify(k)+','+JSON.stringify(v)+')');
    await frames();
  };
  const camera=()=>run('current()._3dmol_viewer.getView().slice()');
  const read=()=>run("("+palette+")()");
  const snapshot=()=>run("snapshot()");
  await run('openViewer("viewer")');
  await until('el("tab-viewer").ariaSelected==="true"');
  await frames();
  await render("space");
  await set("lighting","gallery");
  await check('field("material").value==="ceramic" && field("roughness").valueAsNumber===28');
  await set("color","solid");
  await set("tint","#39a7cc");
  await set("smooth",false);
  await set("material","unlit");
  await check('area().querySelector(".sv-direct").hidden && field("occlusion").parentElement.hidden');
  for(const style of ["space","ball","stick","surface","ribbon"]){
    await render(style);
    const {total,exact}=await read();
    assert.ok(total>5000 && exact/total>.99,style+" "+JSON.stringify({total,exact}));
    console.log("Unlit",style,exact+"/"+total,"opaque pixels match the swatch within one channel step.");
  }
  await render("space");
  await set("material","ceramic");
  const original=await camera();
  const brightness=[];
  for(const value of [-12,0,12]){
    await set("exposure",value);
    brightness.push((await read()).luminance);
  }
  assert.ok(brightness[1]-brightness[0]>10 && brightness[2]-brightness[1]>10);
  await check('field("exposure").getAttribute("aria-valuetext")==="+1.2 EV"');
  await set("exposure",0);
  const finishes=new Set();
  for(const value of [12,30,60,100]){
    await set("roughness",value);
    finishes.add((await snapshot()).hash);
  }
  assert.equal(finishes.size,4);
  const lamp=async()=>{
    await run("("+controlsInView+")()");
    await frames();
    const info=await run("("+controlsInView+")()");
    assert.deepEqual(info.outside,[],JSON.stringify(info));
    assert.ok(info.hit && info.size>=70,JSON.stringify(info));
    return info;
  };
  const dragLight=async touch=>{
    const {x,y,size}=await lamp();
    const from=[x,y],to=[x+.31*size,y-.31*size];
    await run('window.lightLog=[];for(const name of ["pointerdown","pointermove","pointerup","pointercancel"]) {'+
      'document.addEventListener(name,e=>{const b=area().querySelector(".sv-lamp").getBoundingClientRect();'+
      'lightLog.push([name,e.pointerType,e.target.className,e.clientX,e.clientY,b.x,b.y])},{capture:true,once:true})}');
    if (touch) {
      const send=(type,at)=>call("Input.dispatchTouchEvent",{type,touchPoints:at?[{x:at[0],y:at[1]}]:[]});
      await send("touchStart",from);
      await send("touchMove",to);
      await send("touchEnd");
    } else {
      await mouse("mousePressed",from);
      await mouse("mouseMoved",to);
      await mouse("mouseReleased",to,0);
    }
    await frames();
    const input=await run('({az:field("azimuth").valueAsNumber,tilt:field("tilt").valueAsNumber,'+
      'size:[innerWidth,innerHeight],events:lightLog})');
    assert.ok(Math.abs(input.az-45)<=2 && input.tilt>=86,JSON.stringify({input,from,to}));
    await check('field("lighting").value==="custom"');
  };
  await dragLight(false);
  await run('field("tilt").focus()');
  for(const type of ["keyDown","keyUp"])await call("Input.dispatchKeyEvent",{type,key:"Home",code:"Home",windowsVirtualKeyCode:36});
  await frames();
  await check('field("tilt").valueAsNumber===0 && field("tilt").getAttribute("aria-valuetext")==="0°"');
  assert.deepEqual(await camera(),original);
  console.log("Lamp mouse and keyboard, roughness and exposure passed. Mean luma",brightness.map(x=>x.toFixed(1)));
  await set("lighting","gallery");
  await set("color","element");
  await run('el("viewer-edit-structure").click()');
  await until('state().editor==="editing" && handle()');
  await check('field("lighting").value==="gallery" && field("material").value==="ceramic"');
  const expected=await run('coords()');
  await run('configure("smooth",false);action("clear")');
  const materials=["classic","satin","ceramic","metal","unlit"];
  let checked=0;
  for(const projection of ["perspective","orthographic"]){
    await set("projection",projection);
    for(const style of styles){
      await render(style);
      const before=await camera(), hashes=new Set();
      for(const material of materials){
        await set("material",material);
        const snap=await snapshot();
        assert.ok(snap.bright>60 && snap.color>10,style+" "+material+" "+JSON.stringify(snap));
        assert.deepEqual(await camera(),before,style+" changed camera");
        hashes.add(snap.hash);
        await check('!state().dirty && current()===initialCanvas && one(".se-steps").textContent==="Undo 0  ·  Redo 0"');
        checked++;
        if(proof && projection==="perspective" && ["space","ribbon","glass","mesh"].includes(style)) {
          const data=await run('current().toDataURL("image/png").split(",")[1]');
          await writeFile(proof.replace(/\.png$/i,"")+"."+style+"-"+material+".png",Buffer.from(data,"base64"),{flag:"wx"});
        }
      }
      assert.equal(hashes.size,materials.length,projection+" "+style);
    }
    console.log(projection,styles.length+" views × "+materials.length+" distinct finishes passed.");
  }
  assert.equal(checked,160);
  await set("lighting","gallery");
  await render("ribbon");
  await run('change(edit("index"),0);configure("smooth",true)');
  assert.deepEqual(await run('coords()'),expected);
  await png("2048",true,false,".porcelain");
  await set("material","metal");
  await png("4096",true,false,".metal");
  await set("lighting","studio");
  await check('field("material").value==="classic" && field("exposure").valueAsNumber===0');
  await run('action("language")');
  await until('document.documentElement.lang==="fr-CA"');
  await set("lighting","gallery");
  await check('field("material").selectedOptions[0].textContent==="Porcelaine" && field("roughness").labels[0].textContent==="Rugosité"');
  await call("Emulation.setTouchEmulationEnabled",{enabled:true,maxTouchPoints:5});
  for(const [width,height] of [[344,882],[768,936],[882,344],[936,768],[320,640]]){
    await resize(width,height);
    await set("lighting","gallery");
    await dragLight(true);
    await check('!state().dirty && field("material").value==="ceramic"');
    assert.deepEqual(await run("coords()"),expected);
  }
  await call("Emulation.setTouchEmulationEnabled",{enabled:false});
  await resize(1366,820);
  await run('action("language")');
  await until('document.documentElement.lang==="en"');
  await run('action("close")');
  console.log("French controls and real touch input passed at five sizes.");
  await go(standalone);
  await until('el("atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")');
  await run('el("atom-complex").closest("figure").querySelector(".atom-edit-structure").click()');
  await until('one("dialog#structure-editor[open] .se-gl canvas")');
  await render("ball");
  await set("lighting","gallery");
  const before=await camera();
  await dragLight(false);
  await check('field("material").value==="ceramic" && !state().dirty');
  assert.deepEqual(await camera(),before);
  await run('action("close")');
  console.log("Standalone Results, material control, camera and two PNG downloads passed.");
}
