// Use independent PNG readers, checksums and projection math. No live model
// files, DOM or browser codec are needed for these container invariants.
import {test} from "node:test";
import assert from "node:assert/strict";
import {crc32,deflateSync,inflateSync} from "node:zlib";

globalThis.window = globalThis;
await import("./mp4.js");
await import("./structure-export.js");
const {png,Animation,Movie,verifyMovie,orbit} = StructureExport;

const prefix = Buffer.from("89504e470d0a1a0a","hex");
const block = (name,data=Buffer.alloc(0))=>{
  const bytes=Buffer.alloc(data.length+12);
  bytes.writeUInt32BE(data.length,0);
  bytes.write(name,4,"ascii");
  data.copy(bytes,8);
  bytes.writeUInt32BE(crc32(bytes.subarray(4,-4)),bytes.length-4);
  return bytes;
};
const pixels = n=>Buffer.from([0,255-n,32,24,n,255,127,n,255]);
function file(n,density=false) {
  const compressed=deflateSync(pixels(n));
  const header=Buffer.from("00000002000000010806000000","hex");
  return Buffer.concat([prefix,block("IHDR",header),block("sRGB",Buffer.of(0)),
    ...(density?[block("pHYs",Buffer.from("00000ec400000ec401","hex"))]:[]),
    block("IDAT",compressed.subarray(0,4)),block("IDAT",compressed.subarray(4)),block("IEND")]);
}
const canvas = (bytes,type="image/png")=>({width:2,height:1,toBlob(f){f(new Blob([bytes],{type}));}});
async function chunks(blob) {
  assert.equal(blob.type,"image/png");
  const input=Buffer.from(await blob.arrayBuffer());
  assert.deepEqual(input.subarray(0,8),prefix);
  const blocks=[];
  let offset=8;
  while (offset<input.length) {
    const len=input.readUInt32BE(offset);
    const end=offset+12+len;
    const type=input.toString("ascii",offset+4,offset+8);
    assert.equal(crc32(input.subarray(offset+4,end-4)),input.readUInt32BE(end-4),type);
    blocks.push({type,data:input.subarray(offset+8,end-4)});
    offset=end;
  }
  assert.equal(offset,input.length);
  return blocks;
}

test("print density preserves the exact compressed pixels and color intent",async()=>{
  for(const existing of [false,true]){
    const original=file(43,existing), source=canvas(original);
    const standard=await png(source,0);
    assert.deepEqual(Buffer.from(await standard.arrayBuffer()),original);
    for (const ppi of [300,600]) {
      const blocks=await chunks(await png(source,ppi));
      assert.deepEqual(blocks.map(b=>b.type),["IHDR","sRGB","pHYs","IDAT","IDAT","IEND"]);
      const density=blocks[2].data;
      assert.equal(density.length,9);
      assert.equal(density[8],1);
      for(const start of [0,4]) assert.ok(Math.abs(density.readUInt32BE(start)*.0254-ppi)<.013);
      const data=Buffer.concat(blocks.slice(3,5).map(b=>b.data));
      assert.deepEqual(data,deflateSync(pixels(43)));
    }
  }
});

test("an invalid, truncated or corrupt canvas result cannot replace a good file",async()=>{
  const valid=file(0), corrupt=Buffer.from(valid);
  corrupt[corrupt.length-18]^=128;
  for(const bytes of [corrupt,valid.subarray(1),valid.subarray(0,-1),Buffer.alloc(0),
    Buffer.concat([valid,Buffer.of(10)]),Buffer.concat([valid.subarray(0,33),block("IEND")]),
    Buffer.concat([valid.subarray(0,33),block("acTL",Buffer.alloc(8)),valid.subarray(33)])])
    await assert.rejects(png(canvas(bytes),300));
  await assert.rejects(png(canvas(valid,"image/jpeg"),300));
  await assert.rejects(png({...canvas(valid),width:1},300));
  await assert.rejects(png(canvas(valid),-1));
  await assert.rejects(png({toBlob(){throw new Error("lost");}}),/lost/);
});

test("animation has an intact poster, exact 24 fps, full-frame alpha and a single loop boundary",async()=>{
  const count=48, animation=new Animation(2,1,count,24);
  for(let i=0;i<count;i++)await animation.add(canvas(file(i*5,true)));
  const result=await animation.finish();
  const data=await chunks(result);
  assert.deepEqual(data.slice(0,4).map(b=>b.type),["IHDR","sRGB","pHYs","acTL"]);
  assert.equal(data[3].data.readUInt32BE(0),count);
  assert.equal(data[3].data.readUInt32BE(4),0);
  let seq=0, index=4;
  for(let i=0;i<count;i++){
    const {type,data:frame}=data[index++];
    assert.equal(type,"fcTL");
    assert.deepEqual([0,4,8,12,16].map(n=>frame.readUInt32BE(n)),[seq++,2,1,0,0]);
    assert.deepEqual([frame.readUInt16BE(20),frame.readUInt16BE(22),frame[24],frame[25]],[1,24,0,0]);
    const scanline=[];
    for(let j=0;j<2;j++) {
      const b=data[index++];
      assert.equal(b.type,i?"fdAT":"IDAT");
      if(i)assert.equal(b.data.readUInt32BE(0),seq++);
      scanline.push(b.data.subarray(i?4:0));
    }
    assert.deepEqual(inflateSync(Buffer.concat(scanline)),pixels(i*5));
  }
  assert.deepEqual(data.slice(index).map(b=>b.type),["IEND"]);
  assert.throws(()=>animation.finish());
});

test("animation rejects partial output, unbounded dimensions, corrupt frames and a full store",async()=>{
  for(const invalid of [0,2.4,65536,NaN,Infinity])assert.throws(()=>new Animation(invalid,1,48,24));
  const animation=new Animation(2,1,2,24);
  await animation.add(canvas(file(25)));
  assert.throws(()=>animation.finish());
  await assert.rejects(animation.add({...canvas(file(15)),width:3}));
  await assert.rejects(animation.add(canvas(file(19).subarray(0,-5))));
  await assert.rejects(new Animation(2,1,1,24,64).add(canvas(file(77))),{name:"QuotaExceededError"});
});

test("AVC muxing rejects gaps, reordering and empty frames before playback",()=>{
  const frame=i=>({timestamp:Math.round(1e6*i/24),type:i?"delta":"key",byteLength:1,copyTo(data){data[0]=5;}});
  const pack=chunks=>packMP4({chunks,width:720,height:720,fps:24,description:Uint8Array.of(1)});
  assert.equal(pack([frame(0),frame(1),frame(2)]).type,"video/mp4");
  for(const bad of [[],[frame(1)],[frame(0),frame(2)],[frame(0),frame(1),frame(0)],
    [frame(0),{...frame(1),byteLength:0}]])assert.throws(()=>pack(bad));
  assert.throws(()=>packMP4.configuration(800,24));
  for(const n of [720,1080,1440,2160]){
    const cfg=packMP4.configuration(n,24);
    assert.deepEqual([cfg.width,cfg.height,cfg.framerate,cfg.avc.format],[n,n,24,"avc"]);
    const high=packMP4.configuration(n,24,"prefer-hardware",true);
    assert.ok(high.bitrate>cfg.bitrate);
    assert.equal(high.latencyMode,"quality");
    assert.equal(high.hardwareAcceleration,"prefer-hardware");
    assert.equal(high.codec,cfg.codec);
  }
});
test("phone recordings keep the existing size limit and timestamp cadence",async()=>{
  const stamps=[], clip=new Blob(["fixture"],{type:"video/mp4"});
  const phone=()=>({async configure({width}){assert.equal(width,720);},
    async encodeCanvas(_,stamp,key){stamps.push([stamp,key]);},
    async flush(count){assert.equal(count,51);return clip;},
    close(){this.state="closed";}});
  assert.throws(()=>new Movie(1440,51,24,phone));
  const m=new Movie(720,51,24,phone);
  const canvas={width:720,height:720};
  await assert.rejects(m.add({...canvas,height:721}));
  await assert.rejects(m.finish());
  for(let i=0;i<51;i++)await m.add(canvas);
  await assert.rejects(m.add(canvas));
  assert.equal(await m.finish(),clip);
  m.close();
  assert.equal(m.encoder.state,"closed");
  assert.deepEqual(stamps,Array.from({length:51},(_,i)=>[Math.round(i*1e6/24),i%48===0]));
  const controller=new AbortController();
  controller.abort();
  await assert.rejects(verifyMovie(clip,720,51,24,controller.signal),{name:"AbortError"});
});

const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
function transform(view,p){
  const v=p.map((a,i)=>a+view[i]);
  const q=view.slice(4,7), u=cross(q,v), t=cross(q,u);
  return v.map((a,i)=>a+2*(view[7]*u[i]+t[i]));
}

test("export framing balances opposite planes across aspect ratios without cropping tilted geometry",()=>{
  const points=[[-8,-4,3],[-6,25,-16],[3,-6,-3],[39,12,7],[17,8,23]];
  const input=points.map(p=>({p}));
  const cameraZ=150,fov=20,radius=2.4;
  for(const verticalFill of [.94,.62]) for(const aspect of [1,4/5,9/16,16/9,17/23]){
    for(const orthographic of [false,true]){
      const pose=[10,-2,40,47,.4,.22,.13,.75];
      const framing=StructureExport.still(input,pose,{cameraZ,fov,radius,orthographic,aspect,verticalFill});
      const frame=framing.frame();
      const [sx,sy]=[aspect*.94,verticalFill].map(n=>Math.tan(fov*Math.PI/360)*n);
      const dist=cameraZ-frame[3];
      const min=[Infinity,Infinity,Infinity,Infinity];
      for(const point of points){
        const [x,y,z]=transform(frame,point);
        assert.ok(Math.abs(z)+radius<=framing.depth);
        const d=orthographic ? dist : dist-z;
        for(const [i,delta] of [x,-x,y,-y].entries()){
          const s=i>1 ? sy : sx;
          const margin=d*s-delta-radius*(orthographic ? 1 : Math.hypot(1,s));
          assert.ok(margin>=-1e-10);
          min[i]=Math.min(min[i],margin);
        }
      }
      assert.ok(Math.abs(min[0]-min[1])<1e-10 && Math.abs(min[2]-min[3])<1e-10);
      assert.ok(Math.abs(Math.min(...min))<1e-10);
      assert.deepEqual(pose,[10,-2,40,47,.4,.22,.13,.75]);
    }
  }
  assert.throws(()=>StructureExport.still(input,[0,0,0,0,0,0,0,1],{cameraZ,fov,radius,aspect:0}));
});

test("a full revolution fits every sphere, keeps tilt and avoids closure or camera drift",()=>{
  const points=[[3,2,8],[-6,-2,-9],[6,16,18],[3,2,0],[27,10,6]];
  const input=points.map((p,i)=>i%2 ? {p} : {x:p[0],y:p[1],z:p[2]});
  const cameraZ=150, fov=20, radius=2.4, fill=.91, count=240;
  const poses=[[0,0,0,1],[.5,.5,-.5,.5],[4,10,-7,3],[0,Math.SQRT1_2,0,Math.SQRT1_2]];
  for(const q of poses)for(const orthographic of [false,true]){
    const turn=orbit(input,[-1,2,3,-200,...q],{cameraZ,fov,radius,fill,orthographic});
    const seen=new Set();
    const zero=turn.frame(0,count);
    let max=0;
    for(let i=0;i<count;i++){
      const frame=turn.frame(i,count);
      seen.add(frame.join(","));
      assert.equal(frame[3],zero[3]);
      assert.ok(Math.abs(Math.hypot(...frame.slice(4))-1)<1e-12);
      for(const point of points){
        const [x,y,z]=transform(frame,point);
        assert.ok(Math.abs(z)+radius<turn.depth);
        assert.ok(Math.abs(y-transform(zero,point)[1])<1e-10);
        const limit=Math.tan(fov*Math.PI/360)*fill;
        const margin=radius*(orthographic ? 1 : Math.hypot(1,limit));
        const coverage=(Math.max(Math.abs(x),Math.abs(y))+margin)/((cameraZ-frame[3]-(orthographic?0:z))*limit);
        assert.ok(coverage<=1+1e-10,coverage);
        max=Math.max(max,coverage);
      }
    }
    assert.equal(seen.size,count);
    assert.ok(max>.999);
    assert.deepEqual(turn.frame(0,count),zero);
    assert.throws(()=>turn.frame(count,count));
  }
  assert.throws(()=>orbit([],[],{cameraZ,fov,radius}));
});
