// Silent, local image and movie output. Both editors and the viewer use the
// same encoders. Nothing in this module reads the source document or a path.
(() => {
  "use strict";

  const signature = [137,80,78,71,13,10,26,10];
  const crcTable = Uint32Array.from({length:256},(_,n)=>{
    for (let i=0;i<8;i++) n = (n>>>1) ^ (n&1 ? 0xedb88320 : 0);
    return n;
  });
  function crc(bytes) {
    let value = 0xffffffff;
    for (let i=0;i<bytes.length;i++) value = crcTable[(value^bytes[i])&255] ^ (value>>>8);
    return ~value>>>0;
  }
  // PNG integers are big-endian. The checksum covers the type and data.
  function block(type,length,encode) {
    const bytes = new Uint8Array(length+12), view = new DataView(bytes.buffer);
    view.setUint32(0,length);
    for (let i=0;i<4;i++) bytes[4+i] = type.charCodeAt(i);
    if (encode) encode(new DataView(bytes.buffer,8,length));
    view.setUint32(length+8,crc(bytes.subarray(4,length+8)));
    return bytes;
  }
  function check(ok) {
    if (!ok) throw new Error("Invalid rendered image");
  }
  // Read the browser's own static canvas PNGs only. Keep the compressed
  // samples and color information intact, including partially transparent edges.
  async function parse(blob,width,height) {
    check(blob?.type==="image/png" && blob.size>32 && width>0 && height>0);
    const bytes = new Uint8Array(await blob.arrayBuffer());
    const view = new DataView(bytes.buffer);
    check(signature.every((v,i)=>bytes[i]===v));
    const blocks = [];
    let seenData = false;
    for (let offset=8;offset+12<=bytes.length;) {
      const size = view.getUint32(offset);
      const type = String.fromCharCode(...bytes.subarray(offset+4,offset+8));
      const end = offset+12+size;
      check(end<=bytes.length && view.getUint32(end-4)===crc(bytes.subarray(offset+4,end-4)));
      if (!blocks.length) {
        check(type==="IHDR" && size===13 && view.getUint32(offset+8)===width && view.getUint32(offset+12)===height);
      } else check(!["IHDR","acTL","fcTL","fdAT"].includes(type));
      blocks.push({type,bytes:bytes.subarray(offset,end)});
      if (type==="IDAT" && size) seenData = true;
      if (type==="IEND") {
        check(seenData && !size && end===bytes.length);
        return blocks;
      }
      offset = end;
    }
    throw new Error("Incomplete PNG");
  }
  function pngBlob(canvas) {
    return new Promise((resolve,reject)=>{
      const timeout = setTimeout(()=>reject(new Error("PNG encoding timed out")),30000);
      try {
        canvas.toBlob(blob=>{
          clearTimeout(timeout);
          if (blob?.size) resolve(blob);
          else reject(new Error("PNG encoding failed"));
        },"image/png");
      } catch (error) {
        clearTimeout(timeout);
        reject(error);
      }
    });
  }
  async function png(canvas,density) {
    const blob = await pngBlob(canvas);
    const blocks = await parse(blob,canvas.width,canvas.height);
    if (!density) return blob;
    check([300,600].includes(density));
    const pixels = Math.round(density/.0254);
    const physical = block("pHYs",9,view=>{
      view.setUint32(0,pixels);
      view.setUint32(4,pixels);
      view.setUint8(8,1);
    });
    const chunks = blocks.filter(b=>b.type!=="pHYs");
    chunks.splice(chunks.findIndex(b=>b.type==="IDAT"),0,{bytes:physical});
    return new Blob([Uint8Array.from(signature),...chunks.map(b=>b.bytes)],{type:"image/png"});
  }
  function same(a,b) {
    return a.length===b.length && a.every((n,i)=>n===b[i]);
  }
  // Full-frame APNG. Frame zero doubles as the static poster. SOURCE
  // replaces every pixel (including alpha) instead of leaving motion trails.
  class Animation {
    constructor(width,height,count,fps,limit=128*1024*1024) {
      check([width,height,count,fps].every(n=>Number.isInteger(n) && n>0 && n<=65535));
      Object.assign(this,{width,height,count,fps,limit});
      this.parts = [];
      this.size = 0;
      this.sequence = 0;
      this.index = 0;
    }
    append(bytes) {
      this.size += bytes.length;
      if (this.size>this.limit) throw new DOMException("Animation size limit","QuotaExceededError");
      this.parts.push(bytes);
    }
    async add(canvas) {
      const {width,height,count,fps} = this;
      check(this.index<count && canvas.width===width && canvas.height===height);
      const blocks = await parse(await pngBlob(canvas),width,height);
      const header = blocks[0].bytes;
      if (!this.index) {
        check([2,6].includes(header[17]));
        this.header = header.slice();
        this.append(Uint8Array.from(signature));
        for (const {type,bytes} of blocks) {
          if (type==="IDAT") break;
          this.append(bytes);
        }
        this.append(block("acTL",8,v=>v.setUint32(0,count)));
      } else check(same(this.header,header));
      this.append(block("fcTL",26,v=>{
        v.setUint32(0,this.sequence++);
        v.setUint32(4,width);
        v.setUint32(8,height);
        v.setUint16(20,1);
        v.setUint16(22,fps);
      }));
      for (const {type,bytes} of blocks) {
        if (type!=="IDAT") continue;
        if (!this.index) this.append(bytes);
        else this.append(block("fdAT",bytes.length-8,v=>{
          v.setUint32(0,this.sequence++);
          new Uint8Array(v.buffer,v.byteOffset+4,v.byteLength-4).set(bytes.subarray(8,-4));
        }));
      }
      this.index++;
    }
    finish() {
      check(this.index===this.count && this.parts);
      this.append(block("IEND",0));
      const file = new Blob(this.parts,{type:"image/png"});
      this.parts = null;
      return file;
    }
  }
  // A codec support query does not tell us whether the completed container
  // actually plays here. Decode the poster and seek into the last sample
  // before handing a clip to either export surface.
  async function verifyMovie(blob,size,count,fps,signal) {
    check(blob?.type==="video/mp4" && blob.size>0);
    signal?.throwIfAborted();
    const video = document.createElement("video");
    video.preload = "auto";
    video.muted = true;
    video.playsInline = true;
    const url = URL.createObjectURL(blob);
    try {
      await new Promise((resolve,reject)=>{
        const fail = ()=>reject(new Error("Clip could not be decoded"));
        const abort = ()=>reject(signal.reason);
        const timer = setTimeout(()=>error(),20000);
        const complete = () => {
          clearTimeout(timer);
          signal?.removeEventListener("abort",cancel);
          video.onloadeddata = video.onseeked = video.onerror = null;
        };
        const cancel = ()=>{ complete(); abort(); };
        const error = ()=>{ complete(); fail(); };
        const frame = ()=>{
          if (video.videoWidth!==size || video.videoHeight!==size ||
              !(Math.abs(video.duration-count/fps)<.5/fps) || video.readyState<2) return error();
          if (count>1 && video.currentTime<(count-1)/fps) {
            if (video.onseeked) return error();
            video.onseeked = frame;
            video.onloadeddata = null;
            try { video.currentTime=(count-.5)/fps; }
            catch { error(); }
            return;
          }
          complete();
          resolve();
        };
        video.onloadeddata = frame;
        video.onerror = error;
        signal?.addEventListener("abort",cancel,{once:true});
        video.src = url;
      });
    } finally {
      video.removeAttribute("src");
      video.load();
      URL.revokeObjectURL(url);
    }
  }

  class Movie {
    constructor(size,count,fps,phoneEncoder,fine=false) {
      check(Number.isInteger(count) && count>0 && Number.isInteger(fps) && fps>0);
      const config = window.packMP4.configuration(size,fps,"no-preference",fine);
      this.size = size;
      this.count = count;
      this.fps = fps;
      this.index = 0;
      if (phoneEncoder) {
        check(size===720 && fps===24);
        this.encoder = phoneEncoder();
        this.connected = this.encoder.configure(config);
        return;
      }
      this.chunks = [];
      this.encoder = new VideoEncoder({
        output:(chunk,metadata)=>{
          this.description ??= metadata?.decoderConfig?.description;
          this.chunks.push(chunk);
        },
        error:error=>{ this.error = error; },
      });
      try { this.encoder.configure(config); }
      catch (error) { this.close(); throw error; }
    }
    async add(canvas) {
      if (this.error) throw this.error;
      check(this.index<this.count && canvas.width===this.size && canvas.height===this.size);
      const stamp = Math.round(1e6*this.index/this.fps);
      const keyFrame = this.index%(2*this.fps)===0;
      if (this.connected) {
        await this.connected;
        await this.encoder.encodeCanvas(canvas,stamp,keyFrame);
        this.index++;
        return;
      }
      const frame = new VideoFrame(canvas,{timestamp:stamp});
      try { this.encoder.encode(frame,{keyFrame}); }
      finally { frame.close(); }
      this.index++;
      if (this.encoder.encodeQueueSize>5) await this.encoder.flush();
    }
    close() {
      if (this.encoder.state!=="closed") this.encoder.close();
    }
    async finish() {
      check(this.index===this.count);
      if (this.connected) return this.encoder.flush(this.count);
      await this.encoder.flush();
      if (this.error) throw this.error;
      check(this.index===this.count && this.chunks.length===this.count);
      const {chunks,description,size,fps} = this;
      this.close();
      return window.packMP4({chunks,description,width:size,height:size,fps});
    }
  }

  function cameraSpace(atoms,pose) {
    const q = pose.slice(4);
    const norm = Math.hypot(...q);
    check(atoms.length && q.length===4 && norm>0 && Number.isFinite(norm));
    const [x,y,z,w] = q.map(v=>v/norm);
    const basis = [
      [1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
      [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
      [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)],
    ];
    const low = [Infinity,Infinity,Infinity], high = low.map(v=>-v);
    const data = new Float64Array(3*atoms.length);
    let index = 0;
    for (const a of atoms) {
      const u = a.x ?? a.p[0], v = a.y ?? a.p[1], t = a.z ?? a.p[2];
      for (let j=0;j<3;j++) {
        const row = basis[j], n = row[0]*u+row[1]*v+row[2]*t;
        low[j] = Math.min(low[j],n);
        high[j] = Math.max(high[j],n);
        data[index++] = n;
      }
    }
    const center = low.map((n,j)=>(n+high[j])/2);
    const offset = pos=>pos.map((_,j)=>-pos.reduce((sum,n,k)=>sum+n*basis[k][j],0));
    return {low,high,data,center,offset,x,y,z,w};
  }
  // Center the bounds in screen space. In perspective, moving the
  // subject toward the viewer changes its projected extent. Balance
  // opposite frustum planes, accounting for each point's own depth.
  function still(atoms,pose,{cameraZ,fov,radius,orthographic,aspect,verticalFill=.94}) {
    const {low,high,data,center,offset,x,y,z,w} = cameraSpace(atoms,pose);
    check(Number.isFinite(cameraZ) && fov>0 && fov<180 && radius>0 && aspect>0 && Number.isFinite(aspect));
    const depth = (high[2]-low[2])/2+radius+.5;
    const tangent = Math.tan(fov*Math.PI/360);
    check(verticalFill>0 && verticalFill<=1);
    let distance = orthographic ? 1 : depth+1;
    for (const axis of [0,1]) {
      const k = 1/(tangent*(axis===0 ? aspect*.94 : verticalFill));
      let left = -Infinity, right = -Infinity;
      for (let j=0;j<data.length;j+=3) {
        const z = orthographic ? 0 : data[j+2]-center[2];
        const delta = data[j+axis]*k;
        left = Math.max(left,z-delta);
        right = Math.max(right,z+delta);
      }
      center[axis] = (right-left)/(2*k);
      distance = Math.max(distance,(left+right)/2+radius*(orthographic ? k : Math.hypot(1,k)));
    }
    check(Number.isFinite(distance) && distance>0);
    return {depth,distance,frame:()=>[...offset(center),cameraZ-distance,x,y,z,w]};
  }
  // Fit a complete turn about the camera's upright axis. Work in camera
  // space so a chosen tilt stays fixed. The maximum over the whole circle
  // avoids breathing between frames or clipping the edges halfway around.
  function orbit(atoms,pose,{cameraZ,fov,radius,orthographic,fill=.91}) {
    check(Number.isFinite(cameraZ) && fov>0 && fov<180 && radius>0 && fill>0 && fill<=1);
    const {data,center,offset,x,y,z,w} = cameraSpace(atoms,pose);
    const translate = offset(center);
    const k = 1/(fill*Math.tan(fov*Math.PI/360)), slope = Math.hypot(1,k);
    let distance = 0, depth = 0;
    for (let j=0;j<data.length;j+=3) {
      const radial = Math.hypot(data[j]-center[0],data[j+2]-center[2]);
      const vertical = Math.abs(data[j+1]-center[1]);
      depth = Math.max(depth,radial+radius);
      // For perspective the lateral bound is max(z + k*|x|) plus the
      // projected radius of a sphere. Its worst case is off the axes.
      distance = Math.max(distance,orthographic ?
        (Math.max(radial,vertical)+radius)*k :
        Math.max(radial*slope,radial+k*vertical)+radius*slope);
    }
    check(Number.isFinite(distance) && distance>0);
    return {depth:depth+.5,distance,frame(i,count) {
      check(Number.isInteger(i) && Number.isInteger(count) && i>=0 && i<count);
      const angle = Math.PI*i/count, c = Math.cos(angle), s = Math.sin(angle);
      return [...translate,cameraZ-distance,c*x+s*z,c*y+s*w,c*z-s*x,c*w-s*y];
    }};
  }
  window.StructureExport = {png,Animation,Movie,verifyMovie,orbit,still};
})();
