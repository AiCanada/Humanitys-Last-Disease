// Per-viewer WebGL2 materials. The geometry, depth reconstruction, atom
// identities and hit tests remain 3Dmol's. No global shader is modified.
(() => {
  "use strict";

  const uniforms = `
    uniform vec4 studioKey;       // xyz direction, intensity
    uniform vec4 studioFinish;    // fill, rim, gloss, cel shading
    uniform vec4 studioLayer;     // mesh width or fine-stroke fill, glass, depth, paper
  `;
  // The depth pass contains real spheres, bonds and meshes. Work in the
  // same coordinate system as the molecule so the contact radius survives
  // zoom, a change of projection and high-resolution export. The library
  // applies its existing 3x3 filter to this visibility map before lighting.
  const contactShadows = `
    uniform highp sampler2D depthmap;
    varying highp vec2 vTexCoords;
    uniform mat4 projinv;
    uniform mat4 projectionMatrix;
    uniform float total_strength;
    uniform float radius;

    vec4 unproject(vec2 uv, float depth) {
      return projinv * vec4(2.0*uv-1.0, 2.0*depth-1.0, 1.0);
    }
    vec3 displacement(vec2 uv, vec3 origin) {
      float z = texture2D(depthmap,uv).r;
      vec4 p = unproject(uv,z);
      return z >= 1.0 ? vec3(0.0) : p.xyz/p.w-origin;
    }
    // Reconstruct a smooth tangent over a fraction of a model unit, not
    // a single triangle. Reject a sample across a silhouette or depth
    // discontinuity and use the local derivative on very thin features.
    vec3 tangent(vec2 stepUV, vec3 p, float span) {
      vec3 a = displacement(vTexCoords+stepUV,p);
      vec3 b = -displacement(vTexCoords-stepUV,p);
      float aa = dot(a,a), bb = dot(b,b);
      vec3 local = bb == 0.0 || (aa>0.0 && aa<bb) ? a : b;
      if (span<2.0) return local;
      vec3 left = -displacement(vTexCoords-stepUV*span,p)/span;
      vec3 right = displacement(vTexCoords+stepUV*span,p)/span;
      // Fade each neighbour independently near a crease. Switching between
      // two normal estimates abruptly would leave a line along the rim.
      vec3 e = left-local, f = right-local;
      vec2 weight = 1.0-smoothstep(0.005,0.15,vec2(dot(e,e),dot(f,f))/max(1e-12,dot(local,local)));
      return local*0.5+left*weight.x+right*weight.y;
    }
    // The depth map stores the closest visible surface. Follow the key
    // toward the eye, ignoring unrelated layers and incomplete edge rays.
    // The first three components encode direction scaled by shadow strength.
    // The last component skips ambient sampling for a key-only pass.
    uniform vec4 contactLight;
    float keyVisibility(vec3 p, vec3 normal, vec3 up, float noise) {
      float strength = length(contactLight.xyz);
      if (strength<=0.0) return 1.0;
      // This projection includes the model-view rotation. Reconstruct
      // the eye basis so the key stays fixed as the subject turns.
      vec3 x = normalize(vec3(projectionMatrix[0].x,projectionMatrix[1].x,projectionMatrix[2].x));
      vec3 y = normalize(up);
      vec3 z = normalize(cross(x,y));
      vec3 light = mat3(x,y,z)*(contactLight.xyz/strength);
      float diffuse = smoothstep(0.05,0.46,dot(normal,light));
      if (diffuse<=0.0) return 1.0;
      float blocked = 0.0;
      const int taps = 12;
      for (int j=0;j<taps;j++) {
        float t = (float(j)+0.5+0.64*(noise-0.5))/float(taps);
        vec3 point = p + 0.05*normal + light*(0.075+radius*t*t);
        vec4 clip = projectionMatrix*vec4(point,1.0);
        if (clip.w<=0.0 || abs(clip.z)>clip.w) break;
        vec2 uv = 0.5+0.5*clip.xy/clip.w;
        vec2 edge = min(uv,1.0-uv);
        float margin = min(edge.x,edge.y);
        if (margin<=0.0) break;
        float gap = dot(displacement(uv,point),z);
        float local = smoothstep(0.045,0.18,gap)*(1.0-smoothstep(0.8,2.0,gap));
        float weight = (1.0-t*t)*smoothstep(0.0,0.026,margin);
        blocked = max(blocked,local*weight);
      }
      return 1.0-strength*diffuse*blocked;
    }
    void main() {
      float z = texture2D(depthmap,vTexCoords).r;
      if (z>=1.0) discard;
      vec2 size = vec2(textureSize(depthmap,0));
      vec2 texel = 1.0/size;
      vec4 world = unproject(vTexCoords,z);
      vec3 p = world.xyz/world.w;
      vec3 up = vec3(projectionMatrix[0].y,projectionMatrix[1].y,projectionMatrix[2].y);
      float scale = 0.5*size.y*length(up)*abs(world.w);
      float span = clamp(round(0.25*scale),1.0,24.0);
      vec3 normal = cross(tangent(vec2(texel.x,0),p,span),tangent(vec2(0,texel.y),p,span));
      if (dot(normal,normal)<1e-18) discard;
      normal = normalize(normal);
      float reach = 1.5*radius;
      float pixels = min(0.22*min(size.x,size.y),scale*reach);
      // Rotate the sampling pattern per pixel, never per frame. Quadratic
      // spacing concentrates samples where two surfaces almost touch.
      const int directions = 10;
      const int steps = 6;
      float noise = fract(52.982*fract(dot(gl_FragCoord.xy,vec2(0.06711056,0.00583715))));
      float shadow = 0.0;
      if (contactLight.w<0.5) {
        for (int i=0;i<directions;i++) {
          float angle = (float(i)+noise)*6.28318531/float(directions);
          vec2 ray = vec2(cos(angle),sin(angle));
          float phase = fract(noise+float(i)*0.618034);
          float horizon = 0.0;
          for (int j=0;j<steps;j++) {
            float t = (float(j)+phase)/float(steps);
            vec2 uv = vTexCoords+round(ray*(1.0+pixels*t*t))*texel;
            if (any(lessThan(uv,vec2(0))) || any(greaterThan(uv,vec2(1)))) break;
            vec3 delta = displacement(uv,p);
            float d2 = max(1e-10,dot(delta,delta));
            float cosine = dot(normal,delta)*inversesqrt(d2);
            float weight = max(0.0,1.0-d2/(reach*reach));
            horizon = max(horizon,smoothstep(0.085,0.94,cosine)*weight);
          }
          shadow += horizon;
        }
      }
      float visibility = 1.0-1.14*total_strength*shadow/float(directions);
      gl_FragDepthEXT = clamp(visibility*keyVisibility(p,normal,up,noise),0.17,1.0);
    }
  `;

  const shade = `
    vec4 studioColor(vec3 base,vec3 normal,vec3 eye,float alpha,float wire,bool twoSided) {
      // Orthographic rays stay parallel, including when focusing moves the
      // eye plane through the model. Only meshes need back-face lighting.
      vec3 V = projectionMatrix[3][3]>0.5 ? vec3(0.0,0.0,1.0) : normalize(eye);
      vec3 N = normalize(normal);
      if (twoSided && dot(N,V)<0.0) N = -N;
      vec3 L = studioKey.xyz;
      vec3 H = normalize(L+V);
      float key = max(0.0,dot(L,N));
      float edge = 1.0-clamp(dot(N,V),0.0,1.0);
      float fill = max(0.0,dot(N,vec3(0.81,-0.14,0.57)));
      float sky = N.y*0.5+0.5;
      float rim = pow(max(0.0,dot(N,vec3(0.64,0.68,-0.35))),2.0);
      float gloss = studioFinish.z;
      float visibility = 1.0;
      #ifdef SHADED
        vec2 uv = gl_FragCoord.xy/vec2(textureSize(shading,0));
        visibility = clamp(texture2D(shading,uv).r,0.0,1.0);
      #endif

      // Work in linear light. A large soft key, skylight, bounce, a cool
      // grazing light and a narrower softbox reflection describe curvature.
      vec3 albedo = max(base,vec3(0.0));
      albedo *= albedo;
      vec3 keyLight = vec3(1.035,1.0,0.954)*key*studioKey.w;
      vec3 indirect = vec3(0.74,0.86,1.0)*(0.20+0.25*sky+0.32*fill)*studioFinish.x;
      vec3 color = albedo*(vec3(0.066)+keyLight+indirect);
      float ndh = clamp(dot(N,H),0.0,1.0);
      float sheen = (0.46*pow(ndh,18.0)+0.93*pow(ndh,96.0))*gloss*studioKey.w;
      color += mix(vec3(1.0),albedo,0.26)*sheen;
      color += (0.24*albedo+vec3(0.26,0.50,0.64))*studioFinish.y*
               (0.63*rim+edge*edge*(0.39+0.28*sky));
      color *= mix(0.05,1.0,visibility*visibility);

      if (studioFinish.w>0.5) {
        float bands = 0.34+0.25*smoothstep(0.04,0.09,key)+0.28*smoothstep(0.39,0.45,key)
                          +0.24*smoothstep(0.77,0.82,key);
        color = albedo*bands*visibility + vec3(smoothstep(0.955,0.97,ndh)*gloss);
      }
      // A soft highlight shoulder retains hue instead of clipping to white.
      color = max(color,vec3(0.0));
      vec3 bright = max(color-vec3(0.72),vec3(0.0));
      color = sqrt(min(vec3(0.72),color)+0.28*bright/(bright+0.28));

      // On a narrow projected bond almost every pixel is a silhouette.
      // Give these strokes a little more diffuse fill, retaining the
      // specular core when the camera comes in for a closer look.
      if (studioLayer.x<0.0) color = mix(color,max(color,base),-studioLayer.x);
      if (studioLayer.w>0.5) {
        // Preserve dark ink around pale atoms and thin ribbons on paper.
        float pale = smoothstep(0.50,0.91,min(base.r,min(base.g,base.b)));
        color *= mix(0.96,0.77,pale)*(1.0-0.17*edge*edge);
      }
      if (wire>=0.0) {
        vec3 ink = mix(vec3(0.015,0.04,0.09),color,0.20);
        color = mix(ink,min(vec3(1.0),color+vec3(0.05,0.11,0.14)),wire);
      }
      #ifdef LAYERED
      // Several shells share a pixel. Use the chosen opacity head-on,
      // keeping only a modest highlight at grazing angles.
      float fresnel = edge*edge;
      color = mix(color,vec3(0.62,0.94,1.0),0.04+0.38*fresnel)*0.93;
      alpha += alpha*(1.0-alpha)*0.82*fresnel;
      #else
      if (studioLayer.y>0.0 && alpha<1.0) {
        // Keep a translucent shell readable even where the face is nearly
        // parallel to the view. An opacity of zero always remains invisible.
        float fresnel = edge*edge;
        color = mix(color,vec3(0.62,0.94,1.0),0.14+0.55*fresnel);
        alpha += alpha*(1.0-alpha)*(0.28+1.75*fresnel);
      }
      #endif
      if (fogNear!=fogFar && studioLayer.z>0.0) {
        float f = smoothstep(fogNear,fogFar,eye.z);
        color = mix(color,fogColor,f*studioLayer.z);
      }
      return vec4(color,clamp(alpha,0.0,1.0));
    }
  `;

  function meshProgram(instanced) {
    const vertexShader = `
      uniform mat4 modelViewMatrix;
      uniform mat4 projectionMatrix;
      uniform mat3 normalMatrix;
      attribute vec3 position;
      attribute vec3 normal;
      attribute vec3 color;
      ${instanced ? "attribute vec3 offset; attribute float radius;" : ""}
      varying vec3 vBase;
      varying vec3 vNormal;
      varying vec3 vEye;
      varying vec3 vBary;
      void main() {
        vec4 p = modelViewMatrix*vec4(${instanced ? "position*radius+offset" : "position"},1.0);
        vBase = color;
        vNormal = normalMatrix*normal;
        vEye = -p.xyz;
        int corner = gl_VertexID%3;
        vBary = corner==0 ? vec3(1,0,0) : corner==1 ? vec3(0,1,0) : vec3(0,0,1);
        gl_Position = projectionMatrix*p;
      }
    `;
    const fragmentShader = `
      uniform mat4 projectionMatrix;
      uniform vec3 fogColor;
      uniform float fogNear;
      uniform float fogFar;
      uniform float opacity;
      #ifdef SHADED
        uniform highp sampler2D shading;
      #endif
      varying vec3 vBase;
      varying vec3 vNormal;
      varying vec3 vEye;
      varying vec3 vBary;
      //DEFINEFRAGCOLOR
      ${uniforms}
      ${shade}
      void main() {
        float wire = -1.0;
        if (studioLayer.x>0.0) {
          vec3 edge = vBary/max(fwidth(vBary),vec3(0.000001));
          wire = 1.0-smoothstep(0.0,studioLayer.x,min(min(edge.x,edge.y),edge.z));
        }
        vec3 N = vNormal;
        if (dot(N,N)<0.000001) N = cross(dFdx(vEye),dFdy(vEye));
        gl_FragColor = studioColor(vBase,N,vEye,opacity,wire,true);
      }
    `;
    return {vertexShader,fragmentShader};
  }

  // Keep the bundled analytical sphere / cylinder depth and clipping code.
  // If its interface changes, leave the original material in place.
  function analytical(program,sphere) {
    if (!program) return null;
    const {vertexShader,fragmentShader:source} = program;
    const main = source.indexOf("void main(");
    const light = source.indexOf("float dotProduct = dot( norm, vLight );",main);
    if (main<0 || light<0 || !source.includes("gl_FragDepthEXT") ||
        !source.includes("uniform mat4 projectionMatrix;")) return null;
    const input = sphere ? "vColor,norm,-cameraPos" : "color,norm,-qi";
    const fragmentShader = source.slice(0,main)+uniforms+shade+source.slice(main,light)+
      "gl_FragColor = studioColor("+input+",opacity,-1.0,false);\n}";
    return {vertexShader,fragmentShader};
  }

  const strokes = {mesh:1.05,line:-.58,focus:-.26,difference:-.18};
  // Power preference is negotiated by the *first* getContext call. 3Dmol
  // normally uses a shared offscreen context and ignores this canvas option.
  // Its single-cell viewport accepts a preconfigured DOM canvas and keeps
  // all projection, picking and high-DPI behavior on the same pixel grid.
  const displays = new WeakMap(), shared = new WeakMap();
  function displayCanvas(doc, probe=false) {
    const canvas=doc.createElement("canvas");
    if (probe) canvas.width = canvas.height = 1;
    const attributes={alpha:true,depth:true,premultipliedAlpha:true,preserveDrawingBuffer:true,antialias:true};
    for (const [api,settings] of [
      ["webgl2",{...attributes,powerPreference:"high-performance"}],
      ["webgl2",attributes],
      ["webgl2",{...attributes,antialias:false}],
      ["webgl",attributes],
    ]) {
      try {
        const context=canvas.getContext(api,settings);
        if (context && !context.isContextLost()) {
          displays.set(doc,true);
          if (probe) context.getExtension?.("WEBGL_lose_context")?.loseContext();
          return canvas;
        }
      } catch {
        // A browser may decline an attribute or a particular WebGL version.
      }
    }
    displays.set(doc,false);
    throw Error("3D graphics are unavailable in this browser.");
  }

  // The bitmap presenter may interpret colors as premultiplied even
  // when WebGL accepted our request for straight alpha. Check one pixel.
  function bitmapMode(doc, gl, target) {
    if (gl.getContextAttributes?.()?.premultipliedAlpha!==false) return "premultiplied";
    gl.clearColor(.25,0,0,.5);
    gl.clear(gl.COLOR_BUFFER_BIT);
    const bitmap = gl.canvas.transferToImageBitmap();
    try { target.transferFromImageBitmap(bitmap); } finally { bitmap.close(); }
    const read = doc.createElement("canvas");
    read.width = read.height = 1;
    const context = read.getContext("2d");
    context.drawImage(target.canvas,0,0);
    const [red,,,alpha] = context.getImageData(0,0,1,1).data;
    // With straight alpha the readback red is 64, otherwise 128.
    if (Math.abs(alpha-128)>=4) return false;
    return red<96 ? "straight" : "premultiplied";
  }

  // Check both offscreen WebGL 2 and a bitmap presenter. Some browsers
  // expose the constructors but deny the contexts. Probe once per document.
  function sharedPreview(doc) {
    if (shared.has(doc)) return shared.get(doc);
    let gl, mode = false;
    try {
      const Canvas = doc.defaultView.OffscreenCanvas;
      const display = doc.createElement("canvas");
      display.width = display.height = 1;
      const target = Canvas && display.getContext("bitmaprenderer",{alpha:true});
      if (target) {
        gl = new Canvas(1,1).getContext("webgl2",{alpha:true,antialias:true,
          premultipliedAlpha:false,preserveDrawingBuffer:true});
        if (gl && !gl.isContextLost()) mode = bitmapMode(doc,gl,target);
      }
    } catch { /* Fall back to the ordinary display canvas. */ }
    finally {
      try { gl?.getExtension?.("WEBGL_lose_context")?.loseContext(); }
      catch { /* Context release is optional. */ }
    }
    shared.set(doc,mode);
    return mode;
  }

  function initialize(create,scope=window) {
    // Even on its DOM path 3Dmol reads the bare OffscreenCanvas name.
    // Keep WebKit's feature detection intact outside construction.
    if ("OffscreenCanvas" in scope) return create();
    Object.defineProperty(scope,"OffscreenCanvas",{value:undefined,configurable:true});
    try { return create(); }
    finally { delete scope.OffscreenCanvas; }
  }

  // Display the adapter only on the local lighting panel. Some browsers
  // withhold this name. Capability checks never depend on the device string.
  function adapterName(gl) {
    try {
      const info=gl?.getExtension("WEBGL_debug_renderer_info");
      if (!info) return "";
      const raw=gl.getParameter(info.UNMASKED_RENDERER_WEBGL) || "";
      const angle=raw.match(/^ANGLE \([^,]+, (.+?), [^,]+\)$/);
      return (angle?.[1] || raw).replace(/\s*(?:\(0x[0-9a-f]+\)|Direct3D\d+).*$/i,"").trim();
    } catch { return ""; }
  }

  // On the bundled 3Dmol single-view renderer, setSize constructs a new
  // screen quad and framebuffer. setFrameBuffer then allocates four images
  // on *every* paint. Retain these resources per canvas. The library still
  // owns the formats, resize path, clears, pass order and final composition.
  function reuseFrameTargets(renderer) {
    const gl = renderer.getContext?.();
    const init = renderer.initFrameBuffer, allocate = renderer.setFrameBuffer;
    if (renderer._bitmap || renderer.rows!==1 || renderer.cols!==1 ||
        !gl?.canvas?.addEventListener || !init || !allocate || !renderer.clearShading) return;
    let width, height, framebuffer, target, depth, shading, scratch, program;
    const current = () => framebuffer && framebuffer===renderer._fb &&
      target===renderer._targetTexture && depth===renderer._depthTexture &&
      shading===renderer._shadingTexture && scratch===renderer._scratchTexture;
    renderer.initFrameBuffer = function() {
      // Run the first init after the lighting hooks have been installed,
      // even if the viewer already drew with the standard depth program.
      if (program && this._AOshader===program && current()) return;
      init.call(this);
      program = this._AOshader;
    };
    renderer.setFrameBuffer = function() {
      if (width!==this._viewportWidth || height!==this._viewportHeight || !current()) {
        allocate.call(this);
        width = this._viewportWidth;
        height = this._viewportHeight;
        target = this._targetTexture;
        depth = this._depthTexture;
        shading = this._shadingTexture;
        scratch = this._scratchTexture;
        framebuffer = width && height && target && depth && shading && scratch && this._fb;
        return;
      }
      // render() already established this viewport and scissor. Match the
      // final bindings and clear only the shading depth here. render() clears
      // the color and ordinary depth immediately after this call.
      gl.bindTexture(gl.TEXTURE_2D,scratch);
      gl.bindFramebuffer(gl.FRAMEBUFFER,framebuffer);
      gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,target,0);
      gl.clearDepth(1);
      this.clearShading();
    };
    gl.canvas.addEventListener("webglcontextlost",()=>{ framebuffer=program=null; },{once:true});
  }

  const indirectLight = `
  // Approximate one diffuse bounce between the visible surfaces. Work in
  // eye space so the search radius follows zoom and export resolution.
  uniform highp sampler2D zImage;
  uniform mat4 viewClip;
  uniform vec2 bounce;

  vec3 positionAt(ivec2 samplePixel, vec2 invSize) {
    float depth = texelFetch(zImage,samplePixel,0).r;
    if (depth>=1.0) return vec3(0.0,0.0,-1.0e6);
    depth = depth*2.0-1.0;
    float z = (viewClip[3].z - depth*viewClip[3].w)/(depth*viewClip[2].w-viewClip[2].z);
    vec2 ndc = (vec2(samplePixel)+0.5)*(2.0*invSize)-1.0;
    vec2 scale = vec2(viewClip[0].x,viewClip[1].y);
    return vec3((ndc*(viewClip[2].w*z+viewClip[3].w)-viewClip[2].xy*z-viewClip[3].xy)/scale,z);
  }
  vec3 incline(ivec2 point,ivec2 stepBy,vec2 invSize,vec3 p) {
    vec3 a = positionAt(point+stepBy,invSize)-p;
    vec3 b = p-positionAt(point-stepBy,invSize);
    return abs(a.z)<abs(b.z) ? a : b;
  }
  vec3 reflected(vec3 c,ivec2 point) {
    ivec2 size = textureSize(zImage,0);
    if (any(lessThan(point,ivec2(1))) || any(greaterThanEqual(point,size-1)) ||
        texelFetch(zImage,point,0).r>=1.0) return c;
    vec2 invSize = 1.0/vec2(size);
    vec3 p = positionAt(point,invSize);
    float px = max(1e-6,(viewClip[2].w*p.z+viewClip[3].w)*(2.0*invSize.y)/viewClip[1].y);
    vec3 u = incline(point,ivec2(1,0),invSize,p);
    vec3 v = incline(point,ivec2(0,1),invSize,p);
    if (abs(u.z)+abs(v.z)>px*8.0) return c;
    vec3 area = cross(u,v);
    float weight = dot(area,area);
    if (weight<=0.0) return c;
    vec3 n = area*inversesqrt(weight);
    vec3 light = vec3(0.0);
    const int rays = 8, steps = 4;
    const float span = 4.0;
    // Rotate eight directions across the four subpixel passes. A stable
    // sequence avoids flicker after pausing or repeating a capture.
    float phase = (bounce.y+0.5)*0.25;
    float a = (phase-0.5)*(6.2831853/float(rays));
    vec2 direction = vec2(cos(a),sin(a));
    for (int i=0;i<rays;i++) {
      direction = mat2(0.70710678,0.70710678,-0.70710678,0.70710678)*direction;
      float horizon = 0.0;
      for (int j=0;j<steps;j++) {
        float t = (float(j)+0.5+0.74*(fract(phase+float(i)*0.618+float(j)*0.376)-0.5))/float(steps);
        ivec2 at = point + ivec2(round(direction*(1.125+span*t*t/px)));
        if (any(lessThan(at,ivec2(0))) || any(greaterThanEqual(at,size))) break;
        vec3 d = positionAt(at,invSize)-p;
        float sq = dot(d,d);
        if (sq>0.000001 && sq<span*span) {
          float angle = dot(n,d) * inversesqrt(sq);
          float rise = smoothstep(0.13,0.87,angle)*smoothstep(0.0,0.74,1.0-sq/(span*span));
          // A farther surface contributes only where it rises above
          // the nearer samples. The color target is premultiplied.
          if (rise>horizon) {
            vec3 source = texelFetch(pixels,at,0).rgb;
            light += source*source*(rise-horizon);
            horizon = rise;
          }
        }
      }
    }
    vec3 base = c*c;
    float value = max(c.r,max(c.g,c.b));
    vec3 energy = min(light*(bounce.x/float(rays)),vec3(1.0));
    // A proxy for local reflectance without a separate albedo buffer.
    energy *= (0.22+0.62*c/max(0.28,value)) * (1.0-0.59*value);
    return sqrt(base+(1.0-base)*energy);
  }
  `;

  // Rotated four-point grid in eighths of a physical pixel. When Results
  // presents multiple cards, give the shared context one pair per frame.
  const screenTriangle = `
    void main() {
      gl_Position = vec4(gl_VertexID==1?3.0:-1.0,gl_VertexID==2?3.0:-1.0,0.0,1.0);
    }`;

  // Optional WebGL 2 passes have no effect on the normal program cache.
  function linkPass(gl,fragment,vertex=screenTriangle) {
    const program = gl.createProgram();
    if (!program) throw Error("No WebGL program");
    try {
      const attach = (type,source) => {
        const shader = gl.createShader(type);
        if (!shader) throw Error("No WebGL shader");
        gl.shaderSource(shader,"#version 300 es\n"+source);
        gl.compileShader(shader);
        gl.attachShader(program,shader);
        gl.deleteShader(shader);
      };
      attach(gl.VERTEX_SHADER,vertex);
      attach(gl.FRAGMENT_SHADER,fragment);
      gl.linkProgram(program);
      if (!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error("WebGL pass unavailable");
      return program;
    } catch (error) {
      gl.deleteProgram(program);
      throw error;
    }
  }

  // Weighted blended transparency for overlapping shells (McGuire and
  // Bavoil, JCGT 2013). RGB and the weight sum accumulate additively.
  // Alpha stores the remaining transmittance, initially one. A separate
  // red channel for the weight avoids per-attachment blend extensions.
  const shellVertex = `
    layout(location=0) in vec3 position;
    layout(location=1) in vec3 normal;
    layout(location=2) in vec3 color;
    uniform mat4 modelViewMatrix;
    uniform mat4 projectionMatrix;
    uniform mat3 normalMatrix;
    out vec3 vBase;
    out vec3 vNormal;
    out vec3 vEye;
    void main() {
      vec4 p = modelViewMatrix*vec4(position,1.0);
      vBase = color;
      vNormal = normalMatrix*normal;
      vEye = -p.xyz;
      gl_Position = projectionMatrix*p;
    }`;
  const shellFragment = `
    precision highp float;
    uniform mat4 projectionMatrix;
    uniform vec3 fogColor;
    uniform float fogNear;
    uniform float fogFar;
    uniform float opacity;
    uniform highp sampler2D solidDepth;
    uniform ivec2 corner;
    uniform vec2 slab;
    in vec3 vBase;
    in vec3 vNormal;
    in vec3 vEye;
    layout(location=0) out vec4 accumulation;
    layout(location=1) out float total;
    ${uniforms}
    #define LAYERED
    ${shade}
    void main() {
      vec3 fallback = cross(dFdx(vEye),dFdy(vEye));
      if (gl_FragCoord.z>texelFetch(solidDepth,ivec2(gl_FragCoord.xy)+corner,0).r) discard;
      vec3 normal = dot(vNormal,vNormal)>0.000001 ? vNormal : fallback;
      vec4 color = studioColor(vBase,normal,vEye,opacity,-1.0,true);
      // Weight by linear eye depth and opacity. The exponential ratio
      // between two layers is independent of any common depth offset.
      float depth = clamp((vEye.z-slab.x)*slab.y,0.0,1.0);
      total = color.a*(0.08+color.a*color.a)*exp2(4.0-8.0*depth);
      accumulation = vec4(color.rgb*color.rgb*total,color.a);
    }`;
  const shellResolve = `
    precision highp float;
    uniform highp sampler2D layers;
    uniform highp sampler2D weights;
    uniform ivec2 corner;
    out vec4 color;
    void main() {
      ivec2 p = ivec2(gl_FragCoord.xy)-corner;
      vec4 sum = texelFetch(layers,p,0);
      float total = texelFetch(weights,p,0).r;
      if (total<=0.0) discard;
      color = vec4(sqrt(max(vec3(0.0),sum.rgb/total)),1.0-sum.a);
    }`;

  class ShellLayers {
    constructor(material) {
      this.material = material;
      this.renderer = material.renderer;
      this.gl = this.renderer.getContext();
    }
    // 3Dmol normally writes the nearest transparent depth before drawing
    // color. Collect every visible face before that pass. If the current
    // batch is not a set of solid two-sided meshes, keep both stock passes.
    static attach(material) {
      const r = material.renderer;
      if (!r.renderObjects || !r.renderBuffer || !r.setMaterialFaces || !r.getContext?.()?.createVertexArray) return null;
      const pass = new ShellLayers(material);
      const render = r.renderObjects;
      let painted = false;
      r.renderObjects = function(objects,reverse,kind,camera,lights,fog) {
        if (kind==="transparentDepth") {
          painted = pass.enabled && pass.available && pass.paint(objects,camera,fog);
          // Outlines require a depth-only draw, even after the color resolve.
          if (painted && !r._outlineEnabled) return;
        } else if (kind==="transparent" && painted) {
          painted = false;
          if (r._outlineEnabled) for (const {render,transparent:t,buffer,object} of objects) {
            if (!render || !t?.visible || !t.opacity) continue;
            r.setBlending(true);
            r.setDepthTest(t.depthTest);
            r.setDepthWrite(t.depthWrite);
            r.setMaterialFaces(t,object._modelViewMatrix.isReflected());
            r.renderBuffer(camera,lights,fog,r._outlineMaterial,buffer,object);
          }
          return;
        }
        return render.apply(this,arguments);
      };
      return pass;
    }
    get available() {
      if (this.failed) return false;
      return this.supported ??= !!this.gl.getExtension("EXT_color_buffer_float");
    }
    prepare() {
      const {gl} = this;
      if (this.vao) return;
      this.vao = gl.createVertexArray();
      if (!this.vao) throw Error("No vertex array");
      const locations = (program,names)=>Object.fromEntries(names.split(" ").map(k=>[k,gl.getUniformLocation(program,k)]));
      this.draw = linkPass(gl,shellFragment,shellVertex);
      this.locations = locations(this.draw,"projectionMatrix modelViewMatrix normalMatrix opacity fogNear fogFar "+
        "studioKey studioFinish studioLayer fogColor corner slab");
      this.resolve = linkPass(gl,shellResolve);
      this.offset = gl.getUniformLocation(this.resolve,"corner");
      gl.useProgram(this.resolve);
      gl.uniform1i(gl.getUniformLocation(this.resolve,"weights"),1);
    }
    release() {
      const {gl,tile} = this;
      if (!tile) return;
      gl.deleteTexture(tile.layers);
      gl.deleteTexture(tile.weights);
      gl.deleteFramebuffer(tile.buffer);
      this.tile = null;
    }
    dispose() {
      this.release();
      if (this.vao) this.gl.deleteVertexArray(this.vao);
      if (this.draw) this.gl.deleteProgram(this.draw);
      if (this.resolve) this.gl.deleteProgram(this.resolve);
      this.vao = this.draw = this.resolve = null;
    }
    target(width,height) {
      const {gl} = this;
      // Limit the two half-float textures to 40 MiB, even for a 4K PNG.
      const fit = n=>Math.min(2048,Math.ceil(n/128)*128);
      const w = fit(width), h = fit(height);
      if (this.tile?.w>=w && this.tile.h>=h) return this.tile;
      this.release();
      const tile = this.tile = {w,h,buffer:gl.createFramebuffer(),layers:gl.createTexture(),weights:gl.createTexture()};
      if (!tile.buffer || !tile.layers || !tile.weights) throw Error("Layer targets unavailable");
      gl.bindFramebuffer(gl.FRAMEBUFFER,tile.buffer);
      gl.activeTexture(gl.TEXTURE0);
      const attach = (texture,format,point)=>{
        gl.bindTexture(gl.TEXTURE_2D,texture);
        gl.texStorage2D(gl.TEXTURE_2D,1,format,w,h);
        gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
        gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
        gl.framebufferTexture2D(gl.FRAMEBUFFER,point,gl.TEXTURE_2D,texture,0);
      };
      attach(tile.layers,gl.RGBA16F,gl.COLOR_ATTACHMENT0);
      attach(tile.weights,gl.R16F,gl.COLOR_ATTACHMENT1);
      gl.drawBuffers([gl.COLOR_ATTACHMENT0,gl.COLOR_ATTACHMENT1]);
      if (gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE) throw Error("Layer targets incomplete");
      return tile;
    }
    paint(objects,camera,fog) {
      const {gl,renderer:r,material:m} = this;
      const surfaces = objects.filter(o=>o.render && o.transparent);
      if (!surfaces.length || !r._fb || !r._depthTexture || surfaces.some(({transparent:t,buffer:g,object:o})=>
        t.shaderID!=="lambertdouble" || t.outline || t.wireframe || t.side!==2 || !g.__webglVertexBuffer ||
        !g.__webglColorBuffer || !g.__webglNormalBuffer || !g.__webglFaceBuffer || !g.faceidx ||
        !o._modelViewMatrix?.elements || !o._normalMatrix?.elements)) return false;
      const width = r._viewportWidth, height = r._viewportHeight;
      if (!width || !height) return false;
      try {
        this.prepare();
        const {w,h,buffer,layers,weights} = this.target(width,height);
        const u = this.locations;
        // A private VAO leaves the vendor's attribute cache intact.
        gl.bindVertexArray(this.vao);
        gl.useProgram(this.draw);
        gl.uniformMatrix4fv(u.projectionMatrix,false,camera.projectionMatrix.elements);
        gl.uniform4fv(u.studioKey,m.key);
        gl.uniform4fv(u.studioFinish,m.finish);
        gl.uniform4fv(u.studioLayer,m.layer);
        gl.uniform3f(u.fogColor,fog?.color.r||0,fog?.color.g||0,fog?.color.b||0);
        gl.uniform1f(u.fogNear,fog?.near||0);
        gl.uniform1f(u.fogFar,fog?.far||0);
        gl.uniform2f(u.slab,camera.near,1/Math.max(.001,camera.far-camera.near));
        r.setDepthTest(false);
        r.setDepthWrite(false);
        r.setMaterialFaces(surfaces[0].transparent,false);
        gl.enable(gl.BLEND);
        gl.blendEquation(gl.FUNC_ADD);
        const bind = (index,handle)=>{
          gl.bindBuffer(gl.ARRAY_BUFFER,handle);
          gl.enableVertexAttribArray(index);
          gl.vertexAttribPointer(index,3,gl.FLOAT,false,0,0);
        };
        const empty = [0,0,0,1];
        for (let y=0;y<height;y+=h) for (let x=0;x<width;x+=w) {
          const dx = Math.min(w,width-x), dy = Math.min(h,height-y);
          gl.bindFramebuffer(gl.FRAMEBUFFER,buffer);
          // Keep the full projection. Clip each tile in framebuffer
          // coordinates and read opaque depth at the original pixel.
          gl.viewport(-x,-y,width,height);
          gl.scissor(0,0,dx,dy);
          gl.activeTexture(gl.TEXTURE0);
          gl.bindTexture(gl.TEXTURE_2D,r._depthTexture);
          gl.useProgram(this.draw);
          gl.uniform2i(u.corner,x,y);
          gl.clearBufferfv(gl.COLOR,0,empty);
          gl.clearBufferfv(gl.COLOR,1,empty);
          gl.blendFuncSeparate(gl.ONE,gl.ONE,gl.ZERO,gl.ONE_MINUS_SRC_ALPHA);
          for (const {transparent:t,buffer:g,object:o} of surfaces) {
            if (!t.visible || t.opacity<=0) continue;
            gl.uniform1f(u.opacity,t.opacity);
            gl.uniformMatrix4fv(u.modelViewMatrix,false,o._modelViewMatrix.elements);
            gl.uniformMatrix3fv(u.normalMatrix,false,o._normalMatrix.elements);
            bind(0,g.__webglVertexBuffer);
            bind(1,g.__webglNormalBuffer);
            bind(2,g.__webglColorBuffer);
            gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,g.__webglFaceBuffer);
            gl.drawElements(gl.TRIANGLES,g.faceidx,gl.UNSIGNED_SHORT,0);
          }
          gl.bindFramebuffer(gl.FRAMEBUFFER,r._fb);
          gl.viewport(0,0,width,height);
          gl.scissor(x,y,dx,dy);
          gl.bindTexture(gl.TEXTURE_2D,layers);
          gl.activeTexture(gl.TEXTURE1);
          gl.bindTexture(gl.TEXTURE_2D,weights);
          gl.useProgram(this.resolve);
          gl.uniform2i(this.offset,x,y);
          r.setBlending(true);
          gl.drawArrays(gl.TRIANGLES,0,3);
          gl.bindTexture(gl.TEXTURE_2D,null);
        }
        return true;
      } catch {
        this.dispose();
        this.failed = true;
        m.onSamplingError?.();
        return false;
      } finally {
        gl.bindVertexArray(null);
        gl.bindFramebuffer(gl.FRAMEBUFFER,r._fb);
        gl.useProgram(r._currentProgram);
        gl.activeTexture(gl.TEXTURE0);
        gl.bindTexture(gl.TEXTURE_2D,null);
        gl.viewport(0,0,width,height);
        gl.scissor(0,0,width,height);
      }
    }
  }

  const offsets = [[-3,1],[3,-1],[-1,-3],[1,3]];
  // Sixteenths of a pixel along each axis, sampled at the bin centers.
  // Each 4×4 cell, row and column is visited once. Opposite points cancel
  // any shift of the figure. Keep this longer sequence exclusive to PNGs.
  const printOffsets = [
    [-9,-15],[7,-13],[-1,-11],[15,-9],[-13,-7],[3,-5],[-5,-3],[11,-1],
    [-11,1],[5,3],[-3,5],[13,7],[-15,9],[1,11],[-7,13],[9,15],
  ];
  const previewFrame = new WeakMap();
  class StillSamples {
    static create(viewer, renderer, ready) {
      const gl = renderer.getContext?.();
      // After context loss the renderer exists before its first framebuffer.
      // Check the actual attachments on each draw when they are in use.
      const attributes = gl?.getContextAttributes?.();
      if (typeof renderer.setFrameBuffer!=="function" || !attributes?.preserveDrawingBuffer ||
          (renderer._bitmap && (renderer._offscreen!==gl.canvas || !renderer.getCanvas)) ||
          !viewer.camera?.projectionMatrix?.elements?.set || !viewer.scene) return null;
      const premultiplied = attributes.premultipliedAlpha ||
        (renderer._bitmap && shared.get(renderer.getCanvas().ownerDocument)==="premultiplied");
      return new StillSamples(viewer,renderer,gl,ready,premultiplied);
    }
    constructor(viewer,renderer,gl,ready,premultiplied) {
      Object.assign(this,{viewer,renderer,gl,ready,premultiplied,pass:0,bounce:0,pending:null,refined:false});
      this.canvas = renderer.getCanvas?.() || gl.canvas;
      this.shared = !!renderer._bitmap;
    }
    get indirectAvailable() {
      return !this.shared && !this.failed && !this.indirectFailed && "_depthTexture" in this.renderer;
    }
    get fineAvailable() {
      if (this.shared || this.failed || this.fineFailed) return false;
      return this.supportsFloat ??= !!this.gl.getExtension?.("EXT_color_buffer_float");
    }
    prepare(indirect=false) {
      // Resolve the unfiltered color buffer directly. Filtering each
      // subsample with FXAA as well would soften fine strokes twice.
      const gl = this.gl;
      const program = linkPass(gl,`
        precision highp float;
        precision highp int;
        uniform highp sampler2D pixels;
        uniform bool straight;
        out vec4 rgba;
        ${indirect ? indirectLight : ""}
        void main() {
          ivec2 point = ivec2(gl_FragCoord.xy);
          rgba = texelFetch(pixels,point,0);
          ${indirect ? "if (rgba.a>=0.999) rgba.rgb=reflected(rgba.rgb,point);" : ""}
          if (straight && rgba.a>0.0) rgba.rgb /= rgba.a;
        }`);
      const location = name => gl.getUniformLocation(program,name);
      return indirect ? {program,depth:location("zImage"),clip:location("viewClip"),gain:location("bounce")} :
        {program,straight:!this.premultiplied && location("straight")};
    }
    // Idle sampling spans two animation frames. Keep the current picture
    // intact until all four samples are ready, even if interrupted. A 4×
    // PNG needs no extra target. For sixteen samples, averaging directly
    // into an 8-bit buffer would accumulate visible rounding errors.
    begin(width,height,fine=false) {
      const {gl} = this;
      const buffer = gl.createFramebuffer(), texture = gl.createTexture();
      this.pending = {buffer,texture,width,height};
      if (!buffer || !texture) throw Error("Smoothing buffer unavailable");
      gl.activeTexture(gl.TEXTURE0);
      gl.bindTexture(gl.TEXTURE_2D,texture);
      try {
        gl.texStorage2D(gl.TEXTURE_2D,1,fine ? gl.RGBA16F : gl.RGBA8,width,height);
        gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
        gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
        gl.bindFramebuffer(gl.FRAMEBUFFER,buffer);
        gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,texture,0);
        if (gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)
          throw Error("Smoothing buffer incomplete");
      } finally {
        gl.bindTexture(gl.TEXTURE_2D,null);
        gl.bindFramebuffer(gl.FRAMEBUFFER,null);
      }
    }
    release() {
      if (!this.pending) return;
      this.gl.deleteFramebuffer(this.pending.buffer);
      this.gl.deleteTexture(this.pending.texture);
      this.pending = null;
    }
    resolve() {
      const {gl,renderer,pass,pending,plain} = this;
      const bounce = this.bounce && this.indirectAvailable && this.indirect;
      const previous = renderer._currentProgram;
      gl.bindFramebuffer(gl.FRAMEBUFFER,pending?.buffer ?? null);
      renderer.setDepthTest(false);
      renderer.setDepthWrite(false);
      renderer.setBlending(false);
      // Match the winding left by the regular full-screen pass.
      gl.frontFace(gl.CCW);
      gl.cullFace(gl.BACK);
      gl.useProgram((bounce || plain).program);
      try {
        if (bounce) {
          gl.activeTexture(gl.TEXTURE1);
          gl.bindTexture(gl.TEXTURE_2D,renderer._depthTexture);
          gl.uniform1i(bounce.depth,1);
          gl.uniformMatrix4fv(bounce.clip,false,this.viewer.camera.projectionMatrix.elements);
          gl.uniform2f(bounce.gain,this.bounce,pass-1);
        }
        gl.activeTexture(gl.TEXTURE0);
        gl.bindTexture(gl.TEXTURE_2D,renderer._targetTexture);
        if (!bounce && plain.straight) gl.uniform1i(plain.straight,0);
        if (pass>1) {
          // Running mean of premultiplied RGBA. Coverage and transparent
          // surfaces use precisely the same weights as the visible color.
          gl.enable(gl.BLEND);
          gl.blendEquation(gl.FUNC_ADD);
          gl.blendColor(0,0,0,1/pass);
          gl.blendFunc(gl.CONSTANT_ALPHA,gl.ONE_MINUS_CONSTANT_ALPHA);
        }
        gl.drawArrays(gl.TRIANGLES,0,3);
        if (pending && pass===this.passCount) {
          gl.bindFramebuffer(gl.FRAMEBUFFER,null);
          gl.disable(gl.BLEND);
          gl.bindTexture(gl.TEXTURE_2D,pending.texture);
          // Convert for straight-alpha presenters only once, after
          // averaging coverage, to avoid dark transparent edges.
          // The accumulated image already contains the reflected light.
          if (bounce) gl.useProgram(plain.program);
          if (plain.straight) gl.uniform1i(plain.straight,1);
          gl.drawArrays(gl.TRIANGLES,0,3);
        }
      } finally {
        if (bounce) {
          gl.activeTexture(gl.TEXTURE1);
          gl.bindTexture(gl.TEXTURE_2D,null);
          gl.activeTexture(gl.TEXTURE0);
        }
        gl.bindFramebuffer(gl.FRAMEBUFFER,null);
        gl.useProgram(previous);
        gl.disable(gl.BLEND);
        if (pass>1) {
          gl.blendColor(0,0,0,0);
          // SpritePlugin enables blending without setting the factors.
          // Restore source-over for labels on this or the next card.
          gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
        }
      }
    }
    capture(fine) {
      if (fine && this.fineAvailable && this.draw(0,printOffsets.length)) return printOffsets.length;
      return this.draw() ? offsets.length : 1;
    }
    draw(start=0,end=offsets.length) {
      const {gl,renderer,viewer} = this;
      const fine = end===printOffsets.length;
      const pattern = fine ? printOffsets : offsets, divisor = fine ? 16 : 4;
      this.passCount = pattern.length;
      if (!start) this.release();
      if (this.failed || gl.isContextLost() ||
          (!this.shared && viewer.scene.__webglSprites?.length && !renderer.sprites?.render)) return false;
      // The shared GL buffer can still be sized to a different card.
      const width = this.shared ? this.canvas.width : gl.drawingBufferWidth;
      const height = this.shared ? this.canvas.height : gl.drawingBufferHeight;
      if (!width || !height || !renderer._fb || !renderer._targetTexture) return false;
      if (start && (this.pending?.width!==width || this.pending?.height!==height)) return false;
      const p = viewer.camera.projectionMatrix.elements, base = p.slice();
      try {
        this.plain ??= this.prepare();
        if (this.bounce && this.indirectAvailable) {
          // A device may accept the simple resolve but reject the longer
          // shader. Keep smoothing and the regular lights in that case.
          try {
            if (!renderer._depthTexture) throw Error("Depth unavailable");
            this.indirect ??= this.prepare(true);
          } catch {
            this.indirectFailed = true;
            this.onError?.();
          }
        }
        if (!start && (fine || this.shared || end<pattern.length)) this.begin(width,height,fine);
        for (let i=start;i<end;i++) {
          const [x,y] = pattern[i];
          // Add a fraction of one physical pixel times the homogeneous w
          // row. This is a projection offset in either camera mode.
          for (let c=0;c<16;c+=4) {
            p[c] = base[c]+base[c+3]*x/(divisor*width);
            p[c+1] = base[c+1]+base[c+3]*y/(divisor*height);
          }
          this.pass = i+1;
          // GLViewer transfers (and clears) the shared drawing surface
          // after each paint. Present the final pass only, including pins.
          const bitmap = renderer._bitmap;
          if (bitmap && i<pattern.length-1) renderer._bitmap = null;
          try { renderer.render(viewer.scene,viewer.camera); }
          finally { if (bitmap) renderer._bitmap = bitmap; }
        }
        if (end===pattern.length) this.refined = true;
        return true;
      } catch {
        if (fine) {
          this.fineFailed = true;
          this.onError?.();
          return false;
        }
        this.failed = true;
      } finally {
        this.pass = 0;
        p.set(base);
        if (this.failed || end===pattern.length) this.release();
      }
      // A driver or renderer incompatibility must never strand the camera
      // on a subsample, or prevent the normal view or export from working.
      if (!gl.isContextLost()) {
        this.onError?.();
        renderer.render(viewer.scene,viewer.camera);
      }
      return false;
    }
    cancel() {
      clearTimeout(this.timer);
      cancelAnimationFrame(this.frame);
      this.release();
    }
    queue() {
      this.cancel();
      // A surface worker presents its completed mesh just before it marks
      // the job finished. Check readiness at idle time, not during present.
      if (this.failed || document.hidden) return;
      const pair = start => {
        this.frame = requestAnimationFrame(time=>{
          const {canvas} = this;
          if (!this.ready() || document.hidden || !canvas.isConnected ||
              canvas.checkVisibility?.()===false) return this.release();
          if (this.shared) {
            if (previewFrame.get(this.gl)===time) return pair(start);
            previewFrame.set(this.gl,time);
          }
          if (!this.draw(start,start+2)) return this.release();
          if (start===0) pair(2);
        });
      };
      this.timer = setTimeout(()=>pair(0),220);
    }
    dispose() {
      this.cancel();
      if (this.plain) this.gl.deleteProgram(this.plain.program);
      if (this.indirect) this.gl.deleteProgram(this.indirect.program);
    }
  }

  // GLViewer regenerates the models, labels and materials after a context
  // loss, but GLShape reuses its geometry. Its old WebGLBuffer handles
  // belong to a different context. Keep the CPU arrays and let the new
  // renderer upload them and own their disposal on its first frame.
  function releaseShapeBuffers(viewer, previous) {
    const dispose = previous?.onGeometryDispose?.name;
    for (const shape of viewer.shapes || []) {
      for (const geo of [shape?.geo,shape?.linegeo]) {
        if (!geo) continue;
        for (const group of geo.geometryGroups || []) {
          for (const key of Object.keys(group)) {
            if (/^__webgl\w+Buffer$/.test(key)) delete group[key];
          }
        }
        if (geo.__webglInit) {
          delete geo.__webglInit;
          const handler = geo.listeners?.dispose?.find(f => dispose && f.name==="bound "+dispose);
          if (handler) geo.removeEventListener("dispose",handler);
        }
      }
    }
  }

  class StructureLighting {
    static canDisplay(doc=document) {
      if (displays.has(doc)) return displays.get(doc);
      try { displayCanvas(doc,true); return true; }
      catch { return false; }
    }
    static createViewer(mol,target,options,dedicated=true) {
      const doc=target.ownerDocument;
      if (!dedicated && (!doc.defaultView || sharedPreview(doc)))
        return initialize(()=>mol.createViewer(target,options),doc.defaultView || window);
      const config={...options,precision:"highp",antialias:true,upscale:dedicated,cartoonQuality:16,
        canvas:displayCanvas(doc),row:0,col:0,rows:1,cols:1};
      return initialize(()=>mol.createViewer(target,config),doc.defaultView || window);
    }
    constructor(viewer,restore) {
      this.viewer = viewer;
      // 3Dmol loads these mutable uniform values on every paint. Moving a
      // light requires neither a new shader nor rebuilding a model.
      this.key = [0,0,1,1];
      this.finish = [1,0,0,0];
      this.layer = [0,0,0,0];
      this.contact = [0,0,0,0];
      this.revision = 0;
      this.install();
      // A lost context makes 3Dmol replace its canvas during resize. Set up
      // the new renderer before it recompiles the current scene's materials.
      const config=viewer.getConfig?.();
      const dedicated=!!config?.canvas;
      const doc=config?.canvas?.ownerDocument || viewer.container?.ownerDocument;
      if (restore && config && doc && viewer.setupRenderer) {
        const setup=viewer.setupRenderer.bind(viewer);
        viewer.setupRenderer=()=>{
          if (dedicated) config.canvas ??= displayCanvas(doc);
          // resize() resets alpha from the original options after setup.
          // setBackgroundColor changes only the live renderer.
          config.backgroundAlpha=this.renderer._clearAlpha ?? config.backgroundAlpha;
          initialize(setup,doc.defaultView || window);
          releaseShapeBuffers(viewer,this.renderer);
          this.install();
          restore();
        };
      }
    }
    get adapter() { return this.device ??= adapterName(this.renderer?.getContext?.()); }
    install() {
      const renderer = this.viewer.getRenderer?.();
      if (this.renderer === renderer) return;
      this.samples?.dispose();
      this.samples = null;
      this.layers?.dispose();
      this.layers = null;
      this.renderer = renderer;
      this.device = null;
      this.available = this.contacts = false;
      // The vendor draws front labels directly on the display after the
      // scene pass. Draw them only on complete frames, including on a
      // dedicated canvas where the intermediate images stay on screen.
      if (renderer?.sprites?.render) {
        const paint = renderer.sprites.render, lighting = this;
        renderer.sprites.render = function(scene,camera,w,h,front) {
          if (front && scene.__webglSprites?.length) {
            const pass = lighting.samples?.pass;
            if (pass && pass<lighting.samples.passCount) return;
            lighting.placeLabels?.(scene.__webglSprites,camera,w,h,renderer.devicePixelRatio || 1);
          }
          return paint.apply(this,arguments);
        };
      }
      if (renderer && (this.viewer.getConfig?.().canvas || renderer._bitmap) && renderer.setClearColorHex) {
        // The page or the export canvas paints the backdrop. Never leak its
        // RGB into zero-alpha texels, even on the GPU desktop compositor.
        // GLViewer still receives the chosen colour for its depth fog.
        const clear = renderer.setClearColorHex;
        renderer.setClearColorHex = function(color,alpha) {
          return clear.call(this,alpha===0 ? 0 : color,alpha);
        };
        // The transparent object pass already composites into the target
        // texture. Copy that result once, without applying its alpha twice.
        const present = renderer.renderFrameBuffertoScreen;
        if (present && renderer.setBlending && !renderer.isWebGL1()) {
          const samples = this.samples = StillSamples.create(this.viewer,renderer,()=>this.canRefine?.());
          if (samples) samples.onError = () => this.onSamplingError?.();
          renderer.renderFrameBuffertoScreen = function() {
            if (samples?.pass) return samples.resolve();
            this.setBlending(false);
            const result = present.call(this);
            if (samples) {
              samples.refined = false;
              samples.queue();
            }
            return result;
          };
        }
      }
      if (!renderer || renderer.isWebGL1?.() !== false || !renderer.buildProgram) return;
      const surface = meshProgram(false);
      const instanced = meshProgram(true);
      const original = renderer.buildProgram;
      // Unlike material uniforms, the bundled depth pass uploads only its
      // built-in uniforms. Bind our value once per changed light and put
      // back the renderer's program before it starts drawing geometry.
      const lights = this;
      const shading = renderer.setShading;
      let pass, location, uploaded = -1;
      this.contacts = !!(shading && renderer.getContext && "_currentProgram" in renderer);
      if (this.contacts) renderer.setShading = function(...args) {
        if (location!=null && uploaded!==lights.revision) {
          const gl = this.getContext(), previous = this._currentProgram;
          gl.useProgram(pass);
          try {
            gl.uniform4fv(location,lights.contact);
            uploaded = lights.revision;
          } finally { gl.useProgram(previous); }
        }
        return shading.apply(this,args);
      };
      const settings = {studioKey:this.key,studioFinish:this.finish,studioLayer:this.layer};
      // Use the renderer's normal program cache, attribute bindings, AO
      // pass and disposal path. Limit the adapter to this renderer instance.
      renderer.buildProgram = function(fragmentShader,vertexShader,values,flags) {
        if (values.projinv && values.total_strength && values.radius &&
            fragmentShader.includes("sampler2D depthmap") && vertexShader.includes("vTexCoords")) {
          const program = original.call(this,contactShadows,vertexShader,values,flags);
          if (lights.contacts && pass!==program) {
            pass = program;
            location = pass && this.getContext().getUniformLocation(pass,"contactLight");
            uploaded = -1;
          }
          return program;
        }
        let program;
        if (values.directionalLightDirection && !flags.wireframe) {
          if (flags.fragdepth) {
            program = analytical({fragmentShader,vertexShader},fragmentShader.includes("vec3 cameraPos"));
          } else if (vertexShader.includes("varying vec3 vLightFront;")) {
            program = vertexShader.includes("attribute vec3 offset;") ? instanced : surface;
          }
        }
        if (!program) return original.call(this,fragmentShader,vertexShader,values,flags);
        for (const [name,value] of Object.entries(settings)) values[name] = {type:"f4",value};
        return original.call(this,program.fragmentShader,program.vertexShader,values,flags);
      };
      if (this.viewer.getConfig?.().canvas) {
        reuseFrameTargets(renderer);
        this.layers = ShellLayers.attach(this);
      }
      this.available = true;
    }
    update(state,pixelScale=1) {
      this.install();
      if (this.samples) this.samples.bounce = (state.bounce || 0)*0.012;
      if (this.layers) {
        this.layers.enabled = state.style==="glass" && state.layered;
        if (!this.layers.enabled) this.layers.release();
      }
      const angle = state.azimuth*Math.PI/180;
      this.key.splice(0,4,Math.cos(angle)*.78,Math.sin(angle)*.78,Math.sqrt(1-.78**2),state.key/100);
      const strength = 0.53*(state.contact || 0)/100*Math.min(1,state.key/100);
      const next = [this.key[0]*strength,this.key[1]*strength,this.key[2]*strength,state.occlusion ? 0 : 1];
      if (next.some((v,i)=>v!==this.contact[i])) {
        this.contact = next;
        this.revision++;
      }
      this.finish.splice(0,4,state.fill/100,state.rim/100,state.gloss/100,state.cel ? 1 : 0);
      // The mesh shader measures edge distance in framebuffer pixels.
      // Negative values adjust fill light and are independent of resolution.
      const stroke = strokes[state.style] ?? 0;
      this.layer.splice(0,4,stroke>0 ? stroke*pixelScale : stroke,
        state.style==="glass" ? 1 : 0,state.depth/100,state.background==="paper" ? 1 : 0);
    }
  }
  window.StructureLighting = StructureLighting;
})();
