// Per-viewer WebGL2 materials. The geometry, depth reconstruction, atom
// identities and hit tests remain 3Dmol's. No global shader is modified.
(() => {
  "use strict";

  const uniforms = `
    uniform vec4 studioKey;       // xyz direction, intensity
    uniform vec4 studioFinish;    // fill, rim, gloss, cel shading
    uniform vec4 studioLayer;     // mesh width or fine-stroke fill, glass, depth, paper
    uniform vec4 studioSurface;   // shading model, roughness, metallic fraction, exposure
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
    // Compare depths from the key light's viewpoint. Sample at pixel
    // centers and correct for receiver slope before comparing depths.
    uniform highp sampler2D lampDepth;
    uniform mat4 lampClip;
    uniform vec3 lampOptions;
    float lampGap(vec3 origin, vec2 delta, vec2 slope, float bias) {
      float stepSize=lampOptions.y;
      vec2 uv=(floor((origin.xy+delta)/stepSize)+0.5)*stepSize;
      float correction=dot(slope,uv-origin.xy);
      return origin.z+correction-bias-texture2D(lampDepth,uv).r;
    }
    float lampVisibility(vec3 p,vec3 normal,float noise) {
      if (lampOptions.x<=0.0) return 1.0;
      vec3 pos=(lampClip*vec4(p,1.0)).xyz*0.5+0.5;
      if (any(lessThanEqual(pos,vec3(0.0))) || any(greaterThanEqual(pos,vec3(1.0)))) return 1.0;
      vec3 n=normalize(mat3(lampClip)*normal);
      float incidence=-n.z;
      if (incidence<=0.09) return 1.0;
      float texel=lampOptions.y;
      vec2 slope=n.xy/max(0.28,incidence);
      float bias=texel*(0.70+1.4*(1.0-incidence));
      float theta=6.2831853*noise;
      vec2 dir=vec2(cos(theta),sin(theta));
      mat2 turn=mat2(-0.737369,0.67549,-0.67549,-0.737369);
      float count=0.0, distanceSum=0.0;
      for (int i=0;i<8;i++) {
        float gap=lampGap(pos,dir*(float(i)*0.52*texel),slope,bias);
        if (gap>0.0) {distanceSum+=gap;count+=1.0;}
        dir=turn*dir;
      }
      float spread=clamp(distanceSum/max(1.0,count)*lampOptions.z,1.25*texel,0.012);
      float blocked=0.0;
      for(int i=0;i<20;i++) {
        float t=sqrt((float(i)+0.5)/20.0);
        float gap=lampGap(pos,dir*(t*spread),slope,bias);
        blocked+=smoothstep(0.0,0.5*texel,gap);
        dir=turn*dir;
      }
      return 1.0-lampOptions.x*smoothstep(0.09,0.64,incidence)*(blocked/20.0);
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
      // Contact and lamp shadows describe the same light. Do not darken
      // twice when both projections see the same obstruction.
      float key=min(keyVisibility(p,normal,up,noise),lampVisibility(p,normal,noise));
      gl_FragDepthEXT = clamp(visibility*key,0.17,1.0);
    }
  `;

  const shade = `
    // GGX with height-correlated Smith visibility and Schlick Fresnel.
    // Fold the source's angular size into the lobe to soften small highlights
    // on the projected bonds. Intensities are relative to a Lambertian white.
    vec3 panelLight(vec3 N, vec3 V, vec3 L, vec3 diffuse, vec3 f0, float width) {
      float nl = max(dot(N,L),0.0);
      if (nl<=0.0) return vec3(0.0);
      vec3 H = normalize(V+L);
      float nv = max(0.001,dot(N,V));
      float nh = clamp(dot(N,H),0.0,1.0);
      float vh = clamp(dot(V,H),0.0,1.0);
      float alpha = studioSurface.y*studioSurface.y;
      float a2 = mix(alpha*alpha,1.0,width*width);
      float d = 1.0+(a2-1.0)*nh*nh;
      float distribution = a2/(d*d);
      float gV = nl*sqrt(nv*nv*(1.0-a2)+a2);
      float gL = nv*sqrt(nl*nl*(1.0-a2)+a2);
      float visibility = 0.5/max(0.0001,gL+gV);
      vec3 fresnel = f0+(1.0-f0)*pow(1.0-vh,5.0);
      return ((1.0-fresnel)*diffuse+fresnel*(distribution*visibility))*nl;
    }
    vec3 finishColor(vec3 base, vec3 N, vec3 V, float visibility) {
      vec3 albedo = mix(base/12.92,pow((base+0.055)/1.055,vec3(2.4)),step(vec3(0.04045),base));
      float metallic = studioSurface.z;
      float roughness = studioSurface.y;
      vec3 diffuse = albedo*(1.0-metallic);
      vec3 f0 = mix(vec3(0.01+0.105*studioFinish.z),albedo*(0.58+0.42*studioFinish.z),metallic);
      vec3 key = panelLight(N,V,studioKey.xyz,diffuse,f0,0.16);
      vec3 fill = panelLight(N,V,normalize(vec3(0.81,-0.18,0.57)),diffuse,f0,0.48);
      vec3 rim = panelLight(N,V,normalize(vec3(0.64,0.68,-0.35)),diffuse,f0,0.31);
      vec3 light = vec3(1.04,1.0,0.94)*studioKey.w*key;
      light += vec3(0.72,0.86,1.0)*(0.49*studioFinish.x)*fill;
      light += vec3(0.65,0.85,1.0)*(0.88*studioFinish.y)*rim;

      // Broad sky, floor and reflected horizon. This is an analytic
      // studio environment, independent of the presentation backdrop.
      float sky = clamp(0.5*N.y+0.5,0.0,1.0);
      vec3 ambient = mix(vec3(0.11,0.09,0.10),vec3(0.34,0.41,0.48),sky);
      vec3 R = reflect(-V,N);
      float horizon = smoothstep(-0.16-roughness,0.18+roughness,R.y);
      vec3 env = mix(vec3(0.11,0.10,0.11),vec3(0.40,0.52,0.68),horizon);
      float edge = 1.0-clamp(dot(V,N),0.0,1.0);
      vec3 reflectance = f0+(max(f0,vec3(1.0-roughness))-f0)*pow(edge,5.0);
      float ambientLevel = 0.26+0.86*studioFinish.x;
      light += ambientLevel*(ambient*diffuse+env*reflectance);
      // Preserve a small amount of light in deeply occluded areas.
      light *= mix(0.08,1.0,visibility*(0.35+0.65*visibility))*studioSurface.w;
      vec3 highlights = max(vec3(0.0),light-0.63);
      light = min(light,vec3(0.63))+0.37*highlights/(highlights+0.37);
      return mix(12.92*light,1.055*pow(max(light,vec3(0.0)),vec3(1.0/2.4))-0.055,step(vec3(0.0031308),light));
    }
    vec3 classicColor(vec3 base,vec3 N,vec3 V,float edge,float visibility) {
      vec3 L = studioKey.xyz;
      vec3 H = normalize(L+V);
      float key = max(0.0,dot(L,N));
      float fill = max(0.0,dot(N,vec3(0.81,-0.14,0.57)));
      float sky = N.y*0.5+0.5;
      float rim = pow(max(0.0,dot(N,vec3(0.64,0.68,-0.35))),2.0);
      float gloss = studioFinish.z;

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
      color *= studioSurface.w;
      vec3 bright = max(color-vec3(0.72),vec3(0.0));
      return sqrt(min(vec3(0.72),color)+0.28*bright/(bright+0.28));
    }
    vec4 studioColor(vec3 base,vec3 normal,vec3 eye,float alpha,float wire,bool twoSided) {
      // Keep the unlit palette intact even on glass and white backgrounds.
      // A mesh still needs its structural ink to show the triangle edges.
      if (studioSurface.x>1.5) {
        if (wire>=0.0) base = mix(vec3(0.015,0.04,0.09),base,wire);
        return vec4(base,clamp(alpha,0.0,1.0));
      }
      // Orthographic rays stay parallel, including when focusing moves the
      // eye plane through the model. Only meshes need back-face lighting.
      vec3 V = projectionMatrix[3][3]>0.5 ? vec3(0.0,0.0,1.0) : normalize(eye);
      vec3 N = normalize(normal);
      if (twoSided && dot(N,V)<0.0) N = -N;
      float edge = 1.0-clamp(dot(N,V),0.0,1.0);
      float visibility = 1.0;
      #ifdef SHADED
        vec2 uv = gl_FragCoord.xy/vec2(textureSize(shading,0));
        visibility = clamp(texture2D(shading,uv).r,0.0,1.0);
      #endif
      vec3 color = studioSurface.x>0.5 ?
        finishColor(max(vec3(0.0),base),N,V,visibility) : classicColor(base,N,V,edge,visibility);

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
      // Distribute fractional RGBA8 levels over a fixed 4×4 Bayer tile.
      // One threshold for RGB preserves neutrals. Keep it stationary across
      // shadow passes, frames and restarts, without quantizing transparent
      // layers before compositing or altering the unlit palette above.
      if (alpha>=1.0) {
        ivec2 p = ivec2(gl_FragCoord.xy);
        int rank = ((p.x^p.y)&1)*8+(p.y&1)*4+((p.x^p.y)&2)+(p.y&2)/2;
        color = floor(color*255.0+(float(rank)+0.5)/16.0)/255.0;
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

  // Recover the ray from the true sample center. Interpolating fragment
  // positions from the quad's rounded vertices can shift a silhouette.
  // vWidth and vHeight are set on every draw by the WebGL 2 renderer.
  const cameraRay = `
    uniform float vWidth;
    uniform float vHeight;
    vec3 samplePlane(float z,out vec3 dir) {
      vec2 ndc=gl_FragCoord.xy*(2.0/vec2(vWidth,vHeight))-1.0;
      vec2 scale=vec2(projectionMatrix[0][0],projectionMatrix[1][1]);
      if (projectionMatrix[3][3]==0.0) {
        dir=normalize(vec3((ndc+projectionMatrix[2].xy)/scale,-1.0));
        return dir*(z/dir.z);
      }
      dir=vec3(0.0,0.0,-1.0);
      return vec3((ndc-projectionMatrix[3].xy)/scale,z);
    }
  `;
  function exactProgram(vertex,fragment) {
    // A single primitive shares its endpoints and radius at every corner.
    const flat=source=>source.replace(/varying (?:vec3 (?:p[12]|center)|float (?:r|rval));/g,m=>"flat "+m);
    return {vertexShader:flat(vertex),fragmentShader:flat(fragment.replace("void main(",cameraRay+"void main("))};
  }

  // The stock stick quad uses a cross product that vanishes end-on.
  // Bound the projected segment by the larger endpoint disc, then intersect
  // in a local frame. A parallel ray can hit a cap even with no side hit.
  function cylinderProjection(fragmentShader,vertexShader,outline) {
    const from=vertexShader.indexOf("vec3 norm = to.xyz-pt.xyz;");
    const to=vertexShader.indexOf(outline ? "vLight = vec3(" : "vec4 lDirection =",from);
    const start=fragmentShader.indexOf("vec3 pos = cposition;");
    const end=fragmentShader.indexOf("vec4 clipPos =",start);
    if (from<0 || to<0 || start<0 || end<0 || !vertexShader.includes("attribute float radius;") ||
        (outline && !vertexShader.includes("float scale ="))) return null;
    const quad=`
      bool perspective=projectionMatrix[3][3]==0.0;
      vec2 a=p1.xy, b=p2.xy;
      float z=min(-p1.z,-p2.z);
      ${outline ? `if (outlineMaxPixels>0.0 && vWidth>0.0) {
        float pixel=(perspective ? max(0.0,z) : 1.0)/(vWidth*abs(projectionMatrix[0][0]));
        r=min(r,abs(scale*radius)+pixel*outlineMaxPixels);
      }` : ""}
      float bound=r;
      if (perspective && z>r) {
        a*=z/(-p1.z);
        b*=z/(-p2.z);
        // A ray tangent to the nearer cap, at the largest off-axis
        // distance of either endpoint, bounds both projected radii.
        float q=(z-r)*(z+r), rho=max(length(a),length(b));
        bound=r*(z*sqrt(q+rho*rho)+rho*r)/q;
      }
      // Leave the silhouette to the analytic hit test, even when the
      // quad itself rounds inward on the rasterizer's subpixel grid.
      bound*=1.003;
      vec2 delta=b-a;
      vec2 axis=dot(delta,delta)>1.e-15 ? normalize(delta) : vec2(1.0,0.0);
      vec2 corner=vec2(axis.y,-axis.x)*sign(radius)-axis;
      vec2 point=color.z>=0.0 ? a+bound*corner : b-bound*corner;
      cposition=vec3(point,-z);
      gl_Position=projectionMatrix*vec4(cposition,1.0);
    `;
    const ray=`
      vec3 dir;
      vec3 plane=samplePlane(max(p1.z,p2.z),dir);
      vec3 rod=p2-p1;
      float size=length(rod);
      vec3 axis=rod/max(1.e-10,size);
      vec3 side=cross(dir,axis);
      float slope=dot(side,side);
      vec3 qi, norm;
      bool cap=true;
      vec3 center=dot(dir,rod)>0.0 ? p1 : p2;
      if (slope>1.e-12) {
        vec3 offset=plane-p1;
        float separation=dot(side,offset);
        float gap=r*r*slope-separation*separation;
        if (gap<0.0) discard;
        float t=-(dot(offset,cross(axis,side))+sqrt(gap))/slope;
        vec3 hit=offset+t*dir;
        float axial=dot(hit,axis);
        cap=axial<0.0 || axial>size;
        center=axial<0.0 ? p1 : p2;
        qi=p1+hit;
        norm=normalize(hit-axial*axis);
      }
      if (cap) {
        vec3 offset=plane-center;
        vec3 foot=offset-dot(dir,offset)*dir;
        float span=r*r-dot(foot,foot);
        if (span<0.0) discard;
        vec3 hit=foot-sqrt(span)*dir;
        qi=center+hit;
        norm=normalize(hit);
      }
    `;
    return exactProgram(vertexShader.slice(0,from)+quad+vertexShader.slice(to),
      fragmentShader.slice(0,start)+ray+fragmentShader.slice(end));
  }

  // The library's sphere billboard uses a parallel ray in both projections.
  // In a perspective camera the depth of an off-axis sphere then describes
  // a different surface from the one seen by a light. Project the extrema
  // of each tangent cone and solve the eye ray in sphere-local coordinates
  // to avoid subtracting two large, nearly equal camera distances.
  function sphereProjection(fragmentShader,vertexShader,outline) {
    const first=fragmentShader.indexOf("float lensqr = dot(mapping,mapping);");
    const end=fragmentShader.indexOf("vec4 clipPos =",first);
    const last=vertexShader.lastIndexOf("}");
    if (first<0 || end<0 || last<0 || !vertexShader.includes("varying float rval;") ||
        !vertexShader.includes("varying vec3 center;") || !vertexShader.includes("attribute vec3 normal;")) return null;
    const quad = `
      float d=-center.z;
      if (projectionMatrix[3][3]==0.0 && d>rval) {
        float denom=(d-rval)*(d+rval);
        vec2 offset=center.xy*(rval*rval/denom);
        vec2 extent=(d*rval/denom)*sqrt(denom+center.xy*center.xy);
        mapping=offset+sign(normal.xy)*extent*1.003;
      } else mapping=sign(normal.xy)*rval*1.003;
      gl_Position=projectionMatrix*vec4(center+vec3(mapping,0.0),1.0);
    `;
    const ray = `
      vec3 dir;
      vec3 plane=samplePlane(center.z,dir)-center;
      vec3 closest=plane-dir*dot(dir,plane);
      float span=rval*rval-dot(closest,closest);
      if (span<0.0) discard;
      vec3 hit=closest-dir*sqrt(span);
      vec3 cameraPos=center+hit;
      ${outline ? "cameraPos.z-=outlinePushback;" : ""}
    `;
    const tail=fragmentShader.slice(end).replace("normalize(vec3(mapping.x,mapping.y,z))","normalize(hit)");
    return exactProgram(vertexShader.slice(0,last)+quad+vertexShader.slice(last),
      fragmentShader.slice(0,first)+ray+tail);
  }

  // Retain the library's depth conversion and clipping.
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

  function guardViewport(viewer) {
    // GLViewer binds its own resize listeners in the constructor. They
    // still run while a background tab or folded panel has no layout.
    // Preserve the last complete framebuffer and projection. GLViewer's
    // next positive resize calls updateSize and show with the new shape.
    if (!viewer?.updateSize || !viewer.show) return viewer;
    for (const key of ["updateSize","show"]) {
      const implement = viewer[key];
      viewer[key] = function(...args) {
        if (this.WIDTH>0 && this.HEIGHT>0) return implement.apply(this,args);
      };
    }
    return viewer;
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
  function reuseFrameTargets(renderer,hasVisibilityPass) {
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
      // A viewer can render immediately, before its first ResizeObserver
      // callback. Replace the vendor's initial visibility program then too.
      if (hasVisibilityPass && (!program || this._AOshader!==program)) this.initFrameBuffer();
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
        "studioKey studioFinish studioLayer studioSurface fogColor corner slab");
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
      // Full precision keeps thin shells from changing colour with draw
      // order. Rendering to a float texture and blending into it require
      // different extensions. Keep the two targets within 40 MiB in either
      // mode, including rectangular viewports and the last partial tile.
      const full = this.full ??= !!gl.getExtension("EXT_float_blend");
      const fit = n=>Math.min(2048,Math.ceil(n/128)*128);
      let w = fit(width), h = fit(height);
      if (full && w*h>2048*1024) {
        const limit = n=>Math.floor(2048*1024/n/128)*128;
        if (w<=1408) h = limit(w);
        else if (h<=1408) w = limit(h);
        else w = h = 1408;
      }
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
      attach(tile.layers,full ? gl.RGBA32F : gl.RGBA16F,gl.COLOR_ATTACHMENT0);
      attach(tile.weights,full ? gl.R32F : gl.R16F,gl.COLOR_ATTACHMENT1);
      gl.drawBuffers([gl.COLOR_ATTACHMENT0,gl.COLOR_ATTACHMENT1]);
      if (gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE) {
        if (!full) throw Error("Layer targets incomplete");
        this.release();
        this.full = false;
        return this.target(width,height);
      }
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
        gl.uniform4fv(u.studioSurface,m.surface);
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
        uniform int samples;
        out vec4 rgba;
        ${indirect ? indirectLight : ""}
        void main() {
          ivec2 point = ivec2(gl_FragCoord.xy);
          rgba = texelFetch(pixels,point,0);
          ${indirect ? "if (rgba.a>=0.999) rgba.rgb=reflected(rgba.rgb,point);" : ""}
          // Half floats represent every integer from -2048 to 2048.
          // Center each byte so even 16 samples fit exactly. Reflected
          // light has fractional values and keeps its sub-byte detail.
          if (samples<0) {
            rgba = ${indirect ? "rgba*255.0" : "floor(rgba*255.0+0.5)"} - 127.0;
            return;
          }
          if (samples>0) {
            rgba = rgba/float(samples)+127.0;
            if (straight && rgba.a>0.0) rgba.rgb *= 255.0/rgba.a;
            rgba = floor(rgba+0.5)/255.0;
            return;
          }
          if (straight && rgba.a>0.0) rgba.rgb /= rgba.a;
        }`);
      const location = name => gl.getUniformLocation(program,name);
      const pass = {program,samples:location("samples")};
      return indirect ? {...pass,depth:location("zImage"),clip:location("viewClip"),gain:location("bounce")} :
        {...pass,straight:!this.premultiplied && location("straight")};
    }
    // Idle sampling spans two animation frames. Keep the current picture
    // intact until all four samples are ready, even if interrupted.
    begin(width,height,wide) {
      const {gl} = this;
      const buffer = gl.createFramebuffer(), texture = gl.createTexture();
      this.pending = {buffer,texture,width,height,wide};
      if (!buffer || !texture) throw Error("Smoothing buffer unavailable");
      gl.activeTexture(gl.TEXTURE0);
      gl.bindTexture(gl.TEXTURE_2D,texture);
      try {
        gl.texStorage2D(gl.TEXTURE_2D,1,wide ? gl.RGBA16F : gl.RGBA8,width,height);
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
      const shader=bounce || plain;
      gl.useProgram(shader.program);
      try {
        gl.uniform1i(shader.samples,pending?.wide ? -1 : 0);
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
          // Add the samples directly in a float buffer. A low-memory
          // target still uses a running mean of premultiplied RGBA.
          gl.enable(gl.BLEND);
          gl.blendEquation(gl.FUNC_ADD);
          if (pending?.wide) gl.blendFunc(gl.ONE,gl.ONE);
          else {
            gl.blendColor(0,0,0,1/pass);
            gl.blendFunc(gl.CONSTANT_ALPHA,gl.ONE_MINUS_CONSTANT_ALPHA);
          }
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
          gl.uniform1i(plain.samples,pending.wide ? this.passCount : 0);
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
    capture(fine,still=false) {
      if (fine && this.fineAvailable && this.draw(0,printOffsets.length)) return printOffsets.length;
      return this.draw(0,offsets.length,still) ? offsets.length : 1;
    }
    draw(start=0,end=offsets.length,still=false) {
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
        if (!start) {
          const idle=end<pattern.length;
          // Limit the optional 4× target to 32 MiB. Movies keep the
          // allocation-free path and shared previews keep basic smoothing.
          if (fine) this.begin(width,height,true);
          else if ((idle || still) && width*height<=4194304 && !this.limited && this.fineAvailable) {
            try { this.begin(width,height,true); }
            catch {
              this.release();
              this.limited=true;
            }
          }
          if (!this.pending && (this.shared || idle)) this.begin(width,height,false);
        }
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
        if (end===pattern.length) {
          this.refined = true;
          this.resumeRefinement = false;
        }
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

  // The renderer removes each child mesh when its model is restyled.
  // The model itself can be a group with no geometry to dispose. Reclaim
  // detached buffers after additions and removals are both processed, so
  // a mesh shared with a replacement node keeps its storage.
  function disposeRemovedBuffers(renderer) {
    const init=renderer?.initWebGLObjects, gl=renderer?.getContext?.();
    if (!init || !gl?.deleteBuffer || !renderer.disableAttributes) return;
    const owned=new WeakSet();
    renderer.initWebGLObjects=function(scene) {
      const added=scene.__objectsAdded?.length;
      const removed=scene.__objectsRemoved?.length &&
        scene.__objectsRemoved.filter(node=>node.__webglInit && node.geometry?.geometryGroups?.length);
      const result=init.apply(this,arguments);
      if ((!added && !removed?.length) || !scene.__webglObjects) return result;
      const retired=new Set();
      for (const node of removed || []) {
        for (const group of node.geometry.geometryGroups) retired.add(group);
        // A reused node must reinitialize its buffers on the next attach.
        delete node.__webglInit;
      }
      for (const {buffer} of scene.__webglObjects) {
        retired.delete(buffer);
        if (added && buffer?.__webglVertexBuffer) owned.add(buffer.__webglVertexBuffer);
      }
      // A screen pass can be the first draw after a scene is emptied.
      // Unbind retired attributes even when no geometry replaces them.
      if (retired.size) {
        this.disableAttributes();
        this._currentGeometryGroupHash=-1;
      }
      for (const group of retired) {
        // A new context can inherit a pending removal from the lost one.
        if (!owned.delete(group.__webglVertexBuffer)) continue;
        releaseGroup(group,gl);
        if (this.info?.memory?.geometries>0) this.info.memory.geometries--;
      }
      return result;
    };
  }

  function releaseGroup(group,gl) {
    for (const key of Object.keys(group)) {
      if (!/^__webgl\w+Buffer$/.test(key)) continue;
      if (gl && group[key]) gl.deleteBuffer(group[key]);
      delete group[key];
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
        for (const group of geo.geometryGroups || []) releaseGroup(group);
        if (geo.__webglInit) {
          delete geo.__webglInit;
          const handler = geo.listeners?.dispose?.find(f => dispose && f.name==="bound "+dispose);
          if (handler) geo.removeEventListener("dispose",handler);
        }
      }
    }
  }

  // Fit an orthographic light camera to the displayed model. Both axes
  // and depth have the same world scale, making the filter independent of
  // viewport, projection, temporary jitter and PNG tiling.
  function lampBounds(atoms) {
    if (!atoms?.length) return null;
    let ax=Infinity,ay=Infinity,az=Infinity,bx=-Infinity,by=-Infinity,bz=-Infinity;
    for (const {x,y,z} of atoms) {
      ax=Math.min(ax,x); ay=Math.min(ay,y); az=Math.min(az,z);
      bx=Math.max(bx,x); by=Math.max(by,y); bz=Math.max(bz,z);
    }
    const x=(ax+bx)/2,y=(ay+by)/2,z=(az+bz)/2;
    let r2=0;
    for (const a of atoms) r2=Math.max(r2,(a.x-x)**2+(a.y-y)**2+(a.z-z)**2);
    if (!Number.isFinite(r2)) return null;
    return {x,y,z,radius:Math.sqrt(r2)+3.5};
  }

  // The lamp moves over the front hemisphere. Use the shortest rotation
  // from +Z instead of a fixed up vector, which flips at the poles.
  function lampBasis([x,y,z]) {
    const f=1/(1+z);
    return [[1-f*x*x,-f*x*y,-x],[-f*x*y,1-f*y*y,-y],[x,y,z]];
  }

  class LampDepth {
    constructor(owner) {
      this.owner = owner;
      this.renderer = owner.renderer;
      this.gl = this.renderer.getContext();
    }
    get available() { return !this.failed; }
    prepare(size) {
      if (this.size===size) return;
      this.release();
      const gl=this.gl;
      this.depth = gl.createTexture();
      this.target = gl.createFramebuffer();
      if (!this.depth || !this.target) throw Error("Light buffer allocation failed");
      gl.activeTexture(gl.TEXTURE6);
      gl.bindTexture(gl.TEXTURE_2D,this.depth);
      gl.texStorage2D(gl.TEXTURE_2D,1,gl.DEPTH_COMPONENT24,size,size);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
      gl.bindTexture(gl.TEXTURE_2D,null);
      gl.activeTexture(gl.TEXTURE0);
      gl.bindFramebuffer(gl.FRAMEBUFFER,this.target);
      gl.drawBuffers([gl.NONE]);
      gl.readBuffer(gl.NONE);
      gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.DEPTH_ATTACHMENT,gl.TEXTURE_2D,this.depth,0);
      if (gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)
        throw Error("No compatible light depth format");
      this.size=size;
    }
    camera(reference,source,bounds) {
      const Matrix = source.projectionMatrix.constructor;
      const {x,y,z,radius}=bounds;
      const [u,v,w]=lampBasis(this.owner.key);
      const world=this.owner.viewer.modelGroup?.matrixWorld || reference.matrixWorld;
      const p=new Matrix().multiplyMatrices(source.matrixWorldInverse,world).elements;
      const cx=p[0]*x+p[4]*y+p[8]*z+p[12];
      const cy=p[1]*x+p[5]*y+p[9]*z+p[13];
      const cz=p[2]*x+p[6]*y+p[10]*z+p[14];
      const shift=([a,b,c])=>-a*cx-b*cy-c*cz;
      const local=new Matrix();
      local.elements.set([u[0],v[0],w[0],0,u[1],v[1],w[1],0,u[2],v[2],w[2],0,
        shift(u),shift(v),shift(w)-radius-1,1]);
      const matrixWorldInverse=new Matrix().multiplyMatrices(local,source.matrixWorldInverse);
      const projectionMatrix=new Matrix().makeOrthographic(-radius,radius,radius,-radius,1,2*radius+1);
      return {projectionMatrix,matrixWorldInverse};
    }
    draw(scene,source) {
      const {renderer:r,gl,owner}=this;
      if (!owner.cast || this.failed || !r._fb || !owner.bounds) return false;
      // All passes of a still have the same geometry and light. Only the
      // main camera projection varies for anti-aliasing.
      if (this.ready && owner.samples?.pass>1) return true;
      this.ready=false;
      // Match the library's first opaque object. Its model space is used
      // for position reconstruction by the visibility shader.
      const reference=scene.__webglObjects.find(i=>i.render && i.opaque)?.object;
      const casters=scene.__webglObjects.filter(i=>i.render && i.opaque?.visible &&
        i.opaqueDepth && !i.opaque.wireframe);
      if (!reference || !casters.length) return false;
      const outline=r._outlineEnabled;
      // The only additional target is a depth map, at most 16 MiB.
      const width=r._viewportWidth, height=r._viewportHeight;
      const size=Math.min(width,height)>=1200 ? 2048 : 1024;
      try {
        const camera=this.camera(reference,source,owner.bounds);
        this.prepare(size);
        gl.bindFramebuffer(gl.FRAMEBUFFER,this.target);
        // The lamp samples a square map even on a rectangular display.
        r._viewportWidth=r._viewportHeight=size;
        gl.viewport(0,0,size,size);
        gl.scissor(0,0,size,size);
        r.setDepthWrite(true);
        gl.clearDepth(1);
        gl.clear(gl.DEPTH_BUFFER_BIT);
        r._outlineEnabled=false;
        for(const {object} of casters) r.setupMatrices(object,camera);
        const Matrix = source.projectionMatrix.constructor;
        const model=new Matrix().multiplyMatrices(camera.matrixWorldInverse,reference.matrixWorld);
        this.clip=new Matrix().multiplyMatrices(camera.projectionMatrix,model);
        r.renderObjects(casters,true,"opaqueDepth",camera,scene.__lights,scene.fog,false);
        this.ready=true;
        return true;
      } catch {
        this.failed=true;
        this.release();
        owner.onSamplingError?.();
        return false;
      } finally {
        for (const {object} of casters) r.setupMatrices(object,source);
        r._outlineEnabled=outline;
        r._viewportWidth=width;
        r._viewportHeight=height;
        gl.activeTexture(gl.TEXTURE0);
        gl.bindFramebuffer(gl.FRAMEBUFFER,r._fb);
        gl.viewport(0,0,r._viewportWidth,r._viewportHeight);
        gl.scissor(0,0,r._viewportWidth,r._viewportHeight);
      }
    }
    bind(pass,lit) {
      const {gl,owner}=this;
      if (pass!==this.program) {
        this.program=pass;
        this.options=gl.getUniformLocation(pass,"lampOptions");
        this.matrix=gl.getUniformLocation(pass,"lampClip");
        this.texture=gl.getUniformLocation(pass,"lampDepth");
      }
      if (lit || this.bound) {
        gl.uniform1i(this.texture,lit ? 6 : 0);
        gl.uniform3f(this.options,lit ? owner.cast : 0,1/(this.size||1),owner.spread);
        if (lit) {
          gl.uniformMatrix4fv(this.matrix,false,this.clip.elements);
          gl.activeTexture(gl.TEXTURE6);
          gl.bindTexture(gl.TEXTURE_2D,this.depth);
          gl.activeTexture(gl.TEXTURE0);
        }
        this.bound=lit;
      }
    }
    release() {
      const gl=this.gl;
      if (this.depth) gl.deleteTexture(this.depth);
      if (this.target) gl.deleteFramebuffer(this.target);
      this.target=this.depth=null;
      this.ready=false;
      this.size=0;
    }
  }

  class StructureLighting {
    static lampBounds = lampBounds;
    static lampBasis = lampBasis;
    static canDisplay(doc=document) {
      if (displays.has(doc)) return displays.get(doc);
      try { displayCanvas(doc,true); return true; }
      catch { return false; }
    }
    static createViewer(mol,target,options,dedicated=true) {
      const doc=target.ownerDocument;
      if (!dedicated && (!doc.defaultView || sharedPreview(doc)))
        return guardViewport(initialize(()=>mol.createViewer(target,options),doc.defaultView || window));
      const config={...options,precision:"highp",antialias:true,upscale:dedicated,cartoonQuality:16,
        canvas:displayCanvas(doc),row:0,col:0,rows:1,cols:1};
      return guardViewport(initialize(()=>mol.createViewer(target,config),doc.defaultView || window));
    }
    constructor(viewer,restore) {
      this.viewer = viewer;
      // 3Dmol loads these mutable uniform values on every paint. Moving a
      // light requires neither a new shader nor rebuilding a model.
      this.key = [0,0,1,1];
      this.finish = [1,0,0,0];
      this.layer = [0,0,0,0];
      this.surface = [0,.4,0,1];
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
      // A shared context reset replaces several cards at once. Recover
      // the quality of the last completed image, including across a second
      // interruption before the replacement can finish its idle pass.
      const resumeRefinement = !!(this.samples?.refined || this.samples?.resumeRefinement);
      this.samples?.dispose();
      this.samples = null;
      this.layers?.dispose();
      this.layers = null;
      this.lamp?.release();
      this.lamp = null;
      this.renderer = renderer;
      this.device = null;
      this.available = this.contacts = false;
      disposeRemovedBuffers(renderer);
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
          if (samples) {
            samples.resumeRefinement = resumeRefinement;
            samples.onError = () => this.onSamplingError?.();
          }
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
        const lamp=lights.lamp;
        const active=!!(pass && lights.cast && lamp?.draw(args[0],args[1]));
        if ((pass && lamp && (active || lamp.bound)) || (location!=null && uploaded!==lights.revision)) {
          const gl = this.getContext(), previous = this._currentProgram;
          gl.useProgram(pass);
          try {
            gl.uniform4fv(location,lights.contact);
            uploaded = lights.revision;
            lamp?.bind(pass,active);
          } finally { gl.useProgram(previous); }
        }
        if (!active) return shading.apply(this,args);
        try { return shading.apply(this,args); }
        finally {
          const gl=lamp.gl;
          gl.activeTexture(gl.TEXTURE6);
          gl.bindTexture(gl.TEXTURE_2D,null);
          gl.activeTexture(gl.TEXTURE0);
        }
      };
      const settings = {studioKey:this.key,studioFinish:this.finish,studioLayer:this.layer,studioSurface:this.surface};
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
        if (flags.fragdepth && this.rows===1 && this.cols===1) {
          let ray;
          if (fragmentShader.includes("vec3 cameraPos") && vertexShader.includes("varying vec2 mapping;"))
            ray=sphereProjection(fragmentShader,vertexShader,!!values.outlineWidth);
          else if (fragmentShader.includes("vec3 qi") && vertexShader.includes("varying vec3 cposition;"))
            ray=cylinderProjection(fragmentShader,vertexShader,!!values.outlineWidth);
          if (ray) {
            ({fragmentShader,vertexShader}=ray);
            // setProgram uploads the real viewport on every pass. The
            // library's makeShaded also adds 1 × 1 material defaults that
            // would overwrite those uniforms after a material switch.
            if (flags.shaded) {
              delete values.vWidth;
              delete values.vHeight;
            }
          }
        }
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
        reuseFrameTargets(renderer,this.contacts);
        this.layers = ShellLayers.attach(this);
        if (this.contacts && renderer.setupMatrices && renderer.renderObjects && renderer.getContext()?.texStorage2D)
          this.lamp = new LampDepth(this);
      }
      this.available = true;
    }
    update(state,pixelScale=1) {
      this.install();
      const finish = state.material || "classic";
      const unlit = finish==="unlit";
      const model = unlit ? 2 : finish==="classic" || state.cel ? 0 : 1;
      this.surface.splice(0,4,model,(state.roughness ?? 40)/100,finish==="metal" ? 0.85 : 0,
        2**((state.exposure || 0)/10));
      if (this.samples) this.samples.bounce = unlit ? 0 : (state.bounce || 0)*0.012;
      const cast=state.style==="cut" || unlit || !this.lamp?.available ? 0 : state.cast || 0;
      this.cast=cast/100*Math.min(1,state.key/94)*0.77;
      this.spread=(state.softness || 0)*0.0017;
      if (!this.cast && this.lamp?.size) this.lamp.release();
      if (this.layers) {
        this.layers.enabled = state.style==="glass" && state.layered;
        if (!this.layers.enabled) this.layers.release();
      }
      const angle = state.azimuth*Math.PI/180;
      const tilt = (state.tilt ?? 51)*Math.PI/180;
      const radius = Math.sin(tilt);
      this.key.splice(0,4,Math.cos(angle)*radius,Math.sin(angle)*radius,Math.cos(tilt),state.key/100);
      const strength = unlit ? 0 : 0.53*(state.contact || 0)/100*Math.min(1,state.key/100);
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
