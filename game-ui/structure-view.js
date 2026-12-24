// A view owns render resources, never the source document or undo history.
// The same state drives the desktop, its editor dock and standalone Results.
(() => {
  "use strict";
  const styles = {
    alternate:"Default", auto:"Automatic", ball:"Ball & stick", stick:"Licorice",
    space:"Space filling", line:"Wireframe", cartoon:"Cartoon", ribbon:"Ribbon", backbone:"Backbone",
    hybrid:"Ribbon + atoms", surface:"Molecular surface", glass:"Transparent surface", mesh:"Surface mesh",
    cut:"Cutaway", focus:"Selection focus", difference:"Original vs edited",
  };
  const polymerStyles = new Set(["cartoon","ribbon","backbone","hybrid"]);
  const surfaces = new Set(["surface","glass","mesh","cut"]);
  const colorModes = {default:"Original palette",element:"Element",chain:"Chain",secondary:"Secondary structure",
    order:"Residue order",b:"B-factor",occupancy:"Occupancy",solid:"Single color",edits:"Edit status"};
  const swatches = ["#e6e9ec","#63cec2","#73aafb","#d59de7","#ff967a","#edc570"];
  const scaleNames = {classic:"Classic",viridis:"Viridis",inferno:"Inferno",gray:"Grayscale"};
  // Evenly sampled sRGB anchors from the CC0 Viridis and Inferno maps
  // (van der Walt and Smith, https://bids.github.io/colormap/).
  // The atoms, CSS gradient and PNG legend interpolate the same stops.
  const scales = {
    classic:[0x6189ef,0x3bd8ce,0xfcd873,0xfe795f],
    gray:[0x3b3b3b,0xf4f4f4],
    viridis:[
      0x440154,0x470d60,0x48186a,0x482374,0x472d7b,0x453781,0x424086,0x3e4989,0x3b528b,0x375b8d,0x33638d,
      0x2f6b8e,0x2c728e,0x297a8e,0x26828e,0x23898e,0x21918c,0x1f988b,0x1fa088,0x22a785,0x28ae80,0x32b67a,
      0x3fbc73,0x4ec36b,0x5ec962,0x70cf57,0x84d44b,0x98d83e,0xaddc30,0xc2df23,0xd8e219,0xece51b,0xfde725
    ],
    inferno:[
      0x000004,0x040312,0x0b0724,0x150b37,0x210c4a,0x2f0a5b,0x3d0965,0x4a0c6b,0x57106e,0x64156e,0x71196e,
      0x7d1e6d,0x8a226a,0x972766,0xa32c61,0xb0315b,0xbc3754,0xc73e4c,0xd24644,0xdb503b,0xe45a31,0xeb6628,
      0xf1731d,0xf68013,0xf98e09,0xfb9d07,0xfcac11,0xfbbc21,0xf9cb35,0xf5db4c,0xf2ea69,0xf3f68a,0xfcffa4
    ],
  };
  const presets = {
    scientific:{azimuth:120,key:82,fill:118,rim:6,gloss:5,cel:false,bounce:0,contact:0,occlusion:0,outline:0,depth:0,background:"midnight"},
    studio:{azimuth:127,key:105,fill:46,rim:32,gloss:21,cel:false,bounce:0,contact:44,occlusion:104,outline:0,depth:34,background:"midnight"},
    gallery:{azimuth:134,key:117,fill:58,rim:66,gloss:36,cel:false,bounce:0,contact:78,occlusion:116,outline:0,depth:11,background:"midnight"},
    softbox:{azimuth:122,key:116,fill:52,rim:64,gloss:33,cel:false,bounce:0,contact:52,occlusion:91,outline:0,depth:18,background:"midnight"},
    soft:{azimuth:132,key:125,fill:24,rim:30,gloss:32,cel:false,bounce:84,contact:62,occlusion:136,outline:0,depth:15,background:"midnight"},
    daylight:{azimuth:59,key:97,fill:130,rim:17,gloss:18,cel:false,bounce:0,contact:29,occlusion:68,outline:0,depth:32,background:"paper"},
    dramatic:{azimuth:155,key:148,fill:23,rim:81,gloss:47,cel:false,bounce:0,contact:62,occlusion:120,outline:0,depth:43,background:"ink"},
    illustration:{azimuth:118,key:100,fill:80,rim:0,gloss:8,cel:true,bounce:0,contact:0,occlusion:18,outline:85,depth:6,background:"paper"},
  };
  const finishes = {classic:"Classic",satin:"Satin",ceramic:"Porcelain",metal:"Metallic",unlit:"Unlit"};
  const roughness = {satin:68,ceramic:28,metal:34};
  for (const preset of Object.values(presets)) {
    const gallery = preset===presets.gallery, softbox = preset===presets.softbox;
    const material = gallery ? "ceramic" : softbox ? "satin" : "classic";
    Object.assign(preset,{tilt:gallery || softbox ? 59 : 51,exposure:0,
      material,roughness:roughness[material] ?? 40,cast:softbox ? 78 : 0,softness:softbox ? 56 : 40});
  }
  const previewMaterials = new WeakMap();
  const previewCaptions = new WeakMap();
  const backgrounds = {midnight:0x0c1827,ink:0x040810,paper:0xf6f8fa,slate:0x223349};
  const palette = {C:0x67d7ca,N:0x669df9,O:0xff8471,H:0xe2f0ff,S:0xffcf60,P:0xf8a05f};
  // Keep the original eight swatches. Further colors were selected by
  // maximizing nearest-neighbor distance in Oklab on an sRGB grid, with
  // selection, highlight and unavailable colors reserved. IDs remain
  // authoritative, especially when similar hues appear in large keys.
  const chains = [
    0x59d9c9,0xffa178,0x8eafff,0xd29afa,0xeccd71,0xa1e0a4,0xf18da0,0x7bcdef,
    0x20a820,0xc048b0,0x5070f8,0xe03830,0xa07820,0xa8b038,0xf8c0e0,0x28d868,
    0xa870f8,0xb06878,0x509068,0xc0e820,0x2088c0,0xe07838,0xf068d0,0x38b890,
    0x8870b8,0xf85080,0x20b0d8,0xc080b8,0x28f8a0,0x7090e8,0xb09868,0xe8a820,
    0x809828,0xa0e8e8,0x98c090,0xc0c0f8,0xc06030,0xc8c820,0x20f8e8,0xd04880,
    0xc8a0c8,0x20a0a0,0xc88888,0xd0b080,0xf898d8,0xf8c0a8,0x60b850,0xa058d0,
    0x70b8b8,0xf85848,0xd078f0,0x90d830,0xa890e8,0x78a078,0xd86870,0x7088b8,
    0x48d098,0xf880f8,0xd09020,0x8068e8,0xe058a8,0xf88068,0xf870a8,0xb068a8,
    0x20a0f8,0x20a868,0x6078d0,0x98f080,0x88c860,0xf8a8b8,0x98a0d0,0xc0c878,
    0xe8d828,0xf89030,0xc868c8,0x2088f0,0xa87860,0xe8b0f8,0x20c8e0,0x20e0f8,
    0x70e088,0xa89028,0xa878d0,0x808848,0xc8e078,0xe09880,0xe088c0,0x70b8e0,
    0x20e8b8,0x209840,0x20c8b8,0x4898d0,0xc07830,0xd0e0a8,0xe05820,0x8880f8,
    0x9888c0,0xf0b878,0xd87898,0x88b070,0xe84060,0x5088a0,0x9878a0,0x70c828,
    0xc0a858,0xf0c020,0xc87860,0xf87080,0x80f0c8,0x50b0f8,0xc85858,0xb0a8e8,
    0xa0d8f8,0xb860e0,0x60a8a0,0x88c8b8,0xc890d8,0xf880d0,0xc8b848,0xa8d868,
    0xd8b0d8,0x68a8c0,0xc86898,0x20c870,0xe0a058,0x309088,0x609040,0xd09060,
  ];
  const secondaryColors = {H:0xff8f78,E:0x74b9ff,C:0x62daca};
  const editColors = {Unchanged:0x668398,Moved:0xffc269,Added:0x64f0bc,Deleted:0xff6873,Modified:0xc79afa};
  const gold = 0xffcf68, violet = 0xc9a0ff, neutral = 0x899aa7;
  const text = value => window.gameLocale?.translate(value) ?? value;
  // Embedded previews use the workspace catalog. In standalone Results
  // the catalog belongs to the preview window itself.
  function previewText(value) {
    try { return (window.gameLocale || window.parent.gameLocale)?.translate(value) ?? value; }
    catch { return value; }
  }
  // Use the current GPU viewport, including fullscreen, without forcing a
  // DOM layout during rotation. Anchor the pin above its point when possible
  // and snap its origin to a physical pixel so thin letters stay legible.
  function placePins(viewer, sprites, camera, width, height, ratio) {
    const pad = 4*ratio, gap = 9*ratio;
    if (width<=pad*2 || height<=pad*2) return;
    for (const sprite of sprites) {
      const pin = previewCaptions.get(sprite);
      if (!pin) continue;
      const point = sprite.position.clone().set(0,0,0);
      point.applyMatrix4(sprite.matrixWorld);
      viewer.projector.projectVector(point,camera);
      const x = (1+point.x)*width/2, y = (1-point.y)*height/2;
      const image = sprite.material.map.image;
      const scale = Math.min(ratio/pin.density,(width-2*pad)/image.width,(height-2*pad)/image.height);
      sprite.scale.set(scale/ratio,scale/ratio,1);
      const w = image.width*scale, h = image.height*scale;
      const offset = sprite.material.screenOffset ??= {x:0,y:0};
      if (!(x>=0 && x<=width && y>=0 && y<=height)) {
        // Do not leave a floating label when its point moves off camera.
        offset.x = (-w-pad-x)/scale;
        continue;
      }
      const left = Math.max(pad,Math.min(width-pad-w,x-w/2));
      const bottom = y-gap>=pad+h ? y-gap : Math.min(height-pad,y+gap+h);
      offset.x = (Math.round(left)-x)/scale;
      offset.y = (y-Math.round(bottom))/scale;
    }
  }
  const hex = n => "#"+n.toString(16).padStart(6,"0");
  const numeric = value => value == null || String(value).trim() === "" || !Number.isFinite(+value) ? null : +value;
  const sec = a => window.rfSecondaryStructure?.get(a)?.code ||
    ({h:"H",s:"E",c:"C","arrow start":"E","arrow end":"E"})[a.ss] || "C";
  const protein = a => a.atom === "CA" && !a.hetflag && a.elem === "C";
  const selected = a => a.editId ?? a.index;
  const q = (root,selector) => root.querySelector(selector);
  function sliderValue(field,value) {
    const key = field.dataset.view;
    const label = key==="exposure" ? (value>0?"+":"")+(value/10).toFixed(1)+" EV" :
      value+(key==="azimuth" || key==="tilt" ? "°" : "%");
    if (field.nextElementSibling.value!==label) field.nextElementSibling.value = label;
    if (field.getAttribute("aria-valuetext")!==label) field.setAttribute("aria-valuetext",label);
  }
  // The draggable disc is a shortcut to the two labelled, keyboard-accessible
  // sliders beside it. Its radius represents tilt away from the camera.
  function lampAngles(x,y,current) {
    const distance = Math.min(1,Math.hypot(x,y));
    return {tilt:Math.round(90*distance),
      azimuth:distance<.025 ? current : Math.round(Math.atan2(-y,x)*180/Math.PI+360)%360};
  }
  function syncLamp(root,{azimuth,tilt}) {
    const disc = q(root,".sv-lamp");
    const angle = azimuth*Math.PI/180;
    disc.style.setProperty("--lx",(50+44*tilt/90*Math.cos(angle)).toFixed(2)+"%");
    disc.style.setProperty("--ly",(50-44*tilt/90*Math.sin(angle)).toFixed(2)+"%");
  }
  function bindLamp(root) {
    const disc = q(root,".sv-lamp");
    const horizontal = q(root,'[data-view="azimuth"]'), vertical = q(root,'[data-view="tilt"]');
    let drag;
    const move = event=>{
      if (event.pointerId!==drag?.id) return;
      // Compact panels can reflow or finish scrolling between down and
      // move. Keep the finger's coordinate system fixed for this gesture.
      const {left,top,width,height} = drag.bounds;
      if (!width || !height) return;
      const next = lampAngles(((event.clientX-left)/width-.5)/.44,((event.clientY-top)/height-.5)/.44,
        horizontal.valueAsNumber);
      for (const field of [horizontal,vertical]) {
        const n = next[field.dataset.view];
        if (n===field.valueAsNumber) continue;
        field.value = n;
        field.dispatchEvent(new Event("input",{bubbles:true}));
      }
    };
    disc.addEventListener("pointerdown",event=>{
      if (!event.isPrimary || event.button!==0) return;
      drag = {id:event.pointerId,bounds:disc.getBoundingClientRect()};
      disc.setPointerCapture(drag.id);
      move(event);
    });
    disc.addEventListener("pointermove",move);
    disc.addEventListener("pointerup",move);
    disc.addEventListener("lostpointercapture",event=>{ if (drag?.id===event.pointerId) drag = null; });
  }
  // Native range controls can fire input on contact, before the browser
  // recognizes a scroll. Do not change the picture or a named preset
  // until a tap ends or a horizontal drag has begun.
  function bindViewFields(root, read, restore) {
    let press;
    root.addEventListener("pointerdown",event=>{
      if (event.pointerType!=="touch" || !event.isPrimary || event.target.type!=="range") return;
      press = {field:event.target,id:event.pointerId,x:event.clientX,y:event.clientY};
    });
    root.addEventListener("pointermove",event=>{
      if (!press || event.pointerId!==press.id || press.drag) return;
      const dx = Math.abs(event.clientX-press.x), dy = Math.abs(event.clientY-press.y);
      if (dx>6 && dx>dy) press.drag = true;
    });
    // Limit the blocking listener to the tracks. Chromium can otherwise
    // interpret a fast horizontal slide as a fling and swallow the next
    // tap. Leave vertical scroll, pinch and native taps to the browser.
    for (const field of root.querySelectorAll('input[type="range"]')) {
      field.addEventListener("touchmove",event=>{
        if (!press?.drag || press.field!==field || event.touches.length!==1 || !event.cancelable) return;
        const rect = press.track ??= field.getBoundingClientRect();
        if (rect.width<=16) return;
        event.preventDefault();
        // Measure travel between the two end positions of the 16px thumb.
        const part = (event.touches[0].clientX-rect.left-8)/(rect.width-16);
        const before = field.value;
        field.value = Number(field.min)+part*(field.max-field.min);
        if (press.pending || field.value!==before) read(field);
        press.pending = false;
      },{passive:false});
    }
    root.addEventListener("input",({target})=>{
      if (target===press?.field) {
        press.pending = !press.drag;
        if (press.pending) return;
      }
      read(target);
    });
    function finish(event) {
      if (!press || event.pointerId!==press.id) return;
      const {field,pending} = press;
      press = null;
      if (!pending) return;
      if (event.type==="pointerup") read(field);
      else restore(field);
    }
    root.addEventListener("pointerup",finish);
    root.addEventListener("pointercancel",finish);
    root.addEventListener("lostpointercapture",finish);
  }
  function syncField(field,state) {
    const key = field.dataset.view, value = state[key];
    if (key==="contact") field.disabled = !state.key;
    if (field.type==="checkbox") field.checked = value;
    else if (field.value!==String(value)) field.value = value;
    if (field.type==="range") sliderValue(field,value);
  }
  const choices = items => Object.entries(items).map(([key,name]) => '<option value="'+key+'">'+name+'</option>').join("");
  const dropdown = (id,title,items) => '<label><span>'+title+'</span><select data-view="'+id+'">'+choices(items)+'</select></label>';
  let sliderId = 0;
  function range(key,title,min=0,max=100) {
    // A document can hold the workspace and the dock at the same time.
    // Some browsers expose only the numeric value for a native range in
    // the accessibility tree. Keep the units available in its description.
    const id = "sv-range-"+(++sliderId);
    const units = key==="exposure" ? "In tenths of a stop" :
      key==="azimuth" || key==="tilt" ? "In degrees" : "In percent";
    return '<div class="sv-slider"><label for="'+id+'">'+title+'</label>'+
      '<input id="'+id+'" data-view="'+key+'" type="range" min="'+min+'" max="'+max+'" aria-description="'+units+'">'+
      '<output for="'+id+'" aria-hidden="true"></output></div>';
  }
  const toggle = (id,title) => '<label class="sv-toggle"><input data-view="'+id+'" type="checkbox"><span>'+title+'</span></label>';
  const orientations = {front:[0,0,0,1],rear:[0,1,0,0],top:[Math.SQRT1_2,0,0,Math.SQRT1_2],
    bottom:[-Math.SQRT1_2,0,0,Math.SQRT1_2],left:[0,Math.SQRT1_2,0,Math.SQRT1_2],
    right:[0,-Math.SQRT1_2,0,Math.SQRT1_2],iso:[.279848,.364705,.115917,.880476]};
  const cameraNames = {front:"Front",rear:"Rear",top:"Top",bottom:"Bottom",left:"Left",right:"Right",iso:"Isometric"};
  const panSteps = {
    ArrowLeft:[-1,0,"Pan left",180], ArrowUp:[0,-1,"Pan up",-90],
    ArrowDown:[0,1,"Pan down",90], ArrowRight:[1,0,"Pan right",0],
  };
  function panControls() {
    const arrows = Object.entries(panSteps).map(([key,[,,label,angle]])=>
      '<button type="button" data-pan="'+key+'" aria-label="'+label+'" title="'+label+'" aria-keyshortcuts="Shift+'+key+'">'+
      '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" '+
      'stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">'+
      '<path transform="rotate('+angle+' 12 12)" d="M4 12h16m-7-7 7 7-7 7"/></svg></button>');
    return '<div class="sv-pan" role="group" aria-label="Pan"><span aria-hidden="true">Pan</span>'+arrows.join("")+'</div>';
  }
  // Each inline gradient needs its own ID. The main gallery, editor and
  // Results can share a document and can close in any order.
  let thumbnailId = 0;
  function thumbnail(key) {
    const id = "sv-tile-"+(++thumbnailId);
    const sizes = {line:1.85, stick:3.5, ball:6.1, space:11.4, hybrid:3.2};
    const atom = (x,y,color,r=sizes[key]||2.8) => {
      const start = '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="';
      return start+color+'"/>'+(r<3?"":start+'url(#'+id+')"/>');
    };
    const bonds = (width,color) => '<path d="M5 20L17 7L29 20L41 8M29 20L34 28" stroke="'+color+
      '" stroke-width="'+width+'" fill="none"/>';
    const blue="#78aefe", green="#5cd5be", orange="#ff845e", gold="#ffcc58";
    const nodes = atom(5,20,blue)+atom(17,7,green)+atom(29,20,green)+atom(41,8,orange);
    const chain = bonds(key==="line"?1.6:key==="ball"?3.7:2.1,"currentColor")+nodes;
    const ribbon = '<path d="M1 18C11 40 22 -14 32 12S40 16 44 9L45 16C33 45 30 12 23 14S6 40 1 24Z" fill="#5e68bc"/>'+
      '<path d="M1 24C7 18 9 -10 19 9S27 31 45 1V9C26 42 23 27 16 15S8 24 1 29Z" fill="'+green+'"/>'+
      '<path d="M2 24C10 10 10 0 17 8M23 19Q29 26 43 6" fill="none" stroke="#afffec" stroke-width="1.6"/>';
    const shape = '<path d="M1 18Q0 11 8 10C10 -1 24 -1 26 8C38 -1 49 11 41 19Q40 24 34 23Q28 32 18 24Q5 29 1 18Z"';
    let art = chain;
    switch (key) {
      case "alternate":
        art = '<path d="M9 9L21 3L33 10L33 22L20 28L9 21ZM33 10L43 4M9 21L1 16" stroke="currentColor" stroke-width="2.8" fill="none"/>'+
          atom(9,9,blue,5)+atom(21,3,green,4.8)+atom(33,10,orange,5.3)+atom(33,22,green,5)+atom(20,28,blue,4.5)+atom(9,21,green,4.8);
        break;
      case "auto":
        art = '<path fill="'+green+'" stroke="#288d8d" d="M17 0Q18 13 32 15Q18 17 17 30Q16 17 2 15Q16 13 17 0'+
          'M35 0L37 6L43 8L37 10L35 16L33 10L27 8L33 6Z"/>'+atom(36,23,blue,3.5);
        break;
      case "stick":
        art = bonds(7.6,"#276461")+bonds(5.7,green)+bonds(1.3,"#c3ffed")+nodes;
        break;
      case "space":
        art = atom(16,9,green)+atom(35,10,orange)+atom(6,20,blue,9.5)+atom(25,18,green,13.5)+atom(41,22,"#c4e9f7",6);
        break;
      case "cartoon":
        art = '<path fill="'+blue+'" stroke="#3f77b8" d="M6 4H31V0L45 8L31 16V12H6Z"/>'+
          '<path fill="#be5d50" d="M2 25Q9 -2 18 14T38 18L36 26Q20 32 14 20T2 31Z"/>'+
          '<path d="M1 24Q10 24 15 15T37 12L37 20Q24 12 18 22T1 31Z" fill="'+orange+'"/>';
        break;
      case "ribbon": art = ribbon; break;
      case "backbone":
        art = '<path d="M2 23C10 36 10 -8 20 8S35 36 44 5" stroke="#2a93a1" stroke-width="6" fill="none"/>'+
          '<path d="M2 22C10 35 10 -9 20 7S35 35 44 4" stroke="#86ecdc" stroke-width="2.3" fill="none"/>';
        break;
      case "hybrid": art = ribbon+chain; break;
      case "line":
        art = chain+'<path d="M29 20L18 26L6 20M17 7L27 1L41 8M19 10L29 3L37 8" stroke="currentColor" stroke-width="1.3" fill="none"/>';
        break;
      case "surface":
        art = shape+' fill="'+green+'"/>'+shape+' fill="url(#'+id+')" stroke="#309698"/>'+
          '<path d="M7 13Q11 13 13 8T22 7M30 11Q33 7 38 10" fill="none" stroke="#c2fff2" stroke-width="2.2"/>';
        break;
      case "glass": art = chain+shape+' fill="#46cbbc" fill-opacity=".24" stroke="#36acaa" stroke-width="1.8"/>'; break;
      case "mesh":
        art = shape+' fill="#46cbbc" fill-opacity=".15" stroke="#418c9f" stroke-width="1.6"/>'+
          '<path d="M2 15L11 14L16 2L25 13L34 6L35 18L43 11M8 10L11 14L16 24L25 13L28 27L35 18L41 19'+
            'M11 14L25 13L35 18L34 23" fill="none" stroke="currentColor" stroke-width="1.45"/>';
        break;
      case "cut": {
        const half = '<path d="M1 18Q0 11 8 10C10 -1 24 -1 26 8L17 24Q5 29 1 18Z"';
        art = chain+half+' fill="#30b49e"/>'+half+' fill="url(#'+id+')"/>'+
          '<path d="M25 5L18 24L24 28L31 9Z" fill="#236b7a" stroke="'+gold+'" stroke-width="1.9"/>';
        break;
      }
      case "focus":
        art = chain+'<circle cx="29" cy="20" r="10.5" stroke="#db9c32" stroke-width="1.55" fill="none"/>'+atom(29,20,gold,6.5);
        break;
      case "difference":
        art = '<path d="M3 19L14 2L29 5L43 0" fill="none" stroke="#fe816e" stroke-width="2.5" stroke-dasharray="3 4"/>'+
          '<path d="M3 19L16 14L29 25L44 15" fill="none" stroke="'+green+'" stroke-width="3.7"/>'+
          atom(16,14,blue,4)+atom(29,25,green,5)+
          '<path d="M28 7V17M24 13L28 17L32 13" fill="none" stroke="#eaa034" stroke-width="2.5"/>';
        break;
    }
    const shading = art.includes("url(")?'<defs><radialGradient id="'+id+'" cx=".31" cy=".23" r=".81">'+
      '<stop stop-color="#fff" stop-opacity=".96"/><stop offset=".38" stop-color="#fff" stop-opacity=".06"/>'+
      '<stop offset=".86" stop-color="#08182c" stop-opacity=".48"/><stop offset="1" stop-color="#163e55" stop-opacity=".1"/>'+
      '</radialGradient></defs>':"";
    return '<svg viewBox="-5 -4 56 37" width="46" height="29" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">'+
      shading+art+'</svg>';
  }
  // One large bilinear reduction loses fine bonds and makes mesh thumbnails
  // sparkle. Halve in stages on capture only. Limit transient memory even
  // on a 4K display, and retain only the small preview in the bookmark.
  function cameraPreview(source,background) {
    const width = 192, height = 124;
    const ratio = Math.min(width/source.width,height/source.height);
    const w = source.width*ratio, h = source.height*ratio;
    let previous = source;
    for (const factor of [8,4,2,1]) {
      if (factor>1 && w*factor >= source.width) continue;
      const picture = document.createElement("canvas");
      picture.width = factor*width;
      picture.height = factor*height;
      const ctx = picture.getContext("2d");
      if (!ctx) return;
      ctx.imageSmoothingQuality = "high";
      if (previous===source) {
        ctx.fillStyle = hex(background);
        ctx.fillRect(0,0,picture.width,picture.height);
        ctx.drawImage(source,factor*(width-w)/2,factor*(height-h)/2,factor*w,factor*h);
      } else {
        ctx.drawImage(previous,0,0,picture.width,picture.height);
        previous.width = previous.height = 0;
      }
      previous = picture;
    }
    return previous;
  }
  // Only presentation settings can cross files. Camera bookmarks, selection,
  // model data, screenshots and export choices never enter local storage.
  const lightNames = {scientific:"Scientific",studio:"Studio",gallery:"Gallery",softbox:"Softbox",soft:"Bounce",daylight:"Daylight",
    dramatic:"Dramatic",illustration:"Illustration",custom:"Custom"};
  const optionsForStyle = {style:styles,color:colorModes,lighting:lightNames,material:finishes,
    background:backgrounds,colorScale:scaleNames};
  const styleRanges = {azimuth:[0,359],tilt:[0,90],key:[0,180],fill:[0,160],rim:[0,100],
    gloss:[0,100],bounce:[0,100],contact:[0,100],cast:[0,100],softness:[0,100],occlusion:[0,160],outline:[0,100],depth:[0,100],
    exposure:[-20,20],roughness:[12,100],cut:[1,99],opacity:[5,95],original:[0,100]};
  const styleFlags = ["cel","reverseScale","showKey","guides","simplify","layered"];
  const styleKeys = [...Object.keys(optionsForStyle),...Object.keys(styleRanges),...styleFlags,"tint"];
  function captureStyle(state) {
    return Object.fromEntries(styleKeys.map(key=>[key,state[key]]));
  }
  function readStyle(raw) {
    if (typeof raw!=="string" || !raw || raw.length>2048) return null;
    try {
      const value=JSON.parse(raw);
      if (value && typeof value==="object" && !Object.hasOwn(value,"cast") && !Object.hasOwn(value,"softness"))
        Object.assign(value,{cast:0,softness:40});
      if (!value || Object.keys(value).length!==styleKeys.length) return null;
      for (const [key,items] of Object.entries(optionsForStyle))
        if (typeof value[key]!=="string" || !Object.hasOwn(items,value[key])) return null;
      for (const [key,[min,max]] of Object.entries(styleRanges))
        if (!Number.isInteger(value[key]) || value[key]<min || value[key]>max) return null;
      if (styleFlags.some(key=>typeof value[key]!=="boolean") ||
          typeof value.tint!=="string" || !/^#[0-9a-f]{6}$/i.test(value.tint)) return null;
      return captureStyle(value);
    } catch { return null; }
  }
  const styleSlots = ["1","2","3","4"];
  const styleKey = slot=>"human-view-style-v1-"+slot;
  const styleCache = new Map();
  const shownStyles = new WeakMap();
  function loadSlot(slot) {
    try { return localStorage.getItem(styleKey(slot)); }
    catch { return styleCache.get(slot) ?? null; }
  }
  function saveSlot(slot,value) {
    const key=styleKey(slot);
    try {
      if (value===null) localStorage.removeItem(key);
      else localStorage.setItem(key,value);
      styleCache.delete(slot);
      return true;
    } catch {
      // A quota failure must not appear to remove an existing stored slot.
      try { localStorage.getItem(key); return false; }
      catch {
        if (value===null) styleCache.delete(slot);
        else styleCache.set(slot,value);
        return "temporary";
      }
    }
  }
  function savedMarkup() {
    return '<details class="sv-saved"><summary>Saved styles</summary><div class="sv-stack">'+
      '<small>Save views, colors and lighting in this browser. Your camera and edits stay unchanged.</small>'+
      styleSlots.map(slot=>'<div class="sv-slot"><button type="button" data-look="'+slot+'"><span class="sv-sample" aria-hidden="true"></span>'+
        '<span><span class="sv-use"></span> <b translate="no">'+slot+'</b><small></small></span></button>'+
        '<button type="button" data-clear-look="'+slot+'" hidden><span>Clear</span> <b translate="no">'+slot+'</b></button></div>').join("")+
      '<button type="button" class="sv-previous" hidden>Previous style</button>'+
      '<p class="sv-notice" role="status"></p></div></details>';
  }

  function controlsMarkup(edit) {
    return '<details class="sv-views"'+(edit?"":" open")+'><summary><span>Views</span><span class="sv-current"></span></summary>'+
      '<div class="sv-stack"><div class="sv-gallery" role="group" aria-label="Representation">'+
      Object.entries(styles).map(([key,label])=>'<button type="button" title="'+label+'" data-style="'+key+'">'+
        thumbnail(key)+'<span>'+label+'</span></button>').join("")+'</div>'+
      '<div class="sv-row">'+dropdown("color","Color by",colorModes)+dropdown("lighting","Lighting",lightNames)+'</div>'+
      '<div class="sv-tints" hidden>'+swatches.map(color=>'<button type="button" data-tint="'+color+'" title="'+color+
        '" aria-label="'+color+'" style="--swatch:'+color+'"></button>').join("")+
        '<label><span>Custom</span><input type="color" data-view="tint"></label></div>'+
      '<div class="sv-row sv-map" hidden>'+dropdown("colorScale","Color scale",scaleNames)+
        toggle("reverseScale","Reverse colors")+'</div>'+
      '<p class="sv-order" hidden>From first to last in file order, for each chain.</p>'+
      '<div class="sv-legend"></div><p class="sv-repeated" hidden>Colors repeat after 128 chains. Check chain IDs.</p>'+
      toggle("showKey","Show color key")+savedMarkup()+
      '<div class="sv-compare" hidden>'+range("original","Original opacity")+
      toggle("guides","Show displacement arrows")+toggle("simplify","Simplify unchanged atoms")+
      '<div class="sv-change-summary"><p class="sv-delta"></p>'+
      '<button type="button" class="sv-frame-edits">Fit changes</button></div></div>'+
      '<div class="sv-section" hidden>'+range("cut","Section depth",1,99)+'</div>'+
      '<div class="sv-surface" hidden>'+range("opacity","Surface opacity",5,95)+
      toggle("layered","Blend overlapping layers")+
      '<small role="status" hidden>Layered transparency unavailable. Showing the front surface.</small></div>'+
      '<details class="sv-lighting"><summary>Lighting &amp; background<span class="sv-api" translate="no"></span></summary>'+
      '<div class="sv-stack"><div class="sv-renderer"><span></span><b translate="no"></b></div>'+
      '<div class="sv-stack sv-material">'+dropdown("material","Surface finish",finishes)+
      '<div class="sv-stack sv-direct"><div class="sv-angle"><div class="sv-lamp" aria-hidden="true"></div><div>'+
      range("azimuth","Light direction",0,359)+range("tilt","Tilt from camera",0,90)+'</div></div>'+
      range("roughness","Roughness",12,100)+range("exposure","Exposure",-20,20)+
      range("key","Key light",0,180)+range("fill","Fill light",0,160)+range("rim","Rim light")+range("gloss","Gloss")+
      range("contact","Contact shadows")+range("cast","Cast shadows")+range("softness","Shadow softness")+
      '<small class="sv-lamp-note" hidden>Opaque objects cast shadows at rest and in PNGs. Cutaway skips these shadows.</small>'+
      '<small class="sv-lamp-error" role="status" hidden>Shadow map unavailable. Direct lighting is still active.</small>'+
      '</div>'+toggle("smooth","4× smoothing for still views and PNGs")+
      range("bounce","Indirect light")+
      '<small class="sv-bounce-note">Indirect light appears at rest and in PNGs with 4× smoothing.</small>'+
      '<small class="sv-bounce-error" role="status" hidden>Indirect light unavailable. Direct lighting is still active.</small>'+
      '<small class="sv-smoothing-note" role="status" hidden>4× smoothing is unavailable. Showing the standard image.</small></div>'+
      range("occlusion","Ambient occlusion",0,160)+
      range("outline","Outline")+range("depth","Depth shading")+
      dropdown("background","Background",{midnight:"Midnight",ink:"Black",slate:"Slate",paper:"White"})+'</div></details>'+
      '<details><summary>Camera</summary><div class="sv-stack">'+dropdown("projection","Projection",
        {perspective:"Perspective",orthographic:"Orthographic"})+toggle("showScale","Show scale bar")+
      '<div class="sv-cameras">'+Object.entries(cameraNames).map(([key,name]) =>
        '<button type="button" data-camera="'+key+'">'+name+'</button>').join("")+'</div>'+panControls()+
      '<strong class="sv-book-title">Camera bookmarks</strong>'+
      '<div class="sv-bookmarks" role="group" aria-label="Camera bookmarks">'+["A","B","C"].map(slot=>
        '<div><button type="button" data-bookmark="'+slot+'"><span class="sv-shot" aria-hidden="true"></span>'+
        '<span><span class="sv-verb">Store</span> <b translate="no">'+slot+'</b></span></button>'+
        '<button type="button" data-forget="'+slot+'" hidden><span>Clear</span> <b translate="no">'+slot+'</b></button></div>'
      ).join("")+'</div><small>Recall framing and projection with the current style. Bookmarks clear when you finish editing or switch files.</small>'+
      '</div></details>'+
      '<details><summary>PNG export</summary><div class="sv-stack">'+
      dropdown("resolution","Longest edge",{screen:"Viewport",2048:"2K · 2048 px",4096:"4K · 4096 px"})+
      (window.StructureStudio ? dropdown("shape","Framing",{screen:"Current view",tight:"Fit structure",
        square:"Square · 1∶1",wide:"Landscape · 16∶9",portrait:"Portrait · 4∶5",story:"Vertical · 9∶16"})+
        '<small class="sv-reframe" hidden>Fits the structure at the current angle. Your live camera stays in place.</small>'+
        dropdown("density","Print density",{auto:"Browser default",300:"300 ppi",600:"600 ppi"})+
        '<small class="sv-print-size" translate="no" hidden></small>' : "")+
      '<div class="sv-fine" hidden>'+toggle("fine","16× smoothing for PNGs")+
      '<small>Sharper edges on fine lines. Uses more graphics memory during export.</small></div>'+
      '<small class="sv-fine-error" role="status" hidden>16× smoothing unavailable. Using standard PNG settings.</small>'+
      toggle("transparent","Transparent background")+toggle("annotations","Include annotations")+
      '<div class="sv-file-actions">'+(window.StructureStudio ? '<button type="button" class="sv-inspect">Preview PNG</button>' : "")+
      '<button type="button" class="sv-save">Save PNG</button></div>'+
      '<div class="sv-reference" hidden><small>Image A is pinned. Preview another PNG to compare.</small>'+
      '<div class="sv-file-actions"><button type="button" class="sv-match">Match camera</button>'+
      '<button type="button" class="sv-unpin">Remove pin</button></div></div></div></details>'+
      (window.StructureStudio?.turnControls() || "")+
      '</div></details><p class="sv-status" role="status"></p>';
  }

  class ViewState {
    constructor() {
      Object.assign(this,{style:"alternate",color:"default",tint:swatches[0],lighting:"studio",...presets.studio,
        colorScale:"classic",reverseScale:false,projection:"perspective",showScale:true,showKey:true,
        cut:44,opacity:42,layered:true,original:44,guides:true,simplify:true,
        resolution:"screen",shape:"screen",density:"auto",transparent:false,annotations:false,smooth:true,fine:false});
    }
    update(key,value) {
      if (key === "lighting" && presets[value]) {
        Object.assign(this,presets[value]);
        if (this.bounce) this.smooth = true;
      }
      if (Object.hasOwn(presets.studio,key)) {
        this.lighting = "custom";
        if (["key","fill","rim","material"].includes(key)) this.cel = false;
        if (key==="material" && roughness[value]) this.roughness = roughness[value];
      }
      if (key==="fine" && value) this.smooth = true;
      if (key==="smooth" && !value) this.fine = false;
      this[key] = value;
    }
  }

  function editMap(graph) {
    const result = new Map();
    if (!graph) return result;
    for (const [id,atom] of graph.atoms) {
      const old = graph.original.get(id);
      if (!old) result.set(id,"Added");
      else if (atom.p.some((x,i)=>Math.abs(x-old.p[i])>1e-7)) result.set(id,"Moved");
      else if (!window.StructureModel.sameAtom(old,atom)) result.set(id,"Modified");
    }
    for (const id of graph.original.keys()) if (!graph.atoms.has(id)) result.set(id,"Deleted");
    for (const key of new Set([...graph.bonds.keys(),...graph.initialBonds.keys()])) {
      if ((graph.bonds.get(key) || 0) !== (graph.initialBonds.get(key) || 0)) {
        for (const id of window.StructureModel.ends(key)) if (!result.has(id)) result.set(id,"Modified");
      }
    }
    return result;
  }
  function editSummary(graph,changes) {
    const counts = {Unchanged:graph.atoms.size,Moved:0,Added:0,Deleted:0,Modified:0};
    let maximum = 0;
    const movements = [];
    for (const [id,status] of changes) {
      counts[status]++;
      if (status!=="Deleted") counts.Unchanged--;
      if (status!=="Moved") continue;
      const from = graph.original.get(id).p, to = graph.atoms.get(id).p;
      const length = Math.hypot(...to.map((n,i)=>n-from[i]));
      maximum = Math.max(maximum,length);
      movements.push({from,to,length,id});
    }
    return {counts,maximum,movements};
  }
  function ramp(stops,t) {
    const last = stops.length-1;
    const x = Math.max(0,Math.min(1,t))*last, i = Math.min(last-1,Math.floor(x));
    return [16,8,0].reduce((n,k)=>n+(Math.round(((stops[i]>>k)&255)*(1-x+i)+((stops[i+1]>>k)&255)*(x-i))<<k),0);
  }
  // Orthographic projection has a constant world-to-screen scale. Project
  // the three unit vectors and take the norm of the horizontal row of the
  // transform. That remains valid after any rotation or pan.
  function scaleBar(viewer,width) {
    if (!width) return null;
    const [base,...axes] = viewer.modelToScreen([
      {x:0,y:0,z:0},{x:1,y:0,z:0},{x:0,y:1,z:0},{x:0,y:0,z:1}
    ]);
    const density = Math.hypot(...axes.map(p=>p.x-base.x));
    if (!Number.isFinite(density) || density<=0) return null;
    const limit = Math.min(124,width*.19)/density;
    const power = 10**Math.floor(Math.log10(limit));
    const length = (limit>=5*power ? 5 : limit>=2*power ? 2 : 1)*power;
    return {label:String(+length.toPrecision(5))+" Å",pixels:length*density};
  }
  // 3Dmol uses the full horizontal tangent for an orthographic camera
  // and the vertical half angle for perspective. Match the scale at the
  // pivot without changing the camera distance, zoom limits or slab.
  function orthographicFov(fov,aspect) {
    return Math.atan(Math.tan(fov*Math.PI/360)*aspect)*180/Math.PI;
  }
  // 3Dmol sizes its vertical frustum from the camera distance. Editing
  // fills a rectangular stage, while the normal dock has a square canvas.
  // Keep the scene extent on the short axis, including intentional zoom.
  // An invisible tab has no usable extent until its next resize.
  function shortAxis(width,height) {
    return width>0 && height>0 ? Math.min(1,width/height) : 0;
  }
  function validCamera(saved) {
    if (!saved || !["perspective","orthographic"].includes(saved.projection)) return false;
    const {pose,axis,distance,near,far,optics} = saved;
    const finite = n=>Number.isFinite(n) && Math.abs(n)<1e12;
    return Array.isArray(pose) && pose.length===8 && pose.every(finite) &&
      Math.abs(Math.hypot(...pose.slice(4))-1)<.001 &&
      finite(axis) && axis>0 && axis<=1 && finite(distance) && distance>0 &&
      finite(near) && finite(far) && near<far && finite(optics?.base) && optics.base>=0 &&
      finite(optics.lens) && optics.lens>=1 && optics.lens<=32;
  }
  function matchFraming(view,distance,from,to) {
    if (!from || !to || from===to || !(distance>0) || !Number.isFinite(distance)) return view;
    const pose = view.slice();
    pose[3] += distance*(1-from/to);
    return pose;
  }
  // Minimum distance from the pivot that encloses the rendered geometry.
  // In perspective the sphere touches a sloped side plane, so its center
  // needs radius * hypot(1, 1/slope) of clearance. Orthographic extents
  // depend on scale only. Work in camera space without projecting each
  // point to a new screen object or reading pixels back from the GPU.
  function framedDistance(atoms,view,rotation,{aspect,fov,orthographic,radius,fillX,fillY}) {
    if (!atoms?.length || !(aspect>0) || !(fov>0)) return 0;
    const tangent = Math.tan(fov*Math.PI/360);
    const sx = 1/(fillX*aspect*tangent), sy = 1/(fillY*tangent);
    const padX = radius*(orthographic ? sx : Math.hypot(1,sx));
    const padY = radius*(orthographic ? sy : Math.hypot(1,sy));
    let distance = 0;
    for (const atom of atoms) {
      const x = (atom.x ?? atom.p[0])+view[0];
      const y = (atom.y ?? atom.p[1])+view[1];
      const z = (atom.z ?? atom.p[2])+view[2];
      const right = rotation[0]*x+rotation[4]*y+rotation[8]*z;
      const up = rotation[1]*x+rotation[5]*y+rotation[9]*z;
      const depth = orthographic ? 0 : rotation[2]*x+rotation[6]*y+rotation[10]*z;
      distance = Math.max(distance,depth+Math.abs(right)*sx+padX,depth+Math.abs(up)*sy+padY);
    }
    return Number.isFinite(distance) ? distance : 0;
  }
  // Follow the order of observed residues. Insertion codes distinguish
  // residues at the same number, alternate atom sites share a color, and
  // gaps in numbering never imply extra coordinates.
  function residueColors(atoms,stops) {
    const groups = new Map(), colors = new Map();
    for (const a of atoms) {
      if (a.hetflag || a.resi==null || !String(a.resi).trim()) continue;
      const chain = JSON.stringify([a.model,a.lchain || a.chain]);
      if (!groups.has(chain)) groups.set(chain,new Map());
      const residues = groups.get(chain), key = JSON.stringify([String(a.resi),a.icode || ""]);
      if (!residues.has(key)) residues.set(key,[]);
      residues.get(key).push(a);
    }
    for (const residues of groups.values()) {
      let index = 0;
      for (const sites of residues.values()) {
        const color = ramp(stops,residues.size===1 ? .5 : index++/(residues.size-1));
        for (const site of sites) colors.set(site,color);
      }
    }
    const legend = colors.size ? [["First residue",ramp(stops,0)],["Midpoint",ramp(stops,.5)],
      ["Last residue",ramp(stops,1)]] : [];
    if (colors.size!==atoms.length) legend.push(["Unavailable",neutral]);
    return {get:a=>colors.get(a) ?? neutral,legend,stops:colors.size ? stops : null};
  }
  // Blank identifiers and a literal dash (or an identifier that happens
  // to be a UI word) must remain distinguishable in either language.
  function legendEntry(mode,label) {
    if (mode==="chain" && label==="") return {name:"No chain ID",literal:false};
    return {name:label,literal:mode==="chain" || mode==="element"};
  }
  const colorCaption = mode=>mode==="role" ? "Structure role" : colorModes[mode];
  const chainId = atom => {
    const id = atom.lchain || atom.chain;
    return id==null || !String(id).trim() ? "" : String(id);
  };
  function resultColorMode(roles,atoms) {
    if (roles?.binder?.length || roles?.target?.length) return "role";
    if (roles?.byChain && atoms.length) {
      const first = chainId(atoms[0]);
      if (atoms.some(a=>chainId(a)!==first)) return "chain";
    }
    return "default";
  }
  // Roles come from the open Results record. Never infer them from the
  // order, size or name of a chain, or save them in a reusable style.
  function roleColors(roles,atoms) {
    const target = new Set(roles?.target), binder = new Set(roles?.binder);
    if (!target.size && !binder.size) return null;
    const palette = {Disease:0xa9a9a9,Binder:0x006400,Other:0xffa500};
    const role = atom=>{
      const id = atom.lchain || atom.chain;
      return binder.has(id) ? "Binder" : target.has(id) ? "Disease" : "Other";
    };
    const visible = new Set(atoms.map(role));
    return {
      legend:Object.entries(palette).filter(([name])=>visible.has(name)),
      get:atom=>atom.elem==="C" ? palette[role(atom)] :
        window.$3Dmol.getColorFromStyle(atom,{colorscheme:"default"}).getHex(),
    };
  }
  function coloring(mode,atoms,changes,metadata,tint=swatches[0],{colorScale="classic",reverseScale=false}={}) {
    const element = a => palette[a.elem] ?? window.$3Dmol.getColorFromStyle(a,{colorscheme:"Jmol"}).getHex();
    const scale = () => reverseScale ? [...scales[colorScale]].reverse() : scales[colorScale];
    if (mode==="order") return residueColors(atoms,scale());
    if (mode==="solid") {
      const color = parseInt(tint.slice(1),16);
      return {get:()=>color,legend:[[tint.toUpperCase(),color]]};
    }
    if (mode === "chain") {
      const keys = Array.from(new Set(atoms.map(chainId))).sort();
      const colors = new Map(keys.map((key,i)=>[key,chains[i%chains.length]]));
      return {get:a=>colors.get(chainId(a)),legend:[...colors]};
    }
    if (mode === "secondary") return {get:a=>a.hetflag?element(a):secondaryColors[sec(a)] ?? neutral,
      legend:[["Helix",secondaryColors.H],["Sheet",secondaryColors.E],["Coil",secondaryColors.C]]};
    if (mode === "edits") return {get:a=>editColors[changes.get(selected(a)) || "Unchanged"],
      legend:Object.entries(editColors).map(([name,color])=>[name,color])};
    if (mode === "b" || mode === "occupancy") {
      const value = a => numeric(metadata ? metadata.get(a)?.[mode] : a[mode] ?? a.properties?.[mode]);
      let min = Infinity, max = -Infinity, missing = false;
      for (const atom of atoms) {
        const n = value(atom);
        if (n === null) { missing = true; continue; }
        min = Math.min(n,min);
        max = Math.max(n,max);
      }
      const stops = scale(), legend = [];
      if (min===max) legend.push([String(min),ramp(stops,.5)]);
      if (min<max) {
        legend.push([String(min),ramp(stops,0)]);
        // Avoid promoting a rounded midpoint to an endpoint or showing
        // the same number for two colors on a narrow input range.
        const mid = min/2+max/2, rounded = Number(mid.toPrecision(4));
        if (mid>min && mid<max) {
          const label = rounded>min && rounded<max ? rounded : mid;
          legend.push([String(label),ramp(stops,.5)]);
        }
        legend.push([String(max),ramp(stops,1)]);
      }
      if (missing) legend.push(["Unavailable",neutral]);
      const span = max-min;
      return {legend,stops:min<max ? stops : null,get(a) {
        const v = value(a);
        if (v===null) return neutral;
        const t = min===max ? .5 : Number.isFinite(span) ? (v-min)/span : (v/2-min/2)/(max/2-min/2);
        return ramp(stops,t);
      }};
    }
    return {get:element,legend:mode==="default" ? [] : [...new Set(atoms.map(a=>a.elem))].map(key=>[key,element({elem:key})])};
  }

  // Build trace groups from the live positions, including recent insertions.
  // Missing anchors and explicitly disconnected peptide bonds break the trace.
  function traceGroups(atoms,graph) {
    const groups = new Map();
    for (const a of atoms) {
      if (a.hetflag || numeric(a.occupancy) === 0) continue;
      const key = JSON.stringify([a.chain,a.resi,a.icode || ""]);
      if (!groups.has(key)) groups.set(key,{members:[],chain:a.chain,number:a.resi,modelId:a.model});
      const group = groups.get(key);
      group.members.push(a);
      if (protein(a) && (!group.atom || !a.altLoc)) group.atom = a;
    }
    const list = [];
    for (const group of groups.values()) {
      if (!group.atom) continue;
      group.anchor = group.atom.serial;
      const prev = list.at(-1);
      if (prev && graph) {
        const c = prev.members.find(a=>a.atom==="C"), n = group.members.find(a=>a.atom==="N");
        if (c && n && graph.bonds.get(window.StructureModel.edge(c.editId,n.editId)) === 0) group.breakBefore = true;
      }
      list.push(group);
    }
    return list;
  }

  // Ray / triangle intersection on the actual rendered surface. Avoid
  // projecting or cloning a large vertex array on every camera change.
  // At a color boundary the strongest barycentric weight wins the pick.
  function surfaceSite(meshes,[x,y,z],[dx,dy,dz],visible) {
    let best = Infinity, site;
    for (const {vertexArr:p,faceArr:f} of meshes) {
      for (let i=0;i<f.length;i+=3) {
        const a=p[f[i]], b=p[f[i+1]], c=p[f[i+2]];
        const ux=b.x-a.x, uy=b.y-a.y, uz=b.z-a.z;
        const vx=c.x-a.x, vy=c.y-a.y, vz=c.z-a.z;
        const px=dy*vz-dz*vy, py=dz*vx-dx*vz, pz=dx*vy-dy*vx;
        const det=ux*px+uy*py+uz*pz;
        if (Math.abs(det)<1e-10) continue;
        const tx=x-a.x, ty=y-a.y, tz=z-a.z;
        const u=(tx*px+ty*py+tz*pz)/det;
        if (u<0 || u>1) continue;
        const qx=ty*uz-tz*uy, qy=tz*ux-tx*uz, qz=tx*uy-ty*ux;
        const v=(dx*qx+dy*qy+dz*qz)/det;
        if (v<0 || u+v>1) continue;
        const t=(vx*qx+vy*qy+vz*qz)/det;
        if (t<0 || t>=best || !visible([x+dx*t,y+dy*t,z+dz*t])) continue;
        best=t;
        site=(1-u-v>=Math.max(u,v) ? a : u>=v ? b : c).atomid;
      }
    }
    return site;
  }

  // Barycentric mesh lines use three consecutive vertex IDs per face.
  // Keep the smooth, area-weighted vertex normals across triangle borders.
  // Build one 16-bit batch at a time and keep the original mesh for picks.
  function* wireBatches({vertexArr:p,faceArr:f}) {
    const normals = p.map(()=>({x:0,y:0,z:0}));
    for (let i=0;i<f.length;i+=3) {
      const a=p[f[i]], b=p[f[i+1]], c=p[f[i+2]];
      const ux=b.x-a.x, uy=b.y-a.y, uz=b.z-a.z;
      const vx=c.x-a.x, vy=c.y-a.y, vz=c.z-a.z;
      const x=uy*vz-uz*vy, y=uz*vx-ux*vz, z=ux*vy-uy*vx;
      for (let j=i;j<i+3;j++) {
        const n=normals[f[j]];
        n.x+=x; n.y+=y; n.z+=z;
      }
    }
    for (const n of normals) {
      const k=1/(Math.hypot(n.x,n.y,n.z) || 1);
      n.x*=k; n.y*=k; n.z*=k;
    }
    for (let i=0;i<f.length;i+=60000) {
      const indices=Array.from(f.slice(i,i+60000));
      yield {vertexArr:indices.map(k=>p[k]),normalArr:indices.map(k=>normals[k]),faceArr:indices.map((_,k)=>k)};
    }
  }

  // Use the bundled 3Dmol surface worker directly. An in-flight computation
  // belongs to one model revision and cannot publish into a different scene.
  class SurfaceLayer {
    constructor(owner) {
      this.owner = owner;
      this.workers = [];
      this.shapes = [];
    }
    hide() {
      for (const shape of this.shapes) this.owner.viewer.removeShape(shape);
      this.shapes = [];
      if (this.workers.length) this.cancel();
    }
    cancel(complete=false) {
      this.workers.forEach(worker=>worker.terminate());
      this.workers = [];
      this.job?.settle?.(complete);
      this.job = null;
    }
    // A captured video frame cannot use the temporary atomic placeholder.
    wait() {
      const job = this.job;
      if (job) return job.promise ??= new Promise(resolve=>{ job.settle=resolve; });
    }
    clear() {
      this.hide();
      this.key = this.meshes = this.atoms = this.color = null;
    }
    pick(origin,ray,visible) {
      if (!this.shapes.length || !this.meshes) return;
      return this.atoms[surfaceSite(this.meshes,origin,ray,visible)];
    }
    update(atoms,revision,getColor) {
      const mol = window.$3Dmol;
      const same = this.key === atoms[0] && this.revision === revision;
      if (!same) this.clear();
      this.key = atoms[0];
      this.revision = revision;
      this.atoms = atoms;
      this.color = getColor;
      if (this.meshes) return this.display();
      if (this.job) return;
      const job = this.job = {};
      const fail = () => {
        if (this.job !== job) return;
        this.cancel();
        this.owner.surfaceFailed();
      };
      try {
        const bounds = mol.getExtent(atoms,true);
        const [dx,dy,dz] = bounds[1].map((n,i)=>n-bounds[0][i]);
        const volume = dx*dy*dz;
        if (!mol.SurfaceWorker || !Number.isFinite(volume) || volume>2e8 || Math.max(dx,dy,dz)>5000) return fail();
        const parts = this.owner.viewer.carveUpExtent(bounds,atoms,atoms).filter(p=>p.toshow.length);
        if (!parts.length) return fail();
        const sites = atoms.map(({x,y,z,elem},serial)=>({x,y,z,elem,serial}));
        const meshes = [];
        let completed = 0;
        this.owner.status("Building surface…");
        const submit = worker => {
          const part = parts.pop();
          if (part) worker.postMessage({type:mol.SurfaceType.MS,expandedExtent:part.extent,
            extendedAtoms:part.atoms,atomsToShow:part.toshow});
        };
        const count = parts.length;
        for (let i=0;i<Math.min(2,count);i++) {
          const worker = new Worker(mol.SurfaceWorker);
          this.workers.push(worker);
          worker.onerror = event => { event.preventDefault(); fail(); };
          worker.onmessage = ({data}) => {
            if (job !== this.job) return;
            try {
              if (data.faces.length) meshes.push(...mol.splitMesh({vertexArr:data.vertices,faceArr:data.faces}));
              if (++completed < count) return submit(worker);
              if (!meshes.length) return fail();
              this.meshes = meshes;
              this.display();
              this.owner.viewer.render();
              this.cancel(true);
              this.owner.status("");
            } catch { fail(); }
          };
          worker.postMessage({type:-1,atoms:sites,volume});
          submit(worker);
        }
      } catch { fail(); }
    }
    display() {
      const {viewer,state} = this.owner, mol = window.$3Dmol;
      for (const shape of this.shapes) viewer.removeShape(shape);
      this.shapes = [];
      const opacity = state.style==="glass" ? state.opacity/100 : 1;
      const colors = this.atoms.map(a=>mol.CC.color(this.color(a)));
      const wire = state.style==="mesh";
      for (const part of this.meshes) {
        const batches = wire && this.owner.material.available ? wireBatches(part) : [part];
        for (const {vertexArr,normalArr,faceArr} of batches) {
          if (!faceArr.length) continue;
          const shape = viewer.addShape({opacity,wireframe:wire && !this.owner.material.available});
          this.shapes.push(shape);
          shape.addCustom({vertexArr,normalArr,faceArr,colorArr:vertexArr.map(p=>colors[p.atomid] || colors[0])});
          // GLShape otherwise repaints every vertex solid black on attachment.
          shape.color = undefined;
          shape.finalize();
        }
      }
    }
  }

  // Reserve space for an explicit count when a printed key exceeds three
  // rows. The selection swatch goes first and cannot be lost to overflow.
  function legendLayout(entries,maximum,size,measure) {
    const rows = [];
    const length = (name,gap) => Math.min(maximum,measure(name)+size*gap);
    let omitted = 0;
    for (const [name,color] of entries) {
      const width = length(name,2.1);
      let row = rows.at(-1);
      if (!row || row.width+width>maximum) {
        if (rows.length===3) {
          omitted = entries.length-rows.reduce((sum,r)=>sum+r.items.length,0);
          while (row.items.length && row.width+length("+"+omitted,1)>maximum) {
            row.width = row.items.pop().x;
            omitted++;
          }
          const marker = "+"+omitted;
          row.items.push({name:marker,x:row.width});
          row.width += length(marker,1);
          break;
        }
        rows.push(row={width:0,items:[]});
      }
      row.items.push({name,color,x:row.width});
      row.width += width;
    }
    return {rows,omitted};
  }

  // A pinch is a ratio of finger separations. The stock drag zoom uses a
  // fixed minimum travel in world units, which can cross small models in
  // one gesture. Approach the model for the first part of the motion, then
  // narrow the lens. Neither the clipping planes nor geometry are scaled.
  function zoomFrame(base,distance,lens,factor,axis) {
    if (![base,distance,lens,factor,axis].every(n=>Number.isFinite(n) && n>0)) return null;
    const home = base/axis;
    const ratio = Math.max(1/3,Math.min(32,home*factor*lens/distance));
    const extent = home/ratio;
    const eye = Math.max(1,.6*base/axis,extent);
    return {distance:eye,lens:eye/extent,ratio};
  }
  function zoomFov(fov,lens) {
    return lens===1 ? fov : Math.atan(Math.tan(fov*Math.PI/360)/lens)*360/Math.PI;
  }
  // Shift the pivot in its screen plane, in the inverse camera basis.
  // This preserves a detail under the midpoint as the fingers spread,
  // and two fingers moving together pan without changing orientation.
  function cameraBasis(view) {
    const {Matrix4,Quaternion} = window.$3Dmol;
    return new Matrix4().setRotationFromQuaternion(new Quaternion(...view.slice(4))).elements;
  }
  function panView(view,x,y,r=cameraBasis(view)) {
    for (let i=0;i<3;i++) view[i] += x*r[4*i]-y*r[4*i+1];
  }
  // A Results card may show only one part of the model. Bond endpoints
  // use model indices, so never index a filtered list by position alone.
  const cameraIndices = new WeakMap();
  function cameraNeighbor(points,index) {
    if (points[index]?.index===index) return points[index];
    let byIndex = cameraIndices.get(points);
    if (!byIndex) {
      byIndex = new Map();
      for (const atom of points) byIndex.set(atom.index,atom);
      cameraIndices.set(points,byIndex);
    }
    return byIndex.get(index);
  }
  // Keep some geometry inside the frame without pinning its centre there.
  // At high magnification a sphere can be wider than the entire screen,
  // or a visible stick can have both of its endpoints outside the frame.
  function retainDetail(points,index,view,r,eye,angle,aspect,ortho,slab,model) {
    if (!points?.length || !(aspect>0)) return -1;
    const tangent = Math.tan(angle*Math.PI/360);
    let best = Infinity, sx = 0, sy = 0, chosen = -1;
    const consider = (right,down,depth,j,style,atom)=>{
      if (depth < -slab.far || depth > -slab.near || (!ortho && depth>=eye-1)) return false;
      const halfHeight = tangent*(ortho ? eye : eye-depth);
      const limitX = .74*halfHeight*aspect, limitY = .6*halfHeight;
      const dx = Math.max(-limitX,Math.min(limitX,right))-right;
      const dy = Math.max(-limitY,Math.min(limitY,down))-down;
      if (!dx && !dy) return true;
      let cost = dx*dx+dy*dy, fraction = 1;
      if (style && !style.hidden && style.opacity!==0) {
        // Leave part of the disc inside the safe rectangle. Use the
        // renderer's radius and scale, excluding invisible pick handles.
        const radius = atom ? model?.getRadiusFromStyle?.(atom,style) : style.radius;
        if (radius>0 && Number.isFinite(radius)) {
          const margin = .8*radius;
          if (cost<=margin*margin) return true;
          fraction -= margin/Math.sqrt(cost);
          cost *= fraction*fraction;
        }
      }
      if (cost<best) { best=cost; sx=dx*fraction; sy=dy*fraction; chosen=j; }
      return false;
    };
    // Try the previous anchor first. A normal pan over the same object
    // takes constant time, even on a large model.
    for (let i=0;i<points.length;i++) {
      const j = (i+index)%points.length, atom = points[j];
      const x = atom.x+view[0], y = atom.y+view[1], z = atom.z+view[2];
      const depth = x*r[2]+y*r[6]+z*r[10];
      const right = x*r[0]+y*r[4]+z*r[8], down = -(x*r[1]+y*r[5]+z*r[9]);
      if (consider(right,down,depth,j,atom.style?.sphere,atom)) return j;
      const stick = atom.style?.stick;
      if (!stick || stick.hidden || stick.opacity===0 || !atom.bonds?.length) continue;
      for (const id of atom.bonds) {
        if (id<atom.index) continue;
        const b = cameraNeighbor(points,id);
        const end = b?.style?.stick;
        if (!end || end.hidden || end.opacity===0) continue;
        // Closest point on this segment to the view axis. Rotate the
        // displacement only, then evaluate the frustum at that depth.
        const u=b.x-atom.x, v=b.y-atom.y, w=b.z-atom.z;
        const dx=u*r[0]+v*r[4]+w*r[8], dy=-(u*r[1]+v*r[5]+w*r[9]);
        const length2 = dx*dx+dy*dy;
        const along = -(right*dx+down*dy);
        if (along<=0 || along>=length2) continue;
        const t=along/length2, dz=u*r[2]+v*r[6]+w*r[10];
        if (consider(right+t*dx,down+t*dy,depth+t*dz,j,t<=.5?stick:end)) return j;
      }
    }
    if (best<Infinity) panView(view,sx,sy,r);
    return chosen;
  }
  const previewCameras = new WeakMap();
  class TouchCamera {
    constructor(viewer,host,hooks={}) {
      this.viewer = viewer;
      this.host = host;
      this.hooks = hooks;
      this.fov = viewer.fov || 20;
      this.base = 0;
      this.lens = 1;
      this.anchor = 0;
      let pinch;
      const touch = event=>{
        const fingers = event.targetTouches;
        // Android can dismiss a window or move it between displays before
        // delivering touchend. A fresh first finger starts a fresh gesture.
        if (event.type==="touchstart" && fingers.length===1) pinch = null;
        if (event.type==="touchcancel") {
          viewer.isDragging = viewer.touchHold = false;
          clearTimeout(viewer.longTouchTimeout);
        }
        if (!pinch && (event.type!=="touchstart" || fingers.length!==2 ||
            event.target!==viewer.getCanvas() || hooks.blocked?.())) return;
        event.preventDefault();
        event.stopPropagation();
        if (event.type==="touchcancel" || !fingers.length) { pinch = null; return; }
        // Lifting one finger must not start an orbit or select an atom.
        if (fingers.length!==2) { pinch = {}; return; }
        const [a,b] = fingers;
        const point = {x:(a.clientX+b.clientX)/2, y:(a.clientY+b.clientY)/2,
          span:Math.hypot(a.clientX-b.clientX,a.clientY-b.clientY)};
        if (!pinch) {
          // The first finger may already have started a one-finger drag.
          viewer.isDragging = viewer.touchHold = false;
          clearTimeout(viewer.longTouchTimeout);
        } else if (pinch.span>=4 && point.span>=4 && !hooks.blocked?.()) {
          this.zoom(point.span/pinch.span,pinch,point);
        }
        pinch = point;
      };
      if (viewer.getCanvas) for (const name of ["touchstart","touchmove","touchend","touchcancel"]) {
        host.addEventListener(name,touch,{capture:true,passive:false});
      }
      // The canvas handles one-finger rotation. At high magnification a
      // hollow object can rotate out of the frame between two moves.
      const orbit = () => { if (viewer.isDragging) this.keepVisible(); };
      if (viewer.getCanvas) for (const name of ["touchmove","mousemove"]) {
        host.addEventListener(name,orbit,{passive:true});
      }
    }
    save() { return {base:this.base,lens:this.lens}; }
    restore({base=0,lens=1}={},distance) {
      this.base = base;
      if (!base) this.anchor = 0;
      if (this.lens!==lens) {
        this.lens = lens;
        if (this.hooks.projection) this.hooks.projection();
        else this.viewer.setCameraParameters({fov:zoomFov(this.fov,lens)});
      }
      if (distance>0 && this.hooks.detail) {
        const axis = base && shortAxis(this.host.clientWidth,this.host.clientHeight);
        this.hooks.detail(axis ? base*lens/(distance*axis) : 1,axis);
      }
    }
    keepVisible() {
      if (this.lens<=1 || this.hooks.blocked?.()) return false;
      const view = this.viewer.getView(), [x,y,z] = view;
      if (!this.constrain(view)) return false;
      if (Math.hypot(view[0]-x,view[1]-y,view[2]-z)>1e-6) this.viewer.setView(view);
      return true;
    }
    // A tall screen can show a detail beyond either edge of a square
    // dock at the same scale. Check the destination viewport at its new
    // eye distance, preserving the original bookmark or editor snapshot.
    reframe(view,distance,from,to) {
      const pose = matchFraming(view.slice(),distance,from,to);
      if (this.lens>1 && to) this.constrain(pose,distance+(view[3]-pose[3]));
      return pose;
    }
    constrain(view,distance=this.viewer.getPerceivedDistance(),manual=false) {
      if (!this.base && !manual) return;
      const {clientWidth:w,clientHeight:h} = this.host;
      const points = this.hooks.points?.() || this.points;
      if (!points?.length || !w || !h) return;
      const next = retainDetail(points,this.anchor,view,cameraBasis(view),distance,
        zoomFov(this.fov,this.lens),w/h,this.viewer.camera.ortho,this.viewer.getSlab(),this.viewer.getModel?.());
      if (next<0) return false;
      this.anchor = next;
      return true;
    }
    // A single tap or Shift+arrow moves one eighth of the shorter edge.
    // Work in the current projection so the step stays useful at 32×.
    pan(key) {
      if (!Object.hasOwn(panSteps,key) || this.hooks.blocked?.()) return;
      const {viewer,host} = this;
      const size = Math.min(host.clientWidth,host.clientHeight);
      if (!size) return;
      const [x,y] = panSteps[key], view = viewer.getView();
      const step = this.plane().unit*size/8;
      panView(view,x*step,y*step);
      this.constrain(view,viewer.getPerceivedDistance(),true);
      viewer.setView(view);
    }
    plane() {
      const {host,viewer} = this;
      const rect = viewer.getCanvas().getBoundingClientRect();
      const unit = 2*Math.tan(this.fov*Math.PI/360)/host.clientHeight;
      return {x:rect.x+host.clientWidth/2,y:rect.y+host.clientHeight/2,unit:unit*viewer.getPerceivedDistance()/this.lens};
    }
    zoom(factor,before,after) {
      const {viewer,host,hooks} = this;
      if (hooks.blocked?.()) return;
      if (!before && !this.base && !host.ownerDocument.defaultView.matchMedia("(any-pointer: coarse)").matches &&
          !host.ownerDocument.getElementById("phone-connection")) return viewer.zoom(factor);
      const previous = before && this.plane();
      // Let the dock expand once. Remaining motion belongs to the new
      // canvas, whose size and centre may both have changed.
      if (hooks.prepare) {
        factor = hooks.prepare(factor,!!before);
        if (!factor) return;
      }
      const axis = shortAxis(host.clientWidth,host.clientHeight);
      if (!axis) return;
      const distance = viewer.getPerceivedDistance();
      const base = this.base || distance*axis/this.lens;
      const next = zoomFrame(base,distance,this.lens,factor,axis);
      if (!next) return;
      const view = viewer.getView().slice();
      view[3] += distance-next.distance;
      this.restore({base,lens:next.lens},next.distance);
      if (before) {
        const current = this.plane();
        const now = current.unit*next.distance/distance;
        const dx = (after.x-current.x)*now-(before.x-previous.x)*previous.unit;
        const dy = (after.y-current.y)*now-(before.y-previous.y)*previous.unit;
        if (dx || dy) panView(view,dx,dy);
      }
      this.constrain(view,next.distance);
      viewer.setView(view);
    }
  }

  // The Results panes are separate viewers. Provide the same camera keys
  // as the main scene, and a compact set of single-click alternatives to drag.
  function previewControls(viewer,stage) {
    const panel = stage.closest?.("figure");
    const summary = panel?.querySelector(".atom-summary");
    if (!summary || q(summary,".sv-orbit")) return;
    const doc = stage.ownerDocument;
    const actions = [
      ["ArrowLeft","Rotate left","M20 12H4m7-7-7 7 7 7",()=>viewer.rotate(-10,"y")],
      ["ArrowRight","Rotate right","M4 12h16m-7-7 7 7-7 7",()=>viewer.rotate(10,"y")],
      ["ArrowUp","Rotate up","M12 20V4m-7 7 7-7 7 7",()=>viewer.rotate(-10,"x")],
      ["ArrowDown","Rotate down","M12 4v16m-7-7 7 7 7-7",()=>viewer.rotate(10,"x")],
      ["-","Zoom out","M5 12H19",()=>previewCameras.get(viewer).zoom(1/1.17)],
      ["+","Zoom in","M5 12H19M12 5v14",()=>previewCameras.get(viewer).zoom(1.17)],
    ];
    function button(name,path) {
      const node = doc.createElement("button");
      node.type = "button";
      node.title = name;
      node.setAttribute("aria-label",name);
      node.setAttribute("aria-describedby",stage.id+"-caption");
      node.innerHTML = '<svg width="18" height="18" viewBox="0 0 24 24" aria-hidden="true" fill="none" '+
        'stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="'+path+'"/></svg>';
      return node;
    }
    const open = button("Camera controls",
      "M9 5l3-3 3 3m4 4 3 3-3 3m-4 4-3 3-3-3M5 15l-3-3 3-3M9 12a3 3 0 1 0 6 0 3 3 0 1 0-6 0");
    open.className = "sv-orbit";
    const controls = doc.createElement("div");
    controls.id = stage.id+"-camera";
    controls.className = "sv-orbit-controls";
    controls.setAttribute("role","group");
    controls.setAttribute("aria-label","Camera controls");
    open.setAttribute("aria-controls",controls.id);
    function expand(value) {
      open.setAttribute("aria-expanded",String(value));
      controls.hidden = !value;
    }
    expand(false);
    open.addEventListener("click",()=>expand(controls.hidden));
    controls.addEventListener("keydown",event=>{
      if (event.key!=="Escape") return;
      event.preventDefault();
      event.stopPropagation();
      expand(false);
      open.focus();
    });
    const keys = new Map();
    for (const [key,name,path,move] of actions) {
      const control = button(name,path);
      const apply = () => {
        move();
        if (key.startsWith("Arrow")) previewCameras.get(viewer).keepVisible();
      };
      control.addEventListener("click",apply);
      controls.append(control);
      keys.set(key,apply);
    }
    controls.insertAdjacentHTML("beforeend",panControls());
    controls.querySelector(".sv-pan").addEventListener("click",event=>{
      const button = event.target.closest("[data-pan]");
      if (button) previewCameras.get(viewer).pan(button.dataset.pan);
    });
    keys.set("0",()=>q(panel,".atom-reset").click());
    summary.append(open,controls);
    stage.tabIndex = 0;
    stage.setAttribute("aria-description","Use the arrow keys to rotate, Shift and arrows to pan, + or − to zoom, and 0 to reset.");
    stage.addEventListener("keydown",event=>{
      if (event.altKey || event.ctrlKey || event.metaKey || event.isComposing) return;
      const move = keys.get(event.key==="=" ? "+" : event.key==="−" ? "-" : event.key);
      if (!move) return;
      event.preventDefault();
      event.stopPropagation();
      if (event.shiftKey && Object.hasOwn(panSteps,event.key)) previewCameras.get(viewer).pan(event.key);
      else move();
    });
  }

  // A paused canvas can lose its displayed pixels while the app is in the
  // background, even when its GL context and CSS size are unchanged. Share
  // one wake listener per document without retaining removed Results cards.
  const repaint = new WeakMap(), observed = new WeakMap(), watched = new WeakSet();
  function observeDocument(doc,win) {
    if (observed.has(doc)) return observed.get(doc);
    let frame, refreshAll = false;
    const wake = event => {
      win.cancelAnimationFrame(frame);
      if (doc.hidden) return;
      // A visibility change can blank every canvas. A context loss only
      // affects viewers using that context. Keep a pending page refresh
      // when both events arrive in the same animation frame.
      if (event?.type!=="webglcontextlost") refreshAll = true;
      frame = win.requestAnimationFrame(() => {
        const resume = refreshAll;
        refreshAll = false;
        if (doc.hidden) return;
        for (const node of doc.querySelectorAll("[data-structure-viewport]")) {
          if (node.clientWidth && node.clientHeight && node.checkVisibility?.() !== false) repaint.get(node)?.(resume);
        }
      });
    };
    observed.set(doc,wake);
    doc.addEventListener("visibilitychange", wake);
    win.addEventListener("pageshow", event => { if (event.persisted) wake(); });
    return wake;
  }
  function redrawOnReturn(stage, viewer, ready) {
    const doc = stage?.ownerDocument, win = doc?.defaultView;
    if (!win?.requestAnimationFrame || !stage.setAttribute) return;
    stage.setAttribute("data-structure-viewport", "");
    repaint.set(stage, resume => {
      if (ready && !ready()) return;
      if (viewer.getRenderer().isLost()) viewer.resize();
      else if (resume) viewer.show();
    });
    // A shared OffscreenCanvas fires the event on the drawing surface,
    // never on the individual bitmap presenters watched by GLViewer.
    const wake = observeDocument(doc,win);
    const watch = () => {
      const canvas = viewer.getRenderer?.()?.getContext?.()?.canvas;
      if (!canvas?.addEventListener || watched.has(canvas)) return;
      watched.add(canvas);
      canvas.addEventListener("webglcontextlost",wake,{once:true});
    };
    watch();
    return watch;
  }

  // Reports can extend many screens below the visible panel. Refine only
  // cards the reader can see, including those scrolled into view later.
  const previewObservers = new WeakMap(), previewLights = new WeakMap(), visibleCards = new WeakSet();
  function refinePreview(stage, material) {
    const doc = stage?.ownerDocument, win = doc?.defaultView;
    if (!material || !win) return;
    material.canRefine = () => {
      if (win.IntersectionObserver && !visibleCards.has(stage) && !material.samples?.resumeRefinement) return false;
      const active = doc.fullscreenElement || doc.querySelector("dialog.sv-window[open]");
      return !active || active.contains(stage);
    };
    previewLights.set(stage,material);
    if (!win.IntersectionObserver) return;
    if (!previewObservers.has(doc)) {
      previewObservers.set(doc,new win.IntersectionObserver(entries=>{
        for (const {target,isIntersecting} of entries) {
          const samples = previewLights.get(target)?.samples;
          if (isIntersecting) {
            visibleCards.add(target);
            if (samples && !samples.refined) samples.queue();
          } else {
            visibleCards.delete(target);
            if (!samples?.resumeRefinement) samples?.cancel();
          }
        }
      }));
    }
    previewObservers.get(doc).observe(stage);
  }

  class StructureView {
    // Fullscreen removes the frame from the panel's scrollable content.
    // The browser can clamp the outer scroll position all the way to zero.
    static previewReturn(button) {
      const doc = button.ownerDocument, frame = doc.defaultView.frameElement;
      const scroll = frame?.closest("#panel-scroll") || doc.scrollingElement;
      const top = scroll?.scrollTop;
      return () => {
        if (!button.getClientRects().length) return;
        button.focus({preventScroll:true});
        if (scroll) scroll.scrollTop = top;
        // An adjacent card can remain partly in the viewport while the
        // dialog covers it. Its idle pass was skipped, and closing the
        // dialog need not cross an IntersectionObserver threshold.
        for (const stage of doc.querySelectorAll("[data-structure-viewport]")) {
          const light = previewLights.get(stage);
          if (light?.samples && !light.samples.refined && light.canRefine()) light.samples.queue();
        }
      };
    }
    // An embedded Results page can be many screens tall. When native
    // fullscreen is unavailable, constrain its host to the actual viewport.
    // Reuse the live figure so its WebGL context and form state stay intact.
    static fillPreview(figure,button,closed) {
      const doc = figure.ownerDocument, win = doc.defaultView;
      const frame = win.frameElement?.id === "workflow-frame" ? win.frameElement : null;
      const dialog = doc.createElement("dialog");
      dialog.className = "sv-window";
      const caption = figure.querySelector("figcaption");
      if (caption?.id) dialog.setAttribute("aria-labelledby",caption.id);
      const restore = () => {
        if (figure.parentNode !== dialog) return;
        win.removeEventListener("pagehide",restore);
        dialog.close();
        figure.removeAttribute("data-fill-window");
        frame?.removeAttribute("data-fill-window");
        dialog.replaceWith(figure);
        closed();
      };
      dialog.addEventListener("cancel",e => { e.preventDefault(); restore(); });
      dialog.addEventListener("close",restore);
      win.addEventListener("pagehide",restore);
      figure.replaceWith(dialog);
      dialog.append(figure);
      frame?.setAttribute("data-fill-window","");
      figure.setAttribute("data-fill-window","");
      try {
        dialog.showModal();
        button.focus({preventScroll:true});
      } catch (error) {
        restore();
        throw error;
      }
      return restore;
    }
    // 3Dmol already observes the canvas size. Keep its camera zoom relative
    // to the short edge and leave geometry alone. Reset uses the original
    // fit, even after the user zoomed or the panel started out hidden.
    static previewFrame(viewer,stage,scale=1,points) {
      let camera = previewCameras.get(viewer);
      if (!camera) {
        camera = new TouchCamera(viewer,stage);
        previewCameras.set(viewer,camera);
      }
      camera.restore();
      camera.points = points;
      previewControls(viewer,stage);
      const axis = ()=>shortAxis(stage.clientWidth,stage.clientHeight);
      const initial = axis() || 1;
      viewer.zoom(scale*initial,0);
      const home = viewer.getView(), distance = viewer.getPerceivedDistance();
      let current = initial;
      return {
        optics:()=>camera.save(),
        resetLens:()=>camera.restore(),
        restore() {
          camera.restore();
          current = axis() || current;
          viewer.setView(matchFraming(home,distance,initial,current));
        },
        resize() {
          const next = axis();
          if (!next || current===next) return;
          const pose = camera.reframe(viewer.getView(),viewer.getPerceivedDistance(),current,next);
          current = next;
          viewer.setView(pose);
        },
      };
    }
    // A pin is a GPU sprite, outside the locale observer's DOM tree. Keep
    // its source caption for language changes without retaining old pins.
    static previewLabel(viewer, caption, style) {
      const renderer = viewer.getRenderer?.();
      if (!previewMaterials.has(viewer) || !window.StructureLighting ||
          !renderer?.sprites?.render || !viewer.projector?.projectVector) {
        return viewer.addLabel(caption(previewText), style);
      }
      const density = Math.min(3,Math.max(2,Math.ceil(renderer.devicePixelRatio || 1)));
      const label = viewer.addLabel(caption(previewText), {
        ...style, font:"system-ui, sans-serif", fontSize:13*density, padding:5*density,
        borderColor:style.backgroundColor, borderThickness:density,
        backgroundColor:0x101e2d, backgroundOpacity:.96,
      },undefined,true);
      previewCaptions.set(label.sprite, {caption,density});
      return label;
    }
    // The small Results viewers have their own camera and geometry. Reuse
    // the same materials without adding a second set of controls to each.
    static previewLighting(viewer,detail=false,stage) {
      let apply = previewMaterials.get(viewer);
      if (!apply) {
        const doc = stage?.ownerDocument;
        const watch = redrawOnReturn(stage, viewer);
        // The shell can mount an existing Results document or change its
        // theme after the canvas is live. Preserve the camera and selection.
        let previous, useDetail;
        const material = window.StructureLighting && new window.StructureLighting(viewer,()=>{
          watch?.();
          if (useDetail) viewer.setViewStyle({style:"ambientOcclusion",strength:.8});
        });
        if (material) material.placeLabels = (...args) => placePins(viewer,...args);
        refinePreview(stage,material);
        const update = () => {
          const dark = useDetail || doc?.documentElement.matches(".game-workflow:not(.classic)");
          const mode = useDetail ? "detail" : dark ? "studio" : "paper";
          if (mode===previous) return false;
          previous = mode;
          if (stage) viewer.setBackgroundColor(useDetail ? 0x070e1b : dark ? 0x0a141c : 0xffffff,dark ? 0 : 1);
          material?.update(dark ? presets.studio : presets.daylight);
          return true;
        };
        if (doc?.defaultView?.MutationObserver) {
          new doc.defaultView.MutationObserver(changes => {
            if (changes.some(c => c.attributeName==="lang")) {
              for (const label of viewer.labels || []) {
                const caption = previewCaptions.get(label.sprite)?.caption(previewText);
                if (caption && caption!==label.text) viewer.setLabelText(label,caption);
              }
            }
            if (update()) viewer.render();
          }).observe(doc.documentElement,{attributes:true,attributeFilter:["class","lang"]});
        }
        apply = enabled => { useDetail=enabled; update(); };
        previewMaterials.set(viewer,apply);
      }
      apply(detail);
    }
    constructor(viewer,gl,options={}) {
      this.viewer = viewer;
      this.gl = gl;
      this.host = options;
      this.state = new ViewState();
      this.defaultColor = "default";
      this.perspectiveFov = viewer.fov || 20;
      this.camera = new TouchCamera(viewer,gl,{
        points:()=>this.atoms,
        projection:()=>this.projection(),prepare:options.prepareZoom,detail:options.detailZoom,
        blocked:()=>this.locked || this.exporting || this.editor?.drag,
      });
      const watch = redrawOnReturn(gl, viewer, () => this.model && !this.locked && !this.exporting);
      this.material = new window.StructureLighting(viewer,()=>{
        watch?.();
        this.effects();
        this.sync();
      });
      this.panels = [];
      this.bookmarks = new Map();
      this.surface = new SurfaceLayer(this);
      this.material.canRefine = () => this.state.smooth && this.model && !this.locked &&
        !this.moving && !this.exporting && !this.surface.job && !this.editor?.drag;
      this.material.onSamplingError = () => {
        for (const panel of this.panels) this.rendererInfo(panel);
      };
      this.legend = [];
      this.keyBox = document.createElement("div");
      this.keyBox.className = "sv-keybox";
      this.keyBox.setAttribute("aria-hidden","true");
      this.keyBox.innerHTML = '<div class="sv-key" hidden></div><div class="sv-scale" hidden></div>';
      this.key = q(this.keyBox,".sv-key");
      this.scale = q(this.keyBox,".sv-scale");
      (gl.closest(".stage") || gl.parentElement).append(this.keyBox);
      this.message = "";
      this.change = this.change.bind(this);
      this.normalStyle = options.select;
      if (this.normalStyle) {
        for (const [key,title] of Object.entries(styles)) {
          if (!this.normalStyle.querySelector('[value="'+key+'"]')) this.normalStyle.add(new Option(title,key));
        }
        this.state.style = this.normalStyle.value;
        this.normalStyle.onchange = () => this.change("style",this.normalStyle.value);
      }
      const activity = () => {
        if (!this.model || this.exporting || this.locked || this.editor?.drag) return;
        this.interaction(true);
        clearTimeout(this.rest);
        this.rest = setTimeout(()=>this.interaction(false),165);
      };
      gl.addEventListener("wheel",activity,{passive:true});
      gl.addEventListener("pointermove",e=>{
        if (!e.buttons) return;
        // The editor manages quality for its own primary gestures. A lost
        // capture can redirect their final move here with the button down.
        const editor=this.editor?.editor;
        if (editor?.editing && editor.mode!=="camera" && e.buttons===1) return;
        activity();
      },{passive:true});
    }
    controls(root,edit=false) {
      root.classList.add("structure-views");
      root.innerHTML = controlsMarkup(edit);
      this.panels.push(root);
      window.StructureStudio?.bindTurn(root,this);
      q(root,".sv-reference").hidden = !this.pin;
      bindLamp(root);
      this.syncBookmarks();
      this.syncStyles(root);
      const stylesPanel = q(root,".sv-saved");
      stylesPanel.addEventListener("toggle",()=>{ if (stylesPanel.open) this.syncStyles(root); });
      q(root,".sv-lighting").addEventListener("toggle",()=>this.rendererInfo(root));
      root.addEventListener("click",event=>{
        const button = event.target.closest("button");
        if (!button || this.locked) return;
        this.flushSlides();
        if (button.closest(".sv-saved")) return this.styleAction(root,button);
        if (button.classList.contains("sv-unpin")) { this.setPin(null); return; }
        if (button.classList.contains("sv-match")) {
          const axis = shortAxis(this.gl.clientWidth,this.gl.clientHeight);
          if (axis && this.pin?.camera && !this.exporting && !this.editor?.drag) {
            this.host.pause?.();
            this.state.shape = this.pin.shape;
            this.state.resolution = this.pin.resolution;
            this.recallCamera(this.pin.camera,axis);
            this.pin.matched = !!this.pin.frame;
            this.printSize();
          }
          return;
        }
        if (button.classList.contains("sv-save") || button.classList.contains("sv-inspect")) {
          this.download(button.classList.contains("sv-inspect"));
          return;
        }
        if (button.classList.contains("sv-frame-edits")) { this.editor?.fitChanges(); return; }
        if (button.dataset.bookmark) return this.bookmark(button);
        if (button.dataset.forget) {
          this.bookmarks.delete(button.dataset.forget);
          this.syncBookmarks();
          button.previousElementSibling.focus();
          return;
        }
        if (button.dataset.style) this.change("style",button.dataset.style);
        if (button.dataset.tint) this.change("tint",button.dataset.tint);
        if (button.dataset.pan) {
          this.host.pause?.();
          this.camera.pan(button.dataset.pan);
        }
        if (button.dataset.camera) {
          this.host.pause?.();
          const base = this.framingBase();
          const view = [...this.viewer.getView().slice(0,4),...orientations[button.dataset.camera]];
          this.camera.constrain(view);
          this.viewer.setView(view);
          this.keepFramed(base);
          this.viewer.render();
        }
      });
      bindViewFields(root,el=>{
        const key = el.dataset.view;
        if (!key || this.locked) return;
        const value = el.type==="range"?el.valueAsNumber:el.type==="checkbox"?el.checked:el.value;
        if (el.type!=="range" && el.type!=="color") {
          this.change(key,value);
          if ((key==="color" || key==="colorScale") && document.activeElement===el && this.legend.length) {
            q(root,".sv-legend").scrollIntoView({block:"nearest",inline:"nearest"});
          }
          return;
        }
        if (el.type==="range") sliderValue(el,value);
        if (!this.queued) {
          this.queued = new Map();
          this.slide = requestAnimationFrame(()=>this.flushSlides());
        }
        this.queued.set(key,value);
      },field=>syncField(field,this.state));
      this.sync();
    }
    syncStyles(root) {
      for (const button of root.querySelectorAll("[data-look]")) {
        const raw = loadSlot(button.dataset.look);
        if (shownStyles.get(button)===raw) continue;
        shownStyles.set(button,raw);
        const saved = readStyle(raw);
        button.nextElementSibling.hidden = raw===null;
        button.disabled = raw!==null && !saved;
        q(button,".sv-use").textContent = saved ? "Apply style" : raw===null ? "Save style" : "Unavailable";
        q(button,".sv-sample").innerHTML = saved ? thumbnail(saved.style) : "";
        const description = q(button,"small");
        description.replaceChildren();
        if (!saved) continue;
        const labels = [styles[saved.style],colorModes[saved.style==="difference" ? "edits" : saved.color],
          lightNames[saved.lighting],finishes[saved.material]];
        for (const label of labels) {
          const part = document.createElement("span");
          part.textContent = label;
          if (description.childElementCount) description.append(" · ");
          description.append(part);
        }
      }
      q(root,".sv-previous").hidden = !this.previousStyle;
      q(root,".sv-notice").textContent = "";
    }
    styleAction(root,button) {
      if (!this.model || this.exporting || this.editor?.drag) return;
      const notice = message=>{
        for (const panel of this.panels) this.syncStyles(panel);
        q(root,".sv-notice").textContent = message;
      };
      if (button.classList.contains("sv-previous")) return this.applyStyle(this.previousStyle,notice);
      const clearing = !!button.dataset.clearLook;
      const slot = button.dataset.look || button.dataset.clearLook;
      if (!styleSlots.includes(slot)) return;
      const use = clearing ? button.previousElementSibling : button;
      const raw = shownStyles.get(use);
      if (clearing && !confirm(text("Clear this saved style?"))) return;
      // Compare after confirmation. Another tab may have replaced the style.
      if (loadSlot(slot)!==raw) {
        notice("This slot changed in another window. Check it and try again.");
        if (button.hidden || button.disabled) (use.disabled ? use.nextElementSibling : use).focus();
        return;
      }
      if (raw!==null && !clearing) return this.applyStyle(readStyle(raw),notice);
      const value = clearing ? null : JSON.stringify(captureStyle(this.state));
      if (!clearing && !readStyle(value)) return notice("Could not save this style.");
      const result = saveSlot(slot,value);
      if (!result) return notice("Browser storage is full or unavailable. Your saved styles are unchanged.");
      if (clearing) {
        notice("Style cleared.");
        use.focus();
      } else notice(result==="temporary" ? "Style saved for this tab only." : "Style saved in this browser.");
    }
    applyStyle(next,notice) {
      if (!next) return;
      if ((next.style==="difference" || next.color==="edits") && !this.editor)
        return notice("Start editing to use this style.");
      if (this.disabled(next.style)) return notice("This view is unavailable for the open file.");
      if ((next.material!=="classic" && !this.material.available) ||
          (next.cast && next.material!=="unlit" && !this.material.lamp?.available) ||
          (next.bounce && next.material!=="unlit" && !this.material.samples?.indirectAvailable))
        return notice("This style needs advanced lighting on this device.");
      const previous = captureStyle(this.state);
      const paint = value=>{
        Object.assign(this.state,value);
        if (this.normalStyle) this.normalStyle.value = value.style;
        this.host.redraw();
      };
      try { paint(next); }
      catch (error) {
        console.error(error);
        paint(previous);
        return notice("Could not apply this style.");
      }
      this.previousStyle = previous;
      notice(next.bounce && next.material!=="unlit" && !this.state.smooth ?
        "Style applied. Enable 4× smoothing to see indirect light." : "Style applied.");
    }
    // Keep only the view transform, unclipped slab and a small preview.
    // Recalling an angle never touches the model, selection or edit history.
    syncBookmarks() {
      for (const panel of this.panels) {
        for (const button of panel.querySelectorAll("[data-bookmark]")) {
          const saved = this.bookmarks.get(button.dataset.bookmark);
          const art = q(button,".sv-shot");
          button.nextElementSibling.hidden = !saved;
          q(button,".sv-verb").textContent = saved ? "Recall" : "Store";
          art.replaceChildren();
          if (saved?.picture) {
            const copy = saved.picture.cloneNode();
            const ctx = copy.getContext("2d");
            if (ctx) {
              ctx.drawImage(saved.picture,0,0);
              art.append(copy);
            }
          }
          art.classList.toggle("sv-stored",!!saved);
        }
      }
    }
    cameraSnapshot() {
      if (this.orbiting) return this.orbiting.camera;
      const {viewer,gl} = this;
      const axis = shortAxis(gl.clientWidth, gl.clientHeight);
      if (!axis) return null;
      const {near,far} = this.slab || viewer.getSlab();
      return {pose:viewer.getView().slice(),distance:viewer.getPerceivedDistance(),optics:this.camera.save(),
        near,far,axis,projection:this.state.projection};
    }
    recallCamera(saved,axis) {
      const {viewer,state} = this;
      this.adjusted = null;
      state.projection = saved.projection;
      this.camera.restore(saved.optics,saved.distance*saved.axis/axis);
      this.projection();
      this.slab = null;
      viewer.setSlab(saved.near,saved.far);
      this.fitSlab();
      // Adjust only for the new aspect ratio. A recalled close-up must
      // never trigger the desktop's zoom-to-expand gesture.
      this.framing = true;
      try {
        viewer.setView(this.camera.reframe(saved.pose,saved.distance,saved.axis,axis));
        viewer.show();
      } finally { this.framing = false; }
      this.sync();
      this.editor?.overlay();
    }
    // Recovery uses the same geometry as a bookmark. Store only numbers
    // and the validated presentation settings, never a screenshot.
    draftView() {
      const camera = this.cameraSnapshot();
      if (!camera) return null;
      const {smooth,showScale} = this.state;
      return {camera,style:captureStyle(this.state),smooth,showScale};
    }
    restoreDraftView(record) {
      const axis = shortAxis(this.gl.clientWidth,this.gl.clientHeight);
      const saved = record?.camera;
      if (!axis || !validCamera(saved)) return false;
      const style = readStyle(JSON.stringify(record.style));
      if (!style || this.disabled(style.style)) return false;
      const prior = captureStyle(this.state);
      const previous = {smooth:this.state.smooth,showScale:this.state.showScale};
      const commit = (look,extra)=>{
        Object.assign(this.state,look,extra);
        if (this.normalStyle) this.normalStyle.value = look.style;
        this.host.redraw();
      };
      this.interaction(false);
      try {
        commit(style,{smooth:this.state.fine || record.smooth!==false,showScale:record.showScale!==false});
        this.recallCamera(saved,axis);
        return true;
      } catch {
        commit(prior,previous);
        return false;
      }
    }
    bookmark(button) {
      if (!this.model || this.exporting || this.editor?.drag) return;
      const slot = button.dataset.bookmark;
      const saved = this.bookmarks.get(slot);
      const {viewer,gl,state} = this;
      const axis = shortAxis(gl.clientWidth, gl.clientHeight);
      if (!axis) return;
      if (!saved && this.surface.job) return this.status("Wait for the surface to finish.");
      this.host.pause?.();
      this.interaction(false);
      if (saved) return this.recallCamera(saved,axis);
      const shot = this.cameraSnapshot();
      // A blocked canvas copy should not prevent saving the camera.
      const source = gl.querySelector("canvas");
      if (source?.width && source.height) {
        try { shot.picture = cameraPreview(source,backgrounds[state.background]); }
        catch { /* Keep the camera if the render target became unavailable. */ }
      }
      this.bookmarks.set(slot,shot);
      this.syncBookmarks();
    }
    // Keep the last value of *each* control in a frame. Flush before a
    // preset, export or other discrete action so a late input cannot undo it.
    flushSlides() {
      const changes = this.queued;
      if (!changes) return;
      this.queued = null;
      cancelAnimationFrame(this.slide);
      const lights = [];
      for (const [key,value] of changes) {
        if (!Object.hasOwn(presets.studio,key)) continue;
        lights.push(key);
        this.state.update(key,value);
      }
      if (lights.length) {
        // A moving light needs one paint. Keep the camera, geometry,
        // color key and the rest of each control panel intact.
        if (changes.has("key") && !changes.has("contact")) lights.push("contact");
        for (const root of this.panels) {
          for (const key of [...lights,"lighting"]) syncField(q(root,'[data-view="'+key+'"]'),this.state);
          if (changes.has("azimuth") || changes.has("tilt")) syncLamp(root,this.state);
          if (changes.has("cast") || changes.has("key")) this.shadowControls(root);
        }
        if (changes.has("depth")) this.fog();
        if (["outline","occlusion","contact","cast","key"].some(key=>changes.has(key))) this.effects();
        else this.material.update(this.state);
        this.viewer.show();
      }
      for (const [key,value] of changes) if (!Object.hasOwn(presets.studio,key)) this.change(key,value);
    }
    lock(value) {
      this.flushSlides();
      if (value) this.interaction(false);
      this.locked = value;
      for (const panel of this.panels) panel.inert = value;
      this.keyBox.hidden = !!value;
    }
    status(message) {
      this.message = message;
      for (const panel of this.panels) q(panel,".sv-status").textContent = message;
    }
    updateScale() {
      const show = this.model && !this.preview && this.state.showScale && this.state.projection==="orthographic";
      this.editor?.editor?.recovery?.viewChanged();
      const measure = show && scaleBar(this.viewer,this.gl.clientWidth);
      if (this.scale.hidden!==!measure) this.scale.hidden = !measure;
      if (!measure) return;
      const pixels = measure.pixels.toFixed(2)+"px";
      if (this.scale.textContent!==measure.label) this.scale.textContent = measure.label;
      if (this.scale.style.getPropertyValue("--bar")!==pixels) this.scale.style.setProperty("--bar",pixels);
    }
    syncGradient(node) {
      if (this.stops) node.style.setProperty("--sv-gradient","linear-gradient(to right in srgb,"+this.stops.map(hex).join(",")+")");
      else node.style.removeProperty("--sv-gradient");
      node.toggleAttribute("data-gradient",!!this.stops);
    }
    updateKey(available) {
      this.key.hidden = !available || !this.state.showKey || !!this.preview;
      if (this.key.hidden) return;
      const caption = document.createElement("strong");
      // Keep each message as its own source node for live locale changes.
      caption.textContent = colorCaption(this.colorMode);
      if (this.stops) caption.append(" · ",scaleNames[this.state.colorScale]);
      this.syncGradient(this.key);
      const entries = [...q(this.panels[0],".sv-legend").children];
      // Give the actual edits priority when a narrow key needs a "+N".
      if (this.colorMode==="edits" && this.summary) {
        const priority = this.legend.map(([name,,count])=>name==="Original" ? 1 :
          name==="Unchanged" ? 2 : count ? 0 : 3);
        const order = new Map(entries.map((node,i)=>[node,priority[i]]));
        entries.sort((a,b)=>order.get(a)-order.get(b));
      }
      const chips = entries.slice(0,8).map(node=>node.cloneNode(true));
      this.keyCount = entries.length;
      const more = document.createElement("b");
      more.className = "sv-more";
      this.key.replaceChildren(caption,...chips,more);
      this.fitKey();
    }
    fitKey() {
      if (this.key.hidden || !this.keyCount) return;
      const chips = [...this.key.children].slice(1,-1);
      const more = this.key.lastElementChild;
      for (const chip of chips) {
        chip.hidden = false;
        chip.style.maxWidth = "";
      }
      let count = chips.length;
      if (this.keyBox.hasAttribute("data-compact") && count) {
        // Fit complete labels plus an overflow count. Measure one row.
        // Chain names vary in length, as do the translated category labels.
        more.textContent = "+"+this.keyCount;
        more.hidden = false;
        const end = this.key.getBoundingClientRect().right-6;
        const rects = chips.map(node=>node.getBoundingClientRect());
        if (count<this.keyCount || rects.at(-1).right>end) {
          const limit = end-more.getBoundingClientRect().width-7;
          count = rects.filter(r=>r.right<=limit).length;
          if (!count && limit-rects[0].left>24) {
            chips[0].style.maxWidth = (limit-rects[0].left)+"px";
            count = 1;
          }
          for (const chip of chips.slice(count)) chip.hidden = true;
        }
      }
      more.hidden = this.keyCount===count;
      more.textContent = more.hidden ? "" : "+"+(this.keyCount-count);
    }
    shadowControls(root) {
      const lamp=this.material.lamp;
      const cast=q(root,'[data-view="cast"]'), softness=q(root,'[data-view="softness"]');
      q(root,'[data-view="lighting"] option[value="softbox"]').disabled = !lamp?.available;
      cast.parentElement.hidden=!lamp?.available;
      softness.parentElement.hidden=q(root,".sv-lamp-note").hidden=!lamp?.available || !this.state.cast;
      cast.disabled=softness.disabled=this.state.style==="cut" || !this.state.key;
      q(root,".sv-lamp-error").hidden=!lamp?.failed || !this.state.cast;
    }
    rendererInfo(root) {
      const legacy=this.viewer.getRenderer().isWebGL1();
      const unlit = this.state.material==="unlit" && this.material.available;
      q(root,".sv-direct").hidden = unlit;
      q(root,'[data-view="roughness"]').parentElement.hidden = !Object.hasOwn(roughness,this.state.material);
      q(root,'[data-view="lighting"] option[value="gallery"]').disabled = !this.material.available;
      q(root,".sv-api").textContent=legacy ? "WebGL 1" : "WebGL 2";
      q(root,".sv-renderer span").textContent=text(this.material.available ? "Advanced lighting" : "Standard lighting");
      if (q(root,".sv-lighting").open) q(root,".sv-renderer b").textContent=this.material.adapter;
      q(root,'[data-view="occlusion"]').parentElement.hidden=legacy || unlit;
      q(root,'[data-view="depth"]').parentElement.hidden=unlit;
      q(root,'[data-view="contact"]').parentElement.hidden=!this.material.contacts;
      this.shadowControls(root);
      const samples = this.material.samples;
      q(root,".sv-fine").hidden = !samples?.fineAvailable;
      q(root,".sv-fine-error").hidden = !samples?.fineFailed;
      q(root,'[data-view="smooth"]').parentElement.hidden = !samples || !!samples.failed;
      q(root,".sv-smoothing-note").hidden = !samples?.failed;
      const bounce = q(root,'[data-view="bounce"]');
      bounce.parentElement.hidden = q(root,".sv-bounce-note").hidden = unlit || !samples?.indirectAvailable;
      bounce.disabled = unlit || !samples?.indirectAvailable || !this.state.smooth;
      q(root,'[data-view="lighting"] option[value="soft"]').disabled = !samples?.indirectAvailable;
      q(root,".sv-bounce-error").hidden = !samples?.indirectFailed;
      if (this.state.style==="glass") {
        const available = !!this.material.layers?.available;
        q(root,'[data-view="layered"]').parentElement.hidden = !available;
        q(root,".sv-surface small").hidden = available;
      }
    }
    sync() {
      const {state,editor} = this;
      const hasKey = this.legend.length>0 && this.colorMode!=="solid" && this.colorMode!=="default";
      if (this.normalStyle) {
        this.normalStyle.value = state.style;
        for (const item of this.normalStyle.options) item.disabled = this.disabled(item.value);
      }
      for (const root of this.panels) {
        q(root,".sv-current").textContent = styles[state.style];
        q(root,".sv-compare").hidden = state.style !== "difference";
        if (this.summary) {
          const {maximum,movements}=this.summary;
          q(root,".sv-delta").textContent = maximum ? text("Largest displacement")+" · "+maximum.toFixed(3)+" Å" :
            this.changes.size ? "" : text("No changes from the original");
          q(root,'[data-view="guides"]').disabled = !movements.length || !state.original;
          q(root,'[data-view="simplify"]').parentElement.hidden = !this.canSimplify();
          const visible = this.changes.size - (state.original ? 0 : this.summary.counts.Deleted);
          q(root,".sv-frame-edits").disabled = !!this.preview || !visible;
        }
        q(root,".sv-section").hidden = state.style !== "cut";
        q(root,".sv-surface").hidden = state.style !== "glass";
        q(root,".sv-tints").hidden = state.color!=="solid" || state.style==="difference";
        q(root,".sv-order").hidden = state.color!=="order" || state.style==="difference";
        q(root,".sv-map").hidden = !["order","b","occupancy"].includes(this.colorMode) ||
          !this.legend.length || this.legend[0][0]==="Unavailable";
        q(root,'[data-view="reverseScale"]').disabled = !this.stops;
        q(root,'[data-view="showKey"]').parentElement.hidden = !hasKey;
        q(root,'[data-view="showScale"]').parentElement.hidden = state.projection!=="orthographic";
        for (const swatch of root.querySelectorAll("[data-tint]")) {
          swatch.setAttribute("aria-pressed",String(swatch.dataset.tint===state.tint));
        }
        q(root,".sv-material").hidden = !this.material.available;
        this.rendererInfo(root);
        syncLamp(root,state);
        root.dataset.renderer = this.material.available ? "studio" : "standard";
        for (const choice of root.querySelectorAll("[data-style]")) {
          choice.setAttribute("aria-pressed",String(choice.dataset.style===state.style));
          choice.disabled = this.disabled(choice.dataset.style);
        }
        for (const field of root.querySelectorAll("[data-view]")) syncField(field,state);
        q(root,'[data-view="color"] [value="edits"]').disabled = !editor;
        const original = q(root,'[data-view="color"] [value="default"]');
        if (this.defaultColor!==original.dataset.palette) {
          original.dataset.palette = this.defaultColor;
          original.textContent = this.defaultColor==="chain" ? "Chain colors (default)" : colorCaption(this.defaultColor);
        }
        q(root,'[data-view="color"]').disabled = state.style === "difference";
        const legend = q(root,".sv-legend");
        this.syncGradient(legend);
        q(root,".sv-repeated").hidden = this.colorMode!=="chain" || this.legend.length<=chains.length;
        legend.replaceChildren(...this.legend.map(([label,color,count])=>{
          const entry = document.createElement("span");
          const {name,literal} = legendEntry(this.colorMode,label);
          entry.append(document.createTextNode(name));
          if (count!==undefined) {
            const value = document.createElement("b");
            value.textContent = count.toLocaleString();
            entry.append(value);
          }
          entry.style.setProperty("--swatch",hex(color));
          if (literal) entry.translate = false;
          return entry;
        }));
      }
      this.updateKey(hasKey);
      this.updateScale();
    }
    disabled(style) {
      return (polymerStyles.has(style) && !this.polymer) || (style==="difference" && !this.editor);
    }
    change(key,value) {
      this.flushSlides();
      if (this.disabled(value) && key==="style") return;
      if (this.pin && ["shape","resolution","projection"].includes(key) && this.state[key]!==value)
        this.pin.matched = false;
      const base = key==="style" || key==="projection" ? this.framingBase() : 0;
      this.state.update(key,value);
      if (key==="style" && this.normalStyle) this.normalStyle.value = value;
      if (["style","color","tint","colorScale","reverseScale","simplify"].includes(key) ||
          (this.state.style==="focus" && (key==="lighting" || key==="background"))) {
        this.host.redraw();
        if (key==="style") this.keepFramed(base);
        return;
      }
      this.sync();
      if (["resolution","shape","density","transparent","annotations","showScale","showKey"].includes(key)) {
        this.printSize();
        return;
      }
      if (key==="fine") {
        if (value) this.material.samples?.queue();
        return;
      }
      if (key==="smooth") {
        const samples = this.material.samples;
        if (value) samples?.queue();
        else {
          samples?.cancel();
          if (samples?.refined) this.viewer.show();
        }
        return;
      }
      if (key==="original" || key==="guides") this.compare();
      else if (key==="opacity") {
        for (const shape of this.surface.shapes) shape.opacity = value/100;
      }
      else if (key==="cut") this.fitSlab();
      else this.lighting();
      this.viewer.render();
      if (key==="projection") {
        this.keepFramed(base);
        this.updateScale();
      }
      this.editor?.overlay();
    }
    begin(editor,options) {
      this.adjusted = null;
      this.editor = editor;
      if (!options.main) this.camera.restore(options.optics);
      this.frameAxis = options.viewSize ? shortAxis(...options.viewSize) : 0;
      this.state.style = this.normalStyle?.value || "alternate";
      this.status("");
      this.lock(false);
    }
    finish(style) {
      this.editor = null;
      if (this.state.color==="edits") this.state.color = "default";
      this.state.style = style;
      this.sync();
    }
    clear({keepBookmarks=false}={}) {
      this.previewWindow?.close();
      this.previewWindow = null;
      if (this.pngRequest) this.exporting = false;
      this.pngRequest = null;
      if (!keepBookmarks) {
        if (this.pin) this.setPin(null);
        this.previousStyle = null;
        for (const panel of this.panels) this.syncStyles(panel);
      }
      if (!keepBookmarks && this.bookmarks.size) {
        this.bookmarks.clear();
        this.syncBookmarks();
      }
      this.adjusted = null;
      cancelAnimationFrame(this.slide);
      this.queued = null;
      clearTimeout(this.rest);
      this.interaction(false);
      this.surface.clear();
      this.material.samples?.cancel();
      this.material.layers?.release();
      this.material.lamp?.release();
      this.material.bounds=null;
      this.clearShapes();
      this.restoreSlab();
      this.model = this.atoms = this.graph = this.changes = null;
      this.legend = [];
      this.stops = null;
      this.preview = null;
      this.key.hidden = this.scale.hidden = true;
      this.status("");
    }
    clearShapes() {
      this.clearArrows();
      this.ribbon?.remove();
      this.ribbon = null;
      if (this.original) this.viewer.removeModel(this.original);
      this.original = null;
      this.summary = null;
    }
    clearArrows() {
      if (this.arrows) this.viewer.removeShape(this.arrows);
      this.arrows = null;
    }
    interaction(active) {
      clearTimeout(this.rest);
      if (!!this.moving === active) return;
      this.moving = active;
      this.effects();
      // The full renderer supersamples at least 2x on both axes. Keep
      // GLViewer's CSS dimensions (and all pointer / camera math) intact
      // while rendering one pixel per CSS pixel during a gesture.
      const renderer = this.viewer.getRenderer(), canvas = renderer.getCanvas();
      const {clientWidth:w,clientHeight:h} = this.gl;
      if (active && w && h && canvas.width > w) {
        const ratio = canvas.width / w;
        renderer.setSize(w/ratio,h/ratio);
        canvas.style.width = w+"px";
        canvas.style.height = h+"px";
        this.reduced = true;
      }
      if (!active && this.reduced) {
        this.reduced = false;
        this.viewer.resize();
      } else this.viewer.show();
    }
    effects(pixelScale=this.movieScale || 1) {
      const {occlusion,outline} = this.state;
      this.material.update(this.state,pixelScale);
      if (this.material.cast) this.material.bounds ??= window.StructureLighting.lampBounds(this.atoms);
      const contact = this.material.contacts && this.state.contact && this.state.key;
      const shadows = contact || this.material.cast;
      const style = [];
      if (!this.moving) {
        if ((occlusion || shadows) && this.state.material!=="unlit" && !this.viewer.getRenderer().isWebGL1())
          style.push("ambientOcclusion");
        if (outline) style.push("outline");
      }
      // 3Dmol needs a positive strength to schedule the depth pass. With
      // shadows alone the shader skips all ambient sampling.
      this.viewer.setViewStyle({style:style.join(" "), strength:occlusion/100 || (shadows ? 1 : 0),
        color:0x112139,width:.02+outline*.0012,maxpixels:3*pixelScale,pushback:.4});
    }
    projection() {
      const orthographic = this.state.projection==="orthographic";
      const aspect = this.gl.clientWidth/this.gl.clientHeight;
      const perspective = zoomFov(this.perspectiveFov,this.camera.lens);
      const fov = orthographic && Number.isFinite(aspect) && aspect>0 ?
        orthographicFov(perspective,aspect) : perspective;
      this.viewer.setCameraParameters({orthographic,fov});
    }
    resize() {
      if (this.orbiting) return;
      this.projection();
      this.viewer.resize();
      this.printSize();
      if (this.editor) this.resizeFrame();
      this.updateScale();
    }
    displayRadius() {
      const style = this.state.style;
      if (this.ribbon || style==="cartoon") return 2.4;
      if (!surfaces.has(style) && style!=="space") return .7;
      // Bound the active visual style using the same size table as the
      // WebGL renderer. Mesh vertices can extend beyond a drawn sphere.
      let radius = 0;
      const sphere = {};
      for (const atom of this.atoms || []) {
        const size = atom.elem && this.model?.getRadiusFromStyle?.(atom,sphere);
        radius = Math.max(radius,size || 2);
      }
      return surfaces.has(style) ? radius+.4 : radius*(this.graph ? 1.05 : 1);
    }
    get visibleOriginal() {
      return this.state.style==="difference" && this.state.original ? this.original : null;
    }
    framingAtoms() {
      return this.visibleOriginal ? [...this.atoms,...this.graph.original.values()] : this.atoms;
    }
    frameDistance(atoms=this.framingAtoms(),fillX=.91,fillY=.91) {
      const {clientWidth:w,clientHeight:h} = this.gl;
      if (!w || !h) return 0;
      const view = this.viewer.getView(), {Matrix4,Quaternion} = window.$3Dmol;
      const rotation = new Matrix4().setRotationFromQuaternion(new Quaternion(...view.slice(4))).elements;
      return framedDistance(atoms,view,rotation,{aspect:w/h,fov:zoomFov(this.perspectiveFov,this.camera.lens),fillX,fillY,
        orthographic:this.state.projection==="orthographic",radius:this.displayRadius()});
    }
    // Only keep a whole-model view framed. A user who has zoomed in on a
    // detail should be able to change styles without losing that detail.
    framingBase() {
      if (!this.atoms?.length || this.preview || this.locked) return 0;
      const view = this.viewer.getView(), distance = this.viewer.getPerceivedDistance();
      const last = this.adjusted;
      if (last && last.pose.every((v,i)=>Math.abs(view[i]-v)<1e-5)) return last.base;
      return this.frameDistance(this.framingAtoms(),1,1)<=distance*1.01 ? distance : 0;
    }
    keepFramed(base) {
      this.adjusted = null;
      if (!base || !this.atoms?.length) return;
      const distance = this.viewer.getPerceivedDistance();
      const next = Math.max(base,this.frameDistance());
      const view = this.viewer.getView().slice();
      view[3] += distance-next;
      if (next>base) this.adjusted = {base,pose:view.slice(0,4)};
      if (Math.abs(distance-next)<1e-5) return;
      this.framing = true;
      try { this.viewer.setView(view); }
      finally { this.framing = false; }
    }
    frameView(axis = shortAxis(this.gl.clientWidth,this.gl.clientHeight)) {
      return this.camera.reframe(this.viewer.getView(),this.viewer.getPerceivedDistance(),this.frameAxis,axis);
    }
    resizeFrame() {
      const axis = shortAxis(this.gl.clientWidth,this.gl.clientHeight);
      if (!axis || axis===this.frameAxis) return;
      const pose = this.frameAxis && this.frameView(axis);
      this.frameAxis = axis;
      if (pose) this.viewer.setView(pose);
    }
    zoomTo(selection) {
      this.camera.restore();
      if (this.state.projection!=="orthographic") return this.viewer.zoomTo(selection);
      // The library fits a sphere with the perspective field of view in
      // both modes. Let it find that distance before restoring projection.
      this.viewer.setCameraParameters({fov:this.perspectiveFov});
      try { this.viewer.zoomTo(selection); }
      finally { this.projection(); }
      this.viewer.show();
    }
    lighting() {
      const {state,viewer} = this;
      const color = backgrounds[state.background];
      const backdrop = state.background==="midnight" ? "radial-gradient(ellipse at 48% 45%, #263952, #070e1b 80%)" : hex(color);
      const scene = this.gl.closest(".scene");
      if (scene) {
        // The workspace background also sits behind the navigation. Keep
        // paper and solid presentation backgrounds inside the scene.
        this.host.background.style.background = state.background==="midnight" ? backdrop : "";
        scene.style.setProperty("--studio-bg",backdrop);
        scene.dataset.backdrop = state.background;
        scene.toggleAttribute("data-paper",state.background==="paper");
      } else this.gl.parentElement.style.background = backdrop;
      this.projection();
      viewer.setBackgroundColor(color,0);
      this.fog();
      this.effects();
    }
    fog() {
      const {depth} = this.state;
      this.viewer.enableFog(depth && this.state.material!=="unlit" ?
        {fogStart:.55-depth*.0055,fogEnd:1.7-depth*.007} : false);
    }
    restoreSlab() {
      if (!this.slab) return;
      this.viewer.setSlab(this.slab.near,this.slab.far);
      this.slab = null;
    }
    fitSlab() {
      if (this.state.style !== "cut") return;
      const slab = this.slab ??= this.viewer.getSlab();
      this.viewer.setSlab(slab.near+(slab.far-slab.near)*this.state.cut/100,slab.far);
    }
    surfaceFailed() {
      this.surface.clear();
      this.state.style = "ball";
      if (this.normalStyle) this.normalStyle.value = "ball";
      this.host.redraw();
      this.status("Surface unavailable. Showing ball & stick.");
    }

    canSimplify() {
      return this.changes?.size>0 && this.summary?.counts.Unchanged>0;
    }
    compare() {
      const {viewer,state,graph} = this;
      if (!graph || state.style!=="difference") return;
      if (!this.original) {
        this.original = viewer.addModel();
        this.original.addAtoms(this.editor.originalAtoms());
      }
      const colorfunc = a => this.changes.get(a.editId)==="Deleted" ? editColors.Deleted : 0x82bfff;
      const opacity = state.original/100;
      // Unchanged positions coincide. Draw their context once, leaving
      // the original opacity slider in control of the displaced sites.
      const simple = state.simplify && this.canSimplify();
      if (simple || !opacity) this.original.setStyle({},{});
      if (opacity) this.original.setStyle(simple ? {predicate:a=>this.changes.has(a.editId)} : {},
        {sphere:{colorfunc,scale:simple ? .27 : .235,opacity},stick:{colorfunc,radius:simple ? .035 : .09,opacity}});
      this.clearArrows();
      if (!state.guides || !opacity) return;
      const xyz = ([x,y,z])=>({x,y,z});
      for (const {from,to,length} of this.summary.movements) {
        if (length<.01) continue;
        this.arrows ??= viewer.addShape({color:0xffe299});
        this.arrows.addArrow({start:xyz(from),end:xyz(to),radius:Math.min(.078,length*.06),
          radiusRatio:2.8,mid:Math.max(.53,1-.9/length),color:0xffe299});
      }
      this.arrows?.finalize();
    }
    paint(model,atoms,{graph=null,preview=null,marks=[],data=null,layers="both",ribbonColors="secondary",roles=null}={}) {
      const {viewer,state} = this;
      this.clearShapes();
      this.model = model;
      this.atoms = atoms;
      this.material.bounds=null;
      this.graph = graph;
      this.preview = preview;
      this.sourceLegend = null;
      this.polymer = atoms.filter(protein).length>1;
      if (this.disabled(state.style)) state.style = "auto";
      const mode = state.style==="auto" ? (this.polymer && atoms.length>900?"cartoon":"ball") : state.style;
      const surface = surfaces.has(mode);
      if (!surface) this.surface.hide();
      if (!this.surface.job) this.status("");
      if (mode !== "cut") this.restoreSlab();
      this.lighting();
      this.fitSlab();
      this.defaultColor = resultColorMode(roles,atoms);
      const automatic = state.style==="auto" && mode==="cartoon" && state.color==="default";
      const colorMode = mode==="difference" ? "edits" : state.color!=="default" ? state.color :
        automatic && this.defaultColor==="default" ? "chain" : this.defaultColor;
      this.colorMode = colorMode;
      this.changes = colorMode==="edits" ? editMap(graph) : null;
      const metadata = !graph && (colorMode==="b" || colorMode==="occupancy") && this.host.siteMetadata?.(atoms);
      const colors = colorMode==="role" ? roleColors(roles,atoms) :
        coloring(colorMode,atoms,this.changes,metadata,state.tint,state);
      this.legend = colors.legend;
      this.stops = colors.stops;
      if (this.changes && graph) {
        this.summary = editSummary(graph,this.changes);
        this.legend = this.legend.map(([label,c])=>[label,c,this.summary.counts[label]]);
        if (mode==="difference") this.legend.unshift(["Original",0x82bfff]);
      }
      const active = preview ? new Set() : graph?.selected || new Set(marks.map(a=>a.index));
      const highlighted = graph?.highlighted;
      const chosen = a => active.has(selected(a));
      const colorfunc = a => chosen(a) ? gold : highlighted?.has(a.editId) ? violet : colors.get(a);
      const ball = {sphere:{scale:.285,colorfunc},stick:{radius:.152,colorfunc}};
      const line = {line:{colorfunc,linewidth:1.4},clicksphere:{radius:.33}};
      const selection = {predicate:chosen};
      const secondary = window.rfSecondaryStructure;
      const native = mode==="alternate" && colorMode==="default" && secondary;
      if (native) {
        if (layers!=="atoms") {
          const {scale,opacity,palette} = secondary.atomicRibbons;
          if (graph) {
            // Reuse the source assignments and palette but trace the live
            // positions. Plain unannotated files keep their atomic layer.
            const groups = traceGroups(atoms,graph).filter(({atom})=>
              graph.assignments.has(atom.editId) || graph.atoms.get(atom.editId)?.fragment);
            const color = a => ribbonColors==="atomic" ? palette[sec(a)] :
              graph.assignments.get(a.editId)?.color ?? secondaryColors[sec(a)];
            this.ribbon = secondary.drawRibbons(viewer,model,data || {},{scale,opacity,groups,color});
            if (this.ribbon) {
              const entries = new Map(groups.map(({atom})=>[sec(atom),color(atom)]));
              const titles = {H:"Helix",E:"Sheet",C:"Coil"};
              this.legend = [...entries].map(([code,color])=>[titles[code],color]);
            }
          } else if (data && atoms.some(atom=>secondary.get(atom))) {
            this.ribbon = secondary.drawRibbons(viewer,model,data,{scale,opacity,
              palette:ribbonColors==="atomic"?palette:undefined,visibleAtoms:atoms});
            if (this.ribbon) {
              // The normal viewer already has a palette below the selector.
              // Keep a matching key for the exported figure as well.
              const entries = new Map();
              for (const a of atoms) {
                const assignment = secondary.get(a);
                if (assignment && this.ribbon.atoms.has(a)) {
                  entries.set(assignment.label,ribbonColors==="atomic" ? palette[assignment.code] : assignment.color);
                }
              }
              this.sourceLegend = [...entries];
            }
          }
        }
        secondary.paintAtomicLayer(viewer,{model},this.ribbon,new Set(marks));
        if (this.ribbon && layers==="ribbons" && !this.host.picking?.()) {
          model.setStyle({predicate:a=>this.ribbon.atoms.has(a) && !secondary.component(a)},graph ? {clicksphere:{radius:.48}} : {});
        }
      } else if (mode==="alternate" || polymerStyles.has(mode)) {
        const groups = traceGroups(atoms,graph);
        const color = a => colorMode==="default" ? secondaryColors[sec(a)] : colors.get(a);
        const cartoon = mode==="cartoon";
        if (!cartoon && this.polymer && (mode!=="alternate" || layers!=="atoms")) {
          this.ribbon = secondary?.drawRibbons(viewer,model,data || {},{
            groups,color,backbone:mode==="backbone",scale:mode==="backbone"?1.65:mode==="hybrid"?1.24:1.13,
            opacity:1,
          });
        }
        if (cartoon || (!this.ribbon && mode!=="alternate")) {
          // 3Dmol's optional tube mode replaces atom.ss with transient
          // geometry labels. Keep the deposited codes intact across views.
          model.setStyle({},{cartoon:{style:"oval",arrows:true,colorfunc:color},clicksphere:{radius:.48}});
          model.setStyle({hetflag:true},ball);
        } else {
          model.setStyle({},mode==="alternate" ?
            {sphere:{radius:.47,colorfunc},stick:{radius:.21,colorfunc}} : ball);
          if (this.ribbon) {
            const covered = {predicate:a=>this.ribbon.atoms.has(a)};
            const both = mode==="hybrid" || (mode==="alternate" && layers!=="ribbons");
            model.setStyle(covered,both ? {sphere:{radius:.205,colorfunc},stick:{radius:.087,colorfunc},
              clicksphere:{radius:.45}} : {clicksphere:{radius:.48}});
          }
        }
        if (colorMode==="default" && (cartoon || this.ribbon)) this.legend = coloring("secondary",atoms).legend;
      } else if (surface) {
        // Always retain an atomic context while geometry is in flight.
        if (mode==="glass" || mode==="cut") model.setStyle({},ball);
        else {
          model.setStyle({},line);
          model.setStyle({predicate:a=>!a.bonds?.length},{sphere:{radius:.24,colorfunc},clicksphere:{radius:.38}});
        }
        this.surface.update(atoms,graph?.revision, a=>colorMode==="default" && a.elem==="C" &&
          !chosen(a) && !highlighted?.has(a.editId) ? 0x77caca : colorfunc(a));
      } else if (mode==="focus") {
        const tint = state.background==="paper" ? 0x75869b : 0x7291ad;
        model.setStyle({},{stick:{radius:.105,color:tint},sphere:{radius:.145,color:tint},clicksphere:{radius:.45}});
        if (active.size) {
          const near = new Set(), groups = new Set();
          const residue = a=>JSON.stringify([a.chain,a.resi,a.icode,a.resn]);
          for (const a of atoms) if (chosen(a)) {
            if (a.resi!=null) groups.add(residue(a));
            for (const i of a.bonds || []) near.add(i);
          }
          model.setStyle({predicate:a=>chosen(a)||near.has(a.index)||groups.has(residue(a))},
            {sphere:{scale:.42,colorfunc},stick:{radius:.213,colorfunc}});
        } else this.status(graph?"Select atoms to focus.":"Highlight atoms to focus.");
      } else if (mode==="line") {
        // Native GPU lines are often clamped to a single device pixel. A
        // fine cylindrical stroke stays legible on high-DPI screens and PNGs.
        model.setStyle({},{stick:{radius:.092,colorfunc},sphere:{radius:.106,colorfunc},clicksphere:{radius:.38}});
        model.setStyle({predicate:a=>!a.bonds?.length},{sphere:{radius:.24,colorfunc},clicksphere:{radius:.38}});
      }
      else if (mode==="space") model.setStyle({},{sphere:{colorfunc}});
      else if (mode==="stick") model.setStyle({},{stick:{radius:.273,colorfunc},sphere:{radius:.274,colorfunc}});
      else if (mode==="difference") {
        const simple = state.simplify && this.canSimplify();
        // Use the same stroke width on both sides of each bond, including
        // the edge between the active site and the rest of the drawing.
        const radius = simple ? .035 : .074;
        model.setStyle({},simple ? {...ball,stick:{...ball.stick,radius}} : ball);
        model.setStyle({predicate:a=>!this.changes.has(a.editId) && !chosen(a)},
          {sphere:{scale:simple ? .06 : .16,colorfunc},stick:{radius,colorfunc},clicksphere:{radius:.42}});
        this.compare();
      } else {
        model.setStyle({},ball);
      }
      if (graph && highlighted.size) model.setStyle({predicate:a=>highlighted.has(a.editId)},
        {sphere:{colorfunc:()=>violet,scale:mode==="space"?1.03:.34}},true);
      if (graph && active.size) model.setStyle(selection,
        {sphere:{colorfunc:()=>gold,scale:mode==="space"?1.05:.37,radius:undefined}},true);
      this.sync();
      return this.ribbon;
    }
    backgroundPaint(context,width,height) {
      const background = this.state.background;
      if (background!=="midnight") return hex(backgrounds[background]);
      const x = width*.48, y = height*.45;
      const paint = context.createRadialGradient(x,y,0,x,y,Math.hypot(x,y)*.83);
      paint.addColorStop(0,"#263952");
      paint.addColorStop(1,"#070e1b");
      return paint;
    }
    // Enlarge the drawing buffer once for the clip, keeping the CSS size
    // and projection untouched. Recheck after a resize or driver reset.
    movieFrame(size,smooth) {
      const renderer = this.viewer.getRenderer(), canvas = renderer.getCanvas();
      const width = canvas.width, height = canvas.height;
      if (!width || !height || renderer.isLost()) throw Error("Video source unavailable");
      if (Math.max(width,height)<size) {
        const scale = size/Math.max(width,height), ratio = renderer.devicePixelRatio;
        // setSize accepts CSS units and truncates physical pixels. Use
        // the middle of the pixel interval to handle fractional DPRs.
        const units = n => (Math.round(n*scale)+.5)/ratio;
        renderer.setSize(units(width),units(height));
        canvas.style.width = canvas.style.height = "100%";
        this.movieScale = scale;
        this.effects();
        this.viewer.show();
      }
      if (smooth && this.material.samples?.capture(false)!==4) throw Error("Video smoothing unavailable");
      if (renderer.isLost() || Math.max(canvas.width,canvas.height)<size) throw Error("Video frame unavailable");
      return canvas;
    }
    finishMovie() {
      if (this.movieScale) {
        this.movieScale = null;
        this.effects();
        this.viewer.resize();
      }
      this.material.samples?.queue();
    }
    // Temporarily borrow this renderer so the clip includes unsaved
    // changes, completed surfaces and the exact lights of the live view.
    // Restore synchronously on cancellation, even during a pending encode.
    captureFrames(width,height,transparent,turn=false,verticalFill=.94) {
      const {viewer,state,material} = this;
      const renderer = viewer.getRenderer(), source = renderer.getCanvas();
      const pose = viewer.getView().slice(), slab = viewer.getSlab();
      const orthographic = state.projection==="orthographic", fov = this.perspectiveFov;
      const scale = Math.min(width,height)/Math.min(source.width,source.height);
      if (!(scale>0 && Number.isFinite(scale)) || renderer.isLost()) throw Error("Missing view");
      const config = {radius:this.displayRadius(),cameraZ:pose[3]+viewer.getPerceivedDistance(),fov,orthographic,
        aspect:width/height,verticalFill};
      const atoms = this.preview ? [...this.framingAtoms(),...this.preview.atoms] : this.framingAtoms();
      const {orbit,still} = window.StructureExport;
      const fixed = !turn && this.matchedFrame();
      const framing = fixed ? {depth:fixed.depth,frame:()=>fixed.pose.slice()} : (turn ? orbit : still)(atoms,pose,config);
      const units = n=>(n+.5)/renderer.devicePixelRatio;
      const smooth = !!(state.smooth && material.samples && !material.samples.failed);
      this.editor?.editor?.recovery?.viewChanged(true);
      this.orbiting = {camera:this.cameraSnapshot()};
      material.samples?.cancel();
      let finished = false;
      const restore = ()=>{
        if (finished) return;
        finished = true;
        try {
          this.effects();
          viewer.setSlab(slab.near,slab.far);
          this.projection();
          viewer.setView(pose);
          viewer.resize();
          viewer.render();
        } finally {
          this.orbiting = null;
          this.resize();
          this.editor?.overlay();
          material.samples?.queue();
        }
      };
      const prepare = ()=>{
        viewer.setWidth(units(width));
        viewer.setHeight(units(height));
        source.style.width = source.style.height = "100%";
        this.effects(scale);
        viewer.setCameraParameters({orthographic,fov:orthographic ? orthographicFov(fov,units(width)/units(height)) : fov});
        const cut = state.style==="cut" ? state.cut/100 : 0;
        viewer.setSlab(framing.depth*(2*cut-1),framing.depth);
      };
      const draw = (context,i=0,count=1)=>{
        if (finished || renderer.isLost()) throw Error("Video source unavailable");
        // A window resize can also reach 3Dmol directly.
        if (i===0 || source.width!==width || source.height!==height) prepare();
        viewer.setView(framing.frame(i,count));
        const passes = smooth ? material.samples.capture(!turn && state.fine,!turn) : 1;
        if (turn && smooth && passes!==4) throw Error("Video smoothing unavailable");
        if (renderer.isLost() || source.width!==width || source.height!==height)
          throw Error("Video frame unavailable");
        if (transparent) context.clearRect(0,0,width,height);
        else {
          context.fillStyle = this.backgroundPaint(context,width,height);
          context.fillRect(0,0,width,height);
        }
        context.drawImage(source,0,0);
        return passes || 1;
      };
      const frame = turn ? null : {width,height,pose:framing.frame(),depth:framing.depth};
      return {draw,restore,smooth,w:units(width),h:units(height),frame};
    }
    setPin(pin) {
      // A reference belongs only to this file in this viewer. Never add
      // its pixels to the draft, a style preset or another document.
      this.pin = pin;
      for (const root of this.panels) q(root,".sv-reference").hidden = !pin;
    }
    matchedFrame() {
      // Matching fitted exports preserves scale as well as angle. A new
      // representation may use larger radii and otherwise move the camera.
      const pin = this.pin;
      if (!pin?.matched || !pin.frame || this.state.projection!==pin.camera.projection) return null;
      const pose = this.viewer.getView();
      if (!pin.camera.pose.slice(4).every((v,i)=>Math.abs(v-pose[i+4])<1e-6)) return null;
      return pin.frame;
    }
    pngDimensions() {
      const fixed = this.matchedFrame();
      if (fixed) return {width:fixed.width,height:fixed.height};
      const {shape,resolution} = this.state;
      const source = this.viewer.getRenderer().getCanvas();
      const w = source.width, h = source.height;
      if (!w || !h) return {width:0,height:0};
      const edge = resolution==="screen" ? Math.max(w,h) : Number(resolution);
      const ratio = {wide:16/9,square:1,portrait:4/5,story:9/16}[shape] || w/h;
      return {width:Math.round(edge*Math.min(1,ratio)),height:Math.round(edge*Math.min(1,1/ratio))};
    }
    printSize() {
      const {shape,density} = this.state;
      if (!window.StructureStudio) return;
      const {width,height} = this.pngDimensions();
      for (const root of this.panels) {
        q(root,".sv-reframe").hidden = shape==="screen";
        const size = q(root,".sv-print-size");
        size.hidden = !width || !height || (density==="auto" && shape==="screen");
        if (!size.hidden) size.textContent = width+" × "+height+" px"+
          (density==="auto" ? "" : " · "+window.StructureStudio.printSize(width,height,+density));
      }
    }
    renderPNG(image,scale) {
      const {state,viewer} = this;
      const context = image.getContext("2d");
      if (state.shape!=="screen") {
        const labels = state.annotations ? this.annotationLayout(context,image) : null;
        const shot = this.captureFrames(image.width,image.height,state.transparent,false,labels?.verticalFill);
        try {
          const passes = shot.draw(context);
          const omitted = labels ? this.annotate(context,image,shot.w,shot.h,labels) : 0;
          return {passes,omitted,frame:shot.frame};
        } finally { shot.restore(); }
      }
      const source = viewer.getRenderer().getCanvas(), fine = state.fine;
      let passes = 1;
      if (!state.transparent) {
        context.fillStyle = this.backgroundPaint(context,image.width,image.height);
        context.fillRect(0,0,image.width,image.height);
      }
      // Reuse the original camera and surface. Complete every sample
      // before copying the image, independent of the idle-view timer.
      const scaleStrokes = scale!==1 && (state.style==="mesh" || state.outline>0);
      try {
        if (scale!==1) {
          const ratio = source.width/this.gl.clientWidth;
          viewer.setWidth(Math.ceil(image.width/ratio));
          viewer.setHeight(Math.ceil(image.height/ratio));
          // Keep screen-space outlines and triangle edges in proportion
          // to the figure. The model-space radii already scale naturally.
          if (scaleStrokes) this.effects(scale);
        }
        viewer.render();
        if (source.width<image.width-1 || source.height<image.height-1 || viewer.getRenderer().isLost())
          throw Error("Render target unavailable");
        if (state.smooth) passes = this.material.samples?.capture(fine,true) || 1;
        if (viewer.getRenderer().isLost()) throw Error("Render target lost");
        context.drawImage(source,0,0,image.width,image.height);
      } finally {
        if (scale!==1) {
          if (scaleStrokes) this.effects();
          viewer.resize();
          viewer.render();
          this.editor?.overlay();
        }
      }
      const omitted = state.annotations ? this.annotate(context,image) : 0;
      return {passes,omitted};
    }
    async download(preview=false) {
      if (this.locked || this.exporting || this.editor?.drag) return;
      if (this.surface.job) return this.status("Wait for the surface to finish.");
      this.interaction(false);
      this.exporting = true;
      const request = this.pngRequest = {};
      const {state} = this;
      const density = Number(state.density) || 0, transparent = state.transparent;
      const camera = preview && this.cameraSnapshot();
      const fine = state.fine;
      const {width,height} = this.pngDimensions();
      const scale = width/this.viewer.getRenderer().getCanvas().width;
      const image = document.createElement("canvas");
      image.width = width;
      image.height = height;
      this.status("Preparing PNG…");
      try {
        if (!image.width || !image.height) throw Error("Empty viewport");
        const {passes,omitted,frame} = this.renderPNG(image,scale);
        const pin = preview && {camera,frame,shape:state.shape,resolution:state.resolution};
        const blob = window.StructureExport ? await window.StructureExport.png(image,density) :
          await new Promise(resolve=>image.toBlob(resolve,"image/png"));
        if (this.pngRequest!==request) return;
        if (!blob?.size) throw Error("PNG encoding failed");
        if (preview) {
          const dialog = this.previewWindow = new window.StructureStudio.Preview("PNG preview");
          const resume = this.host.suspend?.();
          dialog.onDismiss = ()=>{
            if (this.previewWindow===dialog) this.previewWindow = null;
            resume?.();
          };
          try { await dialog.image(blob,image.width,image.height,density,transparent,this,pin); }
          catch (error) {
            if (dialog.closed) return;
            dialog.close();
            throw error;
          }
          if (this.pngRequest!==request) return;
        } else {
          const link = document.createElement("a"), url = URL.createObjectURL(blob);
          link.href = url;
          link.download = "atomic-view.png";
          link.click();
          setTimeout(()=>URL.revokeObjectURL(url),60000);
        }
        this.status(text("PNG ready")+" · "+image.width+" × "+image.height+
          (fine ? " · "+passes+"×" : "")+
          (omitted ? " · "+text("Color labels omitted")+" "+omitted : ""));
        return true;
      } catch {
        if (this.pngRequest===request) this.status("PNG export unavailable. Try a smaller size.");
      } finally {
        if (this.pngRequest===request) {
          this.pngRequest = null;
          this.exporting = false;
          // A large PNG may take longer to encode than the idle delay.
          if (scale!==1 || state.shape!=="screen") this.material.samples?.queue();
        }
      }
    }
    annotationLayout(context,image) {
      const {width,height}=image, size=Math.max(10,Math.round(Math.min(width,height)/48));
      const label = this.editor?.editor.find("measure").textContent;
      const lang = document.documentElement.lang || "en";
      const title = text(styles[this.state.style])+"   ·   "+this.atoms.length.toLocaleString(lang)+" "+text("atoms")+
        (this.colorMode==="default" ? "" : "   ·   "+text(colorCaption(this.colorMode)))+
        (this.stops ? " · "+text(scaleNames[this.state.colorScale]) : "");
      const lines = [title,label,this.summary?.maximum ?
        text("Largest displacement")+"   "+this.summary.maximum.toLocaleString(lang,{minimumFractionDigits:3,maximumFractionDigits:3})+" Å" : ""].filter(Boolean);
      const max = Math.max(size,width-3.6*size);
      context.save();
      // Preserve the selected scale in exported figures, including an
      // explicit missing-data swatch for an unavailable source property.
      context.font = "500 "+size*.9+"px system-ui, sans-serif";
      const entries = (this.sourceLegend || this.legend).map(([key,color,count])=>{
        const {name,literal} = legendEntry(this.colorMode,key);
        return [(literal ? name : text(name))+(count==null?"":" "+count.toLocaleString(lang)),color];
      });
      if (!this.preview && this.graph?.selected.size) {
        entries.unshift([text("Selection")+" "+this.graph.selected.size,0xffcf68]);
      }
      const {rows,omitted} = legendLayout(entries,max,size,name=>context.measureText(name).width);
      context.restore();
      // Keep measured labels outside the fitted subject. A small legend
      // needs much less clearance than three rows and a scale bar.
      const top = 1.8+1.5*lines.length+(this.stops ? .56 : 0);
      const scale = this.state.projection==="orthographic" && this.state.showScale && !this.preview;
      const bottom = (scale ? 3.85 : .8)+2.3*rows.length;
      const verticalFill = Math.max(.35,1-2*(Math.max(top,bottom)+.65)*size/height);
      return {label,lines,size,max,entries,rows,omitted,verticalFill};
    }
    annotate(context,image,viewportWidth=this.gl.clientWidth,viewportHeight=this.gl.clientHeight,
        labels=this.annotationLayout(context,image)) {
      const {width,height} = image;
      const {label,lines,size,max,entries,rows,omitted} = labels;
      const ink="#081928", paper="#eefbff", gold="#ffcf68";
      const points = this.graph?.selection.map(a=>a.p) || [];
      context.save();
      context.font = "600 "+size+"px system-ui, sans-serif";
      context.textBaseline = "middle";
      const plate = (x,y,w,h) => {
        context.beginPath();
        context.roundRect(x,y,w,h,size*.4);
        context.fillStyle = "rgba(6,20,32,.88)";
        context.fill();
      };
      // Project labels in the restored CSS viewport and scale them into
      // export pixels. Never burn manipulation handles into the image.
      if (label && points.length>=2 && points.length<=4 && points.every(this.editor.basis().shown)) {
        const projected = this.editor.project(points).map(([x,y])=>[x*width/viewportWidth,y*height/viewportHeight]);
        context.beginPath();
        projected.forEach(([x,y],i)=>i ? context.lineTo(x,y) : context.moveTo(x,y));
        context.setLineDash([size*.45,size*.22]);
        context.lineWidth = size*.23;
        context.strokeStyle = ink;
        context.stroke();
        context.lineWidth = size*.12;
        context.strokeStyle = gold;
        context.stroke();
        context.setLineDash([]);
        context.textAlign = "center";
        projected.forEach(([x,y],i)=>{
          context.beginPath();
          context.arc(x,y,size*.68,0,2*Math.PI);
          context.fillStyle = gold;
          context.fill();
          context.strokeStyle = ink;
          context.stroke();
          context.fillStyle = ink;
          context.fillText(String(i+1),x,y);
        });
        context.textAlign = "left";
      }

      const w = Math.min(max,Math.max(...lines.map(s=>context.measureText(s).width)))+size*1.6;
      plate(size,size,w,size*(.8+1.5*lines.length+(this.stops ? .56 : 0)));
      if (this.stops) {
        const x = size*1.8, length = w-size*1.6;
        const gradient = context.createLinearGradient(x,0,x+length,0);
        this.stops.forEach((c,i)=>gradient.addColorStop(i/(this.stops.length-1),hex(c)));
        context.fillStyle = gradient;
        context.fillRect(x,size*(1.51+1.5*lines.length),length,size*.34);
        context.lineWidth = size*.045;
        context.strokeStyle = "rgba(205,232,244,.55)";
        context.strokeRect(x,size*(1.51+1.5*lines.length),length,size*.34);
      }
      lines.forEach((s,i)=>{
        context.fillStyle = i?gold:paper;
        context.fillText(s,size*1.8,size*(2.15+1.5*i),max);
      });
      context.font = "500 "+size*.9+"px system-ui, sans-serif";
      if (this.state.projection==="orthographic" && this.state.showScale && !this.preview) {
        const measure = scaleBar(this.viewer,viewportWidth);
        if (measure) {
          const length = measure.pixels*width/viewportWidth;
          const span = Math.max(context.measureText(measure.label).width,length)+size*1.5;
          const x = width-size-span/2, y = height-size*(2.55+(entries.length?2.3*rows.length:0));
          plate(x-span/2,y-size*1.3,span,size*2.5);
          context.fillStyle = paper;
          context.textAlign = "center";
          context.fillText(measure.label,x,y-size*.43);
          context.textAlign = "left";
          context.fillRect(x-length/2,y+size*.52,length,Math.max(2,size*.1));
        }
      }
      rows.forEach(({width:span,items},i)=>{
        if (!items.length) return;
        const y=height-size*(2.1+2.3*(rows.length-1-i));
        plate(size,y-size,span+size,2*size);
        for (const {name,color,x} of items) {
          if (color==null) {
            context.fillStyle=paper;
            context.fillText(name,x+size*1.6,y,Math.max(size,max-x-size));
            continue;
          }
          context.beginPath();
          context.arc(x+1.92*size,y,.33*size,0,Math.PI*2);
          context.fillStyle=hex(color);
          context.fill();
          context.lineWidth=size*.055;
          context.strokeStyle="rgba(205,232,244,.55)";
          context.stroke();
          context.fillStyle=paper;
          context.fillText(name,x+2.55*size,y,Math.max(size,max-size*2));
        }
      });
      context.restore();
      return omitted;
    }
  }
  StructureView.ViewState = ViewState;
  StructureView.zoomFrame = zoomFrame;
  StructureView.zoomFov = zoomFov;
  StructureView.retainDetail = retainDetail;
  StructureView.captureStyle = captureStyle;
  StructureView.readStyle = readStyle;
  StructureView.lampAngles = lampAngles;
  StructureView.legendLayout = legendLayout;
  StructureView.scaleBar = scaleBar;
  StructureView.orthographicFov = orthographicFov;
  StructureView.shortAxis = shortAxis;
  StructureView.matchFraming = matchFraming;
  StructureView.validCamera = validCamera;
  StructureView.framedDistance = framedDistance;
  StructureView.editMap = editMap;
  StructureView.editSummary = editSummary;
  StructureView.coloring = coloring;
  StructureView.roleColors = roleColors;
  StructureView.resultColorMode = resultColorMode;
  StructureView.traceGroups = traceGroups;
  StructureView.surfaceSite = surfaceSite;
  StructureView.wireBatches = wireBatches;
  window.StructureView = StructureView;
})();
