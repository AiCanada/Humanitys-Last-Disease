// Companion to axe on the isolated UI fixtures. Capture the actual surface
// behind glyphs, including gradients and translucent panels. No images leave
// the disposable browser session except through its local debugging pipe.
import assert from 'node:assert/strict';

async function collect(editorOrigin) {
  if (window.paintAudit || (editorOrigin ? location.origin!==editorOrigin : !document.title.startsWith('UI test')))
    throw Error('Use an isolated UI fixture');
  const frames = [document, document.getElementById('workflow-frame')?.contentDocument]
    .filter(doc => doc?.body && (doc===document || doc.defaultView.frameElement.checkVisibility()));
  const masks = [], text = [], buttons = [];
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = 1;
  const g = canvas.getContext('2d', {willReadFrequently:true});
  const colors = new Map();
  const rgba = value => {
    if (!colors.has(value)) {
      g.clearRect(0,0,1,1);
      g.fillStyle = value;
      g.fillRect(0,0,1,1);
      colors.set(value, Array.from(g.getImageData(0,0,1,1).data));
    }
    return colors.get(value);
  };
  const tagged = [];
  // Each mask must cover the same pixels. Automatic rotation moves the
  // X/Y/Z labels between screenshots, including onto a previous disc rim.
  // Use the ordinary pause control, then restore it even if capture fails.
  const spin = document.querySelector('#spin:enabled[data-active="true"]');
  const resume = spin && document.querySelector('[data-view-axis]:enabled')?.checkVisibility();
  const compass = () => Array.from(document.querySelectorAll('[data-view-axis]'), button => {
    const {x,y} = button.getBoundingClientRect();
    return [x,y];
  }).flat().join(',');
  let position;
  window.paintAudit = {
    images: [],
    check() {
      if (compass() !== position) throw Error('Orientation labels moved during the contrast check');
    },
    mask(value) {
      this.check();
      for (const sheet of masks) sheet.replaceSync(
        '* { -webkit-text-fill-color:'+value+' !important; text-shadow:none !important; caret-color:transparent !important; }');
    },
    clean() {
      for (const node of tagged) node.removeAttribute('data-ui-audit');
      for (const doc of frames) doc.adoptedStyleSheets=doc.adoptedStyleSheets.filter(s=>!masks.includes(s));
      delete window.paintAudit;
      if (resume && spin.dataset.active==='false') spin.click();
    },
  };
  if (resume) spin.click();
  // Pausing also changes the translated status. Allow text reflow and
  // the compass ResizeObserver to finish before measuring any glyphs.
  await Promise.all(frames.map(doc => doc.fonts.ready));
  position = compass();
  for (let stable = 0, attempts = 0; stable < 2; attempts++) {
    if (attempts === 30) throw Error('Orientation labels did not settle before the contrast check');
    await new Promise(resolve => requestAnimationFrame(resolve));
    const next = compass();
    stable = next === position ? stable + 1 : 0;
    position = next;
  }
  for (const doc of frames) {
    const win=doc.defaultView;
    const holder=win.frameElement;
    const bounds=holder?.getBoundingClientRect();
    const dx=bounds ? bounds.left+holder.clientLeft : 0, dy=bounds ? bounds.top+holder.clientTop : 0;
    const modal=doc.querySelector('dialog:modal');
    const root=modal || doc.body;
    if (doc!==document && document.querySelector('dialog:modal')) continue;
    // Map the same buttons to Chromium's platform accessibility tree.
    if (doc===document) for (const node of root.querySelectorAll('button')) {
      if (!node.checkVisibility({opacityProperty:true,visibilityProperty:true}) || node.closest('[inert],[aria-hidden=true]')) continue;
      const expected=node.innerText.replace(/\s+/g,' ').trim();
      const label=node.getAttribute('aria-label');
      const symbol=node.matches('.open-tab,#panel-back,#panel-forward,#minimize-panel,#maximize-panel');
      node.setAttribute('data-ui-audit',String(buttons.length));
      tagged.push(node);
      buttons.push({id:node.id||node.className, expected, label, symbol});
    }
    const walker=doc.createTreeWalker(root,NodeFilter.SHOW_TEXT);
    const range=doc.createRange();
    for(let node; (node=walker.nextNode()); ) {
      if (!node.data.trim()) continue;
      const el=node.parentElement;
      if (el.closest('style,script,option,template,textarea,[aria-disabled=true],:disabled,[inert]') ||
          !el.checkVisibility({opacityProperty:true,visibilityProperty:true})) continue;
      const css=win.getComputedStyle(el), size=parseFloat(css.fontSize);
      if (!size) continue;
      const fg=rgba(css.webkitTextFillColor || css.color);
      let opacity=fg[3]/255;
      let left=Math.max(dx,0), top=Math.max(dy,0), right=Math.min(dx+win.innerWidth,innerWidth), bottom=Math.min(dy+win.innerHeight,innerHeight);
      for(let p=el; p; p=p.parentElement) {
        const style=win.getComputedStyle(p);
        opacity*=Number(style.opacity);
        if (style.overflowX!=='visible' || style.overflowY!=='visible') {
          const rect=p.getBoundingClientRect();
          if (style.overflowX!=='visible') {left=Math.max(left,rect.left+dx);right=Math.min(right,rect.right+dx);}
          if (style.overflowY!=='visible') {top=Math.max(top,rect.top+dy);bottom=Math.min(bottom,rect.bottom+dy);}
        }
        if (p===root) break;
      }
      if (right-left<2 || bottom-top<2 || !opacity) continue;
      range.selectNodeContents(node);
      const limit=size>=24 || (size>=56/3 && parseInt(css.fontWeight,10)>=700) ? 3 : 4.5;
      for(const rect of range.getClientRects()) {
        const x=Math.ceil(Math.max(left,rect.left+dx)), y=Math.ceil(Math.max(top,rect.top+dy));
        const endX=Math.floor(Math.min(right,rect.right+dx)), endY=Math.floor(Math.min(bottom,rect.bottom+dy));
        if (endX<=x || endY<=y) continue;
        const at=doc.elementFromPoint((x+endX)/2-dx,(y+endY)/2-dy);
        if (!at || !(at.contains(el)||el.contains(at))) continue;
        if (holder && document.elementFromPoint((x+endX)/2,(y+endY)/2)!==holder) continue;
        text.push({x,y,endX,endY,fg,opacity,limit,label:node.data.trim().slice(0,36),id:el.id||el.className||el.localName});
      }
    }
    const sheet=new win.CSSStyleSheet();
    masks.push(sheet);
    doc.adoptedStyleSheets=[...doc.adoptedStyleSheets,sheet];
  }
  return {text,buttons};
}

async function measure(text,images) {
  const read = async data => {
    const bytes=Uint8Array.from(atob(data),ch=>ch.charCodeAt(0));
    const image=await createImageBitmap(new Blob([bytes],{type:'image/png'}));
    const canvas=document.createElement('canvas');
    canvas.width=image.width; canvas.height=image.height;
    if (image.width!==innerWidth || image.height!==innerHeight) throw Error('Expected a 1:1 viewport');
    const g=canvas.getContext('2d');
    g.drawImage(image,0,0);
    image.close();
    return g.getImageData(0,0,canvas.width,canvas.height).data;
  };
  const [bg,white,black]=await Promise.all(images.map(read));
  const linear=x=>x<=.04045 ? x/12.92 : ((x+.055)/1.055)**2.4;
  const light=([r,g,b])=>.2126*linear(r/255)+.7152*linear(g/255)+.0722*linear(b/255);
  const contrast=(a,b)=>(Math.max(a,b)+.05)/(Math.min(a,b)+.05);
  let fragments=0, pixels=0, lowest=Infinity;
  const problems=[];
  for (const part of text) {
    let min=Infinity, background, samples=0;
    const {x,y,endX,endY,fg,opacity,limit,label,id}=part;
    for(let row=y;row<endY;row++) for(let col=x;col<endX;col++) {
      const i=(row*innerWidth+col)*4;
      // Both masks must agree there is ink. Compare specified foreground
      // with the actual surface, independently of glyph antialiasing.
      if (Math.min(white[i]-black[i],white[i+1]-black[i+1],white[i+2]-black[i+2])<64) continue;
      const color=[bg[i],bg[i+1],bg[i+2]];
      const blended=color.map((c,j)=>fg[j]*opacity+c*(1-opacity));
      const ratio=contrast(light(color),light(blended));
      if (ratio<min) {min=ratio; background=color;}
      samples++;
    }
    if (!samples) continue;
    pixels+=samples; fragments++;
    lowest=Math.min(lowest,min);
    if (min<limit) problems.push({id,label,limit,min:+min.toFixed(3),background,fg,x,y});
  }
  return {fragments,pixels,lowest:+lowest.toFixed(3),problems};
}

async function names(call,buttons) {
  const {documents,strings}=await call('DOMSnapshot.captureSnapshot',{computedStyles:[]});
  const {nodes}=await call('Accessibility.getFullAXTree');
  const tree=new Map(nodes.filter(n=>!n.ignored && n.backendDOMNodeId).map(n=>[n.backendDOMNodeId,n.name?.value]));
  const dom=documents[0].nodes;
  const names=new Map();
  for(const [i,attrs] of dom.attributes.entries()) {
    for(let j=0;j<attrs.length;j+=2) if(strings[attrs[j]]==='data-ui-audit')
      names.set(Number(strings[attrs[j+1]]),tree.get(dom.backendNodeId[i]));
  }
  const normalize=s=>String(s||'').normalize('NFKC').toLowerCase().replace(/[^\p{L}\p{N}]/gu,'');
  let checked=0, icons=0;
  const issues=[];
  for(const [id,b] of buttons.entries()) {
    const name=names.get(id);
    const label=normalize(b.symbol?b.label:b.expected);
    if (!name || (b.symbol && !label) || (label && !normalize(name).includes(label))) issues.push({...b,name});
    else {checked++; if(b.symbol) icons++;}
  }
  return {checked,icons,issues};
}

export async function readability({evaluate,call},id,editorOrigin=null) {
  assert.ok(call,'Rendered accessibility checks require Chromium');
  try {
    const {text,buttons}=await evaluate('('+collect+')('+JSON.stringify(editorOrigin)+')');
    const labels=await names(call,buttons);
    for (const value of ['transparent','white','black']) {
      await evaluate('window.paintAudit.mask("'+value+'")');
      const {data}=await call('Page.captureScreenshot',{format:'png',fromSurface:true});
      await evaluate('window.paintAudit.check()');
      assert.ok(data.startsWith('iVBORw0KGgo') && !/[^a-zA-Z0-9+/=]/.test(data),'Invalid PNG at '+id);
      // Keep image bytes in separate ASCII-only messages. Large mixed
      // UTF-8 expressions can damage a screenshot on the Windows pipe.
      const size=128*1024;
      for(let start=0;start<data.length;start+=size) {
        const piece=JSON.stringify(data.slice(start,start+size));
        const length=await evaluate(start ? '(window.paintAudit.images[window.paintAudit.images.length-1]+='+piece+').length' :
          'window.paintAudit.images.push('+piece+');window.paintAudit.images.at(-1).length');
        assert.equal(length, Math.min(data.length,start+size));
      }
    }
    const colors=await evaluate('('+measure+')('+JSON.stringify(text)+',window.paintAudit.images)');
    assert.ok(colors?.fragments && labels.checked,'No accessible text at '+id);
    console.log(JSON.stringify({paint:id,...colors,...labels}));
    return colors.problems.length+labels.issues.length;
  } finally {
    await evaluate('window.paintAudit?.clean()');
  }
}
