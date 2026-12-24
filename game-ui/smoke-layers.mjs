// Quantitative browser test of intersecting, untextured sheets. The source
// is a disposable editor fixture. No source geometry is used for the test.
import assert from 'node:assert/strict';
import {withBrowser} from './smoke-browser.mjs';

const [, ,binary,port='4194']=process.argv;
assert.ok(binary && /^\d+$/.test(port),'Usage: node smoke-layers.mjs <browser> [fixture port] [--system-gpu]');
const origin='http://127.0.0.1:'+port;
const fixture=await (await fetch(origin+'/editor-test-fixture')).json();
assert.ok(fixture.temporary && fixture.source,'Expected smoke-editor.py');
const fallback=process.argv.includes('--half');

async function renderSheets() {
  const wait=()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
  const area=document.querySelector('#view-controls');
  const change=(name,value)=>{
    const control=area.querySelector('[data-view="'+name+'"]');
    if(control.type==='checkbox')control.checked=value;
    else control.value=value;
    control.dispatchEvent(new Event('input',{bubbles:true}));
  };
  const time=performance.now();
  while(document.querySelector('#scene-edit-structure').disabled){
    if(performance.now()-time>30000)throw Error('Workspace did not load');
    await wait();
  }
  const viewerTab=document.getElementById('tab-viewer');
  if(viewerTab.ariaExpanded!=='true')viewerTab.click();
  else if(viewerTab.ariaSelected!=='true')document.querySelector('.window-pick[aria-controls=viewer]').click();
  await wait();
  if(document.getElementById('auto-spin').checked)document.getElementById('auto-spin').click();
  change('lighting','scientific');
  change('projection','orthographic');
  change('smooth',false);
  area.querySelector('[data-style=glass]').click();
  await wait();
  const v=document.querySelector('#molecule canvas')._3dmol_viewer;
  const r=v.getRenderer(),gl=r.getContext();
  // Switch away from live surface computation before replacing the scene.
  while(!area.querySelector('.sv-surface small').hidden||area.querySelector('.sv-save').disabled){
    if(performance.now()-time>30000)throw Error('Layered surface unavailable');
    await wait();
  }
  await new Promise(resolve=>setTimeout(resolve,680));
  v.removeAllModels();v.removeAllShapes();
  const d=v.getView()[3]+v.getPerceivedDistance()-36;
  v.setView([0,0,0,d,0,0,0,1]);v.setSlab(-8,8);
  // Zooming can switch the workspace to a page-wide stage. Let its
  // ResizeObserver finish before measuring the pre-capture viewport.
  await wait();
  await wait();
  const colors=[0xf01812,0x1649f0,0x38c878,0xe2a924,0x5516ba,0x05ecf9,0xad2a41];
  const add=({z,color,opacity},size)=>{
    const vertexArr=[[-size,-size],[size,-size],[size,size],[-size,size]].map(([x,y])=>({x,y,z}));
    const shape=v.addShape({opacity});
    shape.addCustom({vertexArr,normalArr:vertexArr.map(()=>({x:0,y:0,z:1})),
      faceArr:[0,1,2,0,2,3],colorArr:vertexArr.map(()=>$3Dmol.CC.color(color))});
    shape.color=undefined;
  };
  const draw=(layers,large=false)=>{
    v.removeAllShapes();
    for(const layer of layers)add(layer,large ? 120 : 0.9);
    v.render();
    const w=gl.drawingBufferWidth,h=gl.drawingBufferHeight;
    const samples=large?[5,1023,1024,1407,1408,2047,2048,w-9].flatMap(x=>
      [9,1023,1024,1407,1408,2047,2048,h-5].map(y=>[x,y])):[[Math.floor(w/2)+1,Math.floor(h/2)+3]];
    const pixels=[];
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER,r._fb);
    try{
      for(const [x,y] of samples){
        const p=new Uint8Array(4);
        gl.readPixels(x,y,1,1,gl.RGBA,gl.UNSIGNED_BYTE,p);
        pixels.push([...p]);
      }
    }finally {gl.bindFramebuffer(gl.READ_FRAMEBUFFER,null);}
    const error=gl.getError();
    if(error)throw Error('Read GL error '+error);
    return pixels;
  };
  const readings=[], single=colors.map(color=>draw([{z:0,color,opacity:.995}])[0]);
  const poses=[v.getView().slice()];
  for (const n of [2,4,8,16,32,64,96,128,256]) {
    const layers=Array.from({length:n},(_,i)=>({z:(i*11%n-n/2)*6/n,
      color:colors[i%colors.length],opacity:.05+.01*((i*13)%7)}));
    const expected=255*(1-layers.reduce((p,s)=>p*(1-s.opacity),1));
    const forward=draw(layers)[0],reverse=draw(layers.slice().reverse())[0];
    const sorted=draw(layers.slice().sort((a,b)=>a.z-b.z))[0];
    const solid={color:0xafd150,z:.013,opacity:1};
    const clipped=draw([...layers,solid])[0];
    const front=draw([solid,...layers.filter(layer=>layer.z>solid.z)])[0];
    const diff=(a,b)=>Math.max(...a.map((v,i)=>Math.abs(v-b[i])));
    readings.push({n,expected:+expected.toFixed(4),forward,reverse,sorted,
      order:Math.max(diff(forward,reverse),diff(sorted,reverse),diff(forward,sorted)),
      occlusion:diff(clipped,front),opacity:Math.max(...[forward,reverse,sorted].map(a=>Math.abs(a[3]-expected)))});
  }
  poses.push(v.getView().slice());
  const dim=()=>[gl.drawingBufferWidth,gl.drawingBufferHeight,gl.canvas.clientWidth,gl.canvas.clientHeight,
    gl.canvas.parentElement?.clientWidth,gl.canvas.parentElement?.clientHeight,r.devicePixelRatio];
  const before=dim();
  if(before[2]!==before[4]||before[3]!==before[5])throw Error('Before resize '+JSON.stringify({
    before, parent:gl.canvas.parentElement?.id,container:v.container?.id,canvas:r.getCanvas().parentElement?.id,
    viewer:[v.getWidth(),v.getHeight()],stage:document.getElementById('molecule').getBoundingClientRect().toJSON(),
    content:viewerTab.ariaSelected,scale:devicePixelRatio,
  }));
  let tile;
  try {
    v.setWidth(Math.ceil(2550/r.devicePixelRatio));
    v.setHeight(Math.ceil(2212/r.devicePixelRatio));
    const layers=Array.from({length:7},(_,i)=>({z:i-3,opacity:.07,color:colors[i]}));
    const pixels=draw(layers,true);
    tile={size:[gl.drawingBufferWidth,gl.drawingBufferHeight],positions:pixels.length,
      distinct:[...new Set(pixels.map(p=>p.join(',')))],center:pixels[0]};
  } finally {v.resize();v.render();}
  const ext=gl.getExtension('WEBGL_debug_renderer_info');
  return {readings,poses,single,tile,dim:[before,dim()],restore:before.every((p,i)=>p===dim()[i]),
    high:!!gl.getExtension('EXT_float_blend'),device:ext&&gl.getParameter(ext.UNMASKED_RENDERER_WEBGL),
    glError:gl.getError(),status:!area.querySelector('.sv-surface small').hidden};
}

await withBrowser(binary,async ({call,events,waitFor})=>{
  const errors=[];
  events.on('Runtime.exceptionThrown',({params:{exceptionDetails:e}})=>errors.push(e.exception?.description||e.text));
  events.on('Runtime.consoleAPICalled',({params:e})=>{
    if(e.type==='error')errors.push(e.args.map(a=>a.value||a.description).join(' '));
  });
  for(const domain of ['Runtime','Page'])await call(domain+'.enable');
  await call('Emulation.setDeviceMetricsOverride',{width:1380,height:812,deviceScaleFactor:1,mobile:false});
  if(fallback)await call('Page.addScriptToEvaluateOnNewDocument',{source:
    'if(window.WebGL2RenderingContext){const get=WebGL2RenderingContext.prototype.getExtension;'+
    'WebGL2RenderingContext.prototype.getExtension=function(name){return name==="EXT_float_blend"?null:get.call(this,name)}}'});
  const ready=waitFor('Page.loadEventFired');
  await call('Page.navigate',{url:origin+'/'});
  await ready;
  const {result:{value:result}}=await call('Runtime.evaluate',{
    expression:'('+renderSheets.toString()+')()',returnByValue:true,awaitPromise:true,
  },90000);
  console.log(JSON.stringify(result));
  assert.deepEqual(errors,[]);
  assert.equal(result.glError,0);
  assert.equal(result.status,false);
  assert.equal(result.restore,true);
  assert.deepEqual(result.poses[0],result.poses[1]);
  assert.ok(result.tile.size.every(size=>size>2048));
  assert.equal(result.tile.distinct.length,1,'The tile boundary must not introduce seams or change opacity');
  assert.ok(Math.abs(result.tile.center[3]-255*(1-.93**7))<=1,'The large image must preserve coverage');
  assert.ok(new Set(result.single.map(a=>a.join(','))).size===7);
  if(fallback)assert.equal(result.high,false);
  for (const row of result.readings) {
    assert.ok(row.order<=2 && row.occlusion<=1 && row.opacity<=1.1,JSON.stringify(row));
    if(result.high) {
      assert.deepEqual(row.forward,row.reverse);
      assert.deepEqual(row.sorted,row.reverse);
      assert.equal(row.occlusion,0);
      assert.equal(row.forward[3],Math.round(row.expected));
    }
  }
  console.log('Dense layers, occlusion, order and oversized tile boundaries passed.');
},{highPerformance:!process.argv.includes('--system-gpu')});
