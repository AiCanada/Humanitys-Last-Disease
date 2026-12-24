// Test actual finger input and measured projection in the phone packages.
// The caller supplies a disposable browser with the synthetic cage open.
import assert from 'node:assert/strict';
import {setTimeout as delay} from 'node:timers/promises';

export async function touchCamera(call,evaluate,{name,density=1,extended=false}) {
  await call('Page.bringToFront');
  await call('Emulation.setTouchEmulationEnabled',{enabled:true,maxTouchPoints:5});
  const read=body=>evaluate(`(() => {
    const q=s=>document.querySelector(s), canvas=q('#molecule canvas'), viewer=canvas?._3dmol_viewer;
    const workspace=q('#workspace');
    ${body}
  })()`);
  const settle=()=>evaluate('new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r(true))))');
  async function resize([width,height]) {
    await call('Emulation.setDeviceMetricsOverride',{width,height,deviceScaleFactor:density,mobile:true});
    await delay(360);
    await settle();
  }
  const send=(type,...touchPoints)=>call('Input.dispatchTouchEvent',{type,touchPoints});
  const tap=async (selector,offsetX=0,offsetY=0)=>{
    const point=await read(`const n=q(${JSON.stringify(selector)}),r=n?.getBoundingClientRect();
      if (!r || n.disabled || r.width<24 || r.height<24) return null;
      const cx=r.x+r.width/2,cy=r.y+r.height/2;
      const x=cx+${offsetX},y=cy+${offsetY};
      return n.contains(document.elementFromPoint(cx,cy)) && n.contains(document.elementFromPoint(x,y)) && {x,y};`);
    assert.ok(point,`Unreachable ${selector} in ${name}`);
    await send('touchStart',point);
    await send('touchEnd');
    await delay(58);
    await settle();
  };
  const state=()=>read(`
    const camera=viewer.camera, p=camera.projectionMatrix.elements, d=viewer.getPerceivedDistance();
    const rect=canvas.getBoundingClientRect(), pose=viewer.getView(), [x,y,z,w]=pose.slice(4);
    const pixels=p[5]*rect.height/(2*(camera.ortho?1:d));
    const image=document.createElement('canvas');
    image.width=image.height=96;
    const ctx=image.getContext('2d');
    ctx.drawImage(canvas,0,0,96,96);
    const data=ctx.getImageData(0,0,96,96).data;
    let visible=0;
    for (let i=3;i<data.length;i+=4) if (data[i]>90) visible++;
    const ratio=q('#viewer-hint').textContent.split('×')[0].replace(',','.');
    return {pixels,norm:pixels/Math.min(rect.width,rect.height),pose,visible,ratio:Number(ratio)||null,
      out:[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],
      wide:workspace.hasAttribute('data-viewer-wide'), detail:workspace.hasAttribute('data-viewer-detail'),
      page:visualViewport.scale,ortho:camera.ortho,lens:viewer.fov,
      same:window.touchCameraCanvas===canvas, error:viewer.getRenderer().getContext().getError(),
      active:q('.axis button[aria-current=true]')?.dataset.viewAxis,
      facing:q('.axis button[aria-current=true]')?.dataset.facing,
      menu:getComputedStyle(q('.rail')).visibility, spinning:q('#auto-spin').checked,
      fullscreen:!!(document.fullscreenElement || workspace.hasAttribute('data-viewer-expanded'))};`);
  const verify=async label=>{
    const value=await state();
    assert.ok(value?.same && value.pixels>0 && value.visible>32 && !value.error &&
      value.page===1 && value.pose.every(Number.isFinite),name+' '+label+' '+JSON.stringify(value));
    return value;
  };
  const gesture=async (r1,r2,dx=0,dy=0,cancel=false,ox=0,oy=0)=>{
    const point=await read(`const rect=canvas.getBoundingClientRect();
      const x=rect.left+rect.width/2+${ox},y=rect.top+rect.height/2+${oy};
      return document.elementFromPoint(x-${r1},y)===canvas && document.elementFromPoint(x+${r1},y)===canvas && {x,y};`);
    assert.ok(point,name+' pinch must start on the canvas');
    const {x,y}=point;
    for(let i=0;i<=7;i++) {
      const u=i/7,span=r1+(r2-r1)*u;
      await send(i?'touchMove':'touchStart',{id:1,x:x-span+dx*u,y:y+dy*u},{id:2,x:x+span+dx*u,y:y+dy*u});
    }
    await send(cancel?'touchCancel':'touchEnd');
    await settle();
  };
  async function tapArrows() {
    // Reach the controls the same way on the cover and in Mirror.
    await tap('#wide-pin');
    await delay(390);
    const pan='#view-controls .sv-pan', summary='#view-controls details:has(> .sv-stack > .sv-pan) > summary';
    const prev=await read(`const n=q('${pan}'),outer=n.closest('.sv-views'),inner=n.closest('details');
      const state={outer:outer.open,inner:inner.open,scroll:q('#panel-scroll').scrollTop};
      outer.open=true;
      q('${summary}').scrollIntoView({block:'center',behavior:'instant'});return state;`);
    if (!prev.inner) await tap(summary);
    await read(`q('${pan}').scrollIntoView({block:'center',behavior:'instant'});`);
    await delay(280);
    const before=await verify('open camera');
    for (const [out,back] of [['Left','Right'],['Up','Down']]) {
      await tap(pan+' [data-pan=Arrow'+out+']');
      const moved=await verify(out);
      assert.ok(!moved.spinning);
      assert.deepEqual(moved.pose.slice(3),before.pose.slice(3));
      assert.notDeepEqual(moved.pose.slice(0,3),before.pose.slice(0,3));
      await tap(pan+' [data-pan=Arrow'+back+']');
      const returned=await verify(back);
      assert.ok(returned.pose.every((v,i)=>Math.abs(v-before.pose[i])<1e-5),name+' reverse '+out);
    }
    await read(`const n=q('${pan}');n.closest('details').open=${prev.inner};
      n.closest('.sv-views').open=${prev.outer};q('#panel-scroll').scrollTop=${prev.scroll};`);
    await tap('#wide-pin');
    await delay(390);
    const after=await verify('unpin');
    assert.ok(after.detail && after.menu==='hidden' && after.pose.every((v,i)=>Math.abs(v-before.pose[i])<1e-5));
  }
  async function checkTouchTargets() {
    // A center-only tap also passes when a compact rule has overridden
    // the touch targets or another overlay covers part of a button.
    const issues=await read(`
      const minimum=innerWidth<360 || innerHeight<400 ? 36 : 44;
      const buttons=[...document.querySelectorAll('.axis [data-view-axis]')];
      const failures=buttons.length===3 ? [] : ['missing letters'];
      const dial=q('.axis').getBoundingClientRect(),hint=q('#viewer-hint').getBoundingClientRect();
      if(workspace.hasAttribute('data-viewer-detail') && !(hint.width && hint.height &&
          hint.left>=0 && hint.top>=0 && hint.right<=innerWidth && hint.bottom<=innerHeight))
        failures.push('magnification off screen');
      if (hint.width && hint.height && dial.left<hint.right && dial.right>hint.left &&
          dial.top<hint.bottom && dial.bottom>hint.top) failures.push('overlapping caption');
      for(const b of buttons) {
        const r=b.getBoundingClientRect(),key=b.dataset.viewAxis,rad=minimum/2-2;
        if(b.offsetWidth<minimum || b.offsetHeight<minimum) failures.push([key,r.width,r.height]);
        for(let i=0;i<16;i++) {
          const angle=i*Math.PI/8;
          const x=r.left+r.width/2+rad*Math.cos(angle),y=r.top+r.height/2+rad*Math.sin(angle);
          if(!b.contains(document.elementFromPoint(x,y))) failures.push([key,i]);
        }
        for(const x of [r.left+1,r.right-1]) for(const y of [r.top+1,r.bottom-1]) {
          if(!b.contains(document.elementFromPoint(x,y))) failures.push([key,'corner',x,y]);
        }
      }
      return failures;`);
    assert.deepEqual(issues,[],name+' touch targets '+JSON.stringify(issues));
  }
  async function checkDetailPan() {
    // Zoom onto a join in the cage. At this scale each endpoint can be
    // offscreen while the connecting segment still fills the display.
    for(let i=0;i<8;i++) await tap('#zoom-in');
    await tap('.axis [data-view-axis=Y]');
    await tap('.axis [data-view-axis=Y]');
    await gesture(23,92,0,0,false,-32,-135);
    await gesture(28,83,0,0,false,-26,-115);
    const anchor=()=>read('const {x,y}=viewer.modelToScreen([viewer.selectedAtoms({})[0]])[0];return {x,y}');
    const start=await verify('off-center zoom');
    assert.ok(start.ortho && start.ratio===32);
    const origin=await anchor();
    for(const sign of [1,-1]) {
      const before=await anchor();
      await gesture(24,24,50*sign,155*sign,false,-20,-109);
      const current=await verify('pan at maximum zoom'),after=await anchor();
      assert.equal(current.ratio,32);
      assert.deepEqual(current.pose.slice(3),start.pose.slice(3));
      assert.ok(Math.abs(after.x-before.x-50*sign)<1 && Math.abs(after.y-before.y-155*sign)<1,
        name+' off-center pan '+JSON.stringify({before,after,sign}));
    }
    const back=await anchor();
    assert.ok(Math.hypot(back.x-origin.x,back.y-origin.y)<1);
    await tap('#reset');
    await delay(380);
  }
  async function axisTour() {
    const start=await state();
    await checkTouchTargets();
    for (const [index,axis] of ['X','Y','Z'].entries()) {
      const selector='.axis [data-view-axis='+axis+']';
      for (const side of [1,-1]) {
        const expected=(side>0?'+':'−')+axis;
        assert.ok((await read('return q('+JSON.stringify(selector)+').getAttribute("aria-label")')).includes(expected),expected);
        await tap(selector);
        const result=await verify(expected);
        await checkTouchTargets();
        assert.ok(Math.abs(result.out[index]-side)<1e-6 && result.active===axis &&
          result.facing===expected[0] && !result.spinning,
          name+' '+expected+' '+JSON.stringify(result));
        assert.ok(Math.abs(result.norm/start.norm-1)<.0001,name+' '+expected+' changed close-up scale');
      }
    }
  }
  await resize([369,869]);
  for(let attempt=0;attempt<140;attempt++) {
    if(await read('return !!viewer && !q("#reset").disabled')) break;
    await delay(80);
  }
  assert.ok(await read('window.touchCameraCanvas=canvas;return !!viewer && q("#tab-viewer").ariaSelected==="true"'));
  const projections=extended?['perspective','orthographic']:['perspective'];
  for (const projection of projections) {
    await read(`const n=q('#view-controls [data-view=projection]'); n.value='${projection}';
      n.dispatchEvent(new Event('input',{bubbles:true}));`);
    await resize([369,869]);
    await tap('#reset');
    const start=await verify('start');
    assert.equal(start.ortho,projection==='orthographic');
    for(let i=0;i<9 && !(await state()).wide;i++) await tap('#zoom-in');
    await delay(380);
    const fit=await verify('page fit');
    assert.ok(fit.wide && !fit.detail && fit.menu==='visible');
    for(let i=0;i<7;i++) await tap('#zoom-in');
    const enlarged=await verify('seven more taps');
    assert.equal(enlarged.ratio,Math.round(enlarged.pixels/fit.pixels*10)/10);
    assert.ok(enlarged.detail && enlarged.menu==='hidden' && Math.abs(enlarged.pixels/fit.pixels-1.17**7)<.002,
      'Repeated zoom '+JSON.stringify({fit,enlarged}));
    await axisTour();
    await tapArrows();
    const fixed=await state();
    await gesture(24,72);
    const pinched=await verify('pinch');
    assert.ok(Math.abs(pinched.pixels/fixed.pixels-3)<.025,JSON.stringify({fixed,pinched}));
    await gesture(32,32,19,-11);
    const panned=await verify('two-finger pan');
    assert.deepEqual(panned.pose.slice(4),pinched.pose.slice(4));
    assert.notDeepEqual(panned.pose.slice(0,3),pinched.pose.slice(0,3));
    assert.ok(Math.abs(panned.pixels/pinched.pixels-1)<.001);
    for (const size of [[707,823],[823,707],[869,369],[320,640],[320,872],[369,869]]) {
      await resize(size);
      const resized=await verify('fold '+size);
      await checkTouchTargets();
      assert.ok(Math.abs(resized.norm/panned.norm-1)<.001,JSON.stringify({panned,resized}));
      assert.deepEqual(resized.pose.slice(4),panned.pose.slice(4));
    }
    await tap('#scene-page');
    await delay(380);
    const returned=await verify('restore size');
    assert.ok(!returned.wide && !returned.detail && returned.menu==='visible');
    assert.deepEqual(returned.pose.slice(4),panned.pose.slice(4));
    await tap('#reset');
    const reset=await verify('reset');
    assert.equal(reset.ratio,null);
    assert.ok(reset.pose.every((n,i)=>Math.abs(n-start.pose[i])<.001),JSON.stringify({start,reset}));
    if (extended) {
      // Start in page view. The editor, then the returned dock, each
      // have a different aspect ratio and must retain the close-up.
      for(let i=0;i<9 && !(await state()).wide;i++) await tap('#zoom-in');
      await delay(360);
      for(let i=0;i<3;i++) await gesture(21,84);
      const before=await verify('close-up before edit');
      await tap('#scene-edit-structure');
      await delay(380);
      const during=await verify('close-up during edit');
      assert.ok(await read("return !!q('#structure-editor.se-docked')"));
      await tap('#structure-editor [data-action=close]');
      await delay(380);
      const after=await verify('close-up after edit');
      for (const pose of [during,after]) {
        assert.ok(Math.abs(pose.norm/before.norm-1)<.001,JSON.stringify({before,pose}));
        assert.deepEqual(pose.pose.slice(4),before.pose.slice(4));
      }
      await tap('#zoom-out');
      const out=await verify('zoom back out of the dock');
      assert.ok(Math.abs(out.norm*1.17/after.norm-1)<.001 && out.lens>after.lens);
      await tap('#zoom-in');
      await delay(380);
      const again=await verify('enlarge again');
      assert.ok(again.wide && Math.abs(again.norm/before.norm-1)<.001);
      await tap('#reset');
      await tap('#tab-viewer');
      await delay(320);
    }
    await tap('#scene-fullscreen');
    await delay(360);
    const full=await verify('fullscreen');
    assert.ok(full.fullscreen);
    await checkTouchTargets();
    for(let i=0;i<3;i++) await gesture(21,84);
    const max=await verify('maximum');
    assert.ok(Math.abs(max.pixels/full.pixels-32)<.01,JSON.stringify({full,max}));
    assert.equal(max.ratio,32);
    await checkTouchTargets();
    // Rotate through a complete orbit, including the hollow centre of
    // the sample. A black/empty frame would otherwise pass scale checks.
    const centre=await read('const r=canvas.getBoundingClientRect();return {x:r.x+r.width/2,y:r.y+r.height/2}');
    for(let i=0;i<8;i++) {
      const {x,y}=centre;
      await send('touchStart',{id:1,x,y});
      for(let j=1;j<=8;j++) await send('touchMove',{id:1,x:x+10*j,y:y+(i%4===0?6:0)*j});
      await send('touchEnd');
      await settle();
      const turned=await verify('close-up orbit '+i);
      assert.notDeepEqual(turned.pose.slice(4),max.pose.slice(4));
      assert.ok(Math.abs(turned.norm/max.norm-1)<.001);
    }
    await gesture(56,28,0,0,true);
    const less=await verify('reverse pinch');
    assert.ok(less.pixels<max.pixels && less.pixels>full.pixels);
    for(const [dx,dy] of [[-19,0],[19,0],[-19,-19],[19,-19],[-19,19],[19,19]]) {
      await tap('.axis [data-view-axis=X]',dx,dy);
      const edge=await verify('outer touch area');
      assert.equal(edge.active,'X');
      assert.equal(edge.facing,dx<0?'+':'−');
      assert.ok(Math.abs(edge.norm/less.norm-1)<.001);
    }
    await tap('#reset');
    assert.ok(Math.abs((await verify('fullscreen reset')).pixels/full.pixels-1)<.001);
    await tap('#scene-fullscreen');
    await delay(390);
    await tap('#reset');
    assert.ok(!(await verify('fullscreen exit')).fullscreen);
    if(projection==='orthographic') await checkDetailPan();
    console.log(name,projection,'six axis views, 32× orbit, arrow and two-finger pan, fold/rotate, fullscreen and both resets passed.');
  }
  await read(`const n=q('#view-controls [data-view=projection]');
      n.value='perspective'; n.dispatchEvent(new Event('input',{bubbles:true})); delete window.touchCameraCanvas;`);
  await tap('#reset');
}
