// Exercise the same real taps and swipes in both the dock and the Results
// dialog. The caller opens a clean fixture with a single atom selected.
import assert from 'node:assert/strict';
import {setTimeout as delay} from 'node:timers/promises';

export async function checkEditTouch(call, evaluate) {
  const read = body => evaluate(`(() => {
    const q = s => document.querySelector(s);
    const canvas = q('#molecule canvas, #structure-editor .se-gl canvas');
    const field = name => q('#structure-editor [data-field=' + name + ']');
    const button = name => q('#structure-editor [data-action=' + name + ']');
    const set = (name, value) => {
      field(name).value = value;
      field(name).dispatchEvent(new Event('input', {bubbles:true}));
    };
    ${body}
  })()`);
  const snapshot = () => read(`return {
    camera:canvas._3dmol_viewer.getView(), page:visualViewport.scale,
    point:['atX','atY','atZ'].map(k => field(k).valueAsNumber),
    selection:q('.se-selected').textContent, index:field('index').value,
    dirty:!q('.se-dirty').hidden, undo:!button('undo').disabled, redo:!button('redo').disabled,
    hint:q('#viewer-hint, #structure-editor .se-hint:not([hidden])').textContent
  }`);
  const mode = async name => {
    await read(`button('${name}').click()`);
    await delay(290);
    return snapshot();
  };
  const dispatch = (type, ...touchPoints) => call('Input.dispatchTouchEvent', {type, touchPoints});
  const area = async handle => {
    const position = await read(`
      const node = ${handle ? "q('.se-gizmo > circle')" : "canvas"};
      if (!node) return null;
      const r = node.getBoundingClientRect();
      const x = r.x + r.width * ${handle ? '.5' : '.15'}, y = r.y + r.height * ${handle ? '.5' : '.22'};
      const hit = extra => document.elementFromPoint(x + extra, y) === node;
      return {x,y,ok:hit(0) && ${handle ? 'hit(11) && hit(-11)' : 'true'}};
    `);
    assert.ok(position?.ok, 'Touch target ' + (handle ? 'center' : 'drawing') + ' ' + JSON.stringify(position));
    return position;
  };
  async function drag(handle, finish = 'touchEnd') {
    const {x,y} = await area(handle);
    const a = i => ({id:0, x:x + i * 6, y:y + i * 3});
    await dispatch('touchStart',a(0));
    for (let i = 1; i <= 5; i++) {
      await dispatch('touchMove',a(i));
      await delay(45);
    }
    const during = await snapshot();
    if (finish === 'second') {
      await dispatch('touchStart',a(5),{id:1, x:x-25, y});
      await dispatch('touchMove',a(6),{id:1, x:x-32, y});
    }
    await dispatch(finish === 'touchCancel' ? finish : 'touchEnd');
    await delay(160);
    return {during, after:await snapshot()};
  }
  await delay(400);
  const start = await mode('select');
  assert.match(start.hint,/Tap to select/);
  assert.ok(!start.dirty && !start.undo);
  const first = await drag(true);
  assert.notDeepEqual(first.during.point,start.point);
  assert.notDeepEqual(first.after.point,start.point);
  assert.deepEqual(first.after.camera,start.camera);
  assert.ok(first.after.dirty && first.after.undo);
  await read('button("undo").click()');
  const undone = await snapshot();
  assert.deepEqual(undone, {...start, redo:true}, 'A touch drag is one undo step');
  const moving = await mode('move');
  assert.match(moving.hint,/second finger/);
  for (const cancel of ['touchCancel','second']) {
    const result = await drag(true,cancel);
    assert.notDeepEqual(result.during.point,moving.point);
    assert.deepEqual(result.after,moving,'Canceled move must preserve the redo stack');
  }
  const stroke = await drag(false);
  assert.deepEqual(stroke.during.camera,moving.camera,'A drag on the canvas must not orbit the camera');
  assert.deepEqual(stroke.after.camera,moving.camera);
  assert.ok(stroke.after.dirty);
  await read('button("undo").click()');
  await mode('select');
  await read(`set('index',${JSON.stringify(start.index)}); set('scope','multiple')`);
  assert.match((await snapshot()).hint,/Tap atoms/);
  await read('button("next").click()');
  const pair = await mode('rotate');
  const rotated = (await drag(true)).after;
  assert.ok(rotated.dirty && rotated.undo);
  assert.deepEqual(rotated.camera,pair.camera);
  await read(`button('undo').click(); set('scope','atom'); set('index',${JSON.stringify(start.index)})`);
  assert.deepEqual((await snapshot()).point,start.point);
  const orbit = await mode('camera');
  assert.match(orbit.hint,/Pinch to zoom/);
  const turned = (await drag(false)).after;
  assert.notDeepEqual(turned.camera.slice(4),orbit.camera.slice(4));
  const {x,y} = await read('const r=canvas.getBoundingClientRect(); return {x:r.x+r.width/2,y:r.y+r.height/2}');
  for (const d of [22,27,32,37,42,47,52]) {
    await dispatch(d === 22 ? 'touchStart' : 'touchMove', {id:0,x:x-d,y}, {id:1,x:x+d,y});
    await delay(38);
  }
  await dispatch('touchEnd');
  const zoomed = await snapshot();
  assert.notEqual(zoomed.camera[3],turned.camera[3]);
  assert.deepEqual(zoomed,{...orbit,camera:zoomed.camera},'Camera gestures changed the page or working copy');
  if (await read('return !!q(".axis [data-view-axis]")')) {
    const projection = () => read(`const v=canvas._3dmol_viewer;
      return v.camera.projectionMatrix.elements[5]/(v.camera.ortho?1:v.getPerceivedDistance())`);
    const scale=await projection();
    for (const label of ['X','Y','Z']) {
      const hit=await read(`const b=q('.axis [data-view-axis=${label}]'),r=b.getBoundingClientRect();
        const x=r.x+r.width/2, y=r.y+r.height/2;
        return b.contains(document.elementFromPoint(x,y)) && {x,y};`);
      assert.ok(hit,'Unreachable camera axis in editor '+label);
      await dispatch('touchStart',hit);
      await dispatch('touchEnd');
      await delay(85);
      const changed=await snapshot();
      assert.equal(await read('return q(".axis [aria-current=true]")?.dataset.viewAxis'),label);
      assert.deepEqual(changed,{...zoomed,camera:changed.camera},'Compass changed the draft or history');
      assert.ok(Math.abs((await projection())/scale-1)<.001,'Compass refitted a close-up');
    }
  }
  await read('button("fit").click()');
  await mode('select');
  console.log('Touch editing, camera isolation, pinch, canceled moves, group rotation and undo passed.');
}
