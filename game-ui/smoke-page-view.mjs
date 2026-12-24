// Unobstructed page view and native input on the synthetic cage.
// Use smoke-workflows.py so no local structures or jobs are involved.
import assert from 'node:assert/strict';
import {withTestPage} from './smoke-page.mjs';

const [binary, port] = process.argv.slice(2);
assert.ok(binary && /^\d{1,5}$/.test(port));
const origin = 'http://127.0.0.1:' + port;
assert.equal((await (await fetch(origin + '/ui-check', {redirect: 'error'})).json()).fixture, 'two-sample-panels');

async function setup(fr) {
  const el = id => document.getElementById(id);
  const query = selector => document.querySelector(selector);
  const delay = ms => new Promise(resolve => setTimeout(resolve, ms));
  await window.gameLocale.select(fr ? 'fr-CA' : 'en');
  if (document.documentElement.classList.contains('classic') !== fr) el('theme-switch').click();
  for (let i = 0; el('scene-edit-structure').disabled && i < 120; i++) await delay(60);
  if (el('auto-spin').checked) el('auto-spin').click();
  query('#view-controls [data-style=space]').click();
  if (fr) {
    const field = query('#view-controls [data-view=background]');
    field.value = 'paper';
    field.dispatchEvent(new Event('input', {bubbles: true}));
  }
  await document.fonts.ready;
  await delay(380);
  el('reset').click();
  const initial = el('molecule').clientWidth;
  const zoom = el('zoom-in').getBoundingClientRect();
  window.zoomToPage = () => {
    el('viewer').focus();
    // Check the whole-structure fit at expansion. Further taps on touch
    // screens intentionally crop the image and are checked separately.
    for (let i = 0; i < 9; i++) {
      el('zoom-in').click();
      if (matchMedia('(pointer: coarse)').matches && el('workspace').hasAttribute('data-viewer-wide')) break;
    }
  };
  window.pageViewState = async () => {
    await delay(340); // Includes the workspace transition after pinning.
    const pin = el('wide-pin'), r = pin.getBoundingClientRect();
    const style = getComputedStyle(pin);
    const controls = [...query('.orbit-controls').children, pin].filter(b => b.offsetWidth);
    const reachable = controls.every(b => {
      const rect = b.getBoundingClientRect();
      const hit = document.elementFromPoint(rect.x + rect.width / 2, rect.y + rect.height / 2);
      return rect.width >= 24 && rect.height >= 24 && b.contains(hit);
    });
    return {
      wide: el('workspace').hasAttribute('data-viewer-wide'), active: document.activeElement.id,
      viewport: innerWidth, width: el('molecule').clientWidth, backdrop: query('.scene').dataset.backdrop,
      pinned: pin.ariaPressed === 'true', visible: getComputedStyle(el('panel-scroll')).opacity === '1',
      focus: pin.matches(':focus-visible'), label: pin.lastElementChild.textContent,
      ring: pin.matches(':focus-visible') && parseFloat(style.outlineWidth) >= 2 &&
        style.outlineStyle !== 'none' && style.outlineColor !== style.backgroundColor,
      x: Math.round(r.x + r.width / 2), y: Math.round(r.y + r.height / 2), reachable,
    };
  };
  return {initial, x: Math.round(zoom.x + zoom.width / 2), y: Math.round(zoom.y + zoom.height / 2)};
}

// Project the drawn pixels into CSS coordinates. Counting only the canvas
// edge misses content hidden by a floating key, a window or the navigation.
async function sweep(orthographic, pinned) {
  const query = selector => document.querySelector(selector);
  const canvas = query('#molecule canvas'), viewer = canvas._3dmol_viewer;
  const frame = () => new Promise(resolve => requestAnimationFrame(resolve));
  const change = (name, value) => {
    const field = query('#view-controls [data-view=' + name + ']');
    field.value = value;
    field.dispatchEvent(new Event('input', {bubbles: true}));
  };
  if (orthographic) {
    change('color', 'element');
    change('projection', 'orthographic');
  }
  for (let i = 0; i < 4; i++) await frame();
  const pose = viewer.getView().slice(), image = document.createElement('canvas');
  const w = image.width = Math.min(innerWidth, 540);
  const h = image.height = Math.round(w * innerHeight / innerWidth);
  const ctx = image.getContext('2d', {willReadFrequently: true});
  const blockers = ['.masthead', '.hud-footer', '.rail', '#window-stack', '.scene-title', '.orbit-controls',
    '.axis', '#viewer-hint', '.sv-key', '.sv-scale', pinned ? '#workspace-panel' : '#wide-pin'];
  const visible = blockers.map(name => [name, query(name).getBoundingClientRect()])
    .filter(([, r]) => r.width && r.height);
  for (const [i, [name, a]] of visible.entries()) {
    if (a.left < -1 || a.top < -1 || a.right > innerWidth + 1 || a.bottom > innerHeight + 1) {
      return {offscreen: name};
    }
    for (const [other, b] of visible.slice(i + 1)) {
      if (Math.min(a.right, b.right) - Math.max(a.left, b.left) > 1 &&
          Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top) > 1) return {overlap: [name, other]};
    }
  }
  const panel = query('#panel-scroll');
  if (panel.scrollWidth > panel.clientWidth + 1) return {scroll: panel.scrollWidth - panel.clientWidth};
  const counts = [];
  for (let i = 0; i < 6; i++) {
    if (i) viewer.rotate(38, i % 3 === 2 ? 'y' : 'x');
    await frame();
    viewer.render();
    const rect = canvas.getBoundingClientRect();
    const regions = blockers.map(name => [name, query(name).getBoundingClientRect()]);
    ctx.clearRect(0, 0, w, h);
    ctx.drawImage(canvas, 0, 0, w, h);
    const data = ctx.getImageData(0, 0, w, h).data;
    let pixels = 0;
    for (let j = 0; j < data.length; j += 4) {
      if (data[j + 3] < 80) continue;
      const x = rect.x + (j / 4 % w + .5) * rect.width / w;
      const y = rect.y + (Math.floor(j / 4 / w) + .5) * rect.height / h;
      if (x < 0 || x >= innerWidth || y < 0 || y >= innerHeight) return {cropped: [i, x, y]};
      for (const [name, b] of regions) {
        if (x > b.left && x < b.right && y > b.top && y < b.bottom) return {hidden: [i, name, x, y]};
      }
      pixels++;
    }
    counts.push(pixels);
  }
  viewer.setView(pose);
  await frame();
  return {counts, key: !!query('.sv-key').offsetWidth, scale: !!query('.sv-scale').offsetWidth};
}

function probePointer() {
  const canvas = document.querySelector('#molecule canvas');
  const viewer = canvas._3dmol_viewer;
  const rect = canvas.getBoundingClientRect();
  window.sampleHits = [];
  viewer.setClickable({}, true, p => window.sampleHits.push(p.index));
  viewer.render();
  const points = viewer.modelToScreen(viewer.selectedAtoms({}));
  const samples = new Map();
  for (const {x, y} of points) {
    const a = Math.round(x), b = Math.round(y);
    if (document.elementFromPoint(a, b) !== canvas) continue;
    // Use the real canvas bounds independently of the renderer's event conversion.
    const targets = viewer.targetedObjects(2 * (a - rect.left) / rect.width - 1,
      1 - 2 * (b - rect.top) / rect.height, viewer.clickables);
    const index = targets[0]?.clickable.index;
    if (Number.isInteger(index)) samples.set(index, [a, b, index]);
  }
  const list = [...samples.values()].sort((a, b) => a[0] - b[0]);
  return [list[0], list[Math.floor(list.length / 2)], list.at(-1)];
}

await withTestPage(binary, async ({version, viewport, navigate, evaluate, move, click, key}) => {
  // Width, height, French with light chrome, touch emulation.
  const cases = [[1366, 820], [1038, 962, true], [710, 360], [320, 640, true],
    [480, 320, true], [320, 480, true], [540, 620, true], [664, 694, true]];
  if (!version.startsWith('Firefox/')) cases.push([568, 320, true, true], [390, 844, true, true], [540, 330, false, true]);
  console.log(version);
  for (const [w, h, fr = false, touch = false] of cases) {
    const context = [w, h, fr ? 'fr' : 'en', touch ? 'touch' : 'mouse'].join(' ');
    const state = () => evaluate('pageViewState()');
    await viewport(w, h, touch);
    await navigate(origin + '/?wide=' + w + 'x' + h + '#viewer');
    const {initial, x, y} = await evaluate('(' + setup + ')(' + fr + ')');
    assert.ok(initial > 50, context + ' starts with a usable drawing');
    // Page view can put the pin under a stationary zoom pointer. This
    // should never opt the user into a preview that hides the drawing.
    if (!touch) await move(x, y);
    await evaluate('zoomToPage()');
    const first = await state();
    const message = data => context + ' ' + JSON.stringify(data);
    assert.ok(first.wide && first.width === w && first.active === 'stage' &&
      !first.visible && !first.pinned && first.reachable, message(first));
    assert.equal(first.label, fr ? 'Épingler' : 'Pin window');
    if (!touch) {
      await move(first.x, first.y);
      assert.ok((await state()).visible, 'Hover should preview the panel ' + context);
      await move(Math.floor(w / 2), Math.floor(h / 2));
      assert.ok(!(await state()).visible, 'Leaving should end the preview ' + context);
    }
    for (const [ortho, pinned] of [[false, false], [false, true], [true, true], [true, false]]) {
      const before = await state();
      if (before.pinned !== pinned) await click(before.x, before.y);
      const current = await state(); // Keep the pointer still after unpinning.
      assert.ok(current.reachable && current.visible === pinned && current.pinned === pinned, message(current));
      const drawn = await evaluate('(' + sweep + ')(' + ortho + ',' + pinned + ')');
      assert.ok(drawn?.counts?.every(v => v > 100), message({ortho, pinned, drawn}));
      if (ortho && w > 520) assert.ok(drawn.key && drawn.scale, message(drawn));
      const picks = await evaluate('(' + probePointer + ')()');
      assert.ok(picks.every(Boolean), message({ortho, pinned, picks}));
      assert.equal(new Set(picks.map(p => p[2])).size, 3, 'Hit three distinct targets');
      for (const [x, y] of picks) await click(x, y);
      assert.deepEqual(await evaluate('sampleHits'), picks.map(p => p[2]), message({ortho, pinned, picks}));
    }
    if (!touch) {
      await evaluate('document.getElementById("tab-viewer").focus()');
      for (const pinned of [true, false]) {
        await key('Tab');
        const focused = await state();
        assert.ok(focused.focus && focused.active === 'wide-pin' && focused.visible, message(focused));
        await key('Enter');
        const changed = await state();
        assert.ok(changed.pinned === pinned && changed.ring, message(changed));
        await key('Tab', true);
        const away = await state();
        assert.ok(away.active === 'tab-viewer' && away.visible === pinned, message(away));
      }
    }
    await key('Escape');
    const last = await state();
    assert.ok(!last.wide && !last.pinned && last.width === initial, message({initial, last}));
    if (touch) {
      const result = await evaluate(`(() => {
        const el=id=>document.getElementById(id), v=document.querySelector('#molecule canvas')._3dmol_viewer;
        const scale=()=>el('molecule').clientHeight*v.camera.projectionMatrix.elements[5]/
          (v.camera.ortho?1:v.getPerceivedDistance());
        el('reset').click();
        for (let i=0;i<9;i++) el('zoom-in').click();
        const detail=el('workspace').hasAttribute('data-viewer-detail'), before=scale();
        el('zoom-in').click();
        return {detail,ratio:scale()/before};
      })()`);
      assert.ok(result.detail && Math.abs(result.ratio-1.17)<.001,message(result));
      await key('Escape');
      assert.ok(!(await state()).wide, 'Escape from touch detail '+context);
    }
    console.log(context, '24 unobstructed frames and 12 hits');
  }
});
