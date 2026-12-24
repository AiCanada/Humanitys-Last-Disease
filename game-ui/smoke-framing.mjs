// Camera regression on the synthetic cage in smoke-workflows.py. Compare
// coverage and scale rather than matching GPU- and font-specific bitmaps.
import assert from 'node:assert/strict';
import {withTestPage} from './smoke-page.mjs';

const [binary, port] = process.argv.slice(2);
assert.ok(binary && /^\d{1,5}$/.test(port));
const origin = 'http://127.0.0.1:' + port;
const fixture = await (await fetch(origin + '/ui-check', {redirect: 'error'})).json();
assert.equal(fixture.fixture, 'two-sample-panels');

async function setup() {
  const el = id => document.getElementById(id);
  const controls = () => el('structure-editor') || el('view-controls');
  const control = selector => controls().querySelector(selector);
  const frame = () => new Promise(resolve => requestAnimationFrame(() => resolve()));
  async function until(predicate, label) {
    const start = performance.now();
    while (!predicate()) {
      if (performance.now() - start > 20000) throw Error('Waiting for ' + label);
      await frame();
    }
  }
  await until(() => !el('scene-edit-structure').disabled, 'the sample editor');
  el('tab-viewer').click();
  if (el('auto-spin').checked) el('auto-spin').click();
  el('reset').click();
  const source = el('molecule').querySelector('canvas');
  const viewer = source._3dmol_viewer;
  const size = 240;
  const crop = document.createElement('canvas');
  crop.width = crop.height = size;
  const ctx = crop.getContext('2d', {willReadFrequently: true});

  async function capture() {
    // Wait for layout, ResizeObserver and the resulting canvas redraw.
    await frame();
    await frame();
    await frame();
    if (source !== el('molecule').querySelector('canvas')) throw Error('Canvas replaced');
    viewer.render();
    ctx.clearRect(0, 0, size, size);
    ctx.drawImage(source, 0, 0, size, size);
    const rgba = ctx.getImageData(0, 0, size, size).data;
    let margin = size, pixels = 0;
    for (let i = 0; i < rgba.length; i += 4) {
      if (rgba[i + 3] < 64) continue;
      const x = i / 4 % size, y = Math.floor(i / 4 / size);
      margin = Math.min(margin, x, y, size - x - 1, size - y - 1);
      pixels++;
    }
    const width = source.clientWidth, height = source.clientHeight;
    const view = viewer.getView();
    // 3Dmol reports camera distance in view units for the vertical axis.
    const extent = viewer.getPerceivedDistance() * Math.min(1, width / height);
    return {width, height, pixels, margin, extent, pose: [...view.slice(0, 3), ...view.slice(4)]};
  }
  window.framing = async (action, value) => {
    if (action === 'open') {
      el('scene-edit-structure').click();
      await until(() => control('[data-action=fit]'), 'docked view controls');
    } else if (action === 'project' || action === 'color') {
      const field = control(action === 'project' ? '[data-view=projection]' : '[data-view=color]');
      field.value = value;
      field.dispatchEvent(new Event('input', {bubbles: true}));
    } else if (action === 'style') {
      const choice = control('[data-style=' + value + ']');
      choice.click();
      await until(() => !control('.sv-status').textContent.includes('Building'), value);
      if (choice.getAttribute('aria-pressed') !== 'true') throw Error('Style inactive ' + value);
    } else if (action === 'camera') {
      control('[data-camera=' + value + ']').click();
    } else if (action === 'bookmark' || action === 'forget') {
      const button = control('[data-' + action + '=' + value + ']');
      for (let p = button.parentElement; p; p = p.parentElement) if (p.tagName === 'DETAILS') p.open = true;
      button.scrollIntoView({block:'center'});
      await frame();
      const r = button.getBoundingClientRect();
      if (!button.contains(document.elementFromPoint(r.x + r.width / 2, r.y + r.height / 2))) {
        throw Error('Cannot reach ' + action + ' ' + value + ' at ' + innerWidth + 'x' + innerHeight);
      }
      button.click();
      const stored = control('[data-bookmark=' + value + ']');
      if (action === 'forget') {
        if (document.activeElement !== stored || stored.querySelector('canvas') || !button.hidden) {
          throw Error('Bookmark failed to clear or to return keyboard focus');
        }
      } else {
        if (!stored.querySelector('canvas') || control('[data-forget=' + value + ']').hidden) {
          throw Error('Missing preview for ' + value);
        }
      }
    } else if (action === 'fit' || action === 'focus') {
      control('[data-action=' + action + ']').click();
    } else if (action === 'zoom') {
      for (let i = 0; i < value; i++) el('zoom-in').click();
    }
    return capture();
  };
  return true;
}

// The canvas, pointer layer and screen-space handles must share an origin,
// including when a narrow touch layout reserves space for the compass.
async function inspectDock() {
  const q = selector => document.querySelector(selector);
  const box = selector => q(selector).getBoundingClientRect();
  const stage = box('#stage');
  const faults = [];
  const describe = rect => [rect.x, rect.y, rect.width, rect.height].map(Math.round);
  const check = (test, label, ...boxes) => {
    if (!test) faults.push([label, ...boxes.map(describe)]);
  };
  check(stage.width > 32 && stage.height > 32 && stage.x >= -1 && stage.y >= -1 &&
    stage.right <= innerWidth + 1 && stage.bottom <= innerHeight + 1, 'Stage offscreen', stage);
  for (const selector of ['#molecule', '#molecule canvas', '.se-overlay.se-drawing']) {
    const rect = box(selector);
    check(['left', 'top', 'width', 'height'].every(k => Math.abs(rect[k] - stage[k]) < 1),
      'Misaligned ' + selector, rect, stage);
  }
  function separate(first, second) {
    const a = box(first), b = box(second);
    if (a.width <= 1 || a.height <= 1 || b.width <= 1 || b.height <= 1) return;
    check(a.right <= b.left + 1 || b.right <= a.left + 1 || a.bottom <= b.top + 1 || b.bottom <= a.top + 1,
      first + ' overlaps ' + second, a, b);
  }
  separate('.se-readout', '.scene-title');
  separate('.se-readout', '.orbit-controls');
  separate('.se-readout', '.axis');
  // The compass can keep its old backing size when a dock changes
  // around a stationary camera. Check the drawing as well as the buttons.
  const compass = q('#axes'), density = Math.min(2, devicePixelRatio);
  check(compass.width === Math.round(compass.clientWidth * density) &&
    compass.height === Math.round(compass.clientHeight * density),
    'Stale compass ' + compass.width + 'x' + compass.height, box('#axes'));
  // A visible letter is insufficient when an overlay or an adjacent
  // button can intercept a tap near the edge of its square hit area.
  for (const letter of ['X', 'Y', 'Z']) {
    const button = q('.axis [data-view-axis=' + letter + ']');
    const rect = button.getBoundingClientRect();
    check(!button.disabled && rect.width >= 24 && rect.height >= 24, 'Small or disabled ' + letter, rect);
    for (const x of [rect.left + 1, rect.left + rect.width / 2, rect.right - 1]) {
      for (const y of [rect.top + 1, rect.top + rect.height / 2, rect.bottom - 1]) {
        const hit = document.elementFromPoint(x, y);
        check(button.contains(hit), 'Unreachable ' + letter + ' over ' + (hit?.id || hit?.tagName), rect);
      }
    }
  }
  separate('.sv-keybox', '.orbit-controls');
  separate('.sv-keybox', '.se-readout');
  separate('.sv-keybox', '.scene-title');
  separate('.sv-key', '.sv-scale');
  const keyBox = box('.sv-keybox'), ruler = box('.sv-scale');
  check(keyBox.width && ruler.width && box('.sv-key').width, 'Missing compact key or scale', keyBox);
  check(keyBox.left >= stage.left-1 && keyBox.right <= stage.right+1 && keyBox.top>=0 &&
    keyBox.bottom<=stage.bottom+1, 'Key or scale outside viewer', keyBox, stage);
  const labels = Array.from(q('.sv-key').querySelectorAll(':scope > span:not([hidden])'));
  const more = q('.sv-key .sv-more');
  const count = q('#structure-editor .sv-legend').children.length;
  check(labels.length>0 && labels.length+(more?.hidden ? 0 : Number(more?.textContent))===count,
    'Key should account for every entry', keyBox);
  for (const chip of labels) {
    const r=chip.getBoundingClientRect();
    check(r.left>=keyBox.left && r.right<=keyBox.right && r.top>=keyBox.top && r.bottom<=keyBox.bottom,
      'Clipped key label', r, keyBox);
  }
  const viewer=q('#molecule canvas')._3dmol_viewer;
  const [p0,...axes]=viewer.modelToScreen([{x:0,y:0,z:0},{x:1,y:0,z:0},{x:0,y:1,z:0},{x:0,y:0,z:1}]);
  const scale=q('.sv-scale');
  const length=parseFloat(scale.textContent)*Math.hypot(...axes.map(p=>p.x-p0.x));
  const rendered=parseFloat(getComputedStyle(scale,'::after').width);
  check(Number.isFinite(rendered) && Math.abs(length-rendered)<.1 && rendered<=ruler.width,
    'Visible orthographic scale does not match projection', ruler);
  if (stage.width > 521 && stage.height > 311) {
    const key = box('.sv-keybox');
    check(box('.sv-key').width && box('.sv-scale').width && key.left >= stage.left &&
      key.right <= stage.right && key.top >= stage.top && key.bottom <= stage.bottom,
      'Missing or clipped key or scale', key, stage);
  }
  separate('.se-inspect', '.scene-foot');
  separate('.se-inspect', '.axis');
  separate('#stage', '#structure-editor');
  const scroll = q('#structure-editor').closest('.panel-scroll') || q('#structure-editor');
  check(scroll.scrollWidth <= scroll.clientWidth + 2, 'Dock overflow ' + scroll.scrollWidth, scroll.getBoundingClientRect());
  for (const name of ['save', 'fit', 'close']) {
    const target = q('#structure-editor [data-action=' + name + ']');
    target.scrollIntoView({block: 'center', behavior: 'instant'});
    await new Promise(resolve => requestAnimationFrame(resolve));
    const rect = target.getBoundingClientRect();
    const over = document.elementFromPoint(rect.x + rect.width / 2, rect.y + rect.height / 2);
    check(rect.width >= 24 && rect.height >= 24 && target.contains(over), 'Unreachable ' + name, rect);
  }
  return faults;
}

// Test the actual pointer targets. Overlapping rays can look plausible while
// the wrong axis receives the event. Keep the next framing check independent.
function inspectHandles() {
  const find = selector => document.querySelector(selector);
  const gizmo = find('.se-gizmo'), stage = gizmo.getBoundingClientRect();
  const viewer = find('#molecule canvas')._3dmol_viewer, pose = viewer.getView();
  const obstacles = ['.se-readout', '.se-inspect', '.sv-keybox', '.axis', '.orbit-controls',
    '.scene-title', '.scene-foot'].map(key => [key, find(key)?.getBoundingClientRect()]);
  try {
    for (const axis of ['y', 'x']) for (let turn = 0; turn < 12; turn++) {
      for (let id = 0; id < 3; id++) {
        const group = gizmo.querySelector('g[data-axis="' + id + '"]');
        if (!group) return ['Missing handle', id, axis, turn];
        const r = group.querySelector('circle').getBoundingClientRect();
        const x = r.x + r.width / 2, y = r.y + r.height / 2;
        if (document.elementFromPoint(x, y)?.closest('[data-axis]') !== group) {
          return ['Wrong pointer target', id, axis, turn];
        }
        if (r.left < stage.left || r.right > stage.right || r.top < stage.top || r.bottom > stage.bottom) {
          return ['Clipped handle', id, axis, turn];
        }
        for (const [key, box] of obstacles) {
          if (box?.width && x + 9 > box.left && x - 9 < box.right && y + 9 > box.top && y - 9 < box.bottom) {
            return ['Label overlapped by ' + key, id, axis, turn];
          }
        }
      }
      viewer.rotate(30, axis);
    }
    return [];
  } finally {
    viewer.setView(pose);
  }
}

function sameView(before, after, step) {
  const detail = () => step + ' ' + JSON.stringify({before, after});
  assert.ok(after.pose.every((x, i) => Math.abs(x - before.pose[i]) < 1e-5), detail());
  assert.ok(Math.abs(after.extent / before.extent - 1) < .005, detail());
}

await withTestPage(binary, async ({version, evaluate, navigate, viewport, click}) => {
  await viewport(1038, 962);
  await navigate(origin + '/');
  assert.equal(await evaluate('(' + setup + ')()'), true);
  let count = 0;
  async function capture(action = '', value = '', whole = true) {
    const snap = await evaluate('framing(' + JSON.stringify(action) + ',' + JSON.stringify(value) + ')');
    const describe = action + ' ' + value + ' ' + JSON.stringify(snap);
    assert.ok(snap.width && snap.height && snap.pixels > 500, 'Missing geometry in ' + describe);
    if (whole) {
      assert.ok(snap.margin > 0, 'Cropped image in ' + describe);
      assert.ok(snap.margin < 68, 'Too small to inspect in ' + describe);
    }
    count++;
    return snap;
  }
  const styles = ['alternate', 'auto', 'ball', 'stick', 'line', 'space', 'surface', 'glass', 'mesh', 'cut', 'focus'];
  const original = await capture('camera', 'front');
  for (const style of styles) await capture('style', style);
  sameView(original, await capture('style', 'alternate'), 'Restoring Default');
  sameView(original, await capture('bookmark', 'A'), 'Store main camera');
  const docked = await capture('open');
  assert.ok(docked.height > docked.width && original.width === original.height);
  sameView(original, docked, 'Entering editor');
  await capture('camera', 'right');
  await capture('project', 'orthographic');
  sameView(original, await capture('bookmark', 'A'), 'Restore main camera in editor');
  assert.equal(await evaluate('document.querySelector("#structure-editor [data-view=projection]").value'), 'perspective');
  await capture('forget', 'A');
  for (const projection of ['perspective', 'orthographic']) {
    await capture('project', projection);
    for (const style of [...styles, 'difference']) {
      await capture('style', style);
      await capture('fit');
    }
    await capture('style', 'space');
    for (const camera of ['front', 'rear', 'left', 'right', 'top', 'bottom', 'iso']) {
      await capture('camera', camera);
    }
    await capture('style', 'alternate');
    const fit = await capture('fit');
    // A detail zoom intentionally extends outside the viewport.
    const zoomed = await capture('zoom', 4, false);
    assert.ok(zoomed.extent < fit.extent * .7 && zoomed.margin === 0);
    sameView(zoomed, await capture('bookmark', 'B', false), 'Store detail');
    sameView(zoomed, await capture('style', 'space', false), 'Manual zoom');
    await viewport(834, 1120);
    sameView(zoomed, await capture('', '', false), 'Resizing a close-up');
    const resized = await capture('fit');
    await viewport(1440, 900);
    sameView(resized, await capture(), 'Returning to a wide viewport');
    sameView(zoomed, await capture('bookmark', 'B', false), 'Return to zoomed detail after resizing');
    assert.equal(await evaluate('document.querySelector("#structure-editor [data-style=space]").getAttribute("aria-pressed")'), 'true');
    await capture('forget', 'B', false);
    await capture('fit');
    await viewport(1038, 962);
    await capture('camera', 'front');
    await capture('style', 'alternate');
    await capture('fit');
  }
  async function fullscreen(expand) {
    const point = await evaluate(`(() => {
      const box = document.getElementById("scene-fullscreen").getBoundingClientRect();
      return [Math.round(box.left + box.width / 2), Math.round(box.top + box.height / 2)];
    })()`);
    await click(...point);
    const expanded = await evaluate(`(async () => {
      for (let i = 0; i < 180; i++) {
        await new Promise(resolve => requestAnimationFrame(resolve));
        if (!!(document.fullscreenElement || document.querySelector('[data-viewer-expanded]')) === ${expand}) return true;
      }
      return false;
    })()`);
    assert.ok(expanded, 'Change fullscreen state');
  }
  async function checkLayout(label) {
    const faults = await evaluate('(' + inspectDock + ')()');
    assert.deepEqual(faults, [], label + ' ' + JSON.stringify(faults));
    const handles = await evaluate('(' + inspectHandles + ')()');
    assert.deepEqual(handles, [], label + ' ' + JSON.stringify(handles));
  }
  const initial = await capture('color', 'element');
  for (const expand of [true, false]) {
    await fullscreen(expand);
    sameView(initial, await capture(), 'Fullscreen ' + expand);
    await checkLayout('Desktop fullscreen ' + expand);
  }
  console.log(version, count, 'whole views and intentional close-ups verified across both projections, resize and fullscreen.');
  if (version.startsWith('Firefox/')) return; // No CDP touch emulation.
  const sizes = [[320, 640], [390, 844], [844, 390], [740, 360], [568, 320], [360, 740], [768, 1024], [960, 680],
    [369, 869], [707, 823], [823, 707], [869, 369], [480, 320], [540, 320]];
  for (const [w, h] of sizes) {
    await viewport(w, h, true);
    await navigate(origin + '/?size=' + w);
    assert.equal(await evaluate('(' + setup + ')()'), true);
    await capture('open');
    await capture('color', 'element');
    await capture('project', 'orthographic');
    // The sheet and rail animate separately.
    await evaluate('new Promise(r => setTimeout(r, 340))');
    await checkLayout(w + 'x' + h + ' touch');
    const fitted = await capture('fit');
    sameView(fitted, await capture('bookmark', 'C'), 'Store touch ' + w);
    for (const expand of [true, false]) {
      await fullscreen(expand);
      await evaluate('new Promise(r => setTimeout(r, 340))');
      sameView(fitted, await capture(), 'Touch ' + w + ' fullscreen ' + expand);
      await checkLayout(w + 'x' + h + ' touch fullscreen ' + expand);
      await capture('camera', 'left');
      sameView(fitted, await capture('bookmark', 'C'), 'Recall touch ' + w + ' fullscreen ' + expand);
    }
    await capture('forget', 'C');
  }
  console.log(version, sizes.length, 'touch sizes verified for alignment, legibility, control access and fullscreen.');
});
