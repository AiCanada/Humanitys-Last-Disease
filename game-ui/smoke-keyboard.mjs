// Native Tab and Shift+Tab in Chrome, Edge and Firefox. This only walks
// controls on the synthetic fixture. Reference links are never opened.
import assert from 'node:assert/strict';
import {withTestPage} from './smoke-page.mjs';

const [binary, port] = process.argv.slice(2);
assert.ok(binary && /^\d{1,5}$/.test(port));
const origin = 'http://127.0.0.1:' + port;
assert.equal((await (await fetch(origin + '/ui-check', {redirect: 'error'})).json()).fixture, 'two-sample-panels');

async function inspect() {
  await new Promise(resolve => requestAnimationFrame(resolve));
  const e = document.activeElement;
  let top = 0, left = 0, bottom = innerHeight, right = innerWidth;
  for (let parent = e.parentElement; parent; parent = parent.parentElement) {
    const r = parent.getBoundingClientRect(), style = getComputedStyle(parent);
    if (style.overflowY !== 'visible') {
      top = Math.max(top, r.top);
      bottom = Math.min(bottom, r.bottom);
    }
    if (style.overflowX !== 'visible') {
      left = Math.max(left, r.left);
      right = Math.min(right, r.right);
    }
  }
  const r = e.getBoundingClientRect();
  const hit = document.elementFromPoint(r.x + r.width / 2, r.y + r.height / 2);
  const ring = getComputedStyle(e);
  return {
    name: e.id || e.dataset.style || e.localName,
    control: e.matches('button, input, select, textarea, summary, a[href]'),
    box: e.matches('#longevity-list [type="checkbox"]'),
    drawing: e.matches('.se-drawing'),
    focus: document.hasFocus() && e.matches(':focus-visible') && ring.outlineStyle !== 'none',
    outline: parseFloat(ring.outlineWidth),
    clear: r.height > 4 && r.width > 4 && r.top >= top - 1 && r.bottom <= bottom + 1 &&
      r.left >= left - 1 && r.right <= right + 1 && e.contains(hit),
    rect: [r.x, r.y, r.width, r.height], clip: [left, top, right, bottom],
  };
}

await withTestPage(binary, async ({version, viewport, navigate, evaluate, key}) => {
  const run = code => evaluate('(() => { const el = id => document.getElementById(id); ' + code + ' })()');
  const step = async (name, value = 'Tab', reverse = false) => {
    await key(value, reverse);
    const info = await evaluate('(' + inspect + ')()');
    const reason = value + ' ' + JSON.stringify(info);
    assert.ok(info.focus, reason);
    if (info.control) assert.ok(info.clear, reason);
    if (name) assert.equal(info.name, name, reason);
    return info;
  };
  for (const [w, h, lang] of [[1366, 820, 'en'], [320, 640, 'fr-CA']]) {
    await viewport(w, h);
    await navigate(origin + '/?keyboard=' + w + '#longevity');
    await evaluate('window.gameLocale.select("' + lang + '")');
    await evaluate('document.fonts.ready.then(() => new Promise(r => setTimeout(r, 400)))');
    assert.equal(await run('return el("tab-longevity").ariaSelected'), 'true');
    assert.equal(await run('return el("longevity-list").children.length'), 100);
    await run('el("longevity-select").focus()');
    await step('longevity-skip');
    assert.equal(await run('return document.activeElement.textContent'),
      lang === 'en' ? 'Skip reference list' : 'Passer la liste de références');
    await step('longevity-return', 'Enter');
    assert.equal(await run('return document.activeElement.textContent'),
      lang === 'en' ? 'Back to reference search' : 'Retour à la recherche de références');
    await step('longevity-search', 'Enter');
    assert.equal(await run('return location.hash'), '#longevity');
    assert.equal(await run('return document.querySelectorAll("#longevity-list :checked").length'), 0);

    // Firefox used to stop with less than one pixel of a checkbox visible
    // when moving backwards in a nested list at 320 CSS pixels.
    await run('el("longevity-return").focus()');
    let boxes = 0;
    for (let n = 0; n < 320; n++) {
      const info = await step(null, 'Tab', true);
      if (info.box) boxes++;
      if (info.name === 'longevity-skip') break;
    }
    assert.equal(boxes, 100);
    assert.equal(await run('return document.activeElement.id'), 'longevity-skip');
    assert.equal(await run('const field = el("longevity-search"); field.value = "no-such-reference-123"; ' +
      'field.dispatchEvent(new Event("input")); return el("longevity-skip").hidden && el("longevity-return").hidden'), true);
    await run('el("tab-viewer").click()');
    await evaluate('new Promise(r => setTimeout(r, 360))');
    assert.equal(await run('return el("stage").tabIndex'), 0);
    await run('el("viewer-edit-structure").click()');
    assert.equal(await evaluate(`(async () => {
      for (let i = 0; i < 80; i++) {
        if (document.getElementById("workspace").dataset.draft === "editing") return true;
        await new Promise(r => setTimeout(r, 50));
      }
      return false;
    })()`), true);
    await run('for (const d of document.querySelectorAll("#structure-editor details")) d.open = true');
    await evaluate('new Promise(r => setTimeout(r, 360))');
    assert.equal(await run('return el("stage").tabIndex'), -1);
    await run('el("ai-toggle").focus()');
    let drawing = await step(null, 'Tab', true);
    assert.ok(drawing.drawing && drawing.outline >= 2);
    await step('scene-fullscreen', 'Tab', true);
    drawing = await step(null);
    assert.ok(drawing.drawing && drawing.outline >= 2);
    let controls = 0;
    for (let n = 0; n < 160; n++) {
      const info = await step(null, 'Tab', true);
      if (info.control) controls++;
      if (info.name === 'structure-mode') break;
    }
    assert.equal(await run('return document.activeElement.id'), 'structure-mode');
    assert.ok(controls >= 60);
    console.log(version, lang, w + 'px, 100 references, both skip actions and', controls, 'editor controls.');
  }
});
