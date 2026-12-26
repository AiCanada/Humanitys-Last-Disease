// Exercise the actual workspace at narrow window, tablet, phone and desktop
// breakpoints. Dimensions are CSS pixels. Portrait and landscape use touch.
import assert from 'node:assert/strict';

const sizes = [
  // Fold6 at 420 dpi, cover and inner displays in both orientations.
  [369, 905, true], [905, 369, true], [707, 823, true], [823, 707, true],
  [320, 568, true], [320, 870, true], [375, 667, true], [390, 844, true], [430, 932, true],
  [560, 320, true], [568, 320, true], [667, 375, true], [740, 360, true], [768, 1024, true],
  [790, 414, true], [791, 414, true], [844, 390, true],
  [320, 640, false], [390, 844, false],
  [500, 820, false], [820, 768, false], [1024, 720, false],
  [1130, 740, false], [1131, 740, false], [1240, 840, false],
  [1280, 800, false], [1366, 820, false], [1920, 1080, false],
];

export async function layoutChecks({call, load, url, selectWindow}) {
  const failures = [];
  let views = 0;
  let keyboardChecks = 0;
  for (const [width, height, mobile] of sizes) {
    await call('Emulation.setDeviceMetricsOverride', {width, height, mobile, deviceScaleFactor: 1});
    await call('Emulation.setTouchEmulationEnabled', {enabled: mobile});
    const size = width + 'x' + height;
    for (const language of ['en', 'fr-CA']) {
      await load('about:blank');
      await load(url.href);
      const {result} = await call('Runtime.evaluate', {
        expression: `(${inspectTabs})(${selectWindow}, '${language}')`,
        returnByValue: true, awaitPromise: true,
      }, 45000);
      assert.equal(result.value.tabs, 11, 'Workspace tab count at ' + size);
      views += result.value.tabs;
      for (const issue of result.value.issues) failures.push(size + ' ' + language + ' ' + issue);
      if (language === 'en' && [390, 568, 768, 820, 1366, 1920].includes(width)) {
        await keyboardNavigation(call, size);
        keyboardChecks++;
      }
    }
  }
  if (failures.length) {
    console.error(`Checked ${views} panel views at ${sizes.length} sizes and ${keyboardChecks} keyboard layouts`);
  }
  assert.deepEqual(failures, [], 'Workspace layout and control labels');
  console.log(`${views} panel views and expand/restore cycles passed at ${sizes.length} sizes in English and French`);
  console.log(`Keyboard focus, tab order and wraparound passed at ${keyboardChecks} sizes`);
}

async function keyboardNavigation(call, size) {
  const evaluate = async expression => (await call('Runtime.evaluate', {expression, returnByValue: true})).result.value;
  const tabs = await evaluate(`(() => {
    const tabs = [...document.querySelectorAll('[role=tab][id^=tab-]')];
    tabs.find(tab => tab.ariaSelected === 'true').focus();
    return tabs.map(tab => tab.id);
  })()`);
  const press = async (key, code, expected) => {
    for (const type of ['rawKeyDown', 'keyUp']) {
      await call('Input.dispatchKeyEvent', {type, key, code: key, windowsVirtualKeyCode: code});
    }
    const active = await evaluate(`[document.activeElement.id,
      document.querySelector('[role=tab][id^=tab-][aria-selected=true]')?.id]`);
    assert.deepEqual(active, [expected, expected], `${size} keyboard focus after ${key}`);
  };
  await press('Home', 36, tabs[0]);
  for (const id of tabs.slice(1)) await press('ArrowDown', 40, id);
  await press('ArrowDown', 40, tabs[0]);
  await press('ArrowUp', 38, tabs.at(-1));
  await press('Home', 36, tabs[0]);
  await press('End', 35, tabs.at(-1));
}

async function inspectTabs(selectWindow, language) {
  const el = id => document.getElementById(id);
  const panels = el('panel-scroll');
  const frame = () => new Promise(done => requestAnimationFrame(done));
  const wait = async predicate => {
    const start=performance.now();
    for (let i = 0; i < 200; ++i) {
      if (predicate()) return;
      await frame();
    }
    const state = {size:[innerWidth,innerHeight], language, elapsed:Math.round(performance.now()-start),
      records:!!window.gameRecords?.selectedId(),settings:el('save-models')?.disabled,
      reads:[...document.querySelectorAll('[data-read]')].map(e=>[e.dataset.read,e.dataset.state])};
    throw Error('Layout not ready: ' + predicate + ' ' + JSON.stringify(state));
  };
  await wait(() => window.gameRecords?.selectedId() && !el('save-models').disabled);
  document.querySelector('[data-language="' + language + '"]').click();
  await wait(() => document.documentElement.lang === language);
  if (document.documentElement.classList.contains('classic') !== (language === 'fr-CA')) el('theme-switch').click();
  await document.fonts.ready;
  const issues = new Set();
  const tabs = document.querySelectorAll('[role=tab][id^=tab-]');
  const scene = document.querySelector('.scene');
  const rail = el('workspace');
  const navigation = document.querySelector('.rail');
  const clearRail = () => navigation.getBoundingClientRect().right <=
    el('workspace-panel').getBoundingClientRect().left + 1;
  function checkGallery() {
    const names = document.querySelectorAll('#view-controls .sv-gallery button > span');
    if (names.length !== 16) issues.add('incomplete view gallery');
    for (const caption of names) {
      // overflow-wrap can leave a single trailing letter on an extra
      // line without changing scrollWidth. Measure the word fragments.
      const label = caption.firstChild;
      const range = document.createRange();
      for (const match of label.textContent.matchAll(/[\p{L}\d]+/gu)) {
        range.setStart(label, match.index);
        range.setEnd(label, match.index + match[0].length);
        if (range.getClientRects().length !== 1) issues.add('broken gallery label ' + match[0]);
      }
    }
  }
  const visible = item => item.checkVisibility({visibilityProperty: true});
  const inside = item => {
    const box = item.getBoundingClientRect();
    return box.width && box.height && box.top >= -1 && box.bottom <= innerHeight + 1 &&
      box.left >= -1 && box.right <= innerWidth + 1;
  };
  for (const tab of tabs) {
    selectWindow(tab);
    const id = tab.getAttribute('aria-controls');
    await wait(() => tab.ariaSelected === 'true' && el(id).checkVisibility());
    if (id === 'pdf') {
      await wait(() => !el('project-review').disabled);
      // Missing controls are failures. Record each one so an incomplete
      // page cannot prevent checking every other tab, language and size.
      for (const name of ['handoff-project', 'wet-lab-handoff', 'handoff-coding-host',
        'handoff-coding-excluded-sites', 'handoff-coding-preflight',
        'handoff-coding-preflight-result', 'handoff-create']) {
        const control = el(name);
        if (!control) issues.add('missing required control #' + name);
        else if (name === 'handoff-project') control.open = true;
        else if (name !== 'handoff-coding-preflight-result' && !visible(control))
          issues.add('hidden required control #' + name);
      }
    }
    await frame();
    await frame();
    const bounds = panels.getBoundingClientRect();
    if (id === 'viewer') checkGallery();
    if (id === 'pdf') {
      for (const item of panels.querySelectorAll('#handoff-project, #wet-lab-handoff, #handoff-summary, ' +
          '#handoff-coding-host, #handoff-coding-excluded-sites, #handoff-coding-preflight, ' +
          '#handoff-coding-preflight-result, #handoff-create')) {
        if (visible(item) && item.scrollWidth > item.clientWidth + 2)
          issues.add('wet lab handoff overflow #' + item.id);
      }
    }
    for (const selector of ['.masthead', '.hud-footer', '#workspace-panel', '#panel-fullscreen', '#close-panel']) {
      const item = document.querySelector(selector);
      if (!visible(item) || !inside(item)) issues.add(id + ' off-screen ' + selector);
    }
    const connection = el('phone-connection');
    if (connection) {
      if (!visible(connection) || !inside(connection)) issues.add(id + ' off-screen connection button');
      const button = connection.getBoundingClientRect();
      for (const item of document.querySelectorAll('.masthead button, .masthead .brand, .workspace-title')) {
        if (!visible(item)) continue;
        const rect = item.getBoundingClientRect();
        if (Math.min(button.right, rect.right) > Math.max(button.left, rect.left) + 1 &&
            Math.min(button.bottom, rect.bottom) > Math.max(button.top, rect.top) + 1)
          issues.add(id + ' connection button overlaps ' + (item.id || item.className));
      }
    }
    if (!panels.clientWidth || !panels.clientHeight || panels.scrollWidth > panels.clientWidth + 2)
      issues.add(id + ' panel overflow');
    const orientation = document.querySelector('.axis');
    const reticle = el('reticle');
    const hint = el('viewer-hint');
    if (visible(scene) && visible(hint)) {
      const text = hint.getBoundingClientRect();
      const stage = el('stage').getBoundingClientRect();
      if (text.top < stage.bottom - 1) issues.add(id + ' instructions cover the viewer');
      const buttons = Array.from(scene.querySelectorAll('.orbit-controls button')).filter(visible)
        .map(button => button.getBoundingClientRect());
      if (buttons.some(button => button.width < 24 || button.height < 24))
        issues.add(id + ' small orbit control');
      if (innerWidth <= 390 && buttons.some(button => Math.abs(button.top - buttons[0].top) > 1))
        issues.add(id + ' orbit controls wrap above the viewer');
    }
    if (matchMedia('(pointer: coarse)').matches && visible(scene) && visible(orientation) && visible(reticle)) {
      const axis = orientation.getBoundingClientRect();
      const ring = reticle.getBoundingClientRect();
      const square = document.querySelector('.render-square').getBoundingClientRect();
      const stage = el('stage').getBoundingClientRect();
      const x = ring.left + ring.width / 2, y = ring.top + ring.height / 2;
      const dx = Math.max(axis.left - x, x - axis.right, 0);
      const dy = Math.max(axis.top - y, y - axis.bottom, 0);
      if (!inside(orientation) || axis.left < stage.left - 1 || axis.top < stage.top - 1 ||
          axis.right > stage.right + 1 || axis.bottom > stage.bottom + 1 ||
          Math.hypot(dx, dy) < window.previewArt.reticleRadius(ring.width, ring.height) * 1.045 - 1)
        issues.add(id + ' orientation overlaps reticle or leaves stage');
      if (Math.abs(square.left + square.width / 2 - x) > 1 || Math.abs(square.top + square.height / 2 - y) > 1 ||
          Math.abs(square.width - Math.min(ring.width, ring.height)) > 1 || Math.abs(square.height - square.width) > 1)
        issues.add(id + ' reticle and molecule no longer share a centered square');
    }
    for (const item of panels.querySelectorAll('button,input:not([type=hidden]),select,textarea,summary,a[href]')) {
      if (!item.checkVisibility({visibilityProperty: true})) continue;
      const name = id + ' / ' + (item.id || item.name || item.localName);
      const rect = item.getBoundingClientRect();
      if (rect.left < bounds.left - 2 || rect.right > bounds.right + 2) {
        const scroller = item.closest('.project-priority-scroll');
        if (!scroller || !['auto', 'scroll'].includes(getComputedStyle(scroller).overflowX)) {
          issues.add(name + ' outside panel');
        } else {
          // A wide, editable data table can scroll inside the panel. Check that
          // its viewport is bounded and each control can actually scroll into view.
          const viewport = scroller.getBoundingClientRect();
          const left = viewport.left + scroller.clientLeft;
          const right = left + scroller.clientWidth;
          if (viewport.left < bounds.left - 2 || viewport.right > bounds.right + 2) {
            issues.add(name + ' overflowing priority table viewport');
          } else {
            const previous = scroller.scrollLeft;
            scroller.scrollLeft += rect.left - left;
            const reached = item.getBoundingClientRect();
            if (reached.left < left - 2 || reached.right > right + 2) issues.add(name + ' unreachable in priority table');
            scroller.scrollLeft = previous;
          }
        }
      }
      if (item.matches('button,summary') && item.clientWidth &&
          (item.scrollWidth > item.clientWidth + 2 || item.scrollHeight > item.clientHeight + 3))
        issues.add(name + ' clipped');
      const caption = item.matches('button,summary,a') && item.textContent.trim();
      if (!caption && !item.labels?.length && !item.title && !item.ariaLabel && !item.getAttribute('aria-labelledby'))
        issues.add(name + ' missing label');
    }
    const ids = new Set();
    for (const item of document.querySelectorAll('[id]')) {
      if (ids.has(item.id)) issues.add('duplicate ID ' + item.id);
      ids.add(item.id);
    }
    for (const attribute of ['aria-controls', 'aria-labelledby', 'aria-describedby']) {
      for (const item of document.querySelectorAll('[' + attribute + ']')) {
        for (const key of item.getAttribute(attribute).split(/\s+/)) {
          if (key && !ids.has(key)) issues.add(attribute + ' missing ' + key);
        }
      }
    }
    const size = visible(el('maximize-panel')) ? el('maximize-panel') : el('expand-panel');
    if (!visible(size) || !inside(size)) {
      issues.add(id + ' missing size control');
      continue;
    }
    const previous = rail.dataset.rail;
    size.click();
    if (!clearRail()) issues.add(id + ' covered navigation on expansion');
    await frame();
    if (id === 'viewer') checkGallery();
    if (!inside(size) || !inside(panels) || size.ariaPressed !== 'true' || rail.dataset.rail !== 'compact' ||
        visible(scene) || panels.scrollWidth > panels.clientWidth + 2) issues.add(id + ' expand panel');
    size.click();
    await frame();
    if (!inside(size) || size.ariaPressed !== 'false' || rail.dataset.rail !== previous || !visible(scene) ||
        Math.abs(panels.getBoundingClientRect().width - bounds.width) > 2) issues.add(id + ' restore panel');
    if (id === 'pdf') {
      el('project-review').click();
      await frame();
      const preview = el('project-preview');
      if (preview.hidden || preview.scrollWidth > preview.clientWidth + 2 || panels.scrollWidth > panels.clientWidth + 2)
        issues.add(id + ' project document preview overflow');
      el('project-review').click();
    }
  }
  // Page view raises both the panel and the navigation above the drawing.
  // At phone widths the full rail deliberately opens over the sheet.
  // Test hit targets immediately, before a width transition can finish.
  selectWindow(el('tab-viewer'));
  await wait(() => el('tab-viewer').ariaSelected === 'true');
  const toggle = el('rail-toggle');
  if (visible(toggle)) {
    const size = visible(el('maximize-panel')) ? el('maximize-panel') : el('expand-panel');
    const pageView = rail.hasAttribute('data-viewer-wide');
    const full = toggle.ariaExpanded === 'true';
    if (!pageView) el('scene-page').click();
    if (!full) toggle.click();
    await Promise.all(navigation.getAnimations().map(animation => animation.finished.catch(() => {})));
    size.click();
    const checkRail = (expanded, phase) => {
      if (toggle.ariaExpanded !== String(expanded) || (!expanded && !clearRail()))
        issues.add('navigation width during ' + phase);
      navigation.scrollTop = 0;
      for (const control of [toggle, el('tab-home')]) {
        const rect = control.getBoundingClientRect();
        for (const x of [0.25, 0.75]) {
          if (!control.contains(document.elementFromPoint(rect.left + rect.width * x, rect.y + rect.height / 2)))
            issues.add(control.id + ' unreachable during ' + phase);
        }
      }
    };
    checkRail(false, 'page expansion');
    toggle.click();
    checkRail(true, 'navigation expansion');
    toggle.click();
    checkRail(false, 'navigation collapse');
    size.click();
    if (!full) toggle.click();
    if (!pageView) el('scene-page').click();
  }
  return {tabs: tabs.length, issues: [...issues]};
}
