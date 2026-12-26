// Run via check_layout.py --source --standalone. The real Android UI expects
// a specific loopback origin. Intercept every request before navigation so the
// disposable browser only receives test data and packaged assets.
import assert from 'node:assert/strict';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from '../../game-ui/smoke-browser.mjs';
import {checkEditTouch} from '../../game-ui/smoke-edit-touch.mjs';
import {checkMovieTransfer, listenForPng} from './check_downloads.mjs';
import {checkDeviceCopies, checkRestartedCopies} from './check_copies.mjs';
import {checkBackup, checkRestore} from './check_backup.mjs';
import {inventories} from './check_header.mjs';
import {touchCamera} from './check_camera.mjs';

const [, , browser, port] = process.argv;
assert.ok(browser && /^\d+$/.test(port) && +port > 1024 && +port < 65536);
const resources = 'http://127.0.0.1:' + port;
const origin = 'http://127.0.0.1:4184';
const legacy = process.argv.includes('--legacy-viewer');
const current = process.argv.includes('--current');
const cover = [369, 869]; // 968 × 2376 with a 95 px top inset at 420 dpi
const inner = [707, 823];
const sizes = [cover, inner, [823, 707], [869, 369]];
const tabs = ['home', 'disease', 'longevity', 'viewer', 'dynamics', 'edits', 'structures',
  'results', 'pdf', 'power', 'machines'];
const faults = [];
const assertClean = () => assert.deepEqual(faults, [], 'Unexpected browser or network errors');

async function intercept({params: {requestId, request}}, send, offline) {
  const reply = (value, headers = [], responseCode = 200) => {
    const data = Buffer.isBuffer(value) ? value : Buffer.from(JSON.stringify(value));
    if (!headers.length) headers.push({name: 'Content-Type', value: 'application/json'});
    send('Fetch.fulfillRequest', {requestId, responseCode, body: data.toString('base64'), responseHeaders: headers});
  };
  try {
    const url = new URL(request.url);
    assert.equal(url.origin, origin);
    const path = url.pathname;
    if (request.method === 'POST' && path === '/api/directories') return reply({entries: [], reports: []});
    assert.equal(request.method, 'GET', 'Unexpected submission to ' + path);
    if (path === '/api/phone-engine') return reply({mode: 'phone-cpu', threads: 4, test: {state: 'idle'}});
    if (path === '/api/machines') return reply({system: 'Sample', processors: 4, hosts: []});
    if (path === '/api/library' && offline) return reply({error: 'Offline'}, [], 503);
    if (Object.hasOwn(inventories,path)) return reply(inventories[path]);
    if (path.startsWith('/api/') && !['/api/locale/fr-CA', '/api/ai/presets'].includes(path)) return reply({});
    const asset = await fetch(resources + path, {redirect: 'error'});
    assert.ok(asset.ok, 'Missing asset ' + path);
    const headers = ['Content-Type', 'Content-Security-Policy', 'X-Content-Type-Options', 'Cache-Control']
      .map(name => ({name, value: asset.headers.get(name)}));
    assert.ok(headers.every(header => header.value), 'Missing WebView headers');
    reply(Buffer.from(await asset.arrayBuffer()), headers);
  } catch (error) {
    faults.push(error.message);
    reply({}, [], 400);
  }
}

// Measure the WebGL drawing, excluding the background and HTML overlays.
function snapshot() {
  const canvas = document.querySelector('#molecule canvas');
  const viewer = canvas?._3dmol_viewer;
  if (!viewer) return null;
  const gl = viewer.getRenderer().getContext();
  const scratch = document.createElement('canvas');
  scratch.width = scratch.height = 144;
  const ctx = scratch.getContext('2d');
  ctx.drawImage(canvas, 0, 0, 144, 144);
  const pixels = ctx.getImageData(0, 0, 144, 144).data;
  let visible = 0, hash = 0;
  for (let i = 0; i < pixels.length; i += 4) {
    if (pixels[i + 3] < 32) continue;
    if (Math.max(pixels[i], pixels[i + 1], pixels[i + 2]) > 50) visible++;
    hash = (Math.imul(hash, 31) + pixels[i] * 1009 + pixels[i + 1] * 17 + pixels[i + 2] + i) >>> 0;
  }
  return {visible, hash, error: gl.getError(), lost: gl.isContextLost(),
    overflow: document.documentElement.scrollWidth - document.documentElement.clientWidth,
    width: canvas.width, height: canvas.height};
}

let savedCoordinates, savedArchive;
async function exercise({call, send, events, waitFor}, restart = false, restore = false) {
  events.on('Runtime.exceptionThrown', ({params}) => faults.push(params.exceptionDetails.text));
  events.on('Runtime.consoleAPICalled', ({params}) => {
    if (params.type === 'error') faults.push(params.args.map(item => item.value || item.description).join(' '));
  });
  events.on('Fetch.requestPaused', request => intercept(request, send, restart));
  for (const domain of ['Page', 'Runtime']) await call(domain + '.enable');
  await call('Page.bringToFront');
  await call('Fetch.enable', {patterns: [{urlPattern: '*'}]});
  await call('Page.addScriptToEvaluateOnNewDocument', {source: `
    if (${restart}) {
      window.phoneHostEncoder = window.VideoEncoder;
      delete window.VideoEncoder;
    }
    window.violations = [];
    document.addEventListener('securitypolicyviolation', e => window.violations.push(e.effectiveDirective));
  `});
  const evaluate = async expression => (await call('Runtime.evaluate', {
    expression, returnByValue: true, awaitPromise: true,
  })).result.value;
  const read = body => evaluate(`(() => {
    const el = id => document.getElementById(id), q = selector => document.querySelector(selector);
    const canvas = q('#molecule canvas'), workspace = el('workspace');
    ${body}
  })()`);
  async function until(test, message) {
    const deadline = Date.now() + 12000;
    while (!(await read('return ' + test))) {
      assertClean();
      if (Date.now() > deadline) {
        const state = await read('return [el("panel-title")?.textContent, q(".sv-status")?.textContent, window.violations]');
        throw Error(message + ' ' + JSON.stringify(state));
      }
      await delay(55);
    }
  }
  async function viewport([width, height]) {
    await call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 420 / 160, mobile: true});
    await call('Emulation.setTouchEmulationEnabled', {enabled: true, maxTouchPoints: 5});
    await delay(350);
  }
  async function navigate(path) {
    const loaded = waitFor('Page.loadEventFired');
    await call('Page.navigate', {url: origin + path});
    await loaded;
    await until('canvas?._3dmol_viewer && el("phone-connection").textContent.trim()===' +
      '(el("device-backup") ? "Cell CPU" : "CPU") && ' +
      (legacy ? '!el("scene-edit-structure") && !el("viewer-png").disabled' :
        'el("scene-edit-structure")?.disabled===false'), 'Android workspace did not load');
    await read('if (el("auto-spin").checked) el("auto-spin").click()');
    await evaluate('document.fonts.ready.then(() => true)');
    if (await read('return !!el("device-backup")')) {
      assert.ok(await read(`const b=el("phone-connection"), label=b.querySelector("span"), box=b.getBoundingClientRect();
        // A flex item's line box and an inline span have different leading.
        // Compare the actual text rectangles as well as both outer controls.
        const letters=node=>{
          const range=document.createRange(); range.selectNodeContents(node); return range;
        };
        const words=letters(label), text=words.getBoundingClientRect();
        const lines=[...words.getClientRects()].filter(rect=>rect.width);
        const type=getComputedStyle(label), language=getComputedStyle(el("en-short"));
        const languages=el("language-switch").getBoundingClientRect(), theme=el("theme-switch").getBoundingClientRect();
        const en=letters(el("en-short")).getBoundingClientRect(), fr=letters(el("fr-short")).getBoundingClientRect();
        const hit=getComputedStyle(b,"::after");
        return box.width>=40 && box.height-parseFloat(hit.top)-parseFloat(hit.bottom)>=44 &&
          box.top===languages.top && box.bottom===languages.bottom &&
          box.top===theme.top && box.bottom===theme.bottom &&
          lines.length===2 && lines[0].top<lines[1].top &&
          lines.every(line=>line.height===en.height && line.height===fr.height) &&
          Math.abs(text.top+text.bottom-en.top-en.bottom)<=2 && en.top===fr.top && en.bottom===fr.bottom &&
          text.left>=box.left && text.right<=box.right &&
          text.top>=box.top && text.bottom<=box.bottom && label.scrollWidth<=label.clientWidth+1 &&
          ["fontSize","fontWeight","fontFamily"].every(key=>type[key]===language[key]) &&
          (document.body.innerText.match(/Cell CPU/g) || []).length===1 && !el("mirror-label");`),
        "Expected a single two-line Cell CPU label matching EN/FR and all three controls aligned");
    }
    await delay(380);
    if (await read('return !!el("device-backup")')) {
      const color = restart ? 'rgb(255, 208, 43)' : 'rgb(0, 255, 72)';
      await until('getComputedStyle(el("phone-connection"),"::before").backgroundColor===' + JSON.stringify(
        restore ? 'rgb(255, 211, 78)' : color), 'Launch state and archive availability');
    }
    await verifyDrawing(path);
  }
  async function tap(selector) {
    const target = JSON.stringify(selector);
    await read(`const button = q(${target});
      if (!button) throw Error('Missing ' + ${target});
      const box = button.getBoundingClientRect();
      if (box.top < 0 || box.bottom > innerHeight || button.closest('.tabs, .panel-scroll'))
        button.scrollIntoView({block: 'nearest', inline: 'nearest', behavior: 'instant'});`);
    const at = await read(`const button = q(${target}), box = button.getBoundingClientRect();
      const x = Math.round(box.x + box.width / 2), y = Math.round(box.y + box.height / 2);
      const hit = document.elementFromPoint(x, y);
      return {x, y, hit: hit?.closest('[id]')?.id, enabled: !button.disabled,
        active: button.contains(hit) && box.width >= 24 && box.height >= 24};`);
    assert.ok(at.active && at.enabled, selector + ' not reachable ' + JSON.stringify(at));
    for (const type of ['touchStart', 'touchEnd']) {
      await call('Input.dispatchTouchEvent', {type, touchPoints: type === 'touchStart' ? [{x: at.x, y: at.y}] : []});
    }
    await delay(90);
    assertClean();
  }
  async function tab(name) {
    const button = 'tab-' + name;
    await tap('#' + button);
    await until(`el("${button}").ariaSelected==="true" && workspace.dataset.panel==="open"`,
      'Cannot open ' + name);
  }
  async function verifyDrawing(label) {
    await evaluate('new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => r(true))))');
    const state = await evaluate('(' + snapshot + ')()');
    assert.ok(state?.visible > 40 && !state.lost && state.error === 0 && state.overflow <= 1,
      label + ' ' + JSON.stringify(state));
    assert.deepEqual(await evaluate('window.violations'), []);
    assertClean();
    return state;
  }
  await viewport(cover);
  await navigate('/');
  await tab('viewer');
  const angles = () => read('return canvas._3dmol_viewer.getView().slice(4)');
  const wide = () => read('return workspace.hasAttribute("data-viewer-wide")');
  await read('window.firstCanvas=canvas');
  const png = await listenForPng(resources, evaluate);
  async function change(selector, value) {
    await read(`const control=q(${JSON.stringify(selector)});
      control.value=${JSON.stringify(value)};
      control.dispatchEvent(new Event('input', {bubbles: true}));
      control.dispatchEvent(new Event('change', {bubbles: true}));`);
    assert.equal(await read('return q(' + JSON.stringify(selector) + ').value'), value);
  }
  const controls = {read, evaluate, until, tap, tab, change, navigate, verifyDrawing, viewport, cover};
  if (restore) {
    await checkRestore(controls, savedArchive);
    assertClean();
    return;
  }
  if (restart) {
    await checkRestartedCopies(controls, savedCoordinates);
    if (await read('return !!el("device-backup")')) savedArchive = await checkBackup(controls);
    await checkMovieTransfer(resources, controls, true);
    assertClean();
    return;
  }
  if (legacy) {
    // Archived APKs have no editor or lighting panel. Check the real list
    // of views in those builds without masking a missing editor in source.
    const styles = await read('return [...el("display-style").options].filter(x=>!x.disabled).map(x=>x.value)');
    assert.deepEqual(styles,['alternate','auto','ball','space','line']);
    const pictures = new Set();
    for (const style of styles) {
      await change('#display-style', style);
      pictures.add((await verifyDrawing(style)).hash);
    }
    assert.ok(pictures.size >= 3, 'Archived styles did not change the drawing');
    await change('#display-style', 'ball');
    await png(tap, until, '#viewer-png');
    await tap('#scene-fullscreen');
    await until('!!document.fullscreenElement', 'Archived fullscreen');
    for (const size of sizes) {
      await viewport(size);
      await verifyDrawing('Archived fullscreen ' + size);
      assert.equal(await read('return canvas === window.firstCanvas'), true);
    }
    await tap('#scene-fullscreen');
    await until('!document.fullscreenElement', 'Archived exit');
    await viewport(inner);
    for (const name of tabs) await tab(name);
    await tab('viewer');
    await verifyDrawing('Archived navigation');
    console.log('Archived APK only. Five available cage views, PNG, fullscreen, rotation and eleven tabs passed.');
    return;
  }
  for (const size of sizes) {
    await viewport(size);
    // A full-width transparent stage used to intercept taps on the tabs.
    await tap('#reset');
    for (let i = 0; i < 12 && !await wide(); i++) await tap('#zoom-in');
    assert.ok(await wide(), 'Zoom did not expand at ' + size);
    await delay(370);
    await verifyDrawing('Expanded ' + size);
    await tab('home');
    await until('!workspace.hasAttribute("data-viewer-wide")', 'Selecting a tab did not restore the panel');
    for (const name of tabs.slice(1)) await tab(name);
    await tab('viewer');
    await delay(350);
    await verifyDrawing('Restored ' + size);
    assert.equal(await read('return window.firstCanvas===canvas'), true);
  }
  console.log('All eleven tabs accept touch after page zoom at four Fold6 viewport sizes.');
  if (current || await read('return !!q(".axis [data-view-axis]")')) {
    await touchCamera(call,evaluate,{name:'Cell CPU',density:420/160,extended:true});
  }
  await viewport(inner);
  await tap('#scene-fullscreen');
  await until('!!document.fullscreenElement', 'Enter fullscreen');
  const before = await angles();
  const [x, y] = await evaluate('[Math.round(innerWidth / 2), Math.round(innerHeight / 2)]');
  for (let i = 0; i <= 6; i++) {
    await call('Input.dispatchTouchEvent', {type: i ? 'touchMove' : 'touchStart',
      touchPoints: [{x: x + i * 14, y: y + i * 6}]});
  }
  await call('Input.dispatchTouchEvent', {type: 'touchEnd', touchPoints: []});
  const moved = await angles();
  assert.notDeepEqual(moved, before, 'Swipe rotates the active canvas');
  await tap('#scene-fullscreen');
  await until('!document.fullscreenElement', 'Exit fullscreen');
  assert.deepEqual(await angles(), moved);
  await tap('#reset');
  const shadows = await read('return !!q("#view-controls [data-view=lighting] option[value=softbox]")');
  if (current) assert.ok(shadows,'The current package must offer Softbox');
  async function checkLight(size, language) {
    await viewport(size);
    await evaluate('window.gameLocale.select(' + JSON.stringify(language) + ',false)');
    await until('document.documentElement.lang===' + JSON.stringify(language), 'Switch language');
    const range = '#view-controls [data-view=azimuth]';
    const [start, camera] = await read(`return [q("${range}").value,canvas._3dmol_viewer.getView()]`);
    await tap('#view-controls .sv-lighting > summary');
    const finishes = await read('return !!q("#view-controls [data-view=material]")');
    if (shadows) assert.ok(finishes,'Softbox requires the finish controls');
    const bounds = () => read(`const slider=q("${range}");
      slider.scrollIntoView({behavior:"instant",block:"center",inline:"nearest"});
      const b=slider.getBoundingClientRect();
      const names=[...q('#view-controls .sv-lighting').querySelectorAll('input[type=range]')];
      const base=["azimuth","key","fill","rim","gloss","contact","bounce","occlusion","outline","depth"];
      const original=names.filter(s=>base.includes(s.dataset.view));
      const large=s=>s.offsetHeight>=44 && s.offsetWidth>=190;
      const sizeOK=original.length===10 && new Set(original.map(s=>s.dataset.view)).size===10 &&
        original.every(large) && names.length===${shadows?15:finishes?13:10};
      const extra=Object.fromEntries(names.filter(s=>!base.includes(s.dataset.view))
        .map(s=>[s.dataset.view,{large:large(s),visible:!!s.getClientRects().length}]));
      const y=Math.round(b.top+b.height/2), x=Math.round(b.left+b.width*.25), end=Math.round(b.left+b.width*.75);
      return {x,y,end,sizeOK,extra,active:[x,end].every(a=>document.elementFromPoint(a,y)===slider)};`);
    const initial=await bounds();
    if (finishes) {
      const full = {large:true,visible:true};
      const hidden = {large:false,visible:false};
      const projected = shadows ? {cast:full,softness:hidden} : {};
      assert.ok(initial.sizeOK, 'Studio slider sizes');
      assert.deepEqual(initial.extra,{tilt:full,exposure:full,roughness:hidden,...projected});
      await change('#view-controls [data-view=lighting]','gallery');
      await until('q("#view-controls [data-view=roughness]").offsetHeight>0','Showing Gallery controls');
      const gallery=await bounds();
      assert.ok(gallery.sizeOK, 'Gallery slider sizes');
      assert.deepEqual(gallery.extra,{tilt:full,exposure:full,roughness:full,...projected});
      if (shadows) {
        await change('#view-controls [data-view=lighting]','softbox');
        await until('q("#view-controls [data-view=softness]").offsetHeight>0','Showing shadow controls');
        const softbox=await bounds();
        assert.ok(softbox.sizeOK,'Softbox slider sizes');
        assert.deepEqual(softbox.extra,{tilt:full,exposure:full,roughness:full,cast:full,softness:full});
        const {nodes}=await call('Accessibility.getFullAXTree');
        for (const [name,value] of language==='fr-CA' ?
          [['Ombres portées',78],['Douceur des ombres',56]] : [['Cast shadows',78],['Shadow softness',56]]) {
          const slider=nodes.filter(n=>n.role?.value==='slider' && n.name?.value===name);
          assert.equal(slider.length,1,name);
          assert.equal(slider[0].value.value,value,name);
          assert.equal(slider[0].description?.value,language==='fr-CA'?'En pourcentage':'In percent',name);
        }
      }
      await change('#view-controls [data-view=lighting]','studio');
      await until('q("#view-controls [data-view=roughness]").offsetHeight===0','Resetting Gallery controls');
      await bounds();
    }
    const scroll=()=>read('return el("panel-scroll").scrollTop');
    const top=await scroll();
    for (let i=0; i<=6; i++) {
      await call('Input.dispatchTouchEvent',{type:i?'touchMove':'touchStart',
        touchPoints:[{x:initial.x,y:initial.y-i*10}]});
      await delay(25);
    }
    await call('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});
    await delay(600);
    assert.ok(await scroll()>top+10,'A vertical swipe did not scroll past the light');
    assert.deepEqual(await read(`return [q("${range}").value,q("#view-controls [data-view=lighting]").value]`),
      [start,'studio'],'Scrolling changed the current lighting preset');
    const at=await bounds();
    assert.ok(at.sizeOK && at.active,'Inaccessible light sliders ' + JSON.stringify(at));
    for (let i=0; i<=8; i++) {
      await call('Input.dispatchTouchEvent',{type:i?'touchMove':'touchStart',
        touchPoints:[{x:Math.round(at.x+(at.end-at.x)*i/8),y:at.y}]});
    }
    await call('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});
    await delay(200);
    const [final, units, after] = await read(`const control=q("${range}");
      return [control.valueAsNumber,control.getAttribute('aria-valuetext'),canvas._3dmol_viewer.getView()];`);
    assert.ok(final>250 && final<300 && final!==Number(start), 'Angle after drag ' + final);
    assert.deepEqual(after,camera,'Changing a light moved the camera');
    assert.equal(units,final+'°');
    const {nodes}=await call('Accessibility.getFullAXTree');
    const name=language==='fr-CA'?'Direction de la lumière':'Light direction';
    const sliders=nodes.filter(n=>n.role?.value==='slider' && n.name?.value===name);
    assert.equal(sliders.length,1,name);
    const [slider]=sliders;
    assert.equal(slider.value.value,final);
    assert.equal(slider.description?.value,language==='fr-CA'?'En degrés':'In degrees');
    const key=nodes.find(n=>n.role?.value==='slider' && n.name?.value===
      (language==='fr-CA'?'Lumière principale':'Key light'));
    const bounce=nodes.find(n=>n.role?.value==='slider' && n.name?.value===
      (language==='fr-CA'?'Lumière indirecte':'Indirect light'));
    assert.equal(bounce?.description?.value,language==='fr-CA'?'En pourcentage':'In percent');
    assert.equal(key?.description?.value,language==='fr-CA'?'En pourcentage':'In percent');
    await verifyDrawing('Touch light update');
    await tap('#view-controls .sv-lighting > summary');
    await until('!q("#view-controls .sv-lighting").open', 'First tap after moving a slider');
    await change('#view-controls [data-view=lighting]','studio');
    await until('q("#view-controls [data-view=azimuth]").value===' + JSON.stringify(start), 'Reset light');
    console.log('Light direction responds to touch, labeled slider ' + language + ' at ' + size);
  }
  await checkLight(cover,'fr-CA');
  await checkLight(inner,'en');
  const hashes = new Set();
  const styles = await read('return [...el("view-controls").querySelectorAll("[data-style]:enabled")].map(b=>b.dataset.style)');
  assert.deepEqual(styles, ['alternate','auto','ball','stick','space','line','surface','glass','mesh','cut','focus']);
  const surfaces = ['surface', 'mesh', 'glass', 'cut'];
  for (const style of styles) {
    await tap('#view-controls [data-style=' + style + ']');
    const hint = style === 'focus' ? 'Highlight atoms to focus.' : '';
    await until(`q('#view-controls [data-style=${style}]').ariaPressed==="true" &&
      q('#view-controls .sv-status').textContent===${JSON.stringify(hint)}`, 'View failed ' + style);
    await delay(260);
    const image = await verifyDrawing(style);
    if (surfaces.includes(style)) hashes.add(image.hash);
    if (style==='glass') {
      const layers = '#view-controls label:has([data-view=layered])';
      assert.ok(await read('return q("#view-controls [data-view=layered]").checked && q("#view-controls .sv-surface small").hidden'));
      await tap(layers);
      await delay(260);
      const front = await verifyDrawing('Front surface');
      assert.notEqual(front.hash, image.hash, 'Overlapping surfaces must affect the image');
      await tap(layers);
      await until('q("#view-controls [data-view=layered]").checked', 'Restore layered transparency');
    }
  }
  assert.equal(hashes.size, 4, 'Surface views must look different');
  console.log('Fullscreen swipe, eleven enabled views, four distinct surfaces and WebView policy passed.');
  await tap('#view-controls [data-style=ball]');
  const lights = new Set();
  for (const preset of ['scientific','illustration','daylight','dramatic','soft','studio']) {
    await change('#view-controls [data-view=lighting]', preset);
    if (preset==='soft') {
      await until('q("#view-controls [data-view=bounce]").value==="84" && q("#view-controls [data-view=smooth]").checked',
        'Bounce with still smoothing');
      await delay(650);
      assert.ok(await read('return q("#view-controls .sv-bounce-error").hidden && !q("#view-controls [data-view=bounce]").disabled'),
        'Reflected light should be available on this device profile');
    }
    lights.add((await verifyDrawing(preset)).hash);
  }
  assert.equal(lights.size, 6, 'Lighting presets should change the image');
  if (shadows) {
    for (const preset of ['gallery','softbox']) {
      await change('#view-controls [data-view=lighting]',preset);
      lights.add((await verifyDrawing(preset)).hash);
    }
    assert.equal(lights.size,8,'All eight lighting presets must look distinct');
    await change('#view-controls [data-view=lighting]','studio');
    console.log('Eight distinct presets and bilingual shadow controls passed.');
  }
  const beforePng = await read('return canvas._3dmol_viewer.getView()');
  const exportMenu = '#view-controls .sv-stack > details:has(.sv-save) > summary';
  await tap(exportMenu);
  await tap('#view-controls label:has([data-view=fine])');
  await change('#view-controls [data-view=resolution]', '2048');
  await png(tap, until, '#view-controls .sv-save', 2048, 255);
  await until('q("#view-controls .sv-status").textContent.includes("16×") && q("#view-controls .sv-fine-error").hidden',
    'High quality PNG');
  await tap('#view-controls label:has([data-view=fine])');
  await tap('#view-controls label:has([data-view=transparent])');
  await change('#view-controls [data-view=resolution]', '4096');
  await png(tap, until, '#viewer-png', 4096, 0);
  assert.deepEqual(await read('return canvas._3dmol_viewer.getView()'), beforePng);
  await verifyDrawing('Post-export');
  await tap(exportMenu);
  await checkMovieTransfer(resources, controls);
  const cameraMenu = ' .sv-stack > details:has(.sv-cameras) > summary';
  await tap('#view-controls' + cameraMenu);
  await tap('#view-controls [data-bookmark=A]');
  const initialOrientation = await angles();
  await tap('#view-controls [data-camera=top]');
  assert.notDeepEqual(await angles(), initialOrientation);
  await tap('#view-controls' + cameraMenu);
  await tap('#view-controls [data-style=alternate]');
  await tap('#scene-edit-structure');
  await until('workspace.dataset.draft==="editing" && q("#structure-editor.se-docked .se-selected")', 'Dock');
  await tap('#structure-editor .sv-views > summary');
  await tap('#structure-editor' + cameraMenu);
  await until('q("#structure-editor [data-bookmark=A] canvas")', 'Copied camera thumbnail');
  await tap('#structure-editor [data-bookmark=A]');
  assert.deepEqual(await angles(), initialOrientation);
  await tap('#structure-editor [data-forget=A]');
  await until('!q(".sv-shot canvas")', 'Remove both copies of the thumbnail');
  await tap('#structure-editor' + cameraMenu);
  await tap('#structure-editor .sv-views > summary');
  await verifyDrawing('Camera bookmark');
  console.log('Layered transparency, 16× PNG smoothing and camera bookmark handoff passed.');
  async function checkEditFrame([width,height]) {
    const state = await read(`
      const stage=el('stage'), dial=el('axes'), dpr=Math.min(devicePixelRatio,2);
      const {height:headHeight}=q('.scene-header').getBoundingClientRect();
      const camera=[...q('.orbit-controls').children].filter(b=>b.getClientRects().length);
      const targets=camera.map(button=>{
        const {x,y,width,height}=button.getBoundingClientRect();
        return button.contains(document.elementFromPoint(x+width/2,y+height/2))?
          Math.min(width,height):0;
      });
      const pixels=dial.getContext('2d').getImageData(0,0,dial.width,dial.height).data;
      return {targets,headHeight,drawing:stage.clientHeight,
        sharp:dial.width===Math.round(dial.clientWidth*dpr) && dial.height===Math.round(dial.clientHeight*dpr),
        visible:pixels.some((v,i)=>i%4===3 && v>200)};
    `);
    assert.ok(state?.visible && state.sharp, 'Missing or stretched orientation dial at ' + width + '×' + height);
    assert.equal(state.targets.length,4);
    assert.ok(state.targets.every(n=>n >= (height>width?44:30)), 'Camera controls at ' + width);
    if (height>width) {
      assert.ok(state.headHeight<=48 && state.drawing>=270,'Duplicate title row at ' + width);
    }
  }
  await checkEditTouch(call,evaluate);
  await viewport(cover);
  await checkEditTouch(call,evaluate);
  await viewport(inner);
  const draft = () => read(`return [q('.se-selected').textContent, q('[data-field=atX]').value,
    q('.se-dirty').hidden, q('[data-action=undo]').disabled]`);
  const original = await draft();
  // All changes are made on the packaged synthetic cage. No save requests.
  await read(`const field = q('[data-field=atX]');
    field.value = String(field.valueAsNumber + 1);
    field.dispatchEvent(new Event("input", {bubbles: true}));
    field.dispatchEvent(new Event("change", {bubbles: true}));
    q('[data-action=apply]').click();`);
  const changed = await draft();
  assert.notEqual(changed[1], original[1]);
  assert.deepEqual(changed.slice(2), [false, false]);
  if (current) {
    const i = await evaluate('receipts.length');
    await tap('#structure-editor .se-recovery > summary');
    await tap('#structure-editor [data-recovery=export]');
    await until('receipts['+i+']?.done || receipts['+i+']?.error','Draft transfer');
    const receipt = await evaluate('receipts['+i+']');
    assert.ok(receipt.done,JSON.stringify(receipt));
    assert.equal(receipt.name,'working-copy.human-draft.json');
    assert.equal(receipt.bytes,receipt.size);
    assert.deepEqual(await draft(),changed,'Downloading must keep the unsaved edit');
    await tap('#structure-editor .se-recovery > summary');
  }
  await tab('home');
  await until('workspace.dataset.draft==="paused"', 'Pause');
  await viewport(cover);
  await verifyDrawing('Paused draft');
  await tab('edits');
  await until('workspace.dataset.draft==="editing"', 'Resume');
  // Simulate a discarded display buffer without losing the WebGL context.
  // A same-size wake has no ResizeObserver notification to repaint the view.
  await delay(500);
  await read(`const gl = canvas._3dmol_viewer.getRenderer().getContext();
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT);
    window.sleepEvents = [];
    document.addEventListener('visibilitychange', () => sleepEvents.push(document.visibilityState));`);
  assert.equal((await evaluate('(' + snapshot + ')()')).visible, 0);
  const {targetId} = await call('Target.createTarget', {url: 'about:blank'});
  await call('Target.activateTarget', {targetId});
  await call('Page.setWebLifecycleState', {state: 'frozen'});
  await call('Page.setWebLifecycleState', {state: 'active'});
  await call('Page.bringToFront');
  await call('Target.closeTarget', {targetId});
  await until('!document.hidden && sleepEvents.includes("hidden")', 'Suspend and wake');
  await verifyDrawing('Wake at the same size');
  assert.deepEqual(await draft(), changed);
  assert.equal(await read('return window.firstCanvas===canvas'), true);
  for (const size of sizes) {
    await viewport(size);
    await verifyDrawing('Draft ' + size);
    await checkEditFrame(size);
    assert.deepEqual(await draft(), changed);
  }
  await viewport(inner);
  await read('window.preLoss=canvas; canvas._3dmol_viewer.getRenderer().getContext().getExtension("WEBGL_lose_context").loseContext()');
  await until('canvas && canvas !== preLoss && !!canvas._3dmol_viewer', 'Restoring Android viewer');
  await verifyDrawing('WebGL interruption');
  assert.deepEqual(await draft(), changed);
  await tap('#structure-editor [data-action=undo]');
  assert.deepEqual(await draft(), original);
  await tap('#structure-editor [data-action=close]');
  await until('!workspace.dataset.draft', 'Close');
  if (current) {
    await tab('viewer');
    await tap('#scene-edit-structure');
    await until('workspace.dataset.draft==="editing" && !q("#structure-editor [data-recovery=import]")?.disabled',
      'New working copy');
    await viewport(cover);
    await tap('#structure-editor .se-recovery > summary');
    // Replace only the native picker. Feed the exact transferred bytes
    // through the input's normal change event on the cover display.
    await read('q(".se-draft-file").click = () => {window.draftPickerOpened=true}');
    await tap('#structure-editor [data-recovery=import]');
    assert.equal(await evaluate('window.draftPickerOpened'),true);
    await read(`const input=q('.se-draft-file'), transfer=new DataTransfer();
      delete input.click;
      transfer.items.add(window.testDraftFile);
      input.files=transfer.files;
      input.dispatchEvent(new Event("change",{bubbles:true}));`);
    await until('!q(".se-dirty").hidden && !q("[data-action=undo]").disabled','Restored phone draft');
    assert.deepEqual(await draft(),changed);
    await tap('#structure-editor [data-action=undo]');
    assert.deepEqual(await draft(),original);
    await tap('#structure-editor [data-action=close]');
    await until('!workspace.dataset.draft','Close restored copy');
    await viewport(inner);
    console.log('Phone draft download, exact transfer, cover-screen import and undo passed.');
  }
  await tab('machines');
  await navigate('/');
  assert.equal(await read('return el("tab-machines").ariaSelected'), 'true');
  await tap('[data-language=fr-CA]');
  await until('document.documentElement.lang==="fr-CA"', 'French');
  await tap('#theme-switch');
  await until('document.documentElement.classList.contains("classic")', 'Light theme');
  await viewport(cover);
  await tab('viewer');
  await verifyDrawing('French light');
  console.log('Fold, unfold, draft retention, undo, last tab, language and theme passed.');
  savedCoordinates = await checkDeviceCopies(controls);
  assertClean();
}

await withBrowser(browser, exercise, {
  highPerformance: true,
  afterRestart: legacy ? undefined : instance => exercise(instance, true),
});
// Restore into a fresh profile. No test ever clears a database.
if (savedArchive) await withBrowser(browser, instance => exercise(instance, true, true), {highPerformance: true});
