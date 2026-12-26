// Run against smoke-editor.py only. No model jobs or user files are needed.
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {join, basename} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from './smoke-browser.mjs';
import {checkEditTouch} from './smoke-edit-touch.mjs';

const [, , binary, port = '4194'] = process.argv;
assert.ok(binary && /^\d+$/.test(port), 'Usage: node smoke-editor.mjs <browser executable> [fixture port] [--system-gpu]');
const origin = 'http://127.0.0.1:' + port;
const fixture = async () => (await fetch(origin + '/editor-test-fixture')).json();
const original = await fixture();
assert.ok(original.temporary && original.source && Number.isInteger(original.results),
  'Use the temporary library from smoke-editor.py');
const copyName = 'Editor test ' + Date.now();

// Deliberately exercise the actual document controls. No access to private
// editor state or WebGL stand-ins. Embedded routes use the original main
// canvas. Standalone Results opens the same tools in a self-contained dialog.
function configurePage() {
  const el = id => document.getElementById(id);
  let main;
  const q = selector => {
    if (el("molecule") && selector.startsWith('.se-gl')) return document.querySelector(selector.replace('.se-gl','#molecule'));
    return document.querySelector('#structure-editor ' + selector) || document.querySelector('#stage ' + selector);
  };
  const action = name => q('[data-action="' + name + '"]');
  const field = name => q('[data-field="' + name + '"]');
  const change = (node, value) => {
    node.value = String(value);
    if (node.value !== String(value)) throw Error('Invalid control value ' + value);
    node.dispatchEvent(new Event('input', {bubbles:true}));
    node.dispatchEvent(new Event('change', {bubbles:true}));
  };
  const pick = (name, value) => change(field(name), value);
  const click = name => {
    const button = action(name);
    const details = button?.closest('details:not([open])');
    if (details) details.querySelector("summary").click();
    if (!button || !button.getClientRects().length || button.disabled)
      throw Error('Unavailable action ' + name + ' ' + q('.se-status').textContent);
    button.click();
  };
  const result = name => el('workflow-frame')?.contentDocument?.getElementById('atom-' + name)?.closest('figure');
  const coords = () => ['atX','atY','atZ'].map(key => field(key).valueAsNumber);
  const state = () => ({
    open: !!document.querySelector('dialog#structure-editor[open], #structure-editor.se-docked'), error: q('.se-status')?.textContent,
    name: q('.se-file')?.textContent, count: q('.se-readout')?.textContent,
    changed: !q('.se-dirty')?.hidden, details:q('.se-selected')?.textContent,
    status: el('display-status')?.textContent, warnings: q('.se-warnings')?.textContent,
    result: result('binder')?.querySelector('.atom-status')?.textContent,
    footer: q('.se-footer')?.getBoundingClientRect().bottom, height: innerHeight,
    bounds: ["#workspace-panel","#panel-scroll","#edits","#edit-structure","#structure-editor",".se-scroll",".se-footer"]
      .map(s=>{ const r=document.querySelector(s)?.getBoundingClientRect(); return r&&[s,r.y,r.height]; }),
    sameCanvas: !el("molecule") || (!!main && q('.se-gl canvas')===main),
  });
  const point = node => {
    const r = node.getBoundingClientRect();
    return [r.x + r.width/2, r.y + r.height/2];
  };
  const tab = name => {
    const button = el('tab-' + name);
    if (button.ariaExpanded !== 'true') return button.click();
    if (button.ariaSelected !== 'true') document.querySelector('.window-pick[aria-controls="' + name + '"]').click();
  };
  const rememberCanvas = () => { main ??= el("molecule")?.querySelector("canvas"); };
  const camera = (part, motion) => {
    const figure = result(part) || el('atom-' + part)?.closest('figure');
    const stage = part === 'main' ? el('molecule') || q('.se-gl') : figure.querySelector('.atom-stage');
    const viewer = stage.querySelector('canvas')._3dmol_viewer;
    if (motion === 'turn') viewer.rotate(20,'y');
    if (motion === 'detail') viewer.zoom(2.6);
    if (motion === 'reset') figure.querySelector('.atom-reset').click();
    const {clientWidth:w, clientHeight:h} = stage;
    const view = viewer.getView();
    return {w,h, extent:viewer.getPerceivedDistance()*Math.min(1,w/h),
      pose:[...view.slice(0,3), ...view.slice(4)]};
  };
  Object.assign(window, {el, q, action, field, changeValue:change, pick, click, result, coords, state, point, tab, rememberCanvas, camera});
}

await withBrowser(binary, async ({call, events, send, profile, waitFor}) => {
  const errors = [], posts = [], dialogs = [];
  events.on('Runtime.exceptionThrown', ({params:{exceptionDetails:e}}) => {
    errors.push((e.exception?.description || e.text) + ' at ' + e.url + ' ' + e.lineNumber);
  });
  events.on('Runtime.consoleAPICalled', ({params:e}) => {
    if (e.type === 'error') errors.push(e.args.map(a => a.value || a.description).join(' '));
  });
  events.on('Network.requestWillBeSent', ({params:{request:r}}) => {
    if (r.method !== 'POST') return;
    const path = new URL(r.url).pathname;
    // Opening Structures also refreshes its directory chooser. Verify this
    // request only reads directory settings and never carries the local file.
    if (path === '/api/directories') {
      const data = JSON.parse(r.postData);
      assert.ok(Object.keys(data).every(key => ['out_dir','download_dir','query','pick','paths_only'].includes(key)));
      assert.doesNotMatch(r.postData,/local\.pdb|download\.(?:pdb|cif)|ATOM |LOCAL EDITOR TEST|_atom_site/i);
    } else posts.push(path);
  });
  events.on('Page.javascriptDialogOpening', ({params:e}) => {
    const reply = dialogs.shift();
    if (!reply || !reply.message.test(e.message)) errors.push('Unexpected dialog ' + e.message);
    send('Page.handleJavaScriptDialog', {accept:reply?.accept || false});
  });
  events.on('Log.entryAdded', ({params:{entry}}) => {
    // Submitting the same name twice intentionally exercises HTTP 409.
    if (entry.source === 'network' && entry.url === origin + '/api/structures/save' && /\b409\b/.test(entry.text)) return;
    if (entry.level === 'error') errors.push([entry.text,entry.url].filter(Boolean).join(' '));
  });
  for (const name of ['Runtime','Page','Network','Log']) await call(name + '.enable');
  await call('Browser.setDownloadBehavior', {behavior:'allow', downloadPath:profile, eventsEnabled:true});
  const run = async expression => (await call('Runtime.evaluate', {
    expression, awaitPromise:true, returnByValue:true, userGesture:true,
  }, 45000)).result.value;
  const until = async (expression, ms = 18000) => {
    const end = Date.now() + ms;
    do {
      if (await run('!!(' + expression + ')')) return;
      await delay(60);
    } while (Date.now() < end);
    assert.fail('Timed out waiting for ' + expression + '\n' + JSON.stringify(await run('state()')) + '\n' + errors.join('\n'));
  };
  const check = async expression => {
    if (!await run('!!(' + expression + ')')) {
      assert.fail(expression + '\n' + JSON.stringify(await run('state()')) + '\n' + errors.join('\n'));
    }
  };
  const dimensions = (width,height) => call('Emulation.setDeviceMetricsOverride', {width,height,deviceScaleFactor:1,mobile:false});
  const exitWarning = async expected => assert.equal(
    await run('!window.dispatchEvent(new Event("beforeunload",{cancelable:true}))'), expected,
    expected ? 'A local edit needs reload protection' : 'Clean editor should allow reload',
  );
  const open = async code => {
    await run('rememberCanvas()');
    await run(code);
    await until('state().open && q(".se-gl canvas")');
    // Confirm the actual visible canvas contains pixels, independent of GPU selection.
    await until('(() => { const image = document.createElement("canvas").getContext("2d"); ' +
      'image.drawImage(q(".se-gl canvas"),0,0,300,150); ' +
      'return image.getImageData(0,0,300,150).data.some((v,i) => i%4===3 && v>90); })()');
    await check('q(".se-gizmo [data-axis]") && !state().changed && !state().error');
    await exitWarning(false);
    await check('!el("stage") || (el("tab-edits").ariaSelected==="true" && el("structure-mode").ariaPressed==="true" && '+
      'state().sameCanvas && !document.querySelector("dialog[open]") && el("edit-structure").contains(action("save")) && '+
      'getComputedStyle(q(".se-drawing")).backgroundColor==="rgba(0, 0, 0, 0)")');
    await check('q(".se-footer").getBoundingClientRect().bottom <= innerHeight + 1');
  };
  const key = async (key,modifiers=0) => {
    const code = key.length === 1 ? 'Key'+key.toUpperCase() : key;
    for (const type of ['keyDown','keyUp']) await call('Input.dispatchKeyEvent', {type,key,code,modifiers,
      windowsVirtualKeyCode: {Delete:46,Escape:27}[key] || key.toUpperCase().charCodeAt(0)});
  };
  const mouse = (type, [x,y], buttons=1) => call('Input.dispatchMouseEvent', {
    type, x, y, button:'left', buttons, clickCount:1,
  });
  const drag = async (selector,dx,dy,cancel=false) => {
    const from = await run('point(q(' + JSON.stringify(selector) + '))');
    if (selector.includes('[data-axis')) {
      await check('document.elementFromPoint(' + from + ')?.closest("[data-axis]") === ' +
        'q(' + JSON.stringify(selector) + ').closest("[data-axis]")');
    }
    const to = [from[0]+dx, from[1]+dy];
    await mouse('mousePressed',from);
    await mouse('mouseMoved',to);
    if (cancel) {
      await exitWarning(true);
      await key('Escape');
    }
    await mouse('mouseReleased',to,0);
  };
  const download = async name => {
    const file = waitFor('Browser.downloadWillBegin',10000);
    const complete = new Promise(resolve => {
      function progress({params}) {
        if (params.state === 'completed') {
          events.off('Browser.downloadProgress', progress);
          resolve();
        }
      }
      events.on('Browser.downloadProgress', progress);
    });
    await run('click("' + name + '")');
    const {params:{suggestedFilename}} = await file.catch(async e => {
      throw Error(e.message + ' ' + JSON.stringify(await run('state()')));
    });
    await Promise.race([complete,delay(8000,null,{ref:false})]);
    return readFile(join(profile,basename(suggestedFilename)), 'utf8');
  };
  const snapshot = (part, motion='') => run('camera("' + part + '","' + motion + '")');
  const checkDefaultRibbon = () => check('q("[data-style=alternate]").ariaPressed==="true" && ' +
    '["Helix","Coil"].every(name=>q(".sv-legend").textContent.includes(name))');
  const checkResultRibbon = async part => {
    const roles = {disease:['Disease'],complex:['Disease','Binder'],binder:['Binder']};
    const legend = () => run('[...q(".sv-legend").children].map(n=>n.textContent)');
    await check('q("[data-style=alternate]").ariaPressed==="true" && '+
      'q("[data-view=color]").selectedOptions[0].textContent==="Structure role"');
    assert.deepEqual(await legend(),roles[part]);
    // The former secondary-structure palette is still available on every
    // preview. Verify both directions without reopening the editor.
    await run('changeValue(q("[data-view=color]"),"secondary")');
    await checkDefaultRibbon();
    await run('changeValue(q("[data-view=color]"),"default")');
    assert.deepEqual(await legend(),roles[part]);
  };
  const sameCamera = (a,b,label) => {
    const debug = label + ' ' + JSON.stringify({a,b});
    assert.ok(b.w && b.h && Math.abs(b.extent/a.extent-1)<.005,debug);
    assert.ok(b.pose.every((v,i)=>Math.abs(v-a.pose[i])<1e-5),debug);
  };
  const settle = () => run('new Promise(resolve => requestAnimationFrame(()=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve(true)))))');
  await dimensions(1366,820);
  await call('Page.bringToFront');
  // Hold only the main example. Results must remain interactive even when
  // its own previews arrive first, independent of browser or machine speed.
  await call('Fetch.enable', {patterns:[{urlPattern:origin + '/api/view/*'}]});
  const startup = waitFor('Fetch.requestPaused', 45000);
  const load = waitFor('Page.loadEventFired');
  await call('Page.navigate', {url:origin + '/'});
  await load;
  const {params:{requestId}} = await startup;
  await run('(' + configurePage.toString() + ')()');
  await check('!!document.createElement("canvas").getContext("webgl2")');
  await until('result("binder")?.querySelector(".atom-edit-structure:enabled")');
  await check('!result("binder").querySelector(".atom-preview").hidden');
  const edit = part => 'result("' + part + '").querySelector(".atom-edit-structure")';
  const pending = part => edit(part) + '.matches(":disabled[aria-busy=true]")';
  const available = part => edit(part) + '.matches(":enabled:not([aria-busy])")';
  await run(edit('binder') + '.click()');
  await check(pending('binder') + ' && !state().open');
  await run('result("binder").querySelector(".atom-preview").open = true');
  await until(available('binder'));
  await check('!state().open');
  await run('result("binder").querySelector(".atom-preview").open = false');
  await run(edit('binder') + '.click()');
  await check(pending('binder') + ' && !state().open');
  await run('tab("viewer")');
  await check(available('binder') + ' && !state().open');
  await run('tab("disease")');
  await until(available('complex') + ' && el("molecule").querySelector("canvas")');
  await settle();
  const queuedPose = await snapshot('complex', 'turn');
  await run('rememberCanvas(); ' + edit('binder') + '.click(); ' + edit('complex') + '.click()');
  await check(available('binder') + ' && ' + pending('complex') + ' && !state().open');
  // A later camera movement must not change the pose captured by the tap.
  await snapshot('complex', 'turn');
  await call('Fetch.continueRequest', {requestId});
  await call('Fetch.disable');
  await until('state().open && action("apply") && !action("apply").disabled');
  await check('state().sameCanvas && el("tab-edits").ariaSelected==="true" && state().count.startsWith("2,133 atoms")');
  await check(available('complex') + ' && !state().changed && !state().error');
  await settle();
  sameCamera(queuedPose,await snapshot('main'),'Queued preview');
  await run('click("close"); tab("disease")');
  await check('!state().open');
  console.log('One-tap Results editing, inline and tab cancellation, latest selection and queued camera passed.');
  await settle();
  const previewHome = await snapshot('binder');
  await snapshot('binder','turn');
  const detail = await snapshot('binder','detail');
  assert.ok(detail.extent<previewHome.extent*.5);
  await dimensions(1000,855);
  await until('camera("binder").w < ' + previewHome.w);
  await settle();
  sameCamera(detail,await snapshot('binder'),'Narrow preview');
  await dimensions(1366,820);
  await until('camera("binder").w === ' + previewHome.w);
  const toggle = async expand => {
    await run('result("binder").querySelector(".atom-full").click()');
    await until('!!result("binder").ownerDocument.fullscreenElement === ' + expand);
    await settle();
  };
  await toggle(true);
  sameCamera(detail,await snapshot('binder'),'Fullscreen preview');
  sameCamera(previewHome,await snapshot('binder','reset'),'Reset in fullscreen');
  await toggle(false);
  sameCamera(previewHome,await snapshot('binder'),'Restored preview');
  for (const [part, count] of [['disease','1,127'],['complex','2,133'],['binder','1,006']]) {
    if (part !== 'disease') await run('tab("disease")');
    await until('camera("' + part + '").w > 0');
    await settle();
    const rotated = await snapshot(part,'turn');
    const pose = part==='complex' ? await snapshot(part,'detail') : rotated;
    await open('result("' + part + '").querySelector(".atom-edit-structure").click()');
    await settle();
    sameCamera(pose,await snapshot('main'),'Edit from ' + part);
    await checkResultRibbon(part);
    await check('el("viewer-status").dataset.rotation === "paused"');
    await check('state().count.startsWith("' + count + ' atoms")');
    assert.equal(await run('!action("binder").hidden'),part === 'binder');
    assert.equal(await run('!q(".se-scope").hidden'),part !== 'complex');
    if (part === 'binder') {
      await run('pick("chain","A");click("change");click("binder")');
      await check('state().error.includes("registered binder chain")');
      await run('click("undo")');
      await run('pick("atX",1.125); click("apply")');
      const binder = await download('binder');
      assert.ok(binder.startsWith('data_'));
      const scoped = await run('StructureIO.read(' + JSON.stringify(binder) +
        ',"cif").atoms.map(a=>[a.chain,a.p[0]])');
      assert.equal(scoped.length,1006);
      assert.ok(scoped.every(([label])=>label==='B') && scoped[0][1]===1.125);
      await check('state().changed');
      await run('click("undo")');
    }
    await run('click("close")');
    await check('!state().open');
    await settle();
    const returned = await snapshot('main');
    await check('el("atomic-legend").hidden && el("ribbon-colors").hidden && el("display-layers").value==="both"');
    if (part==='complex') assert.ok(Math.abs(returned.extent/pose.extent-1)<.005, 'Keep the close-up');
    else assert.ok(returned.extent>=pose.extent*.995, 'Avoid progressively tighter crops');
  }
  console.log('Preview resizing, fullscreen, reset, rotation and zoom across the embedded editor passed.');
  console.log('Results opens with working previews. Disease, complex and binder editing and binder download passed.');
  await run('tab("viewer")');
  await until('!el("viewer-edit-structure").disabled');
  await open('el("viewer-edit-structure").click()');
  await check('el("viewer-status").dataset.rotation === "paused"');
  await check('el("stage").tabIndex===-1 && q(".se-drawing").tabIndex===0');
  const initial = await run('coords()');
  await run('click("camera")');
  const pixels = () => run('q(".se-gl canvas").toDataURL().slice(-1500)');
  const beforeOrbit = await pixels();
  await drag('.se-gl',52,-14);
  assert.deepEqual(await run('coords()'), initial);
  assert.notEqual(await pixels(),beforeOrbit);
  await check('!state().changed && !q(".se-gizmo [data-axis]")');
  await run('click("move")');
  await drag('[data-axis="0"] circle',50,0,true);
  await exitWarning(false);
  assert.deepEqual(await run('coords()'),initial);
  await drag('[data-axis="0"] circle',55,0);
  const moved = await run('coords()');
  assert.notEqual(moved[0],initial[0]);
  assert.deepEqual(moved.slice(1),initial.slice(1));
  await check('state().changed && state().warnings.length');
  await exitWarning(true);
  await key('z',2);
  await exitWarning(false);
  assert.deepEqual(await run('coords()'),initial);
  await key('y',2);
  await exitWarning(true);
  assert.deepEqual(await run('coords()'),moved);
  await key('k',2);
  await until('el("switch-dialog").open && el("switch-tab-edits")');
  await run('el("switch-tab-viewer").click()');
  await until('el("workspace").dataset.draft==="paused" && !el("switch-dialog").open');
  await exitWarning(true);
  await key('k',2);
  await until('el("switch-dialog").open && el("switch-tab-edits").textContent.includes("Edit paused")');
  await check('el("switch-search").getAttribute("aria-activedescendant")==="switch-tab-edits"');
  await key('Enter');
  await until('el("workspace").dataset.draft==="editing" && q(".se-panel").clientWidth');
  assert.deepEqual(await run('coords()'),moved);
  await exitWarning(true);
  await run('click("undo"); el("minimize-panel").click()');
  await check('!q(".se-panel").getClientRects().length && el("workspace").dataset.draft==="paused"');
  await check('el("stage").tabIndex===0 && !el("page-view").getClientRects().length');
  await exitWarning(false);
  await run('el("scene-edit-structure").click()');
  await until('el("workspace").dataset.draft==="editing" && q(".se-panel").clientWidth');
  await check('el("stage").tabIndex===-1 && q(".se-drawing").tabIndex===0');
  assert.deepEqual(await run('coords()'),initial);
  await check('!action("redo").disabled');
  const full = await run('point(el("scene-fullscreen"))');
  await mouse('mousePressed',full);
  await mouse('mouseReleased',full,0);
  await until('document.fullscreenElement || el("workspace").hasAttribute("data-viewer-expanded")',4000);
  await until('el("scene-fullscreen").title === "Exit full screen" && el("stage").clientHeight >= innerHeight-2 && '+
    'el("stage").parentElement.contains(action("save")) && q(".se-surface").clientHeight >= innerHeight-24');
  console.log('Fullscreen mode:',await run('document.fullscreenElement ? "native" : "viewport fallback"'));
  await run('el("scene-fullscreen").click()');
  await until('!document.fullscreenElement && el("scene-fullscreen").title === "Full screen" && '+
    'el("edit-structure").contains(action("save")) && q(".se-surface").clientHeight < innerHeight-2');
  console.log('Atomic Viewer camera isolation, direct axis manipulation, warnings, shortcuts, panel and fullscreen passed.');
  await run('click("close")');
  await dimensions(1024,710);
  const header = 'HEADER    LOCAL EDITOR TEST\nTITLE     ORIGINAL TITLE';
  const first = [
    'MODEL        1',
    'ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 30.00           N  ',
    'ATOM      2  CA  ALA A   1       1.450   0.000   0.000  1.00 30.00           C  ',
    'ATOM      3  C   ALA A   1       2.050   1.400   0.000  1.00 30.00           C  ',
    'ATOM      4  O   ALA A   1       1.580   2.210   0.790  1.00 30.00           O  ',
    'ATOM      5  CB AALA A   1       1.850  -0.720   1.140  0.55 30.00           C  ',
    'ATOM      6  CB BALA A   1       1.850  -0.620   1.190  0.45 32.00           C  ',
    'CONECT    1    2',
    'CONECT    3    4    4',
    'ENDMDL',
  ];
  const second = first.join('\n').replace('MODEL        1','MODEL        2').replace('0.000','0.100');
  const source = [header,...first,second,'END',''].join('\n');
  const start = posts.length;
  const loadLocal = async (name,body) => {
    await run('tab("structures"); { const files = new DataTransfer(); files.items.add(new File([' +
      JSON.stringify(body) + '],' + JSON.stringify(name) + ')); el("structure-file").files=files.files;' +
      'el("structure-file").dispatchEvent(new Event("change")); }');
    await until('el("specimen-title").textContent === ' + JSON.stringify(name));
    await run('tab("viewer")');
  };
  const secondModel = async () => {
    await until('el("viewer-model").length === 2');
    await run('changeValue(el("viewer-model"),1)');
    await until('el("frame-index").value === "1" && !el("scene-edit-structure").disabled');
    await open('el("scene-edit-structure").click()');
    await check('state().name.endsWith("Model 2")');
  };
  // A picker changes its value before the application can ask about an
  // unsaved edit. Exercise both refusal and successful completion.
  await run('tab("structures");window.testLocal=' + JSON.stringify(source));
  await run('('+function() {
    const list = new DataTransfer();
    for (const name of ["first.pdb","second.pdb","blocked.pdb","slow.pdb"]) {
      list.items.add(new File([window.testLocal],name));
    }
    delete window.testLocal;
    window.originalRead = File.prototype.text;
    File.prototype.text = function() {
      if (this.name==="blocked.pdb") return Promise.reject(Error("Unreadable sample"));
      if (this.name==="slow.pdb") return new Promise(resolve=>{
        window.resumeRead = ()=>window.originalRead.call(this).then(resolve);
      });
      return window.originalRead.call(this);
    };
    el("structure-file").files = list.files;
    el("structure-file").dispatchEvent(new Event("change"));
  }+')()');
  await until('el("specimen-title").textContent==="first.pdb" && el("local-file").selectedIndex===0');
  await run('tab("viewer")');
  await open('el("scene-edit-structure").click()');
  await run('pick("atX",1.25);click("apply");tab("structures")');
  await exitWarning(true);
  // Native dialog close events may arrive a frame after the button. A new
  // choice immediately after Cancel must get its own unsaved-changes prompt.
  await run('el("local-next").click()');
  await until('!!document.querySelector(".se-question[open]")');
  await check(`(()=>{
    const first=document.querySelector(".se-question[open]");
    first.querySelector("[value=cancel]").click();
    el("local-remove").click();
    const next=document.querySelectorAll(".se-question[open]");
    return !first.open && next.length===1 && next[0]!==first;
  })()`);
  await run('new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(()=>done(true))))');
  await check('document.querySelectorAll(".se-question[open]").length===1 && el("local-file").length===4');
  await run('document.querySelector(".se-question [value=cancel]").click()');
  await until('!document.querySelector(".se-question[open]") && state().changed && coords()[0]===1.25');
  await exitWarning(true);
  for (const attempt of ['el("local-next").click()','el("local-remove").click()',
    'el("local-file").selectedIndex=1;el("local-file").dispatchEvent(new Event("change"))']) {
    await run(attempt);
    await until('!!document.querySelector(".se-question[open]")');
    await check('el("local-file").selectedIndex===0 && el("local-file").length===4');
    await run('document.querySelector(".se-question [value=cancel]").click()');
    await until('!document.querySelector(".se-question[open]") && state().changed && coords()[0]===1.25');
    await check('!action("undo").disabled && el("local-file").selectedIndex===0 && el("local-file").length===4');
    await exitWarning(true);
  }
  await run('el("local-next").click()');
  await until('!!document.querySelector(".se-question[open]")');
  await run('document.querySelector(".se-question [value=discard]").click()');
  await until('el("specimen-title").textContent==="second.pdb" && el("local-file").selectedIndex===1');
  await exitWarning(false);
  await run('el("local-next").click()');
  await until('!el("local-issue").hidden && el("local-issue-name").textContent==="blocked.pdb"');
  await check('el("specimen-title").textContent==="second.pdb" && el("local-file").selectedIndex===1');
  await run('el("local-forget-failed").click()');
  await check('el("local-issue").hidden && el("local-file").length===3 && el("local-file").selectedIndex===1');
  await run('el("local-next").click()');
  await until('!!window.resumeRead');
  await check('el("local-file").selectedIndex===1');
  await run('el("local-next").click()');
  await until('el("specimen-title").textContent==="first.pdb" && el("local-file").selectedIndex===0');
  await run('resumeRead()');
  await run('File.prototype.text=window.originalRead;delete window.originalRead;delete window.resumeRead');
  await settle();
  await check('el("specimen-title").textContent==="first.pdb" && el("local-file").selectedIndex===0');
  await run('el("forget-folder").click()');
  assert.deepEqual(posts.slice(start),[]);
  console.log("Picker and removal cancellation, unreadable files and late reads preserved the correct selection.");

  await loadLocal('replace.pdb',source);
  await open('el("scene-edit-structure").click()');
  await check('state().name.endsWith("Model 1") && state().count.startsWith("6 atoms")');
  await run('click("insert");pick("kind","coil");pick("length",2);click("place");pick("scope","chain");pick("index",0)');
  await check('state().count === "16 atoms   /   6 selected"');
  await run('click("delete")');
  await check('state().count === "10 atoms   /   0 selected"');
  const replacement = await download('cif');
  await run('click("undo");click("undo");click("close")');
  await loadLocal('replacement.cif',replacement);
  await open('el("scene-edit-structure").click()');
  await check('state().name.endsWith("Model 1") && state().count.startsWith("10 atoms") && state().details.startsWith("B ALA")');
  await run('click("close")');
  await secondModel();
  await check('state().count.startsWith("6 atoms") && coords()[0] === 0.1');
  await run('click("close")');
  console.log('Replacing an entire frame preserved model order, atom counts and sibling coordinates.');
  await loadLocal('local.pdb',source);
  await secondModel();
  await check('state().count.startsWith("6 atoms") && coords()[0] === 0.1');
  // Select the terminal atom via the actual 3D hit-test, with no handle
  // covering the atom. The overlay should return to the same projection.
  const hit = await run('point(q(".se-gizmo > circle"))');
  await run('click("clear")');
  await mouse('mousePressed',hit);
  await mouse('mouseReleased',hit,0);
  await check('state().details.includes("ALA 1 N") && coords()[0] === 0.1');
  await run('pick("scope","multiple"); click("next")');
  await check('q(".se-measure").textContent.includes("1.350 Å") && q(".se-pair").textContent === "Single"');
  await run('click("next")');
  await check('q(".se-measure").textContent.startsWith("Bond angle")');
  await run('click("next")');
  await check('q(".se-measure").textContent.startsWith("Torsion")');
  await run('click("rotate"); pick("axis","custom");pick("axisX",1);pick("axisY",2);pick("axisZ",3); pick("angle",35); click("turn")');
  await check('state().changed && !state().error');
  await run('click("undo"); pick("scope","residue"); click("next")');
  await check('state().count.endsWith("6 selected")');
  for (const scope of ['chain','segment']) {
    await run('pick("scope","' + scope + '"); click("next")');
    await check('state().count.endsWith("6 selected")');
  }
  await run('click("select"); pick("scope","atom");pick("index",0);pick("element","O");pick("name","O2");pick("atX",0.11);click("add")');
  await check('state().count.startsWith("7 atoms") && state().warnings.includes("Possible overlap")');
  await run('pick("element","C");pick("name","CX");pick("comp","GLY");pick("seq",3);pick("chain","D");click("change")');
  await check('state().details.includes("D GLY 3 CX")');
  await run('q(".se-drawing").focus()');
  await key('Delete');
  await check('state().count === "6 atoms   /   0 selected"');
  await key('z',2);
  await check('state().count.startsWith("7 atoms") && state().details.includes("CX")');
  await run('click("reset")');
  await check('state().count.startsWith("6 atoms")');
  await run('click("undo")');
  await check('state().count.startsWith("7 atoms")');
  await run('click("close")');
  await check('document.querySelector(".se-question[open]").textContent.includes("Unsaved changes")');
  await run('document.querySelector(".se-question button[value=cancel]").click()');
  await until('!document.querySelector(".se-question")');
  await check('state().open && state().changed');
  dialogs.push({message:/Discard all/,accept:true});
  await run('click("discard")');
  await check('!state().open && el("frame-index").value==="1"');
  await open('el("scene-edit-structure").click()');
  await check('!state().changed && action("undo").disabled && state().count.startsWith("6 atoms")');
  console.log('Local model selection, measurement, group rotation, add, edit, delete, reset and loss prevention passed.');

  await run('pick("index",0);click("insert")');
  for (const [kind,length,atoms,bonds] of [['helix',12,60,59],['coil',6,30,29],['strand',6,30,29],['sheet',6,90,87]]) {
    await run('pick("kind","' + kind + '")');
    assert.equal(await run('field("length").valueAsNumber'),length);
    assert.equal(await run('q(".se-size").textContent'),atoms + ' atoms · ' + bonds + ' bonds');
    await check('!q(".se-preview-label").hidden && !state().changed && action("save").disabled');
    await run('click("place")');
    await check('state().count.startsWith("' + (6+atoms) + ' atoms") && state().changed');
    await run('click("undo");click("insert");pick("kind","' + kind + '");pick("length",9);pick("poseZ",33)');
    if (kind === 'sheet') await run('pick("strands",4);pick("arrangement","parallel")');
    if (kind === 'coil') await run('pick("curvature",20)');
    const custom = (kind === 'sheet' ? 4 : 1)*9*5;
    await run('click("place")');
    await check('state().count.endsWith("' + custom + ' selected")');
    await run('click("insert");click("resize");pick("length",8);click("place")');
    await check('state().count.endsWith("' + (custom*8/9) + ' selected")');
    await run('click("undo")');
    await check('state().count.endsWith("' + custom + ' selected")');
    await run('click("duplicate")');
    await check('state().count.startsWith("' + (6+2*custom) + ' atoms")');
    await run('click("delete");click("undo");click("undo");click("undo")');
    await check('!state().changed && state().count.startsWith("6 atoms")');
    await run('click("insert")');
  }
  await run('pick("sequence","GAS");pick("end","C")');
  await check('q(".se-size").textContent === "15 atoms · 15 bonds" && !state().error');
  await run('pick("shiftX",8)');
  await check('state().warnings.includes("Unusual bond length")');
  await run('pick("shiftX",0);click("place");click("undo"); click("insert");pick("end","N");click("place")');
  await check('state().count.startsWith("66 atoms")');
  await run('click("undo");click("insert");q(".se-drawing").focus()');
  await exitWarning(true);
  await key('Escape');
  await check('q(".se-insert").hidden && !state().changed');
  await exitWarning(false);
  console.log('All template defaults, custom sizes, sequence, placement, both termini, resize, duplication and removal passed.');
  await run('pick("scope","atom");pick("index",0);pick("atX",0.375);click("apply");pick("scope","multiple");click("next");click("unlink")');
  await check('q(".se-pair").textContent === "No bond" && state().warnings.includes("Connection removed")');
  await run('pick("order",2);click("bond")');
  await check('q(".se-pair").textContent === "Double"');
  await run('pick("scope","atom");pick("index",1); pick("chain","LONG");click("change");click("pdb")');
  await check('state().error.includes("Use Download mmCIF") && state().changed');
  await run('click("undo")');
  await run('pick("scope","atom");pick("index",2);pick("scope","multiple");click("next");click("unlink")');
  const pdb = await download('pdb');
  assert.ok(pdb.includes(header) && pdb.includes('   0.375') && pdb.includes(first.slice(1,7).join('\n')));
  assert.match(pdb,/REMARK 950 HUMAN BOND 2 (?:1 2|2 1) 2/);
  assert.match(pdb,/REMARK 950 HUMAN BOND 2 (?:3 4|4 3) 0/);
  const cif = await download('cif');
  await check('state().changed && !action("discard").disabled');
  await run('click("close")');
  await check('document.querySelector(".se-question[open]").textContent.includes("Unsaved changes")');
  await run('document.querySelector(".se-question button[value=cancel]").click()');
  await until('!document.querySelector(".se-question")');
  await check('state().open && state().changed');
  assert.match(cif,/_human_bond\.atom_id_1/);
  assert.ok(cif.includes('ORIGINAL TITLE'));
  assert.deepEqual(posts.slice(start),[],'Local files must not upload before Save');
  await run('click("save"); pick("format","pdb")');
  await check('!q(".se-format-hint").hidden && q(".se-format-hint").textContent.includes("0.001")');
  await run('pick("copy",' + JSON.stringify(copyName) + ');pick("format","cif");click("save")');
  await until('state().error.startsWith("Saved to Edited structures")');
  await check('!state().changed && action("discard").disabled');
  await exitWarning(false);
  await run('click("save");click("save")');
  await until('state().error.includes("already exists")');
  await run('click("close")');
  await until('!state().open && el("specimen-title").textContent === '+JSON.stringify(copyName+".cif"));
  await check('el("frame-index").value==="1" && el("viewer-model").length===2');
  await open('el("scene-edit-structure").click()');
  await check('state().name.endsWith("Model 2") && coords()[0]===0.375');
  await run('click("close");tab("structures");changeValue(el("structure-source"),"edited");changeValue(el("structure-search"),'+JSON.stringify(copyName)+')');
  await until('el("structure-results").textContent.includes(' + JSON.stringify(copyName) + ')');
  await check('el("structure-results").querySelectorAll(".result-button").length === 1');
  await run('el("structure-results").querySelector(".result-button").click()');
  await until('el("specimen-title").textContent.includes(' + JSON.stringify(copyName) +
    ') && el("frame-index").value==="0" && !el("scene-edit-structure").disabled');
  const verifySecond = async () => {
    await secondModel();
    await check('coords()[0] === 0.375 && state().count.startsWith("6 atoms")');
    await run('pick("scope","multiple"); click("next")');
    await check('q(".se-pair").textContent === "Double"');
    await run('pick("scope","atom");pick("index",2);pick("scope","multiple");click("next")');
    await check('q(".se-pair").textContent === "No bond"');
    await run('click("close")');
  };
  await verifySecond();
  await loadLocal('download.pdb',pdb);
  await verifySecond();
  await loadLocal('download.cif',cif);
  await verifySecond();
  await open('el("scene-edit-structure").click()');
  await run('pick("atX",2.75); click("apply"); click("language")');
  await until('document.documentElement.lang === "fr-CA" && action("save").textContent === "Enregistrer dans Structures"');
  await check('q("#se-title").textContent === "Modifier la structure" && state().changed && coords()[0] === 2.75');
  await check('q(".se-dirty").textContent === "Non enregistré" && state().count.includes("atomes")');
  await run('click("insert");pick("kind","sheet")');
  await check('q(".se-size").textContent === "90 atomes · 87 liaisons"');
  await run('click("language")');
  await until('q(".se-size").textContent === "90 atoms · 87 bonds"');
  await run('pick("sequence","AAAAAAAAAAAAAAAAAA")');
  await check('field("length").value === "6" && q(".se-size").textContent === "90 atoms · 87 bonds"');
  await run('click("language")');
  await until('q(".se-size").textContent === "90 atomes · 87 liaisons"');
  await check('q(".se-panel").scrollWidth === q(".se-panel").clientWidth && q(".se-scroll").scrollWidth === q(".se-scroll").clientWidth');
  await run('click("cancel"); click("save")');
  await check('action("save").textContent === "Enregistrer la copie" && q(".se-footer").getBoundingClientRect().bottom <= innerHeight');
  await run('click("language")');
  await until('document.documentElement.lang === "en" && action("save").textContent === "Save copy"');
  await check('state().changed && coords()[0] === 2.75');
  await run('click("undo"); click("close")');
  console.log('Québec French editor controls, template labels, smaller window, and draft preservation passed.');
  assert.deepEqual(posts.slice(start),['/api/structures/save','/api/structures/save']);
  assert.deepEqual(dialogs,[]);
  console.log('Saved copies, duplicate rejection, search, PDB and mmCIF round trips, scoped bonds and local privacy passed.');

  // A failed save during a switch must keep the paused draft and undo
  // history. A successful retry must complete the original switch.
  const beforeSwitch = posts.length;
  await open('el("scene-edit-structure").click()');
  await run('pick("atX",2.75);click("apply")');
  const saveOnSwitch = async name => {
    await run('tab("viewer");el("viewer-cage").click()');
    await until('document.querySelector(".se-question[open] [data-field=copy]")');
    await run('document.querySelector(".se-question [data-field=copy]").value='+JSON.stringify(name)+
      ';document.querySelector(".se-question [data-field=format]").value="cif";document.querySelector(".se-question [value=save]").click()');
  };
  await saveOnSwitch(copyName);
  await until('state().open && state().error?.includes("already exists")');
  await check('coords()[0]===2.75 && state().changed && !action("undo").disabled && !el("structure-editor").inert');
  await exitWarning(true);
  await saveOnSwitch("Switched "+copyName);
  await until('!state().open && el("specimen-title").textContent==="Synthetic atomic cage"');
  assert.deepEqual(posts.slice(beforeSwitch),['/api/structures/save','/api/structures/save']);
  await exitWarning(false);
  console.log('Save before switching, naming conflict and retry passed.');

  // The standalone Results service also points at the fixture's temporary
  // root. Exercise its own asset routing, translations, and same-origin save.
  await dimensions(1550,960);
  const direct = waitFor('Page.loadEventFired');
  await call('Page.navigate',{url:'http://127.0.0.1:' + original.results + '/'});
  await direct;
  await run('(' + configurePage.toString() + ')()');
  await until('el("atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")');
  const standalone = await snapshot('complex','turn');
  await open('el("atom-complex").closest("figure").querySelector(".atom-edit-structure").click()');
  await settle();
  sameCamera(standalone,await snapshot('main'),'Standalone pose');
  await checkResultRibbon('complex');
  await run('click("language")');
  await until('action("save").textContent === "Enregistrer dans Structures"');
  await run('click("language"); click("insert");pick("kind","strand");pick("length",8);click("place")');
  await check('state().count.startsWith("2,173 atoms")');
  await exitWarning(true);
  await run('click("save");pick("copy",' + JSON.stringify('Standalone '+copyName) + ');click("save")');
  await until('state().error.startsWith("Saved to Edited structures")');
  const library = await (await fetch(origin+'/api/library')).json();
  await exitWarning(false);
  const copy = library.structures.find(item=>item.name==='Standalone '+copyName+'.cif');
  assert.equal(copy?.category,'edited');
  const view = await (await fetch(origin+'/api/view/'+copy.id)).json();
  assert.equal(view.component_bonds.filter(row=>row[2]>0).length,39);
  await run('click("close")');
  console.log('Standalone Results language, template insertion, save and library connectivity passed.');
  await call('Emulation.setTouchEmulationEnabled',{enabled:true,maxTouchPoints:5});
  await call('Emulation.setDeviceMetricsOverride',{width:707,height:823,deviceScaleFactor:2,mobile:true});
  await open('el("atom-disease").closest("figure").querySelector(".atom-edit-structure").click()');
  await checkEditTouch(call,run);
  await run('click("close")');
  await check('!state().open');
  assert.deepEqual(errors, []);
  assert.deepEqual(await fixture(), original);
}, {highPerformance: !process.argv.includes('--system-gpu')});
