// Run only with smoke-editor.py and a fresh temporary profile. Exercise
// actual document controls and disk-backed IndexedDB across browser processes.
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {join} from 'node:path';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from './smoke-browser.mjs';

const [, , binary, port='4194'] = process.argv;
assert.ok(binary && /^\d+$/.test(port),'Usage: node smoke-recovery.mjs <browser> [fixture port]');
const origin = 'http://127.0.0.1:'+port;
const verify = async()=> (await fetch(origin+'/editor-test-fixture')).json();
const fixture = await verify();
assert.ok(fixture.temporary && fixture.source && Number.isInteger(fixture.results),'Use smoke-editor.py');
const example = [
  'HEADER    RECOVERY TEST',
  'HETATM    1  C1  CAG A   1       0.000   0.000   0.000  1.00 20.00           C  ',
  'HETATM    2  C2  CAG A   1       1.500   0.000   0.000  1.00 20.00           C  ',
  'HETATM    3  C3  CAG A   1       0.000   1.500   0.000  1.00 20.00           C  ',
  'CONECT    1    2    3',
  'END','',
].join('\n');
const recordName='Recovery fixture '+Date.now();
const posts=[];
const sourceName='same-file.pdb';

function controls(){
  const root = () => window.subject || window;
  const doc = () => root().document;
  const q = selector => doc().querySelector(selector);
  const se = selector => q('#structure-editor '+selector);
  const box = () => se('.se-recovery');
  const state = () => box()?.dataset.state;
  const field = key => se('[data-field="'+key+'"]');
  const click = key => {
    const target=se('[data-recovery="'+key+'"]') || se('[data-action="'+key+'"]');
    if(!target || target.disabled || target.hidden)throw Error('Unavailable '+key+' in '+state());
    for(let node=target.parentElement;node;node=node.parentElement)if(node.tagName==='DETAILS')node.open=true;
    target.click();
  };
  const tab = id => {
    const button = q('#tab-'+id);
    if(button.ariaExpanded!=='true') button.click();
    else if(button.ariaSelected!=='true')q('.window-pick[aria-controls="'+id+'"]').click();
  };
  const load = (name,content) => {
    tab('structures');
    const w=root(), list=new w.DataTransfer();
    list.items.add(new w.File([content],name));
    q('#structure-file').files=list.files;
    q('#structure-file').dispatchEvent(new w.Event('change'));
  };
  const change = x => { field('atX').value=x;click('apply'); };
  const status = () => ({
    state:state(),x:field('atX')?.valueAsNumber, selected:se('.se-selected')?.textContent,
    history:se('.se-steps')?.textContent,guarded:!root().dispatchEvent(new Event('beforeunload',{cancelable:true})),
    message:se('.se-status')?.textContent,note:se('.se-recovery-note')?.textContent,
    dirty:se('.se-dirty') && !se('.se-dirty').hidden,visible:!!box()?.open,
    viewer:q('#stage')?.dataset.mode,canEdit:!q('#scene-edit-structure')?.disabled,
    structure:q('#structure-status')?.textContent,viewerStatus:q('#viewer-status')?.textContent,
    reads:[...doc().querySelectorAll('[data-read]')].map(e=>[e.dataset.read,e.dataset.state]),
  });
  const count = async()=> {
    if(!(await indexedDB.databases()).some(item=>item.name==='human-editor-recovery'))return [-1,-1];
    const db=await new Promise((resolve,reject)=>{
      const r=indexedDB.open('human-editor-recovery');
      r.onerror=()=>reject(r.error); r.onsuccess=()=>resolve(r.result);
    });
    const tx=db.transaction(['heads','changes']);
    const pending=['heads','changes'].map(k=>tx.objectStore(k).count());
    await new Promise((resolve,reject)=>{tx.oncomplete=resolve;tx.onabort=reject;});
    db.close();
    return pending.map(r=>r.result);
  };
  Object.assign(window,{q,se,state,statusReport:status,click,load,change,tab,field,countRecords:count});
}

async function harness({call,events,send,waitFor}) {
  const errors=[], dialogs=[];
  let attached=true;
  events.on('Runtime.exceptionThrown',({params:{exceptionDetails:e}})=>errors.push(e.exception?.description||e.text));
  events.on('Runtime.consoleAPICalled',({params:e})=>{
    if(e.type==='error')errors.push(e.args.map(arg=>arg.value||arg.description).join(' '));
  });
  events.on('Network.requestWillBeSent',({params:{request}})=>{
    if(request.method!=='POST')return;
    const path=new URL(request.url).pathname;
    // The temporary library attaches to one existing Results form at startup.
    if(!attached && request.url===origin+'/api/workflow' && request.postData==='{"owner":"disease"}') {
      attached=true;
      return;
    }
    if(path==='/api/directories' && !/same-file|RECOVERY TEST|HETATM/.test(request.postData||''))return;
    posts.push(path);
  });
  events.on('Page.javascriptDialogOpening',({params:e})=>{
    const expected=dialogs.shift();
    if(!expected || !expected.test(e.message))errors.push('Unexpected browser dialog '+e.type);
    send('Page.handleJavaScriptDialog',{accept:!!expected});
  });
  for(const domain of ['Runtime','Network','Page'])await call(domain+'.enable');
  await call('Emulation.setDeviceMetricsOverride',{width:1410,height:860,deviceScaleFactor:1,mobile:false});
  const run=async expression=>(await call('Runtime.evaluate',{expression,userGesture:true,returnByValue:true,
    awaitPromise:true},32000)).result.value;
  const until=async expression=>{
    const start=Date.now();
    do {
      if(await run('!!('+expression+')'))return;
      await delay(50);
    } while(Date.now()-start<15500);
    assert.fail(expression+' timed out\n'+JSON.stringify(await run('statusReport()'))+'\n'+errors.join('\n'));
  };
  const go=async url=>{
    if(url===origin+'/'){
      assert.equal(attached,true,'Each main-page load must attach once before the next navigation');
      attached=false;
    }
    const ready=waitFor('Page.loadEventFired');
    await call('Page.navigate',{url});
    await ready;
    await run('('+controls.toString()+')()');
  };
  const open=async (source=example,name=sourceName)=>{
    await until('q("#scene-edit-structure") && !q("#scene-edit-structure").disabled');
    await run('load('+JSON.stringify(name)+','+JSON.stringify(source)+')');
    await until('q("#specimen-title").textContent==='+JSON.stringify(name)+' && !q("#scene-edit-structure").disabled');
    await run('tab("viewer");q("#scene-edit-structure").click()');
    await until('state() && state()!=="checking"');
  };
  const state=async (s,expected={})=>{
    await until('state()==='+JSON.stringify(s));
    const info=await run('statusReport()');
    for(const [key,value] of Object.entries(expected))assert.deepEqual(info[key],value,JSON.stringify(info));
    return info;
  };
  const clean=()=>{
    assert.equal(attached,true);
    assert.deepEqual(dialogs,[]);
    assert.deepEqual(errors,[]);
  };
  await go(origin+'/');
  return {run,until,state,dialogs,clean,open,go};
}

const camera = run=>run(`(()=>{
  const viewer=q("#molecule canvas")._3dmol_viewer;
  return {pose:viewer.getView().map(n=>+n.toFixed(4)),scope:field("scope").value,
    last:se(".se-selected").textContent,center:["atX","atY","atZ"].map(k=>field(k).valueAsNumber),
    settings:["style","projection","lighting"].map(k=>k==="style"?se("[data-style][aria-pressed=true]").dataset.style:
      se("[data-view="+k+"]").value),selection:q("#stage .se-readout").textContent};
})()`);
let restartCamera;

async function create(browser) {
  const {run,open,state,until,clean}=await harness(browser);
  await open();
  await state('off',{dirty:false,guarded:false});
  await run('change(1.125)');
  await state('off',{dirty:true,guarded:true});
  assert.deepEqual(await run('countRecords()'),[-1,-1],'No recovery DB before opt-in');
  await run('click("enable")');
  await state('stored',{x:1.125});
  await run('click("next");change(3.25);change(4.125);click("undo")');
  const stored=await state('stored',{dirty:true,x:3.25,history:'Undo 2  ·  Redo 1',guarded:true});
  assert.match(stored.selected,/C2/);
  await run(`se("[data-style=ball]").click();
    for(const [k,v] of [["projection","orthographic"],["lighting","dramatic"]]){
      const node=se("[data-view="+k+"]");
      node.value=v;node.dispatchEvent(new Event("input",{bubbles:true}));
    }
    se("[data-camera=left]").click();q("#zoom-in").click();`);
  await delay(520);
  await state('stored');
  restartCamera=await camera(run);
  assert.deepEqual(restartCamera.settings,["ball","orthographic","dramatic"]);
  assert.deepEqual(await run('countRecords()'),[1,1]);
  await run('tab("machines")');
  await until('q("#workspace").dataset.draft==="paused"');
  assert.deepEqual(posts,[]);
  clean();
  console.log('Recovery was off until requested. A committed draft and history survived a pause without an upload.');
}

async function recover(browser) {
  const {run,open,state,until,dialogs,clean,go}=await harness(browser);
  await open(example.replace('RECOVERY TEST','DIFFERENT TEST'));
  await state('off',{dirty:false,x:0});
  await run('click("close")');
  await open(example,'renamed.pdb');
  await state('found',{visible:true,dirty:false,x:0});
  await run('click("recover")');
  const info=await state('stored',{x:3.25,history:'Undo 2  ·  Redo 1',dirty:true,guarded:true});
  assert.match(info.selected,/C2/);
  await delay(480);
  assert.deepEqual(await camera(run),restartCamera,'Restored the camera, lighting, selection and projection after restarting');
  await run('se(".se-history").open=true');
  await until('field("checkpoint").options.length===4');
  const choose=async (key,n)=>{
    await run(`field("${key}").value="${n}";
      field("${key}").dispatchEvent(new Event("input",{bubbles:true}));`);
  };
  await choose("timeline",1);
  await state("stored",{x:3.25,history:'Undo 2  ·  Redo 1'});
  assert.equal(await run('field("checkpoint").value'),"1");
  await run('click("jump")');
  await state("stored",{history:'Undo 1  ·  Redo 2'});
  await choose("checkpoint",3);
  await run('click("jump")');
  await state("stored",{x:4.125,history:'Undo 3  ·  Redo 0'});
  await choose("checkpoint",2);
  await run('click("jump");se(".se-history").open=false');
  await state("stored",{x:3.25,history:'Undo 2  ·  Redo 1'});
  assert.deepEqual(await camera(run),restartCamera);
  console.log('Recovered history navigation, selection, camera and reversibility passed.');
  await run('click("redo")');
  await state('stored',{x:4.125});
  await run('click("undo");click("undo");click("next")');
  await state('stored',{history:'Undo 1  ·  Redo 2'});
  assert.deepEqual(posts,[]);
  console.log('Cold restart, changed content, renamed file, ordered selection, undo and redo passed.');

  // The first window must not overwrite or erase an explicitly restored copy
  // in the second. Both windows retain their own in-memory edits.
  await run('window.subject=window.open("/","_blank"); !!window.subject');
  await open();
  await state('found',{visible:true});
  await run('click("recover")');
  await state('stored');
  await run('change(7.375)');
  await state('stored',{x:7.375});
  await run('window.sibling=window.subject; window.subject=null; change(8.75)');
  assert.match((await state('failed',{x:8.75,dirty:true,guarded:true})).note,/Another window/);
  dialogs.push(/Discard all edits/);
  await run('click("discard")');
  await until('!se(".se-recovery")');
  assert.deepEqual(await run('countRecords()'),[1,1]);
  await run('window.subject=window.sibling;void 0');
  await state('stored',{x:7.375,guarded:true});
  await run('click("undo");click("undo")');
  await state('ready',{dirty:false,guarded:false});
  assert.deepEqual(await run('countRecords()'),[0,0]);
  await run('click("close"); window.sibling.close();window.subject=null');
  console.log('A stale writer could neither replace nor erase the newer draft. Undo to clean removed both records.');

  await open(example,'third.pdb');
  await run('click("enable")');
  await state('ready');
  await run('change(0.75)');
  await state('stored');
  await run('click("save");field("copy").value='+JSON.stringify(recordName)+';click("save")');
  await state('off',{dirty:false,guarded:false});
  assert.deepEqual(await run('countRecords()'),[0,0]);
  assert.deepEqual(posts,['/api/structures/save']);
  await run('click("close")');
  await until('!se(".se-recovery")');
  await open(example,'fourth.pdb');
  await run('click("enable")');
  await state('ready');
  await run('change(5.25)');
  await state('stored');
  dialogs.push(/Discard all edits/);
  await run('change(6.25);click("discard")');
  await until('!se(".se-recovery")');
  assert.deepEqual(await run('countRecords()'),[0,0]);
  console.log('A confirmed save and discard during a pending write removed both parts of the local draft.');

  await open(example,'quota.pdb');
  await run('window.realPut=IDBObjectStore.prototype.put; IDBObjectStore.prototype.put=function(...args){'+
    'if(this.name==="changes") throw new DOMException("Fixture","QuotaExceededError");return realPut.apply(this,args)};'+
    'click("enable")');
  await state('ready');
  await run('change(4.25)');
  assert.match((await state('failed',{x:4.25,guarded:true})).note,/storage is full/);
  assert.deepEqual(await run('countRecords()'),[0,0]);
  await run('IDBObjectStore.prototype.put=window.realPut;click("retry")');
  await state('stored',{x:4.25});
  dialogs.push(/Delete this local/);
  await run('click("disable")');
  await state('off',{dirty:true,x:4.25,guarded:true});
  assert.deepEqual(await run('countRecords()'),[0,0]);
  dialogs.push(/Discard all edits/);
  await run('click("discard")');
  await until('!se(".se-recovery")');
  console.log('Simulated quota failure rolled back the metadata. Retry and opt-out preserved the working copy.');

  const keep = async()=>{
    await run('click("close")');
    await until('q(".se-question[open] [value=keep]")');
    await run('q(".se-question [value=keep]").click()');
  };
  await open();
  await state("off");
  await run(`change(2.25); click("next"); change(6.25); click("undo");
    field("scope").value="multiple"; field("scope").dispatchEvent(new Event("input",{bubbles:true}));
    click("next"); se("[data-style=ball]").click();
    for(const [k,v] of [["projection","orthographic"],["lighting","dramatic"]]){
      const node=se("[data-view="+k+"]");
      node.value=v;node.dispatchEvent(new Event("input",{bubbles:true}));
    }
    se("[data-camera=right]").click(); q("#zoom-in").click();q("#zoom-in").click();`);
  await delay(500);
  const originalCamera=await camera(run);
  assert.deepEqual(originalCamera.settings,["ball","orthographic","dramatic"]);
  assert.match(originalCamera.selection,/2 selected/);
  // Save in this disposable profile. The file picker must receive the
  // browser's own download, including the format and name it chose.
  await browser.call("Browser.setDownloadBehavior",{behavior:"allow",downloadPath:browser.profile,eventsEnabled:true});
  const pending = browser.waitFor("Browser.downloadWillBegin");
  await run('click("export")');
  const {params:{suggestedFilename}} = await pending;
  assert.equal(suggestedFilename,"working-copy.human-draft.json");
  const path = join(browser.profile,suggestedFilename);
  let payload;
  for (let retry=0;retry<=100;retry++) {
    try { payload = await readFile(path,"utf8"); break; }
    catch (error) { if (error.code!=="ENOENT" || retry===100) throw error; }
    await delay(100);
  }
  assert.equal(JSON.parse(payload).format,"human-editor-draft");
  assert.doesNotMatch(payload,/RECOVERY TEST|HETATM|127\.0\.0\.1|blob:/);
  await keep();
  await until('!se(".se-recovery")');
  assert.deepEqual(await run('countRecords()'),[1,1]);
  await open(example,'revisit.pdb');
  await state('found',{dirty:false});
  assert.deepEqual(await run('[...se(".se-recovery-summary").querySelectorAll("b")].map(n=>n.textContent)'),["1","1","2"]);
  await browser.call("Page.setInterceptFileChooserDialog",{enabled:true});
  try {
    const chooser = browser.waitFor("Page.fileChooserOpened");
    await run('click("import")');
    const {params:{backendNodeId}} = await chooser;
    await browser.call("DOM.setFileInputFiles",{backendNodeId,files:[path]});
  } finally {
    await browser.call("Page.setInterceptFileChooserDialog",{enabled:false});
  }
  await until('se(".se-status").textContent.includes("draft restored")');
  await state("found",{dirty:true,guarded:true,history:'Undo 1  ·  Redo 1'});
  await delay(450);
  assert.deepEqual(await camera(run),originalCamera);
  await run('click("redo")');
  await state("found",{history:'Undo 2  ·  Redo 0'});
  assert.deepEqual(await run("countRecords()"),[1,1]);
  console.log("Transferred draft retained camera, scope, selection and redo without replacing the browser draft.");
  dialogs.push(/Replace the current working copy/);
  await run('click("recover")');
  await state("stored",{dirty:true,guarded:true,history:'Undo 1  ·  Redo 1'});
  await delay(450);
  assert.deepEqual(await camera(run),originalCamera);
  // Only small metadata should change when turning a saved draft.
  await run(`window.writes={heads:0,changes:0};IDBObjectStore.prototype.put=function(...args){
    if(Object.hasOwn(writes,this.name))writes[this.name]++;return realPut.apply(this,args)};
    se("[data-camera=left]").click();`);
  await until('writes.heads>0');
  await state("stored");
  assert.equal(await run('writes.changes'),0);
  const previousWrites=await run('writes.heads');
  await run('click("clear");click("next");click("next")');
  await state("stored");
  const revisedSelection=await camera(run);
  assert.notEqual(revisedSelection.last,originalCamera.last);
  assert.notDeepEqual(revisedSelection.center,originalCamera.center);
  assert.match(revisedSelection.selection,/2 selected/);
  assert.ok(await run('writes.heads')>previousWrites);
  assert.equal(await run('writes.changes'),0,'Selecting atoms should not copy the edit history');
  await run('IDBObjectStore.prototype.put=realPut');
  dialogs.push(/.*/);
  await go(origin+'/');
  await open();
  await state("found");
  await run('click("recover")');
  await state("stored",{dirty:true,guarded:true,history:'Undo 1  ·  Redo 1'});
  await delay(450);
  assert.deepEqual(await camera(run),revisedSelection);
  console.log('Changed selection and camera survived reload with no history rewrite.');
  await run('window.realPut=IDBObjectStore.prototype.put;se(".se-recovery-remember").click()');
  dialogs.push(/Discard all edits/);
  await run('click("discard")');
  await until('!se(".se-recovery")');
  await open();
  await state('ready');
  await run('change(3.125)');
  await state("stored",{dirty:true,guarded:true});
  await run(`IDBObjectStore.prototype.put=function(...args){
    if(this.name==="changes")throw new DOMException("Fixture","QuotaExceededError");
    return realPut.apply(this,args)};`);
  await keep();
  await until('state()==="failed" && statusReport().message.includes("could not be confirmed")');
  await state("failed",{x:3.125,dirty:true,guarded:true});
  await run('IDBObjectStore.prototype.put=realPut;click("retry")');
  await state("stored");
  dialogs.push(/Delete this local/);
  await run('click("disable")');
  await state("off");
  dialogs.push(/Discard all edits/);
  await run('click("discard")');
  await until('!se(".se-recovery")');
  await open();
  await state("off");
  await run('se(".se-history").open=true;for(let i=1;i<=255;i++)change(i/8)');
  await until('field("step").max==="255" && !field("step").hidden');
  assert.equal(await run('field("checkpoint").options.length'),0);
  await choose("step",256);
  assert.equal(await run('se("[data-action=jump]").disabled'),true);
  await choose("step",38);
  await run('click("jump")');
  await state("off",{x:38/8,history:'Undo 38  ·  Redo 217'});
  await choose("timeline",255);
  await run('click("jump")');
  await state("off",{x:255/8,history:'Undo 255  ·  Redo 0'});
  await choose("step",0);
  await run('click("jump")');
  await state("off",{x:0,dirty:false,guarded:false,history:'Undo 0  ·  Redo 255'});
  await run('click("close")');
  await until('!se(".se-recovery")');
  assert.deepEqual(await run('countRecords()'),[0,0]);
  assert.deepEqual(posts,['/api/structures/save']);
  console.log('Keep draft restored the camera, style, scope, selection and both histories. View-only writes, remembered opt-in and failed close passed.');

  // Exercise the independent standalone Results origin and its own catalog.
  const standalone='http://127.0.0.1:'+fixture.results+'/';
  const direct=async()=>{
    await go(standalone);
    const button='q("#atom-complex")?.closest("figure").querySelector(".atom-edit-structure:enabled")';
    await until(button);
    await run(button+'.click()');
  };
  await direct();
  await state('off');
  await run('click("language")');
  await until('se("[data-recovery=enable]").textContent.includes("Activer")');
  await run('click("enable")');
  await state('ready');
  await run('change(1.9375)');
  await state('stored');
  assert.deepEqual(await run('countRecords()'),[1,1]);
  dialogs.push(/.*/);
  await direct();
  await state('found');
  assert.equal(await run('se("[data-recovery=recover]").textContent'),'Récupérer le brouillon');
  await run('click("recover")');
  await state('stored',{x:1.9375,dirty:true,guarded:true});
  // A broken optional summary or view must not block valid history.
  await delay(450);
  assert.equal(await run(`(async()=>{
    const db=await new Promise((resolve,reject)=>{
      const opening=indexedDB.open('human-editor-recovery');
      opening.onsuccess=()=>resolve(opening.result);opening.onerror=()=>reject(opening.error);
    });
    const tx=db.transaction("heads","readwrite");
    const row=tx.objectStore("heads").openCursor();
    row.onsuccess=()=>row.result.update({...row.result.value,time:1e23,redo:null,
      ids:["missing"],view:{style:null,pose:[]}});
    await new Promise((resolve,reject)=>{tx.oncomplete=resolve;tx.onabort=reject;});
    db.close();return true;
  })()`),true);
  dialogs.push(/.*/);
  await direct();
  await state('found');
  assert.equal(await run('se(".se-recovery-summary").hidden && se(".se-recovery-date").hidden'),true);
  await run('click("recover")');
  await state('stored',{x:1.9375,dirty:true,guarded:true});
  dialogs.push(/Abandonner/);
  await run('click("discard")');
  await until('!q("dialog#structure-editor[open]")');
  assert.deepEqual(await run('countRecords()'),[0,0]);
  assert.deepEqual(posts,['/api/structures/save']);
  clean();
  console.log('Standalone Results, French strings, reload, restore, discard and network isolation passed.');
}
if (!process.argv.includes('--kill-only')) {
  await withBrowser(binary,create,{afterRestart:recover,highPerformance:true});
  assert.equal((await verify()).source,fixture.source);
}

let placed = null;
let dragged = null;
async function killUnstored(session) {
  const {run,open,state,until,clean}=await harness(session);
  await open(example,'kill-check.pdb');
  await state('off',{dirty:false,guarded:false});
  await run('change(1.125)');
  await state('off',{dirty:true,guarded:true});
  assert.deepEqual(await run('countRecords()'),[-1,-1],'No recovery DB before opt-in');
  assert.notEqual(await run('localStorage.getItem("human-enable-editor-recovery")'),'on');
  await run('click("enable")');
  const stored=await state('stored',{x:1.125,dirty:true,guarded:true,history:'Undo 1  ·  Redo 0'});
  placed=await run('[field("atX").valueAsNumber,field("atY").valueAsNumber,field("atZ").valueAsNumber]');
  const point=await run(`(() => {
    click("move");
    const canvas=q("#molecule canvas");
    const rect=canvas.getBoundingClientRect();
    return {x:rect.left+rect.width/2,y:rect.top+rect.height/2,w:rect.width,h:rect.height,
      mode:q(".se-drawing")?.dataset.mode};
  })()`);
  assert.equal(point.mode,'move',JSON.stringify(point));
  assert.ok(point.w>40 && point.h>40,JSON.stringify(point));
  const pointer=async (type,x,y,buttons)=>session.call('Input.dispatchMouseEvent',{
    type,x,y,button:'left',buttons,clickCount:1});
  await pointer('mousePressed',point.x,point.y,1);
  await pointer('mouseMoved',point.x+64,point.y+36,1);
  await until(`(function(){
    const now=[field("atX").valueAsNumber,field("atY").valueAsNumber,field("atZ").valueAsNumber];
    const was=${JSON.stringify(placed)};
    return state()==="stored" && now.some((n,i)=>n!==was[i]);
  })()`);
  dragged=await run('[field("atX").valueAsNumber,field("atY").valueAsNumber,field("atZ").valueAsNumber]');
  assert.equal(await run('state()'),'stored');
  assert.notDeepEqual(dragged,placed);
  assert.deepEqual(await run('countRecords()'),[1,1]);
  assert.match(stored.selected,/C/);
  clean();
  session.stop();
}
async function keptStored(session) {
  const {run,open,state,clean}=await harness(session);
  await open(example,'kill-check.pdb');
  await state('found',{visible:true,dirty:false});
  await run('click("recover")');
  await state('stored',{x:1.125,dirty:true,guarded:true,history:'Undo 1  ·  Redo 0'});
  const restored=await run('[field("atX").valueAsNumber,field("atY").valueAsNumber,field("atZ").valueAsNumber]');
  assert.deepEqual(restored,placed);
  assert.notDeepEqual(restored,dragged);
  assert.notEqual(await run('localStorage.getItem("human-enable-editor-recovery")'),'on');
  clean();
  console.log('A process kill during an unstored drag kept the stored draft and dropped the drag.');
}
await withBrowser(binary,killUnstored,{afterRestart:keptStored,highPerformance:true});
