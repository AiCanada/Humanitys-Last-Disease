// Exercise the real Mirror HTTP server and two disposable Chromium profiles.
// The desktop is the inert workflow fixture only. No LAN listener, Tailscale
// connection, hardware pairing, application jobs, or saved user preferences.
import assert from 'node:assert/strict';
import {once} from 'node:events';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from '../../game-ui/smoke-browser.mjs';
import {relay} from '../shared.mjs';

const browser = process.argv[2], host = '127.0.0.1', desktopPort = 4183, port = 4182;
const preferences = process.argv.includes('--defaults');
assert.ok(browser, 'Pass a Chrome or Edge binary');
const desktop = 'http://'+host+':'+desktopPort+'/', mirror = 'http://'+host+':'+port+'/';
async function checkFixture() {
  const response = await fetch(desktop+'ui-check', {redirect:'error', signal:AbortSignal.timeout(4000)});
  assert.equal(response.status,200);
  const state = await response.json();
  assert.equal(state.fixture,'two-sample-panels','Run smoke-workflows.py on 4183 first');
  if (preferences) assert.equal(state.temporaryPreferences,true,'Use an isolated --model-store fixture');
  assert.deepEqual(state.requests,[],'Use a clean fixture with no test jobs');
}
await checkFixture();

const errors = [];
async function until(condition, message) {
  const end = Date.now()+16000;
  do {
    assert.deepEqual(errors,[]);
    if (await condition()) return;
    await delay(60);
  } while (Date.now()<end);
  assert.fail(message);
}

async function client({call,waitFor,events},url,phone) {
  const read = async expression => (await call('Runtime.evaluate',
    {expression,returnByValue:true,awaitPromise:true})).result.value;
  const active = () => read('document.querySelector("#tabs [aria-selected=true]")?.id.slice(4)');
  const selected = key => until(async()=>await active()===key,'Expected '+key+' on '+(phone?'phone':'desktop'));
  const click = key => read('document.getElementById('+JSON.stringify(key)+').click()');
  const choose = key => read(`(() => {
    const t=document.getElementById("tab-${key}");
    const pick=t.ariaExpanded==="true" && document.querySelector('.window-pick[aria-controls="${key}"]');
    if(t.ariaSelected!=="true") (pick || t).click();
  })()`);
  const link = () => read('document.getElementById("mirror-label")?.dataset.link');
  const ready = () => until(async()=>await link()==='ready','Mirror did not acknowledge the desktop');
  events.on('Runtime.exceptionThrown',e=>errors.push(e.params.exceptionDetails.text));
  await call('Runtime.enable');
  await call('Page.enable');
  await call('Emulation.setDeviceMetricsOverride',
    {width:phone?369:1366,height:phone?905:820,mobile:phone,deviceScaleFactor:1});
  const loaded = waitFor('Page.loadEventFired');
  const nav = await call('Page.navigate',{url});
  assert.equal(nav.errorText,undefined);
  await loaded;
  await until(()=>read('!!window.gameSession && !!document.querySelector("#tabs [aria-selected=true]")'),
    'Workspace did not finish loading');
  return {read,active,selected,click,choose,link,ready};
}

async function checkDefaults(desk, phone, connect, writes) {
  const value = id => 'document.getElementById('+JSON.stringify(id)+').value';
  const choose = (client,id,model) => client.read(`(() => {
    const field=document.getElementById(${JSON.stringify(id)});
    field.value=${JSON.stringify(model)};
    field.dispatchEvent(new Event("change",{bubbles:true}));
  })()`);
  const menu = id => desk.read(`(() => {
    const field=document.getElementById("model-${id}");
    return [field.value,...Array.from(field.options,o=>o.value).filter(v=>v!==field.value)];
  })()`);
  const read = async () => {
    const reply = await fetch(desktop+'api/settings',{redirect:'error',signal:AbortSignal.timeout(4000)});
    const {providers,conditionalModelUpdates} = await reply.json();
    assert.equal(conditionalModelUpdates,true);
    return ['openai','grok'].map(id=>providers.find(item=>item.id===id).selected);
  };
  const saved = client => until(()=>client.read(
    'document.getElementById("model-status").textContent==="Research model defaults saved."'
  ),'Expected a confirmed save');
  await desk.choose('power');
  await phone.selected('power');
  for (const client of [desk,phone]) {
    await until(()=>client.read('document.getElementById("model-openai")?.options.length>=3'),'Missing default menus');
  }
  const [original,local,remote] = await menu('openai');
  const [other,independent] = await menu('grok');
  assert.ok(local && remote && independent);
  assert.deepEqual(await read(),[original,other]);
  await choose(phone,'power-model-openai',remote);
  await choose(phone,'model-grok',independent);
  await choose(desk,'model-openai',local);
  await desk.click('save-models');
  await saved(desk);
  assert.deepEqual(await read(),[local,other]);
  connect(false);
  await until(async()=>await phone.link()==='lost','Expected an offline Mirror');
  await phone.click('check-models');
  await until(()=>phone.read('document.getElementById("model-status").dataset.error==="true"'),'Missing read error');
  assert.equal(await phone.read(value('model-openai')),remote);
  assert.equal(await phone.read(value('power-model-grok')),independent);
  connect(true);
  await phone.ready();
  assert.equal(writes(),0,'Reconnecting must not submit defaults');

  await phone.click('save-power-models');
  const review = 'document.getElementById("power-default-conflicts")';
  await until(()=>phone.read(review+'.querySelectorAll("fieldset").length===1'),'Expected a stale write conflict');
  assert.equal(await phone.read('document.getElementById("save-models").disabled'),true);
  assert.deepEqual(await read(),[local,other],'A conflict must reject the complete batch');
  await phone.click('check-models');
  await until(()=>phone.read('!document.getElementById("check-models").disabled'),'Check did not finish');
  assert.equal(await phone.read(review+'.hidden'),false);
  await phone.read(review+'.querySelectorAll("button")[1].click()');
  assert.equal(writes(),1,'Review is read-only until the next explicit save');
  await phone.click('save-models');
  await saved(phone);
  assert.equal(writes(),2);
  assert.deepEqual(await read(),[remote,independent]);
  await desk.click('check-power-models');
  await until(async()=>await desk.read(value('model-openai'))===remote,'Desktop still shows its previous choice');
  assert.equal(await desk.read(value('power-model-grok')),independent);
  assert.equal(writes(),2);
  console.log('Temporary defaults survived a Mirror outage. Stale batch rejected, explicit review and fresh save passed.');
}

await withBrowser(browser,async local=>{
  const desk=await client(local,desktop,false);
  await desk.choose('viewer');
  await desk.selected('viewer');
  assert.equal(await desk.link(),undefined);
  assert.equal(await desk.read('document.querySelector("[data-read=desktop]")'),null);

  let online=true, roots=0, gets=0, modelWrites=0;
  const posts=[];
  const server=relay({host,phone:host,port,desktopPort,call:local.call,authorized:()=>online});
  server.on('request',req=>{
    if(req.method==='GET' && req.url==='/') roots++;
    if(req.url==='/shared-navigation') {
      if(req.method==='POST') posts.push(req.headers['x-cell-tab']);
      else gets++;
    } else if(preferences && req.method==='POST' && req.url==='/api/models') modelWrites++;
    else if(req.method==='POST' && req.url!=='/api/directories') errors.push('Unexpected POST '+req.url);
  });
  const listening=once(server,'listening');
  server.listen(port,host);
  await listening;
  try {
    await withBrowser(browser,async remote=>{
      const phone=await client(remote,mirror,true);
      await phone.ready();
      await phone.selected('viewer');
      assert.equal(await phone.read('document.getElementById("mirror-label").textContent'),'Desktop Mirror');
      assert.equal(await phone.read('window.gameCameraHeader(968,453,515,95)'),true);
      assert.equal(await phone.read('document.getElementById("phone-connection")'),null);
      await phone.choose('results');
      await desk.selected('results');
      await phone.read('document.getElementById("report-search").value="Only on this phone"');
      assert.equal(await desk.read('document.getElementById("report-search").value'),'');
      await desk.choose('structures');
      await phone.selected('structures');
      assert.deepEqual(posts,['results']);
      console.log('Two real browser profiles, separate inputs and bidirectional loopback navigation passed.');

      // A dialog owns its window. Do not change or replay a tab behind it.
      await phone.click('session-open');
      await desk.choose('viewer');
      const before=gets;
      await until(()=>gets>=before+2,'No desktop polling');
      assert.equal(await phone.active(),'structures');
      assert.equal(await phone.read('document.getElementById("session-dialog").open'),true);
      assert.equal(await phone.read('document.activeElement.closest("dialog")?.id'),'session-dialog');
      await phone.click('session-close');
      await phone.selected('viewer');
      await desk.click('session-open');
      await phone.choose('results');
      await until(()=>posts.length===2,'Missing selection request');
      await phone.selected('viewer');
      assert.equal(await desk.active(),'viewer');
      assert.equal(await desk.read('document.getElementById("session-dialog").open'),true);
      assert.equal(await desk.read('document.activeElement.closest("dialog")?.id'),'session-dialog');
      await desk.click('session-close');
      await phone.ready();
      assert.deepEqual(posts,['results','results']);
      console.log('Both dialogs kept their original tab and focus during remote navigation.');

      const color='getComputedStyle(document.querySelector("#local-signal > span")).backgroundColor';
      const row='document.querySelector("#session-reads [data-read=desktop]")';
      const stamp=row+'.querySelector("time").dateTime';
      const retry=row+'.querySelector("button")';
      const feedback='document.getElementById("session-feedback").textContent';
      await phone.click('session-open');
      assert.equal(await phone.read(row+'.dataset.state'),'ready');
      assert.equal(await phone.read(retry+'.hidden'),true);
      const seen=Date.parse(await phone.read(stamp));
      assert.ok(Number.isFinite(seen));
      online=false;
      await until(async()=>await phone.link()==='lost','No loss indication');
      assert.equal(await phone.read(color),'rgb(255, 211, 78)');
      assert.equal(await phone.read(row+'.dataset.state'),'error');
      assert.equal(await phone.read(retry+'.hidden'),false);
      assert.match(await phone.read(feedback),/trying to reconnect/);
      const last=await phone.read(stamp);
      assert.ok(Date.parse(last)>=seen);
      await phone.read(retry+'.focus()');
      assert.equal(await phone.read('document.activeElement==='+retry),true);
      await phone.read(retry+'.click()');
      await until(async()=>await phone.link()==='lost','Retry claimed a disconnected desktop was ready');
      assert.equal(await phone.read(stamp),last,'A failed check cannot move the last successful read');
      assert.equal(await phone.read('document.activeElement.id'),'session-close');
      await desk.choose('results');
      online=true;
      await phone.read(retry+'.click()');
      await phone.ready();
      assert.equal(await phone.read(row+'.dataset.state'),'ready');
      assert.equal(await phone.read(retry+'.hidden'),true);
      assert.doesNotMatch(await phone.read(feedback),/reconnect/);
      assert.equal(await phone.active(),'viewer','Keep the dialog and underlying panel during retry');
      await phone.click('session-close');
      await phone.selected('results');
      assert.equal(await phone.read(color),'rgb(0, 255, 72)');
      assert.equal(await phone.read('document.getElementById("report-search").value'),'Only on this phone');

      const previous=roots;
      server.revoke();
      await until(()=>roots>previous,'Missing session renewal');
      await phone.ready();
      assert.equal(roots,previous+1);
      assert.equal(await phone.read('document.getElementById("report-search").value'),'Only on this phone');
      await desk.choose('viewer');
      await phone.selected('viewer');
      assert.deepEqual(posts,['results','results']);
      assert.deepEqual(errors,[]);
      await checkFixture();
      console.log('Relay loss, read-only retries, focus, timestamps and cookie renewal passed without replay or job requests.');
      if (preferences) {
        assert.equal(modelWrites,0);
        await checkDefaults(desk,phone,next=>{online=next;},()=>modelWrites);
        assert.deepEqual(errors,[]);
        await checkFixture();
      }
    });
  } finally {
    server.close();
    server.closeAllConnections();
  }
});
