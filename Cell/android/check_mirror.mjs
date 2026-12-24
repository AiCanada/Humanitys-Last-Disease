// Exercise the real Mirror HTTP server and two disposable Chromium profiles.
// The desktop is the inert workflow fixture only. No LAN listener, Tailscale
// connection, hardware pairing, application jobs, or saved user preferences.
import assert from 'node:assert/strict';
import {once} from 'node:events';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from '../../game-ui/smoke-browser.mjs';
import {relay} from '../shared.mjs';

const browser = process.argv[2], host = '127.0.0.1', desktopPort = 4183, port = 4182;
assert.ok(browser, 'Pass a Chrome or Edge binary');
const desktop = 'http://'+host+':'+desktopPort+'/', mirror = 'http://'+host+':'+port+'/';
async function checkFixture() {
  const response = await fetch(desktop+'ui-check', {redirect:'error', signal:AbortSignal.timeout(4000)});
  assert.equal(response.status,200);
  const state = await response.json();
  assert.equal(state.fixture,'two-sample-panels','Run smoke-workflows.py on 4183 first');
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

await withBrowser(browser,async local=>{
  const desk=await client(local,desktop,false);
  await desk.choose('viewer');
  await desk.selected('viewer');
  assert.equal(await desk.link(),undefined);
  assert.equal(await desk.read('document.querySelector("[data-read=desktop]")'),null);

  let online=true, roots=0, gets=0;
  const posts=[];
  const server=relay({host,phone:host,port,desktopPort,call:local.call,authorized:()=>online});
  server.on('request',req=>{
    if(req.method==='GET' && req.url==='/') roots++;
    if(req.url==='/shared-navigation') {
      if(req.method==='POST') posts.push(req.headers['x-cell-tab']);
      else gets++;
    } else if(req.method==='POST' && req.url!=='/api/directories') errors.push('Unexpected POST '+req.url);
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
    });
  } finally {
    server.close();
    server.closeAllConnections();
  }
});
