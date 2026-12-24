// Run through check_layout.py --pair. Use real APK resources, the Mirror client
// and two disposable browser profiles. All writes terminate in the fixture.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from '../../game-ui/smoke-browser.mjs';
import {mirrorPage} from '../shared.mjs';
import {checkCutout, checkIndicator, inventories} from './check_header.mjs';
import {touchCamera} from './check_camera.mjs';

const [, , browser, port] = process.argv;
assert.ok(browser && /^\d+$/.test(port) && Number(port) > 1024 && Number(port) < 65536);
const resources = 'http://127.0.0.1:' + port;
const sync = readFileSync(new URL('../shared/sync.js', import.meta.url));
const icon = readFileSync(new URL('../shared/mirror-180.png', import.meta.url));
const failures = [], posts = [];
let tab = 'home', expired = false, renewals = 0, reads = 0;

async function until(test, message) {
  const deadline = Date.now() + 15000;
  while (!await test()) {
    assert.deepEqual(failures, []);
    if (Date.now() > deadline) throw Error(message);
    await delay(100);
  }
}

async function workspace({call, events, send, waitFor}, mirror) {
  const origin = 'http://127.0.0.1:' + (mirror ? '4182' : '4184');
  let releaseStatus;
  const pendingStatus = new Promise(resolve=>{ releaseStatus = resolve; });
  const evaluate = async expression => {
    const result = await call('Runtime.evaluate', {expression, returnByValue:true, awaitPromise:true});
    assert.ok(!result.exceptionDetails, result.exceptionDetails?.text);
    return result.result.value;
  };
  events.on('Runtime.exceptionThrown', ({params}) => failures.push(params.exceptionDetails.text));
  events.on('Fetch.requestPaused', async ({params:{requestId, request}}) => {
    const reply = (value, mime = 'application/json', responseCode = 200, extra = []) => {
      const data = Buffer.isBuffer(value) ? value : Buffer.from(JSON.stringify(value));
      send('Fetch.fulfillRequest', {requestId, responseCode, body: data.toString('base64'),
        responseHeaders: [{name:'Content-Type', value:mime}, {name:'Cache-Control',value:'no-store'}, ...extra]});
    };
    const url = new URL(request.url);
    const path = url.pathname, post = request.method === 'POST';
    try {
      assert.equal(url.origin, origin, 'Request crossed workspace boundaries');
      assert.ok(post || request.method === 'GET');
      if (mirror && path === '/shared-navigation.js') return reply(sync, 'application/javascript');
      if (mirror && path === '/mirror-180.png') return reply(icon, 'image/png');
      if (mirror && path === '/shared-navigation') {
        if (expired) return reply({}, 'application/json', 403, [{name:'X-Cell-Session', value:'expired'}]);
        if (post) tab = request.headers['X-Cell-Tab'];
        return reply({tab});
      }
      if (!mirror && path === '/api/phone-engine/test' && post) posts.push(JSON.parse(request.postData));
      else if (!mirror && path === '/api/phone-engine' && !post) {
        reads++;
        await pendingStatus;
      }
      else {
        assert.ok(!path.startsWith('/shared-navigation') && !path.startsWith('/api/phone-engine'));
        assert.ok(!post || path === '/api/directories', 'Unexpected submission to ' + path);
        if (Object.hasOwn(inventories,path)) return reply(inventories[path]);
        if (path === '/api/machines') return reply({system:mirror ? 'Desktop' : 'Phone CPU', processors:4, hosts:[]});
        if (path.startsWith('/api/') && !['/api/locale/fr-CA','/api/ai/presets'].includes(path)) return reply({});
        const index = mirror && path === '/';
        const file = await fetch(resources + (mirror ? '/desktop-fixture' : '') + path, {
          redirect:'error', signal:AbortSignal.timeout(12000),
        });
        if (path === '/favicon.ico' && !file.ok) return reply({}, 'text/plain', 404);
        assert.ok(file.ok, 'Missing fixture ' + path);
        if (index && expired) { expired = false; renewals++; }
        const body = index ? Buffer.from(mirrorPage(await file.text())) : Buffer.from(await file.arrayBuffer());
        return reply(body, file.headers.get('content-type'));
      }
      const test = posts.length ? {state:'running', requestedResidues:100, elapsedSeconds:20} : {state:'idle'};
      reply({mode:'phone-cpu', architecture:'aarch64', threads:4, test});
    } catch (err) {
      const code = err.cause?.code || err.name;
      failures.push((mirror ? 'Mirror' : 'Standalone')+' '+request.method+' '+path+' ('+code+'): '+err.message);
      reply({}, 'text/plain', 400);
    }
  });
  await call('Runtime.enable');
  await call('Page.enable');
  await call('Emulation.setDeviceMetricsOverride', {width:369, height:905, mobile:true, deviceScaleFactor:1});
  await call('Fetch.enable', {patterns:[{urlPattern:'*'}]});
  const load = async () => {
    const loaded = waitFor('Page.loadEventFired');
    await call('Page.navigate', {url:origin + '/'});
    await loaded;
  };
  await load();
  if (!mirror) {
    if (await evaluate('!!document.getElementById("device-backup")')) {
      await until(()=>evaluate('!document.querySelector("#workspace[data-starting]")'),'Interface did not start');
      const state=await evaluate(`(() => {
        const button=document.getElementById('phone-connection');
        return [button.dataset.cpu,getComputedStyle(button,'::before').backgroundColor];
      })()`);
      assert.deepEqual(state,['checking','rgb(144, 169, 175)'],'The interface alone cannot indicate CPU readiness');
    }
    releaseStatus();
  }
  const headers=[];
  async function header() {
    const modern = mirror || await evaluate('!!document.getElementById("device-backup")');
    if (!modern) return;
    const name = mirror ? 'Desktop Mirror' : 'Cell CPU';
    const sizes = [[320,640],[369,869],[707,823],[823,707],[869,369],[369,905]];
    // Exercise both sides of the single-row and compact session breakpoints.
    const intermediate = [561,650,651,800,801,975,976,1006,1024,1130,1131,1240].map(w=>[w,768]);
    for (const [width,height] of [...intermediate,...sizes]) {
      if (width===561 || width===320) {
        await evaluate('gameLocale.select('+JSON.stringify(width===561?'fr-CA':'en')+')');
        assert.equal(await evaluate('document.documentElement.lang'),width===561?'fr-CA':'en');
      }
      await call('Emulation.setDeviceMetricsOverride', {width,height,mobile:true,deviceScaleFactor:1});
      await evaluate('document.fonts.ready.then(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r(true)))))');
      const state = await evaluate(`(() => {
        const q=s=>document.querySelector(s);
        const target=q("${mirror?'#mirror-label':'#phone-connection span'}"), box=q("${mirror?'#local-signal':'#phone-connection'}");
        if(!target) return null;
        const b=box.getBoundingClientRect(), t=target.getBoundingClientRect(), style=getComputedStyle(target);
        const langs=q("#en-short"), ref=getComputedStyle(langs);
        const theme=q("#theme-switch").getBoundingClientRect();
        const languages=q("#language-switch").getBoundingClientRect();
        const title=q(".workspace-title").getBoundingClientRect();
        const head=q(".masthead").getBoundingClientRect();
        const row=q(".session-tools").getBoundingClientRect();
        const words=document.createRange();
        words.selectNodeContents(target);
        const lines=Array.from(words.getClientRects()).filter(r=>r.width>0);
        const stacked=innerWidth<=800 && innerHeight>=600;
        const fits=el=>{
          const r=el.getBoundingClientRect();
          return r.width<1 || r.right<=b.left+1 || r.left>=b.right-1 || r.bottom<=b.top+1 || r.top>=b.bottom-1;
        };
        return {
          geometry:[head,q('.brand').getBoundingClientRect(),title,row,b,languages,theme].map(
            r=>[r.left,r.top,r.width,r.height]),
          name:target.textContent, matches:["fontSize","fontWeight","fontFamily"].every(k=>style[k]===ref[k]),
          visible:t.width>0 && t.height>0 && t.left>=b.left && t.right<=b.right && t.top>=b.top && t.bottom<=b.bottom &&
            target.scrollWidth<=target.clientWidth+1 && b.right<=innerWidth && b.top>=0,
          clear:theme.right<=innerWidth && [".wordmark",".brand p",".workspace-title",".language-switch","#theme-switch"].every(s=>fits(q(s))),
          aligned:[languages,theme].every(r=>r.top===b.top && r.bottom===b.bottom),
          size:parseFloat(style.fontSize), twoLines:lines.length===2 && lines[1].top>lines[0].top &&
            t.height<=b.height && b.width<=62 && b.height<=34,
          compact:!stacked || (title.top>=row.bottom && title.top-row.bottom<=6.1 &&
            title.top>=q(".brand p").getBoundingClientRect().bottom && title.bottom<head.bottom &&
            head.bottom<=73 && row.top>=6 && row.height>=33),
          product:q(".brand p").textContent, opposite:!!q("${mirror?'#phone-connection':'#mirror-label'}")
        };
      })()`);
      const detail = name+' '+width+' × '+height+' '+JSON.stringify(state);
      assert.equal(state?.name,name,detail);
      assert.ok(state.compact,detail);
      assert.ok(state.twoLines,detail);
      assert.ok(state.aligned,detail);
      assert.equal(state.size,mirror?9:9.9,detail);
      assert.equal(state.product,'High Utility Molecular Affinity Nexus');
      assert.ok(state.visible && state.clear && !state.opposite, detail);
      if(!mirror) assert.ok(state.matches, detail);
      headers.push({width,height,geometry:state.geometry});
    }
  }
  await header();
  if (mirror || await evaluate('!!document.getElementById("device-backup")')) {
    await checkIndicator(evaluate,until,mirror);
    headers.push(await checkCutout(evaluate,[968,453,515,95]));
    await call('Emulation.setDeviceMetricsOverride',{width:320,height:872,mobile:true,deviceScaleFactor:1});
    headers.push(await checkCutout(evaluate,[840,389,451,82]));
    await call('Emulation.setDeviceMetricsOverride',{width:369,height:905,mobile:true,deviceScaleFactor:1});
  }
  const selected = target => until(() => evaluate('document.getElementById("tab-' + target + '")?.ariaSelected === "true"'),
    'Panel did not open in ' + (mirror ? 'Mirror' : 'standalone') + ' · ' + target);
  return {evaluate, load, selected, headers};
}

await withBrowser(browser, local => withBrowser(browser, async remote => {
  const [full, mirror] = await Promise.all([workspace(local, false), workspace(remote, true)]);
  if (full.headers.length) {
    assert.deepEqual(full.headers,mirror.headers,'The standalone and Mirror header geometry must match');
    console.log('Matched the seven header rectangles in both apps at all 18 sizes and both cover cutouts.');
  }
  await until(() => full.evaluate('document.getElementById("phone-cpu-run")?.disabled === false'), 'CPU did not load');
  await mirror.selected('home');
  assert.equal(await mirror.evaluate('document.getElementById("phone-cpu-run")'), null);
  await full.evaluate('document.getElementById("tab-machines").click()');
  await full.selected('machines');
  const press = 'document.getElementById("phone-cpu-run").click()';
  await full.evaluate('for (let i=0;i<4;i++) ' + press);
  const running = () => until(() => full.evaluate('document.getElementById("phone-cpu-status").textContent.includes("Running")'),
    'Simulated job was lost');
  await running();
  await mirror.evaluate('document.getElementById("tab-viewer").click()');
  await until(() => tab === 'viewer', 'Mirror did not send the tab');
  await touchCamera(remote.call,mirror.evaluate,{name:'Desktop Mirror'});
  assert.equal(tab,'viewer','Camera gestures must not switch the shared tab');
  expired = true;
  tab = 'pdf';
  await until(() => renewals === 1, 'Mirror did not renew its session');
  await mirror.selected('pdf');
  for (let i = 0; i < 2; i++) {
    await full.selected('machines');
    await full.evaluate(press);
    await full.load();
    await running();
    await mirror.selected('pdf');
  }
  await full.selected('machines');
  assert.equal(tab, 'pdf');
  assert.equal(renewals, 1);
  assert.ok(reads >= 3);
  assert.deepEqual(posts, [{residues:100}]);
  assert.deepEqual(failures, []);
}));
console.log('Pair passed. One simulated start, two reloads, independent tabs and one Mirror session renewal.');
