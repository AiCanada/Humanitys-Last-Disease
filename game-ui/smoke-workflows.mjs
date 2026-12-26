// Browser → Game UI → two real, inert HTTP forms. The fixture never starts jobs.
import assert from 'node:assert/strict';
import {setTimeout as delay} from 'node:timers/promises';
import {withTestPage} from './smoke-page.mjs';
import {installAudit} from './smoke-axe.mjs';
import {sessionAudit} from './smoke-session.mjs';

const [binary, port, ...options] = process.argv.slice(2);
assert.ok(binary && /^\d{1,5}$/.test(port), 'Pass the browser binary and smoke-workflows.py port');
const origin = 'http://127.0.0.1:' + port;

// A deliberately disconnected server can also produce a browser network
// diagnostic in WebKit. Allow only the fault currently being simulated.
let faults = [];
const retired = new Set();
function expectedResource(path, status) {
  if (status === 409) return retired.delete(path); // At most once per obsolete form.
  if (path === '/api/start') {
    if (status === 'dropped') return faults.includes('lost-2');
    return status === 400 && (faults.includes('refuse-2') || faults.includes('long-2'));
  }
  if (status === 404) return path === '/api/starts' && faults.includes('legacy');
  if (status !== 503) return false;
  if (path === '/api/workflow') return faults.includes('unreachable');
  return faults.includes('offline') && ['/api/starts', '/api/library', '/api/settings'].includes(path);
}

// Refuse to send test requests to a normal launcher, even on the expected port.
async function fixture(data) {
  if (data) faults = data.faults || [];
  const response = await fetch(origin + '/ui-check', {redirect: 'error', signal: AbortSignal.timeout(9000),
    ...data && {method: 'POST', headers: {'Content-Type': 'application/json', 'X-Game-UI': '1', Origin: origin},
      body: JSON.stringify(data)},
  });
  assert.equal(response.status, 200, 'Use only the smoke-workflows.py test server');
  const result = await response.json();
  if (!data) assert.equal(result.fixture, 'two-sample-panels');
  return result;
}
await fixture();

function helpers() {
  const el = id => document.getElementById(id);
  const frame = () => el('workflow-frame');
  const doc = () => frame()?.contentDocument;
  const inside = selector => doc()?.querySelector(selector);
  const form = () => inside('form.landing');
  const step = () => form()?.dataset.step;
  const action = () => inside('.page-actions-top > button[type=submit]:not([name])');
  const active = () => document.querySelector('#tabs [aria-selected=true]')?.getAttribute('aria-controls');
  const stage = () => ({
    active: active(), step: step(), notice: el('workflow-status').textContent,
    panel: el('workflow-session').parentElement.id, frames: document.querySelectorAll('#workflow-steps iframe').length,
    field: document.activeElement?.id, frameField: doc()?.activeElement?.name,
    focus: document.hasFocus(), status: el('start-status').textContent, replies: el('start-log').textContent,
  });
  function fill(input, value) {
    if (!input) throw Error('Missing field');
    input.value = value;
    input.dispatchEvent(new Event('input', {bubbles: true}));
    input.dispatchEvent(new Event('change', {bubbles: true}));
  }
  function upload(name, files) {
    const transfer = new DataTransfer();
    for (const file of files) transfer.items.add(new File(['sample'], file, {type: 'text/plain'}));
    const input = inside('input[type=file][name=' + name + ']');
    input.files = transfer.files;
    input.dispatchEvent(new Event('change', {bubbles: true}));
  }
  function visible(element) {
    if (!element?.getClientRects().length) return false;
    const r = element.getBoundingClientRect(), area = el('panel-scroll').getBoundingClientRect();
    return r.width > 0 && r.height > 0 && r.top >= area.top - 1 && r.bottom <= area.bottom + 1 &&
      r.left >= area.left - 1 && r.right <= area.right + 1;
  }
  function select(id) {
    if (active() === id && !el('panel-scroll').closest('[inert]')) return;
    const tab = el('tab-' + id);
    const layer = document.querySelector('[data-open="' + id + '"].window-pick');
    if (layer) layer.click();
    else {
      tab.click();
      if (active() !== id) tab.click();
    }
  }
  return {el, frame, doc, inside, form, action, active, step, stage, fill, upload, visible, select};
}

const run = (page) => {
  const bindings = 'const {el,frame,doc,inside,form,action,active,step,stage,fill,upload,visible,select}=(' + helpers + ')();';
  const check = expr => page.evaluate('(() => {' + bindings + 'return (' + expr + ');})()');
  const act = body => page.evaluate('(() => {' + bindings + body + '})()');
  async function wait(expr, limit = 10000) {
    const deadline = Date.now() + limit;
    do {
      if (await check(expr)) return;
      await delay(45);
    } while (Date.now() < deadline);
    assert.fail('Timed out on ' + expr + ' with ' + JSON.stringify(await check('stage()')) +
      ' errors ' + JSON.stringify(page.errors.slice(0, 4)));
  }
  async function click(expr) {
    await act('(' + expr + ').scrollIntoView({block:"center",inline:"nearest"});');
    await delay(65);
    const point = await act(`
      const target=${expr};
      const r=target.getBoundingClientRect(), local=target.ownerDocument===document;
      const f=frame().getBoundingClientRect();
      const dx=local?0:f.x+frame().clientLeft, dy=local?0:f.y+frame().clientTop;
      const x=Math.round(r.x+r.width/2+dx), y=Math.round(r.y+r.height/2+dy);
      const hit=target.ownerDocument.elementFromPoint(x-dx,y-dy);
      if (target.contains(hit) && (local || document.elementFromPoint(x,y)===frame())) return [x,y];
      return {x,y,hit:hit?.id || hit?.tagName};
    `);
    assert.ok(Array.isArray(point), 'Missed ' + expr + ' at ' + JSON.stringify(point));
    await page.click(...point);
  }
  return {check, act, wait, click};
};

async function testRequests(page, audit) {
  const {wait, check, act, click} = run(page);
  await fixture({clear: true});
  await click('el("home-start-title")');
  await wait('el("home-start").open');
  await click('el("run-selected")');
  await wait('el("start-status").dataset.error==="true"');
  assert.ok(await check('visible(el("run-selected")) && visible(el("start-status"))'), 'Empty selection feedback');
  assert.equal(await check('el("start-status").textContent'), 'Select an action.');
  await act(`
    el("start-proteina").click();
    fill(el("generations-per-structure"), "0");
    el("generations-per-structure").closest("details").open=false;`);
  assert.equal(await check('el("start-status").textContent'), '', 'Clear corrected input feedback');
  await click('el("run-selected")');
  await wait('document.activeElement===el("generations-per-structure") && visible(el("generations-error"))');
  assert.equal(await check('document.activeElement.getAttribute("aria-invalid")'), 'true');
  await audit?.check('invalid-count');
  assert.deepEqual((await fixture()).requests, []);
  await act(`
    fill(el("generations-per-structure"), "1");
    el("start-design-list").querySelector("input").click();
    el("start-results-list").querySelector("input").click();`);
  assert.equal(await check('el("start-count").textContent'), '3 actions selected');
  assert.equal(await check('el("generations-error").textContent'), '');
  // The same user action must not be applied twice. Even a programmatic
  // change during the first request cannot change what was already chosen.
  await fixture({clear: true, faults: ['slow', 'refuse-2']});
  await click('el("run-selected")');
  await wait('el("run-selected").disabled');
  assert.ok(await check('el("checkpoint-choice").matches(":disabled")'));
  await act(`
    el("run-selected").click();
    fill(el("checkpoint-choice"), "second");
    el("home-start").open = false;
    window.gameRecords.selectRun("sample-b");`);
  await wait('!el("run-selected").disabled && !el("start-indicator").hidden');
  assert.equal(await check('el("home-start").open'), false);
  const history = 'Array.from(el("start-log").children, li => li.dataset.outcome || "unsent")';
  assert.deepEqual(await check(history), ['reply', 'issue', 'unsent']);
  const {requests} = await fixture();
  assert.equal(requests.length, 2);
  assert.ok(requests.every(q => q.runId === 'sample-a' && q.checkpoint === 'first'));
  assert.ok(await check('el("start-run").textContent.includes("Orange") && el("start-subject").textContent.includes("Blue")'));
  await act('el("home-start").open = true;');
  assert.match(await check('el("start-log").textContent'), /Sample reply 1\..*Sample refused\./);
  await audit?.check('partial-reply');
  await fixture({clear: true, faults: ['hold-2']});
  try {
    await click('el("run-selected")');
    await wait('el("start-log").children[1].dataset.outcome==="pending" && !el("start-stop").hidden');
    for (let i = 0; i < 100 && (await fixture()).requests.length < 2; i++) await delay(20);
    assert.equal((await fixture()).requests.length, 2);
    assert.ok(await check('el("run-selected").disabled && !el("start-wait").hidden'));
    await audit?.check('waiting-for-reply');
    await act('el("start-stop").focus()');
    await page.key('Enter');
    await wait('!el("run-selected").disabled && el("start-stop").hidden');
    assert.ok(await check('el("start-wait").hidden && document.activeElement===el("start-status")'));
    assert.deepEqual(await check(history), ['reply', 'issue', 'unsent']);
    assert.match(await check('el("start-log").textContent'), /Outcome unknown.*may still finish/);
    await page.key('Enter');
    assert.equal((await fixture()).requests.length, 2, 'Stopping a wait must not send more or repeat a request');
  } finally {
    await fixture({faults: []});
  }
  await fixture({clear: true, faults: ['long-2']});
  await click('el("run-selected")');
  await wait('!el("run-selected").disabled && el("start-log").textContent.includes("x".repeat(450))');
  assert.ok(await check('el("start-log").scrollWidth <= el("start-log").clientWidth + 1'), 'Long errors must wrap');
  assert.ok(await check('el("start-log").children[1].getBoundingClientRect().top >= ' +
    'el("start-log").getBoundingClientRect().top - 1'), 'Keep the affected row visible');
  for (const [fault, expected] of [['empty-1', 1], ['lost-2', 2]]) {
    await fixture({clear: true, faults: [fault]});
    await click('el("run-selected")');
    await wait('!el("run-selected").disabled && el("start-log").textContent.includes("Outcome unknown")');
    assert.equal((await fixture()).requests.length, expected, 'Unconfirmed requests stop the batch');
    assert.deepEqual(await check(history), expected === 1 ? ['issue', 'unsent', 'unsent'] : ['reply', 'issue', 'unsent']);
    assert.ok(await check('!el("start-log").textContent.includes("Started.")'));
    assert.ok(await check('visible(el("start-status"))'));
    assert.equal(await check('el("start-status").dataset.error'), 'true');
  }
  await fixture({clear: true});
  await act('el("run-selected").focus()');
  await page.key('Enter');
  await wait('el("start-status").dataset.error==="false" && el("start-log").textContent.includes("Sample reply 3.")');
  assert.deepEqual(await check(history), ['reply', 'reply', 'reply']);
  assert.equal((await fixture()).requests.length, 3);
  await act('document.querySelector("[data-language=fr-CA]").click();');
  await wait('el("start-status").textContent.includes("Réponses reçues")');
  assert.match(await check('el("start-count").textContent'), /3 actions sélectionnées/);
  await audit?.check('french-receipt');
  // A later input error must not overwrite the prior receipt or outlive
  // the correction. Its longer localized text must fit after translation.
  const receipt = '["start-status","start-indicator","start-subject","start-log"].map(id=>el(id).textContent)';
  const previous = await check(receipt);
  await act('for (const item of el("start-options").querySelectorAll("input[data-kind]:checked")) item.click()');
  assert.equal(await check('el("start-count").textContent'), '0 actions sélectionnées');
  await click('el("run-selected")');
  await wait('el("start-status").textContent==="Choisissez une action."');
  assert.ok(await check('visible(el("run-selected")) && visible(el("start-status"))'), 'French input feedback');
  assert.equal(await check('el("start-indicator").dataset.error'), 'true');
  assert.deepEqual((await check(receipt)).slice(2), previous.slice(2));
  await act('el("start-results-list").querySelector("input").click()');
  await wait('el("start-status").textContent.includes("Réponses reçues")');
  assert.deepEqual(await check(receipt), previous);
  assert.equal((await fixture()).requests.length, 3, 'Input correction never resends a request');
  await act('document.querySelector("[data-language=en]").click(); el("home-start").open=false;');
  await wait('document.documentElement.lang==="en"');
  const kept = '[el("checkpoint-choice").value, el("generations-per-structure").value, ' +
    '[...el("start-options").querySelectorAll("input[data-kind]:checked")].map(box => box.dataset.kind + ":" + (box.dataset.method || "")).join("|")]';
  async function prepareRun(kind) {
    await act('if (!el("home-start").open) el("home-start-title").click()');
    await wait('el("home-start").open');
    await act(`
      window.gameRecords.selectRun("sample-a");
      fill(el("generations-per-structure"), "1");
      fill(el("checkpoint-choice"), "first");
      for (const box of el("start-options").querySelectorAll("input[data-kind]:checked")) box.click();
      const kind = ${JSON.stringify(kind)};
      const box = kind === "proteina" ? el("start-proteina") : el("start-results-list").querySelector("input");
      box.click();
      if (kind !== "proteina") el("start-design-list").querySelector("input").click();`);
  }
  await prepareRun("batch");
  const selection = await check(kept);
  await fixture({clear: true, faults: ['fail-start']});
  await click('el("run-selected")');
  await wait('!el("run-selected").disabled && el("start-log").textContent.includes("That did not start.")');
  assert.deepEqual(await check(history), ['issue', 'unsent']);
  assert.equal((await fixture()).requests.length, 1, 'A failed start sends no further request');
  assert.deepEqual(await check(kept), selection);
  await act('document.querySelector("[data-language=fr-CA]").click()');
  await wait('el("start-log").textContent.includes("Le lancement a échoué")');
  await act('document.querySelector("[data-language=en]").click()');
  await wait('document.documentElement.lang==="en"');
  await prepareRun("proteina");
  const one = await check(kept);
  await fixture({clear: true, faults: ['finish-1']});
  await click('el("run-selected")');
  await wait('el("start-status").textContent==="Finished." && el("start-log").textContent.includes("Finished.")');
  assert.deepEqual(await check(history), ['reply']);
  const finished = await fixture();
  assert.equal(finished.requests.length, 1, 'Completion is a status read, not another submission');
  assert.ok(finished.statusReads >= 2);
  assert.deepEqual(await check(kept), one);
  assert.equal(await check('el("start-check").hidden'), true);
  await prepareRun("proteina");
  await fixture({clear: true, faults: ['fail-run']});
  await click('el("run-selected")');
  await wait('el("start-log").textContent.includes("The run stopped before it finished.")');
  assert.equal((await fixture()).requests.length, 1, 'A failed exit sends no second submission');
  assert.equal(await check('el("start-status").dataset.error'), 'true');
  assert.deepEqual(await check(kept), one);
  await prepareRun("proteina");
  await fixture({clear: true, faults: ['sticky-running']});
  await click('el("run-selected")');
  await wait('el("start-log").children[0].dataset.outcome==="running" && !el("start-stop").hidden');
  for (let i = 0; i < 100 && (await fixture()).statusReads < 1; i++) await delay(20);
  await act('el("start-stop").focus()');
  await page.key('Enter');
  await wait('!el("run-selected").disabled && !el("start-check").hidden && el("start-status").textContent==="Tracking paused"');
  const paused = await fixture();
  assert.deepEqual(paused.cancels, [], 'Stopping the wait must leave an accepted job alone');
  assert.deepEqual(await check(history), ['paused']);
  assert.ok(await check('localStorage.getItem("game-start-job:job-1")'));
  await click('el("start-check")');
  await wait('!el("start-stop").hidden && el("start-log").children[0].dataset.outcome==="running"');
  await click('el("start-log").querySelector(".start-cancel")');
  await wait('el("start-confirm").open && document.activeElement === el("start-keep")');
  assert.ok(await check('el("start-confirm-name").textContent.includes(el("start-log").querySelector("strong").textContent)'));
  await page.key('Escape');
  await wait('!el("start-confirm").open');
  assert.deepEqual((await fixture()).cancels, [], 'Escape keeps the job running');
  await click('el("start-log").querySelector(".start-cancel")');
  await click('el("start-cancel")');
  await wait('!el("run-selected").disabled && el("start-check").hidden && el("start-log").textContent.includes("The run stopped before it finished.")');
  const stopped = await fixture();
  assert.equal(stopped.requests.length, 1, 'Stopping a running job sends no second submission');
  assert.deepEqual(stopped.cancels, ['job-1'], 'Only explicit confirmation cancels that start');
  assert.equal(await check('localStorage.getItem("game-start-job:job-1")'), null);
  assert.equal(await check('el("start-status").dataset.error'), 'true');
  assert.equal(await check('localStorage.getItem("game-start-jobs")'), null);
  assert.equal(await check('sessionStorage.getItem("game-start-jobs")'), null);
  assert.deepEqual(await check(kept), one);
  await prepareRun("proteina");
  await fixture({clear: true, faults: ['sticky-running']});
  await click('el("run-selected")');
  await wait('el("start-log").children[0].dataset.outcome==="running" && !el("start-stop").hidden');
  const stored = await check('localStorage.getItem("game-start-job:job-1")');
  assert.equal(typeof stored, 'string');
  assert.doesNotMatch(stored, /[/\\]/);
  assert.doesNotMatch(stored, /Command/);
  assert.match(stored, /job-1/);
  assert.equal(await check('sessionStorage.getItem("game-start-jobs")'), null);
  assert.equal((await fixture()).requests.length, 1);
  await act('sessionStorage.clear()');
  await page.navigate(origin + '/');
  await wait('!el("home-start").hidden && el("start-indicator").dataset.state==="running" && el("start-indicator").textContent.startsWith("Running ")', 15000);
  await act('el("home-start").open=false');
  assert.equal(await check('el("start-indicator").dataset.state'), 'running');
  assert.match(await check('el("start-indicator").textContent'), /^Running /);
  assert.equal((await fixture()).requests.length, 1, 'A new tab session reads the same start');
  await fixture({faults: []});
  await wait('el("start-status").textContent==="Finished." && el("start-check").hidden');
  assert.equal((await fixture()).requests.length, 1, 'The resumed start finishes without another submission');
  assert.equal(await check('localStorage.getItem("game-start-job:job-1")'), null);
  assert.equal(await check('localStorage.getItem("game-start-jobs")'), null);
  assert.equal(await check('sessionStorage.getItem("game-start-jobs")'), null);
  await act('el("home-start").open=false');
  console.log('Request validation, snapshot, refusal, stopped wait, long/lost/empty replies, keyboard and bilingual receipts passed');
  console.log('Live completion, failed exit, private launch failure and status check passed');
}

// Query the browser's cancelable event without navigating away from the test.
const warnsBeforeExit = '!window.dispatchEvent(new Event("beforeunload",{cancelable:true}))';

async function testForms(page, audit) {
  const {wait, check, act, click} = run(page);
  const select = id => act('select("' + id + '")');
  const current = (owner, step) => wait('active()==="' + owner + '" && step()==="' + step + '" && ' +
    'frame().title.toLowerCase().startsWith("' + owner + '") && inside("[data-workflow-close]")');
  await select("disease");
  await click('el("workflow-open")');
  await current("disease", 0);
  await audit?.check('disease-setup', true);
  assert.equal(await check(warnsBeforeExit), false, 'Clean page');
  for (const [change, restore] of [
    ['fill(inside("[name=draft]"),"Blue")', 'fill(inside("[name=draft]"),"")'],
    ['fill(el("workflow-ids"),"Local")', 'fill(el("workflow-ids"),"")'],
    ['upload("target_structure",["local.txt"])', 'upload("target_structure",[])'],
  ]) {
    await act(change);
    assert.equal(await check(warnsBeforeExit), true, change);
    await act(restore);
    assert.equal(await check(warnsBeforeExit), false, restore);
  }
  await act(`
    fill(inside("[name=disease]"),"Blue");
    fill(inside("[name=draft]"),"Blue draft");
    fill(el("workflow-ids"),"Blue ID");
    upload("target_structure", ["blue.txt"]);`);
  await page.cancelReload();
  assert.equal(await check('inside("[name=draft]").value'), 'Blue draft');
  await select("longevity");
  await click('el("longevity-open")');
  await current("longevity", 0);
  await assertSetupLayout(page);
  await audit?.check('longevity-setup', true);
  assert.equal(await check(warnsBeforeExit), true, 'Only the parked session has a draft');
  await page.cancelReload();
  assert.deepEqual(await check('[inside("[name=draft]").value,el("workflow-ids").value]'), ['', '']);
  await act(`
    fill(inside("[name=draft]"),"Orange draft");
    fill(el("workflow-ids"),"Orange ID");
    upload("target_structure", ["orange.txt"]);`);
  const draft = '[inside("[name=draft]").value,el("workflow-ids").value,inside("[name=target_structure]").files[0]?.name]';
  await select('disease');
  await current('disease', 0);
  assert.deepEqual(await check(draft), ['Blue draft', 'Blue ID', 'blue.txt']);
  await select("longevity");
  await current("longevity", 0);
  await assertSetupLayout(page);
  assert.deepEqual(await check(draft), ['Orange draft', 'Orange ID', 'orange.txt']);
  await click('el("longevity-start")');
  await current("longevity", 1);
  await audit?.check('longevity-review', true);
  assert.equal(await check(warnsBeforeExit), true, 'A different session navigated');
  await select("disease");
  await current("disease", 0);
  assert.deepEqual(await check(draft), ['Blue draft', 'Blue ID', 'blue.txt']);
  await click('action()');
  await current('disease', 1);
  const submissions = await fixture();
  for (const owner of ['disease', 'longevity']) {
    assert.deepEqual(submissions[owner], [{step: 0, files: 1, CSV: 1, shortcut: owner === 'longevity'}]);
  }
  console.log('Two independent drafts, selected files and actual multipart redirects passed');
  console.log('Native reload warnings protected the active and parked draft, including its file selection.');
  assert.equal(await check(warnsBeforeExit), false, 'New documents after redirects');
  await act('inside("[name=include]").click()');
  assert.equal(await check(warnsBeforeExit), true, 'Checkbox only');
  await act('inside("[name=include]").click()');
  assert.equal(await check(warnsBeforeExit), false, 'Returned to initial checkbox value');
  const movable = await check('typeof el("workflow-session").moveBefore === "function"');
  async function inspectTab(tab, owner) {
    await act('window.reviewPage = doc()');
    await select(tab);
    if (movable) {
      await wait('el("' + tab + '-workflow").contains(frame())');
    } else {
      // Reparenting the iframe would navigate its open document. The
      // fallback must keep it mounted and hidden until the owner returns.
      await wait('active()==="' + tab + '" && el("workflow-session").hidden');
      assert.equal(await check('el("workflow-session").parentElement===el("panel-scroll")'), true);
      assert.equal(await check('doc() === window.reviewPage'), true);
      await select(owner);
      await wait('active()==="' + owner + '" && !el("workflow-session").hidden');
    }
    assert.ok(await check('doc() === window.reviewPage && frame().getClientRects().length > 0'));
    await act('delete window.reviewPage');
  }
  const field = 'inside("[name=memo]")';
  await act('fill(' + field + ',"Blue notes"); inside("[name=include]").click();');
  await inspectTab("structures", "disease");
  assert.equal(await check(field + '.value'), 'Blue notes');
  assert.equal(await check(warnsBeforeExit), true, 'Borrowed frame');
  await act('el("workflow-finder").open = true; fill(el("workflow-find"),"Review notes");');
  await wait('el("workflow-matches").childElementCount===1');
  await click('el("workflow-matches").firstElementChild');
  await wait('doc().activeElement===' + field);
  await audit?.check(movable ? 'review-in-structures' : 'review-with-owner', true);
  await select('longevity');
  await current('longevity', 1);
  assert.equal(await check(field + '.value'), '');
  await act('fill(' + field + ',"Orange notes");');
  // Move between two unfinished, same-origin sample forms directly from a
  // focused field, including Escape and an empty search result.
  await act('inside("[name=memo]").focus(); window.savedDocument=doc()');
  await page.key("Control+k");
  await wait('el("switch-dialog").open && document.activeElement===el("switch-search")');
  await act('fill(el("switch-search"),"absent-panel")');
  await wait('el("switch-options").hidden && el("switch-status").textContent==="No matching panels"');
  await page.key("Escape");
  await wait('!el("switch-dialog").open && active()==="longevity"');
  assert.ok(await check('doc()===savedDocument && doc().activeElement===inside("[name=memo]")'));
  await page.key("Control+k");
  await wait('el("switch-dialog").open');
  await audit?.check('switcher');
  await page.key("ArrowDown");
  await page.key("ArrowUp");
  await act('fill(el("switch-search"),"disease")');
  await wait('el("switch-search").getAttribute("aria-activedescendant")==="switch-tab-disease"');
  await page.key("Enter");
  await current("disease",1);
  assert.ok(await check(field+'.value==="Blue notes" && !el("switch-dialog").open'));
  await page.key("Control+k");
  await wait('el("switch-search").getAttribute("aria-activedescendant")==="switch-tab-longevity"');
  await page.key("Enter");
  await current("longevity",1);
  assert.ok(await check('doc()===savedDocument && inside("[name=memo]").value==="Orange notes"'));
  await act('delete window.savedDocument');
  // Both forms remain mounted while the other one borrows Structures.
  await select('disease');
  await current('disease', 1);
  assert.ok(await check(field + '.value==="Blue notes" && inside("[name=include]").checked'));
  await inspectTab("structures", "disease");
  await click('action()');
  await current('disease', 2);
  await select('longevity');
  await current('longevity', 1);
  assert.equal(await check(field + '.value'), 'Orange notes');
  await click('action()');
  await current('longevity', 2);
  await audit?.check('generation-step', true);
  console.log(movable ? 'Borrowed Structures, control finder, focus and return to the owning workflow passed' :
    'Stationary frames, control finder, focus and return to the owning workflow passed');
  await fixture({counts: false});
  for (const owner of ['longevity', 'disease']) {
    await select(owner);
    await current(owner, 2);
    await click('action()');
    await wait('!el("' + owner + '-progress").hidden');
    assert.ok(await check('el("' + owner + '-progress").querySelector("progress:indeterminate") !== null'));
  }
  await fixture({counts: true});
  for (const owner of ['disease', 'longevity']) {
    await wait('el("' + owner + '-progress").querySelector("progress").value === 1');
    assert.deepEqual(await act('const row=el("' + owner + '-progress"), bar=row.querySelector("progress");' +
      'return [row.hidden,bar.max,bar.value,row.querySelector("span").textContent];'), [false, 4, 1, 'Working 1 of 4: Sample']);
  }
  await select('power');
  await wait('!el("disease-progress").hidden && !el("longevity-progress").hidden');
  await page.key("Control+k");
  await wait('el("switch-dialog").open && ["disease","longevity"].every(id=>el("switch-tab-"+id)?.querySelector("small")?.textContent==="In progress")');
  await page.key("Escape");
  await wait('!el("switch-dialog").open && active()==="power"');
  await audit?.check('both-in-progress');
  await click('el("longevity-progress-link")');
  await current('longevity', 2);
  await click('el("disease-progress-link")');
  await current('disease', 2);
  await fixture({release: 'longevity'});
  await wait('el("longevity-progress").hidden && !el("disease-progress").hidden');
  await select('longevity');
  await current('longevity', 3);
  await act('fill(inside("[name=notes]"),"Orange result");');
  await inspectTab("results", "longevity");
  await audit?.check(movable ? 'embedded-results' : 'results-with-owner', true);
  assert.equal(await check('inside("[name=notes]").value'), 'Orange result');
  await fixture({release: 'disease', counts: true});
  await wait('el("disease-progress").hidden');
  await select('disease');
  await current('disease', 3);
  assert.equal(await check('inside("[name=notes]").value'), '');
  await select('longevity');
  await current('longevity', 3);
  assert.equal(await check('inside("[name=notes]").value'), 'Orange result');
  for (const owner of ['longevity', 'disease']) {
    await select(owner);
    await current(owner, 3);
    await click('inside("[data-workflow-close]")');
    assert.equal(await check('el("workflow-leave").open'), owner === 'longevity', 'Only the edited result asks');
    if (owner === 'longevity') {
      assert.equal(await check('document.activeElement.id'), 'workflow-stay');
      assert.match(await check('el("workflow-leave-title").textContent'), /Longevity/);
      await click('el("workflow-end")');
    }
    await wait('frame().hidden');
  }
  const complete = await fixture();
  for (const owner of ['disease', 'longevity']) assert.deepEqual(complete[owner].map(e => e.step), [0, 1, 2]);
  console.log('Overlapping sample progress, Results isolation, ordered completion and independent close passed');
}

async function assertSetupLayout(page) {
  // Measuring only after a timeout used to miss a ~500px jump on first
  // open and a ~300px jump on return. Sample before the next paint too.
  const {act} = run(page);
  const frames = await act(`
    return (async()=>{
      const readings = [];
      for (let i=0; i<4; i++) {
        const body=doc().body.getBoundingClientRect().height;
        const height=frame().getBoundingClientRect().height;
        const top=el("longevity-start").getBoundingClientRect().top + el("panel-scroll").scrollTop;
        readings.push({height,body,top});
        await new Promise(resolve=>requestAnimationFrame(resolve));
      }
      return readings;
    })();`);
  for (const {height,body,top} of frames) {
    assert.ok(body > 0 && Math.abs(height - body - 2) < 1.5, 'Frame height ' + JSON.stringify(frames));
    assert.ok(Math.abs(top - frames[0].top) < 2, 'Action shifted ' + JSON.stringify(frames));
  }
}

async function testRecovery(page, audit) {
  const {wait, check, act, click} = run(page);
  await act('select("disease")');
  await click('el("workflow-open")');
  await wait('step()==="0" && inside("[data-workflow-close]")');
  await act(`
    fill(inside("[name=disease]"),"Do not submit");
    fill(inside("[name=draft]"),"Keep this text");
    upload("target_structure", ["copy.txt"]);
    fill(el("workflow-ids"), "Keep this entry");`);
  const retained = `[inside("[name=draft]").value,el("workflow-ids").value,
    inside("[name=target_structure]").files[0]?.name]`;
  const expected = ['Keep this text', 'Keep this entry', 'copy.txt'];
  const ask = async () => {
    await click('inside("[data-workflow-close]")');
    await wait('el("workflow-leave").open && document.activeElement===el("workflow-stay")');
    assert.equal(await check('el("workflow-leave").getAttribute("role")'), 'alertdialog');
  };
  await ask();
  await audit?.check('keep-changed-draft');
  await page.key('Escape');
  await wait('!el("workflow-leave").open && doc().activeElement===inside("[data-workflow-close]")');
  assert.deepEqual(await check(retained), expected);
  await ask();
  await page.key('Enter');
  await wait('!el("workflow-leave").open && doc().activeElement===inside("[data-workflow-close]")');
  assert.deepEqual(await check(retained), expected);
  assert.ok(await check(warnsBeforeExit));

  // Inject one rejected close. The very same form must resume its
  // status reads and preserve the file object, including after a retry.
  await act(`
    window.pauses = [];
    window.localFile = inside("[name=target_structure]").files[0];
    form().addEventListener("workflow-polling", e=>pauses.push(e.detail));
    const original = window.fetch;
    window.fetch = (url,options) => {
      if(url!=="/api/workflow/stop") return original(url,options);
      window.fetch = original;
      return Promise.resolve(Response.json({error:"Sample close refused."},{status:503}));
    };`);
  await ask();
  await click('el("workflow-end")');
  await wait('el("workflow-status").textContent.includes("Sample close refused") && pauses.length>=2');
  assert.deepEqual(await check('pauses'), [false, true]);
  assert.ok(await check('inside("[name=target_structure]").files[0]===localFile'));
  assert.deepEqual(await check(retained), expected);
  console.log('Escape, default Keep draft, restored focus, refused close, status resume and file identity passed');
  await fixture({faults: ['unreachable']});
  await wait('!el("workflow-connection").hidden && !el("workflow-check").hidden');
  await click('action()');
  await wait('document.activeElement === el("workflow-check")');
  await audit?.check('interrupted', true);
  assert.deepEqual(await check(retained), expected);
  assert.deepEqual((await fixture()).disease, [], 'No form submission during a known outage');
  await fixture({faults: []});
  await act('el("workflow-check").click()');
  await wait('el("workflow-connection").hidden');
  assert.deepEqual(await check(retained), expected);

  // Another window replaces the server-side form on exactly the same route.
  // Stale release must stay local, including after leaving and returning.
  const state = async () => (await fetch(origin + '/api/workflow?owner=disease')).json();
  const {session} = await state();
  const post = async (route, body) => {
    const reply = await fetch(origin + route, {method: 'POST', redirect: 'error',
      headers: {'Content-Type': 'application/json', 'X-Game-UI': '1', Origin: origin},
      body: JSON.stringify(body)});
    assert.ok(reply.ok);
    return reply.json();
  };
  await ask();
  retired.add('/workflow/live/' + session + '/progress');
  await post('/api/workflow/stop', {owner: 'disease', session});
  const other = await post('/api/workflow', {owner: 'disease'});
  assert.ok(other.session && other.session !== session);
  await wait('!el("workflow-connection").hidden && !el("workflow-release").hidden');
  assert.equal(await check('el("workflow-leave").open'), false, 'An old confirmation must expire');
  await act('el("workflow-end").click()');
  assert.deepEqual(await check(retained), expected);
  assert.ok(await check('action().disabled && el("disease-start").disabled'));
  await act('form().requestSubmit()');
  await click('el("workflow-release")');
  await wait('document.activeElement===el("workflow-keep")');
  await audit?.check('session-replaced', true);
  await page.key('Enter');
  await wait('el("workflow-confirm").hidden');
  assert.deepEqual(await check(retained), expected);
  await act('select("longevity")');
  await click('el("longevity-open")');
  await wait('frame().title.startsWith("Longevity") && step()==="0" && inside("[data-workflow-close]") && ' +
    '!el("longevity-start").hidden && !el("longevity-start").disabled');
  assert.ok(await check('el("workflow-connection").hidden'));
  await act('fill(el("workflow-ids"),"Other copy"); select("disease")');
  await wait('!el("workflow-connection").hidden && action()?.disabled');
  assert.deepEqual(await check(retained), expected);
  await click('el("workflow-release")');
  await click('el("workflow-discard")');
  await wait('frame().hidden && el("workflow-connection").hidden');
  assert.ok((await state()).session === other.session, 'Releasing an old draft must leave the replacement untouched');
  assert.deepEqual((await fixture()).disease, []);
  await act('select("longevity")');
  await wait('el("workflow-ids").value==="Other copy" && !el("longevity-start").disabled');
  await ask();
  assert.match(await check('el("workflow-leave-title").textContent'), /Longevity/);
  await click('el("workflow-end")');
  await wait('frame().hidden');
  console.log('Interrupted status, retained fields and files, rejected stale submission and local release passed');
}

// Independent profiles exercise the real passive refresh from the form
// server, without relying on cross-tab messages or sharing local storage.
async function testPeers(page, audit) {
  await resetSamples();
  const local = run(page);
  const opener = id => id === 'disease' ? 'workflow-open' : 'longevity-open';
  const view = async (app, owner) => {
    await app.act('select("' + owner + '")');
    await app.wait('active()==="' + owner + '"');
  };
  const current = (owner, step) => 'step()==="' + step + '" && frame().title.toLowerCase().startsWith("' +
    owner + '") && !!inside("[data-workflow-close]")';
  async function open(app, owner, step = 0) {
    await view(app, owner);
    await app.click('el("' + opener(owner) + '")');
    await app.wait(current(owner, step));
  }
  const protectedDraft = '!el("workflow-connection").hidden && !el("workflow-release").hidden && ' +
    'el("workflow-connection-text").textContent.includes("changed elsewhere") && action()?.disabled';
  const closeDraft = async () => {
    await local.click('el("workflow-release")');
    await local.wait('document.activeElement===el("workflow-keep")');
    await local.click('el("workflow-discard")');
    await local.wait('frame().hidden && el("workflow-connection").hidden');
  };
  await withTestPage(binary, async other => {
    await other.viewport(1280, 820);
    await other.navigate(origin + '/');
    const peer = run(other);
    await peer.wait('!el("home-start").hidden && document.title.startsWith("UI test")');
    await open(local, 'disease');
    await local.act('fill(inside("[name=draft]"),"Keep text");upload("target_structure",["local.txt"]);');
    await open(peer, 'disease');
    await peer.act('fill(inside("[name=disease]"),"Next");');
    await peer.click('action()');
    await peer.wait(current('disease', 1));
    await local.wait(protectedDraft);
    await audit?.check('peer-advanced', true);
    assert.equal(await local.check(warnsBeforeExit), true, 'Orphaned local draft');
    assert.equal(await local.check('inside("[name=draft]").value'), 'Keep text');
    assert.equal(await local.check('inside("[name=target_structure]").files[0]?.name'), 'local.txt');
    await local.act('form().requestSubmit()');
    await local.wait('document.activeElement===el("workflow-release")');
    await closeDraft();
    assert.equal(await local.check(warnsBeforeExit), false, 'Released orphaned draft');
    assert.deepEqual((await fixture()).disease.map(e => e.step), [0], 'An old page posted to a new step');
    await open(local, 'disease', 1);
    // Restoring the initial text makes this page safe to advance.
    await local.act('fill(inside("[name=memo]"),"Changed");fill(inside("[name=memo]"),"");');
    await peer.click('action()');
    await peer.wait(current('disease', 2));
    await local.wait(current('disease', 2));
    assert.ok(await local.check('el("workflow-connection").hidden'));

    // With no changes inside the iframe, an edit in an attached field
    // alone must keep a background draft alive.
    await open(local, 'longevity');
    await local.act(`
      fill(el("workflow-ids"),"Local note");
      const expected = frame();
      window.parkedProtection = false;
      form().addEventListener("workflow-before-replace", event => {
        window.parkedProtection = event.defaultPrevented && expected !== frame() && expected.inert;
      }, {once: true});`);
    await view(local, 'disease');
    await local.wait(current('disease', 2));
    await open(peer, 'longevity');
    await assertSetupLayout(other);
    await peer.click('el("longevity-start")');
    await peer.wait(current('longevity', 1));
    await local.wait('window.parkedProtection');
    assert.equal(await local.check(warnsBeforeExit), true, 'Parked draft with one external field');
    assert.ok(await local.check('el("workflow-connection").hidden'));
    await view(local, 'longevity');
    await local.wait(protectedDraft);
    await audit?.check('peer-parked', true);
    assert.equal(await local.check('el("workflow-ids").value'), 'Local note');
    await closeDraft();
    assert.equal(await local.check(warnsBeforeExit), false, 'Last pending draft discarded');
    await open(local, 'longevity', 1);
    await peer.click('action()');
    await peer.wait(current('longevity', 2));
    await local.wait(current('longevity', 2));
    for (const owner of ['disease', 'longevity']) {
      assert.deepEqual((await fixture())[owner].map(e => e.step), [0, 1], owner + ' duplicate requests');
      await view(local, owner);
      await local.wait(current(owner, 2));
      const {session} = await (await fetch(origin + '/api/workflow?owner=' + owner)).json();
      assert.ok(session);
      retired.add('/workflow/live/' + session + '/progress');
      await local.click('inside("[data-workflow-close]")');
      await local.wait('frame().hidden');
      await view(peer, owner);
      await peer.wait('!el("workflow-connection").hidden && !el("workflow-release").hidden && action()?.disabled');
      assert.match(await peer.check('el("workflow-connection-text").textContent'), /session closed/);
    }
    console.log('Two profiles preserved active and parked drafts. Untouched and reverted forms followed the other window.');
  }, {expectedResource});
}

// A valid final poll can arrive one turn before the parent's session check.
// Keep both embedded pages in place instead of navigating a retired URL.
async function testPassiveClose(page) {
  await resetSamples();
  const {act, click, wait, check} = run(page);
  await page.navigate(origin + '/?closing#disease');
  await wait('active()==="disease" && !el("workflow-open").disabled');
  await click('el("workflow-open")');
  await wait('step()==="0" && !!inside("[data-workflow-close]")');
  await act('select("longevity")');
  await wait('active()==="longevity" && !el("longevity-open").disabled');
  await click('el("longevity-open")');
  await wait('step()==="0" && !!inside("[data-workflow-close]") && !!el("workflow-steps").querySelector("iframe[inert]")');
  await act(`
    window.closingDocuments = new Map();
    for (const pane of el("workflow-steps").querySelectorAll("iframe")) {
      const child = pane.contentWindow;
      const fetch = child.fetch.bind(child);
      const panel = pane.contentDocument.querySelector("form.landing");
      const state = {panel, reads: 0, prevented: false};
      window.closingDocuments.set(pane, state);
      panel.addEventListener("workflow-before-replace", e => {
        if (e.detail === "closed") state.prevented = e.defaultPrevented;
      });
      child.fetch = (url, options) => {
        if (typeof url !== "string" || !url.endsWith("/progress")) return fetch(url, options);
        state.reads++;
        return Promise.resolve(new child.Response('{"closed":true}', {headers: {"Content-Type":"application/json"}}));
      };
      panel.dispatchEvent(new child.CustomEvent("workflow-polling", {detail:false}));
      panel.dispatchEvent(new child.CustomEvent("workflow-polling", {detail:true}));
    }`);
  await wait('[...closingDocuments.values()].every(s=>s.reads>0)');
  await wait('[...closingDocuments.values()].every(s=>s.prevented)');
  for (const owner of ['longevity', 'disease']) {
    await act('select("' + owner + '")');
    await wait('active()==="' + owner + '" && !el("workflow-release").hidden && ' +
      '!el("workflow-connection").hidden && el("workflow-connection-text").textContent.includes("session closed")');
    assert.ok(await check('form()===closingDocuments.get(frame()).panel && action().disabled'));
    assert.equal(await check(warnsBeforeExit), false, 'No changed fields in the retired pages');
    assert.equal(await check('closingDocuments.get(frame()).reads'), 1, 'Polling stopped on the first closure');
  }
  for (const owner of ['disease', 'longevity']) {
    await act('select("' + owner + '")');
    await wait('active()==="' + owner + '" && !el("workflow-release").hidden');
    await click('el("workflow-release")');
    await wait('document.activeElement===el("workflow-keep")');
    await click('el("workflow-discard")');
    await wait('frame().hidden && el("workflow-connection").hidden');
    assert.deepEqual((await fixture())[owner], [], 'No submit on a passive close');
  }
  await resetSamples();
  console.log('Final closure before the status check kept both unchanged pages in place and disabled stale actions.');
}

async function testModelSettings(page, audit) {
  const {act,check,wait,click} = run(page);
  await fixture({clear:true});
  await page.navigate(origin + '/?settings#power');
  await wait('el("model-fixture")?.options.length===2 && !el("save-models").disabled');
  await act('select("power")');
  // All saves end in this page. No account or provider is contacted.
  await act(`window.preferenceFetch=window.fetch; window.preferencePosts=[];
    window.fetch=(url,options)=>{
      if(url!=="/api/models") return preferenceFetch(url,options);
      preferencePosts.push(JSON.parse(options.body));
      return new Promise((resolve,reject)=>{
        window.answerPreferences=resolve;
        options.signal?.addEventListener("abort",()=>{
          window.preferenceTimeout=true;
          reject(options.signal.reason);
        },{once:true});
      });
    };
    fill(el("power-model-fixture"),"second");`);
  const ready='!el("save-models").disabled && !el("save-power-models").disabled';
  const intact='el("model-fixture").value==="second" && el("power-model-fixture").value==="second"';
  const error='el("model-status").dataset.error==="true" && el("power-model-status").dataset.error==="true"';
  const provider={id:"fixture",label:"Offline",selected:"demo",choices:[{id:"demo",label:"Demo"},{id:"second",label:"Second"}]};
  try {
    await act('el("save-models").focus()');
    await page.key("Enter");
    await wait('preferencePosts.length===1 && el("save-power-models").disabled && el("model-status").textContent==="Saving…"');
    await act('el("save-models").click();el("save-power-models").click()');
    await wait("window.preferenceTimeout && "+ready+" && "+error,24000);
    assert.equal(await check('document.activeElement.id'),"save-models");
    assert.ok(await check('el("model-status").textContent.includes("Save unconfirmed")'));
    assert.ok(await check(intact));
    assert.deepEqual(await check("preferencePosts"),[{fixture:"second"}]);
    await audit?.reload();
    await audit?.check("settings-unconfirmed");
    for (const providers of [[],[provider],[provider,provider],[{...provider,selected:"second"}]]) {
      await click('el("save-power-models")');
      await wait('el("save-models").disabled');
      if (!providers.length) await act('el("tab-power").focus()');
      await act('answerPreferences(Response.json('+JSON.stringify({providers})+'))');
      await wait(ready);
      if (!providers.length) assert.equal(await check('document.activeElement.id'),"tab-power");
      assert.ok(await check(intact));
      assert.equal(await check(error),providers[0]?.selected!=="second");
    }
    await click('el("save-models")');
    assert.ok(await check('el("model-status").textContent==="These models are already selected."'));
    assert.deepEqual(await check("preferencePosts"),Array.from({length:5},()=>({fixture:"second"})));
    const snapshot = await fixture();
    assert.deepEqual(snapshot.requests,[]);
    assert.deepEqual(snapshot.cancels,[]);
    console.log("Timed-out, empty, stale and duplicate model replies kept both menus intact. One confirmed save.");
  } finally {
    await act('window.fetch=preferenceFetch');
  }
}

async function testStartup(page, audit) {
  const {wait, check, act, click} = run(page);
  async function checkHeader() {
    await page.evaluate('document.fonts.ready.then(()=>true)');
    const layouts = touch ? [size] : [[561,820],[976,720],[1038,962],[1240,840],size];
    for (const [w,h] of layouts) {
      await page.viewport(w,h,touch);
      const fits = await act(`
        const title=document.querySelector(".workspace-title").getBoundingClientRect();
        const controls=document.querySelector(".session-tools").getBoundingClientRect();
        const brand=document.querySelector(".wordmark").getBoundingClientRect();
        const rail=document.querySelector(".rail");
        const meets=(a,b)=>Math.min(a.bottom,b.bottom)>Math.max(a.top,b.top)+1 &&
          Math.min(a.right,b.right)>Math.max(a.left,b.left)+1;
        return {clear: !meets(title,controls) && !meets(title,brand) && !meets(brand,controls) &&
          controls.right<=innerWidth+1 && el("local-signal").getAttribute("role")==="status",
          railOverflow: rail.scrollWidth - rail.clientWidth};`);
      assert.ok(fits.clear, 'Settings error collides with the header at ' + w);
      assert.ok(fits.railOverflow <= 1, 'Navigation overflows by ' + fits.railOverflow + 'px at ' + w);
    }
  }
  const refreshReady = '!el("refresh-results").disabled && !el("retry-controls").disabled && !el("retry-settings").disabled';
  const ready = '!el("home-start").hidden && el("start-run").textContent.includes("Blue") && el("local-signal").dataset.status==="ready"';
  const notes = '["pdf","results","structures"].map(id=>el(id+"-archive-status"))';
  await resetSamples();
  await fixture({clear: true, faults: ['offline']});
  await page.navigate(origin + '/?startup#results');
  await wait('!el("retry-archive").hidden && !el("retry-controls").hidden && !el("retry-settings").hidden');
  await wait(refreshReady);
  assert.ok(await check(notes + '.every(item=>!item.hidden && item.textContent.includes("could not load"))'));
  assert.ok(await check('!el("run-status").textContent && !el("structure-status").textContent'));
  assert.ok(await check('el("retry-archive").compareDocumentPosition(el("generation-run")) & Node.DOCUMENT_POSITION_FOLLOWING'));
  await audit?.reload();
  await checkHeader();
  await audit?.check('startup-offline');
  await act('document.querySelector("[data-language=fr-CA]").click()');
  await wait('el("retry-controls").textContent.includes("Réessayer") && el("retry-archive").textContent.includes("Actualiser")');
  await checkHeader();
  await audit?.check('startup-french');

  // Delay all three reads and intentionally ignore cancellation. A timeout
  // offers a choice. Only a retry can start a replacement request.
  await fixture({faults: []});
  await act(`
    const pending = window.reads = [];
    const original = window.liveRead = window.fetch;
    window.fetch = (path, options) => ["/api/library","/api/settings","/api/starts"].includes(path)
      ? new Promise(resolve=>pending.push({path,signal:options.signal,resolve})) : original(path,options);
    for (const id of ["retry-archive","retry-controls","retry-settings"]) el(id).click();`);
  assert.equal(await check('reads.length'), 3);
  assert.ok(await check('el("retry-archive").disabled && el("retry-controls").disabled && el("retry-settings").disabled'));
  await wait(refreshReady, 15000);
  assert.ok(await check('reads.length===3 && reads.every(read=>!read.signal.aborted)'));
  assert.match(await check('el("results-archive-status").textContent'), /attendre/);
  await act('window.fetch=window.liveRead');
  await click('el("retry-archive")');
  await wait('el("retry-archive").hidden && el("generation-run").value==="sample-a"');
  await act('el("retry-controls").focus()');
  await page.key('Enter');
  await wait('!el("home-start").hidden');
  assert.equal(await check('document.activeElement.id'), 'home-start-title');
  await act('el("retry-settings").click()');
  await wait(ready);
  assert.ok(await check('reads.every(read=>read.signal.aborted)'));
  await act('for(const read of reads.splice(0))read.resolve(Response.json({error:"Stale"},{status:503}));');
  await delay(100);
  assert.ok(await check(ready + ' && ' + notes + '.every(item=>item.hidden) && el("retry-settings").hidden'));
  assert.equal(await check('el("home-start").open'), false);

  await fixture({faults:['offline']});
  await act('el("refresh-results").click()');
  await wait('!el("retry-archive").hidden && !el("refresh-results").disabled');
  await act(`
    fill(el("run-search"),"Orange");
    select("structures");fill(el("structure-search"),"test");
    select("results");`);
  assert.ok(await check(notes + '.every(item=>!item.hidden && item.textContent.includes("précédente"))'));
  assert.equal(await check('el("run-results").childElementCount'), 1);
  await audit?.check('archive-stale');

  await fixture({faults:[]});
  await act(`
    window.fetch=(url,options)=>url==="/api/library"
      ? new Promise(resolve=>reads.push({signal:options.signal,resolve})) : liveRead(url,options);
    el("refresh-results").click();
    window.dispatchEvent(new Event("structure-saved"));
    window.dispatchEvent(new Event("structure-saved"));
    window.fetch=liveRead;`);
  assert.deepEqual(await check('reads.map(read=>read.signal.aborted)'), [true, true, false]);
  await act('reads[0].resolve(Response.json({error:"Stale"},{status:503}))');
  await delay(100);
  assert.ok(await check('el("refresh-results").disabled && el("refresh-pdf").disabled && el("retry-archive").disabled'));
  await act('liveRead("/api/library").then(response=>reads[2].resolve(response))');
  await wait('el("retry-archive").hidden && !el("refresh-results").disabled');
  await act('reads[1].resolve(Response.json({runs:[],structures:[],diseases:[],revision:"old"}))');
  await delay(100);
  assert.ok(await check(ready + ' && ' + notes + '.every(item=>item.hidden)'));
  assert.ok(await check('el("run-results").textContent.includes("Orange") && el("run-search").value==="Orange"'));

  await page.navigate(origin + '/?localized#results');
  await wait(ready + ' && document.documentElement.lang==="fr-CA" && !el("workspace").hasAttribute("data-starting")');
  assert.equal(await check('document.documentElement.classList.contains("classic")'),classic);
  assert.equal(await check('el("generation-run").value'),'sample-a');
  assert.ok(await check('el("panel-title").textContent.includes("Résultats de génération")'));
  await act('document.querySelector("[data-language=en]").click()');
  await wait('document.documentElement.lang==="en"');
  assert.equal(await check('el("generation-run").value'),'sample-a');
  await fixture({faults:['legacy']});
  await page.navigate(origin + '/?legacy#results');
  await wait('el("run-availability-message").textContent.includes("unavailable on this server")');
  assert.ok(await check('el("retry-controls").hidden && el("home-start").hidden'));
  assert.deepEqual((await fixture()).requests, []);
  console.log('Startup outages, slow reads, explicit retries, stale responses and older servers passed without posting actions.');
}

async function resetSamples() {
  await fixture();
  await fixture({release: 'disease'});
  await fixture({release: 'longevity'});
  for (const owner of ['disease', 'longevity']) {
    for (let attempt = 0; attempt < 20; attempt++) {
      const {running, session} = await (await fetch(origin + '/api/workflow?owner=' + owner)).json();
      if (!running) break;
      const response = await fetch(origin + '/api/workflow/stop', {method: 'POST', redirect: 'error',
        headers: {'Content-Type': 'application/json', 'X-Game-UI': '1', Origin: origin},
        body: JSON.stringify({owner, session}),
      });
      if (response.ok) break;
      if (attempt === 19) assert.fail('Could not close sample forms');
      await delay(100);
    }
  }
}

const touch = options.includes('--touch');
const axe = options.find(o => o.startsWith('--axe='))?.slice(6);
assert.ok(axe || !options.includes('--readability'), 'Pass --axe=<file> for rendered accessibility checks');
const classic = options.includes('--classic');
const size = options.includes('--reflow') ? [320, 640] : options.includes('--phone') || touch ? [390, 844] : [1366, 820];
await resetSamples();
try {
  await withTestPage(binary, async page => {
    const {wait, check} = run(page);
    console.log(page.version, size.join('×'), touch ? 'touch' : 'mouse');
    await page.viewport(...size, touch);
    await page.navigate(origin + '/');
    assert.equal(await check('matchMedia("(pointer: coarse)").matches'), touch);
    assert.ok(await check('document.title.startsWith("UI test")'));
    await wait('!el("home-start").hidden && el("start-run").textContent.includes("Blue")');
    if (classic) await page.evaluate('document.getElementById("theme-switch").click()');
    const audit = axe && await installAudit(page, axe);
    if (audit) console.log(JSON.stringify({version: page.version, size, touch, classic, axe: audit.axe}));
    const suites = {
      requests: testRequests, forms: testForms, recovery: testRecovery, peers: testPeers,
      closing: testPassiveClose, startup: testStartup, settings: testModelSettings,
      session: (page,audit)=>sessionAudit({page,audit,origin,fixture,run}),
    };
    if (options.includes('--panels')) {
      const {panelAudit} = await import('./smoke-panel-access.mjs');
      suites.panels = async (page,audit)=>{
        // Previous suites include intentional requests. Count every
        // request made during keyboard navigation independently.
        await fixture({clear:true});
        await panelAudit({page,audit,fixture,run});
      };
    }
    if (options.includes('--connections')) {
      const {connectionAudit,keyRecoveryAudit,catalogRecoveryAudit} = await import('./smoke-connections.mjs');
      suites.connections = async (page,audit) => {
        await connectionAudit({page,audit,origin,fixture,run});
        await keyRecoveryAudit({page,audit,origin,fixture,run});
        await catalogRecoveryAudit({page,audit,origin,fixture,run});
      };
    }
    if (options.includes('--defaults')) {
      const {defaultsAudit} = await import('./smoke-defaults.mjs');
      suites.defaults = (page,audit) => defaultsAudit({page,audit,origin,fixture,run});
    }
    assert.ok(!options.includes('--focus') || suites.panels, 'Use --focus with --panels');
    const selected = options.filter(key => !['--phone', '--touch', '--reflow', '--classic', '--manual', '--readability', '--focus'].includes(key) && !key.startsWith('--axe='));
    for (const key of selected) assert.ok(Object.hasOwn(suites, key.slice(2)), 'Unknown suite ' + key);
    for (const [key, test] of Object.entries(suites)) {
      if (!selected.length || selected.includes('--' + key)) await test(page, audit);
    }
    audit?.finish();
  }, {expectedResource});
} finally {
  await resetSamples();
}
