// Run only with the two-sample fixture. Use the regular controls and
// browser clock, but intercept every account operation in memory. The
// editor changes the model label on an empty slot without using a key.
import assert from 'node:assert/strict';

function intercept(readKeys = false) {
  const original = window.fetch;
  const calls = window.connectionCalls = [];
  const routes = ['/api/account-models','/api/custom-models','/api/keys'];
  if (readKeys) routes.push('/api/settings');
  window.fetch = (url,options) => {
    if (!routes.includes(url)) return original(url,options);
    const data = JSON.parse(options.body || '{}');
    if (url==='/api/settings' && (options.body || options.method)) throw Error('Expected a read-only check');
    if (data.secret) throw Error('Unexpected account input');
    return new Promise((resolve,reject) => {
      const call = {url,requestId:data.requestId,reply:(body,status=200)=>resolve(Response.json(body,{status}))};
      calls.push(call);
      options.signal?.addEventListener('abort',()=>{
        call.aborted = true;
        reject(options.signal.reason);
      },{once:true});
    });
  };
  window.restoreConnectionFetch = () => { window.fetch = original; };
}

export async function connectionAudit({page,audit,origin,fixture,run}) {
  const {act,check,wait,click} = run(page);
  await fixture({clear:true,faults:['sample-account']});
  await page.navigate(origin+'/?connections#power');
  const edit = 'document.querySelector("#provider-openai .key-row button")';
  await wait('el("model-openai")?.options.length===2 && '+edit);
  await act('select("power"); ('+intercept+')();fill(el("power-model-openai"),"second");');
  const post = async (target,url,reply) => {
    const index = await check('connectionCalls.length');
    await click(target);
    await wait('connectionCalls.length==='+ (index+1));
    assert.equal(await check('connectionCalls.at(-1).url'),'/api/'+url);
    if (reply) await act('connectionCalls.at(-1).reply('+JSON.stringify(reply)+')');
  };
  const slot = (revision,model) => ({keys:{openai:{revision,slots:model ? [{model}] : []}}});
  const keyReady = '!el("save-key").disabled && !el("remove-key").disabled && el("key-dialog").open';
  const listReady = '!el("account-load").disabled';
  const modelReady = '!el("custom-fields").disabled && !el("save-power-models").disabled';
  const error = 'el("custom-status").dataset.error==="true"';
  const provider = {id:'openai',label:'Offline account',selected:'demo',
    choices:[{id:'demo',label:'Demo'},{id:'second',label:'Second'}]};
  const added = {id:'sample',provider:'openai',model:'extra',label:'Extra'};
  const catalog = {providers:[{...provider,choices:[...provider.choices,{id:'extra',label:'Extra'}]}],customModels:[added]};
  const empty = {providers:[provider],customModels:[]};
  try {
    await audit?.reload();
    await audit?.check('account-panel');
    if (page.call) {
      const {root} = await page.call('DOM.getDocument');
      const {nodeId} = await page.call('DOM.querySelector',{nodeId:root.nodeId,selector:'#provider-openai .key-row button'});
      for (const [lang,action,slot] of [['en','Edit / remove','Saved key 1'],['fr-CA','Modifier ou retirer','Clé enregistrée 1']]) {
        await act('gameLocale.select('+JSON.stringify(lang)+')');
        await wait(edit+'.textContent==='+JSON.stringify(action));
        const {nodes} = await page.call('Accessibility.getPartialAXTree',{nodeId,fetchRelatives:false});
        assert.equal(nodes[0].name.value,[action,'Offline account',slot,'Demo'].join(' '));
      }
      await act('gameLocale.select("en")');
      await wait(edit+'.textContent==="Edit / remove"');
    }
    await post('el("list-openai-models")','account-models');
    await click(edit);
    await wait('el("key-dialog").open');
    await act('fill(el("key-model"),"second")');
    await post('el("save-key")','keys');
    await act('el("save-key").click();el("remove-key").click()');
    await wait('connectionCalls.length===2 && connectionCalls.every(row=>row.aborted) && '+keyReady+' && '+listReady,24000);
    assert.ok(await check('el("key-editor-status").dataset.error==="true" && '+error));
    assert.ok(await check('el("key-model").value==="second" && !el("key-value").value'));
    assert.ok(await check('el("provider-openai").querySelector(".key-row").textContent.includes("Demo")'));
    await audit?.check('unconfirmed-account-settings');
    // An unrelated success, a missing revision or a stale answer cannot
    // confirm the change. Keep the dialog and original slot intact.
    for (const wrong of [{},slot('offline-2','demo'),slot('offline-1','second')]) {
      await post('el("save-key")','keys',wrong);
      await wait(keyReady+' && el("key-editor-status").dataset.error==="true"');
      assert.ok(await check('el("provider-openai").querySelector(".key-row").textContent.includes("Demo")'));
    }
    await post('el("save-key")','keys',slot('offline-2','second'));
    await wait('!el("key-dialog").open && el("provider-openai").querySelector(".key-row").textContent.includes("Second")');
    await click(edit);
    await post('el("remove-key")','keys',slot('offline-2','second'));
    await wait(keyReady+' && el("key-editor-status").dataset.error==="true"');
    await post('el("remove-key")','keys',slot('offline-3'));
    await wait('!el("key-dialog").open && !'+edit);

    await act('el("account-load").focus()');
    await page.key('Enter');
    await wait('connectionCalls.length===9 && el("account-load").disabled');
    await act('connectionCalls.at(-1).reply({models:["extra","extra"]})');
    await wait(listReady+' && '+error+' && el("account-choices").hidden');
    await wait('document.activeElement===el("account-load")',1500);
    assert.equal(await check('document.activeElement.id'),'account-load');
    assert.ok(await check('visible(el("account-load"))'),'The restored account button is clipped');
    await post('el("account-load")','account-models',{models:['extra']});
    await wait(listReady+' && !el("account-choices").hidden');
    await act('fill(el("account-models"),"extra")');
    await post('el("account-load")','account-models');
    await act('el("custom-add").focus()');
    await page.key('Enter');
    await wait('connectionCalls.length===12 && el("custom-fields").disabled');
    await act('el("custom-add").click();connectionCalls.at(-1).reply('+JSON.stringify(empty)+')');
    await wait(modelReady+' && '+error);
    await wait('document.activeElement===el("custom-add")',1500);
    assert.equal(await check('document.activeElement.id'),'custom-add');
    assert.ok(await check('connectionCalls.at(-2).aborted && el("custom-id").value==="extra" && !el("custom-saved").children.length'));
    await post('el("custom-add")','custom-models',catalog);
    await wait(modelReady+' && el("custom-saved").children.length===1');
    await audit?.check('custom-model-saved');
    const remove = 'el("custom-saved").querySelector("button")';
    await post(remove,'custom-models',catalog);
    await wait(modelReady+' && '+error+' && el("custom-saved").children.length===1');
    await post(remove,'custom-models',empty);
    await wait(modelReady+' && !el("custom-saved").children.length');
    assert.ok(await check('el("model-openai").value==="second" && el("power-model-openai").value==="second"'));
    assert.equal(await check('connectionCalls.length'),15);
    const state = await fixture();
    assert.deepEqual(state.requests,[]);
    assert.deepEqual(state.cancels,[]);
    console.log('Stalled account list, stalled key dialog, stale edit and removal replies, duplicate list, superseded reads and confirmed catalog updates passed offline.');
  } finally {
    await act('restoreConnectionFetch()');
    await fixture({clear:true});
  }
}

// A fragment-only navigation can leave an old test's saved slots in place.
let recoveryPage = 0;

// Two servers may offer the same model name. Never contact either server.
export async function catalogRecoveryAudit({page,audit,origin,fixture,run}) {
  const {act,check,wait,click} = run(page);
  await fixture({clear:true,faults:['sample-account','key-receipts']});
  await page.navigate(origin+'/?catalog-confirmations='+(++recoveryPage)+'#power');
  await wait('el("model-openai")?.options.length===2 && !el("custom-fields").disabled');
  await act('select("power");('+intercept+')(true);el("custom-editor").open=true;'+
    'fill(el("power-model-openai"),"second");fill(el("custom-provider"),"custom");'+
    'fill(el("custom-id"),"local");fill(el("custom-url"),"https://sample.invalid/");fill(el("custom-name"),"Sample")');
  const provider = {id:'openai',label:'Offline account',selected:'demo',
    choices:[{id:'demo',label:'Demo'},{id:'second',label:'Second'}]};
  const item = {id:'example',provider:'custom',model:'local',label:'Sample',
    url:'https://sample.invalid/v1/chat/completions',hasKey:false};
  const add = 'el("custom-add")';
  const remove = 'el("custom-saved").querySelector("button")';
  const ready = '!el("custom-fields").disabled && !el("save-models").disabled';
  const error = 'el("custom-status").dataset.error==="true"';
  const ids = new Set();
  const post = async target => {
    const count = await check('connectionCalls.length');
    await click(target);
    await wait('connectionCalls.length==='+(count+1)+' && el("custom-fields").disabled');
    assert.equal(await check('connectionCalls.at(-1).url'),'/api/custom-models');
    const id = await check('connectionCalls.at(-1).requestId');
    assert.match(id,/^[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}$/);
    assert.ok(!ids.has(id),'A new submission must use a new confirmation ID');
    ids.add(id);
    return id;
  };
  const reply = async (requestId,customModels) => {
    const body = {providers:[provider],customModels,requestId};
    await act('connectionCalls.at(-1).reply('+JSON.stringify(body)+')');
    await wait(ready);
    assert.ok(await check('el("model-openai").value==="second" && el("power-model-openai").value==="second"'));
  };
  try {
    await audit?.reload();
    await act('return document.fonts.ready.then(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve(true)))))');
    const first = await post(add);
    await reply(undefined,[item]);
    assert.ok(await check(error+' && !el("custom-saved").children.length'));
    for (const mismatch of [{url:'https://other.invalid/v1/chat/completions'},{url:'https://sample.invalid/other'},
      {label:'Other'},{hasKey:true},{url:'invalid'}]) {
      await reply(await post(add),[{...item,...mismatch}]);
      assert.ok(await check(error+' && !el("custom-saved").children.length && el("custom-name").value==="Sample"'+
        ' && el("custom-url").value==="https://sample.invalid/" && el("custom-id").value==="local"'));
    }
    await post(add);
    await reply(first,[item]);
    assert.ok(await check(error+' && !el("custom-saved").children.length'));
    await audit?.check('custom-server-unconfirmed');
    const saved = await post(add);
    await reply(saved,[item]);
    assert.ok(await check('el("custom-saved").children.length===1 && !el("custom-name").value && !el("custom-id").value'));
    const address = 'el("custom-saved").querySelector("bdi")';
    assert.equal(await check(address+'.textContent'),item.url);
    assert.ok(await check(address+'.clientWidth >= el("custom-saved").querySelector(".key-row").clientWidth-2 && '+
      address+'.scrollWidth <= '+address+'.clientWidth+1'),'The server address needs the full row width');
    const refresh = async customModels => {
      await click('el("check-models")');
      await wait('el("check-models").disabled && connectionCalls.at(-1).url==="/api/settings"');
      const body = {providers:[provider],customModels};
      await act('connectionCalls.at(-1).reply('+JSON.stringify(body)+')');
      await wait('!el("check-models").disabled');
      assert.ok(await check('el("model-openai").value==="second" && !el("refresh-keys").disabled && '+
        'el("custom-id").value==="draft" && el("custom-saved").children.length===1'));
    };
    await act('fill(el("custom-id"),"draft")');
    await refresh(null);
    assert.ok(await check(error+' && el("custom-fields").disabled && el("custom-remove-0").disabled'));
    await act('el("custom-remove-0").click();el("custom-add").click()');
    assert.equal(await check('connectionCalls.at(-1).url'),'/api/settings');
    await audit?.check('custom-catalog-unavailable');
    await refresh([item]);
    assert.ok(await check(ready+' && !el("custom-remove-0").disabled && el("custom-status").textContent==="Custom model list refreshed."'));
    await post(remove);
    await reply(saved,[]);
    assert.ok(await check(error+' && el("custom-saved").children.length===1'));
    await reply(await post(remove),[]);
    assert.ok(await check('!el("custom-saved").children.length && el("custom-status").textContent==="Model removed."'));
    assert.equal(await check('connectionCalls.filter(c=>c.url==="/api/custom-models").length'),10);
    assert.equal(await check('connectionCalls.length'),12);
    const state = await fixture();
    assert.deepEqual(state.requests,[]);
    assert.deepEqual(state.cancels,[]);
    console.log('Custom server, path, label, key status and matching confirmation IDs passed for additions and removals.');
  } finally {
    await act('restoreConnectionFetch()');
    await fixture({clear:true});
  }
}

// Never use a real key. Each response is generated inside the sample page.
export async function keyRecoveryAudit({page,audit,origin,fixture,run}) {
  const {act,check,wait,click} = run(page);
  await fixture({clear:true,faults:['sample-account','key-receipts']});
  await page.navigate(origin+'/?key-refresh='+(++recoveryPage)+'#power');
  const edit = 'document.querySelector("#provider-openai .key-row button")';
  await wait('el("model-openai")?.options.length===2 && '+edit);
  await act('select("power");('+intercept+')(true);'+
    'fill(el("power-model-openai"),"second");el("custom-id").value="still pending"');
  // Finish the initial panel layout before the first real pointer click
  // near its lower edge. The click helper still requires an exact hit.
  await act('return document.fonts.ready.then(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve(true)))))');
  const loading = 'el("refresh-keys").disabled';
  const ready = '!el("refresh-keys").disabled';
  const status = 'el("key-editor-status")';
  const button = 'el("check-key-change")';
  const panel = 'el("key-dialog").open';
  const slot = (revision,model) => ({keys:{openai:{revision,slots:[{model}]}}});
  const answer = (data,code=200) => act('connectionCalls.at(-1).reply('+JSON.stringify(data)+','+code+')');
  const send = async (target,api) => {
    const i = await check('connectionCalls.length');
    await click(target);
    await wait('connectionCalls.length==='+(i+1)+' && '+loading);
    assert.equal(await check('connectionCalls.at(-1).url'),'/api/'+api);
  };
  const unknown = async () => {
    await click(edit);
    await wait(panel);
    await act('fill(el("key-model"),"second")');
    await send('el("save-key")','keys');
    await answer({});
    await wait(ready+' && !'+button+'.hidden && '+status+'.dataset.error==="true"');
  };
  const intact = async () => {
    assert.ok(await check('el("model-openai").value==="second" && el("power-model-openai").value==="second"'+
      ' && el("custom-id").value==="still pending" && el("retry-settings").hidden'));
  };
  try {
    await audit?.reload();
    await unknown();
    await send(button,'settings');
    assert.equal(await check('el("close-key-dialog").disabled'),false);
    assert.ok(await check('el("save-key").disabled && el("remove-key").disabled'));
    await page.key('Escape');
    await wait('!'+panel+' && '+ready+' && connectionCalls.at(-1).aborted');
    await answer(slot('late','second'));
    await intact();
    // Exercise a replacement with an unchanged model label entirely in
    // memory. No value reaches even the fixture's request recorder.
    await click(edit);
    await wait(panel);
    await act(`const original=window.fetch;
      window.fetch=(path,options)=>{
        if(path!=="/api/keys")return original(path,options);
        const body=JSON.parse(options.body);
        window.replacedOnly=body.mode==="edit" && body.model==="demo" && body.secret==="sample";
        window.fetch=original;
        const reply=${JSON.stringify(slot("offline-1","demo"))};
        reply.requestId=body.requestId;
        return Promise.resolve(Response.json(reply));
      };
      fill(el("key-value"),"sample")`);
    await click('el("save-key")');
    await wait('window.replacedOnly && '+ready+' && !'+button+'.hidden && '+status+'.dataset.error==="true"');
    assert.ok(await check(panel+' && !el("key-value").value'));
    await page.key('Escape');
    await wait('!'+panel);
    await unknown();
    for (const invalid of [slot('', 'demo'),slot('offline-1','second'),{}]) {
      await send(button,'settings');
      await answer(invalid);
      await wait(ready+' && '+status+'.textContent.includes("Could not check saved keys")');
      assert.ok(await check(panel+' && el("key-model").value==="second" && !el("key-value").value'));
    }
    await send(button,'settings');
    await answer(slot('offline-1','demo'));
    await wait(ready+' && '+status+'.textContent.includes("unchanged")');
    assert.ok(await check(panel+' && el("key-model").value==="second"'));
    await audit?.check('key-list-unchanged');
    await send(button,'settings');
    await answer(slot('offline-2','second'));
    await wait('!'+panel+' && '+ready+' && el("keys-status").textContent.includes("Review the refreshed list")');
    assert.ok(await check('el("provider-openai").querySelector(".key-row").textContent.includes("Second")'));
    await intact();

    // If a conflict is followed by a failed read, retry only the slot list.
    await click(edit);
    await wait(panel);
    await send('el("remove-key")','keys');
    await answer({error:'Saved keys changed.'},409);
    await wait('!'+panel+' && connectionCalls.at(-1).url==="/api/settings"');
    await answer({},503);
    await wait(ready+' && el("add-openai").disabled && el("keys-status").dataset.error==="true"');
    await intact();
    // WebKit can receive Enter while the previous scroll position is
    // still in effect. Exercise that race deterministically on every engine.
    await act('el("panel-scroll").scrollTop=el("panel-scroll").scrollHeight;el("refresh-keys").focus({preventScroll:true})');
    await page.key('Enter');
    await wait(loading+' && connectionCalls.at(-1).url==="/api/settings"');
    const count = await check('connectionCalls.length');
    await act('el("refresh-keys").click()');
    await answer(slot('offline-3','demo'));
    await wait(ready+' && !el("add-openai").disabled && '+edit);
    assert.equal(await check('connectionCalls.length'),count);
    assert.equal(await check('document.activeElement.id'),'refresh-keys');
    assert.ok(await check('visible(el("refresh-keys"))'),'The restored refresh button is clipped');
    assert.equal(await check('connectionCalls.filter(c=>c.url==="/api/keys").length'),3);
    assert.ok(await check('el("provider-openai").querySelector(".key-row").textContent.includes("Demo")'));
    await intact();
    await audit?.check('key-list-refreshed');
    // Matching labels and a different revision alone are insufficient.
    // A late success from the previous edit must leave this dialog open.
    await click(edit);
    await wait(panel);
    await act('fill(el("key-model"),"second")');
    const success = slot('offline-4','second');
    await send('el("save-key")','keys');
    const earlier = await check('connectionCalls.at(-1).requestId');
    assert.match(earlier,/^[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}$/);
    await answer(success);
    await wait(ready+' && '+panel+' && !'+button+'.hidden');
    await send('el("save-key")','keys');
    assert.notEqual(await check('connectionCalls.at(-1).requestId'),earlier);
    await answer({...success,requestId:earlier});
    await wait(ready+' && '+panel+' && !'+button+'.hidden');
    await send('el("save-key")','keys');
    const current = await check('connectionCalls.at(-1).requestId');
    await answer({...success,requestId:current});
    await wait(ready+' && !'+panel+' && el("keys-status").textContent==="Key saved."');
    assert.equal(await check('connectionCalls.filter(c=>c.url==="/api/keys").length'),6);
    await click(edit);
    await wait(panel);
    await send('el("save-key")','keys');
    const repeat = await check('connectionCalls.at(-1).requestId');
    assert.notEqual(repeat,current);
    await answer({...success,requestId:repeat,unchanged:true});
    await wait(ready+' && !'+panel+' && el("keys-status").textContent==="Key already up to date."');
    await intact();

    // A successful edit replaces the displayed list for every provider.
    // A malformed second card must not be allowed to overwrite its last good list.
    const choices = [{id:'demo',label:'Demo'},{id:'second',label:'Second'}];
    await click('el("check-models")');
    await wait('el("check-models").disabled && connectionCalls.at(-1).url==="/api/settings"');
    await answer({providers:['openai','other'].map(id=>({id,label:id,selected:'demo',choices})),customModels:[]});
    await wait('!el("check-models").disabled && el("model-other")');
    const other = {revision:'other-1',slots:[{model:'demo'}]};
    await send('el("refresh-keys")','settings');
    await answer({keys:{...success.keys,other}});
    await wait(ready+' && el("provider-other-key-0-edit")');
    await click(edit);
    await wait(panel);
    await act('fill(el("key-model"),"demo")');
    const changed = slot('offline-5','demo');
    for (const broken of [{slots:other.slots},{revision:other.revision,slots:[]}]){
      await send('el("save-key")','keys');
      await answer({requestId:await check('connectionCalls.at(-1).requestId'),keys:{...changed.keys,other:broken}});
      await wait(ready+' && '+panel+' && !'+button+'.hidden && '+status+'.dataset.error==="true"');
      assert.ok(await check('el("provider-other-key-0-edit") && el("provider-openai-key-0-model").textContent==="Second"'));
    }
    await send('el("save-key")','keys');
    await answer({requestId:await check('connectionCalls.at(-1).requestId'),keys:{...changed.keys,other}});
    await wait(ready+' && !'+panel+' && el("provider-openai-key-0-model").textContent==="Demo"');
    assert.equal(await check('connectionCalls.filter(c=>c.url==="/api/keys").length'),10);
    await intact();
    const state = await fixture();
    assert.deepEqual(state.requests,[]);
    assert.deepEqual(state.cancels,[]);
    console.log('Key-list recovery, canceled reads, inconsistent revisions, stale rows, draft retention and keyboard retry passed.');
  } finally {
    await act('restoreConnectionFetch()');
    await fixture({clear:true});
  }
}
