// The fixture supplies two offline menus. All subsequent preference requests
// end in this page, including the writes whose acknowledgements are lost.
import assert from 'node:assert/strict';

function intercept() {
  const original = window.fetch;
  const state = window.defaultsTest = {posts: [], reads: 0};
  window.fetch = async (url,options) => {
    if (url === '/api/settings') {
      state.reads++;
      if (state.hold) return new Promise(resolve => { state.answer = resolve; });
      return Response.json(state.settings);
    }
    if (url === '/api/models' || url === '/api/custom-models') {
      state.posts.push([url,JSON.parse(options.body)]);
      if (state.drop) throw TypeError('No reply');
      if (state.conflict) return Response.json({error:'Changed elsewhere'}, {status:409});
      return Response.json(state.settings);
    }
    return original(url,options);
  };
  state.restore = () => { window.fetch = original; };
  return original('/api/settings').then(reply => reply.json()).then(body => { state.settings = body; });
}

export async function defaultsAudit({page,audit,origin,fixture,run}) {
  const {act,check,click,wait} = run(page);
  await fixture({clear:true, faults:['sample-defaults']});
  await page.navigate(origin+'/?defaults#power');
  await wait('el("model-first")?.options.length===3 && el("model-other")?.options.length===3');
  await act('select("power");return ('+intercept+')()');
  const ready = '!el("check-models").disabled && !el("check-power-models").disabled';
  const save = '!el("save-models").disabled && !el("save-power-models").disabled';
  const review = 'el("default-conflicts")';
  const cards = 'el("power-default-conflicts")';
  const values = () => check('["model-first","power-model-first","model-other","power-model-other"].map(id=>el(id).value)');
  const posts = () => check('defaultsTest.posts');
  const checkAgain = async (id='check-models') => {
    const reads = await check('defaultsTest.reads');
    await click('el("'+id+'")');
    await wait('defaultsTest.reads==='+(reads+1)+' && '+ready);
  };
  try {
    await audit?.reload();
    await act(`fill(el("power-model-first"),"second");
      fill(el("model-other"),"third");
      el("custom-id").value="unsaved";
      defaultsTest.settings.providers[0].selected="third";
      defaultsTest.conflict=true;
      defaultsTest.hold=true;
      el("save-models").focus();`);
    await page.key('Enter');
    await wait('typeof defaultsTest.answer==="function"');
    assert.ok(await check('el("save-models").disabled && el("save-power-models").disabled && '+
      'el("check-models").disabled && el("check-power-models").disabled && el("custom-fields").disabled'));
    await act('el("check-power-models").click();el("save-models").click();'+
      'defaultsTest.hold=false;defaultsTest.answer(Response.json(defaultsTest.settings))');
    await wait(ready+' && !'+review+'.hidden && !'+cards+'.hidden');
    assert.equal(await check('defaultsTest.reads'),1);
    assert.deepEqual(await posts(),[['/api/models',{changes:{first:'second',other:'third'},expected:{first:'demo',other:'demo'}}]]);
    assert.deepEqual(await values(),['second','second','third','third']);
    assert.equal(await check('el("custom-id").value'),'unsaved');
    assert.equal(await check('document.querySelectorAll("#model-review").length'),1);
    assert.equal(await check(review+'.querySelectorAll("fieldset").length'),1);
    assert.ok(await check('el("save-models").disabled && el("save-power-models").disabled'));
    await act(review+'.scrollIntoView({block:"center"})');
    await audit?.check('defaults-conflict');
    await act('document.querySelector("[data-language=fr-CA]").click()');
    await wait(review+'.textContent.includes("Garder mon choix")');
    assert.ok(await check('el("check-models").textContent.includes("Vérifier")'));
    assert.ok(await check('el("power-model-status").textContent.includes("Vérifiez")'));
    assert.ok(await check('[...document.querySelectorAll(".model-review fieldset,.model-actions")].every(e=>e.scrollWidth<=e.clientWidth+1)'));
    await audit?.check('defaults-conflict-fr');
    await act('document.querySelector("[data-language=en]").click()');
    await wait(review+'.textContent.includes("Keep mine")');
    await checkAgain('check-power-models');
    assert.ok(await check('!'+cards+'.hidden && el("save-power-models").disabled'));
    await click(cards+'.querySelectorAll("button")[1]');
    await wait(save+' && '+review+'.hidden');
    assert.equal((await posts()).length,1);
    assert.equal(await check('document.activeElement.id'),'save-power-models');
    await act('defaultsTest.conflict=false;defaultsTest.drop=true');
    await click('el("save-power-models")');
    await wait(save+' && el("model-status").textContent.includes("Save unconfirmed")');
    assert.deepEqual((await posts())[1],['/api/models',{changes:{first:'second',other:'third'},expected:{first:'third',other:'demo'}}]);

    // A failed or downgraded read may not discard the draft or opt out of protection.
    await act('defaultsTest.held=defaultsTest.settings;defaultsTest.settings={providers:[]}');
    await checkAgain();
    assert.ok(await check('el("model-status").dataset.error==="true"'));
    await act('defaultsTest.settings={...defaultsTest.held,conditionalModelUpdates:false}');
    await checkAgain();
    assert.ok(await check('el("power-model-status").dataset.error==="true"'));
    assert.deepEqual(await values(),['second','second','third','third']);
    await act(`defaultsTest.settings=defaultsTest.held;
      defaultsTest.settings.providers[0].selected="second";
      defaultsTest.settings.providers[1].selected="third"`);
    await checkAgain();
    assert.ok(await check('el("model-status").textContent==="Your choices match the saved defaults."'));
    await click('el("save-models")');
    assert.equal((await posts()).length,2);

    // One option disappears, while an untouched provider changes elsewhere.
    await act(`fill(el("model-first"),"third");
      defaultsTest.settings.providers[0].choices.pop();
      defaultsTest.settings.providers[1].selected="second"`);
    await checkAgain();
    assert.deepEqual(await values(),['third','third','second','second']);
    assert.ok(await check(review+'.textContent.includes("No longer offered") && el("model-first").selectedOptions[0].disabled'));
    assert.equal(await check(cards+'.querySelectorAll("button").length'),1);
    await checkAgain();
    await click(review+'.querySelector("button")');
    await wait(save+' && '+cards+'.hidden');
    assert.deepEqual(await values(),['second','second','second','second']);
    assert.equal(await check('el("model-first").options.length'),2);
    assert.equal((await posts()).length,2);

    // A custom-list write must not revive a stale value on an untouched provider.
    await act(`defaultsTest.drop=false;
      fill(el("model-first"),"demo");
      defaultsTest.settings.providers[1].selected="third";
      defaultsTest.settings.customModels=[{id:"new",provider:"other",model:"extra",label:"Extra"}];
      defaultsTest.settings.providers[1].choices.push({id:"extra",label:"Extra"});
      el("custom-editor").open=true;
      fill(el("custom-provider"),"other");
      fill(el("custom-id"),"extra")`);
    await click('el("custom-add")');
    await wait('defaultsTest.posts.length===3 && '+ready);
    assert.deepEqual(await values(),['demo','demo','third','third']);
    assert.deepEqual((await posts())[2],['/api/custom-models',{provider:'other',model:'extra'}]);
    assert.equal(await check('el("model-other").options.length'),4);
    await act('defaultsTest.settings.providers[0].selected="demo"');
    await click('el("save-models")');
    await wait(save+' && el("model-status").textContent==="Research model defaults saved."');
    assert.deepEqual((await posts()).slice(3),[['/api/models',{changes:{first:'demo'},expected:{first:'second'}}]]);
    const state = await fixture();
    assert.deepEqual(state.requests,[]);
    assert.deepEqual(state.cancels,[]);
    console.log('Guarded defaults, explicit review in both menus, missing replies, removed choices, independent edits and read-only confirmation passed.');
  } finally {
    await act('defaultsTest.restore()');
  }
}
