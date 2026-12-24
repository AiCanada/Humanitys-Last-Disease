import assert from "node:assert/strict";

// Exercise the status dialog through the same inert fixture, including
// delayed requests that resolve after a newer inventory has been accepted.
export async function sessionAudit({page,audit,origin,fixture,run}) {
  const {check,act,wait,click} = run(page);
  const row = key=>'document.querySelector("#session-reads [data-read='+key+']")';
  const state = (key,value)=>row(key)+'.dataset.state==="'+value+'"';
  const retry = key=>row(key)+'.querySelector("button")';
  const time = key=>row(key)+'.querySelector("time").dateTime';
  const dialog = 'el("session-dialog")';
  const open = async()=>{
    await click('el("session-open")');
    await wait(dialog+'.open && document.activeElement===el("session-close")');
    assert.ok(await check(dialog+'.scrollWidth<='+dialog+'.clientWidth+1'));
  };
  const close = async()=>{
    await page.key("Escape");
    await wait('!'+dialog+'.open');
  };

  await fixture({clear:true,faults:["offline"]});
  await page.navigate(origin+"/?services#machines");
  await wait(['settings','library','starts'].map(k=>state(k,"error")).join(" && ")+' && '+state("machines","ready"));
  await audit?.reload();
  await open();
  await checkTrue('el("session-label").textContent==="Check session" && !el("session-reads").textContent.includes("Demo")');
  for (const key of ["settings","library","starts"]) await checkTrue('!'+time(key)+' && !'+retry(key)+'.hidden');
  await audit?.check("session-offline");
  await click(dialog+'.querySelector("[data-language=fr-CA]")');
  await wait('el("session-title").textContent==="Session et affichage"');
  await wait(retry("settings")+'.textContent==="Réessayer"');
  for (const key of ["contrast","still","clean"]) await click('el("session-'+key+'")');
  await wait('["contrast","still","clean"].every(key=>document.documentElement.classList.contains("display-"+key))');
  await checkTrue('getComputedStyle(el("stars")).visibility==="hidden" && !el("auto-spin").checked');
  await checkTrue(dialog+'.scrollWidth<='+dialog+'.clientWidth+1');
  await audit?.check("session-strong-french");
  await fixture({faults:[]});
  await act('window.checkRequests=[];window.serviceFetch=window.fetch;window.fetch=(url,options)=>{'+
    'checkRequests.push([url,options?.method||"GET"]);return serviceFetch(url,options);};');
  for (const [i,key] of ["library","settings","starts"].entries()) {
    await act(retry(key)+'.focus()');
    await page.key("Enter");
    await wait(state(key,"ready"));
    await checkTrue('document.activeElement===el("session-close") && '+retry(key)+'.hidden');
    assert.match(await check(time(key)),/^\d{4}-\d{2}-\d{2}T/);
    assert.equal(await check('el("local-signal").dataset.status'),i===2?"ready":"error");
  }
  const reads=await check('checkRequests');
  assert.ok(reads.every(([,method])=>method==="GET"),JSON.stringify(reads));
  assert.deepEqual(reads.filter(([path])=>["/api/settings","/api/library","/api/starts"].includes(path)).map(([url])=>url),
    ["/api/library","/api/settings","/api/starts"]);
  await audit?.check("session-ready");
  await close();

  // Use the real input, but make responses arrive backwards. No data from
  // the machine is used for these two examples.
  await act('window.hostReads=[];window.fetch=(url,options)=>url.startsWith("/api/machines")?'+
    'new Promise(resolve=>hostReads.push({resolve,signal:options.signal})):serviceFetch(url,options);'+
    'el("machine-search").value="alpha";el("machine-search-button").click()');
  await wait('hostReads.length===1');
  await act('el("machine-search").value="beta";el("machine-search-button").click()');
  await wait('hostReads.length===2');
  await checkTrue('hostReads[0].signal.aborted && !hostReads[1].signal.aborted');
  await act('hostReads[1].resolve(Response.json({system:"Stable",hosts:["Beta"]}))');
  await wait(state("machines","ready")+' && el("host-list").textContent==="Beta"');
  const previous=await check(time("machines"));
  await act('hostReads[0].resolve(Response.json({system:"Stale",hosts:["Alpha"]}));el("refresh-machines").click()');
  await wait('hostReads.length===3');
  await act('hostReads[2].resolve(Response.json({hosts:null}))');
  await wait(state("machines","error"));
  await checkTrue('el("host-list").textContent==="Beta" && el("local-machine").textContent==="Stable"');
  assert.equal(await check(time("machines")),previous);
  await open();
  await checkTrue('!el("session-reads").textContent.includes("Beta")');
  await act('window.fetch=serviceFetch');
  await click(retry("machines"));
  await wait(state("machines","ready")+' && el("local-signal").dataset.status==="ready"');
  await close();
  await page.navigate(origin+"/?display#home");
  await wait('el("local-signal").dataset.status==="ready"');
  await checkTrue('["contrast","still","clean"].every(key=>el("session-"+key).checked) && !el("auto-spin").checked');
  await audit?.reload();
  await audit?.check("session-strong-home");
  await click('el("session-home")');
  await wait(dialog+'.open');
  await click(dialog+'.querySelector("[data-language=en]")');
  await wait('el("session-title").textContent==="Session and display"');
  for (const key of ["contrast","still","clean"]) await click('el("session-'+key+'")');
  await close();
  await checkTrue('!el("auto-spin").checked && ["contrast","still","clean"].every(key=>!document.documentElement.classList.contains("display-"+key))');
  assert.deepEqual((await fixture()).requests,[]);
  console.log("Independent read status, GET-only retry, old machine response, saved display and keyboard focus passed.");
  async function checkTrue(expr) {
    assert.ok(await check(expr),expr);
  }
}
