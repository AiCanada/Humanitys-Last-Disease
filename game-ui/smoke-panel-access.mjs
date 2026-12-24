// Extra workspace coverage on the two-sample fixture. Visit every tab
// without pressing any submission, upload or download control.
import assert from 'node:assert/strict';

async function focused(panel) {
  await new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(done)));
  const active=document.activeElement;
  if (!document.getElementById(panel)?.contains(active)) return null;
  const target=active.closest('.file-action') || active;
  const {x,y,width,height}=target.getBoundingClientRect();
  const points=[.5,.18,.82];
  const visible=points.some(a=>points.some(b=>{
    const hit=document.elementFromPoint(x+width*a,y+height*b);
    return !!hit && target.contains(hit);
  }));
  return {visible,id:active.id||active.name||active.localName,rect:[x,y,width,height].map(Math.round)};
}

export async function panelAudit({page,audit,fixture,run}) {
  const {act,wait,check}=run(page);
  const languages=['en','fr-CA'];
  const names=await check('Array.from(el("tabs").querySelectorAll("[role=tab]"),t=>t.getAttribute("aria-controls"))');
  assert.equal(names.length,11);
  let visits=0,stops=0,archives=0;
  const issues=[];
  for (const language of languages) {
    await check('gameLocale.select('+JSON.stringify(language)+')');
    await wait('document.documentElement.lang==="'+language+'"');
    for(const name of names) {
      const id=JSON.stringify(name);
      await act('select('+id+')');
      await wait('active()==='+id+' && !el('+id+').hidden && !el("workspace-panel").inert');
      await page.evaluate('document.fonts.ready.then(()=>new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(()=>done(true)))))');
      await act('el("panel-scroll").scrollTop=0');
      await audit?.check('panel-'+language+'-'+name);
      if (process.argv.includes('--focus')) {
        await act('el('+id+').focus({preventScroll:true})');
        assert.equal(await check('document.activeElement.id'),name);
        let count=0;
        for(;;) {
          assert.ok(++count<500, 'Focus did not leave '+name);
          await page.key('Tab');
          const result=await page.evaluate('('+focused+')('+id+')');
          if (!result) break;
          if (!result.visible) issues.push({language,name,...result});
          stops++;
        }
        if (name==="pdf") {
          // An offscreen native select in a closed details element could
          // steal WebKit focus. It must stay reachable after expansion.
          const summary='el("saved-pdf").querySelector("summary")';
          assert.equal(await check('el("saved-pdf").open'),false);
          await act(summary+'.focus()');
          await page.key('Tab');
          assert.equal(await check('el("saved-pdf").contains(document.activeElement)'),false);
          await act(summary+'.focus()');
          await page.key('Enter');
          await wait('el("saved-pdf").open && !el("pdf-run").disabled');
          await page.key('Tab');
          const picker=await page.evaluate('('+focused+')('+id+')');
          assert.equal(picker?.id,"pdf-run",JSON.stringify(picker));
          assert.ok(picker.visible,JSON.stringify(picker));
          await act(summary+'.focus()');
          await page.key('Enter');
          await wait('!el("saved-pdf").open');
          archives++;
        }
      }
      visits++;
    }
  }
  const state=await fixture();
  assert.deepEqual(state.requests,[]);
  if (process.argv.includes('--focus')) assert.ok(stops>80,'Expected to traverse panel controls');
  if (process.argv.includes('--focus')) assert.equal(archives,languages.length);
  console.log(JSON.stringify({visits,stops,archives,issues}));
  assert.deepEqual(issues,[],'Focus must remain visible inside the active panel');
}
