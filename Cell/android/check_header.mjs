// Empty service inventories let a real launch succeed. No remote providers,
// checkpoints, files or job endpoints are used by the connection tests.
import assert from 'node:assert/strict';

export const inventories = {
  '/api/settings': {
    providers: [{id:'fixture',label:'Offline',selected:'demo',choices:[{id:'demo',label:'Demo'}]}],
    keys: {fixture:{slots:[]}}, keyError:'', customModels:[], checkpoint:{checkpoint:'Local sample'},
  },
  '/api/starts': {
    proteina:{label:'Offline'}, checkpoints:{selected:'fixture',choices:[{id:'fixture',label:'Sample'}]},
    designs:[],screens:[],refolds:[],validation:[],results:[],
  },
  '/api/library': {diseases:[],structures:[],runs:[],revision:'fixture'},
};

export async function checkIndicator(evaluate, until, mirror) {
  const name = mirror ? 'Desktop Mirror' : 'Cell CPU';
  const indicator = () => evaluate(`(() => {
    const button = document.getElementById("${mirror?'local-signal':'phone-connection'}");
    const dot = ${mirror ? 'getComputedStyle(button.firstElementChild)' : 'getComputedStyle(button,"::before")'};
    const style = getComputedStyle(button), box=button.getBoundingClientRect();
    return {color:dot.backgroundColor, background:style.backgroundColor, text:style.color, border:style.borderColor,
      box:[box.left,box.top,box.width,box.height]};
  })()`);
  const ready = 'rgb(0, 255, 72)';
  await until(async ()=>(await indicator()).color===ready, name+' never became active');
  const initial=await indicator();
  assert.equal(initial.background, 'rgba(11, 27, 33, 0.83)', name+' desktop background');
  assert.equal(initial.border, 'rgb(45, 80, 88)', name+' desktop border');
  // Induce a read warning, start a retry and only then provide the new data.
  // The warning must stay yellow right up to the successful read.
  await evaluate('window.testSignal=gameSession.start("library",()=>{}); testSignal("error")');
  const warning={...initial,color:'rgb(255, 211, 78)'};
  assert.deepEqual(await indicator(),warning,name+' warning should change only the dot');
  await evaluate('window.testSignal=gameSession.start("library",()=>{})');
  assert.deepEqual(await indicator(),warning,'No false ready during retry');
  await evaluate('testSignal("ready");delete window.testSignal');
  assert.deepEqual(await indicator(),initial,name+' did not recover');
  if (!mirror) {
    await evaluate(`document.getElementById("phone-connection").dataset.cpu="unavailable";
      document.getElementById("session-home").click()`);
    const description = () => evaluate(`document.getElementById("phone-connection").getAttribute("aria-description")`);
    const feedback = () => evaluate('document.getElementById("session-feedback").textContent');
    assert.deepEqual(await indicator(),warning);
    assert.match(await feedback(),/open local files, edit and save copies/);
    assert.equal(await feedback(),await description());
    await evaluate('gameLocale.select("fr-CA")');
    await until(async()=>/fichiers locaux/.test(await description()),'Missing French service explanation');
    assert.equal(await feedback(),await description());
    await evaluate('gameLocale.select("en")');
    await until(async()=>/open local files/.test(await description()),'Missing English service explanation');
    await evaluate('document.getElementById("phone-connection").dataset.cpu="ready"');
    assert.equal(await description(),null);
    assert.doesNotMatch(await feedback(),/open local files/);
    await evaluate('document.getElementById("session-close").click()');
    assert.deepEqual(await indicator(),initial);
  }
  console.log(name+' green on launch, yellow during warning and retry, identical geometry and rest of button.');
}

// The Android view cannot remove its native padding until the browser
// returns true for the actual camera rectangle. Exercise both outcomes.
export async function checkCutout(evaluate, cover) {
  const geometry = [];
  const fit = rect => evaluate('gameCameraHeader(' + rect.join(',') + ')');
  const active = () => evaluate('document.documentElement.hasAttribute("data-camera")');
  assert.equal(await active(), false);
  for (const lang of ['fr-CA','en']) {
    await evaluate('gameLocale.select("' + lang + '")');
    await evaluate('document.fonts.ready.then(()=>true)');
    assert.equal(await fit(cover), true, 'Cover camera should fit in '+lang);
    const state = await evaluate(`(() => {
      const rect = selector => document.querySelector(selector).getBoundingClientRect();
      const brand = rect('.brand'), controls = rect('.session-tools'), title = rect('.workspace-title');
      const [width,left,right,top] = ${JSON.stringify(cover)};
      const scale = innerWidth / width, theme = rect("#theme-switch");
      const caption = document.querySelector('#mirror-label, #phone-connection[data-cpu] span');
      const words = document.createRange();
      words.selectNodeContents(caption);
      const lines = Array.from(words.getClientRects()).filter(r=>r.width>0);
      const twoLines = lines.length===2 && lines[0].top<lines[1].top;
      const clear = brand.right<=left*scale-6 && controls.left>=right*scale+6 &&
        title.top>=top*scale+4 && title.top>=brand.bottom && title.bottom<rect('.masthead').bottom &&
        theme.right<=innerWidth && (theme.bottom<=title.top || theme.left>title.right);
      const buttons = [...document.querySelectorAll('.masthead button, .masthead a')].filter(b=>b.offsetWidth);
      const taps = buttons.every(button => {
        const b=button.getBoundingClientRect();
        return b.width>=24 && b.height>=24 && button.contains(document.elementFromPoint(b.x+b.width/2,b.y+b.height/2));
      });
      return {clear,taps,twoLines,sameRow:theme.top===controls.top && theme.bottom===controls.bottom &&
        title.top>theme.bottom && title.top-theme.bottom<=2.1,
        controls:buttons.length,overflow:document.body.scrollWidth-innerWidth};
    })()`);
    assert.deepEqual(state,{clear:true,taps:true,twoLines:true,sameRow:true,controls:4,overflow:0});
    geometry.push(await evaluate(`['.masthead','.brand','.workspace-title','.session-tools',
      '#phone-connection[data-cpu], #local-signal:has(#mirror-label)','#language-switch','#theme-switch'].map(s=>{
        const r=document.querySelector(s).getBoundingClientRect();
        return [r.left,r.top,r.width,r.height];
      })`));
    for (const blocked of [[968,320,648,95],[968,453,515,154],[968,760,837,95],
                            [968,0,0,0],[0,1,2,3],[]]) {
      assert.equal(await fit(blocked),false,'Must retain safe inset for '+blocked);
      assert.equal(await active(),false,'No obsolete camera layout after a resize');
      assert.equal(await fit(cover),true,'Camera layout should recover');
    }
    assert.equal(await fit([]),false);
  }
  console.log('Camera space, touch targets, two languages and safe fallback passed at '+cover[0]+' physical pixels.');
  return geometry;
}
