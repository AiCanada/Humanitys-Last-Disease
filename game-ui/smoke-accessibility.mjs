// Optional WCAG A/AA checks with a locally supplied axe-core build.
// Use only the synthetic smoke-workflows.py server. The app never loads axe.
import assert from 'node:assert/strict';
import {installAudit} from './smoke-axe.mjs';
import {setTimeout as delay} from 'node:timers/promises';
import {withTestPage} from './smoke-page.mjs';

const [binary, port, path, mode = 'desktop', lang = 'en', theme = 'dark'] = process.argv.slice(2);
assert.ok(binary && path && /^\d{1,5}$/.test(port));
assert.ok(['en', 'fr-CA'].includes(lang) && ['dark', 'classic'].includes(theme));
const size = {desktop: [1366, 820], phone: [390, 844], touch: [390, 844], reflow: [320, 640]}[mode];
assert.ok(size);
const origin = 'http://127.0.0.1:' + port;
const fixture = await (await fetch(origin + '/ui-check', {redirect: 'error'})).json();
assert.equal(fixture.fixture, 'two-sample-panels');
await withTestPage(binary, async ({version, evaluate, navigate, viewport}) => {
  await viewport(...size, mode === 'touch');
  await navigate(origin + '/');
  assert.equal(await evaluate('matchMedia("(pointer: coarse)").matches'), mode === 'touch');
  const audit = await installAudit({evaluate}, path);
  if (theme === 'classic') await evaluate('document.querySelector("#theme-switch").click()');
  if (lang !== 'en') await evaluate('window.gameLocale.select("fr-CA")');
  for (let i = 0; i < 100 && !await evaluate('!document.getElementById("home-start").hidden'); i++) await delay(50);
  assert.equal(await evaluate('document.documentElement.lang'), lang);
  const ids = await evaluate('Array.from(document.querySelectorAll("#tabs [role=tab]"), tab=>tab.id.slice(4))');
  assert.equal(ids.length, 11);
  console.log(JSON.stringify({version, mode, lang, theme, axe: audit.axe}));
  for (const id of [...ids, 'actions']) {
    if (id === 'actions') {
      await evaluate('document.getElementById("home-start").open = true');
    } else {
      const tab = 'document.getElementById("tab-' + id + '")';
      if (!await evaluate(tab + '.matches("[aria-selected=true]")')) await evaluate(tab + '.click()');
      assert.equal(await evaluate(tab + '.matches("[aria-selected=true]")'), true, id);
    }
    await audit.check(id);
  }

  await evaluate(`(() => {
    document.getElementById("home-start").open = false;
    const picker = document.querySelector(".window-pick[aria-controls=viewer]");
    (picker || document.getElementById("tab-viewer")).click();
    document.querySelectorAll("#view-controls details").forEach(d => { d.open = true; });
  })()`);
  assert.equal(await evaluate('document.getElementById("tab-viewer").ariaSelected'), 'true');
  await audit.check('view-options');
  await evaluate('document.getElementById("viewer-edit-structure").click()');
  const ready = 'document.querySelector("#structure-editor.se-docked")?.getClientRects().length > 0';
  for (let i = 0; i < 100 && !await evaluate(ready); i++) await delay(50);
  assert.equal(await evaluate(ready), true, 'The viewer should open the editor for the synthetic cage');
  assert.equal(await evaluate('document.getElementById("structure-editor").role'), 'group');
  assert.equal(await evaluate('document.getElementById("se-title").textContent'),
    lang === 'en' ? 'Edit Structure' : 'Modifier la structure');
  await audit.check('editor');
  await evaluate('document.querySelectorAll("#structure-editor details").forEach(d => { d.open = true; })');
  await audit.check('edit-options');
  audit.finish();
});
