// The temporary profile contains only the bundled cage. The network harness
// rejects every request to the server's save endpoint.
import assert from 'node:assert/strict';

const copies = count => `el("structure-results").childElementCount===${count} &&
  el("structure-results").querySelectorAll(".device-copy button.result-button").length===${count} &&
  el("structure-results").querySelectorAll(".device-copy button.square-button").length===${count} &&
  el("structure-results").querySelectorAll("button").length===${2*count}`;

export async function checkDeviceCopies({read, evaluate, until, tap, tab, change, navigate, verifyDrawing, viewport, cover}) {
  const action = name => tap('#structure-editor [data-action=' + name + ']');
  const edit = async () => {
    await tap('#scene-edit-structure');
    await until('workspace.dataset.draft==="editing" && !!q("[data-field=atX]")', 'Reopen editor');
  };
  const coordinate = () => read('return q("[data-field=atX]").valueAsNumber');
  const name = 'Scène 04';
  const nameField = '#structure-editor [data-field=copy]';
  const form = '#structure-editor .se-save-fields';
  const count = () => evaluate('deviceStructureCopies.list().then(rows => rows.length)');
  const entries = () => evaluate('deviceStructureCopies.list().then(rows => rows.map(row => row.name))');
  await edit();
  const before = await coordinate();
  const after = Math.round((before + 1) * 1000) / 1000;
  await change('[data-field=atX]', String(after));
  await action('apply');
  assert.equal(await coordinate(), after);
  assert.equal(await count(), 0);
  await action('save');
  await until('!q(".se-save-fields").hidden && q(".se-save-fields").textContent.includes("cet appareil")',
    'Phone save location must be translated');
  const ready = `["[data-field=copy]","[data-field=format]","[data-action=save]"].every(selector => {
    const control=q("#structure-editor "+selector), b=control.getBoundingClientRect();
    return b.height>=44 && [b.y+2,b.bottom-2].every(y=>control.contains(document.elementFromPoint(b.x+b.width/2,y)));
  })`;
  await until(ready, 'Save name, format and confirmation must be visible without another swipe');
  await viewport([cover[0], Math.round(cover[1] * .56)]);
  await until(ready, 'Short viewport with keyboard');
  await viewport(cover);
  await until(ready, 'Full cover after keyboard');
  await change(form + ' [data-field=format]', 'cif');
  await change(nameField, name);
  // Abort after both add() requests succeeded but before their transaction
  // commits. A save confirmation at either request's success would lose data.
  await read(`const original = IDBObjectStore.prototype.add;
    IDBObjectStore.prototype.add = function (...args) {
      const request = original.apply(this, args);
      if (this.name === "files") {
        IDBObjectStore.prototype.add = original;
        request.addEventListener("success", () => { window.testAbort = true; this.transaction.abort(); });
      }
      return request;
    };`);
  await action('save');
  await until('window.testAbort && q(".se-status").dataset.error==="true" && ' +
    'q(".se-status").textContent.includes("inaccessible")', 'Interrupted save');
  assert.equal(await count(), 0);
  assert.equal(await read('return !q(".se-dirty").hidden && !q("[data-action=undo]").disabled'), true);
  assert.equal(await coordinate(), after);
  await action('save');
  await until('q(".se-dirty").hidden && q(".se-save-fields").hidden', 'Saved on retry');
  assert.deepEqual(await entries(), [name + '.cif']);
  await change('[data-field=atX]', String(after + 2));
  await action('apply');
  await action('save');
  await change(nameField, name.toLowerCase().normalize('NFD'));
  await action('save');
  await until('q(".se-status").dataset.error==="true" && q(".se-status").textContent.includes("existe déjà")',
    'Duplicate name in a different case and normalization');
  assert.equal(await count(), 1);
  assert.equal(await read('return !q(".se-dirty").hidden'), true);
  assert.equal(await coordinate(), after + 2);
  await action('close');
  await until('q(".se-question[open]")?.textContent.includes("cet appareil")', 'Save on Finish');
  await change('.se-question [data-field=copy]', 'Page 02');
  await change('.se-question [data-field=format]', 'pdb');
  await tap('.se-question button[value=save]');
  await until('!workspace.dataset.draft && el("specimen-title").textContent==="Page 02.pdb"', 'Show saved copy');
  assert.deepEqual(await entries(), ['Page 02.pdb', name + '.cif']);

  // Force a new document, a new editor and a new inventory. The intercepted
  // service always returns an empty archive. Reopen using actual list rows.
  await navigate('/');
  await tab('structures');
  await change('#structure-source', 'edited');
  await until(copies(2), 'Persisted copies');
  for (const [search, file, expected] of [['scene', name + '.cif', after], ['page', 'Page 02.pdb', after + 2]]) {
    await change('#structure-search', search);
    await until(copies(1), 'Search device library');
    assert.equal(await read('return q("#structure-results bdi").textContent'), file);
    await tap('#structure-results .result-button');
    await until('el("specimen-title").textContent===' + JSON.stringify(file) +
      ' && !el("scene-edit-structure").disabled', 'Local open ' + file);
    await verifyDrawing('Saved copy ' + file);
    await edit();
    assert.equal(await coordinate(), expected);
    await action('close');
    await until('!workspace.dataset.draft', 'Leaving saved copy');
    await tab('structures');
  }
  console.log('Device-only PDB and mmCIF, aborted commit, duplicate, Finish, reload, search and reopen passed.');
  return [after, after + 2];
}

export async function checkRestartedCopies({read, evaluate, until, tap, tab, change, verifyDrawing}, expected) {
  await tab('structures');
  await change('#structure-source', 'edited');
  await until(copies(2), 'Offline restart');
  assert.equal(await read('return el("structures-archive-status").hidden'), false);
  const files = [['scène','cif','chemical/x-mmcif'],['page','pdb','chemical/x-pdb']];
  for (const [index, [query, format, mime]] of files.entries()) {
    await change('#structure-search', query);
    await until(copies(1), 'Search after restart');
    const file = await read('return q("#structure-results bdi").textContent');
    const original = await read('return el("specimen-title").textContent');
    const download = '#structure-results .square-button';
    await until('q("' + download + '").getAttribute("aria-label")==="Télécharger " + ' + JSON.stringify(file),
      'Local backup control must retain the exact name in French');
    await tap(download);
    const backup = 2 * index;
    await until('receipts[' + backup + ']?.done || receipts[' + backup + ']?.error', 'Backup ' + file);
    const saved = await evaluate('receipts[' + backup + ']');
    assert.ok(saved.done && saved.exact && saved.name===file, JSON.stringify(saved));
    assert.equal(saved.mime, mime);
    assert.equal(saved.firstX, expected[index]);
    assert.equal(await read('return el("specimen-title").textContent'), original);
    await tap('#structure-results .result-button');
    await until('el("specimen-title").textContent===' + JSON.stringify(file) +
      ' && !el("scene-edit-structure").disabled', 'Offline display');
    await verifyDrawing('Cold open ' + file);
    await tap('#scene-edit-structure');
    await until('workspace.dataset.draft==="editing"', 'Cold open editor');
    await tap('#structure-editor .se-history > summary');
    await tap('#structure-editor [data-action=' + format + ']');
    const next = backup + 1;
    await until('receipts[' + next + ']?.done || receipts[' + next + ']?.error', 'File download ' + file);
    const receipt = await evaluate('receipts[' + next + ']');
    assert.ok(receipt.done && receipt.name.endsWith('.' + format), JSON.stringify(receipt));
    assert.equal(receipt.mime, mime);
    assert.equal(receipt.chunks, Math.ceil(receipt.size / 49152));
    assert.equal(receipt.atoms, 44);
    assert.equal(receipt.firstX, expected[index]);
    await tap('#structure-editor [data-action=close]');
    await until('!workspace.dataset.draft', 'Finish after restart');
    await tab('structures');
  }
  assert.equal(await evaluate('receipts.length'), 4);
  console.log('Cold restart with archive offline, exact backups and both 44-atom WebView downloads passed.');
}
