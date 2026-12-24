// This suite only handles the synthetic copies made by check_copies.mjs.
// The host never writes the archive, even when testing a fresh browser.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';

const json = value => JSON.stringify(value);
const manifest = files => json({format: 'human.device-copies.v1',
  sha256: createHash('sha256').update(json(files)).digest('hex'), files});

export async function checkBackup({read, evaluate, until, tap, tab}) {
  await tab('structures');
  await tap('#device-backup summary');
  const before = await read('return el("specimen-title").textContent');
  const i = await evaluate('receipts.length');
  await tap('#device-download');
  await until('receipts[' + i + ']?.done || receipts[' + i + ']?.error || el("device-message").dataset.error==="true"',
    'Backup download with the archive offline');
  const receipt = await evaluate('receipts[' + i + ']');
  assert.ok(receipt?.done, JSON.stringify(receipt));
  assert.equal(receipt.mime, 'application/json');
  assert.equal(receipt.bytes, receipt.size);
  assert.equal(await read('return el("specimen-title").textContent'), before);
  await until('el("device-message").textContent.includes("Téléchargements")', 'Backup in French');
  const backup = await evaluate('testBackupText');
  const {files} = JSON.parse(backup);
  assert.equal(backup, manifest(files), 'Portable UTF-8 JSON and independent manifest checksum');
  assert.equal(files.length, 2);
  await tap('#device-backup summary');
  return backup;
}

export async function checkRestore({read, evaluate, until, tap, tab, navigate, viewport, cover}, backup) {
  const count = () => evaluate('deviceStructureCopies.list().then(rows=>rows.length)');
  const entries = () => evaluate('deviceStructureCopies.list().then(rows=>Promise.all(rows.map(async row=>[row.name,await row.read()])))');
  const {files} = JSON.parse(backup);
  const sorted = entries => entries.sort(([a], [b]) => a.localeCompare(b));
  const contents = rows => sorted(rows.map(({name, content}) => [name, content]));
  const open = 'el("device-preview").open';
  const failure = 'el("device-message").dataset.error==="true" && !el("device-review").disabled';
  await tab('structures');
  await tap('#device-backup summary');
  assert.equal(await count(), 0);
  await tap('#device-download');
  await until(failure, 'Empty export');
  assert.match(await read('return el("device-message").textContent'), /no saved copies/);
  const inspect = text => read('const input=el("device-file"); const dt=new DataTransfer();' +
    'dt.items.add(new File([' + json(text) + '],"backup.json",{type:"application/json"}));' +
    'input.files=dt.files;input.dispatchEvent(new Event("change",{bubbles:true}));return !input.files.length');
  const altered = files.map((row, i) => i ? row : {...row,content:row.content+' '});
  const other = name => ({...files[0],name});
  const extension = '.' + files[0].format;
  const invalid = [
    backup.slice(0,-10), json({...JSON.parse(backup),files:altered}),
    manifest([other('../outside'+extension)]), manifest([other('nul'+extension)]),
    manifest([files[0],other(files[0].name.toUpperCase().replace(/\.\w+$/, extension))]),
    manifest([{...files[0],extra:1}]), manifest([{...files[0],savedAt:-1}]),
    manifest([{...files[0],format:'html'}]), manifest([other('not-a-match.txt')]),
    manifest(Array.from({length:513},(_,i)=>other('Ex'+i+extension))),
  ];
  for (const text of invalid) {
    assert.equal(await inspect(text), true);
    await until(failure, 'Rejecting broken or unsafe backup');
    assert.equal(await read('return ' + open), false);
    assert.equal(await count(), 0);
  }
  const preview = async (text, tally) => {
    assert.equal(await inspect(text), true);
    await until(open + ' || (' + failure + ')','Checking backup');
    assert.equal(await read('return ' + open), true, await read('return el("device-message").textContent'));
    assert.equal(await read('return el("device-count").textContent'), tally);
    assert.ok(await read('return document.activeElement === el("device-cancel")'));
  };
  await preview(backup,'2 / 2');
  for (const size of [[707,823],[869,369],[320,610],cover]) {
    await viewport(size);
    assert.ok(await read('const dialog=el("device-preview");return dialog.scrollWidth<=dialog.clientWidth+1 && ' +
      '["confirm","cancel"].every(id=>{const b=el("device-"+id).getBoundingClientRect();' +
      'return b.height>=44 && b.bottom<=innerHeight && b.y>=0 && b.right<=innerWidth})'), 'Review actions at '+size);
  }
  await tap('#device-cancel');
  assert.equal(await count(), 0);
  assert.equal(await read('return el("device-items").childElementCount'), 0);
  assert.ok(await read('return document.activeElement===el("device-review")'));
  await preview(backup,'2 / 2');
  await tap('#device-confirm');
  await until('!'+open+' && q("#structure-results .device-copy")','Restored list without a service refresh');
  assert.deepEqual(sorted(await entries()),contents(files));
  await preview(backup,'0 / 2');
  assert.ok(await read('return el("device-confirm").disabled && q("#device-items").querySelectorAll("[data-state=same]").length===2'));
  await tap('#device-cancel');

  const fresh = other('A new copy'+extension);
  const raced = other('Another copy'+extension);
  await preview(manifest([fresh,raced]),'2 / 2');
  await evaluate('deviceStructureCopies.save("Another copy",'+json(raced.format)+',"Different text")');
  await tap('#device-confirm');
  await until(failure, 'Concurrent save aborted the entire restore');
  assert.equal(await count(),3);
  assert.ok((await entries()).every(([name])=>name!==fresh.name),'The first insert was rolled back');
  assert.match(await read('return el("device-message").textContent'),/reviewing/);
  const mixed = manifest([fresh,raced,files[0]]);
  await preview(mixed,'1 / 3');
  assert.deepEqual(await read('return Array.from(el("device-items").children,i=>i.dataset.state)'),['new','conflict','same']);
  await tap('#device-confirm');
  await until('!'+open+' && !el("device-review").disabled','Explicit mix of new and existing files');
  const expected = contents([...files,{...raced,content:'Different text'},fresh]);
  assert.deepEqual(sorted(await entries()),expected);
  await navigate('/');
  assert.deepEqual(sorted(await entries()),expected);
  console.log('Offline backup and fresh restore, 10 invalid archives, review, cancel, duplicate, mixed and competing saves passed.');
}
