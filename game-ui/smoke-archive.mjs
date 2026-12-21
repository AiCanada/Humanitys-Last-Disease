// Synthetic UI records only. No local project directories or generated outputs.
import {randomBytes} from 'node:crypto';
import {mkdirSync, mkdtempSync, readFileSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {gunzipSync} from 'node:zlib';

export function sampleArchive(seed = randomBytes(4).toString('hex')) {
  if (!/^[0-9a-f]{8}$/i.test(seed)) throw new Error('Use eight hexadecimal digits to replay an archive test.');
  const names = [seed.slice(0, 4), seed.slice(4)].map((token, i) => `QA-${i + 1}-${token}`);
  const runs = names.flatMap((disease, i) => [1, 2, 3].map(n => ({
    id: `sample-${i}-${n}`, disease, name: 'Record ' + n, target: 'Group ' + n,
    savedAt: `2026-01-0${i * 3 + n}`,
  })));
  const library = {
    runs, revision: seed,
    diseases: names.map(name => ({name, targets: ['Group 1', 'Group 2', 'Group 3']})),
    structures: [{id: 'example', name: 'cam_resolved.cif.gz', format: 'cif'}],
  };
  // Repeat names deliberately. A stale preview cannot pass on its caption alone.
  const reports = [1, 2].map(n => ({id: 'doc-' + n, category: 'generation', name: `Summary ${n}.txt`}));
  let example;
  function handle(path, stub) {
    if (path === '/api/library') stub(library);
    else if (path === '/api/view/example') {
      example ??= gunzipSync(readFileSync(new URL('../website/assets/structures/cam_resolved.cif.gz', import.meta.url))).toString('utf8');
      stub(example);
    } else if (path.startsWith('/api/reports/')) {
      const [, , , runId, reportId] = path.split('/');
      const run = runs.find(item => item.id === runId);
      if (!run || (reportId && !reports.some(file => file.id === reportId))) stub({}, 404);
      else if (!reportId) stub({reports});
      else stub(`${run.disease} / ${run.name} / ${reportId}`, 200, 'text/plain');
    } else return false;
    return true;
  }
  return {seed, names, runs, handle};
}

// This helper and the checks below run in the temporary page.
export function pageTools(selectWindow) {
  const el = id => document.getElementById(id);
  async function wait(condition, label) {
    for (let i = 0; i < 160; i++) {
      if (condition()) return;
      await new Promise(done => setTimeout(done, 25));
    }
    throw new Error(label);
  }
  function edit(id, value, event = 'input') {
    el(id).value = value;
    el(id).dispatchEvent(new Event(event, {bubbles: true}));
  }
  return {selectWindow, el, wait, edit};
}

// Check the document bodies after selecting records by label and changing
// the order of the surrounding archive.
export async function checkArchiveCopies({selectWindow, el, wait, edit}, names, runs) {
  selectWindow(el('tab-results'));
  const documents = document.querySelector('[data-records="generation"] .results');
  await wait(() => el('generation-run').length === runs.length, 'Missing sample records');
  edit('report-category', 'generation', 'change');
  for (const name of names) {
    edit('run-order', name === names[0] ? 'oldest' : 'name', 'change');
    edit('run-search', name);
    const group = runs.filter(run => run.disease === name);
    if (el('run-results').childElementCount !== group.length) throw new Error('Incorrect sample group');
    for (const run of group) {
      edit('generation-run', run.id, 'change');
      await wait(() => documents.querySelectorAll('button').length === 2, 'Missing sample files');
      documents.querySelector('button').click();
      for (const id of ['doc-1', 'doc-2']) {
        if (id === 'doc-2') el('record-next').click();
        const expected = `${name} / ${run.name} / ${id}`;
        await wait(() => el('record-body').textContent === expected, 'Preview did not match the selected record');
      }
      el('record-close').click();
    }
    el('results-to-pdf').click();
    const selected = window.gameRecords.pdfSettings().runs;
    if (selected.length !== group.length || group.some(run => !selected.includes(run.id)))
      throw new Error('Filtered PDF selection crossed sample groups');
    selectWindow(el('tab-results'));
  }
  // A MIME type alone must not enable a misleading download, even when
  // the service returns 200 or a partial file with a valid first line.
  const originalFetch = window.fetch;
  const originalRuns = window.gameRecords.pdfSettings().runs;
  try {
    for (const [body, notice] of [['', 'No PDF received.'], ['%PDF-1.7\n', 'The PDF is incomplete. Try creating it again.']]) {
      selectWindow(el('tab-pdf'));
      window.fetch = (path, options) => path === '/api/pdf' ?
        Promise.resolve(new Response(body, {headers: {'Content-Type': 'application/pdf'}})) : originalFetch(path, options);
      el('pdf-create').click();
      await wait(() => el('pdf-status').textContent === notice, 'Empty or interrupted PDF marked ready');
      if (!el('pdf-download').hidden || el('pdf-download').hasAttribute('href') || el('pdf-create').disabled ||
          window.gameRecords.pdfSettings().runs.join() !== originalRuns.join()) throw Error('Incorrect state after a failed PDF');
    }
  } finally {
    window.fetch = originalFetch;
  }
  return runs.length * 2;
}

export async function checkReportUpdates({selectWindow, el, edit, wait}) {
  selectWindow(el('tab-results'));
  const section = document.querySelector('[data-records="generation"]');
  const documents = section.querySelector('.results');
  const notice = section.querySelector('.feedback');
  const picker = el('generation-run');
  const original = window.fetch;
  const first = {id: 'file-a', name: 'Review.txt', category: 'generation'};
  const second = {...first, id: 'file-b'};
  let reports, release;
  window.fetch = (path, options) => {
    if (!path.startsWith('/api/reports/')) return original(path, options);
    if (path.endsWith('/file-a')) return new Promise(done => { release = () => done(new Response('Old')); });
    if (path.endsWith('/file-b')) return Promise.resolve(new Response('Current'));
    return Promise.resolve(Response.json({reports}));
  };
  const advance = () => edit(picker.id, picker.options[(picker.selectedIndex + 1) % picker.length].value, 'change');
  try {
    for (const broken of [[first, {...first, name: 'Other.txt'}], [{...first, id: ''}], [{...first, id: undefined}],
      [{...first, name: null}], [null, first]]) {
      reports = broken;
      advance();
      await wait(() => notice.textContent.startsWith('Records unavailable.'), 'Bad report index accepted');
      if (documents.childElementCount) throw Error('Stale files after a report index error');
    }
    reports = [first, second];
    advance();
    await wait(() => documents.childElementCount === 2, 'Repeated filenames should remain available');
    documents.querySelector('button').click();
    await wait(() => release, 'First report read did not start');
    el('record-next').click();
    const preview = el('record-body');
    await wait(() => preview.textContent === 'Current', 'Second preview blocked by first');
    release();
    await new Promise(done => requestAnimationFrame(done));
    if (preview.textContent !== 'Current') throw Error('A slow reply replaced the new preview');
    el('record-close').click();
  } finally {
    window.fetch = original;
  }
}

// Fail the first settings, archive and optional-script loads without reloading the page.
// Let the UI request the real script again to verify recovery and draft retention.
export function simulateOutage() {
  const unavailable = new Set(['/bundles/optional.js', '/api/settings', '/api/library']);
  return (path, stub) => {
    if (!unavailable.delete(path)) return false;
    stub({error: 'Temporary outage'}, 503);
    return true;
  };
}

// Chrome builds the FileList from disk, including webkitRelativePath. Keep
// all markers inside the disposable profile. No project files are needed.
export async function checkFolderPicker({profile, call, checkPageState}) {
  const root = mkdtempSync(join(profile, 'folder-test-'));
  const marker = 'BROWSER-TEST-ONLY.txt';
  const entries = ['candidates_manifest.csv', 'structures/test.cif', 'constructs_codon_opt.gb',
    'sequences_aa.fasta', 'protocol_purification_assay.pdf'];
  for (const dir of ['complete', 'partial', 'unrelated']) {
    const target = dir === 'unrelated' ? join(root, dir, 'other') : join(root, dir);
    mkdirSync(join(target, 'structures'), {recursive: true});
    for (const file of entries.slice(0, dir === 'partial' ? 2 : entries.length))
      writeFileSync(join(target, file), 'Browser filename test only. No project contents.');
    writeFileSync(join(root, dir, marker), 'Local test directory');
  }
  await checkPageState(async ({el, edit, wait}) => {
    await wait(() => !el('retry-settings').hidden && el('retry-pdf').checkVisibility(), 'Missing load recovery');
    el('handoff-project').open = true;
    edit('project-name', 'Draft before retry');
    edit('project-goal', 'Draft target < 50 nM before retry');
    edit('project-review-notes', 'Check target catalog before retry');
    for (const field of ['designs', 'positive', 'negative']) edit('project-' + field, '0');
  });
  const {root: doc} = await call('DOM.getDocument');
  const {nodeId} = await call('DOM.querySelector', {nodeId: doc.nodeId, selector: '#project-folder'});
  const choose = dir => call('DOM.setFileInputFiles', {nodeId, files: [join(root, dir)]});
  await choose('complete');
  await checkPageState(async ({el, wait}) => {
    await wait(() => el('project-folder').files.length === 6, 'Chrome did not select the test directory');
    el('retry-pdf').click();
    await wait(() => !el('project-review').disabled && !el('retry-pdf').checkVisibility(), 'Optional script retry');
    el('project-review').click();
    const preview = el('project-preview').textContent;
    if (!['Draft before retry', 'Draft target < 50 nM before retry', 'Check target catalog before retry',
      'IL6R_des_014', 'CTRL_POS_01', 'CTRL_NEG_01'].every(text => preview.includes(text))) throw Error('Draft lost on retry');
  });
  for (const [dir, count] of [[null, 5], ['partial', 2], ['unrelated', 0], ['complete', 5]]) {
    if (dir) await choose(dir);
    await checkPageState(async ({el, wait}, count) => {
      const preview = el('project-preview'), folder = el('project-folder');
      const text = count + ' of 5 matched';
      await wait(() => preview.textContent.includes(text), 'Stale preview, expected ' + text);
      if (preview.hidden || !folder.checkVisibility() || folder.files.length ||
          el('project-matches').textContent !== text || !preview.textContent.includes('Browser test only') ||
          preview.querySelectorAll('[data-match=true]').length !== count ||
          preview.querySelectorAll('[data-match=false]').length !== 5 - count)
        throw Error('Folder selection and preview disagree');
      const print = window.print;
      let output;
      try {
        window.print = () => { output = el('record-print-document')?.textContent; };
        el('project-print').click();
      } finally { window.print = print; }
      if (output !== preview.textContent || output.includes('folder-test-')) throw Error('Printed folder state is stale');
    }, count);
  }
  await checkPageState(({el}) => {
    el('project-clear').click();
    const preview = el('project-preview');
    if (!preview.textContent.includes('No folder checked') || preview.querySelector('[data-match]') ||
        !el('project-test-note').hidden || document.activeElement !== el('project-folder'))
      throw Error('Clearing the folder did not reset the visible review');
  });
}

export async function checkRecovery({selectWindow, el, wait, edit}) {
  const refresh = el('refresh-pdf'), notice = el('pdf-archive-status');
  await wait(() => !notice.hidden && !refresh.disabled, 'Missing archive retry');
  refresh.click();
  await wait(() => notice.hidden && !refresh.disabled && el('pdf-run').length === 6, 'First archive retry');
  const fetchLocal = window.fetch;
  const selected = window.gameRecords.selectedId();
  const item = {id: 'duplicate', name: 'Record', disease: 'Group', target: '', savedAt: ''};
  try {
    for (const runs of [[null, item], [item, item]]) {
      window.fetch = (path, options) => path === '/api/library' ?
        Promise.resolve(Response.json({runs, structures: [], diseases: []})) : fetchLocal(path, options);
      refresh.click();
      await wait(() => !refresh.disabled && !notice.hidden, 'Malformed archive was accepted');
      const checked = el('pdf-runs').querySelectorAll(':checked');
      if (checked.length !== 1 || checked[0].value !== selected || el('pdf-run').length !== 6)
        throw Error('A damaged archive replaced the last good selection');
    }
  } finally {
    window.fetch = fetchLocal;
  }
  refresh.click();
  await wait(() => !refresh.disabled && notice.hidden, 'Archive did not recover from an invalid refresh');
  selectWindow(el('tab-power'));
  await wait(() => el('local-signal').dataset.status === 'ready', 'Settings retry');
  if (!el('retry-settings').hidden || el('model-fields').childElementCount !== 5 || el('custom-provider').length !== 6)
    throw Error('Recovered settings are incomplete or duplicated');

  // Release the old list *after* a settings update. Even a response that
  // ignores cancellation must never win. No provider receives these strings.
  let pendingList, messages = 0;
  const list = model => Response.json({providers: [{id: 'claude', label: 'Test', model}]});
  window.fetch = (path, options) => {
    if (path === '/api/ai/providers') {
      if (!pendingList) return new Promise(resolve => { pendingList = resolve; });
      return Promise.resolve(list('Current'));
    }
    if (path === '/api/ai/message') {
      messages++;
      const response = messages === 2 ? Response.json({error: 'Test outage'}, {status: 503}) :
        Response.json({model: 'Current', reply: 'Reply ' + messages});
      return Promise.resolve(response);
    }
    return fetchLocal(path, options);
  };
  try {
    el('ai-toggle').click();
    if (!pendingList) throw Error('No provider lookup');
    window.dispatchEvent(new Event('game-providers-changed'));
    await wait(() => !el('ai-provider').disabled, 'A stale lookup blocked the new provider list');
    pendingList(list('Expired'));
    await new Promise(done => requestAnimationFrame(done));
    if (!el('ai-provider').textContent.includes('Current') || el('ai-provider').textContent.includes('Expired'))
      throw Error('A delayed reply replaced the new provider list');
    edit('ai-provider', 'claude', 'change');
    edit('ai-text', 'First');
    el('ai-send').click();
    await wait(() => el('ai-reply').textContent === 'Reply 1', 'Initial reply');
    edit('ai-text', 'Second');
    el('ai-send').click();
    await wait(() => el('ai-status').dataset.error === 'true', 'Missing second request error');
    if (el('ai-reply').checkVisibility() || el('ai-previous').hidden || el('ai-text').value !== 'Second')
      throw Error('Stale reply or lost draft');
    el('ai-previous').open = true;
    if (!el('ai-reply').checkVisibility() || el('ai-reply').textContent !== 'Reply 1') throw Error('Previous reply lost');
    el('ai-send').click();
    await wait(() => el('ai-reply').textContent === 'Reply 3', 'Reply retry');
    if (!el('ai-reply').checkVisibility() || !el('ai-previous').hidden) throw Error('Reply still collapsed');
  } finally {
    window.fetch = fetchLocal;
  }
}

export async function checkModelSaves({el, edit, wait}) {
  const originalFetch = window.fetch;
  const {providers} = await (await originalFetch('/api/settings')).json();
  const draft = 'claude-2';
  edit('model-claude', draft, 'change');
  const status = el('model-status');
  let reply;
  window.fetch = (path, options) => path === '/api/models' ?
    Promise.resolve(Response.json(reply)) : originalFetch(path, options);
  const save = async () => {
    el('save-models').click();
    await wait(() => !el('save-models').disabled, 'Defaults did not unlock');
    if (el('model-fields').childElementCount !== providers.length || el('model-claude')?.value !== draft ||
        el('power-model-claude')?.value !== draft) throw Error('Model draft lost on save');
  };
  try {
    for (const broken of [
      {}, {providers: []}, {providers: providers.slice(1)}, {providers: [...providers, providers[0]]},
      ...[null, [], [providers[0].choices[0], providers[0].choices[0]]].map(choices =>
        ({providers: [{...providers[0], choices}, ...providers.slice(1)]})),
      {providers}, // A well-formed but stale response is not confirmation.
    ]) {
      reply = broken;
      await save();
      if (status.dataset.error !== 'true') throw Error('Incorrectly confirmed model save');
    }
    reply = {providers: providers.map(item => item.id === 'claude' ? {...item, selected: draft} : item)};
    await save();
    if (status.dataset.error !== 'false' || status.textContent !== 'Research model defaults saved.')
      throw Error('Correct model save not confirmed');
  } finally {
    window.fetch = originalFetch;
  }
}

// Use a second same-origin window so the browser delivers a real storage event.
// The first editor is waiting for a response when the second saves a revision.
export async function checkDraftConflicts({wait, el: field, edit: set}) {
  const key = 'game-ui-ai-saved-messages-v1';
  const previous = localStorage.getItem(key);
  const other = document.createElement('iframe');
  other.hidden = true;
  document.body.append(other);
  const originalFetch = window.fetch;
  const el = id => field('ai-' + id);
  const choice = el('message-choice');
  const status = el('saved-status');
  const edit = (id, value, event) => set('ai-' + id, value, event);
  const revision = message => JSON.stringify([{id: 'qa', label: 'Example', message, preset: ''}]);
  try {
    let release;
    window.fetch = (path, options) => {
      if (path !== '/api/ai/scrub-message') return originalFetch(path, options);
      if (release) return Promise.resolve(Response.json(JSON.parse(options.body)));
      return new Promise(resolve => { release = () => resolve(Response.json(JSON.parse(options.body))); });
    };
    const second = other.contentWindow.localStorage;
    second.setItem(key, revision('First'));
    await wait(() => choice.querySelector('option[value="saved:qa"]'), 'Second tab save missing');
    edit('message-choice', 'saved:qa', 'change');
    if (el('text').value !== 'First') throw Error('Wrong initial draft');
    edit('text', 'My draft');
    el('save-message').click();
    el('save-confirm').click();
    await wait(() => release, 'Save did not start');
    second.setItem(key, revision('Updated'));
    await wait(() => !choice.value && el('delete-message').hidden, 'Editor still linked to outdated saved message');
    release();
    await wait(() => !choice.disabled, 'Conflict did not unlock editor');
    if (status.dataset.error !== 'true' || el('text').value !== 'My draft' ||
        localStorage.getItem(key) !== revision('Updated')) throw Error('Draft or new revision lost');
    edit('message-name', 'My copy');
    el('save-confirm').click();
    await wait(() => !choice.disabled, 'Save as copy did not finish');
    const both = JSON.parse(localStorage.getItem(key));
    if (both.length !== 2 || both[0].message !== 'Updated' || both[1].message !== 'My draft')
      throw Error('Save as copy changed a different message');

    // Simulate clicking Delete before notification, then an unreadable store.
    edit('message-choice', 'saved:qa', 'change');
    localStorage.setItem(key, revision('Latest'));
    el('delete-message').click();
    await wait(() => !choice.disabled, 'Delete did not finish');
    if (localStorage.getItem(key) !== revision('Latest') || !el('delete-message').hidden ||
        el('text').value !== 'Updated') throw Error('Stale delete modified the newer revision');
    el('save-message').click();
    edit('message-name', 'New name');
    for (const invalid of ['{', '[null]', '[{"id":"qa"}]']) {
      localStorage.setItem(key, invalid);
      el('save-confirm').click();
      await wait(() => !choice.disabled, 'Locked after invalid storage');
      if (status.dataset.error !== 'true' || localStorage.getItem(key) !== invalid || el('text').value !== 'Updated')
        throw Error('Unreadable saved messages overwritten');
    }
  } finally {
    window.fetch = originalFetch;
    other.remove();
    if (previous === null) localStorage.removeItem(key);
    else localStorage.setItem(key, previous);
  }
}
