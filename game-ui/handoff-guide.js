// Embedded in Start-Here.html. Keep every link and record usable without JavaScript.
// The optional workbook checker subscribes inside the same offline script.
let onFolderCheck;
(() => {
  'use strict';
  const byId = id => document.getElementById(id);
  const french = document.documentElement.lang === 'fr-CA';
  const t = (en, fr) => french ? fr : en;
  const fold = value => value.normalize('NFD').replace(/[\u0300-\u036f]/g, '').replace(/’/g, "'").toLowerCase();
  const search = byId('search');
  const gaps = byId('gaps');
  const records = Array.from(document.querySelectorAll('.record'), row => ({
    row, text: fold(row.querySelector('summary').textContent + ' ' + row.dataset.run)
  }));
  function filter() {
    const words = fold(search.value).trim().split(/\s+/);
    let count = 0;
    for (const {row, text} of records) {
      row.hidden = (gaps.checked && row.dataset.gaps !== '1') || !words.every(word => text.includes(word));
      if (!row.hidden) count++;
    }
    byId('found').textContent = count ? count + ' / ' + records.length : t('No matches', 'Aucun résultat');
  }
  search.addEventListener('input', filter);
  gaps.addEventListener('change', filter);
  byId('reset').addEventListener('click', () => {
    search.value = '';
    gaps.checked = false;
    filter();
    search.focus();
  });
  filter();
  byId('filters').hidden = false;

  // The index uses the workbook's header addresses. A reference to any data row
  // (including an absolute Excel address) should find the same column.
  const sections = document.querySelectorAll('#column-list section');
  if (sections.length) {
    const directory = byId('columns'), lookup = byId('column-search'), required = byId('column-required');
    const normalize = text => fold(text).replace(/'([^']+)'!/g, '$1!').replace(/\$/g, '');
    const sheets = Array.from(sections, section => {
      const title = section.querySelector('h4').textContent;
      const entries = Array.from(section.querySelectorAll('li'), row => ({
        row, requested: Boolean(row.querySelector('.required')),
        address: normalize(row.children[0].textContent).replace(/\d+$/, ''),
        text: normalize([title, ...Array.from(row.children, cell => cell.textContent)].join(' ')),
      }));
      return {section, entries};
    });
    const total = sheets.reduce((n, group) => n + group.entries.length, 0);
    function findColumns() {
      // Match the full column token. An address such as A12 must not also
      // return AA or AB, but ordinary headings still support partial searches.
      const query = normalize(lookup.value).trim();
      const qualified = /^([^!]+![a-z]{1,3})\d*$/.exec(query);
      const terms = qualified ? [entry => entry.address === qualified[1]] :
        query.split(/\s+/).map(term => {
          const cell = /^([a-z]{1,3})\d+$/.exec(term);
          return cell ? entry => entry.address.endsWith('!' + cell[1]) : entry => entry.text.includes(term);
        });
      let count = 0;
      for (const {section, entries} of sheets) {
        const before = count;
        for (const entry of entries) {
          entry.row.hidden = Boolean(required?.checked && !entry.requested) || !terms.every(matches => matches(entry));
          if (!entry.row.hidden) count++;
        }
        section.hidden = count === before;
      }
      byId('column-count').textContent = count ? count + ' / ' + total : t('No matches', 'Aucun résultat');
      byId('column-list').scrollTop = 0;
    }
    lookup.addEventListener('input', findColumns);
    required?.addEventListener('change', findColumns);
    byId('column-reset').addEventListener('click', () => {
      lookup.value = '';
      if (required) required.checked = false;
      findColumns();
      lookup.focus();
    });
    const reveal = () => { if (location.hash === '#columns') directory.open = true; };
    window.addEventListener('hashchange', reveal);
    document.querySelector('a[href="#columns"]').addEventListener('click', () => { directory.open = true; });
    reveal();
    findColumns();
    byId('column-tools').hidden = false;
  }

  // Prepare plain text for the recipient. No network, clipboard or storage access.
  const draft = byId('draft');
  const request = byId('request-id')?.textContent;
  const revision = (request ? t('Request ID ', 'ID de la demande ') + request + '\n' : '') +
    t('Archive revision ', 'Révision de l’archive ') + byId('revision').textContent;
  const general = request ? t(
    'Could you clarify the following point about this handoff?',
    'Pouvez-vous préciser le point suivant concernant ce transfert?'
  ) : t(
    'Which records should I review, what should I return, by when and through which channel?',
    'Quels dossiers dois-je examiner, que dois-je retourner, pour quand et par quel moyen?'
  );
  function prepareQuestion(question, ...references) {
    draft.value = [question, '', ...references, revision].join('\n');
    draft.scrollIntoView({block: 'center'});
    draft.focus();
    draft.select();
  }
  byId('message').hidden = false;
  draft.value = general + '\n\n' + revision;
  byId('general').addEventListener('click', () => prepareQuestion(general));
  function action(caption, handler) {
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = caption;
    button.addEventListener('click', handler);
    return button;
  }
  for (const section of document.querySelectorAll('.record .body, .run')) {
    const codes = new Set(Array.from(section.querySelectorAll('.issues code'), code => code.textContent));
    if (!codes.size) continue;
    const record = section.closest('.record');
    const key = record ? 'candidate_id ' + record.querySelector('summary code').textContent
                       : 'run_id ' + section.querySelector('code').textContent;
    const choices = document.createElement('select');
    choices.setAttribute('aria-label', t('Gap to ask about', 'Lacune à clarifier'));
    for (const code of codes) choices.add(new Option(code, code));
    const row = document.createElement('div');
    row.className = 'actions';
    row.append(choices, action(t('Ask about this gap', 'Clarifier cette lacune'), () => prepareQuestion(
      t('This gap was recorded at export. Is there an updated record, or should I leave this point unresolved?',
        'Cette lacune figurait dans le dossier à l’exportation. Existe-t-il une mise à jour ou dois-je laisser ce point en suspens?'),
      key, choices.value
    )));
    section.append(row);
  }

  const folder = byId('folder');
  if (!window.crypto?.subtle || !window.File?.prototype.arrayBuffer ||
      !('webkitdirectory' in folder) || !('webkitRelativePath' in File.prototype)) return;

  const inventory = byId('inventory');
  const guide = inventory.dataset.guide;
  const manifest = 'artifacts.csv';
  const block = Number(inventory.dataset.block);
  const expected = Array.from(inventory.children, item => item.dataset);
  const result = byId('result');
  const problems = byId('problems');
  const missing = t('Missing', 'Absent');
  const unreadable = t('Cannot read file', 'Fichier illisible');
  const changed = t('Contents differ', 'Contenu différent');

  function show(state, message) {
    if (state !== 'busy' || result.dataset.state !== 'busy') onFolderCheck?.(state);
    result.dataset.state = state;
    result.textContent = message;
  }
  function problem(path, message) {
    const item = document.createElement('li');
    item.textContent = path + ' — ' + message;
    item.append(action(t('Prepare a question', 'Préparer une question'), () => askForFile(path, message)));
    problems.append(item);
  }
  function askForFile(path, reason) {
    prepareQuestion(t('Could you check this file and confirm which copy I should use?',
              'Pouvez-vous vérifier ce fichier et me confirmer quelle copie utiliser?'), path + ' — ' + reason);
  }
  async function sha256(bytes) {
    const digest = await crypto.subtle.digest('SHA-256', bytes);
    return Array.from(new Uint8Array(digest), n => n.toString(16).padStart(2, '0')).join('');
  }
  async function verifyFile(file, {size, hashes}) {
    if (!file) return missing;
    if (file.size !== Number(size)) return t('Size differs', 'Taille différente');
    // Hash large files one block at a time, including the last partial block.
    const parts = hashes.split(' ');
    if (parts.length !== Math.max(1, Math.ceil(file.size / block))) return changed;
    for (const [i, hash] of parts.entries()) {
      const bytes = await file.slice(i * block, (i + 1) * block).arrayBuffer();
      if (await sha256(bytes) !== hash) return changed;
    }
    return '';
  }
  async function checkIndex(csv, html) {
    // The final CSV row is the only one unavailable at guide creation. Check the
    // prefix byte-for-byte, then compare the fixed row and its two variable fields.
    if (!csv) problem(manifest, missing);
    if (!html) problem(guide, missing);
    if (!csv) return;
    let match;
    try {
      const offset = Number(inventory.dataset.prefixSize);
      if (csv.size > offset && csv.size < offset + 256) {
        const bytes = new Uint8Array(await csv.arrayBuffer());
        if (await sha256(bytes.subarray(0, offset)) === inventory.dataset.prefix) {
          const last = new TextDecoder('utf-8', {ignoreBOM: true}).decode(bytes.subarray(offset));
          match = /^Start-Here\.html,,,recipient_guide,available,,,,,,([0-9a-f]{64}),(0|[1-9][0-9]*)\n$/.exec(last);
        }
      }
    } catch {
      problem(manifest, unreadable);
      return;
    }
    if (!match) {
      problem(manifest, t('Changed or from another package', 'Modifié ou provenant d’un autre dossier'));
      return;
    }
    if (!html) return;
    try {
      if (String(html.size) !== match[2] || await sha256(await html.arrayBuffer()) !== match[1]) {
        problem(guide, t('Differs from artifacts.csv', 'Diffère de artifacts.csv'));
      }
    } catch {
      problem(guide, unreadable);
    }
  }
  async function checkFolder(files) {
    const entries = new Map();
    let root;
    for (const file of files) {
      const [folderName, ...parts] = file.webkitRelativePath.split('/');
      root ??= folderName;
      const path = parts.join('/');
      if (!folderName || folderName !== root || folderName === '.' || folderName === '..' ||
          !path || file.webkitRelativePath.includes('\\') ||
          parts.some(part => !part || part === '.' || part === '..') || entries.has(path)) {
        show('error', t('Cannot identify the folder contents.', 'Impossible de distinguer les fichiers du dossier.'));
        return;
      }
      entries.set(path, file);
    }
    if (!entries.has(guide) && !entries.has(manifest)) {
      show('error', t('Choose the folder directly containing Start-Here.html and artifacts.csv.',
                      'Choisissez le dossier contenant directement Start-Here.html et artifacts.csv.'));
      return;
    }
    await checkIndex(entries.get(manifest), entries.get(guide));
    entries.delete(manifest);
    entries.delete(guide);
    // At most four blocks in flight, with errors always shown in inventory order.
    let next = 0, done = 0;
    const errors = new Array(expected.length);
    async function worker() {
      while (next < expected.length) {
        const index = next++;
        const {path} = expected[index];
        try {
          errors[index] = await verifyFile(entries.get(path), expected[index]);
        } catch {
          errors[index] = unreadable;
        }
        entries.delete(path);
        if (++done % 16 === 0 || done === expected.length) {
          show('busy', t('Checking files', 'Vérification des fichiers') + ' · ' + done + ' / ' + expected.length);
        }
      }
    }
    await Promise.all(Array.from({length: Math.min(4, expected.length)}, worker));
    errors.forEach((error, i) => { if (error) problem(expected[i].path, error); });
    const extra = entries.size ? t(' Additional files left unchecked · ', ' Fichiers supplémentaires non vérifiés · ') + entries.size + '.' : '';
    if (problems.childElementCount) {
      show('error', t('Check failed. Extract the ZIP again into an empty folder.',
                      'Échec de la vérification. Extrayez de nouveau le ZIP dans un dossier vide.') + extra);
    } else {
      const n = expected.length + 2;
      const ok = t('All ' + n + ' files match the export.', 'Les ' + n + ' fichiers correspondent à l’inventaire du ZIP.');
      const gaps = document.querySelectorAll('.issues').length ?
        t(' Known gaps are listed below.', ' Les lacunes connues sont indiquées ci-dessous.') : '';
      show(extra ? 'warning' : 'ok', ok + extra + gaps);
    }
  }
  folder.addEventListener('change', async () => {
    const files = Array.from(folder.files);
    folder.value = '';
    if (!files.length || folder.disabled) return;
    folder.disabled = true;
    if (problems.childElementCount) draft.value = general + '\n\n' + revision;
    problems.replaceChildren();
    show('busy', t('Checking the manifest…', 'Vérification du manifeste…'));
    try {
      await checkFolder(files);
    } catch {
      show('error', t('Check interrupted. Use the manual check below.',
                      'Vérification interrompue. Utilisez la vérification manuelle ci-dessous.'));
    } finally {
      folder.disabled = false;
    }
  });
  byId('verify').hidden = false;
  byId('fallback').hidden = true;
})();
