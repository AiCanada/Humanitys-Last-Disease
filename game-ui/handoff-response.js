// Embedded only when the sender requests a workbook. Never execute formulas, follow
// workbook links or send file contents. Compare original identities, not row positions.
function checkResponseSheet(name, spec, rows, t) {
  const errors = [];
  const expected = new Map(spec.ids.map((ids, i) => [JSON.stringify(ids), i]));
  const seen = new Set();
  let total = 0, filled = 0, identity = true;
  const fields = Object.entries(spec.required);
  for (let i = 0; i < spec.ids.length; i++) {
    total += fields.length - (spec.except[i]?.length ?? 0);
  }
  const headers = rows.get(1);
  if (!headers || spec.headers.some((label, i) => headers.get(String.fromCharCode(65 + i)) !== label)) {
    errors.push(name + ' · ' + t('Restore the original column headings and order.',
                                 'Rétablissez les titres et l’ordre des colonnes d’origine.'));
    return {total, filled, errors, identity: false};
  }
  for (const [n, cells] of rows) {
    if (n === 1 || !cells.size) continue;
    const ids = [cells.get('A')];
    if (name === 'Candidates' || name === 'Constructs') ids.push(cells.get('B'));
    const index = expected.get(JSON.stringify(ids));
    if (index === undefined || seen.has(index)) {
      identity = false;
      const issue = index === undefined ?
        t('ID missing or changed, or unexpected row', 'ID manquant ou modifié, ou ligne inattendue') :
        t('Duplicate ID', 'ID en double');
      errors.push(name + '!A' + n + (ids.length > 1 ? ':B' + n : '') + ' · ' + issue);
      continue;
    }
    seen.add(index);
    for (const [col, label] of fields) {
      if (spec.except[index]?.includes(col)) continue;
      const value = cells.get(col);
      if (typeof value === 'string' && value.trim()) {
        filled++;
      } else {
        const caption = spec.field_labels?.[label];
        const heading = caption ? caption + ' (' + label + ')' : label;
        const why = value === null ? t('Replace formula or error with an entry', 'Remplacez la formule ou l’erreur par une valeur') :
          t('Missing entry', 'Valeur manquante');
        errors.push(name + '!' + col + n + ' · ' + heading + ' · ' + why + ' · ' + ids.join(' / '));
      }
    }
  }
  spec.ids.forEach((ids, i) => {
    if (!seen.has(i)) errors.push(name + ' · ' + t('Missing ID', 'ID absent') + ' · ' + ids.join(' / '));
  });
  return {total, filled, errors, identity: identity && seen.size === expected.size};
}

(() => {
  'use strict';
  const byId = id => document.getElementById(id);
  const root = byId('response');
  if (!root || !window.DecompressionStream || !window.File?.prototype.arrayBuffer) return;
  try { new DecompressionStream('deflate-raw'); } catch { return; }

  const spec = JSON.parse(root.dataset.spec);
  const t = (en, fr) => document.documentElement.lang === 'fr-CA' ? fr : en;
  const pause = () => window.scheduler?.yield?.() ?? new Promise(resolve => setTimeout(resolve, 0));
  const decoder = new TextDecoder('utf-8', {fatal: true});
  const utf8 = bytes => decoder.decode(bytes);
  const children = (node, tag) => Array.from(node.getElementsByTagNameNS('*', tag));
  const first = (node, tag) => node.getElementsByTagNameNS('*', tag)[0];
  const crcTable = Uint32Array.from({length: 256}, (_, n) => {
    for (let i = 0; i < 8; i++) n = (n >>> 1) ^ ((n & 1) ? 0xedb88320 : 0);
    return n;
  });
  function requireValid(ok) {
    if (!ok) throw new Error('Unsupported workbook');
  }

  // Read just the Open XML parts we need from a standard, unencrypted XLSX ZIP.
  // Both directory and expanded XML sizes are bounded, including during inflation.
  async function workbookParts(file) {
    const limit = 64 * 1024 * 1024;
    let remaining = limit * 2;
    async function view(offset, length) {
      requireValid(offset >= 0 && offset + length <= file.size);
      return new DataView(await file.slice(offset, offset + length).arrayBuffer());
    }
    const tailSize = Math.min(65557, file.size);
    const tail = await view(file.size - tailSize, tailSize);
    let end = tailSize - 22;
    while (end >= 0 && (tail.getUint32(end, true) !== 0x06054b50 ||
           end + 22 + tail.getUint16(end + 20, true) !== tailSize)) end--;
    requireValid(end >= 0 && tail.getUint32(end + 4, true) === 0);
    const count = tail.getUint16(end + 10, true);
    const length = tail.getUint32(end + 12, true);
    const offset = tail.getUint32(end + 16, true);
    requireValid(count < 10000 && length <= 4194304 && offset + length <= file.size - tailSize + end);
    const directory = await view(offset, length);
    const parts = new Map();
    let at = 0;
    for (let i = 0; i < count; i++) {
      requireValid(directory.getUint32(at, true) === 0x02014b50);
      const size = directory.getUint16(at + 28, true);
      const name = utf8(new Uint8Array(directory.buffer, at + 46, size));
      requireValid(!parts.has(name) && !(directory.getUint16(at + 8, true) & 1));
      parts.set(name, {
        method: directory.getUint16(at + 10, true), crc: directory.getUint32(at + 16, true),
        packed: directory.getUint32(at + 20, true), expanded: directory.getUint32(at + 24, true),
        start: directory.getUint32(at + 42, true),
      });
      at += 46 + size + directory.getUint16(at + 30, true) + directory.getUint16(at + 32, true);
    }
    requireValid(at === length);
    return async function xml(name) {
      const entry = parts.get(name);
      if (!entry && name === 'xl/sharedStrings.xml') return null;
      requireValid(entry && [0, 8].includes(entry.method) && entry.packed <= limit &&
                   entry.expanded <= limit && entry.expanded <= remaining);
      remaining -= entry.expanded;
      const header = await view(entry.start, 30);
      requireValid(header.getUint32(0, true) === 0x04034b50 && entry.method === header.getUint16(8, true));
      const start = entry.start + 30 + header.getUint16(26, true) + header.getUint16(28, true);
      requireValid(start + entry.packed <= offset);
      let stream = file.slice(start, start + entry.packed).stream();
      if (entry.method === 8) stream = stream.pipeThrough(new DecompressionStream('deflate-raw'));
      const reader = stream.getReader();
      const output = new Uint8Array(entry.expanded);
      let pos = 0;
      try {
        while (true) {
          const {value, done} = await reader.read();
          if (done) break;
          requireValid(pos + value.length <= output.length);
          output.set(value, pos);
          pos += value.length;
        }
      } finally { await reader.cancel(); }
      let crc = 0xffffffff;
      for (let i = 0; i < output.length; i++) {
        crc = crcTable[(crc ^ output[i]) & 255] ^ (crc >>> 8);
        if ((i & 0x1fffff) === 0x1fffff) await pause();
      }
      requireValid(pos === output.length && ((crc ^ 0xffffffff) >>> 0) === entry.crc);
      const text = utf8(output);
      requireValid(!/<!DOCTYPE|<!ENTITY/i.test(text));
      const doc = new DOMParser().parseFromString(text, 'application/xml');
      requireValid(!first(doc, 'parsererror'));
      return doc;
    };
  }

  function textOf(node) {
    return children(node, 't').map(child => child.textContent).join('');
  }
  async function readSheet(xml, strings) {
    const rows = new Map();
    for (const row of children(first(xml, 'sheetData'), 'row')) {
      const n = Number(row.getAttribute('r'));
      requireValid(Number.isInteger(n) && n > 0 && !rows.has(n));
      const cells = new Map();
      for (const cell of children(row, 'c')) {
        const address = /^([A-Z]{1,3})([1-9]\d*)$/.exec(cell.getAttribute('r'));
        requireValid(address && Number(address[2]) === n && !cells.has(address[1]));
        const type = cell.getAttribute('t');
        let value = first(cell, 'v')?.textContent ?? '';
        if (type === 'e' || first(cell, 'f')) value = null;
        else if (type === 'inlineStr') value = textOf(cell);
        else if (type === 's') {
          requireValid(/^\d+$/.test(value) && Number(value) < strings.length);
          value = strings[Number(value)];
        }
        if (value !== '') cells.set(address[1], value);
      }
      rows.set(n, cells);
      if (rows.size % 256 === 0) await pause();
    }
    return rows;
  }

  async function inspect(file) {
    const part = await workbookParts(file);
    const book = await part('xl/workbook.xml');
    const relations = await part('xl/_rels/workbook.xml.rels');
    const links = new Map(children(relations, 'Relationship').filter(r => !r.hasAttribute('TargetMode') ||
      r.getAttribute('TargetMode') === 'Internal').map(r => [r.getAttribute('Id'), r.getAttribute('Target')]));
    const sheets = new Map();
    for (const sheet of children(book, 'sheet')) {
      const name = sheet.getAttribute('name');
      const id = sheet.getAttribute('r:id') || sheet.getAttributeNS(
        'http://schemas.openxmlformats.org/officeDocument/2006/relationships', 'id');
      const path = links.get(id);
      requireValid(path && !sheets.has(name));
      sheets.set(name, path.startsWith('/') ? path.slice(1) : 'xl/' + path);
    }
    const shared = await part('xl/sharedStrings.xml');
    const strings = shared ? children(shared, 'si').map(textOf) : [];
    const errors = [];
    let filled = 0, total = 0, identity = true;
    const names = ['Start Here', ...Object.keys(spec.sheets)];
    for (const name of names) {
      const path = sheets.get(name);
      if (!path) {
        identity = false;
        if (name !== 'Start Here') total += checkResponseSheet(name, spec.sheets[name], new Map(), t).total;
        errors.push(name + ' · ' + t('Missing worksheet', 'Feuille manquante'));
        continue;
      }
      requireValid(/^xl\/worksheets\/[^/]+\.xml$/.test(path));
      const rows = await readSheet(await part(path), strings);
      if (name === 'Start Here') {
        const values = new Map(Array.from(rows.values(), row => [row.get('A'), row.get('B')]));
        if (Object.entries(spec.start).some(([label, value]) => values.get(label) !== value)) {
          errors.push(t('Start Here · The request ID or archive revision differs. Use the workbook from this ZIP.',
                        'Start Here · L’ID de la demande ou la révision diffère. Utilisez le classeur de ce ZIP.'));
        }
        for (const [key] of spec.sheets.Candidates.ids) {
          if (!values.has(key)) errors.push('Start Here · ' + t('Missing ID', 'ID absent') + ' · ' + key);
        }
        if (errors.length) identity = false;
      } else {
        const check = checkResponseSheet(name, spec.sheets[name], rows, t);
        if (!check.identity) identity = false;
        filled += check.filled;
        total += check.total;
        for (const error of check.errors) errors.push(error);
      }
    }
    return {errors, filled, total, identity};
  }

  onFolderCheck = responseReview(byId, t, inspect);
})();

function responseReview(byId, t, inspect) {
  const input = byId('response-file'), result = byId('response-result');
  const problems = byId('response-errors'), extras = byId('extras-checked');
  const previous = byId('response-prev'), next = byId('response-next');
  const pageSize = 50;
  let errors = [], offset = 0, version = 0, complete = '';
  let folder = byId('verify').hidden ? 'manual' : 'unchecked';
  const unchecked = t('Not checked', 'Non vérifié');
  const states = {
    unchecked, manual: t('Manual check only', 'Vérification manuelle seulement'),
    ok: t('Verified', 'Vérifié'), busy: t('Checking…', 'Vérification en cours…'),
    error: t('Check failed', 'Échec de la vérification'),
    warning: t('Extra files unchecked', 'Fichiers supplémentaires non vérifiés'),
  };
  function page(start) {
    offset = start;
    problems.replaceChildren();
    for (const text of errors.slice(start, start + pageSize)) {
      const item = document.createElement('li');
      item.textContent = text;
      problems.append(item);
    }
    problems.scrollTop = 0;
    byId('response-pages').hidden = errors.length <= pageSize;
    previous.disabled = !start;
    next.disabled = start + pageSize >= errors.length;
    byId('response-page').textContent = errors.length ?
      (start + 1) + '–' + Math.min(start + pageSize, errors.length) + ' / ' + errors.length : '';
  }
  previous.addEventListener('click', () => { if (!previous.disabled) page(offset - pageSize); });
  next.addEventListener('click', () => { if (!next.disabled) page(offset + pageSize); });
  function show(state, text) {
    result.dataset.state = state;
    result.textContent = text;
  }
  function finish() {
    if (extras) byId('check-extras').textContent = extras.checked ?
      t('Confirmed by you', 'Confirmation fournie') : t('Not confirmed', 'À confirmer');
    if (!complete) return;
    if (folder !== 'ok') {
      show('warning', complete + (folder === 'manual' ?
        t(' Automatic folder checking is unavailable. Follow the manual checks above.',
          ' La vérification automatique du dossier est indisponible. Suivez les étapes de vérification manuelle ci-dessus.') :
        t(' Verify the original folder automatically before final review.',
          ' Faites vérifier automatiquement le dossier d’origine avant la révision finale.')));
    } else if (extras && !extras.checked) {
      show('warning', complete + t(' Confirm the additional items before returning.',
                                   ' Confirmez les éléments supplémentaires avant le retour.'));
    } else {
      show('ok', complete + t(' Ready for your final review. Return the saved copy using the details below.',
                              ' Faites une dernière lecture et retournez la copie selon les modalités ci-dessous.'));
    }
  }
  function reset() {
    version++;
    complete = '';
    errors = [];
    page(0);
    byId('response-name').textContent = '';
    byId('check-identity').textContent = unchecked;
    byId('check-fields').textContent = t('Not checked', 'Non vérifiés');
    byId('response-fallback').hidden = true;
    if (extras) extras.checked = false;
    show('unchecked', t('Workbook not checked', 'Classeur non vérifié'));
    finish();
  }
  extras?.addEventListener('change', finish);
  input.addEventListener('change', async () => {
    const file = input.files[0];
    if (!file || input.disabled) return;
    input.value = '';
    reset();
    const current = version;
    input.disabled = true;
    byId('response-name').textContent = file.name;
    show('busy', t('Checking the saved workbook…', 'Vérification du classeur enregistré…'));
    try {
      const check = await inspect(file);
      if (current !== version) return;
      const {filled, total, identity} = check;
      errors = check.errors;
      byId('check-identity').textContent = identity ? t('Match', 'Concordance') : t('Check IDs and headings', 'Vérifiez les ID et les titres');
      byId('check-fields').textContent = filled + ' / ' + total;
      if (errors.length || !identity || filled !== total) {
        const count = filled + ' / ' + total;
        show('error', t('Required entries present · ', 'Champs obligatoires remplis · ') + count +
          t('. Review the items below, save corrections and check again.',
            '. Vérifiez les points ci-dessous, enregistrez les corrections et recommencez.'));
        page(0);
      } else {
        complete = total === 1 ?
          t('IDs match. The required entry is present.', 'Les ID concordent. Le champ obligatoire est rempli.') :
          t('IDs match. All ' + filled + ' required entries are present.',
            'Les ID concordent. Les ' + total + ' champs obligatoires sont remplis.');
        finish();
      }
    } catch {
      if (current !== version) return;
      show('error', t('Unable to check this file. Choose an unencrypted .xlsx copy or check it manually.',
                      'Impossible de vérifier ce fichier. Choisissez une copie .xlsx non chiffrée ou vérifiez-la manuellement.'));
      byId('response-fallback').hidden = false;
    } finally {
      input.disabled = false;
    }
  });
  byId('response-picker').hidden = false;
  byId('check-status').hidden = false;
  byId('check-package').textContent = states[folder];
  reset();
  return state => {
    // The first folder check can follow the workbook. Replacing the folder
    // invalidates all confirmations, even while an old workbook is parsing.
    if (state === 'busy' && folder !== 'unchecked') reset();
    folder = state;
    byId('check-package').textContent = states[state];
    finish();
  };
}
