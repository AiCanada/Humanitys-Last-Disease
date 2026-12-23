// All report tabs share one saved run. Only its document index is fetched on entry.
(() => {
  const el = id => document.getElementById(id);
  const fold = window.gameLocale?.fold ?? (text => text.toLowerCase());
  const dialog = el("record-dialog"), filter = el("record-filter");
  const body = el("record-body"), grid = el("record-grid");
  const changeView = el("record-switch"), count = el("record-count");
  const pageSize = 50, columnLimit = 1024;
  const chooser = el("record-file");
  const previousFile = el("record-prev"), nextFile = el("record-next");
  const form = el("pdf-form"), selection = el("pdf-runs");
  selection.translate = false;
  const followRun = el("pdf-follow-run"), resultsToPDF = el("results-to-pdf");
  const reportCategory = document.createElement("select"), reportSearch = document.createElement("input");
  const create = el("pdf-create"), download = el("pdf-download");
  const labels = {
    screening: "screening", refolding: "refolding or confidence", human: "HUMAN Protocol",
    generation: "generation", pdf: "PDF", dynamics: "dynamics",
  };
  const printable = category => category === "screening" || category === "refolding";
  const sections = new Map();
  let runs = [];
  let runNames = [];
  let preparedOptions = document.createDocumentFragment();
  let preparedRows = [];
  let pickerOwner;
  let activeId = "";
  let index;
  let indexController, previewRead;
  const parsed = new Map();
  const previewBudget = 16 * 1024 * 1024;
  let previewBytes = 0;
  let lastLookup = 0;
  let currentTab;
  let record = { text: "" };
  let offset = 0;
  let previews = [], previewId = 0;
  let pdfURL;
  let pending = false;
  let matchesForPDF = new Set();
  const printFiles = new Map();
  const previewLimits = "Redacted previews only. Text is limited to 96 KiB per report and CSV previews to 50 rows.";
  let printing;

  function node(tag, text = "", style = "") {
    const item = document.createElement(tag);
    item.textContent = text;
    item.className = style;
    return item;
  }

  // Keep every row in the light DOM for find, keyboard navigation, translation
  // and form submission. Let the browser skip layout for offscreen groups.
  function rowGroups(list) {
    if (list.shadowRoot) return list.shadowRoot;
    if (list.childElementCount < 256) return;
    if (!window.HTMLSlotElement?.prototype.assign || !CSS.supports("content-visibility", "auto")) return;
    return list.attachShadow({ mode: "open", slotAssignment: "manual" });
  }

  function groupRows(list, rows, rowHeight) {
    const root = rowGroups(list);
    if (!root) return;
    const chunk = 64;
    const count = Math.ceil(rows.length / chunk);
    const measureEnd = list.id === "structure-results";
    while (root.childElementCount > count) root.lastElementChild.remove();
    for (let i = 0; i < count; ++i) {
      let group = root.children[i];
      if (!group) {
        group = document.createElement("div");
        group.style.contentVisibility = "auto";
        if (list.classList.contains("results")) {
          group.style.display = "grid";
          group.style.gridTemplateColumns = "minmax(0, 1fr)";
          group.style.gap = "8px";
        }
        group.append(document.createElement("slot"));
        root.append(group);
      }
      const page = rows.slice(i * chunk, (i + 1) * chunk);
      const height = page.length * rowHeight;
      group.style.containIntrinsicBlockSize = "auto " + height + "px";
      // Measure the last screen up front so dragging to the bottom reaches
      // the final item even when the last group contains just one row.
      if (measureEnd) group.style.contentVisibility = i >= count - 2 ? "visible" : "auto";
      group.firstChild.assign(...page);
    }
  }

  function showRows(list, rows, rowHeight) {
    if (rows.length === list.childElementCount && rows.every((row, i) => list.children[i] === row)) return;
    // A major filter or sort change is cheaper as one fragment. Preserve a
    // focused row and avoid removing neighbours for incremental changes.
    const oldCount = list.childElementCount;
    if (!oldCount || (!list.contains(document.activeElement) &&
        Math.abs(oldCount - rows.length) > Math.max(8, oldCount / 2))) {
      list.replaceChildren();
      const content = document.createDocumentFragment();
      for (const row of rows) content.append(row);
      list.append(content);
    } else {
      const keep = new Set(rows);
      for (const child of Array.from(list.children)) if (!keep.has(child)) child.remove();
      let at = list.firstElementChild;
      for (const row of rows) {
        if (row === at) at = at.nextElementSibling;
        else if (row.parentNode === list && list.moveBefore) list.moveBefore(row, at);
        else list.insertBefore(row, at);
      }
    }
    if (rowHeight) groupRows(list, rows, rowHeight);
  }

  // Local delimited files can contain quoted separators, newlines and doubled
  // quotes. Leave irregular input in text mode rather than dropping fields.
  function delimited(text, separator) {
    // With no quoting, split whole lines. Keep one extra field to detect overflow.
    const plain = !text.includes('"');
    const boundary = plain ? /[\r\n]/g : separator === "\t" ? /[\t\r\n]/g : /[,\r\n]/g;
    const rows = [];
    let row = [];
    for (let i = 0; i < text.length || row.length;) {
      const start = i;
      if (text[i] === '"') {
        do {
          const end = text.indexOf('"', i + 1);
          if (end < 0) return null;
          i = end + 1;
        } while (text[i] === '"');
        row.push(text.slice(start + 1, i - 1).replaceAll('""', '"'));
      } else {
        boundary.lastIndex = i;
        i = boundary.test(text) ? boundary.lastIndex - 1 : text.length;
        const value = text.slice(start, i);
        if (plain) row = value.split(separator, columnLimit + 1);
        else if (value.includes('"')) return null;
        else row.push(value);
      }
      if (row.length > columnLimit) return null;
      const c = text[i++];
      if (c === separator) continue;
      if (c !== undefined && c !== "\n" && c !== "\r") return null;
      if (c === "\r" && text[i] === "\n") i++;
      if (rows.length && row.length !== rows[0].length) return null;
      rows.push(row);
      row = [];
    }
    return rows.length > 1 && rows[0].length > 1 ? { columns: rows.shift(), rows } : null;
  }

  function asTable(file, text) {
    if (!file.link && /\.(csv|tsv)$/i.test(file.name)) {
      return delimited(text, /\.tsv$/i.test(file.name) ? "\t" : ",");
    }
    // Archived CSV previews arrive in an envelope from the existing reader.
    if (!text.trimStart().startsWith("{")) return null;
    let data;
    try { data = JSON.parse(text); } catch { return null; }
    const { columns, rows } = data;
    const simple = value => value === null || typeof value !== "object";
    if (!Array.isArray(columns) || !columns.length || columns.length > columnLimit || !columns.every(simple) ||
        !Array.isArray(rows) || !rows.every(row => Array.isArray(row) && row.length === columns.length && row.every(simple))) return null;
    // A JSON object can be a report containing a table, with additional
    // notes or context. Show the complete document first in that case.
    const hasMetadata = Object.keys(data).some(key => !["columns", "rows", "moreRows"].includes(key));
    return {columns, rows, moreRows: data.moreRows === true, hasMetadata};
  }

  function tableRow(values, tag) {
    const row = node("tr");
    for (const value of values) {
      const cell = node(tag, String(value));
      if (tag === "th") cell.scope = "col";
      row.append(cell);
    }
    return row;
  }

  function renderRecord() {
    const { table, text, notice } = record;
    const query = fold(filter.value.trim());
    const useTable = table && !grid.hidden;
    filter.placeholder = useTable ? "Filter rows" : "Filter lines";
    filter.setAttribute("aria-label", filter.placeholder);
    changeView.textContent = useTable ? "View text" : "View table";
    body.hidden = Boolean(useTable);
    el("record-pages").hidden = true;
    if (!useTable) {
      if (query && !record.lines) {
        record.lines = text.split(/\r\n?|\n/);
        if (record.lines.at(-1) === "") record.lines.pop();
      }
      const lines = query ? record.lines : [text];
      if (query) record.searchableLines ??= lines.map(fold);
      const shown = query ? lines.filter((_, i) => record.searchableLines[i].includes(query)) : lines;
      body.toggleAttribute("data-ui-notice", notice || !shown.length);
      body.textContent = shown.length ? shown.join("\n") : "No matches";
      body.scrollTop = 0;
      count.textContent = query ? shown.length + " of " + lines.length + " lines" : "";
      return;
    }
    // Keep searches within individual cells. Paging reuses the last result.
    if (query && query !== record.query) {
      // One flat index avoids a second array per row in large, sparse files.
      const width = table.columns.length;
      const cells = record.cells ??= new Array(table.rows.length * width);
      record.matches = table.rows.filter((row, i) =>
        row.some((value, j) => (cells[i * width + j] ??= fold(String(value))).includes(query)));
      record.query = query;
    }
    const rows = query ? record.matches : table.rows;
    const end = Math.min(rows.length, offset + pageSize);
    el("record-rows").replaceChildren(...rows.slice(offset, end).map(row => tableRow(row, "td")));
    grid.scrollTop = 0;
    const shown = rows.length ? "Rows " + (offset + 1) + "–" + end + " of " + rows.length : query ? "No matches" : "No rows";
    count.textContent = shown + (table.moreRows ? " · Preview limited to the first " + table.rows.length + " rows" : "");
    el("record-pages").hidden = rows.length <= pageSize;
    el("record-page-prev").disabled = offset === 0;
    el("record-page-next").disabled = end === rows.length;
  }

  function setBody(text, table = null, notice = false) {
    record = { text, table, notice };
    filter.disabled = false;
    offset = 0;
    changeView.hidden = !table;
    grid.hidden = !table || table.hasMetadata;
    el("record-head").replaceChildren();
    el("record-rows").replaceChildren();
    if (table) el("record-head").append(tableRow(table.columns, "th"));
    grid.scrollLeft = 0;
    renderRecord();
  }

  function showNotice(text) {
    filter.value = "";
    setBody(text, null, true);
    filter.disabled = true;
  }
  function showRecord(title, text) {
    el("record-title").translate = false;
    el("record-title").textContent = title;
    filter.value = "";
    setBody(text, null, true);
    if (!dialog.open) {
      dialog.showModal();
      filter.focus();
    }
  }

  function openReports(files, position) {
    if (!files.length || dialog.open) return;
    previews = files;
    const options = document.createDocumentFragment();
    files.forEach((file, i) => options.append(new Option(`${i + 1} / ${files.length} · ${file.name}`, String(i))));
    chooser.replaceChildren(options);
    el("record-files").hidden = files.length < 2;
    void browseReport(position);
  }
  async function readReport(file, signal) {
    if (!file.link) return file.text();
    const response = await fetch(file.link, { signal });
    if (!response.ok) throw Error();
    return response.text();
  }
  function parsePreview(file, text) {
    // A name or URL is not a version. Re-read the content before reusing a parse.
    const saved = parsed.get(file);
    if (saved) {
      parsed.delete(file);
      previewBytes -= saved.size;
    }
    if (saved?.text === text) {
      parsed.set(file, saved);
      previewBytes += saved.size;
      return saved;
    }
    const report = !file.link && /\.json$/i.test(file.name) ? JSON.stringify(JSON.parse(text), null, 2) : text;
    const table = asTable(file, report);
    // Include headroom for the arrays and strings of the parsed table.
    const size = 128 + 2 * (text.length + report.length) +
      (table ? 64 * (1 + table.rows.length) * (1 + table.columns.length) : 0);
    const value = { text, report, table, size };
    if (size <= previewBudget) {
      while (previewBytes + size > previewBudget) {
        const oldest = parsed.keys().next().value;
        previewBytes -= parsed.get(oldest).size;
        parsed.delete(oldest);
      }
      parsed.set(file, value);
      previewBytes += size;
    }
    return value;
  }
  async function browseReport(position) {
    const file = previews[position];
    if (!file) return;
    const request = ++previewId;
    if (previewRead?.file !== file) {
      previewRead?.controller.abort();
      previewRead = undefined;
    }
    chooser.selectedIndex = position;
    previousFile.disabled = position === 0;
    nextFile.disabled = position === previews.length - 1;
    showRecord(file.name, "Opening report…");
    if (!file.link && file.size > 2 * 1024 * 1024) {
      showNotice("Local preview supports files up to 2 MiB each.");
      return;
    }
    try {
      if (!previewRead) {
        const controller = new AbortController();
        previewRead = { file, controller, promise: readReport(file, controller.signal) };
      }
      const text = await previewRead.promise;
      if (!dialog.open || request !== previewId) return;
      const saved = parsePreview(file, text);
      if (saved.report) setBody(saved.report, saved.table);
      else showNotice("This report is empty.");
    } catch (error) {
      if (!dialog.open || request !== previewId) return;
      showNotice(error instanceof SyntaxError ? "This file contains invalid JSON." : "This report could not be read.");
    } finally {
      if (request === previewId) previewRead = undefined;
    }
  }
  chooser.onchange = () => browseReport(chooser.selectedIndex);
  previousFile.onclick = () => browseReport(chooser.selectedIndex - 1);
  nextFile.onclick = () => browseReport(chooser.selectedIndex + 1);

  filter.oninput = () => { offset = 0; renderRecord(); };
  changeView.onclick = () => { grid.hidden = !grid.hidden; offset = 0; renderRecord(); };
  el("record-page-prev").onclick = () => { offset -= pageSize; renderRecord(); };
  el("record-page-next").onclick = () => { offset += pageSize; renderRecord(); };
  el("record-close").onclick = () => dialog.close();
  dialog.addEventListener("keydown", event => {
    if (event.key === "Escape" && (event.target !== filter || !filter.value)) {
      event.preventDefault();
      dialog.close();
    }
  });
  dialog.onclose = () => {
    if (dialog.open) return;
    ++previewId;
    previewRead?.controller.abort();
    previewRead = undefined;
    parsed.clear();
    previewBytes = 0;
    previews = [];
    chooser.replaceChildren();
    filter.value = "";
    setBody("");
  };

  function syncPrint(message = "") {
    const screening = Array.from(printFiles.values()).filter(file => file.category === "screening").length;
    for (const { tools, documents } of sections.values()) {
      if (!tools) continue;
      tools.status.textContent = message || (printing ? "Preparing previews…" :
        `Selected · Screening ${screening} · Refolding ${printFiles.size - screening}`);
      tools.print.disabled = tools.clear.disabled = !printFiles.size || Boolean(printing);
      for (const box of documents.querySelectorAll(".record-print-row input")) {
        box.checked = printFiles.has(box.value);
        box.disabled = Boolean(printing);
      }
    }
  }

  function clearPrintFiles() {
    printing?.abort();
    printing = undefined;
    printFiles.clear();
    syncPrint();
  }

  // Put only the temporary report on paper, even when a workflow is open.
  function printSheet(sheet) {
    if (document.querySelector("dialog[open]")) return "Close the dialog and try printing again.";
    sheet.id = "record-print-document";
    document.body.append(sheet);
    try {
      // A stale stylesheet could let the entire workspace enter print preview.
      if (getComputedStyle(sheet).display !== "none") return "Print styles unavailable. Reload the page and try again.";
      document.documentElement.classList.add("printing-records");
      window.print();
      return "";
    } finally {
      document.documentElement.classList.remove("printing-records");
      sheet.remove();
    }
  }

  async function printSelected() {
    if (printing || !printFiles.size) return;
    const request = printing = new AbortController();
    syncPrint();
    const sheet = node("article");
    // Printing can begin before a mutation observer runs. Capture the language
    // once for all headings, even when a preview is still being fetched.
    const captions = ["Saved report previews", previewLimits, "Screening", "Refolding & Confidence", "This report is empty."];
    const [heading, limits, screening, refolding, empty] = captions.map(text => window.gameLocale?.translate(text) ?? text);
    sheet.append(node("h1", heading), node("p", limits));
    let message = "";
    try {
      for (const file of printFiles.values()) {
        const text = await readReport(file, request.signal);
        if (request.signal.aborted) return;
        const title = file.category === "screening" ? screening : refolding;
        sheet.append(node("h2", title + " · " + file.name), node("pre", text || empty));
      }
      message = printSheet(sheet);
    } catch {
      message = "Could not print all selected previews. Try again.";
    } finally {
      if (printing === request) {
        printing = undefined;
        syncPrint(message);
      }
    }
  }

  function printTools(documents) {
    const group = node("div", "", "record-print-tools");
    group.id = "results-print-options";
    group.tabIndex = -1;
    group.setAttribute("role", "group");
    group.setAttribute("aria-label", "Print saved previews");
    const status = node("p", "", "feedback");
    status.setAttribute("role", "status");
    const print = node("button", "Print selected / Save PDF", "action primary");
    const clear = node("button", "Clear", "action");
    print.id = "results-print";
    print.type = clear.type = "button";
    print.disabled = clear.disabled = true;
    print.onclick = printSelected;
    clear.onclick = clearPrintFiles;
    group.append(node("p", "Select files from Screening and Refolding for this run. " + previewLimits), status, print, clear);
    documents.before(group);
    return { print, clear, status };
  }

  function printRow(file, button) {
    const row = node("div", "", "record-print-row");
    const box = node("input");
    box.type = "checkbox";
    box.value = file.link;
    box.checked = printFiles.has(file.link);
    box.disabled = Boolean(printing);
    box.setAttribute("aria-label", "Include " + file.name + " in printed previews");
    box.onchange = () => {
      if (box.checked) printFiles.set(file.link, file);
      else printFiles.delete(file.link);
      syncPrint();
    };
    row.append(box, button);
    return row;
  }

  function populate(section) {
    const category = section.dataset.records;
    const select = node("select", "", "saved-run-picker");
    select.translate = false; // Only saved names are added here, never UI captions.
    const label = node("label", "Saved run", "field");
    label.htmlFor = select.id = category + "-run";
    const note = node("p", "", "feedback");
    note.setAttribute("role", "status");
    const documents = node("div", "", "results");
    section.append(label, select, note, documents);
    if (category === "generation") {
      const typeLabel = node("label", "Report type", "field section-label");
      typeLabel.htmlFor = reportCategory.id = "report-category";
      reportCategory.append(new Option("All saved reports", "all"));
      for (const [id, name] of Object.entries(labels)) {
        const option = new Option(name.charAt(0).toUpperCase() + name.slice(1), id);
        option.id = "report-" + id;
        reportCategory.append(option);
      }
      reportCategory.value = category;
      reportSearch.id = "report-search";
      reportSearch.type = "search";
      reportSearch.placeholder = "Find a report by name";
      reportSearch.setAttribute("aria-label", reportSearch.placeholder);
      note.before(typeLabel, reportCategory, reportSearch);
      reportCategory.onchange = () => { void show("results"); };
      let frame;
      reportSearch.oninput = () => {
        frame ??= requestAnimationFrame(() => {
          frame = undefined;
          if (currentTab === "results") void show("results");
        });
      };
    }
    select.onchange = () => selectRun(select.value);
    if (category !== "pdf") {
      const input = document.createElement("input");
      input.type = "file";
      input.multiple = true;
      input.accept = ".json,.csv,.tsv,.txt";
      const open = node("label", "Open local reports", "action file-action");
      open.append(input);
      input.onchange = () => {
        const files = Array.from(input.files);
        input.value = "";
        if (currentTab === tab) openReports(files, 0);
      };
      section.append(open);
    }
    const tab = section.closest("[role=tabpanel]").id;
    const tools = category === "generation" ? printTools(documents) : null;
    sections.set(tab, { select, documents, note, tools, rows: new WeakMap(), get category() {
      return section.dataset.recordCategory || category;
    } });
  }
  document.querySelectorAll("[data-records]").forEach(populate);
  window.addEventListener("game-language-change", () => {
    // Hidden search results were detached during translation.
    for (const section of sections.values()) section.rows = new WeakMap();
  });

  const pdfSearch = node("input");
  pdfSearch.id = "pdf-search";
  pdfSearch.type = "search";
  pdfSearch.placeholder = "Disease, target or run name";
  pdfSearch.setAttribute("aria-label", "Filter saved runs for the PDF");
  pdfSearch.setAttribute("aria-controls", selection.id);
  pdfSearch.disabled = true;
  const pdfCount = node("p", "Loading saved runs…", "feedback");
  pdfCount.id = "pdf-count";
  pdfCount.setAttribute("role", "status");
  const matchActions = node("div", "", "pdf-match-actions");
  matchActions.hidden = true;
  const selectMatching = node("button", "Select matching", "action");
  const deselectMatching = node("button", "Deselect matching", "action");
  selectMatching.id = "pdf-select-matching";
  deselectMatching.id = "pdf-deselect-matching";
  selectMatching.type = deselectMatching.type = "button";
  matchActions.append(selectMatching, deselectMatching);
  selection.before(pdfSearch, pdfCount, matchActions);

  // Move the populated picker as a unit. The previous window only needs
  // its selected caption. IDs stay with the panels for labels and jumps.
  function showPicker(section) {
    const select = section.select;
    if (!pickerOwner && runs.length) {
      for (let i = preparedOptions.childElementCount; i < runs.length; i++) {
        preparedOptions.append(new Option(runNames[i], runs[i].id));
      }
      select.replaceChildren(preparedOptions);
    } else if (pickerOwner && pickerOwner !== section) {
      const full = pickerOwner.select;
      const {parentNode, nextSibling} = select;
      const caption = full.selectedOptions[0];
      if (!caption) select.replaceChildren();
      else if (select.value !== caption.value) select.replaceChildren(caption.cloneNode(true));
      full.parentNode.insertBefore(select, full);
      [select.id, full.id] = [full.id, select.id];
      if (parentNode.moveBefore && full.isConnected && parentNode.isConnected) parentNode.moveBefore(full, nextSibling);
      else parentNode.insertBefore(full, nextSibling);
      pickerOwner.select = select;
      section.select = full;
    }
    if (runs.length) pickerOwner = section;
    if (section.select.value !== activeId) section.select.value = activeId;
  }

  async function reportIndex(url, signal) {
    const reply = await fetch(url, {signal});
    if (!reply.ok) throw Error();
    const {reports} = await reply.json();
    if (!Array.isArray(reports)) throw Error();
    // Repeated filenames are valid. Two captions pointing to one document
    // identifier would make the second preview indistinguishable from the first.
    const seen = new Set();
    return reports.map(({id, name, category}) => {
      if (typeof id !== "string" || !id.trim() || seen.has(id) || typeof name !== "string" ||
          !name.trim() || typeof category !== "string" || !category.trim()) throw Error();
      seen.add(id);
      return {name, category, link: url + "/" + id};
    });
  }

  async function show(tab, reportType) {
    if (printing && currentTab !== tab) {
      printing.abort();
      printing = undefined;
      syncPrint();
    }
    currentTab = tab;
    const section = sections.get(tab);
    if (!section) return;
    if (tab === "pdf" && !pdfReady) populatePDF();
    const { documents, note, category } = section;
    if (category === "generation" && reportType && reportType !== reportCategory.value) {
      reportCategory.value = reportType;
      reportSearch.value = "";
    }
    showPicker(section);
    if (!activeId) {
      note.textContent = "No saved run selected.";
      return;
    }
    const lookup = ++lastLookup;
    const url = "/api/reports/" + activeId;
    if (!index) {
      note.textContent = "Checking saved records…";
      indexController = new AbortController();
    }
    const request = index ??= reportIndex(url, indexController.signal);
    try {
      const reports = await request;
      // Several keystrokes can be waiting for the same index. Render only the latest.
      if (lookup !== lastLookup || currentTab !== tab || index !== request || section.category !== category) return;
      const selected = category === "generation" ? reportCategory.value : category;
      const query = category === "generation" ? fold(reportSearch.value.trim()) : "";
      if (section.reports === reports && section.selected === selected && section.query === query) return;
      if (section.selected !== selected) section.rows = new WeakMap();
      const files = reports.filter(item => (selected === "all" || item.category === selected) &&
        (!query || (item.search ??= fold(item.name)).includes(query)));
      note.textContent = files.length ? "Saved records · " + files.length : query ? "No matching reports." :
        selected === "all" ? "No saved reports for this run." : "No saved " + labels[selected] + " report for this run.";
      const readable = files.filter(file => file.category !== "pdf");
      section.readable = readable;
      const rows = files.map(file => {
        const previous = section.rows.get(file);
        if (previous) return previous;
        if (file.category === "pdf") {
          const button = node("a", file.name, "result-button");
          button.href = file.link;
          button.download = file.name;
          button.append(node("span", "Download PDF"));
          section.rows.set(file, button);
          return button;
        }
        const button = node("button", file.name, "result-button");
        button.type = "button";
        if (selected === "all") button.append(node("span", labels[file.category]));
        button.onclick = () => openReports(section.readable, section.readable.indexOf(file));
        const row = section.tools && printable(file.category) ? printRow(file, button) : button;
        section.rows.set(file, row);
        return row;
      });
      showRows(documents, rows);
      Object.assign(section, { reports, selected, query });
      if (section.tools) syncPrint();
    } catch {
      if (lookup !== lastLookup || index !== request) return;
      index = undefined;
      if (currentTab !== tab || section.category !== category) return;
      note.textContent = "Records unavailable. Refresh the archive and try again.";
    }
  }

  // Before first use, the PDF shortcut follows the active saved run. Once
  // opened, the checkboxes own the selection, including an explicit clear.
  let pdfReady = false;
  let pdfRows = [];
  const checked = () => pdfRows.filter(({box}) => box.checked).map(({box}) => box.value);
  let lastPDFSelection = "";
  function pdfSettings() {
    return {
      runs: checked(), title: el("pdf-title").value, review: el("pdf-layout").value === "review",
      benchmarks: el("pdf-benchmarks").checked, language: document.documentElement.lang,
    };
  }
  function sameSelection(ids) {
    const current = checked();
    return ids.length === current.length && ids.every((id, i) => id === current[i]);
  }
  function syncPDFControls({refilter = false, regroup = false} = {}) {
    const query = pdfSearch.value.trim();
    const terms = refilter && query ? fold(query).split(/\s+/) : [];
    if (refilter) selection.scrollTop = 0;
    let count = 0, matches = 0, selectedMatches = 0;
    const ids = [], visible = refilter || regroup ? [] : null;
    // A manual slot only displays its assigned rows. Writing thousands of
    // redundant hidden attributes made every search restyle the checklist.
    // Ungrouped lists still need their normal HTML visibility flags.
    const grouped = visible && rowGroups(selection);
    if (!pdfReady) {
      matches = runs.length;
      count = selectedMatches = activeId && followRun.checked ? 1 : 0;
    }
    for (let i = 0; i < pdfRows.length; i++) {
      const item = pdfRows[i];
      const selected = item.box.checked;
      if (selected) {
        count++;
        ids.push(item.box.value);
      }
      let hidden = item.filtered;
      if (refilter) {
        const hide = !terms.every(term => (item.label ??= fold(runNames[i])).includes(term));
        if (hidden !== hide) {
          item.filtered = hidden = hide;
          if (!grouped) item.row.hidden = hide;
          regroup = true;
        }
      }
      if (hidden) continue;
      visible?.push(item.row);
      matches++;
      if (selected) selectedMatches++;
    }
    if (regroup) groupRows(selection, visible, 32);
    const filtered = Boolean(query);
    const outside = count - selectedMatches;
    const summary = [count + " of " + runs.length + " selected"];
    if (filtered) {
      summary.push(matches ? matches + (matches === 1 ? " match" : " matches") : "No matching runs");
      if (outside) summary.push(outside + " selected outside the filter");
    }
    pdfCount.textContent = runs.length ? summary.join(" · ") : "No saved runs available.";
    pdfSearch.disabled = !runs.length || pending;
    followRun.disabled = !runs.length || pending;
    resultsToPDF.disabled = !matchesForPDF.size || pending;
    selection.hidden = !matches;
    matchActions.hidden = !filtered || !matches;
    selectMatching.disabled = pending || selectedMatches === matches;
    deselectMatching.disabled = pending || !selectedMatches;
    create.disabled = !count || pending;
    create.dataset.selected = count;
    el("pdf-all").disabled = !runs.length || pending;
    const all = count && count === runs.length ? "Clear all" : "Select all";
    el("pdf-all").textContent = filtered && runs.length ? all + " " + runs.length : all;
    create.textContent = pending ? "Creating PDF…" : "Create PDF report · " + count;
    const current = ids.join("|");
    if (current !== lastPDFSelection) {
      lastPDFSelection = current;
      window.dispatchEvent(new Event("game-pdf-runs"));
    }
  }
  function invalidatePDF() {
    if (pdfURL) URL.revokeObjectURL(pdfURL);
    pdfURL = undefined;
    download.hidden = true;
    download.removeAttribute("href");
    el("pdf-status").textContent = "";
  }
  function setChecked(next, matchingOnly) {
    followRun.checked = false;
    for (const {filtered, box} of pdfRows) {
      if ((!matchingOnly || !filtered) && box.checked !== next) box.checked = next;
    }
    syncPDFControls();
    invalidatePDF();
  }
  function selectRuns(test, refilter = false) {
    let changed = false;
    for (const {box} of pdfRows) {
      const next = test(box.value);
      if (box.checked !== next) {
        box.checked = next;
        changed = true;
      }
    }
    syncPDFControls({refilter});
    if (changed && !pending) invalidatePDF();
  }
  function setMatches(ids) {
    // Equal counts need not mean equal results. Always refresh the IDs,
    // but leave an unchanged caption (including a translation) in place.
    matchesForPDF = new Set(ids);
    const disabled = !matchesForPDF.size || pending;
    if (resultsToPDF.disabled !== disabled) resultsToPDF.disabled = disabled;
    const caption = "Use matches for PDF · " + matchesForPDF.size;
    if ((window.gameLocale?.original(resultsToPDF) ?? resultsToPDF.textContent) !== caption)
      resultsToPDF.textContent = caption;
  }
  resultsToPDF.onclick = () => {
    if (pending || !matchesForPDF.size) return;
    if (!pdfReady) populatePDF();
    followRun.checked = false;
    pdfSearch.value = "";
    selectRuns(id => matchesForPDF.has(id), true);
  };
  el("pdf-all").onclick = () => setChecked(pdfRows.some(({box}) => !box.checked), false);
  selectMatching.onclick = () => setChecked(true, true);
  deselectMatching.onclick = () => setChecked(false, true);
  pdfSearch.onkeydown = event => {
    if (event.key === "Enter") event.preventDefault();
  };
  form.oninput = event => {
    if (event.target === followRun) {
      if (followRun.checked) selectRuns(id => id === activeId);
      return;
    }
    // Filtering only changes visibility. Keep a finished report downloadable.
    if (event.target === pdfSearch) return syncPDFControls({refilter: true});
    if (selection.contains(event.target)) {
      followRun.checked = false;
      syncPDFControls();
    } else {
      window.dispatchEvent(new Event("game-pdf-options"));
    }
    invalidatePDF();
  };
  form.onsubmit = async event => {
    event.preventDefault();
    if (!pdfReady) populatePDF();
    const selected = checked();
    if (pending || !selected.length) return;
    const body = pdfSettings();
    pending = true;
    syncPDFControls();
    invalidatePDF();
    for (const control of form.elements) control.disabled = true;
    const status = el("pdf-status");
    status.textContent = "Rendering the selected saved runs…";
    try {
      const response = await fetch("/api/pdf", {
        method: "POST", headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
        body: JSON.stringify(body),
      });
      if (!response.ok) {
        const problem = await response.json().catch(() => null);
        throw Error(problem?.error || "The report could not be created.");
      }
      const pdf = await response.blob();
      if (pdf.type.split(";")[0].trim() !== "application/pdf" || !pdf.size) throw Error("No PDF received.");
      // An interrupted stream can still have the correct MIME type. Inspect
      // only its edges so large reports do not need another in-memory copy.
      const [start, end] = await Promise.all([pdf.slice(0, 5).text(), pdf.slice(-1024).text()]);
      if (start !== "%PDF-" || !end.trimEnd().endsWith("%%EOF"))
        throw Error("The PDF is incomplete. Try creating it again.");
      if (!sameSelection(body.runs)) throw Error("Selected runs changed. Review the selection and create a new report.");
      download.href = pdfURL = URL.createObjectURL(pdf);
      download.hreflang = body.language;
      download.textContent = body.language === "fr-CA" ? "Download PDF · Français (Québec)" : "Download PDF · English";
      download.hidden = false;
      status.textContent = "Report ready · " + Math.ceil(pdf.size / 1024) + " KiB";
      if (currentTab === "pdf") download.focus();
    } catch (error) {
      status.textContent = error.message || "The report could not be created.";
    } finally {
      pending = false;
      for (const control of form.elements) control.disabled = false;
      syncPDFControls();
    }
  };

  function publishRun() {
    window.dispatchEvent(new CustomEvent("game-run"));
  }

  function clearIndex() {
    indexController?.abort();
    index = undefined;
    for (const section of sections.values()) {
      section.reports = section.readable = undefined;
      section.rows = new WeakMap();
      section.documents.replaceChildren();
    }
  }

  function selectRun(id) {
    if (activeId !== id) {
      clearPrintFiles();
      activeId = id;
      clearIndex();
      if (followRun.checked) selectRuns(id => id === activeId);
    }
    publishRun();
    void show(currentTab);
  }

  function setLibrary(next) {
    clearPrintFiles();
    clearIndex();
    if (runs !== next) {
      runs = next;
      const current = Math.max(0, runs.findIndex(run => run.id === activeId));
      activeId = runs[current]?.id || "";
      runNames = runs.map(run => [run.disease, run.target, run.name].join(" · "));
      pickerOwner = undefined;
      for (const { select } of sections.values()) {
        select.replaceChildren();
        if (runs.length) select.append(new Option(runNames[current], activeId));
        select.disabled = !runs.length;
      }
      prepareArchive();
      if (pdfReady) populatePDF();
      else syncPDFControls();
    }
    window.dispatchEvent(new Event("game-saved-archive"));
    publishRun();
    void show(currentTab);
  }

  function pdfRow(i) {
    const row = node("label", "", "check-line");
    const box = node("input");
    box.type = "checkbox";
    // The app restores selections by run ID. Browser history would save
    // thousands of positional checkbox states on every panel change.
    box.setAttribute("autocomplete", "off");
    box.value = runs[i].id;
    row.append(box, runNames[i]);
    return {row, box, filtered: false};
  }

  // Only build detached controls in idle time. Opening either view can
  // consume a partial batch immediately, with the current selection.
  function prepareArchive() {
    const options = document.createDocumentFragment();
    preparedOptions = options;
    preparedRows = [];
    if (runs.length < 256 || !window.requestIdleCallback) return;
    const limit = Math.min(runs.length, 5000);
    let i = 0;
    function prepare(deadline) {
      if (options !== preparedOptions || (pickerOwner && pdfReady) || document.hidden || window.gameMovie?.recording) return;
      const end = Math.min(limit, i + 256);
      while (i < end && deadline.timeRemaining() > 1) {
        if (!pickerOwner) options.append(new Option(runNames[i], runs[i].id));
        if (!pdfReady) preparedRows.push(pdfRow(i));
        i++;
      }
      if (i < limit) requestIdleCallback(prepare);
    }
    requestIdleCallback(prepare);
  }

  function populatePDF() {
    const refilter = pdfReady || Boolean(pdfSearch.value);
    pdfReady = true;
    const previous = checked();
    const retained = new Set(previous);
    const content = document.createDocumentFragment();
    pdfRows = runs.map((run, i) => {
      const item = preparedRows[i] ?? pdfRow(i);
      item.box.disabled = pending;
      item.box.checked = followRun.checked ? run.id === activeId : retained.has(run.id);
      content.append(item.row);
      return item;
    });
    preparedRows = [];
    selection.replaceChildren(content);
    syncPDFControls({refilter, regroup: true});
    if (!pending && !sameSelection(previous)) invalidatePDF();
  }
  window.gameRecords = { setLibrary, setMatches, selectRun, show, showRows, selectedId: () => activeId, pdfSettings, printSheet };
})();
