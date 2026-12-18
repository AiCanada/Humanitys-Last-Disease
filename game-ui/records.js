// All report tabs share one saved run. Only its document index is fetched on entry.
(() => {
  const el = id => document.getElementById(id);
  const dialog = el("record-dialog");
  const filter = el("record-filter");
  const body = el("record-body");
  const grid = el("record-grid");
  const changeView = el("record-switch");
  const count = el("record-count");
  const pageSize = 50;
  const chooser = el("record-file");
  const previousFile = el("record-prev");
  const nextFile = el("record-next");
  const form = el("pdf-form");
  const selection = el("pdf-runs");
  const followRun = el("pdf-follow-run");
  const resultsToPDF = el("results-to-pdf");
  const reportCategory = document.createElement("select");
  const reportSearch = document.createElement("input");
  const create = el("pdf-create");
  const download = el("pdf-download");
  const labels = {
    screening: "screening", refolding: "refolding or confidence", human: "HUMAN Protocol",
    generation: "generation", pdf: "PDF", dynamics: "dynamics",
  };
  const sections = new Map();
  let runs = [];
  let activeId = "";
  let index;
  let currentTab;
  let lines = [];
  let table = null;
  let offset = 0;
  let previews = [];
  let previewId = 0;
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

  // Local delimited files can contain quoted separators, newlines and doubled
  // quotes. Leave irregular input in text mode rather than dropping fields.
  function delimited(text, separator) {
    const rows = [];
    let row = [], field = "", quoted = false, closed = false;
    for (let i = 0; i <= text.length; i++) {
      const c = text[i];
      if (quoted) {
        if (c === undefined) return null;
        if (c !== '"') field += c;
        else if (text[i + 1] === '"') { field += '"'; i++; }
        else { quoted = false; closed = true; }
      } else if (c === separator || c === "\n" || c === "\r" || c === undefined) {
        if (c === undefined && !row.length && !closed && !field) break;
        row.push(field);
        if (row.length > 1024) return null;
        field = "";
        closed = false;
        if (c === separator) continue;
        if (c === "\r" && text[i + 1] === "\n") i++;
        if (rows.length && row.length !== rows[0].length) return null;
        rows.push(row);
        row = [];
      } else if (closed) return null;
      else if (c === '"' && !field) quoted = true;
      else field += c;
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
    if (!Array.isArray(columns) || !columns.length || columns.length > 1024 || !columns.every(simple) ||
        !Array.isArray(rows) || !rows.every(row => Array.isArray(row) && row.length === columns.length && row.every(simple))) return null;
    return data;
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
    const query = filter.value.trim().toLowerCase();
    const useTable = table && !grid.hidden;
    filter.placeholder = useTable ? "Filter rows" : "Filter lines";
    filter.setAttribute("aria-label", filter.placeholder);
    changeView.textContent = useTable ? "View text" : "View table";
    body.hidden = Boolean(useTable);
    el("record-pages").hidden = true;
    if (!useTable) {
      const shown = query ? lines.filter(line => line.toLowerCase().includes(query)) : lines;
      body.textContent = shown.length ? shown.join("\n") : "No matches";
      body.scrollTop = 0;
      count.textContent = query ? shown.length + " of " + lines.length + " lines" : "";
      return;
    }
    const rows = query ? table.rows.filter(row => row.some(value => String(value).toLowerCase().includes(query))) : table.rows;
    const end = Math.min(rows.length, offset + pageSize);
    el("record-rows").replaceChildren(...rows.slice(offset, end).map(row => tableRow(row, "td")));
    grid.scrollTop = 0;
    const shown = rows.length ? "Rows " + (offset + 1) + "–" + end + " of " + rows.length : query ? "No matches" : "No rows";
    count.textContent = shown + (table.moreRows ? " · Preview limited to the first " + table.rows.length + " rows" : "");
    el("record-pages").hidden = rows.length <= pageSize;
    el("record-page-prev").disabled = offset === 0;
    el("record-page-next").disabled = end === rows.length;
  }

  function setBody(text, data = null) {
    filter.disabled = false;
    lines = text.split("\n");
    table = data;
    offset = 0;
    grid.hidden = changeView.hidden = !table;
    el("record-head").replaceChildren();
    el("record-rows").replaceChildren();
    if (table) el("record-head").append(tableRow(table.columns, "th"));
    grid.scrollLeft = 0;
    renderRecord();
  }

  function showNotice(text) {
    filter.value = "";
    setBody(text);
    filter.disabled = true;
  }
  function showRecord(title, text) {
    el("record-title").textContent = title;
    filter.value = "";
    setBody(text);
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
  async function browseReport(position) {
    const file = previews[position];
    if (!file) return;
    const request = ++previewId;
    chooser.selectedIndex = position;
    previousFile.disabled = position === 0;
    nextFile.disabled = position === previews.length - 1;
    showRecord(file.name, "Opening report…");
    if (!file.link && file.size > 2 * 1024 * 1024) {
      showNotice("Local preview supports files up to 2 MiB each.");
      return;
    }
    try {
      const text = await readReport(file);
      if (!dialog.open || request !== previewId) return;
      const report = !file.link && /\.json$/i.test(file.name) ? JSON.stringify(JSON.parse(text), null, 2) : text;
      if (report) setBody(report, asTable(file, report));
      else showNotice("This report is empty.");
    } catch (error) {
      if (!dialog.open || request !== previewId) return;
      showNotice(error instanceof SyntaxError ? "This file contains invalid JSON." : "This report could not be read.");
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

  async function printSelected() {
    if (printing || !printFiles.size) return;
    const request = printing = new AbortController();
    syncPrint();
    const sheet = node("article");
    sheet.id = "record-print-document";
    sheet.append(node("h1", "Saved report previews"), node("p", previewLimits));
    let message = "";
    try {
      for (const file of printFiles.values()) {
        const text = await readReport(file, request.signal);
        if (request.signal.aborted) return;
        const title = file.category === "screening" ? "Screening" : "Refolding & Confidence";
        sheet.append(node("h2", title + " · " + file.name), node("pre", text || "This report is empty."));
      }
      if (document.querySelector("dialog[open]")) {
        message = "Close the dialog and try printing again.";
        return;
      }
      document.body.append(sheet);
      // A stale stylesheet could let the entire workspace enter print preview.
      if (getComputedStyle(sheet).display !== "none") {
        message = "Print styles unavailable. Reload the page and try again.";
        return;
      }
      document.documentElement.classList.add("printing-records");
      window.print();
    } catch {
      message = "Could not print all selected previews. Try again.";
    } finally {
      if (sheet.isConnected) {
        document.documentElement.classList.remove("printing-records");
        sheet.remove();
      }
      if (printing === request) {
        printing = undefined;
        syncPrint(message);
      }
    }
  }

  function printTools(category, documents) {
    const group = node("div", "", "record-print-tools");
    group.id = category + "-print-options";
    group.tabIndex = -1;
    group.setAttribute("role", "group");
    group.setAttribute("aria-label", "Print saved previews");
    const status = node("p", "", "feedback");
    status.setAttribute("role", "status");
    const print = node("button", "Print selected / Save PDF", "action primary");
    const clear = node("button", "Clear", "action");
    print.id = category + "-print";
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
    const select = document.createElement("select");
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
        reportCategory.append(new Option(name.charAt(0).toUpperCase() + name.slice(1), id));
      }
      reportCategory.value = category;
      reportSearch.id = "report-search";
      reportSearch.type = "search";
      reportSearch.placeholder = "Find a report by name";
      reportSearch.setAttribute("aria-label", reportSearch.placeholder);
      note.before(typeLabel, reportCategory, reportSearch);
      reportCategory.onchange = reportSearch.oninput = () => { void show("results"); };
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
    const tools = category === "screening" || category === "refolding" ? printTools(category, documents) : null;
    sections.set(tab, { select, documents, note, tools, get category() {
      return section.dataset.recordCategory || category;
    } });
  }
  document.querySelectorAll("[data-records]").forEach(populate);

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

  async function show(tab) {
    if (printing && currentTab !== tab) {
      printing.abort();
      printing = undefined;
      syncPrint();
    }
    currentTab = tab;
    const section = sections.get(tab);
    if (!section) return;
    const { select, documents, note, category } = section;
    documents.replaceChildren();
    select.value = activeId;
    if (!activeId) {
      note.textContent = "No saved run selected.";
      return;
    }
    const runId = activeId;
    const url = "/api/reports/" + runId;
    note.textContent = "Checking saved records…";
    const request = index ??= fetch(url).then(reply => {
      if (!reply.ok) throw Error();
      return reply.json();
    });
    try {
      const data = await request;
      if (currentTab !== tab || index !== request || section.category !== category) return;
      const selected = category === "generation" ? reportCategory.value : category;
      const query = category === "generation" ? reportSearch.value.trim().toLowerCase() : "";
      const files = data.reports.filter(item => (selected === "all" || item.category === selected) &&
        item.name.toLowerCase().includes(query))
        .map(file => ({name: file.name, category: file.category, link: url + "/" + file.id}));
      note.textContent = files.length ? "Saved records · " + files.length : query ? "No matching reports." :
        selected === "all" ? "No saved reports for this run." : "No saved " + labels[selected] + " report for this run.";
      const readable = files.filter(file => file.category !== "pdf");
      const rows = files.map(file => {
        if (file.category === "pdf") {
          const button = node("a", file.name, "result-button");
          button.href = file.link;
          button.download = file.name;
          button.append(node("span", "Download PDF"));
          return button;
        }
        const button = node("button", file.name, "result-button");
        button.type = "button";
        if (selected === "all") button.append(node("span", labels[file.category]));
        button.onclick = () => openReports(readable, readable.indexOf(file));
        return section.tools ? printRow(file, button) : button;
      });
      documents.replaceChildren(...rows);
    } catch {
      if (activeId !== runId || index !== request || section.category !== category) return;
      index = undefined;
      note.textContent = "Records unavailable. Refresh the archive and try again.";
    }
  }

  function checked() {
    return Array.from(selection.querySelectorAll(":checked"), item => item.value);
  }
  function sameSelection(ids) {
    const current = checked();
    return ids.length === current.length && ids.every((id, i) => id === current[i]);
  }
  function filterRuns() {
    const terms = pdfSearch.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
    for (const row of selection.children) {
      const label = row.textContent.toLowerCase();
      row.hidden = !terms.every(term => label.includes(term));
    }
    selection.scrollTop = 0;
  }
  function syncPDFControls() {
    const count = checked().length;
    const filtered = Boolean(pdfSearch.value.trim());
    const matches = selection.querySelectorAll("label:not([hidden])").length;
    const selectedMatches = selection.querySelectorAll("label:not([hidden]) :checked").length;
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
    el("pdf-all").disabled = !runs.length || pending;
    const all = count && count === runs.length ? "Clear all" : "Select all";
    el("pdf-all").textContent = filtered && runs.length ? all + " " + runs.length : all;
    create.textContent = pending ? "Creating PDF…" : "Create PDF report · " + count;
  }
  function updatePDF() {
    syncPDFControls();
    if (pdfURL) URL.revokeObjectURL(pdfURL);
    pdfURL = undefined;
    download.hidden = true;
    download.removeAttribute("href");
    el("pdf-status").textContent = "";
  }
  function setChecked(next, matchingOnly) {
    followRun.checked = false;
    for (const box of selection.querySelectorAll(matchingOnly ? "label:not([hidden]) input" : "input")) box.checked = next;
    updatePDF();
  }
  function setMatches(ids) {
    matchesForPDF = new Set(ids);
    resultsToPDF.disabled = !matchesForPDF.size || pending;
    resultsToPDF.textContent = "Use matches for PDF · " + matchesForPDF.size;
  }
  resultsToPDF.onclick = () => {
    if (pending || !matchesForPDF.size) return;
    followRun.checked = false;
    pdfSearch.value = "";
    filterRuns();
    const previous = checked();
    for (const box of selection.querySelectorAll("input")) box.checked = matchesForPDF.has(box.value);
    if (sameSelection(previous)) syncPDFControls();
    else updatePDF();
  };
  el("pdf-all").onclick = () => setChecked(checked().length !== runs.length, false);
  selectMatching.onclick = () => setChecked(true, true);
  deselectMatching.onclick = () => setChecked(false, true);
  pdfSearch.onkeydown = event => {
    if (event.key === "Enter") event.preventDefault();
  };
  form.oninput = event => {
    if (selection.contains(event.target)) followRun.checked = false;
    if (event.target === followRun) {
      if (followRun.checked) selectCurrentForPDF();
      return;
    }
    // Filtering only changes visibility. Keep a finished report downloadable.
    if (event.target !== pdfSearch) return updatePDF();
    filterRuns();
    syncPDFControls();
  };
  form.onsubmit = async event => {
    event.preventDefault();
    if (pending || !checked().length) return;
    const body = {
      runs: checked(), title: el("pdf-title").value, review: el("pdf-layout").value === "review",
      benchmarks: el("pdf-benchmarks").checked,
    };
    pending = true;
    updatePDF();
    for (const control of form.elements) control.disabled = true;
    const status = el("pdf-status");
    status.textContent = "Rendering the selected saved runs…";
    try {
      const response = await fetch("/api/pdf", {
        method: "POST", headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
        body: JSON.stringify(body),
      });
      if (!response.ok) throw Error((await response.json()).error);
      const pdf = await response.blob();
      if (pdf.type !== "application/pdf") throw Error("No PDF received.");
      if (!sameSelection(body.runs)) throw Error("Selected runs changed. Review the selection and create a new report.");
      download.href = pdfURL = URL.createObjectURL(pdf);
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

  function selectCurrentForPDF() {
    const previous = checked();
    for (const box of selection.querySelectorAll("input")) box.checked = box.value === activeId;
    if (!sameSelection(previous) && !pending) updatePDF();
    else syncPDFControls();
  }

  function selectRun(id) {
    if (activeId !== id) {
      clearPrintFiles();
      activeId = id;
      index = undefined;
      if (followRun.checked) selectCurrentForPDF();
    }
    publishRun();
    void show(currentTab);
  }

  function setLibrary(next) {
    clearPrintFiles();
    runs = next;
    index = undefined;
    if (!runs.some(run => run.id === activeId)) activeId = runs[0]?.id || "";
    const label = run => [run.disease, run.target, run.name].join(" · ");
    for (const { select } of sections.values()) {
      select.replaceChildren(...runs.map(run => new Option(label(run), run.id)));
      select.disabled = !runs.length;
    }
    const previous = checked();
    selection.replaceChildren(...runs.map(run => {
      const row = node("label", "", "check-line");
      const box = node("input");
      box.type = "checkbox";
      box.value = run.id;
      box.disabled = pending;
      box.checked = followRun.checked ? run.id === activeId : previous.includes(run.id);
      row.append(box, node("span", label(run)));
      return row;
    }));
    filterRuns();
    if (pending || sameSelection(previous)) syncPDFControls();
    else updatePDF();
    publishRun();
    void show(currentTab);
  }
  window.gameRecords = { setLibrary, setMatches, selectRun, show, selectedId: () => activeId };
})();
