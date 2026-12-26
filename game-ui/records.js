// All report tabs share one saved run. Only its document index is fetched on entry.
(() => {
  const el = id => document.getElementById(id);
  const fold = window.gameLocale?.fold ?? (text => text.toLowerCase());
  const dialog = el("record-dialog"), filter = el("record-filter");
  const body = el("record-body"), grid = el("record-grid");
  const changeView = el("record-switch"), count = el("record-count");
  const large = el("record-large");
  const more = el("record-more"), moreNote = el("record-more-note");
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
  const archiveTimeout = 20000;
  let previewBytes = 0;
  let lastLookup = 0;
  let currentTab;
  let record;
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

  function rowCells(values, tag, page) {
    const row = node("tr");
    const query = fold(filter.value.trim());
    values.forEach((value,i) => {
      const cell = node(tag, String(value));
      if (tag === "th") cell.scope = "col";
      if (page.width > page.columns.length) cell.setAttribute("aria-colindex", page.column+i);
      if (tag === "td" && query && fold(String(value)).includes(query)) cell.className = "record-match";
      row.append(cell);
    });
    return row;
  }

  function range(key, current, end, max) {
    const input = el("record-"+key);
    input.value = current;
    input.max = max;
    el("record-"+key+"-total").textContent = "/ "+max;
    el("record-"+key+"-prev").disabled = current===1;
    el("record-"+key+"-next").disabled = end>=max;
  }

  function revealColumn(header) {
    if (!header || !grid.clientWidth) return;
    const left = header.getBoundingClientRect().left - grid.getBoundingClientRect().left - grid.clientLeft;
    grid.scrollLeft += left - Math.max(0,(grid.clientWidth-header.offsetWidth)/2);
  }

  // A phone can change width without a new query. Keep the chosen column
  // on screen after a fold or rotation, without moving keyboard focus.
  if (window.ResizeObserver) {
    new ResizeObserver(() => {
      if (dialog.open && !grid.hidden) revealColumn(grid.querySelector(".record-focus"));
    }).observe(grid);
  }

  function paintPage(page, focus = 0) {
    const {grid:table,number,pages,first,last,matches,total} = page;
    record.page = page;
    dialog.setAttribute("aria-busy","false");
    filter.disabled = false;
    filter.placeholder = table ? "Filter rows" : "Filter lines";
    filter.setAttribute("aria-label", filter.placeholder);
    changeView.hidden = !page.canSwitch;
    changeView.textContent = table ? "View text" : "View table";
    body.hidden = table;
    grid.hidden = !table;
    el("record-pages").hidden = pages<=1;
    if (pages>1) range("page",number,number,pages);
    el("record-columns").hidden = !table || page.columns.length===page.width;
    el("record-hit").hidden = !table || !page.hitColumns.length ||
      (page.hitColumns.length===1 && page.width===page.columns.length);
    const caption = [];
    if (!matches) caption.push(page.filtered ? "No matches" : "No rows");
    if (table) {
      body.textContent = "";
      if (matches && (!page.limited || page.filtered || pages>1)) caption.push("Rows "+first+"–"+last+" of "+matches);
      if (page.limited) caption.push("Preview limited to the first "+total+" rows");
      grid.querySelector("table").setAttribute("aria-colcount",page.width);
      el("record-head").replaceChildren(rowCells(page.columns,"th",page));
      el("record-rows").replaceChildren(...page.rows.map(row=>rowCells(row,"td",page)));
      grid.scrollTop = grid.scrollLeft = 0;
      const column = focus || page.hitColumns.find(i=>i>=page.column && i<=page.through) || page.column;
      record.focusColumn = column;
      if (page.columns.length < page.width) {
        range("column",page.column,page.through,page.width);
        el("record-column").value = column;
        caption.push("Columns "+page.column+"–"+page.through+" of "+page.width);
      }
      const header = el("record-head").rows[0].cells[column-page.column];
      if (header && (focus || page.hitColumns.length)) {
        header.classList.add("record-focus");
        revealColumn(header);
      }
    } else {
      body.toggleAttribute("data-ui-notice", !matches);
      if (page.hit) {
        const [start,end] = page.hit;
        body.replaceChildren(page.text.slice(0,start),node("mark",page.text.slice(start,end)),page.text.slice(end));
      } else body.textContent = matches ? page.text : "No matches";
      body.scrollTop = body.scrollLeft = 0;
      if (pages>1) caption.push("Lines "+first+"–"+last+" of "+matches);
      if (page.filtered && matches) caption.push(matches+" of "+total+" lines");
      if (page.part) caption.push(page.hit ? "Matching part of a long line" : "Long line split across pages");
    }
    count.textContent = caption.join(" · ");
  }

  function stopReading() {
    clearTimeout(record?.timer);
    clearTimeout(record?.startup);
    record?.worker?.terminate();
    record = null;
  }

  function showNotice(text) {
    stopReading();
    dialog.setAttribute("aria-busy","false");
    filter.value = "";
    filter.disabled = true;
    grid.hidden = changeView.hidden = large.hidden = true;
    more.hidden = moreNote.hidden = true;
    more.disabled = false;
    moreNote.textContent = "";
    el("record-columns").hidden = el("record-pages").hidden = el("record-hit").hidden = true;
    el("record-head").replaceChildren();
    el("record-rows").replaceChildren();
    count.textContent = "";
    body.hidden = false;
    body.setAttribute("data-ui-notice","");
    body.textContent = text;
    body.scrollTop = 0;
  }

  // Coalesce rapid searches into one pending request. The worker never
  // receives a backlog of intermediate filters or paints an obsolete result.
  function sendPage(session, request) {
    session.busy = true;
    session.request = request;
    dialog.setAttribute("aria-busy","true");
    session.worker.postMessage({request});
  }
  function updatePage({number=1, column=0, grid:table=!grid.hidden} = {}, debounce=false) {
    if (!record?.page) return;
    const request = {grid:table,search:filter.value,number,column};
    if (!record.worker) return paintPage(record.reader.page(request),column);
    const session = record;
    clearTimeout(session.timer);
    session.pending = request;
    count.textContent = "Reading report…";
    dialog.setAttribute("aria-busy","true");
    const send = () => {
      session.timer = null;
      if (session.busy) return;
      session.pending = null;
      sendPage(session, request);
    };
    if (debounce) session.timer = setTimeout(send,130);
    else send();
  }

  function startWorker(file, focusSearch, preview = null) {
    const initial = preview ? {grid:true,search:filter.value,number:1,column:0} : undefined;
    const session = record = {worker:new Worker("report-reader.js"),busy:true,request:initial};
    const failure = error => {
      if (record !== session) return;
      if (preview && !session.page) {
        stopReading();
        record = preview;
        paintPage(preview.reader.page({grid:preview.page.grid,search:filter.value,number:preview.page.number,
          column:preview.focusColumn}),preview.focusColumn);
        return tableFailure();
      }
      showNotice(error === "json" ? "This file contains invalid JSON." : "This report could not be read.");
    };
    session.worker.onmessageerror = session.worker.onerror = () => failure();
    session.worker.onmessage = ({data}) => {
      if (record !== session) return;
      clearTimeout(session.startup);
      if (data.error) return failure(data.error);
      session.busy = false;
      if (session.timer) return;
      if (session.pending) {
        const request = session.pending;
        session.pending = null;
        return sendPage(session,request);
      }
      const first = !session.page;
      if (first && preview) {
        more.hidden = moreNote.hidden = true;
        more.disabled = false;
        preview = null;
      }
      paintPage(data.page,session.request?.column);
      if (first && focusSearch && [document.body,el("record-close"),more].includes(document.activeElement)) filter.focus();
    };
    dialog.setAttribute("aria-busy","true");
    if (preview) {
      filter.disabled = true;
      el("record-pages").hidden = el("record-columns").hidden = el("record-hit").hidden = true;
      changeView.hidden = true;
      session.startup = setTimeout(failure, archiveTimeout);
    }
    try { session.worker.postMessage({file,request:initial}); }
    catch { failure(); }
  }

  function tableFailure() {
    more.disabled = false;
    moreNote.hidden = false;
    moreNote.textContent = "Could not read the full table. The preview is still available. Retry or open a local file.";
    dialog.setAttribute("aria-busy","false");
  }

  // The initial saved preview and the print path remain bounded. Only
  // an explicit click asks the server for the complete, redacted CSV.
  more.onclick = async () => {
    const file = previews[chooser.selectedIndex];
    if (!file?.link || !/\.csv$/i.test(file.name) || !record?.reader || more.disabled) return;
    const request = ++previewId;
    const controller = new AbortController();
    const timeout = setTimeout(()=>controller.abort(),archiveTimeout);
    previewRead = {file,controller,full:true};
    more.disabled = true;
    moreNote.hidden = false;
    moreNote.textContent = "Reading report…";
    dialog.setAttribute("aria-busy","true");
    try {
      const response = await fetch(file.link+"/table", {signal:controller.signal,redirect:"error"});
      if (!response.ok) throw Error();
      const data = await response.blob();
      if (!dialog.open || request!==previewId) return;
      if (!data.size || data.size>8*1024*1024) throw Error();
      // Keep the filter when it targets a row outside the preview. A
      // failed worker must put back the last usable preview as well.
      const preview = record;
      const saved = new File([data],file.name,{type:"text/csv"});
      startWorker(saved,true,preview);
    } catch {
      if (dialog.open && request===previewId) tableFailure();
    } finally {
      clearTimeout(timeout);
      if (request===previewId) previewRead = undefined;
    }
  };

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
    // Names and URLs are not versions. Only reuse an unchanged document.
    const saved = parsed.get(file);
    if (saved) {
      parsed.delete(file);
      previewBytes -= saved.size;
    }
    const reader = saved?.text === text ? saved.reader : new window.ReportReader(text,file.name,!file.link);
    const size = 256 + 8*(text.length + reader.text.length);
    if (size <= previewBudget) {
      while (previewBytes + size > previewBudget) {
        const oldest = parsed.keys().next().value;
        previewBytes -= parsed.get(oldest).size;
        parsed.delete(oldest);
      }
      parsed.set(file,{text,reader,size});
      previewBytes += size;
    }
    return reader;
  }

  async function browseReport(position, explicit=false) {
    const file = previews[position];
    if (!file) return;
    const request = ++previewId;
    if (previewRead?.file !== file || previewRead?.full) {
      previewRead?.controller.abort();
      previewRead = undefined;
    }
    chooser.selectedIndex = position;
    previousFile.disabled = position === 0;
    nextFile.disabled = position === previews.length - 1;
    el("record-title").translate = false;
    el("record-title").textContent = file.name;
    const focusSearch = !dialog.open || document.activeElement===large;
    showNotice("Opening report…");
    if (!dialog.open) dialog.showModal();
    if (!file.link && file.size > window.ReportReader.autoLimit) {
      if (file.size > window.ReportReader.fileLimit) {
        showNotice("Automatic preview stops at 2 MiB. The local reader supports files up to 64 MiB.");
        return;
      }
      if (!explicit) {
        showNotice("Automatic preview stops at 2 MiB. Read up to 64 MiB locally as text or a table. Large JSON opens as text.");
        large.hidden = false;
        if (focusSearch) large.focus();
        return;
      }
    }
    try {
      if (!file.link && file.size >= 128*1024) {
        startWorker(file,focusSearch);
        return;
      }
      if (!previewRead) {
        const controller = new AbortController();
        const timeout = file.link && setTimeout(()=>controller.abort(),archiveTimeout);
        previewRead = {file,controller,promise:readReport(file,controller.signal).finally(()=>clearTimeout(timeout))};
      }
      const text = await previewRead.promise;
      if (!dialog.open || request !== previewId) return;
      if (!text) return showNotice("This report is empty.");
      record = {reader:parsePreview(file,text)};
      paintPage(record.reader.page());
      more.hidden = !file.link || !/\.csv$/i.test(file.name) || (record.page.grid && !record.page.limited);
      if (focusSearch && document.activeElement===el("record-close")) filter.focus();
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
  large.onclick = () => browseReport(chooser.selectedIndex,true);
  filter.oninput = () => updatePage({},true);
  changeView.onclick = () => updatePage({grid:grid.hidden});
  const goPage = number => updatePage({number,column:record.page.filtered ? 0 : record.focusColumn});
  el("record-page-prev").onclick = () => goPage(record.page.number-1);
  el("record-page-next").onclick = () => goPage(record.page.number+1);
  const goColumn = column => updatePage({number:record.page.number,column});
  el("record-column-prev").onclick = () => goColumn(record.page.column-1);
  el("record-column-next").onclick = () => goColumn(record.page.through+1);
  el("record-hit").onclick = () => {
    const hits = record.page.hitColumns;
    goColumn(hits.find(n=>n>record.focusColumn) ?? hits[0]);
  };
  for (const name of ["page","column"]) {
    const input = el("record-"+name);
    const jump = () => {
      if (!record?.page) return;
      const value = Math.min(Number(input.max),Math.max(1,Math.round(input.valueAsNumber)||1));
      if (name==="column") goColumn(value);
      else goPage(value);
    };
    input.onchange = jump;
    input.onkeydown = event => {
      if (!["Enter","Home","End"].includes(event.key)) return;
      event.preventDefault();
      if (event.key!=="Enter") input.value = event.key==="Home" ? "1" : input.max;
      jump();
    };
  }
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
    showNotice("");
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
      const help = node("p","Drop CSV, TSV, JSON or TXT files here to read them locally.","input-help record-drop-help");
      help.id = "record-drop-" + category;
      help.setAttribute("role","status");
      input.setAttribute("aria-describedby",help.id);
      const accept = entries => {
        if (!entries.length || currentTab !== tab) return;
        const files = entries.filter(file => /\.(csv|tsv|json|txt)$/i.test(file.name));
        help.textContent = files.length !== entries.length
          ? "Skipped unsupported files. Choose CSV, TSV, JSON or TXT."
          : "Drop CSV, TSV, JSON or TXT files here to read them locally.";
        help.dataset.error = String(files.length !== entries.length);
        if (files.length) openReports(files,0);
      };
      input.onchange = () => {
        const files = Array.from(input.files);
        input.value = "";
        accept(files);
      };
      const drop = node("div","","record-drop");
      drop.append(open,help);
      drop.ondragover = event => {
        if (!event.dataTransfer.types.includes("Files")) return;
        event.preventDefault();
        event.dataTransfer.dropEffect = "copy";
        drop.classList.add("file-hover");
      };
      drop.ondragleave = event => {
        if (!drop.contains(event.relatedTarget)) drop.classList.remove("file-hover");
      };
      drop.ondrop = event => {
        drop.classList.remove("file-hover");
        if (!event.dataTransfer.types.includes("Files")) return;
        event.preventDefault();
        accept(Array.from(event.dataTransfer.files));
      };
      section.append(drop);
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
