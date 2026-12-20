// Candidate review shares the saved-run and PDF settings with the existing exporter.
// Each download has its own selection, request and object URL.
// Use only documentation gaps and file availability. Scientific verdicts do not assign work.
function suggestHandoffInstructions(rows, runFiles, availableFields, mode, translate) {
  if (!rows.length) return null;
  const runs = new Set(rows.map(row => row.run_id));
  const gaps = rows.filter(row => row.completeness === "incomplete" || row.gaps?.length).length;
  const missing = rows.filter(row => row.missing_files?.length).length;
  const shared = [...runs].filter(id => runFiles?.[id]?.missing?.length).length;
  const duplicateNames = new Set(rows.map(row => row.example_id)).size < rows.length;
  const response = mode || (gaps || missing || shared ? "workbook" : "reference");
  const reply = response === "workbook";
  const notes = availableFields?.Review?.["Review.review_notes"];
  if (reply && !notes) return null;

  const reasons = [];
  if (gaps) reasons.push(translate("Records with gaps") + " · " + gaps + " / " + rows.length);
  if (missing) reasons.push(translate("Records with unavailable files") + " · " + missing);
  if (shared) reasons.push(translate("Runs with unavailable shared files") + " · " + shared);
  if (!reasons.length) reasons.push(translate("No gaps are flagged for the shortlist."));
  if (duplicateNames) reasons.push(translate("Some sample names repeat."));

  const sentences = [translate(reply ?
    "Check each shortlisted record in Start-Here.html." :
    "Use Start-Here.html to locate the shortlisted records and their files.")];
  if (duplicateNames) sentences.push(translate("Match records by full candidate ID."));
  if (missing || shared) sentences.push(translate("Check missing files against the export inventory."));
  if (reply) {
    sentences.push(translate(gaps || missing || shared ?
      "In Review notes for each ID, quote any gap code or file path you need clarified, or write “No questions”." :
      "In Review notes for each ID, list any questions or write “No questions”."));
    sentences.push(translate("Return your saved workbook copy."));
  } else {
    if (gaps) sentences.push(translate("The guide lists known gaps by record."));
    sentences.push(translate("No reply is requested."));
  }
  return {mode: response, task: sentences.join(" "), notes: reply ? notes : "", reasons};
}

// Compare names under one selected root. No File objects or local paths leave
// the picker, and another project's nested folder cannot satisfy this list.
function handoffFileNames(files) {
  const names = new Set();
  for (const file of files) {
    const parts = (file.webkitRelativePath || "").split("/");
    if (parts.length === 2) names.add(parts[1]);
    if (parts.length === 3 && parts[1] === "structures" && /.+\.cif$/i.test(parts[2])) {
      names.add("structures/*.cif");
    }
  }
  return names;
}

window.createWetLabHandoff = () => {
  const el = id => document.getElementById(id);
  const review = el("handoff-preview"), passers = el("handoff-passers"), clear = el("handoff-clear");
  const create = el("handoff-create"), download = el("handoff-download"), status = el("handoff-status");
  const note = el("handoff-note"), noteDownload = el("handoff-note-download"), message = el("handoff-message");
  const copyStatus = el("handoff-copy-status");
  const table = el("handoff-candidates"), wrap = el("handoff-table-wrap"), count = el("handoff-count");
  const filters = el("handoff-filters"), search = el("handoff-search"), run = el("handoff-run");
  const selection = el("handoff-selection"), incomplete = el("handoff-incomplete"), missing = el("handoff-missing");
  const previous = el("handoff-prev"), next = el("handoff-next"), pageSize = 50;
  const instructions = el("handoff-instructions"), mode = el("handoff-mode"), fields = el("handoff-fields");
  const fieldSearch = el("handoff-field-search"), chosenOnly = el("handoff-chosen");
  const task = el("handoff-task"), recipient = el("handoff-to"), channel = el("handoff-channel");
  const deadline = el("handoff-deadline"), extras = el("handoff-extras");
  const suggestion = el("handoff-suggestion"), apply = el("handoff-apply"), undo = el("handoff-undo");
  const noteBox = () => fields.querySelector('input[value="Review.review_notes"]');
  let shortlist = [], draft, beforeSuggestion;
  const fold = window.gameLocale.fold;
  const selected = new Set();
  const byId = new Map();
  let summaries = new WeakMap();
  let result, request, zipURL, noteURL;
  let matches = [], start = 0;
  const boxes = new Map();
  const fileLabels = {
    generated_design: "Design coordinates", conditioning_input: "Conditioning inputs", run_provenance: "Run provenance",
    research_trace: "Research traces", designed_sequence: "Sequences", chemistry: "Molecular chemistry",
    refold_prediction: "Refolded structures", refold_confidence: "Refolding confidence",
  };
  const labels = {
    verified: "Verified", usable_unverified: "Usable with unverified chain assignment", blocked: "Blocked",
    pass: "Pass", fail: "Fail", unresolved: "Unresolved", untested: "Untested", unverified: "Unverified",
    missing: "Missing", not_applicable: "Not applicable", recorded_legacy: "Legacy record", recorded: "Recorded",
    not_recorded: "Not recorded", incomplete: "Incomplete", complete: "Complete", available: "Available",
  };
  const settings = () => window.gameRecords.pdfSettings();
  function node(tag, text = "", raw = false) {
    const item = document.createElement(tag);
    item.textContent = text;
    if (raw) item.translate = false;
    return item;
  }
  // The project record is a standalone document. Never include its names,
  // counts or receipt in a saved-run request or a shortlist.
  function projectRecord() {
    const record = el("handoff-project");
    const folder = el("project-folder"), clearCheck = el("project-clear");
    const rows = [...el("project-files").children];
    const counts = [...record.querySelectorAll(".project-counts input")];
    const total = el("project-total"), matches = el("project-matches");
    const testNote = el("project-test-note");
    const error = el("project-error"), print = el("project-print");
    const editor = record.querySelector(".project-columns"), preview = el("project-preview");
    const toggle = el("project-review"), project = el("project-name");
    function updateTotal() {
      const valid = counts.every(field => field.validity.valid);
      total.textContent = valid ? counts.reduce((sum, field) => sum + field.valueAsNumber, 0) + " total" : "—";
    }
    function showNames(names) {
      let found = 0;
      for (const row of rows) {
        const matched = names?.has(row.querySelector("code").textContent);
        if (matched) found++;
        if (names) row.dataset.found = String(matched);
        else delete row.dataset.found;
        row.querySelector("span").textContent = !names ? "Unchecked" : matched ? "Name matched" : "Not found";
      }
      clearCheck.hidden = !names;
      testNote.hidden = !names?.has("BROWSER-TEST-ONLY.txt");
      matches.textContent = names ? found + " of " + rows.length + " matched" : "No folder checked";
      refreshPreview();
    }
    function checkFolder() {
      if (!folder.files.length) return;
      showNames(handoffFileNames(folder.files));
      folder.value = "";
    }
    folder.onchange = checkFolder;
    if (!("webkitdirectory" in folder)) {
      folder.closest("label").hidden = true;
      el("project-scope").textContent = "Folder checks are unavailable in this browser.";
    }
    clearCheck.onclick = () => {
      showNames();
      folder.focus({preventScroll: true});
    };
    project.oninput = () => { if (!clearCheck.hidden) showNames(); };
    for (const field of counts) field.oninput = updateTotal;
    updateTotal();
    // The picker is available while the optional script is still loading.
    // A selection made before initialization will not fire change a second time.
    checkFolder();
    function validRecord() {
      return [...editor.querySelectorAll("input")].every(input => input.reportValidity());
    }

    // Resolve the captions now, even if the language observer hasn't run yet.
    // User-entered text and identifiers are always literal, including in print.
    function buildSheet() {
      const {translate, original} = window.gameLocale;
      const caption = item => translate(original(item));
      const sheet = node("article", "", true);
      sheet.className = "project-sheet";
      const line = (name, left, right) => {
        const group = node("div");
        group.className = name;
        group.append(left, right);
        sheet.append(group);
      };
      const fields = (name, inputs) => {
        const list = node("dl");
        list.className = name;
        for (const input of inputs) {
          const pair = node("div");
          const value = input.type === "number" ? input.valueAsNumber : input.value.trim() || translate("Unassigned");
          pair.append(node("dt", caption(input.labels[0].querySelector("span"))), node("dd", value));
          list.append(pair);
        }
        sheet.append(list);
      };
      line("sheet-heading", node("strong", caption(el("project-title"))), node("time", el("project-date").value));
      const purpose = testNote.hidden ? "For manual review" : "Browser test only";
      line("sheet-name", node("h1", project.value.trim()), node("span", translate(purpose)));
      fields("sheet-leads", [el("project-computational"), el("project-lab")]);
      line("sheet-section", node("h2", caption(el("project-counts-title"))), node("strong", caption(total)));
      fields("sheet-counts", counts);
      line("sheet-section", node("h2", caption(el("project-files-title"))), node("strong", caption(matches)));
      const files = node("dl");
      files.className = "sheet-files";
      for (const row of rows) {
        const entry = node("div");
        entry.append(node("dt", row.querySelector("code").textContent), node("dd", caption(row.querySelector("span"))));
        if (row.dataset.found) entry.dataset.match = row.dataset.found;
        files.append(entry);
      }
      const scope = testNote.hidden ? "This checklist covers filenames only. No files are attached." :
        "Browser test files only. These names do not confirm any project materials.";
      sheet.append(files, node("p", translate(scope)));
      const notes = node("div", translate("Review notes"));
      notes.className = "sheet-notes";
      sheet.append(notes);
      line("sheet-review", node("span", translate("Reviewed by")), node("span", translate("Review date")));
      return sheet;
    }
    toggle.disabled = print.disabled = false;
    toggle.onclick = () => {
      error.hidden = true;
      const reviewing = preview.hidden;
      if (reviewing && !validRecord()) return;
      preview.replaceChildren(...(reviewing ? [buildSheet()] : []));
      editor.hidden = reviewing;
      preview.hidden = !reviewing;
      toggle.setAttribute("aria-expanded", String(reviewing));
      toggle.textContent = reviewing ? "Edit record" : "Review record";
      (reviewing ? preview : project).focus({preventScroll: true});
      record.scrollIntoView({block: "start"});
    };
    function refreshPreview() {
      if (!preview.hidden) preview.replaceChildren(buildSheet());
    }
    window.addEventListener("game-language-change", refreshPreview);
    print.onclick = () => {
      error.hidden = true;
      if (preview.hidden && !validRecord()) return;
      try {
        const sheet = buildSheet();
        error.textContent = window.gameRecords.printSheet(sheet);
      } catch {
        error.textContent = "Could not print the project record. Try again.";
      }
      error.hidden = !error.textContent;
    };
  }
  projectRecord();
  function badge(value, caption = labels[value]) {
    const item = node("span", caption || value || "Not recorded");
    item.className = "handoff-state";
    item.dataset.status = value;
    return item;
  }
  function detail(caption, data) {
    const item = node("details");
    item.append(node("summary", caption));
    // Format long evidence only when the reader opens it.
    item.addEventListener("toggle", () => {
      item.append(node("pre", typeof data === "string" ? data : JSON.stringify(data, null, 2), true));
    }, { once: true });
    return item;
  }
  function addCell(row, ...items) {
    const cell = node("td");
    cell.append(...items);
    row.append(cell);
    return cell;
  }
  function setStatus(text = "", error = false) {
    status.textContent = text;
    status.dataset.error = error ? "true" : "false";
  }
  function resetDownload() {
    if (zipURL) URL.revokeObjectURL(zipURL);
    if (noteURL) URL.revokeObjectURL(noteURL);
    noteURL = undefined;
    note.hidden = true;
    noteDownload.removeAttribute("href");
    message.value = copyStatus.textContent = "";
    zipURL = undefined;
    download.hidden = true;
    download.removeAttribute("href");
  }
  // The exporter stores the verified text in the ZIP without compression. Only the
  // short cover is decoded here, even when the full record index spans many pages.
  async function submissionNote(zip, header) {
    if (!header || !/^\d+,\d+,\d+$/.test(header)) return;
    const [start, length, cover] = header.split(",").map(Number);
    if (start + length > zip.size || !cover || cover > length || cover > 65536) return;
    const file = zip.slice(start, start + length, "text/plain;charset=utf-8");
    const text = await file.slice(0, cover).text();
    if (text.startsWith("PROJECT H.U.M.A.N.")) return {file, text};
  }
  el("handoff-copy").onclick = async () => {
    const url = noteURL;
    if (!url) return;
    try {
      await navigator.clipboard.writeText(message.value);
      if (url === noteURL) copyStatus.textContent = "Submission message copied.";
    } catch {
      if (url !== noteURL) return;
      message.focus();
      message.select();
      copyStatus.textContent = "Message selected. Use your device’s Copy command.";
    }
  };
  function addFiles(entry, available, unavailable) {
    const files = node("div");
    files.append(node("span", "Available package files"), " · ");
    if (!available.length) files.append(node("span", "None available"));
    available.forEach((kind, index) => {
      if (index) files.append(", ");
      files.append(node("span", fileLabels[kind] || kind));
    });
    entry.append(files);
    if (unavailable.length) entry.append(detail("Missing or unavailable files", unavailable.join("\n")));
  }
  function updateSummary() {
    const list = el("handoff-shortlist"), shared = el("handoff-run-files");
    shortlist = Array.from(selected, id => byId.get(id)).sort((a, b) => a.order - b.order);
    refreshSuggestion();
    el("handoff-empty").hidden = Boolean(selected.size);
    el("handoff-contents").hidden = !selected.size;
    if (!selected.size) {
      list.replaceChildren();
      shared.replaceChildren();
      return;
    }
    // Follow the export order, independent of the current filter or the order of clicks.
    const rows = shortlist.map(item => {
      if (summaries.has(item)) return summaries.get(item);
      const entry = node("li");
      entry.append(node("strong", item.example_id, true), " · ", badge(item.completeness),
        node("small", [item.original_run_name, item.target, item.candidate_id].filter(Boolean).join(" · "), true));
      addFiles(entry, item.available_files ?? [], item.missing_files ?? []);
      if (item.gaps.length) entry.append(detail("Evidence gaps", item.gaps.join("\n")));
      summaries.set(item, entry);
      return entry;
    });
    window.gameRecords.showRows(list, rows);
    if (shared.childElementCount) return;
    for (const id of result.runs) {
      const files = result.run_files?.[id];
      if (!files) continue;
      const entry = node("li");
      entry.append(node("strong", [files.name, files.target].filter(Boolean).join(" · "), true), node("small", id, true));
      addFiles(entry, files.available, files.missing);
      shared.append(entry);
    }
  }
  // Keep exact Excel headings visible in French so recipients can find the columns.
  function workbookCaption(value) {
    const label = window.gameLocale.translate(value);
    return label === value ? value : label + " (" + value + ")";
  }
  function fieldCaption(tag, value) {
    const item = node(tag, workbookCaption(value), true);
    item.dataset.workbookCaption = value;
    return item;
  }
  function filterFields() {
    const words = fold(fieldSearch.value.trim()).split(/\s+/).filter(Boolean);
    const active = words.length > 0 || chosenOnly.checked;
    let shown = 0, total = 0, checked = 0;
    for (const group of fields.children) {
      const sheet = group.querySelector("summary").textContent;
      const before = shown;
      for (const label of group.querySelectorAll("label")) {
        const chosen = label.querySelector("input").checked;
        const text = fold(sheet + " " + label.textContent);
        label.hidden = (chosenOnly.checked && !chosen) || !words.every(word => text.includes(word));
        total++;
        if (chosen) checked++;
        if (!label.hidden) shown++;
      }
      group.hidden = before === shown;
      if (active) {
        group.dataset.wasOpen ??= String(group.open);
        group.open = !group.hidden;
      } else if (group.dataset.wasOpen !== undefined) {
        group.open = group.dataset.wasOpen === "true";
        delete group.dataset.wasOpen;
      }
    }
    el("handoff-field-count").replaceChildren(
      node("span", shown ? "Matching fields · " + shown + " / " + total : "No matches"),
      node("span", "Selected fields · " + checked));
    el("handoff-field-reset").disabled = !active;
  }
  el("handoff-field-reset").onclick = () => {
    fieldSearch.value = "";
    chosenOnly.checked = false;
    filterFields();
    fieldSearch.focus();
  };
  function prepareFields() {
    const chosen = new Set(Array.from(fields.querySelectorAll(":checked"), box => box.value));
    fields.replaceChildren();
    fieldSearch.value = "";
    chosenOnly.checked = false;
    for (const [sheet, columns] of Object.entries(result.response_fields ?? {})) {
      const group = node("details");
      group.open = sheet === "Review";
      group.append(fieldCaption("summary", sheet));
      for (const [key, caption] of Object.entries(columns)) {
        const label = node("label"), box = node("input");
        label.className = "check-line";
        box.type = "checkbox";
        box.value = key;
        box.checked = chosen.has(key);
        label.append(box, fieldCaption("span", caption));
        group.append(label);
      }
      fields.append(group);
    }
    filterFields();
  }
  function readBrief() {
    if (!mode.value) return undefined;
    const value = {mode: mode.value, task: task.value.trim()};
    if (value.mode === "workbook") Object.assign(value, {
      return_to: recipient.value.trim(), channel: channel.value.trim(), deadline: deadline.value,
      extras: extras.value.trim(), fields: Array.from(fields.querySelectorAll(":checked"), box => box.value),
    });
    return value;
  }
  function showSuggestionActions() {
    apply.hidden = Boolean(beforeSuggestion);
    undo.hidden = el("handoff-following").hidden = !beforeSuggestion;
    apply.textContent = task.value.trim() && task.value !== draft?.task ?
      "Replace task with suggestion" : "Use suggestion";
  }
  function restoreSuggestion() {
    if (!beforeSuggestion) return;
    mode.value = beforeSuggestion.mode;
    task.value = beforeSuggestion.task;
    if (beforeSuggestion.addedNotes && noteBox()) {
      noteBox().checked = false;
      filterFields();
    }
    beforeSuggestion = undefined;
  }
  function refreshSuggestion() {
    draft = suggestHandoffInstructions(shortlist, result?.run_files, result?.response_fields,
      mode.value, window.gameLocale.translate);
    suggestion.hidden = !draft;
    if (!draft) { restoreSuggestion(); return; }
    el("handoff-suggested-mode").textContent = draft.mode === "workbook" ?
      "Return a completed workbook" : "For information only";
    el("handoff-reason").replaceChildren(...draft.reasons.map(text => node("span", text, true)));
    el("handoff-draft").textContent = draft.task;
    const notes = el("handoff-suggested-fields");
    notes.replaceChildren();
    if (draft.notes) notes.append(node("span", "Suggested field"),
      node("span", " · Review / " + workbookCaption(draft.notes), true));
    if (beforeSuggestion) task.value = draft.task;
    showSuggestionActions();
  }
  apply.onclick = () => {
    if (!draft || request || beforeSuggestion) return;
    const addedNotes = Boolean(draft.notes && !noteBox().checked);
    beforeSuggestion = {mode: mode.value, task: task.value, addedNotes};
    mode.value = draft.mode;
    task.value = draft.task;
    if (addedNotes) {
      noteBox().checked = true;
      filterFields();
    }
    showSuggestionActions();
    updateBrief();
    if (draft.mode === "workbook" && !recipient.value.trim()) recipient.focus();
    else task.focus();
  };
  undo.onclick = () => {
    restoreSuggestion();
    refreshSuggestion();
    updateBrief();
    apply.focus();
  };
  function briefIssue(brief) {
    if (!brief) return "";
    if (!brief.task) return "Describe the purpose or requested work.";
    if (brief.mode !== "workbook") return "";
    if (!brief.return_to || !brief.channel) return "Enter who should receive the workbook and how to return it.";
    if (!deadline.validity.valid) return "Choose a valid return date.";
    if (!brief.fields.length) return "Select at least one required workbook field.";
    return "";
  }
  function refreshBrief() {
    const brief = readBrief(), issue = briefIssue(brief);
    instructions.hidden = !result;
    instructions.disabled = Boolean(request);
    el("handoff-separate").hidden = Boolean(brief);
    el("handoff-brief").hidden = !brief;
    el("handoff-return").hidden = brief?.mode !== "workbook";
    const names = [];
    for (const [sheet, columns] of Object.entries(result?.response_fields ?? {})) {
      const captions = Object.keys(columns).filter(key => brief?.fields?.includes(key)).map(key => columns[key]);
      if (captions.length) names.push(sheet + " · " + captions.map(workbookCaption).join(", "));
    }
    el("handoff-required").textContent = names.join(" / ");
    el("handoff-brief-status").textContent = issue;
    return !issue;
  }
  function updateBrief() {
    resetDownload();
    setStatus();
    const valid = refreshBrief();
    create.disabled = Boolean(request) || !result || !selected.size || !valid;
  }
  instructions.oninput = instructions.onchange = event => {
    // Searching the list is a view change. Keep the draft and both downloads.
    if (event.target === fieldSearch || event.target === chosenOnly) {
      filterFields();
      return;
    }
    if (fields.contains(event.target)) filterFields();
    if (event.target === mode) {
      const nextMode = mode.value;
      restoreSuggestion();
      mode.value = nextMode;
      refreshSuggestion();
    } else if (event.target === task || event.target === noteBox()) {
      // A manual edit takes ownership. Never rewrite it on a language or shortlist change.
      beforeSuggestion = undefined;
      showSuggestionActions();
    }
    updateBrief();
  };
  function refreshControls() {
    const busy = Boolean(request), rows = result?.candidates ?? [];
    review.disabled = busy || !Number(el("pdf-create").dataset.selected);
    review.textContent = request?.kind === "preview" ? "Reviewing saved candidates…" : "Review handoff candidates";
    passers.disabled = busy || !rows.some(item => item.suggested && item.selectable && !selected.has(item.candidate_id));
    clear.disabled = busy || !selected.size;
    create.disabled = !refreshBrief() || busy || !result || !selected.size;
    create.textContent = request?.kind === "export" ? "Creating Wet Lab Handoff package…" : "Create Wet Lab Handoff package";
    for (const [item, box] of boxes) {
      box.checked = selected.has(item.candidate_id);
      box.disabled = busy || !item.selectable;
    }
    count.replaceChildren();
    if (result) {
      const { total, suggested, incomplete, blocked } = result.counts;
      let outside = selected.size;
      for (const item of matches) if (selected.has(item.candidate_id)) outside--;
      for (const text of [
        selected.size === 1 ? "1 selected candidate" : `${selected.size} selected candidates`,
        matches.length === 1 ? "1 visible record" : `${matches.length} visible records`,
        suggested === 1 ? "1 suggested passer" : `${suggested} suggested passers`,
        incomplete === 1 ? "1 incomplete record" : `${incomplete} incomplete records`,
        blocked === 1 ? "1 blocked design" : `${blocked} blocked designs`,
        total === 1 ? "1 total candidate" : `${total} total candidates`,
      ]) count.append(node("span", text));
      if (outside) count.append(node("span", outside + " selected outside the filter"));
    }
  }
  function cancelRequest() {
    request?.controller.abort();
    request = undefined;
  }
  function resetReview(message = "") {
    cancelRequest();
    result = undefined;
    selected.clear();
    byId.clear();
    boxes.clear();
    matches = [];
    clearFilters();
    run.length = 1;
    filters.hidden = el("handoff-no-match").hidden = el("handoff-pages").hidden = true;
    updateSummary();
    table.replaceChildren();
    wrap.hidden = true;
    resetDownload();
    setStatus(message);
    refreshControls();
  }
  function clearFilters() {
    search.value = run.value = selection.value = "";
    incomplete.checked = missing.checked = false;
    start = 0;
  }
  function prepareFilters() {
    for (const id of result.runs) {
      const files = result.run_files?.[id];
      const option = node("option", [files?.name, files?.target, id].filter(Boolean).join(" · "), true);
      option.value = id;
      run.append(option);
    }
    for (const [order, item] of result.candidates.entries()) {
      item.order = order;
      byId.set(item.candidate_id, item);
      item.searchText = fold([item.candidate_id, item.example_id, item.run_id, item.original_run_id,
        item.original_run_name, item.disease, item.target, item.entry_id, item.target_chain, item.original_structure].join(" "));
    }
    filters.hidden = !result.candidates.length;
    applyFilters();
  }
  function applyFilters() {
    if (!result) return;
    const terms = fold(search.value.trim()).split(/\s+/).filter(Boolean);
    const runId = run.value, kind = selection.value;
    const onlyIncomplete = incomplete.checked, onlyMissing = missing.checked;
    matches = result.candidates.filter(item => {
      if (runId && runId !== item.run_id) return false;
      if (kind === "selected" && !selected.has(item.candidate_id)) return false;
      if (kind === "unselected" && selected.has(item.candidate_id)) return false;
      if (kind === "blocked" && item.selectable) return false;
      if (onlyIncomplete && item.completeness !== "incomplete") return false;
      if (onlyMissing && !item.missing_files?.length && !result.run_files?.[item.run_id]?.missing.length) return false;
      return terms.every(term => item.searchText.includes(term));
    });
    if (start >= matches.length) start = Math.max(0, Math.ceil(matches.length / pageSize) - 1) * pageSize;
    render();
  }
  function selectionChanged() {
    resetDownload();
    setStatus();
    updateSummary();
    if (selection.value === "selected" || selection.value === "unselected") applyFilters();
    else refreshControls();
  }
  search.oninput = run.onchange = selection.onchange = incomplete.onchange = missing.onchange = () => {
    start = 0;
    applyFilters();
  };
  el("handoff-reset").onclick = () => { clearFilters(); applyFilters(); };
  previous.onclick = () => { start -= pageSize; render(); };
  next.onclick = () => { start += pageSize; render(); };
  function render() {
    el("handoff-no-match").hidden = !result.candidates.length || Boolean(matches.length);
    el("handoff-pages").hidden = matches.length <= pageSize;
    previous.disabled = !start;
    next.disabled = start + pageSize >= matches.length;
    el("handoff-page").textContent = `Page ${start / pageSize + 1} of ${Math.ceil(matches.length / pageSize)}`;
    wrap.hidden = !matches.length;
    wrap.scrollTop = 0;
    const old = new Map(boxes);
    boxes.clear();
    const rows = [];
    for (const item of matches.slice(start, start + pageSize)) {
      if (old.has(item)) {
        const box = old.get(item);
        boxes.set(item, box);
        rows.push(box.closest("tr"));
        continue;
      }
      const row = node("tr");
      row.dataset.blocked = String(!item.selectable);
      const box = node("input");
      box.type = "checkbox";
      box.value = item.candidate_id;
      box.setAttribute("aria-label", "Include candidate " + item.candidate_id);
      box.disabled = !item.selectable;
      box.addEventListener("change", () => {
        if (box.checked) selected.add(item.candidate_id);
        else selected.delete(item.candidate_id);
        selectionChanged();
      });
      boxes.set(item, box);
      addCell(row, box);
      addCell(row, node("strong", item.example_id, true), node("small", item.original_run_name, true),
        node("small", item.candidate_id, true));
      addCell(row, node("strong", item.target || item.entry_id || "Not recorded", Boolean(item.target || item.entry_id)),
        node("small", item.disease, true), node("small", [item.entry_id, item.target_chain].filter(Boolean).join(" / "), true));
      addCell(row, node("span", item.modality || "Not recorded"), node("small", item.designed_chains, true),
        detail("Molecular components", item.components));
      const identity = {verified: "Verified identity", blocked: "Blocked candidate"}[item.identity_status];
      addCell(row, badge(item.identity_status, identity), node("small", item.identity_basis, true),
        node("small", item.identity_blocker, true));
      const metricCell = addCell(row);
      for (const metric of item.metrics) {
        metricCell.append(badge(metric.status), node("small", metric.source, true));
        if (metric.blocker) metricCell.append(node("small", metric.blocker, true));
      }
      metricCell.append(detail("Recorded generation and evaluation metrics", item.metrics));
      const refoldCell = addCell(row, badge(item.refold_status));
      for (const method of item.refolds) {
        const verdict = node("div");
        verdict.append(node("span", method.method + " ", true), badge(method.verdict));
        refoldCell.append(verdict);
      }
      refoldCell.append(detail("Refold measurements and criteria", item.refolds));
      addCell(row, badge(item.screen_status), detail("Screening records and method evidence", [
        ...item.evidence, ...(result.run_evidence?.[item.run_id] ?? []),
      ]));
      const statusCode = item.experimental.status;
      addCell(row, node("span", item.experimental.scope),
        node("small", statusCode === "not_recorded" ? "Not recorded" : statusCode, statusCode !== "not_recorded"),
        detail("Recorded experimental evidence", item.experimental));
      const completeness = addCell(row, badge(item.completeness));
      if (item.gaps.length) completeness.append(detail("Evidence gaps", item.gaps.join("\n")));
      const absent = [...(result.run_files?.[item.run_id]?.missing ?? []), ...(item.missing_files ?? [])];
      if (absent.length) completeness.append(detail("Missing or unavailable files", absent.join("\n")));
      completeness.append(detail("Available package files", { design: item.selectable ? item.design_file : null,
        inputs: item.available_inputs, refolds: item.artifacts, components: item.components.map(component => ({
          chain: component.chain, sequence: component.sequence_file, chemistry: component.chemistry_file,
        })) }));
      rows.push(row);
    }
    window.gameRecords.showRows(table, rows);
    refreshControls();
  }
  async function post(path, data, current) {
    const response = await fetch(path, {
      method: "POST", headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
      body: JSON.stringify(data), signal: current.controller.signal,
    });
    if (!response.ok) {
      const error = new Error((await response.json()).error || "The wet lab handoff could not be prepared.");
      error.status = response.status;
      throw error;
    }
    return response;
  }
  review.onclick = async () => {
    const { runs } = settings();
    if (request || !runs.length) return;
    resetReview();
    const current = request = { kind: "preview", controller: new AbortController() };
    setStatus("Reading saved designs and recorded evidence…");
    refreshControls();
    try {
      const response = await post("/api/wet-lab-handoff/preview", { runs }, current);
      const value = await response.json();
      if (request !== current) return;
      result = value;
      prepareFields();
      prepareFilters();
      setStatus(value.candidates.length ? "Review the candidate evidence and choose molecules to include." : "No generated candidates were found in the selected runs.");
    } catch (error) {
      if (request === current) setStatus(error.message || "The candidate review could not be prepared.", true);
    } finally {
      if (request === current) { request = undefined; refreshControls(); }
    }
  };
  passers.onclick = () => {
    if (!result || request) return;
    for (const item of result.candidates) if (item.suggested && item.selectable) selected.add(item.candidate_id);
    selectionChanged();
  };
  clear.onclick = () => {
    selected.clear();
    selectionChanged();
  };
  create.onclick = async () => {
    if (!result || request || !selected.size) return;
    const brief = readBrief();
    if (briefIssue(brief)) { updateBrief(); return; }
    const data = { ...settings(), candidates: [...selected], archive_revision: result.archive_revision };
    if (brief) data.brief = brief;
    const current = request = { kind: "export", controller: new AbortController() };
    resetDownload();
    setStatus("Building the shortlist, printable summary and full generation report…");
    refreshControls();
    try {
      const response = await post("/api/wet-lab-handoff", data, current);
      const zip = await response.blob();
      if (request !== current) return;
      if (zip.type !== "application/zip") throw new Error("No wet lab handoff ZIP received.");
      const submission = await submissionNote(zip, response.headers.get("X-Handoff-Note"));
      if (request !== current) return;
      if (submission) {
        noteDownload.href = noteURL = URL.createObjectURL(submission.file);
        noteDownload.hreflang = message.lang = data.language;
        message.value = submission.text;
        note.hidden = false;
      }
      download.href = zipURL = URL.createObjectURL(zip);
      download.hreflang = data.language;
      download.hidden = false;
      setStatus("Wet Lab Handoff package ready · " + Math.ceil(zip.size / 1024) + " KiB");
      if (!el("pdf").hidden) download.focus();
    } catch (error) {
      if (request !== current) return;
      if (error.status === 409 || error.status === 404) resetReview();
      setStatus(error.message || "The wet lab handoff could not be prepared.", true);
    } finally {
      if (request === current) { request = undefined; refreshControls(); }
    }
  };
  function runsChanged() {
    const hadReview = Boolean(result || request);
    // A different set of runs must never inherit another recipient's destination.
    beforeSuggestion = undefined;
    mode.value = task.value = recipient.value = channel.value = deadline.value = extras.value = "";
    fields.replaceChildren();
    resetReview(hadReview ? "Review handoff candidates for the current saved runs." : "");
  }
  window.addEventListener("game-pdf-runs", runsChanged);
  window.addEventListener("game-saved-archive", runsChanged);
  window.addEventListener("game-language-change", () => {
    // Detached summary rows missed this translation pass.
    summaries = new WeakMap();
    for (const field of fields.querySelectorAll("[data-workbook-caption]")) {
      field.textContent = workbookCaption(field.dataset.workbookCaption);
    }
    if (result) filterFields();
    const previousTask = task.value;
    refreshSuggestion();
    if (task.value !== previousTask) {
      if (request?.kind === "export") cancelRequest();
      resetDownload();
      setStatus();
      refreshControls();
    } else refreshBrief();
  });
  window.addEventListener("game-pdf-options", () => {
    if (request?.kind === "export") cancelRequest();
    if (zipURL) setStatus("");
    resetDownload();
    refreshControls();
  });
  window.addEventListener("pagehide", () => { cancelRequest(); resetDownload(); });
  refreshControls();
};
