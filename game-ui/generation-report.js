// Settings for the current workflow only. The saved-run PDF builder owns a
// separate form, selection, layout and download in records.js.
window.createGenerationReport = ({ element, node, request, feedback }) => {
  const endpoint = "/api/generation-report";
  const form = element("generation-report-form");
  const controls = element("generation-report-controls");
  const enabled = element("generation-pdf");
  const comparison = element("comparison-benchmarks");
  const list = element("benchmark-list");
  const add = element("add-benchmark");
  const undo = element("undo-benchmark");
  const check = element("validate-benchmarks");
  const retry = element("reload-report");
  const shortcut = element("workflow-pdf");
  const downloads = element("generation-downloads");
  const fields = ["name", "method", "passed", "total", "source", "targets"];
  const input = (row, key) => row.querySelector('[name="benchmark_' + key + '"]');
  let section = null;
  let defaults = null;
  let defaultRequest;
  let ready = false;
  let edited = false;
  let loading = 0;
  let locked = false;
  let revision = 0;
  let mirrors = new WeakMap();
  const linked = new WeakSet();

  function bindReport(workflow) {
    if (linked.has(workflow)) return;
    linked.add(workflow);
    // Only the hidden report fields are submitted. The inline checkbox
    // edits the same setting as the PDF tab without posting a second value.
    const panel = section;
    const label = panel.ownerDocument.createElement("label");
    const toggle = panel.ownerDocument.createElement("input");
    toggle.type = "checkbox";
    toggle.id = "workflow-generation-pdf";
    label.append(toggle, "Create and export a generation PDF");
    panel.classList.add("ticks");
    panel.querySelector("[data-report-summary]").replaceWith(label);
    panel.querySelector("[data-open-pdf]").remove();
    toggle.oninput = () => {
      if (panel !== section || locked) return;
      enabled.checked = toggle.checked;
      changed(enabled);
    };
    // Capture the current interface language at submission. Merely changing
    // languages must never edit the saved benchmark rows or trigger a POST.
    workflow.addEventListener("formdata", event => {
      if (event.formData.has("generation_pdf")) {
        event.formData.set("report_language", document.documentElement.lang);
      }
    });
  }

  function readRows() {
    return Array.from(list.children, row =>
      Object.fromEntries(fields.map(key => [key, input(row, key).value])));
  }

  function renderRate(row) {
    const passed = input(row, "passed").value.trim();
    const total = input(row, "total").value.trim();
    const counts = /^\d{1,9}$/.test(passed) && /^\d{1,9}$/.test(total) && Number(total) > 0;
    row.querySelector("output").value = counts && Number(passed) <= Number(total)
      ? (100 * Number(passed) / Number(total)).toFixed(1) + "% passed" : "";
  }

  function appendRow(parent, values = {}, columns, index) {
    const row = element("benchmark-row").content.firstElementChild.cloneNode(true);
    for (const key of fields) {
      const control = input(row, key);
      const hidden = columns?.[key][index];
      if (hidden) mirrors.set(control, hidden);
      control.value = hidden?.value ?? values[key] ?? "";
    }
    renderRate(row);
    parent.append(row);
    return row;
  }

  function numberRows(start = 0) {
    element("benchmark-count").textContent = "(" + list.childElementCount + ")";
    for (let index = start; index < list.childElementCount; index++) {
      const row = list.children[index];
      const label = "Benchmark " + (index + 1);
      row.querySelector("legend").textContent = label;
      row.querySelector("[data-remove-benchmark]").setAttribute("aria-label", "Remove benchmark " + (index + 1));
      const help = row.querySelector(".input-help");
      help.id = "benchmark-format-" + index;
      input(row, "targets").setAttribute("aria-describedby", help.id);
    }
  }

  function populate(settings) {
    ++revision;
    undo.hidden = true;
    undo.onclick = null;
    const rows = document.createDocumentFragment();
    if (settings) {
      enabled.checked = settings.enabled;
      for (const values of settings.rows) appendRow(rows, values);
    } else {
      const container = section.querySelector("[data-report-fields]");
      enabled.checked = Boolean(container.querySelector('[name="generation_pdf"]'));
      const columns = Object.fromEntries(fields.map(key =>
        [key, container.querySelectorAll('[name="benchmark_' + key + '"]')]));
      for (let i = 0; i < columns.name.length; i++) appendRow(rows, {}, columns, i);
    }
    list.replaceChildren(rows);
    numberRows();
    ready = true;
    controls.disabled = locked;
    check.disabled = false;
    retry.hidden = true;
    feedback("benchmark-status", "");
    feedback("generation-report-status", "");
  }

  function loadDefaults() {
    return defaultRequest ??= request(endpoint).catch(error => {
      defaultRequest = undefined;
      throw error;
    });
  }

  function preload() {
    // Cache just the launcher's defaults. Never populate or reset a working form here.
    if (!ready && !locked) void loadDefaults().catch(() => {});
  }

  async function activate(jump) {
    if (ready || loading || locked) return;
    const current = ++revision;
    loading = current;
    retry.hidden = true;
    feedback("generation-report-status", "Loading comparison benchmarks…");
    try {
      const response = await loadDefaults();
      if (current !== revision) return;
      defaults = response;
      populate(defaults);
      if (jump && form.contains(element(jump)) && !element("pdf").hidden &&
          !form.contains(document.activeElement)) element(jump).focus({ preventScroll: true });
    } catch (error) {
      if (current !== revision) return;
      retry.hidden = false;
      feedback("generation-report-status", error.message, true);
    } finally {
      if (loading === current) loading = 0;
    }
  }

  function sync(field) {
    if (!section) return;
    // Pair controls once per form or structural edit, never scan rows while typing.
    const existing = mirrors.get(field);
    if (existing && section.contains(existing)) {
      existing.value = field.value;
      return;
    }
    const container = section.querySelector("[data-report-fields]");
    const doc = section.ownerDocument;
    const values = doc.createDocumentFragment();
    function hidden(name, value) {
      const field = doc.createElement("input");
      field.type = "hidden";
      field.name = name;
      field.value = value;
      values.append(field);
      return field;
    }
    // Keep the marker even for an empty list. Otherwise the server restores
    // the default benchmark instead of accepting an intentional removal.
    hidden("report_editor", "yes");
    if (enabled.checked) hidden("generation_pdf", "yes");
    for (const row of list.children) {
      for (const key of fields) {
        const control = input(row, key);
        mirrors.set(control, hidden(control.name, control.value));
      }
    }
    container.replaceChildren(values);
    section.querySelector("#workflow-generation-pdf").checked = enabled.checked;
  }

  function changed(field) {
    edited = true;
    ++revision;
    check.disabled = false;
    feedback("benchmark-status", "");
    const notice = section?.querySelector("[data-report-error]");
    if (notice) {
      notice.hidden = true;
      if (element("workflow-status").textContent === notice.textContent.trim()) feedback("workflow-status", "");
    }
    sync(field);
  }
  form.addEventListener("input", event => {
    const row = event.target.closest("[data-benchmark]");
    if (event.target.name === "benchmark_source" && event.target.value.includes("\n")) {
      event.target.value = event.target.value.replaceAll("\n", " ");
    }
    if (row && ["benchmark_passed", "benchmark_total"].includes(event.target.name)) renderRate(row);
    changed(event.target);
  });
  add.onclick = () => {
    const row = appendRow(list);
    numberRows(list.childElementCount - 1);
    changed();
    input(row, "name").focus();
  };
  list.addEventListener("click", event => {
    const remove = event.target.closest("[data-remove-benchmark]");
    if (!remove) return;
    const row = remove.closest("[data-benchmark]");
    const index = Array.prototype.indexOf.call(list.children, row);
    const neighbor = row.nextElementSibling || row.previousElementSibling;
    row.remove();
    numberRows(index);
    changed();
    undo.hidden = false;
    undo.onclick = () => {
      list.insertBefore(row, list.children[index] || null);
      undo.hidden = true;
      undo.onclick = null;
      numberRows(index);
      changed();
      input(row, "name").focus();
    };
    (neighbor ? input(neighbor, "name") : add).focus();
  });
  retry.onclick = () => activate("generation-pdf");
  form.addEventListener("submit", async event => {
    event.preventDefault();
    if (controls.disabled || check.disabled) return;
    const current = ++revision;
    const rows = readRows();
    check.disabled = true;
    feedback("benchmark-status", "Checking benchmarks…");
    try {
      await request(endpoint, { body: { rows } });
      if (current !== revision) return;
      feedback("benchmark-status", rows.length ? "Benchmarks are valid." : "Only the new run will appear in the report.");
    } catch (error) {
      if (current !== revision) return;
      feedback("benchmark-status", error.message, true);
    } finally {
      if (current === revision) check.disabled = false;
    }
  });

  function showDownloads(page) {
    downloads.replaceChildren();
    for (const source of page?.querySelectorAll("a[download]") || []) {
      const path = source.getAttribute("href");
      if (!/^\/workflow\/live\/(?:[a-f0-9]{32}\/)?structure\/report\/[a-f0-9]{32}$/.test(path)) continue;
      const label = window.gameLocale?.original(source) ?? source.textContent;
      const link = node("a", label.trim(), "action primary");
      link.href = path;
      link.download = source.download;
      downloads.append(link);
    }
    downloads.hidden = !downloads.childElementCount;
  }

  function cancelPending() {
    // A late request must not replace another page's defaults or status.
    ++revision;
    loading = 0;
    check.disabled = false;
    feedback("benchmark-status", "");
  }

  function resetDraft() {
    cancelPending();
    ready = edited = enabled.checked = comparison.open = false;
    undo.hidden = retry.hidden = true;
    undo.onclick = null;
    controls.disabled = true;
    list.replaceChildren();
    numberRows();
    feedback("generation-report-status", "");
  }

  function connect(workflow, open) {
    mirrors = new WeakMap();
    section = workflow?.querySelector("[data-report-settings]");
    showDownloads(open ? element("workflow-frame").contentDocument : null);
    element("report-longevity").hidden = open;
    locked = open && !section;
    controls.disabled = locked || !ready;
    shortcut.dataset.jump = locked ? "generation-report-title" : "generation-pdf";
    if (!open) {
      // Each workflow starts with its own defaults or launcher-supplied rows.
      resetDraft();
      if (defaults) populate(defaults);
      else if (!element("pdf").hidden) void activate();
      return;
    }
    if (locked) {
      cancelPending();
      feedback("generation-report-status", downloads.hidden
        ? "Report settings are editable at setup and final review." : "Download the report before closing the workflow.");
      return;
    }
    bindReport(workflow);
    if (!edited) {
      populate();
      section.querySelector("#workflow-generation-pdf").checked = enabled.checked;
    } else sync();
    feedback("generation-report-status", "");
    const notice = section.querySelector("[data-report-error]");
    const error = (window.gameLocale?.original(notice) ?? notice?.textContent)?.trim();
    if (error) {
      comparison.open = true;
      feedback("benchmark-status", error, true);
    }
  }

  return { activate, connect, resetDraft, preload };
};
