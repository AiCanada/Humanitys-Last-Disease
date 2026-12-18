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
  let ready = false;
  let edited = false;
  let loading = 0;
  let locked = false;
  let revision = 0;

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

  function appendRow(values = {}) {
    const row = element("benchmark-row").content.firstElementChild.cloneNode(true);
    for (const key of fields) input(row, key).value = values[key] ?? "";
    renderRate(row);
    list.append(row);
    return row;
  }

  function numberRows() {
    element("benchmark-count").textContent = "(" + list.childElementCount + ")";
    Array.from(list.children).forEach((row, index) => {
      const label = "Benchmark " + (index + 1);
      row.querySelector("legend").textContent = label;
      row.querySelector("[data-remove-benchmark]").setAttribute("aria-label", "Remove benchmark " + (index + 1));
      const help = row.querySelector(".input-help");
      help.id = "benchmark-format-" + index;
      input(row, "targets").setAttribute("aria-describedby", help.id);
    });
  }

  function populate(settings) {
    ++revision;
    enabled.checked = settings.enabled;
    undo.hidden = true;
    undo.onclick = null;
    list.replaceChildren();
    for (const row of settings.rows) appendRow(row);
    numberRows();
    ready = true;
    controls.disabled = locked;
    check.disabled = false;
    retry.hidden = true;
    feedback("benchmark-status", "");
    feedback("generation-report-status", "");
  }

  async function activate(jump) {
    if (ready || loading || locked) return;
    const current = ++revision;
    loading = current;
    retry.hidden = true;
    feedback("generation-report-status", "Loading comparison benchmarks…");
    try {
      const response = await request(endpoint);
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

  function fromWorkflow() {
    const container = section.querySelector("[data-report-fields]");
    const columns = fields.map(key => Array.from(container.querySelectorAll('[name="benchmark_' + key + '"]')));
    return {
      enabled: Boolean(container.querySelector('[name="generation_pdf"]')),
      rows: columns[0].map((_, i) => Object.fromEntries(fields.map((key, j) => [key, columns[j][i].value]))),
    };
  }

  function sync(field) {
    if (!section) return;
    const container = section.querySelector("[data-report-fields]");
    // A single keystroke need only update one value, even for a long list.
    if (field?.name.startsWith("benchmark_")) {
      const index = Array.prototype.indexOf.call(list.children, field.closest("[data-benchmark]"));
      const existing = container.querySelectorAll('[name="' + field.name + '"]')[index];
      if (existing) {
        existing.value = field.value;
        return;
      }
    }
    const doc = section.ownerDocument;
    const values = doc.createDocumentFragment();
    function hidden(name, value) {
      const field = doc.createElement("input");
      field.type = "hidden";
      field.name = name;
      field.value = value;
      values.append(field);
    }
    // Keep the marker even for an empty list. Otherwise the server restores
    // the default benchmark instead of accepting an intentional removal.
    hidden("report_editor", "yes");
    if (enabled.checked) hidden("generation_pdf", "yes");
    const rows = readRows();
    for (const row of rows) {
      for (const key of fields) hidden("benchmark_" + key, row[key]);
    }
    container.replaceChildren(values);
    const count = rows.length;
    section.querySelector("[data-report-summary]").textContent = enabled.checked
      ? "Generation PDF enabled · " + (count ? count + (count === 1 ? " benchmark" : " benchmarks") : "No comparisons")
      : "Generation PDF off";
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
    const row = appendRow();
    numberRows();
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
    numberRows();
    changed();
    undo.hidden = false;
    undo.onclick = () => {
      list.insertBefore(row, list.children[index] || null);
      undo.hidden = true;
      undo.onclick = null;
      numberRows();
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
    if (!edited) populate(fromWorkflow());
    else sync();
    feedback("generation-report-status", "");
    const notice = section.querySelector("[data-report-error]");
    const error = (window.gameLocale?.original(notice) ?? notice?.textContent)?.trim();
    if (error) {
      comparison.open = true;
      feedback("benchmark-status", error, true);
    }
    section.querySelector("[data-open-pdf]").onclick = () => shortcut.click();
  }

  return { activate, connect, resetDraft };
};
