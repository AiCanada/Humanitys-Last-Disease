// Candidate review shares the saved-run and PDF settings with the existing exporter.
// Each download has its own selection, request and object URL.
window.createWetLabHandoff = () => {
  const el = id => document.getElementById(id);
  const review = el("handoff-preview"), passers = el("handoff-passers"), clear = el("handoff-clear");
  const create = el("handoff-create"), download = el("handoff-download"), status = el("handoff-status");
  const table = el("handoff-candidates"), wrap = el("handoff-table-wrap"), count = el("handoff-count");
  const selected = new Set();
  let result, request, zipURL;
  const boxes = new Map();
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
  function badge(value) {
    const item = node("span", labels[value] || value || "Not recorded");
    item.className = "handoff-state";
    item.dataset.status = value;
    return item;
  }
  function detail(caption, data) {
    const item = node("details");
    item.append(node("summary", caption), node("pre", typeof data === "string" ? data : JSON.stringify(data, null, 2), true));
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
    zipURL = undefined;
    download.hidden = true;
    download.removeAttribute("href");
  }
  function refreshControls() {
    const busy = Boolean(request), rows = result?.candidates ?? [];
    review.disabled = busy || !settings().runs.length;
    review.textContent = request?.kind === "preview" ? "Reviewing saved candidates…" : "Review handoff candidates";
    passers.disabled = busy || !rows.some(item => item.suggested && !selected.has(item.candidate_id));
    clear.disabled = busy || !selected.size;
    create.disabled = busy || !result || !selected.size;
    create.textContent = request?.kind === "export" ? "Creating Wet Lab Handoff package…" : "Create Wet Lab Handoff package";
    for (const item of rows) {
      const box = boxes.get(item.candidate_id);
      if (box) {
        box.checked = selected.has(item.candidate_id);
        box.disabled = busy || !item.selectable;
      }
    }
    count.replaceChildren();
    if (result) {
      const { total, suggested, incomplete, blocked } = result.counts;
      for (const text of [`${selected.size} selected candidates`, `${suggested} suggested passers`, `${incomplete} incomplete records`,
        `${blocked} blocked designs`, `${total} total candidates`]) count.append(node("span", text));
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
    boxes.clear();
    table.replaceChildren();
    wrap.hidden = true;
    resetDownload();
    setStatus(message);
    refreshControls();
  }
  function render() {
    const fragment = document.createDocumentFragment();
    for (const item of result.candidates) {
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
        resetDownload();
        setStatus();
        refreshControls();
      });
      boxes.set(item.candidate_id, box);
      addCell(row, box);
      addCell(row, node("strong", item.example_id, true), node("small", item.original_run_name, true),
        node("small", item.candidate_id, true));
      addCell(row, node("strong", item.target || item.entry_id || "Not recorded", Boolean(item.target || item.entry_id)),
        node("small", item.disease, true), node("small", [item.entry_id, item.target_chain].filter(Boolean).join(" / "), true));
      addCell(row, node("span", item.modality || "Not recorded"), node("small", item.designed_chains, true),
        detail("Molecular components", item.components));
      addCell(row, badge(item.identity_status), node("small", item.identity_basis, true), node("small", item.identity_blocker, true));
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
      addCell(row, node("span", item.experimental.scope), node("small", item.experimental.status, true),
        detail("Recorded experimental evidence", item.experimental));
      const completeness = addCell(row, badge(item.completeness));
      if (item.gaps.length) completeness.append(detail("Evidence gaps", item.gaps.join("\n")));
      completeness.append(detail("Available package files", { design: item.selectable ? item.design_file : null,
        inputs: item.available_inputs, refolds: item.artifacts, components: item.components.map(component => ({
          chain: component.chain, sequence: component.sequence_file, chemistry: component.chemistry_file,
        })) }));
      fragment.append(row);
    }
    table.replaceChildren(fragment);
    wrap.hidden = !result.candidates.length;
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
      render();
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
    resetDownload();
    setStatus();
    refreshControls();
  };
  clear.onclick = () => {
    selected.clear();
    resetDownload();
    setStatus();
    refreshControls();
  };
  create.onclick = async () => {
    if (!result || request || !selected.size) return;
    const data = { ...settings(), candidates: [...selected], archive_revision: result.archive_revision };
    const current = request = { kind: "export", controller: new AbortController() };
    resetDownload();
    setStatus("Building the workbook, molecular files, evidence and full generation PDF…");
    refreshControls();
    try {
      const response = await post("/api/wet-lab-handoff", data, current);
      const zip = await response.blob();
      if (request !== current) return;
      if (zip.type !== "application/zip") throw new Error("No wet lab handoff ZIP received.");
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
    resetReview(hadReview ? "Review handoff candidates for the current saved runs." : "");
  }
  window.addEventListener("game-pdf-runs", runsChanged);
  window.addEventListener("game-saved-archive", runsChanged);
  window.addEventListener("game-pdf-options", () => {
    if (request?.kind === "export") cancelRequest();
    if (zipURL) setStatus("");
    resetDownload();
    refreshControls();
  });
  window.addEventListener("pagehide", () => { cancelRequest(); resetDownload(); });
  refreshControls();
};
