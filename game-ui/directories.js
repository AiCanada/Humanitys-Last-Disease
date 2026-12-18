// One draft belongs to Structures. The embedded setup page receives just the
// two destination paths, never the search text, file listing or saved reports.
window.createStructureDirectories = ({ element, request, feedback, node, button }) => {
  const panel = element("structure-directories");
  const form = element("directory-form");
  const output = element("output-directory");
  const download = element("download-directory");
  const follow = element("follow-output");
  const archive = element("generation-archive");
  const search = element("output-search");
  const entries = element("output-entries");
  const history = element("directory-history");
  const reports = element("directory-reports");
  const shortcut = element("workflow-directories");
  const read = body => request("/api/directories", { body });
  let section = null;
  let edited = false;
  let listed = false;
  let revision = 0;
  let pendingPick = null;
  let reportRequest = 0;
  let previewTimer;

  function validateOutput() {
    const message = "Enter an output directory.";
    output.setCustomValidity(output.value.trim() ? "" : window.gameLocale?.translate(message) ?? message);
  }
  window.addEventListener("game-language-change", validateOutput);

  function sync() {
    const path = output.value.trim();
    validateOutput();
    if (follow.checked && download.value !== output.value) download.value = output.value;
    const downloads = download.value.trim();
    if (output.title !== path) output.title = path;
    if (download.title !== downloads) download.title = downloads;
    if (!section) return;
    const destination = downloads || path;
    const out = section.querySelector('[name="out_dir"]');
    const dest = section.querySelector('[name="download_dir"]');
    if (out.value !== path) out.value = path;
    if (dest.value !== destination) dest.value = destination;
    section.querySelector("[data-directory-summary]").textContent = !path ? "Choose an output directory." :
      path === destination ? "Output and downloads use " + path + "." :
        "Output goes to " + path + ". Downloads go to " + destination + ".";
  }

  function resetHistory() {
    ++reportRequest;
    history.open = false;
    reports.replaceChildren();
    feedback("directory-history-status", "");
  }

  history.addEventListener("toggle", async () => {
    const current = ++reportRequest;
    if (!history.open) return;
    const path = output.value.trim();
    if (!path) {
      feedback("directory-history-status", "Enter an output directory first.", true);
      return;
    }
    reports.replaceChildren();
    feedback("directory-history-status", "Reading saved results…");
    try {
      const data = await read({ out_dir: path, history_only: true });
      if (current !== reportRequest) return;
      const content = document.createDocumentFragment();
      for (const { label, lines } of data.reports) {
        if (label) content.append(node("h3", label));
        for (const line of lines) content.append(node("p", line));
      }
      reports.append(content);
      feedback("directory-history-status", data.reports.length ? "" : "No saved results in this folder.");
    } catch (error) {
      if (current === reportRequest) feedback("directory-history-status", error.message, true);
    }
  });

  function render(data) {
    const prefix = data.out_dir.endsWith("/") ? data.out_dir : data.out_dir + "/";
    const rows = data.entries.map(({ kind, path }) => {
      const item = node("li", "");
      const row = button("", () => browse(path), "output-entry");
      row.dataset.kind = kind;
      row.title = path;
      row.disabled = output.disabled;
      const parent = kind === "parent";
      const name = !parent && path.startsWith(prefix) ? path.slice(prefix.length) : path;
      const icon = node("canvas", "", "icon");
      icon.setAttribute("aria-hidden", "true");
      window.previewArt.drawIcon(icon, kind === "file" ? "document" : "folder");
      row.append(icon, node("span", parent ? ".. " + path : name));
      row.setAttribute("aria-label", (parent ? "Parent folder " : kind === "dir" ? "Folder " : "File ") + path);
      if (kind === "file") row.setAttribute("aria-pressed", String(path === data.selected));
      item.append(row);
      return item;
    });
    entries.replaceChildren(...rows);
    entries.scrollTop = 0;
    // The optional selected path is a separate sentence and can contain
    // periods, spaces and even a word that matches a translatable label.
    const suffix = data.selected ? data.hint.indexOf(" Selected ") : -1;
    feedback("output-status", suffix < 0 ? data.hint : data.hint.slice(0, suffix));
    if (suffix >= 0) element("output-status").append(node("span", data.hint.slice(suffix)));
  }

  // A slow search must never undo a newer path, selection or workflow step.
  async function browse(pick = "", preview = false) {
    clearTimeout(previewTimer);
    const current = ++revision;
    const path = output.value.trim();
    if (!path) return;
    const destination = follow.checked ? "" : download.value.trim();
    const query = search.value;
    if (pick) pendingPick = current;
    if (!preview) {
      listed = true;
      feedback("output-status", "Reading folder…");
      entries.setAttribute("aria-busy", "true");
    }
    try {
      const data = await read({ out_dir: path, download_dir: destination, query, pick, paths_only: preview });
      if (current !== revision) return;
      archive.value = data.generation_archive;
      if (preview) return;
      if (pick) {
        if (data.out_dir !== path) resetHistory();
        edited = true;
      }
      output.value = data.out_dir;
      if (follow.checked || destination === download.value.trim()) {
        download.value = data.download_dir;
        follow.checked = data.out_dir === data.download_dir;
      }
      if (search.value === query) search.value = data.query;
      sync();
      render(data);
    } catch (error) {
      if (current !== revision) return;
      listed = false;
      feedback("output-status", error.message, true);
    } finally {
      if (pendingPick === current) pendingPick = null;
      if (current === revision) entries.removeAttribute("aria-busy");
    }
  }

  function resetListing() {
    ++revision;
    clearTimeout(previewTimer);
    pendingPick = null;
    listed = false;
    archive.value = "";
    entries.replaceChildren();
    entries.removeAttribute("aria-busy");
    feedback("output-status", "");
    resetHistory();
  }

  // Let long paths wrap in the narrow panel while keeping single-line editing.
  for (const field of [output, download]) {
    field.addEventListener("keydown", event => {
      if (event.key === "Enter" && !event.isComposing) {
        event.preventDefault();
        form.requestSubmit();
      }
    });
    field.addEventListener("input", () => {
      if (field.value.includes("\n")) field.value = field.value.replaceAll("\n", "");
      edited = true;
      if (field === output) {
        resetListing();
        // Resolve only the archive preview while typing. Committing lists the folder.
        previewTimer = setTimeout(() => browse("", true), 300);
      } else follow.checked = false;
      sync();
    });
  }
  output.addEventListener("change", () => browse());
  download.addEventListener("change", () => {
    follow.checked = !download.value.trim() || download.value.trim() === output.value.trim();
    sync();
  });
  follow.addEventListener("change", () => {
    edited = true;
    sync();
    if (!follow.checked) download.select();
  });
  form.addEventListener("submit", event => {
    event.preventDefault();
    sync();
    if (output.reportValidity()) browse();
  });
  search.addEventListener("search", () => {
    if (!search.value) browse();
  });

  function checkSetup(event) {
    // Enter can pick the first navigation button as the implicit submitter.
    const submitter = event.submitter;
    if (submitter?.name === "__nav" && event.currentTarget.ownerDocument.activeElement === submitter) return;
    if (!section) return;
    sync();
    if (output.validity.valid && pendingPick !== revision) return;
    event.preventDefault();
    event.stopImmediatePropagation();
    shortcut.click();
    output.reportValidity();
  }

  function resetDraft() {
    edited = false;
    search.value = "";
    resetListing();
  }

  function connect(workflow, open) {
    section = workflow?.querySelector("[data-structure-directories]");
    const locked = Boolean(workflow && !section);
    if (locked !== output.disabled) {
      ++revision;
      clearTimeout(previewTimer);
      entries.removeAttribute("aria-busy");
      listed = false;
      for (const field of [output, download, follow, ...entries.querySelectorAll("button")]) field.disabled = locked;
    }
    feedback("directory-context", locked ? "Return to the first Disease workflow page to change directories." : "");
    element("directory-return").dataset.jump = open ? "workflow-frame" : "workflow-open";
    shortcut.dataset.jump = locked ? "structure-directories" : "output-directory";
    workflow?.addEventListener("submit", checkSetup, true);
    if (!section) return;
    section.querySelector("[data-open-directories]").onclick = () => shortcut.click();
    if (!edited) {
      const path = section.querySelector('[name="out_dir"]').value;
      if (output.value !== path) resetListing();
      output.value = path;
      download.value = section.querySelector('[name="download_dir"]').value;
      follow.checked = !download.value || download.value === path;
    }
    sync();
    if (!element("structures").hidden) activate();
  }

  function activate(jump) {
    // File picker and saved library shortcuts should land directly on the viewer controls.
    if (jump && !panel.contains(element(jump))) panel.open = false;
    if (panel.open && !listed) browse();
  }
  panel.addEventListener("toggle", () => {
    if (panel.open && !listed && !element("structures").hidden) browse();
  });
  return { activate, connect, resetDraft };
};
