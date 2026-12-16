(() => {
  const element = (id) => document.getElementById(id);
  const workspace = element("workspace");
  const panel = element("workspace-panel");
  const tabList = element("tabs");
  const tabs = Array.from(tabList.querySelectorAll('[role="tab"]'));
  const compact = matchMedia("(max-width: 1130px)");
  const railToggle = element("rail-toggle");
  const expandPanel = element("expand-panel");
  const panelScroll = element("panel-scroll");
  const optionSearch = element("option-search");
  const optionList = element("option-list");
  const homeMenu = element("home-menu");
  const homeWork = element("home-work");
  const homeControls = element("home-controls");
  const homeTool = element("home-tool");
  const scrollPositions = new Map();
  let activeTab = tabs[0];
  let inlineSection = null;
  let menuScroll = 0;
  let menuOrigin = null;

  const themeSwitch = element("theme-switch");
  function applyTheme(dark) {
    document.documentElement.classList.toggle("classic", !dark);
    themeSwitch.setAttribute("aria-pressed", String(dark));
    themeSwitch.title = dark ? "Switch to original colors" : "Switch to dark theme";
  }
  try { applyTheme(localStorage.getItem("game-ui-theme") !== "classic"); } catch { /* Storage is optional. */ }
  themeSwitch.onclick = () => {
    const dark = document.documentElement.classList.contains("classic");
    applyTheme(dark);
    try { localStorage.setItem("game-ui-theme", dark ? "dark" : "classic"); } catch { /* Use for this page only. */ }
  };

  function setRail(expanded) {
    const label = expanded ? "Collapse navigation" : "Expand navigation";
    workspace.dataset.rail = expanded ? "full" : "compact";
    railToggle.setAttribute("aria-expanded", String(expanded));
    railToggle.setAttribute("aria-label", label);
    railToggle.title = label;
  }

  function openPanel(tab, { focus = false, jump = "", push = true, top = false } = {}) {
    const id = tab.getAttribute("aria-controls");
    restoreSection();
    if (push && location.hash !== "#" + id) history.pushState(null, "", "#" + id);
    scrollPositions.set(activeTab, panelScroll.scrollTop);
    activeTab.setAttribute("aria-selected", "false");
    activeTab.tabIndex = -1;
    element(activeTab.getAttribute("aria-controls")).hidden = true;
    activeTab = tab;
    tab.setAttribute("aria-selected", "true");
    tab.tabIndex = 0;
    const content = element(id);
    content.hidden = false;
    element("panel-title").textContent = tab.dataset.title;
    window.previewArt.drawIcon(element("panel-icon"), tab.dataset.iconName);
    workspace.dataset.panel = "open";
    panel.inert = false;
    panelScroll.scrollTop = top || jump ? 0 : scrollPositions.get(tab) || 0;
    tab.scrollIntoView({ block: "nearest" });
    activate(content, focus, jump);
  }

  function activate(content, focus, jump) {
    const id = content.id;
    void window.gameRecords.show(id);
    if (["edits", "dynamics", "viewer"].includes(id)) setExpanded(false);
    window.gameViewer.editing(id === "edits");
    if (id === "machines") void loadMachines();
    if (focus) content.focus({ preventScroll: true });
    const destination = jump && element(jump);
    if (destination && content.contains(destination)) {
      const details = destination.closest("details");
      if (details) details.open = true;
      const target = destination.querySelector("summary") || destination;
      target.focus({ preventScroll: true });
      target.scrollIntoView({ block: "nearest" });
      if (target.type === "file") target.click();
    }
  }

  // Home hosts the actual tool. Keep the same form, selected files, media and
  // event handlers when switching between an inline tool and a dedicated tab.
  function moveSection(parent, section) {
    if (parent.moveBefore) parent.moveBefore(section, null);
    else parent.append(section);
  }

  function restoreSection() {
    if (!inlineSection) return;
    inlineSection.hidden = true;
    inlineSection.setAttribute("role", "tabpanel");
    moveSection(panelScroll, inlineSection);
    inlineSection = null;
    homeMenu.hidden = false;
    homeWork.hidden = true;
    panelScroll.scrollTop = menuScroll;
  }

  function useTool(id, jump = "") {
    if (activeTab !== tabs[0] || panel.inert) openPanel(tabs[0], { top: true });
    if (!inlineSection) {
      menuOrigin = homeMenu.contains(document.activeElement) ? document.activeElement : optionSearch;
      menuScroll = panelScroll.scrollTop;
    }
    if (inlineSection?.id !== id) {
      restoreSection();
      inlineSection = element(id);
      inlineSection.setAttribute("role", "region");
      homeMenu.hidden = true;
      homeWork.hidden = false;
      homeTool.value = id;
      moveSection(homeControls, inlineSection);
      inlineSection.hidden = false;
    }
    if (compact.matches) setRail(false);
    panelScroll.scrollTop = 0;
    activate(inlineSection, !jump, jump);
  }

  function returnToMenu() {
    restoreSection();
    activate(element("home"), false, "");
    (menuOrigin?.isConnected ? menuOrigin : optionSearch).focus({ preventScroll: true });
  }

  element("home-back").addEventListener("click", returnToMenu);
  homeTool.addEventListener("change", () => useTool(homeTool.value));

  const quickActions = element("quick-actions");
  const smallScreen = matchMedia("(max-width: 810px)");
  function placeActions() {
    if (smallScreen.matches) homeMenu.prepend(quickActions);
    else element("quick-power").before(quickActions);
  }
  placeActions();
  smallScreen.addEventListener("change", placeActions);
  element("quick-file").onclick = () => useTool("structures", "structure-file");

  // Mirror the form's availability and use its real handler, including any
  // in-progress task or finished download. Never start a second export.
  function exportShortcut(kind, tab, startId, label, describe) {
    const quick = element("quick-" + kind);
    const start = element(startId);
    const download = element(kind + "-download");
    const caption = quick.querySelector("span");
    const pending = () => kind === "movie" ? window.gameMovie.recording : element("pdf-title").disabled;
    let previousFile;
    const hasNewFile = () => !download.hidden && download.href !== previousFile;
    function sync() {
      const busy = pending();
      const ready = !busy && hasNewFile();
      quick.disabled = start.disabled && !busy && !ready;
      quick.dataset.state = busy ? "busy" : ready ? "ready" : "";
      caption.textContent = busy ? "View " + label + "…" : ready ? "Save " + label : describe();
      quick.title = busy ? "Show export progress" : ready ? "Download " + label : caption.textContent;
    }
    function prepareNext() {
      previousFile = download.href;
      sync();
    }
    download.addEventListener("click", prepareNext);
    quick.onclick = () => {
      if (!pending() && hasNewFile()) {
        download.click();
        return;
      }
      const busy = pending();
      const progress = element(kind + "-status");
      useTool(tab);
      if (!busy && !start.disabled) start.click();
      progress.scrollIntoView({ block: "center" });
    };
    const observer = new MutationObserver(sync);
    for (const control of [start, download]) {
      observer.observe(control, { attributeFilter: ["disabled", "hidden"], childList: true });
    }
    sync();
    return prepareNext;
  }

  const updateMovie = exportShortcut("movie", "dynamics", "movie-start", "MP4",
    () => "Record MP4 · " + element("movie-duration").value + "s");
  element("movie-duration").addEventListener("change", updateMovie);
  element("movie-mode").addEventListener("change", updateMovie);
  new MutationObserver(updateMovie).observe(element("specimen-title"), { childList: true });
  exportShortcut("pdf", "pdf", "pdf-create", "PDF", () => {
    const count = element("pdf-runs").querySelectorAll(":checked").length;
    return count ? "Create PDF · " + count : "Create PDF";
  });

  function restoreTab() {
    const name = location.hash.slice(1);
    const tab = tabs.find((item) => item.getAttribute("aria-controls") === name) || tabs[0];
    openPanel(tab, { push: false, focus: panel.contains(document.activeElement) });
    if (tabList.contains(document.activeElement)) tab.focus();
  }

  function closePanel() {
    restoreSection();
    void window.gameRecords.show("home");
    window.gameViewer.editing(false);
    activeTab.focus();
    activeTab.setAttribute("aria-selected", "false");
    workspace.dataset.panel = "closed";
    panel.inert = true;
  }

  setRail(!compact.matches);
  compact.addEventListener("change", (event) => setRail(!event.matches));
  railToggle.addEventListener("click", () => setRail(workspace.dataset.rail === "compact"));
  element("close-panel").addEventListener("click", closePanel);
  function setExpanded(expanded) {
    expandPanel.setAttribute("aria-pressed", String(expanded));
    expandPanel.title = expanded ? "Shrink panel" : "Expand panel";
    expandPanel.setAttribute("aria-label", expandPanel.title);
    workspace.classList.toggle("expanded", expanded);
  }
  expandPanel.addEventListener("click", () => setExpanded(!workspace.classList.contains("expanded")));
  for (const tab of tabs) {
    tab.addEventListener("click", () => {
      if (tab === tabs[0]) {
        optionSearch.value = "";
        renderOptions();
      }
      openPanel(tab, { top: tab === tabs[0] });
      if (compact.matches) setRail(false);
    });
  }
  workspace.addEventListener("click", (event) => {
    const control = event.target.closest("[data-open], [data-tool]");
    if (!control) return;
    if (control.dataset.tool || homeControls.contains(control)) {
      useTool(control.dataset.tool || control.dataset.open, control.dataset.jump);
      return;
    }
    openPanel(element("tab-" + control.dataset.open), { focus: true, jump: control.dataset.jump, top: true });
    if (compact.matches) setRail(false);
  });
  window.addEventListener("hashchange", restoreTab);

  tabList.addEventListener("keydown", (event) => {
    const index = tabs.indexOf(event.target);
    if (index < 0) return;
    const next = {
      ArrowUp: (index + tabs.length - 1) % tabs.length,
      ArrowDown: (index + 1) % tabs.length,
      Home: 0,
      End: tabs.length - 1,
    }[event.key];
    if (!Number.isInteger(next)) return;
    event.preventDefault();
    openPanel(tabs[next]);
    tabs[next].focus();
  });

  class ResponseError extends Error {
    constructor(message, status) {
      super(message);
      this.status = status;
    }
  }

  async function request(url, { body, text = false } = {}) {
    const options = body ? {
      method: "POST",
      headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
      body: JSON.stringify(body),
    } : {};
    const response = await fetch(url, options);
    if (!response.ok) {
      const problem = await response.json().catch(() => ({}));
      throw new ResponseError(problem.error || "Local request failed.", response.status);
    }
    return text ? response.text() : response.json();
  }

  function feedback(id, text, error = false) {
    const node = element(id);
    node.textContent = text;
    node.dataset.error = String(error);
  }

  function node(tag, text, className = "") {
    const child = document.createElement(tag);
    child.className = className;
    child.textContent = text;
    return child;
  }

  function button(label, action, style = "action") {
    const control = node("button", label, style);
    control.type = "button";
    control.addEventListener("click", action);
    return control;
  }

  function option(id, label) {
    const item = document.createElement("option");
    item.value = id;
    item.textContent = label;
    return item;
  }

  // Home actions share the same panels and inputs as the persistent tab rail.
  const shortcuts = [
    ["Viewer", "Atomic view", "viewer", "", "alternate display rotation zoom controls"],
    ["Viewer", "Dynamic viewer & MP4 maker", "dynamics", "", "movie clip playback animation frames video"],
    ["Viewer", "Manual edits", "edits", "", "highlight mark pick atoms hotspot selection annotations"],
    ["Saved results", "Screening", "screening", "", "screen review"],
    ["Saved results", "Refolding & confidence", "refolding", "", "refold records"],
    ["Saved results", "HUMAN Protocol", "human", "", "H.U.M.A.N. records"],
    ["Saved results", "Generation results", "results", "", "binder filter saved runs history kind", "runs"],
    ["Saved results", "PDF report", "pdf", "", "create export print maker benchmarks review classic layout"],
    ["Library", "Disease archive", "disease", "disease-search", "search target condition", "diseases"],
    ["Library", "Saved structures", "structures", "structure-search", "search library directory PDB CIF mmCIF", "structures"],
    ["Library", "Open local file", "structures", "structure-file", "import PDB CIF mmCIF", "", "import"],
    ["Library", "Open local folder", "structures", "structure-folder", "directory files PDB CIF mmCIF", "", "folder"],
    ["Settings", "Model defaults", "model", "", "research provider"],
    ["Settings", "Power-Ups · API keys", "power", "", "powerups add edit remove encrypted providers"],
    ["Settings", "Machines & SSH", "machines", "machine-search", "host local remote CPU search"],
  ];

  const searchTargets = [
    ["Viewer", "Show synthetic cage", "viewer", "viewer-cage", "atomic sample"],
    ["Viewer", "Keyboard controls", "viewer", "shortcuts", "help shortcuts navigation", "", "keyboard"],
    ["Viewer", "MP4 duration", "dynamics", "movie-duration", "movie length"],
    ["Library", "Filter by binder", "results", "binder-filter", "kind"],
    ["Library", "Search saved runs", "results", "run-search", "history target results"],
    ["Settings", "Molecular checkpoint", "model", "checkpoint", "model revision"],
    ["Viewer", "Representation", "viewer", "display-style", "display style cartoon wireframe ball stick space filling"],
    ["Viewer", "Rotation speed", "viewer", "speed", "slow normal fast"],
    ["Viewer", "Auto-rotate", "viewer", "auto-spin", "spin pause resume motion"],
    ["Viewer", "Reticle", "viewer", "reticle-toggle", "overlay rings"],
    ["Viewer", "Orientation axes", "viewer", "axis-toggle", "axis overlay"],
    ["Viewer", "Reset view", "viewer", "reset-view", "zoom center"],
    ["Viewer", "Full screen", "viewer", "fullscreen", "fullscreen"],
    ["Viewer", "Save PNG", "viewer", "viewer-png", "download snapshot image export"],
    ["Viewer", "Camera angle", "dynamics", "turn-angle", "rotate degrees"],
    ["Viewer", "Frame playback", "dynamics", "frame-play", "play pause frames trajectory"],
    ["Viewer", "Frame number", "dynamics", "frame-index", "scrub coordinates"],
    ["Viewer", "Playback speed", "dynamics", "frame-rate", "fps frames"],
    ["Viewer", "MP4 motion", "dynamics", "movie-mode", "turn frame playback movie"],
    ["Viewer", "Record MP4", "dynamics", "movie-start", "render video export"],
    ["Viewer", "Cancel recording", "dynamics", "movie-cancel", "stop MP4"],
    ["Viewer", "Download MP4", "dynamics", "movie-download", "video clip"],
    ["Viewer", "Pick atoms", "edits", "pick-enable", "mark visual highlights"],
    ["Viewer", "Highlight color", "edits", "mark-color", "gold mint orchid"],
    ["Viewer", "Undo highlight", "edits", "undo-mark", "mark"],
    ["Viewer", "Clear highlights", "edits", "clear-marks", "remove marks"],
    ["Saved results", "Report title", "pdf", "pdf-title", "rename PDF"],
    ["Saved results", "Report layout", "pdf", "pdf-layout", "PDF classic review"],
    ["Saved results", "Comparison benchmarks", "pdf", "pdf-benchmarks", "PDF"],
    ["Saved results", "Select report runs", "pdf", "pdf-all", "PDF all clear"],
    ["Saved results", "Create PDF report", "pdf", "pdf-create", "generate print"],
    ["Saved results", "Download PDF", "pdf", "pdf-download", "save document"],
    ["Saved results", "Archived PDFs", "pdf", "saved-pdf", "open existing"],
    ["Saved results", "Saved dynamics", "dynamics", "saved-dynamics", "records"],
    ["Settings", "Save model defaults", "model", "save-models", "preferences"],
    ["Settings", "Refresh machines", "machines", "refresh-machines", "hosts SSH"],
  ];

  for (const [group, label, id] of shortcuts) {
    if (Array.from(homeTool.options).some(item => item.value === id)) continue;
    let header = homeTool.lastElementChild;
    if (header?.label !== group) {
      header = document.createElement("optgroup");
      header.label = group;
      homeTool.append(header);
    }
    header.append(option(id, label));
  }
  for (const section of document.querySelectorAll("[data-records]")) {
    const id = section.closest("[role=tabpanel]").id;
    const title = element("tab-" + id).getAttribute("aria-label");
    const local = section.querySelector('input[type="file"]');
    if (local) {
      local.id = "local-" + id;
      searchTargets.push(["Saved results", "Local report · " + title, id, local.id, "open import CSV JSON TSV TXT"]);
    }
  }

  function renderOptions() {
    const query = optionSearch.value.trim();
    const list = [...shortcuts];
    if (query) {
      for (const entry of searchTargets) {
        if (!element(entry[3]).hidden) list.push(entry);
      }
      for (const provider of providers) {
        list.push(["Providers", provider.label + " model", "model", "model-" + provider.id, "research default"]);
        list.push(["Providers", provider.label + " keys", "power", "add-" + provider.id, "api power-ups add edit remove"]);
      }
    }
    const groups = new Map();
    let count = 0;
    for (const [group, label, id, jump, keywords, counter, icon] of list) {
      if (!matches(query, group, label, keywords)) continue;
      if (!groups.has(group)) groups.set(group, [node("h3", group, "overline")]);
      const row = node("div", "", "option-pair");
      const action = node("button", "", "option-row");
      action.type = "button";
      action.dataset.tool = id;
      action.dataset.jump = jump;
      action.setAttribute("aria-controls", "home-controls");
      const glyph = node("canvas", "", "icon");
      glyph.setAttribute("aria-hidden", "true");
      window.previewArt.drawIcon(glyph, icon || element("tab-" + id).dataset.iconName);
      action.append(glyph, node("span", label));
      if (counter) {
        const badge = node("span", "", "option-count");
        badge.dataset.count = counter;
        action.append(badge);
      }
      const separate = node("button", "↗", "open-tab");
      separate.type = "button";
      separate.title = "Open in tab · " + label;
      separate.setAttribute("aria-label", separate.title);
      separate.dataset.open = id;
      separate.dataset.jump = jump;
      row.append(action, separate);
      groups.get(group).push(row);
      count++;
    }
    optionList.replaceChildren(...Array.from(groups.values()).flat());
    updateCounts();
    feedback("option-status", !count ? "No matching options. Try a tab or provider name." : "");
  }

  function updateCounts() {
    if (!library) return;
    for (const badge of optionList.querySelectorAll("[data-count]")) {
      const key = badge.dataset.count;
      const limited = key === "structures" && library.truncated;
      badge.textContent = library[key].length + (limited ? "+" : "");
    }
  }

  optionSearch.addEventListener("input", renderOptions);
  optionSearch.addEventListener("keydown", (event) => {
    if (event.key === "Enter") {
      event.preventDefault();
      optionList.querySelector(event.shiftKey ? "[data-tool]" : "[data-open]")?.click();
    }
    if (event.key === "ArrowDown") {
      event.preventDefault();
      optionList.querySelector("button")?.focus();
    }
  });
  optionList.addEventListener("keydown", (event) => {
    if (event.key !== "ArrowUp" && event.key !== "ArrowDown") return;
    event.preventDefault();
    const actions = Array.from(optionList.querySelectorAll(event.target.matches(".open-tab") ? ".open-tab" : ".option-row"));
    const next = actions.indexOf(event.target) + (event.key === "ArrowUp" ? -1 : 1);
    (actions[next] || optionSearch).focus();
  });

  let providers = [];
  let keys = null;
  let keyEdit = null;
  let savingKey = false;
  const keyDialog = element("key-dialog");
  const keyValue = element("key-value");
  const keyModel = element("key-model");
  const saveKey = element("save-key");
  const removeKey = element("remove-key");
  const modelForm = element("model-form");

  document.addEventListener("keydown", (event) => {
    if (document.querySelector("dialog[open]") || event.defaultPrevented) return;
    if (event.key === "/" && !event.ctrlKey && !event.metaKey && !event.altKey &&
        !event.target.closest("input:not([type=checkbox], [type=file]),textarea,[contenteditable]")) {
      event.preventDefault();
      openPanel(tabs[0], { jump: "option-search" });
      optionSearch.select();
    } else if (event.key === "Escape" && workspace.dataset.panel === "open") {
      if (event.target.type === "search" && event.target.value) return;
      event.preventDefault();
      if (inlineSection) returnToMenu();
      else closePanel();
    }
  });

  function renderModels() {
    element("model-fields").replaceChildren(...providers.map((provider) => {
      const row = node("label", provider.label, "field");
      const select = document.createElement("select");
      select.name = provider.id;
      select.id = "model-" + provider.id;
      select.replaceChildren(...provider.choices.map((choice) => option(choice.id, choice.label)));
      select.value = provider.selected;
      row.append(select);
      return row;
    }));
    element("save-models").disabled = providers.length === 0;
  }

  function renderPower() {
    const cards = providers.map((provider) => {
      const saved = keys?.[provider.id]?.slots ?? [];
      const card = node("article", "", "provider");
      const head = node("div", "", "provider-header");
      const icon = node("canvas", "", "icon");
      icon.setAttribute("aria-hidden", "true");
      window.previewArt.drawIcon(icon, provider.id);
      const count = keys ? `${saved.length} saved` : "Unavailable";
      const add = button("Add key", () => editKey(provider));
      add.disabled = !keys;
      add.dataset.provider = provider.id;
      add.id = "add-" + provider.id;
      add.setAttribute("aria-label", `Add ${provider.label} key`);
      head.append(icon, node("h3", provider.label), node("span", count), add);
      card.append(head);
      for (const [index, slot] of saved.entries()) {
        const row = node("div", "", "key-row");
        const label = provider.choices.find((choice) => choice.id === slot.model)?.label || slot.model || "Any model";
        const edit = button("Edit", () => editKey(provider, index));
        edit.setAttribute("aria-label", `Edit ${provider.label} key ${index + 1}`);
        row.append(node("span", `Key ${index + 1} · ${label}`), edit);
        card.append(row);
      }
      return card;
    });
    element("providers").replaceChildren(...cards);
  }

  function editKey(provider, index = null) {
    keyEdit = { provider: provider.id, index, revision: keys[provider.id].revision };
    const existing = index !== null;
    const current = existing ? keys[provider.id].slots[index].model : provider.selected;
    element("key-title").textContent = `${existing ? "Edit" : "Add"} ${provider.label} key`;
    keyValue.value = "";
    keyValue.required = !existing;
    keyValue.placeholder = existing ? "•••• •••• ••••" : "Paste API key";
    element("key-help").textContent = existing ? "Leave blank to keep the saved key." : "Saved in the local encrypted store.";
    keyModel.replaceChildren(option("", "Any model"), ...provider.choices.map((choice) => option(choice.id, choice.label)));
    if (current && !provider.choices.some((choice) => choice.id === current)) keyModel.append(option(current, current));
    keyModel.value = current;
    removeKey.hidden = !existing;
    feedback("key-editor-status", "");
    keyDialog.showModal();
    keyValue.focus();
  }

  async function changeKey(mode) {
    if (savingKey || !keyEdit) return;
    const payload = { ...keyEdit, mode, model: keyModel.value, secret: mode === "remove" ? "" : keyValue.value };
    keyValue.value = "";
    savingKey = saveKey.disabled = removeKey.disabled = true;
    feedback("key-editor-status", "Saving…");
    try {
      const result = await request("/api/keys", { body: payload });
      keys = result.keys;
      keyDialog.close();
      renderPower();
      element("providers").querySelector(`[data-provider="${payload.provider}"]`).focus();
      feedback("keys-status", mode === "remove" ? "Key removed." : "Key saved.");
    } catch (error) {
      if (error.status === 409) {
        keyDialog.close();
        await refreshKeys();
        feedback("keys-status", error.message, true);
      } else feedback("key-editor-status", error.message, true);
    } finally {
      savingKey = saveKey.disabled = removeKey.disabled = false;
    }
  }

  async function refreshKeys() {
    try {
      const settings = await request("/api/settings");
      keys = settings.keys;
      renderPower();
    } catch {
      keys = null;
      renderPower();
    }
  }

  element("key-form").addEventListener("submit", (event) => {
    event.preventDefault();
    if (keyEdit) void changeKey(keyEdit.index === null ? "add" : "edit");
  });
  removeKey.addEventListener("click", () => void changeKey("remove"));
  element("close-key-dialog").addEventListener("click", () => { if (!savingKey) keyDialog.close(); });
  keyDialog.addEventListener("cancel", (event) => { if (savingKey) event.preventDefault(); });
  keyDialog.addEventListener("close", () => { keyValue.value = ""; keyEdit = null; });

  modelForm.addEventListener("submit", async (event) => {
    event.preventDefault();
    const form = new FormData(modelForm);
    const changes = Object.fromEntries(providers
      .filter(({ id, selected }) => form.get(id) !== selected)
      .map(({ id }) => [id, form.get(id)]));
    if (Object.keys(changes).length === 0) {
      feedback("model-status", "These models are already selected.");
      return;
    }
    const button = element("save-models");
    const selects = modelForm.querySelectorAll("select");
    button.disabled = true;
    for (const select of selects) select.disabled = true;
    try {
      const saved = await request("/api/models", { body: changes });
      providers = saved.providers;
      renderModels();
      renderPower();
      feedback("model-status", "Research model defaults saved.");
    } catch (error) {
      feedback("model-status", error.message, true);
    } finally {
      button.disabled = false;
      for (const select of selects) select.disabled = false;
    }
  });

  async function loadSettings() {
    try {
      const settings = await request("/api/settings");
      providers = settings.providers;
      keys = settings.keys;
      element("checkpoint-name").textContent = settings.checkpoint.checkpoint;
      element("checkpoint-revision").textContent = settings.checkpoint.revision ? `Revision ${settings.checkpoint.revision}` : "";
      element("checkpoint").hidden = false;
      renderModels();
      renderPower();
      if (optionSearch.value && !optionList.contains(document.activeElement)) renderOptions();
      feedback("model-status", "");
      feedback("keys-status", settings.keyError, Boolean(settings.keyError));
      element("local-signal").dataset.status = "ready";
      element("local-signal").lastElementChild.textContent = "Local session";
    } catch (error) {
      feedback("model-status", error.message, true);
      feedback("keys-status", error.message, true);
      element("local-signal").dataset.status = "error";
      element("local-signal").lastElementChild.textContent = "Settings unavailable";
    }
  }

  const structureSearch = element("structure-search");
  const diseaseSearch = element("disease-search");
  const runSearch = element("run-search");
  const binderFilter = element("binder-filter");
  const machineSearch = element("machine-search");
  const filePicker = element("structure-file");
  const folderPicker = element("structure-folder");
  const cageButton = element("show-cage");
  const structureLimit = 12 * 1024 * 1024;
  let library = null;
  let archiveScope = null;
  let selection = 0;
  let hosts = null;
  let localFiles = [];
  const refreshButtons = document.querySelectorAll("[data-refresh]");

  function matches(query, ...fields) {
    const source = fields.join(" ").toLowerCase();
    return query.trim().toLowerCase().split(/\s+/).every((term) => source.includes(term));
  }

  function renderDiseases() {
    if (!library) return;
    const query = diseaseSearch.value;
    const rows = [];
    for (const disease of library.diseases) {
      const targets = disease.targets.filter((target) => matches(query, disease.name, target));
      if (!matches(query, disease.name) && targets.length === 0) continue;
      const card = node("details", "", "disease-card");
      card.open = Boolean(query.trim());
      card.append(node("summary", disease.name));
      for (const target of targets) {
        card.append(button(target, () => browseScope({ disease: disease.name, target }), "result-button"));
      }
      rows.push(card);
    }
    element("disease-results").replaceChildren(...rows);
    feedback("disease-status", rows.length ? `${rows.length} archived ${rows.length === 1 ? "disease" : "diseases"}` : "No matching disease folders.");
  }

  function renderRuns() {
    if (!library) return;
    const counts = new Map();
    for (const { runId } of library.structures) counts.set(runId, (counts.get(runId) || 0) + 1);
    const rows = [];
    for (const run of library.runs) {
      const kind = run.binder || "Unrecorded";
      if (binderFilter.value && kind !== binderFilter.value) continue;
      if (!matches(runSearch.value, run.disease, run.target, run.name, kind, run.savedAt)) continue;
      const count = counts.get(run.id) || 0;
      const item = count
        ? button(run.name, () => browseScope(run), "result-button")
        : node("article", run.name, "result-button");
      const date = run.savedAt.slice(0, 10);
      const summary = [date, kind, count ? `${count} indexed · Open` : "No indexed files"].filter(Boolean);
      item.append(node("span", run.disease + " · " + run.target), node("span", summary.join(" · "), "run-meta"));
      rows.push(item);
    }
    element("run-results").replaceChildren(...rows);
    const label = rows.length ? `${rows.length} saved ${rows.length === 1 ? "run" : "runs"}` : "No matching runs.";
    feedback("run-status", label + (library.truncated ? " · Structure index limited" : ""));
  }

  function browseScope(scope) {
    archiveScope = scope;
    if (scope?.id) window.gameRecords.selectRun(scope.id);
    structureSearch.value = "";
    renderStructures();
    if (inlineSection) useTool("structures");
    else openPanel(element("tab-structures"), { focus: true, top: true });
  }

  function renderStructures() {
    const query = structureSearch.value;
    const results = [];
    element("structure-scope").hidden = !archiveScope;
    element("forget-folder").hidden = !localFiles.length;
    if (archiveScope) {
      element("scope-name").textContent = [archiveScope.disease, archiveScope.target, archiveScope.name].filter(Boolean).join(" · ");
    } else {
      for (const file of localFiles) {
        if (!matches(query, file.webkitRelativePath, file.name)) continue;
        const item = button(file.name, () => showLocal(file), "result-button");
        item.append(node("span", "Local · " + file.webkitRelativePath));
        results.push(item);
      }
    }
    for (const structure of library?.structures || []) {
      if (archiveScope && (archiveScope.disease !== structure.disease || archiveScope.target !== structure.target ||
          (archiveScope.id && archiveScope.id !== structure.runId))) continue;
      if (!matches(query, structure.name, structure.disease, structure.target)) continue;
      const item = button(structure.name, () => void showSaved(structure), "result-button");
      const source = structure.disease ? `${structure.disease} · ${structure.target}` : "Project example · Calmodulin complex";
      item.append(node("span", source));
      results.push(item);
    }
    element("structure-results").replaceChildren(...results);
    const label = results.length ? `${results.length} ${results.length === 1 ? "structure" : "structures"} listed` : "No matching structures.";
    feedback("structure-status", label + (library?.truncated ? " · Structure index limited" : ""));
  }

  async function showStructure(read, name, format) {
    const current = ++selection;
    window.gameViewer.setLoading(true);
    feedback("structure-status", "Loading coordinates…");
    try {
      const coordinates = await read();
      if (current !== selection) return;
      await window.gameViewer.load(coordinates, format, name);
      if (current !== selection) return;
      cageButton.hidden = false;
      setExpanded(false);
      feedback("structure-status", `Viewing ${name}`);
    } catch (error) {
      if (current === selection) feedback("structure-status", error.message, true);
    } finally {
      if (current === selection) window.gameViewer.setLoading(false);
    }
  }

  function showSaved(structure) {
    if (structure.runId) window.gameRecords.selectRun(structure.runId);
    return showStructure(() => request("/api/view/" + structure.id), structure.name, structure.format);
  }

  function showLocal(file) {
    const extension = file.name.split(".").at(-1).toLowerCase();
    if (!["cif", "mmcif", "pdb"].includes(extension)) {
      feedback("structure-status", "Choose an uncompressed PDB or mmCIF file.", true);
      return;
    }
    if (file.size > structureLimit) {
      feedback("structure-status", "The structure exceeds the viewer limit.", true);
      return;
    }
    void showStructure(() => file.text(), file.name, extension === "pdb" ? "pdb" : "cif");
  }

  filePicker.addEventListener("change", () => {
    const file = filePicker.files[0];
    filePicker.value = "";
    if (file) showLocal(file);
  });

  folderPicker.addEventListener("change", () => {
    const files = Array.from(folderPicker.files).filter((file) => /\.(?:mmcif|cif|pdb)$/i.test(file.name));
    folderPicker.value = "";
    if (!files.length) {
      feedback("structure-status", "No uncompressed PDB or mmCIF files in this folder.", true);
      return;
    }
    localFiles = files;
    browseScope(null);
    feedback("structure-status", `${files.length} local files added to this session.`);
  });
  element("forget-folder").addEventListener("click", () => {
    localFiles = [];
    browseScope(null);
  });
  element("clear-scope").addEventListener("click", () => browseScope(null));

  element("viewer-cage").addEventListener("click", () => cageButton.click());
  cageButton.addEventListener("click", async () => {
    const current = ++selection;
    await window.gameViewer.showCage();
    if (current !== selection) return;
    window.gameViewer.setLoading(false);
    cageButton.hidden = true;
    setExpanded(false);
    renderStructures();
  });
  diseaseSearch.addEventListener("input", renderDiseases);
  runSearch.addEventListener("input", renderRuns);
  binderFilter.addEventListener("change", renderRuns);
  structureSearch.addEventListener("input", renderStructures);

  async function loadLibrary() {
    for (const control of refreshButtons) control.disabled = true;
    try {
      library = await request("/api/library");
      library.runs.sort((a, b) => b.savedAt.localeCompare(a.savedAt));
      window.gameRecords.setLibrary(library.runs);
      const kinds = new Set(library.runs.map((run) => run.binder || "Unrecorded"));
      const previous = binderFilter.value;
      binderFilter.replaceChildren(option("", "All binder kinds"), ...[...kinds].sort().map((kind) => option(kind, kind)));
      if (kinds.has(previous)) binderFilter.value = previous;
      updateCounts();
      renderDiseases();
      renderRuns();
      renderStructures();
      showSelectedRun();
      const example = library.structures.find(item => !item.runId && !item.disease);
      if (!selection && example) void showSaved(example);
    } catch (error) {
      feedback("disease-status", error.message, true);
      feedback("run-status", error.message, true);
      feedback("structure-status", error.message, true);
    } finally {
      if (!selection) window.gameViewer.setLoading(false);
      for (const control of refreshButtons) control.disabled = false;
    }
  }

  function renderMachines() {
    if (!hosts) return;
    const filtered = hosts.filter((host) => matches(machineSearch.value, host));
    element("host-list").replaceChildren(...filtered.map((host) => node("li", host)));
    feedback("machines-status", hosts.length ? `${filtered.length} of ${hosts.length} hosts` : "No saved SSH hosts.");
  }

  async function loadMachines(refresh = false) {
    const control = element("refresh-machines");
    if ((!refresh && hosts) || control.disabled) return;
    control.disabled = true;
    try {
      const machines = await request("/api/machines");
      const processors = machines.processors ? ` · ${machines.processors} logical CPUs` : "";
      element("local-machine").textContent = `${machines.system}${processors}`;
      hosts = machines.hosts;
      renderMachines();
    } catch (error) {
      if (!hosts) element("local-machine").textContent = "System information unavailable";
      feedback("machines-status", error.message, true);
    } finally {
      control.disabled = false;
    }
  }

  function showSelectedRun() {
    const id = window.gameRecords.selectedId();
    const run = library?.runs.find((item) => item.id === id);
    const name = run ? [run.disease, run.target, run.name].filter(Boolean).join(" · ") : "";
    element("start-run").textContent = name
      ? "Selected run: " + name
      : "Select a saved run in Generation Results.";
  }

  function startRow(kind, item) {
    const row = node("div", "", "start-row");
    const control = node("button", "Start", "action");
    control.type = "button";
    control.dataset.kind = kind;
    if (kind !== "proteina") control.dataset.method = item.id;
    control.setAttribute("aria-label", "Start " + item.label);
    control.addEventListener("click", () => void beginStart(control));
    row.append(node("span", item.label), control);
    return row;
  }

  let starting = false;
  async function beginStart(control) {
    if (starting) return;
    const runId = window.gameRecords.selectedId();
    if (!runId) {
      feedback("start-status", "Select a saved run in Generation Results.", true);
      return;
    }
    starting = true;
    control.disabled = true;
    feedback("start-status", "Starting…");
    const body = { kind: control.dataset.kind, runId };
    if (control.dataset.method) body.method = control.dataset.method;
    try {
      const answer = await request("/api/start", { body });
      feedback("start-status", answer.sentence || "Started.");
    } catch (error) {
      feedback("start-status", error.message || "That did not start.", true);
    } finally {
      starting = false;
      control.disabled = false;
    }
  }

  async function loadStarts() {
    try {
      const data = await request("/api/starts");
      element("start-proteina").replaceChildren(startRow("proteina", data.proteina));
      element("start-screen-list").replaceChildren(...data.screens.map((item) => startRow("screen", item)));
      element("start-refold-list").replaceChildren(...data.refolds.map((item) => startRow("refold", item)));
      element("start-screen-count").textContent = String(data.screens.length);
      element("start-refold-count").textContent = String(data.refolds.length);
    } catch (error) {
      feedback("start-status", error.message || "Start options could not be loaded.", true);
    }
  }

  for (const control of refreshButtons) control.addEventListener("click", loadLibrary);
  element("refresh-machines").addEventListener("click", () => void loadMachines(true));
  machineSearch.addEventListener("input", renderMachines);
  window.addEventListener("game-run", showSelectedRun);
  renderOptions();
  restoreTab();
  void loadSettings();
  void loadLibrary();
  void loadStarts();
})();
