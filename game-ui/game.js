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
  const optionPage = element("option-page");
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
  const panelBack = element("panel-back");
  const panelForward = element("panel-forward");
  const desktop = matchMedia("(pointer: fine), (min-width: 791px)");
  const windows = setupWindows();
  let lastStep = 0;
  const session = crypto.randomUUID();

  // History stores panel names only. Replaying an entry never replays a click,
  // file picker, export, or form submission.
  function syncHistory() {
    const state = history.state;
    if (state?.session !== session) {
      lastStep = 0;
      history.replaceState({ session, step: 0, tool: state?.tool || "" }, "");
    }
    panelBack.disabled = history.state.step === 0;
    panelForward.disabled = history.state.step >= lastStep;
  }
  function remember(id, tool = "") {
    const hash = "#" + id;
    if (location.hash === hash && history.state?.tool === tool) return;
    lastStep = history.state.step + 1;
    history.pushState({ session, step: lastStep, tool }, "", hash);
    syncHistory();
  }
  panelBack.onclick = () => history.back();
  panelForward.onclick = () => history.forward();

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

  function openPanel(tab, { focus = false, jump = "", push = true, top = false, revealTab = true } = {}) {
    const id = tab.getAttribute("aria-controls");
    restoreSection();
    // Dedicated tabs can reveal or hide actions while Home is out of view.
    if (tab === tabs[0] && activeTab !== tab && (optionPage.value || optionSearch.value)) renderOptions();
    if (push) remember(id);
    if (!panel.inert) scrollPositions.set(activeTab, panelScroll.scrollTop);
    activeTab.setAttribute("aria-selected", "false");
    activeTab.tabIndex = -1;
    element(activeTab.getAttribute("aria-controls")).hidden = true;
    activeTab = tab;
    tab.setAttribute("aria-selected", "true");
    tab.tabIndex = 0;
    const content = element(id);
    if (content.parentElement !== panelScroll) moveSection(panelScroll, content);
    content.hidden = false;
    element("panel-title").textContent = tab.dataset.title;
    window.previewArt.drawIcon(element("panel-icon"), tab.dataset.iconName);
    workspace.dataset.panel = "open";
    panel.hidden = false;
    panel.inert = false;
    windows.show(tab);
    panelScroll.scrollTop = top || jump ? 0 : scrollPositions.get(tab) || 0;
    if (revealTab) tab.scrollIntoView({ block: "nearest" });
    activate(content, focus, jump);
  }

  function activate(content, focus, jump) {
    const id = content.id;
    void window.gameRecords.show(id);
    if (["edits", "dynamics", "viewer"].includes(id)) setExpanded(false);
    window.gameViewer.editing(id === "edits");
    if (id === "machines") void loadMachines();
    if (focus) content.focus({ preventScroll: true });
    const destination = jump ? element(jump) : null;
    const sharedControls = destination?.closest("#home-start");
    if (sharedControls && !sharedControls.hidden) {
      const summary = sharedControls.querySelector("summary");
      summary.focus({ preventScroll: true });
      summary.scrollIntoView({ block: "nearest" });
      return;
    }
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
    if (optionPage.value || optionSearch.value) {
      const restoreOption = optionList.contains(menuOrigin);
      const jump = menuOrigin?.dataset.jump;
      const tool = menuOrigin?.dataset.tool;
      renderOptions();
      if (restoreOption && tool) menuOrigin = Array.from(optionList.querySelectorAll("[data-tool]"))
        .find(item => item.dataset.tool === tool && item.dataset.jump === jump);
    }
    panelScroll.scrollTop = menuScroll;
  }

  function useTool(id, jump = "", push = true) {
    if (id === "home") {
      openPanel(tabs[0], { focus: true, jump, push });
      return;
    }
    if (activeTab !== tabs[0] || panel.inert) openPanel(tabs[0], { top: true, push: false });
    if (push) remember("home", id);
    if (!inlineSection) {
      menuOrigin = homeMenu.contains(document.activeElement) ? document.activeElement : optionSearch;
      menuScroll = panelScroll.scrollTop;
    }
    if (inlineSection?.id !== id) {
      restoreSection();
      // Home borrows this window's actual controls, including its selected files.
      windows.minimize(element("tab-" + id));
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
    remember("home");
    activate(element("home"), false, "");
    (menuOrigin?.isConnected ? menuOrigin : optionSearch).focus({ preventScroll: true });
  }

  element("home-back").addEventListener("click", returnToMenu);
  homeTool.addEventListener("change", () => useTool(homeTool.value));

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
    () => window.gameMovie.seconds ? "Record MP4 · " + window.gameMovie.seconds + "s" : "Record MP4");
  element("movie-duration").addEventListener("change", updateMovie);
  element("movie-mode").addEventListener("change", updateMovie);
  element("movie-seconds").addEventListener("input", updateMovie);
  element("movie-cycles").addEventListener("change", updateMovie);
  new MutationObserver(updateMovie).observe(element("specimen-title"), { childList: true });
  exportShortcut("pdf", "pdf", "pdf-create", "PDF", () => {
    const count = element("pdf-runs").querySelectorAll(":checked").length;
    return count ? "Create PDF · " + count : "Create PDF";
  });

  function restoreTab() {
    syncHistory();
    const name = location.hash.slice(1);
    const tab = tabs.find((item) => item.getAttribute("aria-controls") === name) || tabs[0];
    openPanel(tab, { push: false, focus: panel.contains(document.activeElement) });
    const tool = history.state.tool;
    if (tab === tabs[0] && Array.from(homeTool.options).some(item => item.value === tool)) {
      useTool(tool, "", false);
    }
    if (tabList.contains(document.activeElement)) tab.focus();
  }

  function closePanel() {
    restoreSection();
    scrollPositions.set(activeTab, panelScroll.scrollTop);
    void window.gameRecords.show("home");
    window.gameViewer.editing(false);
    activeTab.focus();
    activeTab.setAttribute("aria-selected", "false");
    workspace.dataset.panel = "closed";
    panel.inert = true;
    panel.hidden = true;
    element(activeTab.getAttribute("aria-controls")).hidden = true;
    windows.collapse();
  }

  function setupWindows() {
    const stack = element("window-stack");
    const maximize = element("maximize-panel");
    const grip = element("panel-resize");
    // The Workspace list stays in place while open windows change their stacking order.
    const entries = new Map();
    const openTabs = new Set();
    let drag;

    function makeWindow(tab) {
      const id = tab.getAttribute("aria-controls");
      const title = tab.getAttribute("aria-label");
      const layer = node("div", "", "window-layer");
      const pick = button("", () => openPanel(tab, {focus: true}), "window-pick");
      const preview = node("div", "", "window-preview");
      preview.inert = true;
      pick.setAttribute("aria-controls", id);
      const icon = node("canvas", "", "icon");
      icon.setAttribute("aria-hidden", "true");
      window.previewArt.drawIcon(icon, tab.dataset.iconName);
      pick.append(icon, node("span", tab.dataset.title));
      pick.title = "Bring " + title + " to front";
      pick.setAttribute("aria-label", pick.title);
      layer.append(pick, preview);
      stack.append(layer);
      return {layer, preview, content: element(id), large: false};
    }

    function applySize(state, target = panel) {
      target.style.setProperty("--window-width", state?.width ? state.width + "px" : "");
      target.style.setProperty("--window-height", state?.height ? state.height + "px" : "");
    }

    function refresh() {
      drag = null;
      const current = !panel.inert && desktop.matches ? entries.get(activeTab) : null;
      workspace.toggleAttribute("data-windows", desktop.matches);
      const large = Boolean(current?.large);
      panel.toggleAttribute("data-maximized", large);
      maximize.textContent = large ? "❐" : "+";
      maximize.title = large ? "Restore window size" : "Maximize window";
      maximize.setAttribute("aria-label", maximize.title);
      maximize.setAttribute("aria-pressed", String(large));
      grip.disabled = large;
      applySize(current);

      stack.hidden = !current || large || openTabs.size < 2;
      workspace.style.setProperty("--layers", stack.hidden ? 0 : openTabs.size - 1);
      const order = [...openTabs];
      for (const tab of tabs) {
        const open = openTabs.has(tab);
        const title = tab.getAttribute("aria-label");
        if (desktop.matches) tab.setAttribute("aria-expanded", String(open));
        else tab.removeAttribute("aria-expanded");
        tab.title = open ? "Close " + title + " window" : title;
        const state = entries.get(tab);
        if (!state) continue;
        const {layer, preview, content} = state;
        layer.hidden = !open || state === current;
        if (!layer.hidden) {
          layer.style.setProperty("--level", order.indexOf(tab));
          applySize(state, layer);
          if (content.parentElement !== preview) moveSection(preview, content);
          content.hidden = false;
          preview.scrollTop = scrollPositions.get(tab) || 0;
        } else if (content.parentElement === preview) {
          content.hidden = true;
          moveSection(panelScroll, content);
        }
      }
    }

    function show(tab) {
      if (desktop.matches) {
        if (!entries.has(tab)) entries.set(tab, makeWindow(tab));
        openTabs.delete(tab);
        openTabs.add(tab);
      }
      refresh();
    }

    function collapse() {
      openTabs.clear();
      refresh();
    }

    function minimize(tab) {
      if (!openTabs.delete(tab)) return;
      // Closing a background window must not navigate or disturb the front window.
      if (tab !== activeTab) return refresh();
      const next = [...openTabs].at(-1);
      if (next) openPanel(next, {revealTab: false});
      else closePanel();
    }

    function close() {
      if (!desktop.matches) return closePanel();
      const state = entries.get(activeTab);
      state.layer.remove();
      entries.delete(activeTab);
      minimize(activeTab);
    }

    function toggleSize() {
      const state = entries.get(activeTab);
      if (!state) return;
      state.large = !state.large;
      refresh();
    }
    maximize.onclick = toggleSize;
    element("minimize-panel").onclick = () => minimize(activeTab);
    function size(width, height) {
      const state = entries.get(activeTab);
      if (!state || state.large) return;
      state.width = Math.max(272, Math.round(width));
      state.height = Math.max(180, Math.round(height));
      applySize(state);
    }
    grip.onpointerdown = event => {
      if (event.button !== 0 || drag) return;
      grip.setPointerCapture(event.pointerId);
      drag = {id: event.pointerId, x: event.clientX, y: event.clientY, w: panel.offsetWidth, h: panel.offsetHeight};
    };
    grip.onpointermove = event => {
      if (drag?.id === event.pointerId) size(drag.w + drag.x - event.clientX, drag.h + event.clientY - drag.y);
    };
    grip.onlostpointercapture = () => { drag = null; };
    function resetSize() {
      const state = entries.get(activeTab);
      if (!state) return;
      delete state.width;
      delete state.height;
      applySize(state);
    }
    grip.onkeydown = event => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        return resetSize();
      }
      const delta = {ArrowLeft: [24, 0], ArrowRight: [-24, 0], ArrowUp: [0, -24], ArrowDown: [0, 24]}[event.key];
      if (!Array.isArray(delta)) return;
      event.preventDefault();
      size(panel.offsetWidth + delta[0], panel.offsetHeight + delta[1]);
    };
    grip.ondblclick = resetSize;
    desktop.addEventListener("change", () => {
      if (!desktop.matches || panel.inert) collapse();
      else show(activeTab);
    });
    function toggle(tab) {
      if (openTabs.has(tab)) minimize(tab);
      else openPanel(tab);
    }
    return {show, minimize, collapse, close, toggle, toggleSize, maximized: () => !!entries.get(activeTab)?.large};
  }

  setRail(!compact.matches);
  compact.addEventListener("change", (event) => setRail(!event.matches));
  railToggle.addEventListener("click", () => setRail(workspace.dataset.rail === "compact"));
  element("close-panel").addEventListener("click", windows.close);
  function setExpanded(expanded) {
    expandPanel.setAttribute("aria-pressed", String(expanded));
    expandPanel.title = expanded ? "Shrink panel" : "Expand panel";
    expandPanel.setAttribute("aria-label", expandPanel.title);
    workspace.classList.toggle("expanded", expanded);
  }
  expandPanel.addEventListener("click", () => setExpanded(!workspace.classList.contains("expanded")));
  for (const tab of tabs) {
    tab.addEventListener("click", () => {
      windows.toggle(tab);
      if (compact.matches && !desktop.matches) setRail(false);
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
  window.addEventListener("popstate", restoreTab);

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
    ["Saved results", "Longevity / Anti-aging", "longevity", "", "aging antiaging citations studies bibliography library structures"],
    ["Saved results", "Generation results", "results", "", "binder filter saved runs history kind", "runs"],
    ["Saved results", "PDF report", "pdf", "", "create export print maker benchmarks review classic layout"],
    ["Library", "Disease workflow", "disease", "workflow-open", "condition catalog longevity pathway mechanism generation PDB CIF structure IDs"],
    ["Library", "Disease archive", "disease", "disease-search", "search target condition", "diseases"],
    ["Library", "Saved structures", "structures", "structure-search", "search library directory PDB CIF mmCIF", "structures"],
    ["Library", "Open local files", "structures", "structure-file", "multiple import PDB CIF mmCIF", "", "import"],
    ["Library", "Open local folder", "structures", "structure-folder", "directory files PDB CIF mmCIF", "", "folder"],
    ["Settings", "Model defaults", "model", "", "research provider"],
    ["Settings", "Power-Ups · API keys", "power", "", "powerups add edit remove encrypted providers"],
    ["Settings", "Machines & SSH", "machines", "machine-search", "host local remote CPU search"],
  ];

  const searchTargets = [
    ["Library", "Longevity structures", "longevity", "longevity-structure-search", "find browse PDB CIF shortlist"],
    ["Library", "Open files in Longevity", "longevity", "longevity-files", "local structures PDB mmCIF"],
    ["Library", "Selected structures only", "longevity", "longevity-structure-only", "shortlist filter"],
    ["Library", "Clear structure shortlist", "longevity", "longevity-structure-clear", "deselect files"],
    ["Saved results", "Search studies", "longevity", "longevity-search", "citations bibliography pubmed pmid doi"],
    ["Saved results", "Publication year", "longevity", "longevity-year", "filter date"],
    ["Saved results", "Order studies", "longevity", "longevity-sort", "sort year citation"],
    ["Saved results", "Show selected studies", "longevity", "longevity-selected", "reading list"],
    ["Saved results", "Select visible studies", "longevity", "longevity-select", "multiple matching"],
    ["Saved results", "Clear study selection", "longevity", "longevity-clear", "unselect all"],
    ["Saved results", "Export citations", "longevity", "longevity-export", "reading list download"],
    ["Saved results", "Print screening records", "screening", "screening-print-options", "select saved previews PDF"],
    ["Saved results", "Print refolding records", "refolding", "refolding-print-options", "select saved previews PDF"],
    ["Settings", "File explorer", "machines", "machine-explorer-title", "browse local directory folder"],
    ["Settings", "Choose local directory", "machines", "machine-folder", "file explorer open folder"],
    ["Settings", "Find local files", "machines", "machine-file-search", "search filename explorer"],
    ["Settings", "Folder root", "machines", "machine-root", "file explorer directory"],
    ["Settings", "Parent folder", "machines", "machine-up", "file explorer up"],
    ["Settings", "Show more files", "machines", "machine-more", "explorer list"],
    ["Settings", "Select matching files", "machines", "machine-select-matching", "explorer multiple"],
    ["Settings", "Clear file selection", "machines", "machine-clear-selection", "explorer"],
    ["Settings", "Selected file paths", "machines", "machine-selected", "explorer list"],
    ["Settings", "Close local directory", "machines", "machine-close-folder", "explorer folder"],
    ["Viewer", "Show synthetic cage", "viewer", "viewer-cage", "atomic sample"],
    ["Viewer", "Keyboard controls", "viewer", "shortcuts", "help shortcuts navigation", "", "keyboard"],
    ["Viewer", "MP4 duration", "dynamics", "movie-duration", "movie length"],
    ["Viewer", "Custom clip length", "dynamics", "movie-seconds", "MP4 seconds duration"],
    ["Viewer", "Rotate structure", "dynamics", "dynamic-spin", "auto spin"],
    ["Viewer", "Reset camera", "dynamics", "dynamic-reset", "orientation angle view"],
    ["Viewer", "MP4 cycles", "dynamics", "movie-cycles", "multiple turns repeats"],
    ["Viewer", "Loop video preview", "dynamics", "movie-loop", "continuous repeat unlimited MP4"],
    ["Viewer", "Loop frames", "dynamics", "frame-loop", "continuous repeat playback unlimited"],
    ["Viewer", "Choose a frame", "dynamics", "frame-select", "frame picker model"],
    ["Viewer", "Coordinate model", "viewer", "viewer-model", "choose frame multiple"],
    ["Viewer", "Previous frame", "dynamics", "frame-prev", "step back"],
    ["Viewer", "Next frame", "dynamics", "frame-next", "step forward"],
    ["Viewer", "Visible layers", "viewer", "display-layers", "ribbon atoms only both"],
    ["Viewer", "Ribbon colors", "viewer", "ribbon-colors", "secondary palette"],
    ["Library", "Filter by source", "structures", "structure-source", "local saved files"],
    ["Library", "Browse local files", "structures", "local-file", "previous next imported list multiple"],
    ["Library", "Previous local file", "structures", "local-prev", "back"],
    ["Library", "Next local file", "structures", "local-next", "forward"],
    ["Library", "Remove from list", "structures", "local-remove", "local file"],
    ["Library", "Clear local list", "structures", "forget-folder", "files"],
    ["Library", "Show all structures", "structures", "clear-scope", "reset filter"],
    ["Saved results", "Filter PDF runs", "pdf", "pdf-search", "multiple select matching reports"],
    ["Saved results", "Select matching runs", "pdf", "pdf-select-matching", "filter PDF"],
    ["Saved results", "Deselect matching runs", "pdf", "pdf-deselect-matching", "filter PDF"],
    ["Library", "Filter by binder", "results", "binder-filter", "kind"],
    ["Library", "Search saved runs", "results", "run-search", "history target results"],
    ["Library", "Order saved runs", "results", "run-order", "sort newest oldest name disease"],
    ["Saved results", "Browse report types", "results", "report-category", "all files saved archive"],
    ["Saved results", "Find a report", "results", "report-search", "search filename PDF CSV JSON"],
    ["Saved results", "Use matches for PDF", "results", "results-to-pdf", "select multiple results"],
    ["Settings", "Molecular checkpoint", "model", "checkpoint", "model revision"],
    ["Runs", "Generation checkpoint", "home", "checkpoint-choice", "original modified switch"],
    ["Runs", "Generations per structure", "home", "generations-per-structure", "count replicates designs"],
    ["Runs", "Run selected", "home", "run-selected", "screen refold generation validation"],
    ["Runs", "Select installed screens", "home", "screens-all", "all screens"],
    ["Runs", "Select recommended screens", "home", "screens-recommended", "recommended"],
    ["Viewer", "Representation", "viewer", "display-style", "display style cartoon wireframe ball stick space filling"],
    ["Viewer", "Rotation speed", "viewer", "speed", "slow normal fast"],
    ["Viewer", "Auto-rotate", "viewer", "auto-spin", "spin pause resume motion"],
    ["Viewer", "Reticle", "viewer", "reticle-toggle", "overlay rings"],
    ["Viewer", "Orientation axes", "viewer", "axis-toggle", "axis overlay"],
    ["Viewer", "Reset view", "viewer", "reset-view", "zoom center"],
    ["Viewer", "Expand across page", "viewer", "page-view", "fit window enlarge molecular viewer"],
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
    ["Saved results", "Follow current run", "pdf", "pdf-follow-run", "automatic selection"],
    ["Saved results", "Select report runs", "pdf", "pdf-all", "PDF all clear"],
    ["Saved results", "Create PDF report", "pdf", "pdf-create", "generate print"],
    ["Saved results", "Download PDF", "pdf", "pdf-download", "save document"],
    ["Saved results", "Archived PDFs", "pdf", "saved-pdf", "open existing"],
    ["Saved results", "Saved dynamics", "dynamics", "saved-dynamics", "records"],
    ["Settings", "Save model defaults", "model", "save-models", "preferences"],
    ["Settings", "Refresh machines", "machines", "refresh-machines", "hosts SSH"],
  ];

  for (const tab of tabs.slice(1)) {
    const id = tab.getAttribute("aria-controls");
    optionPage.append(option(id, tab.dataset.title));
    const refresh = element(id).querySelector("[data-refresh]");
    if (refresh) {
      refresh.id = "refresh-" + id;
      searchTargets.push(["Library", "Refresh " + tab.dataset.title, id, refresh.id, "reload archive"]);
    }
  }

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
    searchTargets.push(["Saved results", "Saved run · " + title, id, section.querySelector("select").id, "open report"]);
    const local = section.querySelector('input[type="file"]');
    if (local) {
      local.id = "local-" + id;
      searchTargets.push(["Saved results", "Local report · " + title, id, local.id, "open import CSV JSON TSV TXT"]);
    }
  }

  function renderOptions() {
    const query = optionSearch.value.trim();
    const page = optionPage.value;
    const list = [...shortcuts];
    if (query || page) {
      element("option-status").after(optionList);
      for (const entry of searchTargets) {
        const target = element(entry[3]);
        if (target && !target.closest("[hidden]:not(.panel-content)")) list.push(entry);
      }
      for (const provider of providers) {
        list.push(["Providers", provider.label + " model", "model", "model-" + provider.id, "research default"]);
        list.push(["Providers", provider.label + " keys", "power", "add-" + provider.id, "api power-ups add edit remove"]);
      }
    } else {
      element("show-cage").before(optionList);
    }
    const groups = new Map();
    let count = 0;
    for (const [category, label, id, jump, keywords, counter, icon] of list) {
      if (page && page !== "all" && page !== id) continue;
      const title = element("tab-" + id).dataset.title;
      if (!matches(query, category, label, keywords, title)) continue;
      const group = page ? title : category;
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
    feedback("option-status", !count ? "No matching options. Try a different page or search." :
      page || query ? count + (count === 1 ? " option" : " options") + " · ↗ opens a tab" : "");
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
  optionPage.addEventListener("change", () => {
    optionSearch.value = "";
    renderOptions();
  });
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
    if (event.target.closest("#ai-search")) return;
    if (event.key === "/" && !event.ctrlKey && !event.metaKey && !event.altKey &&
        !event.target.closest("input:not([type=checkbox], [type=file]),textarea,[contenteditable]")) {
      event.preventDefault();
      openPanel(tabs[0], { jump: "option-search" });
      optionPage.value = "";
      renderOptions();
      optionSearch.select();
    } else if (event.key === "Escape" && workspace.dataset.panel === "open") {
      if (event.target.type === "search" && event.target.value) return;
      event.preventDefault();
      if (desktop.matches && windows.maximized()) windows.toggleSize();
      else if (inlineSection) returnToMenu();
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
      if ((optionSearch.value || optionPage.value) && !optionList.contains(document.activeElement)) renderOptions();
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
  const runOrder = element("run-order");
  const machineSearch = element("machine-search");
  const filePicker = element("structure-file");
  const folderPicker = element("structure-folder");
  const localPicker = element("local-file");
  const sourceFilter = element("structure-source");
  const cageButton = element("show-cage");
  const structureLimit = 12 * 1024 * 1024;
  let library = null;
  let archiveScope = null;
  let selection = 0;
  let hosts = null;
  let localFiles = [];
  let localIndex = -1;
  let pendingLocalRead;
  const refreshButtons = document.querySelectorAll("[data-refresh]");

  function matches(query, ...fields) {
    const source = fields.join(" ").toLowerCase();
    return query.trim().toLowerCase().split(/\s+/).every((term) => source.includes(term));
  }

  const workflowFrame = element("workflow-frame");
  const workflowClose = element("workflow-close");
  let workflowWatch = 0;

  function showWorkflow(status) {
    const page = typeof status.url === "string" && status.url.startsWith("/workflow/live/") ? status.url : "";
    if (!page) {
      feedback("workflow-status", "The disease workflow could not be shown in this page. Restart the game UI from its desktop icon, then open it again.", true);
      return;
    }
    workflowFrame.src = page + (page.includes("?") ? "&" : "?") + "open=" + Date.now();
    workflowFrame.hidden = false;
    workflowClose.hidden = false;
    feedback("workflow-status", "The disease workflow is open. Continue through pathway search, mechanism of action, and generation.");
    clearInterval(workflowWatch);
    workflowWatch = setInterval(async () => {
      try {
        const current = await request("/api/workflow");
        if (!current.running) {
          workflowFrame.hidden = true;
          workflowFrame.removeAttribute("src");
          workflowClose.hidden = true;
          feedback("workflow-status", "The disease workflow has closed.");
          clearInterval(workflowWatch);
        }
      } catch {
        // Leave the open panel in place when a status check fails.
      }
    }, 3000);
  }

  element("workflow-open").addEventListener("click", async () => {
    const button = element("workflow-open");
    button.disabled = true;
    feedback("workflow-status", "Opening the disease workflow…");
    try {
      showWorkflow(await request("/api/workflow", { body: {} }));
    } catch (error) {
      feedback("workflow-status", error.message, true);
    } finally {
      button.disabled = false;
    }
  });

  workflowClose.addEventListener("click", async () => {
    workflowClose.disabled = true;
    try {
      await request("/api/workflow/stop", { body: {} });
      clearInterval(workflowWatch);
      workflowFrame.hidden = true;
      workflowFrame.removeAttribute("src");
      workflowClose.hidden = true;
      feedback("workflow-status", "The disease workflow is closed.");
    } catch (error) {
      feedback("workflow-status", error.message, true);
    } finally {
      workflowClose.disabled = false;
    }
  });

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
    const matchesForPDF = [];
    const ordered = library.runs.slice();
    const order = runOrder.value;
    if (order === "oldest") ordered.reverse();
    if (order === "name" || order === "disease") {
      ordered.sort((a, b) => a[order].localeCompare(b[order], undefined, {numeric: true}));
    }
    for (const run of ordered) {
      const kind = run.binder || "Unrecorded";
      if (binderFilter.value && kind !== binderFilter.value) continue;
      if (!matches(runSearch.value, run.disease, run.target, run.name, kind, run.savedAt)) continue;
      matchesForPDF.push(run.id);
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
    window.gameRecords.setMatches(matchesForPDF);
    const label = rows.length ? `${rows.length} saved ${rows.length === 1 ? "run" : "runs"}` : "No matching runs.";
    feedback("run-status", label + (library.truncated ? " · Structure index limited" : ""));
  }

  function browseScope(scope) {
    archiveScope = scope;
    sourceFilter.value = scope ? "saved" : "all";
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
    sourceFilter.disabled = Boolean(archiveScope);
    if (archiveScope) {
      element("scope-name").textContent = [archiveScope.disease, archiveScope.target, archiveScope.name].filter(Boolean).join(" · ");
    } else if (sourceFilter.value !== "saved") {
      for (const [index, file] of localFiles.entries()) {
        if (!matches(query, file.webkitRelativePath, file.name)) continue;
        const item = button(file.name, () => visitLocal(index), "result-button");
        item.append(node("span", "Local " + (index + 1) + " · " + (file.webkitRelativePath || file.name)));
        results.push(item);
      }
    }
    const saved = sourceFilter.value === "local" ? [] : library?.structures || [];
    for (const structure of saved) {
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

  // The bibliography contains no structure IDs. Keep the view-only shortlist
  // independent of both citation checkboxes and the current saved run.
  const longevityFiles = element("longevity-files");
  const longevitySearch = element("longevity-structure-search");
  const longevityList = element("longevity-structure-list");
  const longevityOnly = element("longevity-structure-only");
  const longevityClear = element("longevity-structure-clear");
  const longevityStatus = "longevity-structure-status";
  const shortlist = new Set();
  const viewButtons = new Map();
  let viewedKey;

  function markViewed(key) {
    viewButtons.get(viewedKey)?.removeAttribute("aria-current");
    viewedKey = key;
    viewButtons.get(key)?.setAttribute("aria-current", "true");
  }

  function updateShortlist() {
    longevityClear.disabled = longevityOnly.disabled = !shortlist.size;
    if (!shortlist.size) longevityOnly.checked = false;
    const count = viewButtons.size;
    const summary = !library && !localFiles.length ? "Library unavailable" :
      count ? count + " shown" : "No matching structures";
    feedback("longevity-structure-count", summary + " · " + shortlist.size + " selected" +
      (library?.truncated ? " · Limited index" : ""));
  }

  function renderLongevityStructures() {
    const entries = [...localFiles, ...(library?.structures || [])];
    const available = new Set(entries.map(item => item.id ?? item));
    for (const key of shortlist) if (!available.has(key)) shortlist.delete(key);
    if (!available.has(viewedKey)) markViewed(undefined);
    if (!shortlist.size) longevityOnly.checked = false;
    const names = new Map(library?.runs.map(run => [run.id, run.name]));
    const rows = document.createDocumentFragment();
    viewButtons.clear();
    for (const [index, entry] of entries.entries()) {
      const key = entry.id ?? entry;
      if (longevityOnly.checked && !shortlist.has(key)) continue;
      const source = entry instanceof File
        ? ["Local " + (index + 1), entry.webkitRelativePath].filter(Boolean).join(" · ")
        : [entry.disease, entry.target, names.get(entry.runId)].filter(Boolean).join(" · ") || "Project example";
      if (!matches(longevitySearch.value, entry.name, source)) continue;
      const row = node("div", "", "structure-choice");
      const check = node("input");
      check.type = "checkbox";
      check.checked = shortlist.has(key);
      check.setAttribute("aria-label", "Select " + entry.name + " · " + source);
      check.onchange = () => {
        if (check.checked) shortlist.add(key);
        else shortlist.delete(key);
        if (longevityOnly.checked) renderLongevityStructures();
        else updateShortlist();
      };
      const view = button(entry.name, () => void showStructure(entry, longevityStatus), "result-button");
      view.append(node("span", source));
      if (key === viewedKey) view.setAttribute("aria-current", "true");
      viewButtons.set(key, view);
      row.append(check, view);
      rows.append(row);
    }
    longevityList.replaceChildren(rows);
    updateShortlist();
  }
  longevitySearch.oninput = () => {
    renderLongevityStructures();
    longevityList.scrollTop = 0;
  };
  longevityOnly.onchange = renderLongevityStructures;
  longevityClear.onclick = () => {
    shortlist.clear();
    renderLongevityStructures();
  };

  function canSwitchFile(status = "structure-status") {
    if (!window.gameMovie.recording) return true;
    feedback(status, "Finish or cancel the recording before switching files.", true);
    return false;
  }

  async function showStructure(entry, status = "structure-status") {
    if (!canSwitchFile(status)) return;
    const { name } = entry;
    const local = entry instanceof File;
    const format = local ? (/\.pdb$/i.test(name) ? "pdb" : "cif") : entry.format;
    const current = ++selection;
    if (local) pendingLocalRead = current;
    window.gameViewer.setLoading(true);
    if (status !== longevityStatus) feedback(longevityStatus, "");
    else feedback("structure-status", "");
    feedback(status, "Loading coordinates…");
    try {
      const coordinates = local ? await entry.text() : await request("/api/view/" + entry.id);
      if (current !== selection) return;
      await window.gameViewer.load(coordinates, format, name);
      if (current !== selection) return;
      markViewed(entry.id ?? entry);
      if (local && status === longevityStatus) {
        localPicker.selectedIndex = localIndex = localFiles.indexOf(entry);
      }
      cageButton.hidden = false;
      setExpanded(false);
      feedback(status, `Viewing ${name}`);
      if (status === longevityStatus) feedback("structure-status", `Viewing ${name}`);
    } catch (error) {
      if (current === selection) feedback(status, error.message, true);
    } finally {
      if (pendingLocalRead === current) pendingLocalRead = undefined;
      if (current === selection) window.gameViewer.setLoading(false);
    }
  }

  function showSaved(structure) {
    if (structure.runId) window.gameRecords.selectRun(structure.runId);
    return showStructure(structure);
  }

  function refreshLocal(index) {
    const choices = document.createDocumentFragment();
    localFiles.forEach((file, i) => choices.append(option(i, (i + 1) + " · " + (file.webkitRelativePath || file.name))));
    localPicker.replaceChildren(choices);
    localPicker.selectedIndex = localIndex = index;
    element("local-collection").hidden = !localFiles.length;
    element("local-prev").disabled = element("local-next").disabled = localFiles.length < 2;
    renderStructures();
    renderLongevityStructures();
  }

  function visitLocal(index) {
    if (!localFiles.length) return;
    if (!canSwitchFile()) {
      // A native select changes its value before firing the change event.
      localPicker.selectedIndex = localIndex;
      return;
    }
    localIndex = (index + localFiles.length) % localFiles.length;
    localPicker.selectedIndex = localIndex;
    void showStructure(localFiles[localIndex]);
  }

  function addLocal(entries, fromLongevity = false) {
    if (!entries.length || !canSwitchFile(fromLongevity ? longevityStatus : "structure-status")) return;
    const files = entries.filter(file => /\.(?:mmcif|cif|pdb)$/i.test(file.name) &&
      file.size > 0 && file.size <= structureLimit);
    const skipped = entries.length - files.length;
    feedback(fromLongevity ? "longevity-file-status" : "file-status",
      skipped ? `Skipped ${skipped}. Choose nonempty PDB or mmCIF files up to 12 MiB each.` : "", Boolean(skipped));
    if (!files.length) {
      return;
    }
    const index = localFiles.length;
    localFiles = localFiles.concat(files);
    if (fromLongevity) {
      for (const file of files) shortlist.add(file);
      element("longevity-structures").open = true;
      longevitySearch.value = "";
      refreshLocal(index);
      longevityList.scrollTop = 0;
      void showStructure(files[0], longevityStatus);
      return;
    }
    archiveScope = null;
    structureSearch.value = "";
    sourceFilter.value = "local";
    refreshLocal(index);
    visitLocal(index);
  }

  for (const picker of [filePicker, folderPicker, longevityFiles]) {
    picker.onchange = () => {
      const files = Array.from(picker.files);
      picker.value = "";
      addLocal(files, picker === longevityFiles);
    };
  }
  const scene = document.querySelector(".scene");
  scene.addEventListener("dragover", event => {
    if (!event.dataTransfer.types.includes("Files")) return;
    event.preventDefault();
    event.dataTransfer.dropEffect = "copy";
    scene.classList.add("file-hover");
  });
  scene.addEventListener("dragleave", event => {
    if (!scene.contains(event.relatedTarget)) scene.classList.remove("file-hover");
  });
  scene.addEventListener("drop", event => {
    scene.classList.remove("file-hover");
    if (!event.dataTransfer.types.includes("Files")) return;
    event.preventDefault();
    useTool("structures");
    addLocal(Array.from(event.dataTransfer.files));
  });
  localPicker.onchange = () => visitLocal(localPicker.selectedIndex);
  element("local-prev").onclick = () => visitLocal(localPicker.selectedIndex - 1);
  element("local-next").onclick = () => visitLocal(localPicker.selectedIndex + 1);
  element("local-remove").onclick = () => {
    if (!canSwitchFile()) return;
    const index = localPicker.selectedIndex;
    localFiles.splice(index, 1);
    if (!localFiles.length) return element("forget-folder").click();
    const next = Math.min(index, localFiles.length - 1);
    refreshLocal(next);
    visitLocal(next);
  };
  sourceFilter.onchange = renderStructures;
  element("forget-folder").addEventListener("click", () => {
    if (!canSwitchFile()) return;
    if (pendingLocalRead === selection) {
      ++selection;
      feedback(longevityStatus, "");
      window.gameViewer.setLoading(false);
    }
    localFiles = [];
    if (sourceFilter.value === "local") sourceFilter.value = "all";
    refreshLocal(-1);
    feedback("file-status", "List cleared. The current view stays open.");
  });
  element("clear-scope").addEventListener("click", () => browseScope(null));

  element("viewer-cage").addEventListener("click", () => cageButton.click());
  cageButton.addEventListener("click", async () => {
    const current = ++selection;
    await window.gameViewer.showCage();
    if (current !== selection) return;
    markViewed(undefined);
    feedback(longevityStatus, "");
    window.gameViewer.setLoading(false);
    cageButton.hidden = true;
    setExpanded(false);
    renderStructures();
  });
  diseaseSearch.addEventListener("input", renderDiseases);
  runSearch.addEventListener("input", renderRuns);
  binderFilter.addEventListener("change", renderRuns);
  runOrder.addEventListener("change", renderRuns);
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
      renderLongevityStructures();
      showSelectedRun();
      const example = library.structures.find(item => !item.runId && !item.disease);
      if (!selection && example) void showSaved(example);
    } catch (error) {
      feedback("disease-status", error.message, true);
      feedback("run-status", error.message, true);
      feedback("structure-status", error.message, true);
      if (!library) renderLongevityStructures();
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

  function startChoice(kind, item) {
    const row = node("label", "", "check-line");
    const box = document.createElement("input");
    box.type = "checkbox";
    box.dataset.kind = kind;
    box.dataset.method = item.id;
    box.setAttribute("aria-label", item.label);
    row.append(box, node("span", item.label));
    return row;
  }

  function boxes(kind) {
    return [...document.querySelectorAll(`#home-start input[data-kind="${kind}"]`)];
  }

  function setChecks(kind, mode) {
    for (const box of boxes(kind)) {
      if (box.disabled) {
        box.checked = false;
        continue;
      }
      box.checked = mode === "all" || (mode === "recommended" && box.dataset.recommended === "1");
    }
  }

  function applyPlan(plan) {
    for (const group of ["screen", "refold", "validation"]) {
      const rows = plan[group === "screen" ? "screens" : group === "refold" ? "refolds" : "validation"] || [];
      const byId = new Map(rows.map((item) => [item.id, item]));
      for (const box of boxes(group)) {
        const item = byId.get(box.dataset.method);
        if (!item) continue;
        box.disabled = item.installed === false;
        box.dataset.recommended = item.recommended ? "1" : "";
        box.title = item.reason || "";
        if (box.disabled) box.checked = false;
      }
    }
  }

  function generationCount() {
    const raw = element("generations-per-structure").value.trim();
    if (!/^[0-9]+$/.test(raw)) return null;
    const count = Number(raw);
    return Number.isSafeInteger(count) && count >= 1 ? count : null;
  }

  function showCheckpoints(listed) {
    const select = element("checkpoint-choice");
    const choices = listed?.choices;
    if (!Array.isArray(choices) || !choices.length) return;
    const current = select.value;
    select.replaceChildren(...choices.map((item) => {
      const option = new Option(item.label, item.id);
      option.disabled = item.available === false;
      return option;
    }));
    const available = choices.filter((item) => item.available !== false).map((item) => item.id);
    select.value = available.includes(current) ? current : (available.includes(listed.selected) ? listed.selected : available[0]);
    select.disabled = available.length === 0;
    element("checkpoint-note").textContent = listed.note || "";
  }

  let starting = false;
  async function runSelected() {
    if (starting) return;
    const chosen = [...document.querySelectorAll("#home-start input[type=checkbox]:checked")];
    if (!chosen.length) {
      feedback("start-status", "Select generation, a screen, a refold, a results action, or a validation check.", true);
      return;
    }
    const runId = window.gameRecords.selectedId();
    if (!runId) {
      feedback("start-status", "Select a saved run in Generation Results.", true);
      return;
    }
    const wantsGeneration = chosen.some((box) => box.dataset.kind === "proteina");
    const generations = generationCount();
    if (wantsGeneration && generations === null) {
      feedback("start-status", "Generations per structure must be a positive whole number.", true);
      return;
    }
    starting = true;
    const button = element("run-selected");
    button.disabled = true;
    const lines = [];
    try {
      for (let index = 0; index < chosen.length; index += 1) {
        const box = chosen[index];
        feedback("start-status", `Running ${index + 1} of ${chosen.length}…`);
        const body = { kind: box.dataset.kind, runId };
        if (box.dataset.method) body.method = box.dataset.method;
        if (body.kind === "proteina" || body.kind === "design") body.checkpoint = element("checkpoint-choice").value;
        if (body.kind === "proteina") body.generations = generations;
        const answer = await request("/api/start", { body });
        lines.push(answer.sentence || "Started.");
      }
      feedback("start-status", lines.join(" "));
    } catch (error) {
      lines.push(error.message || "That did not start.");
      feedback("start-status", lines.join(" "), true);
    } finally {
      starting = false;
      button.disabled = false;
    }
  }

  async function loadStarts() {
    try {
      const data = await request("/api/starts");
      element("start-proteina-label").textContent = data.proteina.label;
      showCheckpoints(data.checkpoints);
      element("start-design-list").replaceChildren(...data.designs.map((item) => startChoice("design", item)));
      element("start-screen-list").replaceChildren(...data.screens.map((item) => startChoice("screen", item)));
      element("start-refold-list").replaceChildren(...data.refolds.map((item) => startChoice("refold", item)));
      element("start-results-list").replaceChildren(...data.results.map((item) => startChoice("results", item)));
      element("start-validation-list").replaceChildren(...data.validation.map((item) => startChoice("validation", item)));
      element("start-screen-count").textContent = String(data.screens.length);
      element("start-refold-count").textContent = String(data.refolds.length);
      element("start-results-count").textContent = String(data.results.length);
      element("start-validation-count").textContent = String(data.validation.length);
      if (latestPlan) usePlan(latestPlan);
      element("run-availability").hidden = true;
      element("home-start").hidden = false;
    } catch (error) {
      const unsupported = [404, 405, 501].includes(error.status);
      element("run-availability-message").textContent = unsupported
        ? "Run controls are unavailable on this server."
        : "Run controls couldn’t load. Check the local connection or open a saved report.";
    }
  }

  for (const control of refreshButtons) control.addEventListener("click", loadLibrary);
  element("refresh-machines").addEventListener("click", () => void loadMachines(true));
  machineSearch.addEventListener("input", renderMachines);
  element("run-selected").addEventListener("click", () => void runSelected());
  element("screens-all").addEventListener("click", () => setChecks("screen", "all"));
  element("screens-recommended").addEventListener("click", () => setChecks("screen", "recommended"));
  element("screens-none").addEventListener("click", () => setChecks("screen", "none"));
  window.addEventListener("game-run", () => {
    showSelectedRun();
    void loadPlan();
  });

  let plannedRun = "";
  let latestPlan = null;
  function usePlan(plan) {
    applyPlan(plan);
    setChecks("screen", "recommended");
    setChecks("validation", "recommended");
  }
  async function loadPlan() {
    const runId = window.gameRecords.selectedId();
    if (!runId || runId === plannedRun) return;
    try {
      const plan = await request("/api/plan?runId=" + encodeURIComponent(runId));
      plannedRun = runId;
      latestPlan = plan;
      if (document.querySelector("#start-screen-list input")) usePlan(plan);
    } catch (error) {
      if (error.status !== 404) feedback("start-status", error.message || "The run plan could not be read.", true);
    }
  }
  renderOptions();
  restoreTab();
  setupAI(request, feedback);
  void loadSettings();
  void loadLibrary();
  void loadStarts();
})();

function setupAI(request, feedback) {
  const ui = name => document.getElementById("ai-" + name);
  const root = ui("search");
  const panel = ui("panel");
  const toggle = ui("toggle");
  const provider = ui("provider");
  const message = ui("text");
  const choice = ui("message-choice");
  const messageName = ui("message-name");
  const saveFields = ui("save-fields");
  const send = ui("send");
  const encoder = new TextEncoder();
  const savedKey = "game-ui-ai-saved-messages-v1";
  let providers = new Map();
  let presets = new Map();
  let saved = readSavedMessages();
  let loading = false;
  let loadingPresets = false;
  let sending = false;
  let saving = false;

  function readSavedMessages() {
    try {
      const data = JSON.parse(localStorage.getItem(savedKey) || "[]");
      if (Array.isArray(data)) return data.filter(item => item && typeof item.id === "string" &&
        typeof item.label === "string" && typeof item.message === "string" && typeof item.preset === "string");
    } catch { /* Saved messages are optional when browser storage is blocked. */ }
    return [];
  }

  function renderMessageChoices(value = choice.value) {
    choice.replaceChildren(new Option("Write a message", ""));
    const groups = [
      ["Prepared messages", [...presets.values()], "preset:"],
      ["Saved custom messages", saved, "saved:"],
    ];
    for (const [label, entries, prefix] of groups) {
      if (!entries.length) continue;
      const group = document.createElement("optgroup");
      group.label = label;
      for (const item of entries) group.append(new Option(item.label, prefix + item.id));
      choice.append(group);
    }
    choice.value = value;
    if (choice.selectedIndex < 0) choice.value = "";
  }

  function selectedSavedMessage() {
    return saved.find(item => choice.value === "saved:" + item.id);
  }

  function selectedPreset() {
    return choice.value.startsWith("preset:") ? choice.value.slice(7) : selectedSavedMessage()?.preset || "";
  }

  function draft() {
    const body = { provider: provider.value, model: providers.get(provider.value)?.model || "", message: message.value };
    const preset = selectedPreset();
    if (preset) body.preset = preset;
    return body;
  }

  function syncSend() {
    const body = draft();
    const preset = presets.get(body.preset);
    const missingContext = preset?.placeholders?.some(field => body.message.includes(field)) ?? false;
    const missingPreset = Boolean(body.preset && !preset);
    const tooLong = encoder.encode(body.message).length > 12000 ||
      encoder.encode(JSON.stringify(body)).length > 16384;
    const hasText = Boolean(body.message.trim());
    const locked = sending || saving;
    let help = "Send shares this text with the selected provider.";
    if (tooLong) help = "Shorten the message to fit the 12 KB text limit.";
    else if (missingContext) help = "Fill in the bracketed fields before sending this message.";
    else if (missingPreset) help = "This prepared message is unavailable. Reopen the panel to retry.";
    ui("send-help").textContent = help;
    provider.disabled = loading || locked || providers.size === 0;
    choice.disabled = locked;
    message.readOnly = locked;
    messageName.disabled = locked;
    ui("save-message").disabled = locked || !hasText || tooLong;
    ui("save-confirm").disabled = locked || !hasText || tooLong || !messageName.value.trim();
    ui("save-cancel").disabled = saving;
    ui("delete-message").hidden = !selectedSavedMessage();
    ui("delete-message").disabled = locked;
    send.disabled = provider.disabled || !body.provider || !hasText || tooLong || missingContext || missingPreset;
    send.textContent = sending ? "Sending..." : "Send";
  }

  async function loadPresets() {
    if (loadingPresets || presets.size) return;
    loadingPresets = true;
    try {
      const data = await request("/api/ai/presets");
      presets = new Map(data.presets.map(item => [item.id, item]));
      renderMessageChoices();
      feedback("ai-presets-status", "");
    } catch (error) {
      const oldLauncher = [404, 405, 501].includes(error.status);
      feedback("ai-presets-status", oldLauncher
        ? "Restart Game UI to load prepared and saved message controls."
        : "Prepared messages could not load. Reopen the panel to retry.", true);
    } finally {
      loadingPresets = false;
      syncSend();
    }
  }

  function showSaveFields(show) {
    saveFields.hidden = !show;
    ui("save-message").setAttribute("aria-expanded", String(show));
    if (show) {
      messageName.value = selectedSavedMessage()?.label || "";
      messageName.focus();
      messageName.select();
    }
    syncSend();
  }

  async function saveMessage() {
    if (ui("save-confirm").disabled || saveFields.hidden) return;
    const selected = selectedSavedMessage();
    const preset = selectedPreset();
    const original = { label: messageName.value.trim(), message: message.value };
    let stored = false;
    saving = true;
    syncSend();
    feedback("ai-saved-status", "Saving message...");
    try {
      const clean = await request("/api/ai/scrub-message", { body: original });
      const latest = readSavedMessages();
      const sameName = latest.find(item => item.label.toLowerCase() === clean.label.toLowerCase());
      if (sameName && sameName.id !== selected?.id) {
        feedback("ai-saved-status", "That name is already used. Choose a different name.", true);
        return;
      }
      const entry = { id: sameName?.id || crypto.randomUUID(), label: clean.label, message: clean.message, preset };
      const next = sameName ? latest.map(item => item.id === entry.id ? entry : item) : [...latest, entry];
      localStorage.setItem(savedKey, JSON.stringify(next));
      saved = next;
      message.value = entry.message;
      renderMessageChoices("saved:" + entry.id);
      showSaveFields(false);
      stored = true;
      const redacted = clean.label !== original.label || clean.message !== original.message;
      feedback("ai-saved-status", redacted ? "Saved after removing credentials or personal paths." : "Message saved in this browser.");
    } catch {
      feedback("ai-saved-status", "Could not save the message. Check the local launcher and browser storage.", true);
    } finally {
      saving = false;
      syncSend();
      if (stored) choice.focus({preventScroll: true});
    }
  }

  ui("save-message").onclick = () => showSaveFields(saveFields.hidden);
  ui("save-confirm").onclick = () => void saveMessage();
  ui("save-cancel").onclick = () => {
    showSaveFields(false);
    ui("save-message").focus({preventScroll: true});
  };
  messageName.addEventListener("input", syncSend);
  messageName.addEventListener("keydown", event => {
    if (event.key !== "Enter" || event.isComposing) return;
    event.preventDefault();
    void saveMessage();
  });
  ui("delete-message").onclick = () => {
    const selected = selectedSavedMessage();
    if (!selected || sending || saving) return;
    try {
      const next = readSavedMessages().filter(item => item.id !== selected.id);
      localStorage.setItem(savedKey, JSON.stringify(next));
      saved = next;
      renderMessageChoices(selected.preset ? "preset:" + selected.preset : "");
      showSaveFields(false);
      choice.focus({preventScroll: true});
      feedback("ai-saved-status", "Saved message deleted. The draft is still in the composer.");
    } catch {
      feedback("ai-saved-status", "Could not delete the saved message.", true);
    }
  };
  choice.addEventListener("change", () => {
    const selected = selectedSavedMessage() || presets.get(selectedPreset());
    if (selected) message.value = selected.message;
    showSaveFields(false);
    feedback("ai-saved-status", "");
  });
  window.addEventListener("storage", event => {
    if (event.key !== savedKey && event.key !== null) return;
    saved = readSavedMessages();
    renderMessageChoices();
    syncSend();
  });
  renderMessageChoices();
  syncSend();

  async function loadProviders() {
    if (loading) return;
    loading = true;
    syncSend();
    feedback("ai-providers-status", "Checking configured providers...");
    try {
      const data = await request("/api/ai/providers");
      const selected = provider.value;
      providers = new Map(data.providers.map(item => [item.id, item]));
      provider.replaceChildren(new Option("Choose a provider", ""), ...data.providers.map(
        item => new Option(item.label + " (" + item.model + ")", item.id)
      ));
      provider.value = providers.has(selected) ? selected : "";
      ui("keys").hidden = providers.size > 0;
      feedback("ai-providers-status", providers.size ? "" : "Add a provider key to send a message.");
    } catch {
      providers = new Map();
      provider.replaceChildren(new Option("Choose a provider", ""));
      ui("keys").hidden = false;
      feedback("ai-providers-status", "Could not load AI providers. Reopen this panel to retry.", true);
    } finally {
      loading = false;
      syncSend();
    }
  }

  provider.addEventListener("change", syncSend);
  message.addEventListener("input", syncSend);
  ui("form").addEventListener("submit", async event => {
    event.preventDefault();
    if (send.disabled) return;
    const body = draft();
    const selected = providers.get(body.provider);
    sending = true;
    syncSend();
    feedback("ai-status", "Waiting for " + selected.label + "...");
    try {
      const answer = await request("/api/ai/message", { body });
      ui("reply-heading").textContent = selected.label + " (" + answer.model + ")";
      ui("reply").textContent = answer.reply;
      ui("answer").hidden = false;
      feedback("ai-status", "Reply received.");
    } catch (error) {
      feedback("ai-status", error.message || "The message could not be sent.", true);
      if (error.status === 409) void loadProviders();
    } finally {
      sending = false;
      syncSend();
    }
  });

  function setOpen(open) {
    panel.hidden = !open;
    toggle.setAttribute("aria-expanded", String(open));
    if (open) {
      message.focus({preventScroll: true});
      void loadProviders();
      void loadPresets();
    } else {
      toggle.focus({preventScroll: true});
    }
  }

  toggle.onclick = () => setOpen(panel.hidden);
  ui("close").onclick = () => setOpen(false);
  ui("keys").onclick = () => setOpen(false);
  root.onkeydown = event => {
    if (event.key === "Escape" && !panel.hidden) {
      event.preventDefault();
      event.stopPropagation();
      setOpen(false);
    }
  };

  const grip = ui("resize");
  function resize(w, h) {
    root.classList.remove("maximized");
    ui("fit").setAttribute("aria-label", "Maximize message panel");
    root.style.setProperty("--search-w", Math.max(300, Math.min(root.parentElement.clientWidth, w)) + "px");
    root.style.setProperty("--search-h", Math.max(220, Math.min(innerHeight - 72, h)) + "px");
  }
  let drag;
  grip.onpointerdown = event => {
    drag = {x: event.clientX, y: event.clientY, w: panel.offsetWidth, h: panel.offsetHeight};
    grip.setPointerCapture(event.pointerId);
  };
  grip.onpointermove = event => {
    if (drag) resize(drag.w + 2 * (event.clientX - drag.x), drag.h + drag.y - event.clientY);
  };
  grip.onlostpointercapture = () => { drag = null; };
  grip.onkeydown = event => {
    const delta = {ArrowUp: [0, 24], ArrowDown: [0, -24], ArrowRight: [32, 0], ArrowLeft: [-32, 0]}[event.key];
    if (!delta) return;
    event.preventDefault();
    resize(panel.offsetWidth + delta[0], panel.offsetHeight + delta[1]);
  };
  ui("fit").onclick = () => {
    const full = root.classList.toggle("maximized");
    ui("fit").setAttribute("aria-label", full ? "Restore message panel" : "Maximize message panel");
  };
}

// Keep only names and sizes from the directory picker. No file contents are read.
(() => {
  const el = id => document.getElementById("machine-" + id);
  const picker = el("folder");
  const search = el("file-search");
  const list = el("files");
  const selected = new Set();
  const order = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });
  let files = [];
  let root = "";
  let folder = "";
  let rows = [];
  let matches = [];
  let shown = 0;

  if (!("webkitdirectory" in picker)) {
    picker.parentElement.hidden = true;
    el("folder-help").textContent = "This browser does not support choosing a local folder.";
    return;
  }

  function size(bytes) {
    const units = ["B", "KiB", "MiB", "GiB", "TiB"];
    let unit = 0;
    while (bytes >= 1024 && unit < units.length - 1) {
      bytes /= 1024;
      unit++;
    }
    return bytes.toFixed(unit ? 1 : 0) + " " + units[unit];
  }

  function showSelection() {
    el("clear-selection").disabled = !selected.size;
    el("select-matching").disabled = matches.every(file => selected.has(file));
    el("selected").querySelector("summary").textContent = selected.size + (selected.size === 1 ? " file selected" : " files selected");
    el("selection").textContent = el("selected").open
      ? Array.from(selected, file => file.path).join("\n") || "Select files to see their paths here."
      : "";
  }

  function showMore() {
    const page = document.createDocumentFragment();
    for (const { name, file } of rows.slice(shown, shown + 100)) {
      const row = document.createElement(file ? "label" : "button");
      const text = document.createElement("bdi");
      text.textContent = name;
      if (file) {
        row.className = "check-line";
        const box = document.createElement("input");
        box.type = "checkbox";
        box.checked = selected.has(file);
        box.onchange = () => {
          if (box.checked) selected.add(file);
          else selected.delete(file);
          showSelection();
        };
        const bytes = document.createElement("small");
        bytes.textContent = size(file.size);
        row.append(box, text, bytes);
      } else {
        row.type = "button";
        row.setAttribute("aria-label", "Open folder " + name);
        row.onclick = () => navigate(folder + name + "/");
        row.append(text);
      }
      page.append(row);
    }
    list.append(page);
    shown = list.childElementCount;
    el("more").hidden = shown >= rows.length;
    el("more").textContent = "Show more · " + shown + " of " + rows.length;
  }

  function render() {
    const query = search.value.trim().toLowerCase();
    const folders = new Set();
    matches = [];
    for (const file of files) {
      if (!file.path.startsWith(folder)) continue;
      const path = file.path.slice(folder.length);
      if (!query && path.includes("/")) folders.add(path.slice(0, path.indexOf("/")));
      else if (!query || file.name.toLowerCase().includes(query)) matches.push(file);
    }
    rows = Array.from(folders, name => ({ name })).concat(
      matches.map(file => ({ name: file.path.slice(folder.length), file }))
    );
    const count = matches.length + (matches.length === 1 ? " file" : " files");
    const prefix = folders.size ? folders.size + (folders.size === 1 ? " folder · " : " folders · ") : "";
    el("file-count").textContent = rows.length ? prefix + count : "No matching files.";
    el("select-matching").textContent = query ? "Select matching" : "Select all files here";
    list.replaceChildren();
    list.scrollTop = 0;
    shown = 0;
    showMore();
    showSelection();
  }

  function navigate(path) {
    folder = path;
    el("path").textContent = folder;
    el("root").disabled = el("up").disabled = folder === root;
    search.value = "";
    render();
    search.focus({ preventScroll: true });
  }

  picker.onchange = () => {
    if (!picker.files.length) return;
    files = Array.from(picker.files, file => ({
      name: file.name, path: file.webkitRelativePath || file.name, size: file.size,
    }));
    picker.value = "";
    files.sort((a, b) => order.compare(a.path, b.path));
    root = files[0].path.slice(0, files[0].path.indexOf("/") + 1);
    selected.clear();
    el("browser").hidden = el("close-folder").hidden = false;
    navigate(root);
  };
  el("root").onclick = () => navigate(root);
  el("up").onclick = () => navigate(folder.slice(0, folder.lastIndexOf("/", folder.length - 2) + 1));
  search.oninput = render;
  el("more").onclick = showMore;
  el("selected").ontoggle = showSelection;
  el("select-matching").onclick = () => {
    for (const file of matches) selected.add(file);
    for (const box of list.querySelectorAll("input")) box.checked = true;
    showSelection();
  };
  el("clear-selection").onclick = () => {
    selected.clear();
    for (const box of list.querySelectorAll("input")) box.checked = false;
    showSelection();
  };
  el("close-folder").onclick = () => {
    files = rows = matches = [];
    folder = root = search.value = el("path").textContent = "";
    selected.clear();
    list.replaceChildren();
    el("selected").open = false;
    showSelection();
    el("browser").hidden = el("close-folder").hidden = true;
    picker.focus();
  };
})();

// Bibliography from longevity_studies.py (LONGEVITY_STUDIES), limited to citation, PMID and DOI.
(() => {
  const citations = [
    ["Flachsbart et al., Experimental Gerontology (2006)",16257164,"10.1016/j.exger.2005.09.008"],
    ["Herranz et al., Nature Communications (2010)",20975665,"10.1038/ncomms1001"],
    ["Satoh et al., Cell Metabolism (2013)",24011076,"10.1016/j.cmet.2013.07.013"],
    ["Mercken et al., Aging Cell (2014)",23941528,"10.1111/acel.12151"],
    ["Mitchell et al., Cell Reports (2014)",24582957,"10.1016/j.celrep.2014.01.031"],
    ["Harrison et al., Nature (2009)",19587680,"10.1038/nature08221"],
    ["Wu et al., Cell Reports (2013)",23994476,"10.1016/j.celrep.2013.07.030"],
    ["Miller et al., Aging Cell (2014)",24341993,"10.1111/acel.12194"],
    ["Mannick et al., The Lancet Healthy Longevity (2021)",33977284,"10.1016/S2666-7568(21)00062-3"],
    ["Ortega-Molina et al., Nature Aging (2024)",38849535,"10.1038/s43587-024-00635-x"],
    ["Apfeld et al., Genes & Development (2004)",15574588,"10.1101/gad.1255404"],
    ["Greer et al., Current Biology (2007)",17900900,"10.1016/j.cub.2007.08.047"],
    ["Mair et al., Nature (2011)",21331044,"10.1038/nature09706"],
    ["Stenesen et al., Cell Metabolism (2013)",23312286,"10.1016/j.cmet.2012.12.006"],
    ["Ulgherait et al., Cell Reports (2014)",25199830,"10.1016/j.celrep.2014.08.006"],
    ["Rallis et al., Scientific Reports (2017)",28281664,"10.1038/srep44257"],
    ["Weir et al., Cell Metabolism (2017)",29107506,"10.1016/j.cmet.2017.09.024"],
    ["Dos Santos et al., Aging Cell (2026)",42810392,"10.1111/acel.70721"],
    ["Qiao et al., Proteomics (2026)",42445996,"10.1002/pmic.70162"],
    ["van der Veer et al., Journal of Biological Chemistry (2007)",17307730,"10.1074/jbc.C700018200"],
    ["Stein & Imai, The EMBO Journal (2014)",24811750,"10.1002/embj.201386917"],
    ["Frederick et al., Cell Metabolism (2016)",27508874,"10.1016/j.cmet.2016.07.005"],
    ["Yoshida et al., Cell Metabolism (2019)",31204283,"10.1016/j.cmet.2019.05.015"],
    ["Chubanava et al., Cell Metabolism (2025)",40311622,"10.1016/j.cmet.2025.04.002"],
    ["Willcox et al., PNAS (2008)",18765803,"10.1073/pnas.0801030105"],
    ["Flachsbart et al., PNAS (2009)",19196970,"10.1073/pnas.0809594106"],
    ["Viviani Anselmi et al., Rejuvenation Research (2009)",19415983,"10.1089/rej.2008.0827"],
    ["Li et al., Human Molecular Genetics (2009)",19793722,"10.1093/hmg/ddp459"],
    ["Willcox et al., Aging Cell (2016)",27071935,"10.1111/acel.12452"],
    ["Flachsbart et al., Nature Communications (2017)",29234056,"10.1038/s41467-017-02183-y"],
    ["Grossi et al., Nucleic Acids Research (2018)",29733381,"10.1093/nar/gky331"],
    ["Tomás-Loba et al., Cell (2008)",19013273,"10.1016/j.cell.2008.09.034"],
    ["Atzmon et al., PNAS (2010)",19915151,"10.1073/pnas.0906191106"],
    ["Jaskelioff et al., Nature (2011)",21113150,"10.1038/nature09603"],
    ["Soerensen et al., Aging Cell (2012)",22136229,"10.1111/j.1474-9726.2011.00775.x"],
    ["Bernardes de Jesus et al., EMBO Molecular Medicine (2012)",22585399,"10.1002/emmm.201200245"],
    ["Mostoslavsky et al., Cell (2006)",16439206,"10.1016/j.cell.2005.11.044"],
    ["Kanfi et al., Nature (2012)",22367546,"10.1038/nature10815"],
    ["Tian et al., Cell (2019)",31002797,"10.1016/j.cell.2019.03.043"],
    ["Roichman et al., Nature Communications (2021)",34050173,"10.1038/s41467-021-23545-7"],
    ["Taylor et al., PNAS (2022)",35091469,"10.1073/pnas.2111176119"],
    ["Simon et al., The EMBO Journal (2022)",36215696,"10.15252/embj.2021110393"],
    ["Kuro-o et al., Nature (1997)",9363890,"10.1038/36285"],
    ["Arking et al., PNAS (2002)",11792841,"10.1073/pnas.022484299"],
    ["Kurosu et al., Science (2005)",16123266,"10.1126/science.1112766"],
    ["Semba et al., Journals of Gerontology, Series A (2011)",21474560,"10.1093/gerona/glr058"],
    ["Dubal et al., Cell Reports (2014)",24813892,"10.1016/j.celrep.2014.03.076"],
    ["Roig-Soriano et al., Molecular Therapy (2025)",39988871,"10.1016/j.ymthe.2025.02.030"],
    ["Holzenberger et al., Nature (2003)",12483226,"10.1038/nature01298"],
    ["Suh et al., PNAS (2008)",18316725,"10.1073/pnas.0705467105"],
    ["Kappeler et al., PLOS Biology (2008)",18959478,"10.1371/journal.pbio.0060254"],
    ["Bokov et al., PLOS ONE (2011)",22132081,"10.1371/journal.pone.0026891"],
    ["Xu et al., Aging Cell (2014)",23898955,"10.1111/acel.12145"],
    ["Mao et al., Nature Communications (2018)",29921922,"10.1038/s41467-018-04805-5"],
    ["Schächter et al., Nature Genetics (1994)",8136829,"10.1038/ng0194-29"],
    ["Jacobsen et al., Aging Cell (2010)",20849521,"10.1111/j.1474-9726.2010.00626.x"],
    ["Joshi et al., Nature Communications (2016)",27029810,"10.1038/ncomms11174"],
    ["Sebastiani et al., Journals of Gerontology, Series A (2019)",30060062,"10.1093/gerona/gly174"],
    ["Wolters et al., PLOS ONE (2019)",31356640,"10.1371/journal.pone.0219668"],
    ["Belloy et al., JAMA Neurology (2020)",32282020,"10.1001/jamaneurol.2020.0414"],
    ["Matheu et al., Aging Cell (2009)",19239418,"10.1111/j.1474-9726.2009.00458.x"],
    ["Baker et al., Nature (2011)",22048312,"10.1038/nature10600"],
    ["Boquoi et al., Aging Cell (2015)",25481981,"10.1111/acel.12279"],
    ["Baker et al., Nature (2016)",26840489,"10.1038/nature16932"],
    ["Grosse et al., Cell Metabolism (2020)",32485135,"10.1016/j.cmet.2020.05.002"],
    ["Valdivieso et al., Aging Cell (2026)",42649478,"10.1111/acel.70693"],
    ["Ocampo et al., Cell (2016)",27984723,"10.1016/j.cell.2016.11.052"],
    ["Browder et al., Nature Aging (2022)",37118377,"10.1038/s43587-022-00183-2"],
    ["Gill et al., eLife (2022)",35390271,"10.7554/eLife.71624"],
    ["Alle et al., Aging Cell (2022)",36251933,"10.1111/acel.13714"],
    ["Lu et al., Nature (2020)",33268865,"10.1038/s41586-020-2975-4"],
    ["Cano Macip et al., Cellular Reprogramming (2024)",38381405,"10.1089/cell.2023.0072"],
    ["Sahu et al., Science Translational Medicine (2024)",39259812,"10.1126/scitranslmed.adg1777"],
    ["Blanco & Bernabeu, Aging Cell (2011)",21668763,"10.1111/j.1474-9726.2011.00727.x"],
    ["Lopez-Mejia et al., Human Molecular Genetics (2011)",21875900,"10.1093/hmg/ddr385"],
    ["Fregoso et al., Molecular Cell (2013)",23478443,"10.1016/j.molcel.2013.02.001"],
    ["Wang et al., Journal of Cachexia, Sarcopenia and Muscle (2024)",39381961,"10.1002/jcsm.13607"],
    ["Plesa et al., Nature Aging (2026)",42875585,"10.1038/s43587-026-01234-8"],
    ["Chen et al., Genes & Development (2009)",19451219,"10.1101/gad.1779509"],
    ["Wu et al., Human Molecular Genetics (2012)",22661501,"10.1093/hmg/dds210"],
    ["Yeh et al., PLOS Biology (2019)",31593566,"10.1371/journal.pbio.3000508"],
    ["Yeh et al., International Journal of Molecular Sciences (2021)",34768917,"10.3390/ijms222111487"],
    ["Yeh et al., Journal of Biomedical Science (2022)",35871686,"10.1186/s12929-022-00838-7"],
    ["Shen et al., Journal of Biomedical Science (2024)",38263133,"10.1186/s12929-024-01005-w"],
    ["Lapierre et al., Nature Communications (2013)",23925298,"10.1038/ncomms3267"],
    ["Lin et al., Nature Communications (2018)",30353013,"10.1038/s41467-018-06624-0"],
    ["Wang et al., Neurobiology of Aging (2021)",34229273,"10.1016/j.neurobiolaging.2021.06.003"],
    ["Wong et al., Aging Cell (2023)",36419219,"10.1111/acel.13741"],
    ["Matthews et al., Cell Reports (2023)",37952157,"10.1016/j.celrep.2023.113436"],
    ["Zhang et al., eLife (2012)",23066506,"10.7554/eLife.00065"],
    ["Conte et al., Journals of Gerontology, Series A (2019)",29955888,"10.1093/gerona/gly153"],
    ["Hill et al., Nature Communications (2022)",35393401,"10.1038/s41467-022-29499-8"],
    ["Handzlik et al., Aging (2024)",39302236,"10.18632/aging.206114"],
    ["Gliniak et al., Cell Metabolism (2025)",40527315,"10.1016/j.cmet.2025.05.011"],
    ["Matsumoto et al., G3 (2019)",31619459,"10.1534/g3.119.400487"],
    ["Matsumoto & Miglietta, Genome Biology and Evolution (2021)",34132809,"10.1093/gbe/evab136"],
    ["Pascual-Torner et al., PNAS (2022)",36037356,"10.1073/pnas.2118763119"],
    ["Hasegawa et al., DNA Research (2023)",36519838,"10.1093/dnares/dsac047"],
    ["Grigorenko et al., Cell (December 2026)",43166466,"10.1016/j.cell.2026.10.048"],
    ["Ai et al., Marine Biotechnology (2026)",42635858,"10.1007/s10126-026-10697-0"],
  ];
  const control = name => document.getElementById("longevity-" + name);
  const list = control("list");
  const search = control("search");
  const year = control("year");
  const sort = control("sort");
  const selectedOnly = control("selected");
  const selectShown = control("select");
  const clear = control("clear");
  const download = control("export");

  function link(label, url) {
    const anchor = document.createElement("a");
    anchor.textContent = label;
    anchor.href = url;
    anchor.target = "_blank";
    anchor.rel = "noopener noreferrer";
    return anchor;
  }

  const items = citations.map(([citation, pmid, doi]) => {
    const row = document.createElement("li");
    const label = document.createElement("label");
    const checkbox = document.createElement("input");
    checkbox.type = "checkbox";
    label.className = "check-line";
    label.append(checkbox, citation);
    const pubmed = link("PMID " + pmid, "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/");
    const journal = link("DOI " + doi, "https://doi.org/" + doi);
    row.append(label, pubmed, journal);
    return {
      citation, row, checkbox, pubmed, journal,
      year: citation.match(/\b(?:19|20)\d{2}\b/)[0],
      text: [citation, pubmed.textContent, journal.textContent].join(" ").toLowerCase()
    };
  });
  const years = new Set(items.map(item => item.year));
  for (const value of [...years].sort().reverse()) year.add(new Option(value, value));

  function update() {
    const count = items.filter(item => item.checkbox.checked).length;
    if (!count) selectedOnly.checked = false;
    selectedOnly.disabled = clear.disabled = download.disabled = !count;
    const terms = search.value.toLowerCase().trim().split(/\s+/);
    let shown = 0;
    selectShown.disabled = true;
    for (const item of items) {
      item.row.hidden = (selectedOnly.checked && !item.checkbox.checked)
        || (year.value !== "" && year.value !== item.year)
        || !terms.every(term => item.text.includes(term));
      if (!item.row.hidden) {
        shown++;
        if (!item.checkbox.checked) selectShown.disabled = false;
      }
    }
    control("count").textContent = shown + " of " + items.length + " shown · " + count + " selected";
  }

  function reorder() {
    const direction = sort.value === "oldest" ? 1 : sort.value === "newest" ? -1 : 0;
    items.sort((a, b) => direction * (a.year - b.year) || a.citation.localeCompare(b.citation));
    list.replaceChildren(...items.map(item => item.row));
    list.scrollTop = 0;
  }

  search.addEventListener("input", update);
  year.addEventListener("change", update);
  sort.addEventListener("change", reorder);
  selectedOnly.addEventListener("change", update);
  list.addEventListener("change", update);
  selectShown.addEventListener("click", () => {
    for (const item of items) if (!item.row.hidden) item.checkbox.checked = true;
    update();
  });
  clear.addEventListener("click", () => {
    for (const item of items) item.checkbox.checked = false;
    update();
  });
  download.addEventListener("click", () => {
    const references = items.filter(item => item.checkbox.checked)
      .map(item => [item.citation, item.pubmed.href, item.journal.href].join("\n"));
    const file = new Blob([references.join("\n\n") + "\n"], { type: "text/plain;charset=utf-8" });
    const anchor = document.createElement("a");
    anchor.href = URL.createObjectURL(file);
    anchor.download = "longevity-bibliography.txt";
    anchor.click();
    setTimeout(() => URL.revokeObjectURL(anchor.href), 30000);
  });
  reorder();
  update();
})();
