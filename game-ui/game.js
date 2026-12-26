(() => {
  const element = (id) => document.getElementById(id);
  const workspace = element("workspace");
  const locale = window.gameLocale;
  const tabLabel = tab => locale?.original(tab, "aria-label") ?? tab.getAttribute("aria-label");
  const panel = element("workspace-panel");
  const tabList = element("tabs");
  const tabs = Array.from(tabList.querySelectorAll('[role="tab"]'));
  const compact = matchMedia("(max-width: 1130px)");
  const railToggle = element("rail-toggle");
  const expandPanel = element("expand-panel");
  const fullPanel = element("panel-fullscreen");
  const panelScroll = element("panel-scroll");
  const optionSearch = element("option-search");
  const optionPage = element("option-page");
  const optionList = element("option-list");
  const homeMenu = element("home-menu");
  const homeWork = element("home-work");
  const homeControls = element("home-controls");
  const homeTool = element("home-tool");
  const scrollPositions = new Map();
  const recentTabs = [];
  let activeTab = tabs[0];
  let inlineSection = null;
  let workflow;
  let menuScroll = 0;
  let menuOrigin = null;
  const panelBack = element("panel-back");
  const panelForward = element("panel-forward");
  // At high zoom there's no room for a window stack beside the scene.
  const desktop = matchMedia("(pointer: fine) and (min-width: 671px), (min-width: 791px)");
  const windows = setupWindows();
  let lastStep = 0;
  function newUuid() {
    if (typeof crypto.randomUUID === "function") return crypto.randomUUID();
    // HTTP over Tailscale can use getRandomValues even outside a secure context.
    const bytes = crypto.getRandomValues(new Uint8Array(16));
    bytes[6] = (bytes[6] & 0x0f) | 0x40;
    bytes[8] = (bytes[8] & 0x3f) | 0x80;
    const hex = Array.from(bytes, byte => byte.toString(16).padStart(2, "0")).join("");
    return [hex.slice(0, 8), hex.slice(8, 12), hex.slice(12, 16), hex.slice(16, 20), hex.slice(20)].join("-");
  }
  const session = newUuid();

  // Firefox can leave a partly visible control clipped inside a second
  // scrollable area. Finish the browser's Tab move without changing focus
  // or overriding explicit focus({preventScroll:true}) on window changes.
  document.addEventListener("keydown", event => {
    if (event.key !== "Tab" || event.ctrlKey || event.altKey || event.metaKey) return;
    requestAnimationFrame(() => {
      const target = document.activeElement;
      if (event.defaultPrevented || !panelScroll.contains(target) || !target.matches(":focus-visible")) return;
      if (target.matches("button, input, select, textarea, summary, a[href]")) {
        const control = target.closest(".file-action") || target;
        control.scrollIntoView({block: "nearest", inline: "nearest", behavior: "instant"});
      }
    });
  });

  // Only remember navigation and report filters. Never replay an action or file picker.
  function reportOption(jump) {
    const target = jump && element(jump);
    return target?.parentElement?.id === "report-category" ? target : null;
  }

  function syncHistory() {
    const state = history.state;
    if (state?.session !== session) {
      lastStep = 0;
      history.replaceState({ session, step: 0, tool: state?.tool || "", report: state?.report || "" }, "");
    }
    panelBack.disabled = history.state.step === 0;
    panelForward.disabled = history.state.step >= lastStep;
  }
  function remember(id, tool = "", jump = "") {
    const hash = "#" + id;
    const report = reportOption(jump)?.id || "";
    if (location.hash === hash && history.state?.tool === tool && history.state.report === report) return;
    lastStep = history.state.step + 1;
    history.pushState({ session, step: lastStep, tool, report }, "", hash);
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

  // Collapse once on entry. A manual toggle still works while maximized,
  // and returning to the ordinary window restores the previous preference.
  let railBeforeExpand = null;
  function fitRail() {
    const expanded = !panel.inert && (panel.matches("[data-maximized], :fullscreen, [data-fill-window]") ||
      (!desktop.matches && workspace.classList.contains("expanded")));
    if (expanded && railBeforeExpand === null) {
      railBeforeExpand = workspace.dataset.rail === "full";
      setRail(false);
    } else if (!expanded && railBeforeExpand !== null) {
      setRail(railBeforeExpand);
      railBeforeExpand = null;
    }
  }

  function openPanel(tab, { focus = false, jump = "", push = true, top = false, revealTab = true } = {}) {
    if (tab !== activeTab) window.StructureEditor?.cancelPreview?.();
    const id = tab.getAttribute("aria-controls");
    const previous = recentTabs.indexOf(tab);
    if (previous>=0) recentTabs.splice(previous,1);
    recentTabs.unshift(tab);
    if (recentTabs.length>5) recentTabs.pop();
    restoreSection();
    // Dedicated tabs can reveal or hide actions while Home is out of view.
    if (tab === tabs[0] && activeTab !== tab && (optionPage.value || optionSearch.value)) renderOptions();
    if (!panel.inert) scrollPositions.set(activeTab, panelScroll.scrollTop);
    if (push) remember(id, "", jump);
    activeTab.setAttribute("aria-selected", "false");
    activeTab.tabIndex = -1;
    // Open desktop windows move directly into a preview. Hiding one first
    // forces the browser to lay out its entire document again.
    if (!windows.isOpen(activeTab)) element(activeTab.getAttribute("aria-controls")).hidden = true;
    activeTab = tab;
    tab.setAttribute("aria-selected", "true");
    tab.tabIndex = 0;
    const content = element(id);
    if (content.parentElement !== panelScroll) moveSection(panelScroll, content);
    content.hidden = false;
    openList(id);
    window.previewArt.drawIcon(element("panel-icon"), tab.dataset.iconName);
    workspace.dataset.panel = "open";
    panel.hidden = false;
    panel.inert = false;
    // Move the shared picker and populate the active list before restoring
    // preview scroll positions. Scrolling and focusing both force layout.
    activate(content, jump);
    windows.show(tab);
    panelScroll.scrollTop = top || jump ? 0 : scrollPositions.get(tab) || 0;
    if (revealTab) tab.scrollIntoView({ block: "nearest" });
    focusPanel(content, focus, jump);
  }

  function activate(content, jump) {
    const id = content.id;
    const title = content.dataset.panelTitle || activeTab.dataset.title;
    element("panel-title").textContent = element("wide-name").textContent = title;
    const hotspots = workflow?.activate(id, jump);
    void window.gameRecords.show(id, reportOption(jump)?.value);
    activateOptional(id);
    if (id === "power" && !retrySettings.hidden && !retrySettings.disabled) void loadSettings();
    const resultView = id === "dynamics" && element("dynamic-live").contains(element("workflow-frame"));
    if ((hotspots || resultView) && !desktop.matches) setExpanded(true);
    else if (["edits", "dynamics", "viewer"].includes(id)) setExpanded(false);
    window.gameViewer.editing(id === "edits" && !element("edit-highlights").hidden);
    if (id === "machines") void loadMachines();
    if (id === "structures") directories?.activate(jump);
    if (id === "pdf") generationReport?.activate(jump);
  }

  function focusPanel(content, focus, jump) {
    if (focus) content.focus({ preventScroll: true });
    let destination = jump ? element(jump) : null;
    if (jump === "workflow-current") {
      if (!destination.hidden) return destination.focus({ preventScroll: true });
      destination = element("workflow-frame");
    }
    if (destination?.parentElement?.id === "workflow-jump" && content.contains(destination)) {
      destination.selected = true;
      destination.parentElement.dispatchEvent(new Event("change"));
      return;
    }
    if (destination?.parentElement?.id === "report-category") {
      destination = destination.parentElement;
      if (!element("results-workflow").hidden) element("saved-reports").scrollIntoView({ block: "start" });
    }
    const sharedControls = destination?.closest("#home-start");
    if (sharedControls && !sharedControls.hidden) {
      const summary = sharedControls.querySelector("summary");
      summary.focus({ preventScroll: true });
      summary.scrollIntoView({ block: "nearest" });
      return;
    }
    const stationarySession = element("workflow-session");
    if (destination && (content.contains(destination) || (stationarySession.parentElement === panelScroll &&
        !stationarySession.hidden && stationarySession.contains(destination)))) {
      for (let details = destination.closest("details"); details; details = details.parentElement?.closest("details")) {
        details.open = true;
      }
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
    if (push) remember("home", id, jump);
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
      openList(id);
    }
    if (compact.matches) setRail(false);
    activate(inlineSection, jump);
    panelScroll.scrollTop = 0;
    focusPanel(inlineSection, !jump, jump);
  }

  function returnToMenu() {
    restoreSection();
    remember("home");
    activate(element("home"), "");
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
    const count = Number(element("pdf-create").dataset.selected);
    return count ? "Create PDF · " + count : "Create PDF";
  });

  function restoreTab() {
    syncHistory();
    const name = location.hash.slice(1);
    // Keep bookmarks and inline Home history from before the tab merges.
    const inline = !name || name === "home";
    const previous = inline ? history.state.tool : name;
    const legacy = ["screening", "refolding", "human"].includes(previous);
    const destination = previous === "model" ? "power" : legacy ? "results" : previous;
    const id = inline ? "home" : destination;
    const tab = tabs.find(item => item.getAttribute("aria-controls") === id) || tabs[0];
    const jump = previous === "model" ? "binder-title" :
      legacy ? "report-" + previous : reportOption(history.state.report)?.id;
    openPanel(tab, { push: false, focus: panel.contains(document.activeElement), jump: inline ? "" : jump });
    const tool = inline ? destination : history.state.tool;
    if (tab === tabs[0] && Array.from(homeTool.options).some(item => item.value === tool)) {
      useTool(tool, jump, false);
    }
    if (tabList.contains(document.activeElement)) tab.focus();
  }

  function closePanel() {
    window.StructureEditor?.cancelPreview?.();
    restoreSection();
    workflow?.activate("home");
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
    // Rotating a foldable can expose the window stack mid-session. Keep
    // background tabs usable as navigation in the installed phone workspace.
    const phone = !!element("phone-connection");
    // The Workspace list stays in place while open windows change their stacking order.
    const entries = new Map();
    const openTabs = new Set();
    let drag;

    function makeWindow(tab) {
      const id = tab.getAttribute("aria-controls");
      const title = locale?.original(tab, "data-title") ?? tab.dataset.title;
      const layer = node("div", "", "window-layer");
      const pick = button("", () => openPanel(tab, {focus: true}), "window-pick");
      const preview = node("div", "", "window-preview");
      preview.inert = true;
      pick.setAttribute("aria-controls", id);
      const icon = node("canvas", "", "icon");
      icon.setAttribute("aria-hidden", "true");
      window.previewArt.drawIcon(icon, tab.dataset.iconName);
      pick.append(icon, node("span", title));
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

    const isWorkflow = state => state?.content.id === "disease" || state?.content.id === "longevity";
    function covered(current, background) {
      if (!isWorkflow(current) || current.width || current.height || !isWorkflow(background) || background.width)
        return false;
      // Before the second window finishes opening, the first preview may
      // still own the live frame. Hiding it then would lose its scroll position.
      const frame = element("workflow-frame");
      return frame.hidden || !background.content.contains(frame);
    }

    // The shared frame can move after show() has finished. Recheck only
    // workflow previews on that transition. Do not resize or refocus the panel.
    new MutationObserver(() => {
      if (stack.hidden) return;
      const current = entries.get(activeTab);
      for (const [tab, state] of entries) {
        if (state.layer.hidden || !isWorkflow(state)) continue;
        const hide = covered(current, state);
        if (state.preview.hidden === hide) continue;
        state.preview.hidden = hide;
        if (!hide) state.preview.scrollTop = scrollPositions.get(tab) || 0;
      }
    }).observe(element("workflow-session"), {attributeFilter: ["data-disease", "data-longevity"]});

    function refresh(resizing = false) {
      if (!resizing) drag = null;
      const current = !panel.inert && desktop.matches ? entries.get(activeTab) : null;
      workspace.toggleAttribute("data-windows", desktop.matches);
      const large = Boolean(current?.large);
      if (panel.hasAttribute("data-maximized") !== large) {
        panel.toggleAttribute("data-maximized", large);
        maximize.title = large ? "Restore window size" : "Maximize window";
        maximize.setAttribute("aria-label", maximize.title);
        maximize.setAttribute("aria-pressed", String(large));
        grip.disabled = large;
      }
      fitRail();
      applySize(current);

      // Keep the viewport of a live workflow behind a maximized window.
      // Removing the stack from layout can reset a scrolled iframe to the top.
      stack.hidden = !current || openTabs.size < 2;
      stack.inert = large;
      workspace.style.setProperty("--layers", stack.hidden || large ? 0 : openTabs.size - 1);
      const order = [...openTabs], previews = [];
      for (const tab of tabs) {
        const open = openTabs.has(tab);
        const expanded = desktop.matches ? String(open) : null;
        if (tab.getAttribute("aria-expanded") !== expanded || (phone && open)) {
          if (expanded === null) tab.removeAttribute("aria-expanded");
          else if (tab.getAttribute("aria-expanded") !== expanded) tab.setAttribute("aria-expanded", expanded);
          const title = tabLabel(tab);
          const action = !open ? title : phone && tab !== activeTab ?
            "Bring " + title + " to front" : "Close " + title + " window";
          if ((locale?.original(tab, "title") ?? tab.title) !== action) tab.title = action;
        }
        const state = entries.get(tab);
        if (!state) continue;
        const {layer, preview, content} = state;
        layer.hidden = !open || state === current;
        if (!layer.hidden) {
          layer.style.setProperty("--level", order.indexOf(tab));
          applySize(state, layer);
          preview.hidden = covered(current, state);
          if (content.parentElement !== preview) moveSection(preview, content);
          content.hidden = false;
          if (!preview.hidden) previews.push([preview, scrollPositions.get(tab) || 0]);
        } else if (content.parentElement === preview) {
          content.hidden = true;
          moveSection(panelScroll, content);
        }
      }
      // Finish moving and sizing all workflow panels before any scroll forces layout.
      for (const [preview, top] of previews) preview.scrollTop = top;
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
      const first = !state.width;
      state.width = Math.max(272, Math.round(width));
      state.height = Math.max(180, Math.round(height));
      if (first) refresh(true);
      else applySize(state);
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
      refresh();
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
      if (openTabs.has(tab) && (!phone || tab === activeTab)) minimize(tab);
      else openPanel(tab);
    }
    return {show, minimize, collapse, close, toggle, toggleSize,
      isOpen: tab => openTabs.has(tab), maximized: () => !!entries.get(activeTab)?.large};
  }

  setRail(!compact.matches);
  window.addEventListener("structure-editor-open", () => {
    if (document.fullscreenElement && panel.contains(document.fullscreenElement)) void document.exitFullscreen();
    panel.removeAttribute("data-fill-window");
    element("workflow-frame").removeAttribute("data-fill-window");
    openPanel(element("tab-edits"), {jump: "structure-mode", focus: true, top: true});
    if (windows.maximized()) windows.toggleSize();
    // In a short sheet the page header and view tabs can use the entire
    // visible area. Bring the new editing tools into the sheet, preserving
    // focus in the drawing surface for keyboard navigation.
    if (!desktop.matches) requestAnimationFrame(() => {
      const toolbar = element("edit-structure").querySelector(".se-toolbar");
      if (!toolbar || activeTab !== element("tab-edits") || !toolbar.getClientRects().length) return;
      const bounds = panelScroll.getBoundingClientRect();
      if (toolbar.getBoundingClientRect().bottom > bounds.bottom) {
        panelScroll.scrollTop += element("edit-structure").getBoundingClientRect().top - bounds.top;
      }
    });
  });
  window.addEventListener("structure-editor-close", event => {
    if (!event.detail?.switching && activeTab === element("tab-edits")) {
      openPanel(element("tab-viewer"), {focus: true, top: true});
    }
  });
  compact.addEventListener("change", event => {
    if (railBeforeExpand !== null) railBeforeExpand = !event.matches;
    setRail(!event.matches && railBeforeExpand === null);
  });
  railToggle.addEventListener("click", () => setRail(workspace.dataset.rail === "compact"));
  element("close-panel").addEventListener("click", windows.close);
  function setExpanded(expanded) {
    expandPanel.setAttribute("aria-pressed", String(expanded));
    expandPanel.title = expanded ? "Shrink panel" : "Expand panel";
    expandPanel.setAttribute("aria-label", expandPanel.title);
    workspace.classList.toggle("expanded", expanded);
    fitRail();
  }
  expandPanel.addEventListener("click", () => setExpanded(!workspace.classList.contains("expanded")));
  // Full screen uses the shared panel without changing any tab's saved size.
  function syncPanelScreen() {
    const full = panel.matches(":fullscreen, [data-fill-window]");
    fullPanel.setAttribute("aria-pressed", String(full));
    fullPanel.title = full ? "Exit full screen" : "Full screen";
    fullPanel.setAttribute("aria-label", fullPanel.title);
    fitRail();
  }
  fullPanel.onclick = async () => {
    if (document.fullscreenElement === panel) return document.exitFullscreen();
    if (panel.hasAttribute("data-fill-window")) {
      panel.removeAttribute("data-fill-window");
    } else {
      if (document.fullscreenEnabled) {
        try {
          await panel.requestFullscreen();
          return;
        } catch { /* Fill the viewport if the browser denies full screen. */ }
      }
      panel.setAttribute("data-fill-window", "");
    }
    syncPanelScreen();
  };
  panel.addEventListener("fullscreenchange", syncPanelScreen);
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

  async function request(url, { body, text = false, signal } = {}) {
    const options = body ? {
      method: "POST",
      headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
      body: JSON.stringify(body),
    } : {};
    const response = await fetch(url, { ...options, signal });
    if (!response.ok) {
      const problem = await response.json().catch(() => ({}));
      throw new ResponseError(problem.error || "Local request failed.", response.status);
    }
    return text ? response.text() : response.json();
  }

  // Bound only short acknowledgements. A timeout never resends a write
  // and never limits how long the underlying job may run.
  async function boundedRequest(url, body, signal, controller = new AbortController()) {
    signal?.throwIfAborted();
    const abort = () => controller.abort();
    const timer = setTimeout(abort, 15000);
    signal?.addEventListener("abort", abort, {once: true});
    try {
      const data = await request(url, {body, signal: controller.signal});
      controller.signal.throwIfAborted();
      return data;
    } finally {
      signal?.removeEventListener("abort", abort);
      clearTimeout(timer);
    }
  }

  // Read-only startup inventories can overlap with a refresh or a saved
  // copy arriving. A slow read remains valid until explicitly superseded.
  const pendingReads = new Map();
  function readInventory(url, reload, onSlow) {
    const key = url.split("?")[0].slice("/api/".length);
    pendingReads.get(key)?.abort();
    const controller = new AbortController();
    const { signal } = controller;
    const report = window.gameSession?.start(key,reload) || (()=>{});
    pendingReads.set(key,controller);
    const timer = setTimeout(() => {
      if (signal.aborted) return;
      report("slow");
      onSlow();
    }, 10000);
    const reply = request(url, { signal }).finally(() => {
      clearTimeout(timer);
      if (pendingReads.get(key) === controller) pendingReads.delete(key);
    });
    return { reply, signal, report };
  }

  function feedback(id, text, error = false) {
    const node = element(id);
    if (text !== "" || node.firstChild) node.textContent = text;
    if (node.dataset.error !== String(error)) node.dataset.error = String(error);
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

  const optionalTools = new Map([
    ["pdf", { factory: "createWetLabHandoff", status: "handoff-status" }],
    ["longevity", { factory: "createLongevityReferences", status: "longevity-count" }],
  ]);
  for (const id of optionalTools.keys()) element("retry-" + id).onclick = () => activateOptional(id);
  let optionalScripts;

  // Warm public assets and defaults. Form initialization stays on first use.
  if (document.querySelector('script[src$="bundles/workspace.js"]')) {
    window.addEventListener("load", () => {
      const warm = () => {
        if (document.hidden) return;
        if (!optionalScripts) void loadOptionalScripts().catch(() => {});
        generationReport?.preload?.();
      };
      if (window.requestIdleCallback) requestIdleCallback(warm);
      else setTimeout(warm, 250);
    }, { once: true });
  }

  function loadOptionalScripts() {
    return optionalScripts ??= new Promise((resolve, reject) => {
      const script = document.createElement("script");
      script.src = "/bundles/optional.js";
      script.onload = () => {
        if (typeof window.createWetLabHandoff === "function" && typeof window.createLongevityReferences === "function") resolve();
        else script.onerror();
      };
      script.onerror = () => {
        script.remove();
        reject(new Error("Local request failed."));
      };
      document.head.append(script);
    }).catch(error => {
      optionalScripts = undefined;
      throw error;
    });
  }

  function activateOptional(id) {
    const tool = optionalTools.get(id);
    if (!tool || tool.loading) return;
    const retry = element("retry-" + id);
    const alert = id === "pdf" ? element("handoff-loading-error") : retry;
    const setStatus = (text, error = false) => {
      feedback(tool.status, text, error);
      // The handoff status sits below the saved reports. Explain disabled
      // controls at the top of this panel as well, without losing edits.
      if (id === "pdf") feedback("handoff-loading-status", text, error);
    };
    const initialize = () => {
      setStatus("");
      window[tool.factory]();
      optionalTools.delete(id);
      alert.hidden = true;
    };
    // A second optional tool initializes immediately once the shared script
    // has loaded. Never replace the actual controls or replay a shortcut.
    if (typeof window[tool.factory] === "function") initialize();
    else {
      tool.loading = true;
      retry.disabled = true;
      setStatus("Loading…");
      void loadOptionalScripts().then(initialize).catch(() => {
        tool.loading = false;
        retry.disabled = false;
        alert.hidden = false;
        setStatus(window.createGameWorkflow
          ? "Could not load this tool. Reopen this panel to retry."
          : "Keep this session open. Use the Game UI desktop shortcut to open this tool in the updated version.", true);
      });
    }
  }

  const option = (id, label) => new Option(label, id);

  // Home actions share the same panels and inputs as the persistent tab rail.
  const phoneCpu = document.documentElement.hasAttribute("data-phone-cpu");
  const shortcuts = [
    ["Viewer", "Atomic Viewer", "viewer", "", "default display rotation zoom controls molecular viewer lighting camera views"],
    ["Viewer", "Forward Simulation / iid / MP4", "dynamics", "", "dynamic viewer MP4 maker movie clip playback animation frames video"],
    ["Viewer", "Manual Edits / Hotspots", "edits", "", "highlight mark pick atoms hotspot selection annotations helices sheets coils"],
    ["Saved results", "Generation results", "results", "report-generation", "binder filter saved runs history kind", "runs"],
    ["Saved results", "Screening", "results", "report-screening", "screen review records", "", "screen"],
    ["Saved results", "Refolding & confidence", "results", "report-refolding", "refold records", "", "refold"],
    ["Saved results", "HUMAN Protocol", "results", "report-human", "H.U.M.A.N. records", "", "human"],
    ["Saved results", "Longevity / Anti-aging", "longevity", "", "aging antiaging citations studies bibliography library structures"],
    ["Saved results", "Wet Lab Handoff / PDF reports", "pdf", "", "laboratory delivery handoff shortlist ZIP Excel create export PDF print maker benchmarks review classic layout"],
    ["Library", "Disease workflow", "disease", "workflow-open", "condition catalog pathway mechanism generation PDB CIF structure IDs"],
    ["Library", "Disease archive", "results", "run-search", "search target condition", "diseases", "search"],
    ["Library", "Saved structures", "structures", "structure-search", "search library directory PDB CIF mmCIF", "structures"],
    ["Library", "Open local files", "structures", "structure-file", "multiple import PDB CIF mmCIF", "", "import"],
    ["Library", "Open local folder", "structures", "structure-folder", "directory files PDB CIF mmCIF", "", "folder"],
    ["Settings", "Power-Ups / Models", "power", "", "powerups api keys add edit remove encrypted providers research defaults"],
    ["Settings", "Binder and model", "power", "binder-title", "workflow defaults research provider checkpoint", "", "layers"],
    ["Settings", "Machines & SSH", "machines", "machine-where", "host local remote CPU generation workers"],
  ];
  if (phoneCpu) {
    const machines = shortcuts.findIndex(row => row[2] === "machines");
    shortcuts[machines] = ["Settings", "Phone CPU", "machines", "phone-cpu-test", "local CPU generation tools"];
  }

  const searchTargets = [
    ["Settings", "Binder kind", "power", "binder-kind", "disease longevity workflow"],
    ["Settings", "Modified checkpoint", "power", "modified-checkpoint", "original release model path"],
    ["Settings", "Target hotspots", "edits", "target-hotspots", "manual edits disease longevity workflow review"],
    ["Settings", "Generation model at review", "power", "review-model", "original modified checkpoint"],
    ["Settings", "Research model defaults", "power", "research-model-title", "provider preferences power-ups"],
    ["Settings", "Manage provider keys", "power", "provider-title", "powerups api keys add edit remove encrypted providers"],
    ["Settings", "Create and Export PDF report of generation", "pdf", "generation-pdf", "disease longevity workflow saved screening results"],
    ["Settings", "Comparison benchmarks", "pdf", "comparison-benchmarks", "generation PDF reference targets passes method source counts"],
    ["Settings", "Add benchmark", "pdf", "add-benchmark", "generation PDF comparison reference results"],
    ["Settings", "Check benchmarks", "pdf", "validate-benchmarks", "validate comparison targets counts"],
    ["Library", "Life Extensions/Longevity Search", "longevity", "longevity-open", "aging longevity workflow experimental structures search studies"],
    ["Library", "Search longevity structures", "longevity", "longevity-start", "life extensions anti-aging workflow"],
    ["Library", "Structures Directory", "structures", "structure-directories", "disease workflow output downloads paths"],
    ["Library", "Output directory", "structures", "output-directory", "job files designs disease_runs"],
    ["Library", "Download directory", "structures", "download-directory", "structure files"],
    ["Library", "Generation archive", "structures", "generation-archive", "saved generations folder"],
    ["Library", "Search output files", "structures", "output-search", "find folders select directory"],
    ["Saved results", "Saved results from previous runs", "structures", "directory-history", "output directory"],
    ["Saved results", "Search studies", "longevity", "longevity-search", "citations bibliography pubmed pmid doi"],
    ["Saved results", "Publication year", "longevity", "longevity-year", "filter date"],
    ["Saved results", "Order studies", "longevity", "longevity-sort", "sort year citation"],
    ["Saved results", "Show selected studies", "longevity", "longevity-selected", "reading list"],
    ["Saved results", "Select visible studies", "longevity", "longevity-select", "multiple matching"],
    ["Saved results", "Clear study selection", "longevity", "longevity-clear", "unselect all"],
    ["Saved results", "Export citations", "longevity", "longevity-export", "reading list download"],
    ["Saved results", "Print screening records", "results", "report-screening", "select saved previews PDF"],
    ["Saved results", "Print refolding records", "results", "report-refolding", "select saved previews PDF"],
    ["Settings", "Where generation runs", "machines", "machine-where", "disease workflow local remote"],
    ["Settings", "Local workers", "machines", "machine-local-workers", "custom limit structures to bind locally"],
    ["Settings", "Remote workers", "machines", "machine-remote-workers", "custom limit structures to bind remotely"],
    ["Settings", "Remote machines", "machines", "machine-hosts", "SSH host names"],
    ["Settings", "Remote directory", "machines", "machine-remote-dir", "inputs designs disease_runs"],
    ["Settings", "Search for remote machines", "machines", "machine-search", "SSH known_hosts search machines"],
    ["Settings", "Windows File Explorer", "machines", "machine-browse", "network remote computer"],
    ["Providers", "Add custom LLM", "power", "custom-editor", "OpenAI Claude Grok local hosted API server model URL"],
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
    ["Settings", "Molecular checkpoint", "power", "checkpoint", "model revision"],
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
    ["Viewer", "Expand across page", "viewer", "page-view", "fit window enlarge atomic viewer"],
    ["Viewer", "Full screen", "viewer", "fullscreen", "fullscreen"],
    ["Viewer", "Save PNG", "viewer", "viewer-png", "download snapshot image export"],
    ["Viewer", "Camera angle", "dynamics", "turn-angle", "rotate degrees"],
    ["Viewer", "Frame playback", "dynamics", "frame-play", "play pause frames trajectory"],
    ["Viewer", "Start frame", "dynamics", "frame-start", "forward playback start structure range"],
    ["Viewer", "Start and end structures", "dynamics", "frame-pair", "two saved files endpoints playback frames"],
    ["Viewer", "End frame", "dynamics", "frame-end", "forward playback end structure range"],
    ["Viewer", "H.U.M.A.N / Forward / iid / MP4", "dynamics", "dynamic-title", "ConfRover dynamics results dynamic viewer"],
    ["Viewer", "MP4 file explorer", "dynamics", "movie-explorer", "add generation files search folder CIF PDB"],
    ["Viewer", "Frame number", "dynamics", "frame-index", "scrub coordinates"],
    ["Viewer", "Playback speed", "dynamics", "frame-rate", "fps frames"],
    ["Viewer", "MP4 motion", "dynamics", "movie-mode", "turn frame playback movie"],
    ["Viewer", "Record MP4", "dynamics", "movie-start", "render video export"],
    ["Viewer", "MP4 encoder", "dynamics", "movie-encoder", "H.264 hardware software video export"],
    ["Viewer", "Pause recording", "dynamics", "movie-pause", "hold resume MP4"],
    ["Viewer", "Cancel recording", "dynamics", "movie-cancel", "stop MP4"],
    ["Viewer", "Download MP4", "dynamics", "movie-download", "video clip"],
    ["Viewer", "Pick atoms", "edits", "pick-enable", "mark visual highlights"],
    ["Viewer", "Select a segment in the viewer", "edits", "mark-pick", "helix sheet coil strand"],
    ["Viewer", "Batch highlights", "edits", "mark-model", "whole model multiple atoms helix helices sheets coils"],
    ["Viewer", "Choose individual segments", "edits", "mark-segments", "helix helices sheet strands coils"],
    ["Viewer", "Atoms per segment", "edits", "mark-limit", "count number quantity"],
    ["Viewer", "Customize by type", "edits", "mark-custom", "helix sheet coil group count element"],
    ["Viewer", "Element", "edits", "mark-element", "atom type filter"],
    ["Viewer", "Filter highlights", "edits", "mark-advanced", "chain residue range atom names"],
    ["Viewer", "Preview in 3D", "edits", "mark-3d", "selection highlights"],
    ["Viewer", "Highlight color", "edits", "mark-color", "gold mint orchid"],
    ["Viewer", "Undo highlight", "edits", "undo-mark", "mark"],
    ["Viewer", "Redo highlight", "edits", "redo-mark", "mark"],
    ["Viewer", "Clear highlights", "edits", "clear-marks", "remove marks"],
    ["Saved results", "Report title", "pdf", "pdf-title", "rename PDF"],
    ["Saved results", "Report layout", "pdf", "pdf-layout", "PDF classic review"],
    ["Saved results", "Include default comparison benchmarks", "pdf", "pdf-benchmarks", "saved runs PDF"],
    ["Saved results", "Follow current run", "pdf", "pdf-follow-run", "automatic selection"],
    ["Saved results", "Select report runs", "pdf", "pdf-all", "PDF all clear"],
    ["Saved results", "Create PDF report", "pdf", "pdf-create", "generate print"],
    ["Saved results", "Download PDF", "pdf", "pdf-download", "save document"],
    ["Saved results", "Review handoff candidates", "pdf", "handoff-preview", "wet lab laboratory selection shortlist evidence molecular identity"],
    ["Saved results", "Select verified passers", "pdf", "handoff-passers", "two of three refold candidate selection"],
    ["Saved results", "Create Wet Lab Handoff package", "pdf", "handoff-create", "Excel workbook assay molecular files ZIP laboratory submission"],
    ["Saved results", "Download Wet Lab Handoff ZIP", "pdf", "handoff-download", "save laboratory package"],
    ["Saved results", "Archived PDFs", "pdf", "saved-pdf", "open existing"],
    ["Saved results", "Saved dynamics", "dynamics", "saved-dynamics", "records"],
    ["Settings", "Save model defaults", "power", "save-models", "preferences"],
    ["Settings", "Check saved defaults", "power", "check-models", "model preferences reload compare"],
    ["Settings", "Refresh key list", "power", "refresh-keys", "provider API keys check saved"],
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

  const menuTools = new Set(Array.from(homeTool.options, item => item.value));
  for (const [group, label, id] of shortcuts) {
    if (menuTools.has(id)) continue;
    menuTools.add(id);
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
    const title = tabLabel(element("tab-" + id));
    const types = id === "results" ? " screening refolding confidence HUMAN protocol" : "";
    searchTargets.push(["Saved results", "Saved run · " + title, id, section.querySelector("select").id, "open report" + types]);
    const local = section.querySelector('input[type="file"]');
    if (local) {
      local.id = "local-" + id;
      searchTargets.push(["Saved results", "Local report · " + title, id, local.id, "open import CSV JSON TSV TXT" + types]);
    }
  }

  const fold = locale?.fold ?? (text => text.toLowerCase());
  function matcher(query) {
    const terms = fold(query.trim()).split(/\s+/);
    return terms[0] ? text => terms.every(term => text.includes(term)) : null;
  }

  // Static entries keep their folded labels across keystrokes. Temporary
  // workflow entries can be collected with their source page.
  let searchText = new WeakMap();
  let optionRows = new WeakMap();
  let fileRows = new WeakMap();
  const runRows = new WeakMap();
  let iconScale = devicePixelRatio;

  function optionRow(entry, tab) {
    if (optionRows.has(entry)) return optionRows.get(entry);
    const [, label, id, jump, , counter, icon] = entry;
    const row = element("option-template").content.firstElementChild.cloneNode(true);
    const [action, separate] = row.children;
    action.dataset.tool = separate.dataset.open = id;
    action.dataset.jump = separate.dataset.jump = jump;
    window.previewArt.drawIcon(action.firstElementChild, icon || tab.dataset.iconName);
    action.append(node("span", label));
    if (counter) {
      const badge = node("span", "", "option-count");
      badge.dataset.count = counter;
      action.append(badge);
    }
    separate.title = "Open in tab · " + label;
    separate.setAttribute("aria-label", separate.title);
    optionRows.set(entry, row);
    return row;
  }

  function renderOptions() {
    if (iconScale !== devicePixelRatio) {
      iconScale = devicePixelRatio;
      optionRows = new WeakMap();
    }
    const query = optionSearch.value.trim();
    const match = matcher(query);
    const page = optionPage.value;
    const list = [...shortcuts];
    if (query || page) {
      if (workflow) list.push(...workflow.options());
      for (const entry of searchTargets) {
        const target = element(entry[3]);
        if (phoneCpu && target?.closest("#machine-remotes, .machine-workers[hidden]")) continue;
        // A jump activates its parent view. Still omit individually unavailable controls.
        if (target && !target.closest("[hidden]:not(.panel-content, [data-tool-view])")) list.push(entry);
      }
      list.push(...providerOptions);
    }
    const groups = new Map();
    let count = 0;
    for (const entry of list) {
      const [category, label, id, , keywords] = entry;
      if (page && page !== "all" && page !== id) continue;
      const tab = element("tab-" + id);
      const title = tab.dataset.title;
      if (match && !searchText.has(entry)) {
        const terms = [category, label, keywords, title];
        if (locale) terms.push(...terms.map(locale.translate));
        searchText.set(entry, fold(terms.join(" ")));
      }
      if (match && !match(searchText.get(entry))) continue;
      const group = page ? title : category;
      if (!groups.has(group)) groups.set(group, [node("h3", group, "overline")]);
      groups.get(group).push(optionRow(entry, tab));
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
  window.addEventListener("game-language-change", () => {
    searchText = new WeakMap();
    optionRows = new WeakMap(); // Detached rows missed the language change.
    fileRows = new WeakMap();
    if (optionSearch.value && !inlineSection) renderOptions();
    if (!pendingLists.has("results") || runSearch.value.trim()) renderRuns();
  });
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

  function setupSwitcher() {
    const dialog = element("switch-dialog"), input = element("switch-search");
    const list = element("switch-options"), status = element("switch-status");
    const open = element("switch-open");
    if (/Mac|iPhone|iPad/.test(navigator.platform)) open.querySelector("kbd").textContent = "⌘ K";
    let results = [], active = 0, origin;

    function mark(index) {
      input.removeAttribute("aria-activedescendant");
      if (!results.length) return;
      active = (index + results.length) % results.length;
      Array.from(list.children).forEach((row,i)=>row.setAttribute("aria-selected",String(active===i)));
      const target = list.children[active];
      input.setAttribute("aria-activedescendant",target.id);
      target.scrollIntoView({block:"nearest",inline:"nearest"});
    }

    function describe(tab) {
      const id = tab.getAttribute("aria-controls");
      if (id==="edits" && workspace.dataset.draft) return workspace.dataset.draft==="paused" ? "Edit paused" : "Editing";
      if (id==="dynamics" && window.gameMovie.recording) return window.gameMovie.phase;
      if (["disease","longevity"].includes(id) && !element(id+"-progress").hidden) return "In progress";
      if (tab===activeTab && !panel.inert) return "Current panel";
      if (windows.isOpen(tab)) return "Open panel";
      if (recentTabs.includes(tab)) return "Recent panel";
      return "";
    }

    function render(keep = false) {
      const selected = keep && results[active];
      const query = fold(input.value.trim()).split(/\s+/);
      const recent = recentTabs.filter(item=>item!==activeTab);
      const entries = [...new Set([...recent,activeTab,...tabs])];
      results = entries.filter(tab=>{
        const label = tabLabel(tab);
        const words = [label,locale?.translate(label),tab.dataset.title,tab.getAttribute("aria-controls")];
        const text = fold(words.join(" "));
        return query.every(word=>text.includes(word));
      });
      list.replaceChildren(...results.map((tab,i)=>{
        const row = node("div");
        row.id = "switch-"+tab.id;
        row.setAttribute("role","option");
        const icon = node("canvas","","icon");
        icon.setAttribute("aria-hidden","true");
        window.previewArt.drawIcon(icon,tab.dataset.iconName);
        row.append(icon,node("span",tabLabel(tab)));
        const badge = describe(tab);
        if (badge) row.append(node("small",badge));
        row.onclick = () => select(i);
        return row;
      }));
      status.textContent = results.length ? "" : "No matching panels";
      list.hidden = !results.length;
      input.setAttribute("aria-expanded",String(!!results.length));
      mark(Math.max(0,results.indexOf(selected)));
    }

    function select(index) {
      const tab = results[index];
      if (!tab) return;
      origin = null;
      dialog.close();
      // Always bring a window forward. Clicking an open rail tab would
      // instead toggle its visibility and could hide the selected window.
      openPanel(tab,{focus:true});
      if (compact.matches && !desktop.matches) setRail(false);
    }

    function start(from) {
      if (document.querySelector("dialog[open]")) return;
      origin = from;
      input.value = "";
      dialog.showModal();
      render();
      input.focus({preventScroll:true});
      list.scrollTop = 0;
    }
    function cancel() {
      const target = origin;
      origin = null;
      dialog.close();
      // Native dialog focus restoration stops at the iframe boundary.
      // Return to the same field only if the original page still exists.
      if (target?.isConnected && target.ownerDocument.defaultView && target.getClientRects().length) {
        target.focus({preventScroll:true});
      }
    }
    function shortcut(event) {
      if (event.defaultPrevented || event.isComposing || event.repeat || event.altKey || event.shiftKey ||
          !(event.ctrlKey || event.metaKey) || event.key.toLowerCase()!=="k" ||
          event.target.type==="password" || event.target.ownerDocument.querySelector("dialog[open]") ||
          document.querySelector("dialog[open]")) return;
      event.preventDefault();
      start(event.target);
    }
    input.oninput = () => render();
    input.onkeydown = event => {
      if (event.isComposing) return;
      switch (event.key) {
        case "ArrowDown": mark(active+1); break;
        case "ArrowUp": mark(active-1); break;
        case "Enter": select(active); break;
        case "Escape": cancel(); break;
        default: return;
      }
      event.preventDefault();
      event.stopPropagation();
    };
    open.onclick = element("switch-home").onclick = event => start(event.currentTarget);
    element("switch-close").onclick = cancel;
    dialog.oncancel = event => { event.preventDefault(); cancel(); };
    document.addEventListener("keydown",shortcut);
    // Each embedded page has its own keyboard event tree. Register once
    // per same-origin document, without touching field values or focus.
    document.addEventListener("load", event => {
      if (event.target.tagName==="IFRAME" && workspace.contains(event.target)) {
        event.target.contentDocument?.addEventListener("keydown",shortcut);
      }
    }, true);
    window.addEventListener("game-language-change", () => { if (dialog.open) render(true); });
  }
  setupSwitcher();

  let providers = [];
  let providerOptions = [];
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
      if (document.fullscreenElement) return; // The browser restores the previous view.
      if (event.target.type === "search" && event.target.value) return;
      event.preventDefault();
      if (panel.hasAttribute("data-fill-window")) fullPanel.click();
      else if (desktop.matches && windows.maximized()) windows.toggleSize();
      else if (inlineSection) returnToMenu();
      else closePanel();
    }
  });

  const modelForm = element("model-form");
  const keyDialog = element("key-dialog");
  const keyValue = element("key-value");
  const keyModel = element("key-model");
  const saveKey = element("save-key");
  const removeKey = element("remove-key");
  const refreshKeyList = element("refresh-keys");
  const checkKeyChange = element("check-key-change");
  let keys = null;
  let customModels = [];
  let customListUnavailable = false;
  let keyEdit = null;
  let savingKey = false;
  let keyDialogRead = null;
  let keySaveReceipts = false;
  let customModelReceipts = false;
  let conditionalModelUpdates = false;
  const modelConflicts = new Set();

  function modelFeedback(message, error = false) {
    feedback("model-status", message, error);
    feedback("power-model-status", message, error);
  }

  // WebKit can dispatch Enter before it scrolls a focused button into
  // view. Disabling the button then cancels that pending scroll.
  function settingsTrigger(control) {
    if (!control || document.activeElement !== control) return null;
    control.scrollIntoView({block: "nearest", inline: "nearest", behavior: "instant"});
    return control;
  }

  // Leave the user where they moved while the request was pending.
  function restoreSettingsFocus(control) {
    if (!control) return;
    function restore() {
      const dialog = control.closest("dialog[open]");
      if ((document.activeElement === document.body || document.activeElement === dialog) &&
          control.isConnected && !control.matches(":disabled") && !control.closest("[inert]") &&
          (dialog || isVisibleAction(control)))
        control.focus({preventScroll:true});
    }
    restore();
    if (document.activeElement === document.body) requestAnimationFrame(restore);
  }

  // Validate the entire reply before rebuilding either set of menus. A 200
  // response alone does not confirm that the server retained the choices.
  function readProviders(response, changes) {
    const rows = response?.providers;
    if (!distinctModelOptions(rows) || !rows.length ||
        rows.some(item => !distinctModelOptions(item.choices) || !item.choices.some(option => option.id === item.selected)) ||
        providers.some(previous => !rows.some(item => item.id === previous.id))) {
      throw Error("Incomplete model settings. Try again.");
    }
    if (changes && Object.entries(changes).some(([id, value]) => !rows.some(row => row.id === id && row.selected === value)))
      throw Error("The server did not confirm your choices. Review the selections and try again.");
    return rows;
  }

  function checkCustomModels(items) {
    if (!distinctModelOptions(items) || items.some(item =>
        typeof item.provider !== "string" || !item.provider.trim() || typeof item.model !== "string" ||
        !item.model.trim() || (item.url != null && typeof item.url !== "string")))
      throw Error("Custom model settings could not be read.");
  }

  function hasKeySlots(data, rows, {previous, requireRevisions = false} = {}) {
    return rows.every(({id}) => {
      const {revision, slots} = data?.[id] ?? {};
      if (!Array.isArray(slots) || !slots.every(slot => typeof slot?.model === "string")) return false;
      if (requireRevisions && (typeof revision !== "string" || !revision.trim())) return false;
      const old = previous?.[id];
      return !old || old.revision !== revision || (old.slots.length === slots.length &&
        slots.every((slot,i) => slot.model === old.slots[i].model));
    });
  }

  // The service returns display metadata only. Compare the complete ordered
  // list before replacing the old one, including a removal from the middle.
  function confirmedKeys(result, change) {
    if (change.requestId && change.requestId !== result?.requestId) return false;
    const data = result?.keys;
    if (!hasKeySlots(data, providers, {previous:keys, requireRevisions:true})) return false;
    const {provider, mode, index, model, revision} = change;
    const next = data[provider];
    const expected = keys[provider].slots.map(slot => slot.model);
    // A replacement can leave the model label unchanged. An old revision
    // needs an explicit no-change receipt for this specific submission.
    if (next.revision === revision) {
      if (mode !== "edit" || expected[index] !== model) return false;
      if (change.requestId ? result.unchanged !== true : Boolean(change.secret.trim())) return false;
    } else if (change.requestId && result.unchanged === true) return false;
    if (mode === "add") expected.push(model);
    else if (mode === "remove") expected.splice(index, 1);
    else expected[index] = model;
    return expected.length === next.slots.length && expected.every((value,i) => next.slots[i].model === value);
  }

  function modelDraft() {
    return new Map(providers.flatMap(({id,selected}) => {
      const value = element("model-" + id).value;
      return value === selected ? [] : [[id,{value,selected}]];
    }));
  }

  function draftFeedback(checked = false) {
    if (modelConflicts.size) {
      modelFeedback("Defaults changed elsewhere. Review each choice before saving.", true);
    } else if (modelDraft().size) {
      modelFeedback("Save model defaults to apply your changes.");
    } else {
      modelFeedback(checked ? "Your choices match the saved defaults." : "");
    }
  }

  // Refresh untouched fields, preserve other edits and surface only divergent
  // changes. Rechecking the same snapshot cannot dismiss a pending decision.
  function mergeDefaults(rows, draft) {
    providers = rows;
    renderProviders();
    for (const {id, selected, choices} of rows) {
      const pending = draft.get(id);
      if (!pending || pending.value === selected) {
        modelConflicts.delete(id);
        continue;
      }
      const offered = choices.some(choice => choice.id === pending.value);
      if (pending.selected !== selected || !offered) modelConflicts.add(id);
      for (const control of [element("model-" + id), element("power-model-" + id)]) {
        if (!offered) {
          const removed = option(pending.value, pending.value);
          removed.disabled = true;
          removed.translate = false;
          control.add(removed);
        }
        control.value = pending.value;
      }
    }
    renderModelReview();
    draftFeedback(true);
  }

  function resolveDefault(id, value, review) {
    for (const control of [element("model-" + id), element("power-model-" + id)]) {
      control.value = value;
      control.querySelector("option:disabled")?.remove();
    }
    if (modelConflicts.delete(id)) renderModelReview();
    draftFeedback(true);
    if (review) {
      const prefix = review.id === "default-conflicts" ? "" : "power-";
      const target = review.querySelector("button") || element("save-" + prefix + "models");
      target.focus();
    }
  }

  function renderModelReview() {
    for (const review of [element("default-conflicts"), element("power-default-conflicts")]) {
      review.replaceChildren();
      review.hidden = !modelConflicts.size;
      for (const {id, label, choices, selected} of providers) {
        if (!modelConflicts.has(id)) continue;
        const group = node("fieldset");
        const legend = node("legend", label);
        legend.translate = false;
        group.append(legend);
        const draft = element("model-" + id).value;
        for (const [value, title, action] of [[selected, "Saved default", "Use saved"], [draft, "Your choice", "Keep mine"]]) {
          const choice = choices.find(item => item.id === value);
          const row = node("div");
          const info = node("span");
          const name = node("span", choice && choice.label !== value ? choice.label + " · " + value : value);
          name.translate = false;
          info.id = review.id + "-" + id + (value === selected ? "-saved" : "-draft");
          info.append(node("small", title), name);
          row.append(info);
          if (choice) {
            const use = button(action, () => resolveDefault(id, value, review));
            use.setAttribute("aria-describedby", info.id);
            row.append(use);
          } else {
            row.append(node("small", "No longer offered"));
          }
          group.append(row);
        }
        review.append(group);
      }
    }
    updateModelActions();
  }

  // The compact defaults and detailed provider cards share one draft.
  function renderProviders() {
    const models = element("model-fields");
    const cards = element("providers");
    models.replaceChildren();
    cards.replaceChildren();
    providerOptions = [];
    for (const provider of providers) {
      const { label, id, choices } = provider;
      const modelTerms = choices.map(choice => choice.label + " " + choice.id).join(" ");
      providerOptions.push(
        ["Providers", label + " model", "power", "model-" + id, "research default " + modelTerms],
        ["Providers", label + " keys", "power", "add-" + id, "api power-ups add edit remove"],
        ["Providers", label + " default model", "power", "power-model-" + id, modelTerms],
      );
      const card = element("provider-card").content.firstElementChild.cloneNode(true);
      card.id = "provider-" + provider.id;
      card.querySelector("h3").id = card.id + "-name";
      card.querySelector("h3").textContent = provider.label;
      window.previewArt.drawIcon(card.querySelector("canvas"), provider.id);
      const add = card.querySelector("button");
      add.id = "add-" + provider.id;
      add.setAttribute("aria-label", `Add API key for ${provider.label}`);
      add.onclick = () => editKey(provider);
      const row = node("div", "", "field");
      const select = node("select");
      select.name = provider.id;
      select.id = "model-" + provider.id;
      select.setAttribute("aria-label", label + " model");
      const power = card.querySelector("select");
      power.id = "power-" + select.id;
      power.setAttribute("aria-label", provider.label + " default model");
      const jump = button(label, () => {
        power.focus({preventScroll: true});
        card.scrollIntoView({block: "start"});
      }, "text-button");
      jump.setAttribute("aria-controls", card.id);
      row.append(jump, select);
      if (["openai", "claude", "grok"].includes(id)) select.size = power.size = Math.min(6, choices.length);
      for (const control of [select, power]) {
        control.replaceChildren(...choices.map(choice => {
          const detail = control === power && ["openai", "claude"].includes(id) && choice.id !== choice.label;
          return option(choice.id, detail ? choice.label + " · " + choice.id : choice.label);
        }));
        control.value = provider.selected;
        control.onchange = () => resolveDefault(id, control.value);
      }
      if (["openai", "claude"].includes(id)) {
        const browse = button("List account models", () => {
          element("custom-editor").open = true;
          if (customProvider.value !== id) {
            customProvider.value = id;
            setupConnection();
          }
          element("custom-editor").scrollIntoView({block: "start"});
          element("account-load").focus({preventScroll: true});
          element("account-load").click();
        }, "text-button");
        browse.id = "list-" + id + "-models";
        browse.setAttribute("aria-controls", "account-choices");
        card.append(browse);
      }
      models.append(row);
      cards.append(card);
    }
    renderKeys();
  }

  function renderKeys() {
    for (const provider of providers) {
      const saved = keys?.[provider.id]?.slots ?? [];
      const card = element("provider-" + provider.id);
      card.querySelector(".provider-header span").textContent = keys?.[provider.id] ? `${saved.length} saved` : "Unavailable";
      for (const row of card.querySelectorAll(".key-row")) row.remove();
      for (const [index, slot] of saved.entries()) {
        const row = node("div", "", "key-row");
        const label = provider.choices.find((choice) => choice.id === slot.model)?.label || slot.model || "Any model";
        const edit = button("Edit / remove", () => editKey(provider, index));
        const key = card.id + "-key-" + index;
        edit.id = key + "-edit";
        const mask = node("span", "*****", "key-mask");
        mask.id = key;
        mask.setAttribute("role", "img");
        mask.setAttribute("aria-label", "Saved key " + (index + 1));
        const model = node("span", label);
        model.id = key + "-model";
        model.translate = !slot.model;
        edit.setAttribute("aria-labelledby", [edit.id, card.id + "-name", mask.id, model.id].join(" "));
        row.append(mask, model, edit);
        card.append(row);
      }
    }
    updateKeyButtons();
  }

  function updateKeyButtons() {
    refreshKeyList.disabled = savingKey || !providers.length;
    for (const {id} of providers) {
      const card = element("provider-" + id);
      for (const control of card.querySelectorAll(".provider-header button, .key-row button"))
        control.disabled = savingKey || !keys?.[id];
    }
  }

  function setKeyBusy(busy) {
    savingKey = busy;
    for (const control of [saveKey, removeKey, keyValue, keyModel])
      control.disabled = busy;
    element("close-key-dialog").disabled = busy && !keyDialogRead;
    checkKeyChange.disabled = busy || Boolean(keyValue.value);
    updateKeyButtons();
  }

  function editKey(provider, index = null) {
    if (savingKey || !keys?.[provider.id]) return;
    keyEdit = { provider: provider.id, index, revision: keys[provider.id].revision };
    const existing = index !== null;
    const current = existing ? keys[provider.id].slots[index].model : modelForm.elements[provider.id].value;
    element("key-title").textContent = `${existing ? "Edit" : "Add"} ${provider.label} API key`;
    element("key-value-label").textContent = provider.label + " API key";
    keyValue.value = "";
    keyValue.required = !existing;
    keyValue.placeholder = existing ? "*****" : "Paste API key";
    element("key-help").textContent = existing
      ? "Saved encrypted on this computer. Leave blank to keep this key."
      : "This key will be encrypted on this computer.";
    keyModel.replaceChildren(option("", "Any model"), ...provider.choices.map((choice) => option(choice.id, choice.label)));
    if (current && !provider.choices.some((choice) => choice.id === current)) keyModel.append(option(current, current));
    keyModel.value = current;
    removeKey.hidden = !existing;
    checkKeyChange.hidden = true;
    feedback("key-editor-status", "");
    keyDialog.showModal();
    keyValue.focus();
  }

  async function changeKey(mode) {
    if (savingKey || !keyEdit) return;
    const payload = { ...keyEdit, mode, model: keyModel.value, secret: mode === "remove" ? "" : keyValue.value };
    if (keySaveReceipts) payload.requestId = newUuid();
    keyValue.value = "";
    setKeyBusy(true);
    checkKeyChange.hidden = true;
    let conflict = false;
    feedback("key-editor-status", "Saving…");
    try {
      const result = await boundedRequest("/api/keys", payload);
      if (!confirmedKeys(result, payload)) throw Error();
      keys = result.keys;
      keyEdit = null;
      keyDialog.close();
      renderKeys();
      feedback("keys-status", mode === "remove" ? "Key removed." :
        payload.requestId && result.unchanged === true ? "Key already up to date." : "Key saved.");
      window.dispatchEvent(new Event("game-providers-changed"));
    } catch (error) {
      if (error.status === 409) {
        keyEdit = null;
        keyDialog.close();
        conflict = true;
      } else {
        checkKeyChange.hidden = error instanceof ResponseError && error.status < 500;
        feedback("key-editor-status", error instanceof ResponseError ? error.message :
          "Save unconfirmed. Check your saved keys before trying again.", true);
      }
    } finally {
      setKeyBusy(false);
      if (keyDialog.open && (document.activeElement === document.body || document.activeElement === keyDialog))
        keyValue.focus({preventScroll:true});
    }
    if (conflict) await refreshKeys(true);
    else if (!keyDialog.open) element("add-" + payload.provider).focus();
  }

  // Read only the slot metadata. A changed list cannot prove which writer
  // changed it or that the same row index still identifies the same key.
  async function refreshKeys(conflict = false) {
    const edit = keyDialog.open ? keyEdit : null;
    if (savingKey || !providers.length || (edit && keyValue.value)) return;
    const trigger = edit ? checkKeyChange : refreshKeyList;
    const restore = settingsTrigger(trigger) || conflict;
    const status = edit ? "key-editor-status" : "keys-status";
    if (edit) keyDialogRead = new AbortController();
    setKeyBusy(true);
    feedback(status, "Checking saved keys…");
    try {
      const settings = await boundedRequest("/api/settings", undefined, keyDialogRead?.signal);
      if (edit && (!keyDialog.open || keyEdit !== edit)) return;
      const next = settings?.keys;
      if (!hasKeySlots(next, providers, {previous:keys, requireRevisions:true})) throw Error();
      keys = next;
      renderKeys();
      if (conflict || (edit && keys[edit.provider].revision !== edit.revision)) {
        if (edit) {
          keyEdit = null;
          keyDialog.close();
        }
        feedback("keys-status", "Saved keys changed. Review the refreshed list before editing.", true);
      } else {
        feedback(status, edit ? "Saved keys for this provider are unchanged." : "Key list refreshed.");
      }
      window.dispatchEvent(new Event("game-providers-changed"));
    } catch {
      if (keyDialogRead?.signal.aborted) return;
      if (conflict) {
        keys = null;
        renderKeys();
      }
      feedback(status, "Could not check saved keys. Try again.", true);
    } finally {
      const canceled = keyDialogRead?.signal.aborted;
      keyDialogRead = null;
      setKeyBusy(false);
      if (!canceled && restore) restoreSettingsFocus(keyDialog.open ? checkKeyChange : refreshKeyList);
    }
  }

  refreshKeyList.onclick = () => void refreshKeys();
  checkKeyChange.onclick = () => void refreshKeys();
  keyValue.addEventListener("input", () => { checkKeyChange.disabled = savingKey || Boolean(keyValue.value); });
  element("key-form").addEventListener("submit", (event) => {
    event.preventDefault();
    if (keyEdit) void changeKey(keyEdit.index === null ? "add" : "edit");
  });
  removeKey.addEventListener("click", () => void changeKey("remove"));
  element("close-key-dialog").addEventListener("click", () => { if (!savingKey || keyDialogRead) keyDialog.close(); });
  keyDialog.addEventListener("cancel", (event) => { if (savingKey && !keyDialogRead) event.preventDefault(); });
  keyDialog.addEventListener("close", () => {
    if (!keyDialog.open) {
      const edit = keyEdit;
      keyDialogRead?.abort();
      keyValue.value = "";
      keyEdit = null;
      if (edit && (keyDialogRead || !savingKey)) {
        const id = edit.index === null ? "add-" + edit.provider : "provider-" + edit.provider + "-key-" + edit.index + "-edit";
        restoreSettingsFocus(element(id));
      }
    }
  });

  function updateModelActions() {
    const disabled = element("check-models").disabled || modelConflicts.size > 0;
    element("save-models").disabled = element("save-power-models").disabled = disabled;
  }

  function setModelsBusy(busy) {
    for (const field of document.querySelectorAll("#model-fields select, .provider-model select")) field.disabled = busy;
    const lockCatalog = busy || customListUnavailable || !providers.length;
    for (const field of document.querySelectorAll("#providers [aria-controls=account-choices], #custom-saved button"))
      field.disabled = lockCatalog;
    element("check-models").disabled = element("check-power-models").disabled = busy || !providers.length;
    element("default-conflicts").inert = element("power-default-conflicts").inert = busy;
    updateModelActions();
    element("custom-fields").disabled = lockCatalog;
    element("custom-saved").inert = lockCatalog;
  }

  const customProvider = element("custom-provider");
  const customID = element("custom-id");
  const customKey = element("custom-secret");
  const accountList = element("account-models");
  let accountLookup;
  function stopAccountLookup() {
    accountLookup?.abort();
    accountLookup = undefined;
    element("account-load").disabled = false;
  }
  function setupConnection() {
    stopAccountLookup();
    const external = customProvider.value === "custom";
    element("custom-connection").hidden = !external;
    element("custom-url").disabled = !external;
    element("account-load").hidden = !["openai", "claude"].includes(customProvider.value);
    element("account-choices").hidden = true;
    accountList.replaceChildren();
    customID.value = customKey.value = "";
    feedback("custom-status", "");
  }
  customProvider.onchange = setupConnection;
  element("custom-editor").ontoggle = event => { if (!event.target.open) customKey.value = ""; };
  accountList.onchange = () => { customID.value = accountList.value; };
  element("account-load").onclick = async () => {
    const provider = customProvider.value;
    const load = element("account-load");
    if (load.matches(":disabled")) return;
    const refocus = settingsTrigger(load);
    accountLookup = new AbortController();
    const {signal} = accountLookup;
    load.disabled = true;
    element("account-choices").hidden = true;
    feedback("custom-status", "Loading account models…");
    try {
      const {models} = await boundedRequest("/api/account-models", {provider}, signal);
      if (signal.aborted) return;
      if (!Array.isArray(models) || models.some(id => typeof id !== "string" || !id.trim()) ||
          new Set(models).size !== models.length) throw Error();
      accountList.replaceChildren(...models.map(id => option(id, id)));
      accountList.selectedIndex = -1;
      element("account-choices").hidden = !models.length;
      feedback("custom-status", models.length ? "" : "No account models were returned.");
    } catch (error) {
      if (!signal.aborted) feedback("custom-status", error instanceof ResponseError ? error.message :
        "Could not load the account model list. Try again.", true);
    } finally {
      if (!signal.aborted) {
        accountLookup = undefined;
        load.disabled = false;
        if (refocus) restoreSettingsFocus(load);
      }
    }
  };

  function renderCustomModels(items) {
    // A failed catalog read is separate from an empty list. Keep the
    // last displayed names and form draft until a successful recheck.
    const retry = customListUnavailable;
    customListUnavailable = items === null;
    if (customListUnavailable) {
      stopAccountLookup();
      feedback("custom-status", "Custom models unavailable. Select Check saved defaults to reload the list.", true);
      return;
    }
    if (retry) feedback("custom-status", "Custom model list refreshed.");
    customModels = items || [];
    const list = element("custom-saved");
    list.replaceChildren();
    for (const [index,item] of customModels.entries()) {
      const row = node("div", "", "key-row");
      const provider = providers.find(entry => entry.id === item.provider);
      const name = node("strong", provider?.label || item.label);
      const detail = node("span", item.model);
      if (item.url) {
        const endpoint = node("bdi");
        endpoint.dir = "ltr";
        for (const part of item.url.split(/(\/+)/)) {
          endpoint.append(part);
          if (part === "/") endpoint.append(node("wbr"));
        }
        detail.append(" ", endpoint);
      }
      name.translate = detail.translate = false;
      const remove = button("Remove from list", () => changeCustomModels({remove: item.id}));
      remove.id = "custom-remove-" + index;
      name.id = remove.id + "-name";
      detail.id = remove.id + "-detail";
      remove.setAttribute("aria-labelledby", [remove.id,name.id,detail.id].join(" "));
      row.append(name, detail, remove);
      list.append(row);
    }
    window.dispatchEvent(new Event("game-custom-models-changed"));
  }

  async function saveModelSettings(url, body) {
    try { return await boundedRequest(url, body); }
    catch (error) {
      if (error instanceof ResponseError) throw error;
      throw Error("Save unconfirmed. Check your model settings before trying again.");
    }
  }

  // The service accepts a root, an API base or a full endpoint. Compare
  // them locally. A model name can exist on several different servers.
  function customEndpoint(value) {
    if (typeof value !== "string") return null;
    try {
      const url = new URL(value);
      if (!["http:", "https:"].includes(url.protocol) || url.username || url.password || url.search || url.hash)
        return null;
      const path = url.pathname.replace(/\/+$/, "") || "/v1";
      url.pathname = path.endsWith("/chat/completions") ? path : path + "/chat/completions";
      return url.href;
    } catch { return null; }
  }

  function confirmedCustomChange(body, items, rows) {
    if (body.remove) return !items.some(item => item.id === body.remove);
    const added = items.filter(item => item.provider === body.provider && item.model === body.model &&
      !customModels.some(previous => previous.id === item.id));
    if (body.provider !== "custom") return added.length === 1 &&
      rows.some(row => row.id === body.provider && row.choices.some(choice => choice.id === body.model));
    const endpoint = customEndpoint(body.url);
    return endpoint && added.filter(item => customEndpoint(item.url) === endpoint &&
      item.label === (body.label || body.model) && item.hasKey === Boolean(body.secret.trim())).length === 1;
  }

  async function changeCustomModels(body) {
    if (element("custom-fields").disabled) return;
    stopAccountLookup();
    const draft = modelDraft();
    const requestId = customModelReceipts ? newUuid() : null;
    const submitter = settingsTrigger(document.activeElement?.closest("#custom-form input, #custom-add, #custom-saved button"));
    setModelsBusy(true);
    feedback("custom-status", "Saving…");
    try {
      const saved = await saveModelSettings("/api/custom-models", requestId ? {...body,requestId} : body);
      if (requestId && saved?.requestId !== requestId)
        throw Error("Save unconfirmed. Check your model settings before trying again.");
      checkCustomModels(saved?.customModels);
      const rows = readProviders(saved);
      if (!confirmedCustomChange(body, saved.customModels, rows))
        throw Error("Save unconfirmed. Check your model settings before trying again.");
      mergeDefaults(rows, draft);
      renderCustomModels(saved.customModels);
      if (!body.remove) {
        customID.value = element("custom-name").value = "";
        accountList.selectedIndex = -1;
      }
      feedback("custom-status", body.remove ? "Model removed." : body.provider === "custom" ?
        "Model added to AI search." : "Model added. Choose it on the provider card to change your default.");
      window.dispatchEvent(new Event("game-providers-changed"));
    } catch (error) {
      feedback("custom-status", error.message, true);
    } finally {
      setModelsBusy(false);
      if (submitter) {
        const target = submitter.isConnected ? submitter : element(submitter.id) ||
          element("custom-saved").querySelector(".key-row:last-child button") ||
          (element("custom-editor").open ? element("custom-add") : element("custom-editor").querySelector("summary"));
        restoreSettingsFocus(target);
      }
    }
  }

  element("custom-form").onsubmit = event => {
    event.preventDefault();
    const body = {provider: customProvider.value, model: customID.value.trim()};
    if (body.provider === "custom") {
      body.label = element("custom-name").value.trim();
      body.url = element("custom-url").value.trim();
      body.secret = customKey.value;
    }
    customKey.value = "";
    void changeCustomModels(body);
  };

  // A check only reads settings. Never retry an unconfirmed save or reset
  // the separate connection form while resolving defaults.
  async function checkDefaults(draft) {
    modelFeedback("Checking saved defaults…");
    try {
      const settings = await boundedRequest("/api/settings");
      const rows = readProviders(settings);
      if (conditionalModelUpdates && settings.conditionalModelUpdates !== true)
        throw Error("Incomplete model settings. Try again.");
      if (settings.customModels != null) checkCustomModels(settings.customModels);
      conditionalModelUpdates = settings.conditionalModelUpdates === true;
      mergeDefaults(rows, draft);
      if (settings.customModels !== undefined || customModelReceipts)
        renderCustomModels(settings.customModels ?? null);
      window.dispatchEvent(new Event("game-providers-changed"));
    } catch {
      modelFeedback("Could not check saved defaults. Your choices are unchanged.", true);
    }
  }

  function finishModelAction(submitter) {
    setModelsBusy(false);
    if (!submitter) return;
    const review = element(submitter.id.includes("-power-") ? "power-default-conflicts" : "default-conflicts");
    const choice = review.querySelector("button");
    if (choice && (document.activeElement === document.body || document.activeElement === submitter) &&
        !choice.closest("[inert]") && (isVisibleAction(choice) || isVisibleAction(submitter))) choice.focus();
    else restoreSettingsFocus(submitter);
  }

  for (const control of [element("check-models"),element("check-power-models")]) {
    control.onclick = async () => {
      if (control.disabled) return;
      const submitter = settingsTrigger(control);
      const draft = modelDraft();
      setModelsBusy(true);
      try { await checkDefaults(draft); }
      finally { finishModelAction(submitter); }
    };
  }

  modelForm.addEventListener("submit", async (event) => {
    event.preventDefault();
    if (element("save-models").disabled) return;
    const draft = modelDraft();
    if (!draft.size) {
      modelFeedback("These models are already selected.");
      return;
    }
    const changes = Object.fromEntries(Array.from(draft, ([id, item]) => [id, item.value]));
    const expected = Object.fromEntries(Array.from(draft, ([id, item]) => [id, item.selected]));
    const submitter = settingsTrigger(event.submitter);
    setModelsBusy(true);
    modelFeedback("Saving…");
    try {
      const saved = await saveModelSettings("/api/models", conditionalModelUpdates ? {changes, expected} : changes);
      providers = readProviders(saved, changes);
      renderProviders();
      modelFeedback("Research model defaults saved.");
      window.dispatchEvent(new Event("game-providers-changed"));
    } catch (error) {
      if (conditionalModelUpdates && error.status === 409) await checkDefaults(draft);
      else modelFeedback(error.message, true);
    } finally {
      finishModelAction(submitter);
    }
  });

  const retrySettings = element("retry-settings");
  retrySettings.onclick = () => void loadSettings();
  async function loadSettings() {
    if (retrySettings.disabled) return;
    retrySettings.disabled = true;
    modelFeedback("Loading model settings…");
    feedback("keys-status", "Loading provider settings…");
    const { reply, signal, report } = readInventory("/api/settings", loadSettings, () => {
      const message = "Settings are still loading. You can wait or retry.";
      modelFeedback(message);
      feedback("keys-status", message);
      retrySettings.hidden = retrySettings.disabled = false;
    });
    try {
      const settings = await reply;
      if (signal.aborted) return;
      const rows = readProviders(settings);
      if (typeof settings.checkpoint?.checkpoint !== "string" ||
          (settings.keys && !hasKeySlots(settings.keys, rows, {requireRevisions:settings.keySaveReceipts === true})))
        throw Error("Incomplete model settings. Try again.");
      if (settings.customModels != null) checkCustomModels(settings.customModels);
      conditionalModelUpdates = settings.conditionalModelUpdates === true;
      keySaveReceipts = settings.keySaveReceipts === true;
      customModelReceipts = settings.customModelReceipts === true;
      providers = rows;
      keys = settings.keys;
      customProvider.replaceChildren(customProvider.options[0], ...providers.map(item => option(item.id, item.label)));
      setupConnection();
      renderCustomModels(settings.customModels ?? (customModelReceipts ? null : []));
      element("checkpoint-name").translate = settings.checkpoint.checkpoint === "Native checkpoint";
      element("checkpoint-name").textContent = settings.checkpoint.checkpoint;
      element("checkpoint-revision").textContent = settings.checkpoint.revision ? `Revision ${settings.checkpoint.revision}` : "";
      element("checkpoint").hidden = false;
      renderProviders();
      setModelsBusy(false);
      if ((optionSearch.value || optionPage.value) && !optionList.contains(document.activeElement)) renderOptions();
      modelFeedback("");
      feedback("keys-status", settings.keyError, Boolean(settings.keyError));
      report(settings.keyError ? "warning" : "ready");
      retrySettings.hidden = true;
    } catch (error) {
      if (signal.aborted) return;
      modelFeedback(error.message, true);
      feedback("keys-status", error.message, true);
      report("error");
      retrySettings.hidden = false;
    } finally {
      if (!signal.aborted) retrySettings.disabled = false;
    }
  }

  const directories = window.createStructureDirectories?.({ element, request, feedback, node, button });
  if (!directories) {
    element("directory-form").onsubmit = event => event.preventDefault();
    for (const control of element("directory-form").elements) control.disabled = true;
    element("directory-history").hidden = true;
    feedback("directory-context", "Restart the Game UI launcher to enable directory browsing.", true);
  }
  const structureSearch = element("structure-search");
  const runSearch = element("run-search");
  const binderFilter = element("binder-filter");
  const runOrder = element("run-order");
  const filePicker = element("structure-file");
  const folderPicker = element("structure-folder");
  const localPicker = element("local-file");
  const sourceFilter = element("structure-source");
  const cageButton = element("show-cage");
  const structureLimit = 12 * 1024 * 1024;
  let library = null;
  let archiveScope = null;
  let selection = 0;
  let pendingView;

  function nextView(id) {
    if (pendingView && pendingView.id !== id) {
      pendingView.controller.abort();
      pendingView = undefined;
    }
    return ++selection;
  }

  function readView(id) {
    if (pendingView) return pendingView.promise;
    const controller = new AbortController();
    const promise = request("/api/view/" + id, { signal: controller.signal }).finally(() => {
      if (pendingView?.controller === controller) pendingView = undefined;
    });
    pendingView = { id, controller, promise };
    return promise;
  }
  let localFiles = [];
  const deviceCopies = window.deviceStructureCopies;
  let deviceFiles = [];
  let deviceRefresh = 0;
  let localIndex = -1;
  let pendingLocalRead;
  let failedLocal;
  const retryArchive = element("retry-archive");
  const refreshButtons = document.querySelectorAll("[data-refresh], #retry-archive");

  const generationReport = window.createGenerationReport?.({ element, node, request, feedback });
  if (!generationReport) {
    feedback("generation-report-status", "Restart the Game UI launcher to load generation report settings.", true);
  }
  const aiSearch = setupAI(request, feedback, newUuid);
  if (window.createGameWorkflow) {
    workflow = window.createGameWorkflow({
      element, node, button, request, feedback, moveSection, connectWorkflowSettings, aiSearch,
      customModels: () => customModels,
      resetPageScroll(id) {
        const tab = element("tab-" + id);
        scrollPositions.delete(tab);
        if (activeTab === tab || inlineSection?.id === id) panelScroll.scrollTop = 0;
      },
      refreshOptions() {
        if (activeTab === tabs[0] && !inlineSection && (optionSearch.value || optionPage.value)) renderOptions();
      },
      switchView(id, jump) {
        const content = element(id);
        activate(content, jump);
        panelScroll.scrollTop = 0;
        focusPanel(content, false, jump);
      },
      navigate(id, jump) {
        if (inlineSection) useTool(id, jump);
        else openPanel(element("tab-" + id), { focus: true, jump });
      },
    });
  } else {
    // A running pre-module launcher still owns its form. Reconnect to that
    // form on request without starting a replacement or replaying a step.
    const frame = element("workflow-frame");
    const steps = element("workflow-steps");
    const open = element("workflow-open");
    const close = element("workflow-close");
    const session = element("workflow-session");
    let sessionId;
    let watch;
    function detach() {
      clearInterval(watch);
      watch = undefined;
      frame.hidden = steps.hidden = close.hidden = true;
      frame.removeAttribute("src");
      feedback("workflow-status", "The workflow has closed.");
    }
    open.onclick = async () => {
      if (!frame.hidden) return frame.scrollIntoView({ block: "nearest" });
      open.disabled = true;
      try {
        const status = await request("/api/workflow");
        const current = status.running ? status : await request("/api/workflow", { body: {} });
        if (!current.ready || current.url !== "/workflow/live/") {
          feedback("workflow-status", "The workflow did not open. Restart the Game UI launcher and try again.", true);
          return;
        }
        sessionId = current.session;
        const url = new URL(current.url, location.origin);
        if (sessionId) url.searchParams.set("session", sessionId);
        if (!panelScroll.moveBefore) panelScroll.append(session);
        session.hidden = !panelScroll.moveBefore && !panelScroll.contains(element("disease"));
        frame.src = url.href;
        frame.hidden = steps.hidden = close.hidden = false;
        steps.open = true;
        feedback("workflow-status", "");
        const timer = watch = setInterval(async () => {
          try {
            const state = await request("/api/workflow");
            if (timer === watch && (!state.running || sessionId !== state.session)) detach();
          } catch { /* A failed status check must leave the form intact. */ }
        }, 3000);
      } catch (error) {
        feedback("workflow-status", error.message, true);
      } finally {
        open.disabled = false;
      }
    };
    close.onclick = async () => {
      close.disabled = true;
      const closing = watch;
      try {
        await request("/api/workflow/stop", { body: { session: sessionId } });
        if (closing === watch) detach();
      } catch (error) {
        feedback("workflow-status", error.message, true);
      } finally {
        close.disabled = false;
      }
    };
    element("longevity-open").onclick = () => {
      openPanel(element("tab-disease"), { jump: "workflow-open" });
      open.click();
    };
    workflow = {
      options: () => [],
      activate(id) {
        if (session.parentElement === panelScroll) session.hidden = id !== "disease";
      },
    };
  }

  // Render on first use, before focus or scroll restoration. Once used,
  // even empty filters and background previews stay current on refresh.
  const pendingLists = new Map([
    ["results", renderRuns],
    // A preview may already have replaced the loading message with a file name.
    ["structures", () => renderStructures(!selection || !element("structure-status").textContent)],
  ]);
  function openList(id) {
    const render = pendingLists.get(id);
    if (!render) return;
    pendingLists.delete(id);
    if (library || localFiles.length || (id === "structures" && deviceFiles.length)) render();
  }

  // The run data is fixed between archive refreshes. Sort each requested
  // order once, even when a search changes on every keystroke.
  function orderedRuns(order) {
    if (!library.orders.has(order)) {
      const runs = library.runs.slice();
      if (order === "oldest") runs.reverse();
      else if (order === "name" || order === "disease") {
        const compare = new Intl.Collator(undefined, { numeric: true }).compare;
        runs.sort((a, b) => compare(a[order], b[order]));
      }
      library.orders.set(order, runs);
    }
    return library.orders.get(order);
  }

  const { showRows } = window.gameRecords;

  // Only the metadata caption is UI text. Localize it once per language
  // instead of walking every saved name whenever the window moves.
  const runResults = element("run-results");
  runResults.translate = false;
  function runRow(run, kind, language) {
    let cached = runRows.get(run);
    if (cached?.language === language) return cached.item;
    const count = library.counts.get(run.id) || 0;
    if (!cached) {
      const item = count
        ? button(run.name, () => browseScope(run), "result-button")
        : node("article", run.name, "result-button");
      const summary = node("span", "", "run-meta");
      item.append(node("span", run.disease + " · " + run.target), summary);
      cached = {item, summary};
      runRows.set(run, cached);
    }
    const dateAndKind = [run.savedAt.slice(0, 10), kind].filter(Boolean).join(" · ");
    const files = count ? `${count} indexed · Open` : "No indexed files";
    cached.summary.textContent = (locale?.translate(dateAndKind) ?? dateAndKind) + " · " +
      (locale?.translate(files) ?? files);
    cached.language = language;
    return cached.item;
  }

  function renderRuns() {
    pendingLists.delete("results");
    if (!library) return;
    const match = matcher(runSearch.value);
    const rows = [];
    const matchesForPDF = [];
    const binder = binderFilter.value;
    const language = document.documentElement.lang;
    for (const run of orderedRuns(runOrder.value)) {
      const kind = run.binder || "Unrecorded";
      if (binder && kind !== binder) continue;
      if (match && !searchText.has(run)) {
        searchText.set(run, fold([run.disease, run.target, run.name, kind, locale?.translate(kind), run.savedAt].join(" ")));
      }
      if (match && !match(searchText.get(run))) continue;
      matchesForPDF.push(run.id);
      rows.push(runRow(run, kind, language));
    }
    showRows(runResults, rows, 84);
    window.gameRecords.setMatches(matchesForPDF);
    const label = rows.length ? `${rows.length} saved ${rows.length === 1 ? "run" : "runs"}` : "No matching runs.";
    const message = label + (library.truncated ? " · Structure index limited" : "");
    // Replacing an unchanged live region announces the same count repeatedly
    // and forces style checks across the archive on every search keystroke.
    const status = element("run-status");
    if (status.dataset.error !== "false" || (locale?.original(status) ?? status.textContent) !== message)
      feedback("run-status", message);
  }

  function browseScope(scope) {
    archiveScope = scope;
    sourceFilter.value = scope ? "saved" : "all";
    if (scope?.id) window.gameRecords.selectRun(scope.id);
    structureSearch.value = "";
    renderStructures();
    if (inlineSection) useTool("structures", "structure-search");
    else openPanel(element("tab-structures"), { focus: true, jump: "structure-search" });
  }

  function localCaption(index, filename) {
    const caption = node("span", "Local " + (index + 1));
    if (filename) {
      const path = node("bdi", filename);
      path.translate = false;
      caption.append(" · ", path);
    }
    return caption;
  }

  function fileRow({entry, index, local}) {
    const item = button(entry.name, local ? () => visitLocal(index) : () => void showSaved(entry), "result-button");
    if (local) item.append(localCaption(index, entry.webkitRelativePath || entry.name));
    else if (entry.category === "edited") {
      const name = node("bdi", entry.name);
      name.translate = false;
      item.replaceChildren(name);
      const onDevice = typeof entry.read === "function";
      item.append(node("span", onDevice ? "Edited structures on this device" : "Edited structures"));
      if (onDevice) {
        // A backup must use the original saved bytes without reopening the
        // editor, replacing a draft or converting the coordinate format.
        const row = node("div", "", "device-copy");
        const backup = button("", async () => {
          backup.disabled = true;
          try {
            await deviceCopies.download(entry);
            feedback("structure-status", "Download prepared.");
          } catch (error) {
            feedback("structure-status", error.message, true);
          } finally {
            backup.disabled = false;
          }
        }, "square-button");
        backup.title = "Download " + entry.name;
        backup.setAttribute("aria-label", backup.title);
        backup.innerHTML = '<svg viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="currentColor" ' +
          'stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">' +
          '<path d="M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4"/></svg>';
        row.append(item, backup);
        return row;
      }
    } else {
      item.translate = !entry.disease;
      item.append(node("span", entry.disease ? `${entry.disease} · ${entry.target}` : "Project example · Calmodulin complex"));
    }
    return item;
  }

  function renderStructures(reportCount = true) {
    pendingLists.delete("structures");
    const match = matcher(structureSearch.value);
    const results = [];
    element("structure-scope").hidden = !archiveScope;
    sourceFilter.disabled = Boolean(archiveScope);
    if (archiveScope) {
      element("scope-name").textContent = [archiveScope.disease, archiveScope.target, archiveScope.name].filter(Boolean).join(" · ");
    }
    const filter = sourceFilter.value;
    for (const file of listFiles()) {
      const {entry, local} = file;
      if (filter === "edited" && entry.category !== "edited") continue;
      if (local ? archiveScope || filter === "saved" : filter === "local") continue;
      if (archiveScope && (archiveScope.disease !== entry.disease || archiveScope.target !== entry.target ||
          (archiveScope.id && archiveScope.id !== entry.runId))) continue;
      if (match && !match(file.search ??= fold(local ? entry.webkitRelativePath + " " + entry.name :
          [entry.name, entry.disease, entry.target].join(" ")))) continue;
      if (!fileRows.has(file)) fileRows.set(file, fileRow(file));
      results.push(fileRows.get(file));
    }
    showRows(element("structure-results"), results, 65);
    if (!reportCount) return;
    const label = results.length ? `${results.length} ${results.length === 1 ? "structure" : "structures"} listed` : "No matching structures.";
    feedback("structure-status", label + (library?.truncated ? " · Structure index limited" : ""));
  }

  // Cache file rows and search text until the local collection or archive changes.
  let fileEntries;
  function listFiles() {
    return fileEntries ??= [...localFiles, ...deviceFiles, ...(library?.structures || [])].map((entry, index) => ({
      entry, index, local: entry instanceof File,
    }));
  }

  function refreshFiles() {
    fileEntries = undefined;
    if (!pendingLists.has("structures")) renderStructures();
  }

  // Phone copies remain readable even when the service archive is offline.
  // Never pass their contents or names to the desktop's API.
  async function refreshDeviceFiles() {
    const revision = ++deviceRefresh;
    const notice = element("device-copy-status");
    try {
      const entries = await deviceCopies.list();
      if (revision !== deviceRefresh) return;
      deviceFiles = entries;
      notice.hidden = true;
      refreshFiles();
    } catch {
      if (revision !== deviceRefresh) return;
      notice.hidden = false;
      feedback(notice.id, "Could not read edited structures on this device. Refresh to try again.", true);
    }
  }

  if (deviceCopies) window.mountDeviceBackup?.(refreshDeviceFiles);

  function canSwitchFile(status = "structure-status") {
    if (!window.gameMovie.recording) return true;
    feedback(status, "Finish or cancel the recording before switching files.", true);
    return false;
  }

  async function showStructure(entry, {background = false, localSlot = -1} = {}) {
    if (!canSwitchFile()) return;
    if (window.StructureEditor?.active && (background || !await window.StructureEditor.beforeSwitch())) return;
    // Only an explicit choice in an already expanded panel can reveal the
    // canvas. The startup example may finish after a user has started editing.
    const revealFrom = !background && workspace.classList.contains("expanded") ? activeTab : null;
    const { name } = entry;
    const local = entry instanceof File;
    const format = local ? localFormat(entry) : entry.format;
    const onDevice = typeof entry.read === "function";
    const current = nextView(local || onDevice ? undefined : entry.id);
    if (local) {
      clearLocalIssue();
      pendingLocalRead = {token:current,slot:localSlot};
    }
    window.gameViewer.setLoading(true);
    feedback("structure-status", "Loading coordinates…");
    try {
      const coordinates = local ? await entry.text() : onDevice ? await entry.read() : await readView(entry.id);
      if (current !== selection) return;
      // Archived run files carry a run ID but may have no role labels.
      // Separate their chains visually without assigning binder identities.
      const colors = entry.runId ? {byChain:true} : null;
      await window.gameViewer.load(coordinates, format, name, () => current === selection, colors);
      if (current !== selection) return;
      if (local && localFiles[localSlot]===entry) commitLocal(localSlot);
      if (entry.runId) window.gameRecords.selectRun(entry.runId);
      cageButton.hidden = false;
      if (revealFrom === activeTab) setExpanded(false);
      feedback("structure-status", `Viewing ${name}`);
    } catch (error) {
      if (current !== selection) return;
      feedback("structure-status", error.message, true);
      if (local && localFiles[localSlot]===entry) {
        failedLocal = localSlot;
        element("local-issue-name").textContent = entry.webkitRelativePath || entry.name;
        element("local-issue").hidden = false;
      }
    } finally {
      if (pendingLocalRead?.token === current) pendingLocalRead = undefined;
      if (current === selection) window.gameViewer.setLoading(false);
    }
  }

  function showSaved(structure) {
    return showStructure(structure);
  }

  function clearLocalIssue() {
    failedLocal = undefined;
    element("local-issue-name").textContent = "";
    element("local-issue").hidden = true;
  }

  function commitLocal(index) {
    localIndex = index;
    // A failed initial read has no confirmed file. A native select with
    // selectedIndex -1 looks empty and offers no cue for a keyboard user.
    if (index < 0 && localFiles.length) {
      const prompt = option("", "Choose a file");
      prompt.hidden = prompt.disabled = true;
      localPicker.append(prompt);
    } else localPicker.querySelector("option[hidden]")?.remove();
    localPicker.selectedIndex = index < 0 ? localPicker.length - 1 : index;
    element("local-remove").disabled = index<0;
    element("local-prev").disabled = element("local-next").disabled = localFiles.length<2 && index>=0;
  }

  function refreshLocal(index) {
    clearLocalIssue();
    const choices = document.createDocumentFragment();
    localFiles.forEach((file, i) => choices.append(option(i, (i + 1) + " · " + (file.webkitRelativePath || file.name))));
    localPicker.replaceChildren(choices);
    commitLocal(index);
    element("local-collection").hidden = !localFiles.length;
    refreshFiles();
  }

  function visitLocal(index) {
    if (!localFiles.length) return;
    // The native select already changed. Keep the confirmed choice while
    // a prompt, a file read or a render can still fail or be superseded.
    localPicker.selectedIndex = localIndex < 0 ? localPicker.length - 1 : localIndex;
    const slot = (index + localFiles.length) % localFiles.length;
    void showStructure(localFiles[slot],{localSlot:slot});
  }

  function stepLocal(delta) {
    const cursor = pendingLocalRead?.token===selection ? pendingLocalRead.slot : failedLocal ?? localIndex;
    visitLocal(cursor<0 ? (delta<0 ? -1 : 0) : cursor+delta);
  }

  const localFormat = file => /\.pdb$/i.test(file.name) ? "pdb" : "cif";
  const validStructureFile = file => /\.(?:mmcif|cif|pdb)$/i.test(file.name) &&
    file.size > 0 && file.size <= structureLimit;
  const movieOrder = new Intl.Collator("en", { numeric: true });
  const movieList = element("movie-sources");
  let movieFiles = [];
  function setMovieFiles(files, append = false) {
    if (window.gameMovie.recording) return;
    const invalid = !files.every(validStructureFile);
    feedback("movie-source-status", append && invalid ? "Choose nonempty PDB or mmCIF files up to 12 MiB each." : "", invalid);
    if (append && invalid) return;
    // File identity avoids adding a checked row twice, while keeping identically
    // named files from separate folders. Use the exact same order for encoding.
    if (append) files = Array.from(new Set([...movieFiles, ...files]));
    movieFiles = invalid ? [] : files.sort((a, b) => movieOrder.compare(a.name, b.name) ||
      movieOrder.compare(a.webkitRelativePath, b.webkitRelativePath));
    const choices = document.createDocumentFragment();
    movieFiles.forEach((file, i) => choices.append(option(i, (i + 1) + " · " + (file.webkitRelativePath || file.name))));
    movieList.replaceChildren(choices);
    element("movie-source-order").hidden = !movieFiles.length;
    window.gameMovie.setGenerations(movieFiles.map(file => ({ file, format: localFormat(file) })), invalid);
    updateMovie();
  }
  for (const id of ["movie-files", "movie-add-files"]) {
    element(id).onchange = event => {
      const files = Array.from(event.target.files);
      event.target.value = "";
      if (files.length) setMovieFiles(files, id === "movie-add-files");
    };
  }
  element("movie-remove-file").onclick = () => {
    const index = movieList.selectedIndex;
    setMovieFiles(movieFiles.filter((_, i) => i !== index));
    movieList.selectedIndex = Math.min(index, movieFiles.length - 1);
  };
  element("movie-clear-files").onclick = () => setMovieFiles([]);
  setupFolderExplorer("movie-source", validStructureFile, files => setMovieFiles(files, true));
  const pairInputs = [element("pair-start"), element("pair-end")];
  const pairShow = element("pair-show");
  const pairStatus = "pair-status";
  function updatePair() {
    const files = pairInputs.map(input => input.files[0]);
    const invalid = files.some(file => file && !validStructureFile(file));
    pairInputs.forEach((input, index) => {
      const caption = element(input.id + "-name");
      caption.translate = !files[index];
      caption.textContent = files[index]?.name || "No file selected";
    });
    pairShow.disabled = invalid || !files.every(Boolean);
    feedback(pairStatus, invalid ? "Choose nonempty PDB or mmCIF files up to 12 MiB each." : "", invalid);
  }
  for (const input of pairInputs) input.onchange = updatePair;
  pairShow.onclick = async () => {
    if (!canSwitchFile(pairStatus)) return;
    if (window.StructureEditor?.active && !await window.StructureEditor.beforeSwitch()) return;
    const current = nextView();
    pairShow.disabled = true;
    for (const input of pairInputs) input.disabled = true;
    window.gameViewer.setLoading(true);
    feedback(pairStatus, "Opening both files…");
    try {
      const files = await Promise.all(pairInputs.map(async input => {
        const file = input.files[0];
        return { name: file.name, format: localFormat(file), text: await file.text() };
      }));
      if (selection !== current) return;
      await window.gameViewer.loadPair(...files, () => current === selection);
      if (selection !== current) return;
      cageButton.hidden = false;
      feedback(pairStatus, "Two frames loaded in file order.");
      element("frame-pair").open = false;
      element("frame-play").focus();
    } catch (error) {
      if (selection === current) feedback(pairStatus, error.message, true);
    } finally {
      if (selection === current) window.gameViewer.setLoading(false);
      else feedback(pairStatus, "");
      for (const input of pairInputs) input.disabled = false;
      pairShow.disabled = false;
    }
  };

  function addLocal(entries) {
    if (!entries.length || !canSwitchFile()) return;
    const files = entries.filter(validStructureFile);
    const skipped = entries.length - files.length;
    feedback("file-status",
      skipped ? `Skipped ${skipped}. Choose nonempty PDB or mmCIF files up to 12 MiB each.` : "", Boolean(skipped));
    if (!files.length) return;
    const index = localFiles.length;
    localFiles = localFiles.concat(files);
    archiveScope = null;
    structureSearch.value = "";
    sourceFilter.value = "local";
    refreshLocal(localIndex);
    visitLocal(index);
  }

  for (const picker of [filePicker, folderPicker]) {
    picker.onchange = () => {
      const files = Array.from(picker.files);
      picker.value = "";
      addLocal(files);
    };
  }
  const scene = document.querySelector(".scene");
  for (const target of [scene, filePicker.closest(".file-action")]) {
    target.addEventListener("dragover", event => {
      if (!event.dataTransfer.types.includes("Files")) return;
      event.preventDefault();
      event.dataTransfer.dropEffect = "copy";
      target.classList.add("file-hover");
    });
    target.addEventListener("dragleave", event => {
      if (!target.contains(event.relatedTarget)) target.classList.remove("file-hover");
    });
    target.addEventListener("drop", event => {
      target.classList.remove("file-hover");
      if (!event.dataTransfer.types.includes("Files")) return;
      event.preventDefault();
      if (target===scene) useTool("structures");
      addLocal(Array.from(event.dataTransfer.files));
    });
  }
  localPicker.onchange = () => visitLocal(localPicker.selectedIndex);
  element("local-prev").onclick = () => stepLocal(-1);
  element("local-next").onclick = () => stepLocal(1);
  async function removeLocal(index, replace) {
    const entry = localFiles[index];
    if (!entry || !canSwitchFile()) return;
    if (localFiles.length===1) return element("forget-folder").click();
    if (replace && window.StructureEditor?.active && !await window.StructureEditor.beforeSwitch()) return;
    if (localFiles[index]!==entry) return;
    if (pendingLocalRead?.token===selection) {
      ++selection;
      window.gameViewer.setLoading(false);
    }
    localFiles.splice(index,1);
    refreshLocal(localIndex===index ? -1 : localIndex-Number(localIndex>index));
    if (replace) visitLocal(Math.min(index,localFiles.length-1));
  }
  element("local-remove").onclick = () => removeLocal(localIndex,true);
  element("local-forget-failed").onclick = () => removeLocal(failedLocal,false);
  sourceFilter.onchange = renderStructures;
  element("forget-folder").addEventListener("click", () => {
    if (!canSwitchFile()) return;
    if (pendingLocalRead?.token === selection) {
      ++selection;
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
    if (!canSwitchFile() || (window.StructureEditor?.active && !await window.StructureEditor.beforeSwitch())) return;
    const current = nextView();
    await window.gameViewer.showCage(() => current === selection);
    if (current !== selection) return;
    window.gameViewer.setLoading(false);
    cageButton.hidden = true;
    setExpanded(false);
    renderStructures();
  });
  runSearch.addEventListener("input", renderRuns);
  binderFilter.addEventListener("change", renderRuns);
  runOrder.addEventListener("change", renderRuns);
  structureSearch.addEventListener("input", renderStructures);

  // Do not replace a working archive until its rows can be identified and
  // sorted. Duplicate run IDs would also check multiple boxes in Follow mode.
  function prepareLibrary(catalog) {
    if (!Array.isArray(catalog?.runs) || !Array.isArray(catalog.structures) || !Array.isArray(catalog.diseases))
      return null;
    const byId = new Map(), counts = new Map();
    const identified = row => typeof row?.id === "string" && row.id.trim() && typeof row.name === "string";
    for (const run of catalog.runs) {
      if (!identified(run) || byId.has(run.id) || typeof run.savedAt !== "string" ||
          typeof run.disease !== "string" || typeof run.target !== "string") return null;
      byId.set(run.id, run);
    }
    for (const file of catalog.structures) {
      if (!identified(file)) return null;
      if (file.runId) counts.set(file.runId, (counts.get(file.runId) || 0) + 1);
    }
    catalog.runs.sort((a, b) => b.savedAt.localeCompare(a.savedAt));
    return {...catalog, byId, counts, orders: new Map([["newest", catalog.runs]])};
  }

  function archiveNotice(text) {
    retryArchive.hidden = !text;
    for (const id of ["pdf-archive-status", "results-archive-status", "structures-archive-status"]) {
      element(id).hidden = !text;
      if (text) feedback(id, text, true);
    }
  }

  async function loadLibrary() {
    if (deviceCopies) void refreshDeviceFiles();
    const refocus = document.activeElement === retryArchive;
    for (const control of refreshButtons) control.disabled = true;
    const { reply, signal, report } = readInventory("/api/library", loadLibrary, () => {
      archiveNotice(library ? "Refresh is taking longer than usual. The previous list is still displayed." :
        "The archive is still loading. You can wait or refresh.");
      for (const control of refreshButtons) control.disabled = false;
    });
    try {
      const catalog = await reply;
      if (signal.aborted) return;
      const unchanged = catalog?.revision && catalog.revision === library?.revision;
      const next = unchanged ? library : prepareLibrary(catalog);
      if (!next) throw Error("Invalid archive");
      archiveNotice("");
      element("pdf-count").hidden = false;
      if (unchanged) {
        // The saved-run report index and handoff review still need refreshing
        // when report contents change without changing any library entries.
        window.gameRecords.setLibrary(library.runs);
        report("ready");
        return;
      }
      library = next;
      if (archiveScope?.id) archiveScope = library.byId.get(archiveScope.id) || archiveScope;
      window.gameRecords.setLibrary(library.runs);
      const kinds = new Set(library.runs.map((run) => run.binder || "Unrecorded"));
      const previous = binderFilter.value;
      binderFilter.replaceChildren(option("", "All binder kinds"), ...[...kinds].sort().map((kind) => option(kind, kind)));
      if (kinds.has(previous)) binderFilter.value = previous;
      updateCounts();
      if (pendingLists.has("results") && !runSearch.value && !binderFilter.value) {
        window.gameRecords.setMatches(library.runs.map(run => run.id));
      } else renderRuns();
      refreshFiles();
      const example = library.structures.find(item => !item.runId && !item.disease && !item.category);
      // Parsing the example and drawing all its ribbons blocks an emulated
      // CPU for minutes. In that guest, leave the example in Structures and
      // keep the lightweight cage until the user explicitly opens a file.
      if (!selection && example && typeof window.humanCanvasViewer !== "function") {
        void showStructure(example, {background: true});
      }
      report("ready");
    } catch {
      if (signal.aborted) return;
      report("error");
      const notice = library ? "The archive could not refresh. The previous list is still displayed." :
        "The archive could not load. Refresh to try again.";
      archiveNotice(notice);
      if (!library) {
        feedback("run-status", "");
        if (!selection && !localFiles.length && !deviceFiles.length) feedback("structure-status", "");
      }
      element("pdf-count").hidden = !library;
    } finally {
      if (!signal.aborted) {
        if (!selection) window.gameViewer.setLoading(false);
        for (const control of refreshButtons) control.disabled = false;
        if (refocus && document.activeElement === document.body)
          (retryArchive.hidden ? element("generation-run") : retryArchive)?.focus({preventScroll: true});
      }
    }
  }

  window.addEventListener("structure-saved", deviceCopies ? refreshDeviceFiles : loadLibrary);
  const machineForm = element("machine-settings");
  const machineFields = machineForm.elements;
  const machineSearch = element("machine-search");
  const machineContext = element("machine-context");
  const setupHelp = machineContext.textContent;
  const hostList = element("host-list");
  let machineSection = null;
  let machineEdited = false;
  let machineQuery = null;
  let machineRequest = 0;
  let machineBrowseRequest = 0;
  let searchTimer;

  function remoteNames() {
    return machineFields.hosts.value.split(/[,\n]/).map(name => name.trim()).filter(Boolean);
  }

  function syncHostChecks() {
    const selected = new Set(remoteNames());
    for (const box of hostList.querySelectorAll("input")) box.checked = selected.has(box.value);
  }

  function selectHost(host, checked) {
    const names = remoteNames();
    if (checked && !names.includes(host)) names.push(host);
    machineFields.hosts.value = (checked ? names : names.filter(name => name !== host)).join(", ");
    machineFields.hosts.dispatchEvent(new Event("input", { bubbles: true }));
  }

  function machineValue(value) {
    // A host name or a directory can itself be a translatable caption.
    const name = node("bdi", value);
    name.translate = false;
    return name;
  }

  // Only the first page accepts destinations. The review form carries worker limits alone.
  function syncMachineSettings() {
    machineFields.hosts.required = machineFields.where.value === "remote";
    for (const name of ["local_workers", "remote_workers"]) {
      const custom = machineFields[name + "_custom"];
      custom.disabled = machineFields[name].value !== "custom";
      custom.parentElement.hidden = custom.disabled;
    }
    if (!machineSection) return;
    for (const field of machineSection.querySelectorAll('input[type="hidden"]')) {
      const control = machineFields[field.name];
      field.value = control.disabled ? "" : control.value;
    }
    const summary = [];
    const setup = machineSection.dataset.machineSettings === "setup";
    if (setup) {
      const where = machineFields.where.selectedOptions[0];
      summary.push(locale?.original(where) ?? where.text);
      if (machineFields.where.value !== "local") {
        const hosts = machineFields.hosts.value;
        summary.push(hosts ? machineValue(hosts) : "No remote machines selected", machineValue(machineFields.remote_dir.value));
      }
    }
    for (const scope of phoneCpu ? ["local"] : ["local", "remote"]) {
      if (setup && !machineFields.where.value.includes(scope)) continue;
      const limit = machineFields[scope + "_workers"].value;
      const value = limit === "custom" ? machineFields[scope + "_workers_custom"].value : limit;
      summary.push(value === "every" ? "No " + scope + " limit" :
        (scope === "local" ? "Local" : "Remote") + " limit " + (value || "unset"));
    }
    const caption = machineSection.querySelector("[data-machine-summary]");
    caption.replaceChildren(...summary.flatMap((part, i) => i ? [" · ", part] : [part]));
  }

  function checkMachineSettings(event) {
    const submitter = event.submitter;
    if (submitter?.name === "__nav" && event.currentTarget.ownerDocument.activeElement === submitter) return;
    if (!machineSection) return;
    syncMachineSettings();
    const invalid = machineForm.querySelector("input:invalid, textarea:invalid");
    if (!invalid) return;
    // Run before the panel's submit handler disables its buttons and starts polling.
    event.preventDefault();
    event.stopImmediatePropagation();
    element("workflow-machines").click();
    invalid.reportValidity();
  }

  function freshMachineSettings() {
    machineEdited = false;
    // A file picker opened for the previous draft may still be waiting.
    ++machineBrowseRequest;
    element("machine-browse").disabled = false;
    feedback("machine-browse-status", "");
  }

  // Each embedded step is a fresh document. Its shortcuts open the same tools
  // used from Home and the tab rail, without submitting or reloading the form.
  function connectWorkflowSettings(form, open, fresh = false) {
    if (fresh) {
      directories?.resetDraft();
      generationReport?.resetDraft();
      freshMachineSettings();
    }
    element("power-return").hidden = !open;
    const manageKeys = form?.querySelector("[data-open-power]");
    if (manageKeys) manageKeys.onclick = () => element("workflow-power").click();
    directories?.connect(form, open);
    generationReport?.connect(form, open);
    connectMachineSettings(form, open);
  }

  function connectMachineSettings(form, open) {
    machineSection = form?.querySelector("[data-machine-settings]");
    const locked = Boolean(form && machineSection?.dataset.machineSettings !== "setup");
    machineFields.where.disabled = locked;
    element("machine-remotes").disabled = locked;
    machineContext.textContent = locked
      ? "The first workflow page sets the machines and directory. You can adjust worker limits through review."
      : setupHelp;
    element("workflow-machines").dataset.jump = locked ? "machine-local-workers" : "machine-where";
    element("machine-return").dataset.jump = open ? "workflow-frame" : "workflow-open";
    form?.addEventListener("submit", checkMachineSettings, true);
    if (!machineSection) return;
    // Respect an existing workflow on first opening. Subsequent redraws keep the tab's draft.
    if (!machineEdited) {
      for (const field of machineSection.querySelectorAll('input[type="hidden"]')) {
        machineFields[field.name].value = field.value;
      }
      syncHostChecks();
    }
    syncMachineSettings();
    machineSection.querySelector("button").onclick = () => element("workflow-machines").click();
  }
  for (const field of machineForm.querySelectorAll("[name]")) {
    const update = () => {
      machineEdited = true;
      if (field === machineFields.hosts) syncHostChecks();
      syncMachineSettings();
    };
    field.addEventListener("input", update);
    field.addEventListener("change", update);
  }

  async function loadMachines(refresh = false) {
    clearTimeout(searchTimer);
    const query = machineSearch.value.trim();
    if (!refresh && query === machineQuery) return;
    const current = ++machineRequest;
    const control = element("refresh-machines");
    control.disabled = true;
    const {reply, signal, report} = readInventory("/api/machines" + (query ? "?q=" + encodeURIComponent(query) : ""),
      () => loadMachines(true), () => {
        control.disabled = false;
        feedback("machines-status", "The machine list is still loading. You can wait or retry.");
      });
    try {
      const machines = await reply;
      if (signal.aborted || current !== machineRequest || query !== machineSearch.value.trim()) return;
      if (typeof machines?.system!=="string" || !Array.isArray(machines.hosts) ||
          !machines.hosts.every(name=>typeof name==="string")) throw Error("The machine list could not be read.");
      // The original launcher returns every host even when given a query.
      if (query && !window.createGameWorkflow) {
        machines.hosts = machines.hosts.filter(host => fold(host).includes(fold(query)));
      }
      machineQuery = query;
      const processors = machines.processors ? ` · ${machines.processors} logical CPUs` : "";
      element("local-machine").textContent = `${machines.system}${processors}`;
      hostList.replaceChildren(...machines.hosts.map(host => {
        const item = node("li");
        const label = node("label");
        const box = node("input");
        box.type = "checkbox";
        box.value = host;
        box.onchange = () => selectHost(host, box.checked);
        label.append(box, host);
        item.append(label);
        return item;
      }));
      syncHostChecks();
      report("ready");
      feedback("machines-status", machines.hosts.length
        ? `${machines.hosts.length} SSH host${machines.hosts.length === 1 ? "" : "s"} · Check a name to add it above.`
        : query ? "No known machine matches. Clear the search to see all machines."
          : "No machines found in your ssh config or known_hosts. Type names in the box above.");
    } catch (error) {
      if (signal.aborted || current !== machineRequest || query !== machineSearch.value.trim()) return;
      report("error");
      if (machineQuery === null) element("local-machine").textContent = "System information unavailable";
      feedback("machines-status", error.message, true);
    } finally {
      if (current === machineRequest) control.disabled = false;
    }
  }

  element("refresh-machines").addEventListener("click", () => void loadMachines(true));
  machineForm.addEventListener("submit", event => event.preventDefault());
  element("machine-search-button").addEventListener("click", () => void loadMachines(true));
  machineSearch.addEventListener("keydown", event => {
    if (event.key === "Enter") {
      event.preventDefault();
      void loadMachines(true);
    }
  });
  machineSearch.addEventListener("input", () => {
    clearTimeout(searchTimer);
    searchTimer = setTimeout(() => void loadMachines(true), 160);
  });
  element("machine-browse").addEventListener("click", async event => {
    const browse = event.currentTarget;
    const current = ++machineBrowseRequest;
    browse.disabled = true;
    feedback("machine-browse-status", "Waiting for Windows File Explorer…");
    try {
      const { host } = await request("/api/machines/browse", { body: {} });
      if (current !== machineBrowseRequest) return;
      if (element("machine-remotes").disabled) {
        feedback("machine-browse-status", "The workflow has already accepted its machines.");
      } else if (host) {
        selectHost(host, true);
        feedback("machine-browse-status", host + " is in the remote machines list.");
      } else {
        feedback("machine-browse-status", "No remote machine was selected.");
      }
    } catch (error) {
      if (current === machineBrowseRequest) feedback("machine-browse-status", error.message, true);
    } finally {
      if (current === machineBrowseRequest) browse.disabled = false;
    }
  });

  function showSelectedRun() {
    const id = window.gameRecords.selectedId();
    const run = library?.byId.get(id);
    if (run) clearRunError("run");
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
    showCount();
  }

  function applyPlan(plan) {
    for (const group of ["screen", "refold", "validation"]) {
      const rows = plan[group === "screen" ? "screens" : group === "refold" ? "refolds" : "validation"] || [];
      const byId = new Map(rows.map((item) => [item.id, item]));
      for (const box of boxes(group)) {
        const item = byId.get(box.dataset.method);
        box.disabled = !item || item.installed === false;
        box.dataset.recommended = item?.recommended ? "1" : "";
        box.title = item?.reason || "";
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

  const runPanel = element("home-start");
  const runOptions = element("start-options");
  const countInput = element("generations-per-structure");
  const runButton = element("run-selected");
  const runStatus = element("start-status");
  const runDetails = element("start-replies");
  const runIndicator = element("start-indicator");
  let lastReceipt = {text: "", issue: false}, invalidChoice;
  const original = label => window.gameLocale?.original(label) ?? label.textContent;
  const checkedActions = () => [...runOptions.querySelectorAll("input[data-kind]:checked:not(:disabled)")];

  function showCount() {
    const count = checkedActions().length;
    if (count) clearRunError("action");
    element("start-count").textContent = count === 1 ? "1 action selected" : count + " actions selected";
  }

  function clearCountError() {
    if (!countInput.hasAttribute("aria-invalid")) return;
    countInput.removeAttribute("aria-invalid");
    feedback("generations-error", "");
  }
  countInput.addEventListener("input", clearCountError);
  runOptions.addEventListener("change", () => {
    if (!element("start-proteina").checked) clearCountError();
    showCount();
  });

  function displayStatus(text, issue) {
    feedback("start-status", text, issue);
    runIndicator.hidden = !text;
    runIndicator.dataset.error = String(issue);
    runIndicator.dataset.state = !issue && text.startsWith("Running ") ? "running" : "";
    runIndicator.textContent = issue ? "Check status" : text;
  }

  function runMessage(text, issue = false) {
    invalidChoice = "";
    lastReceipt = {text, issue};
    displayStatus(text, issue);
  }

  function clearRunError(field) {
    if (invalidChoice !== field) return;
    invalidChoice = "";
    displayStatus(lastReceipt.text, lastReceipt.issue);
  }

  function revealStatus() {
    // Let the language observer finish before measuring a wrapped line.
    queueMicrotask(() => {
      if (runPanel.open && !runPanel.closest("[inert]")) runStatus.scrollIntoView({block: "nearest"});
    });
  }

  function runError(field, message) {
    invalidChoice = field;
    displayStatus(message, true);
    revealStatus();
  }

  // Capture every field before the first await. The archive and shared
  // settings can change in another tab while a reply is outstanding.
  function captureAction(box, runId, generations, checkpoint) {
    const body = { kind: box.dataset.kind, runId };
    if (box.dataset.method) body.method = box.dataset.method;
    if (body.kind === "proteina" || body.kind === "design") body.checkpoint = checkpoint;
    if (body.kind === "proteina") body.generations = generations;
    const line = node("li");
    const name = node("strong", original(box.labels[0].querySelector("span")));
    const state = node("span", "Not sent");
    line.append(name, state);
    return {body, line, state};
  }

  function recordReply(item, outcome, text, detail = "") {
    item.line.dataset.outcome = outcome;
    item.state.textContent = text;
    const note = item.line.querySelector("p");
    if (detail && detail !== text) {
      if (note) note.textContent = detail;
      else item.line.append(node("p", detail));
    } else if (note) note.remove();
  }

  function failedLabel(sentence) {
    if (sentence.startsWith("That did not start.")) return "That did not start.";
    if (sentence.startsWith("The run stopped before it finished.")) return "The run stopped before it finished.";
    return "Check status";
  }

  function summarize(actions) {
    const total = actions.length;
    const unsent = actions.filter(item => !item.line.dataset.outcome).length;
    if (unsent || actions.some(item => item.line.dataset.outcome === "issue")) {
      if (unsent) runMessage(`Stopped at request ${total - unsent} of ${total}. Unsent · ${unsent}.`, true);
      else {
        const at = Math.max(0, actions.findIndex(item => item.line.dataset.outcome === "issue"));
        runMessage(`Check request ${at + 1} of ${total}.`, true);
      }
      return;
    }
    const running = actions.findIndex(item => item.line.dataset.outcome === "running");
    if (running >= 0) {
      runMessage(`Running ${running + 1} of ${total}…`);
      return;
    }
    if (actions.some(item => item.line.dataset.outcome === "paused")) {
      runMessage("Tracking paused");
      return;
    }
    if (actions.every(item => item.line.dataset.outcome === "reply")) {
      const allFinished = actions.every(item => item.settled === "finished");
      runMessage(allFinished && total === 1 ? "Finished." :
        total === 1 ? "Reply received" : `Replies received · ${total} of ${total}`);
    }
  }

  const stopWaiting = element("start-stop");
  const waitNote = element("start-wait");
  const checkAgainButton = element("start-check");
  const activeButton = element("start-active");
  const cancelDialog = element("start-confirm");
  const receipts = window.gameJobReceipts;
  let starting, confirming, cancelling;
  let currentActions = [];

  function syncJobControls() {
    const busy = Boolean(starting || cancelling);
    runOptions.disabled = runButton.disabled = busy;
    if (busy) runButton.setAttribute("aria-busy", "true");
    else runButton.removeAttribute("aria-busy");
    stopWaiting.hidden = waitNote.hidden = !starting;
    const jobs = new Set(currentActions.map(item => item.job).filter(Boolean));
    checkAgainButton.hidden = busy || !jobs.size;
    activeButton.hidden = busy || !receipts.read().some(entry => !jobs.has(entry.token));
    for (const [index,item] of currentActions.entries()) {
      if (!item.cancel) continue;
      item.cancel.disabled = Boolean(cancelling);
      // Use the translated button, visible row number and job name together.
      // Two jobs may share both a name and a start time.
      const key = "start-cancel-" + (index + 1);
      if (item.cancel.id === key) continue;
      item.cancel.id = key;
      item.number.id = key + "-number";
      const name = item.line.querySelector("strong"), time = item.line.querySelector("time");
      name.id = key + "-name";
      item.cancel.setAttribute("aria-labelledby", [key, item.number.id, name.id].join(" "));
      if (time) {
        time.id = key + "-time";
        item.cancel.setAttribute("aria-describedby", time.id);
      }
    }
    const warning = element("start-storage");
    const limited = currentActions.filter(item => item.job && item.storage && item.storage !== "localStorage");
    warning.hidden = !limited.length;
    warning.textContent = limited.some(item => item.storage === "memory")
      ? "Storage unavailable. Keep this page open to track the job."
      : limited.length ? "Tracking is saved only in this tab." : "";
  }

  function updateJobTime(time) {
    time.textContent = new Date(time.dateTime).toLocaleString(document.documentElement.lang, {
      month: "short", day: "numeric", hour: "2-digit", minute: "2-digit", second: "2-digit",
    });
  }

  function describeJob(item) {
    const ordinal = currentActions.indexOf(item) + 1;
    element("start-confirm-name").textContent = [ordinal, item.line.querySelector("strong").textContent,
      item.line.querySelector("time")?.textContent].filter(Boolean).join(" · ");
  }

  window.addEventListener("game-language-change", () => {
    element("start-log").querySelectorAll("time").forEach(updateJobTime);
    if (confirming && cancelDialog.open) describeJob(confirming);
  });

  function attachJob(item, entry) {
    item.job = entry.token;
    item.storage = entry.storage;
    item.line.dataset.job = item.job;
    if (entry.started) {
      const time = node("time", "");
      time.dateTime = new Date(entry.started).toISOString();
      updateJobTime(time);
      item.line.append(time);
    }
    item.cancel = button("Cancel job", () => {
      if (cancelling || !item.job || !currentActions.includes(item)) return;
      confirming = item;
      describeJob(item);
      cancelDialog.showModal();
    }, "action remove start-cancel");
    item.cancel.setAttribute("aria-haspopup", "dialog");
    item.cancel.setAttribute("aria-controls", "start-confirm");
    item.line.append(item.cancel);
  }

  function forgetJob(item) {
    const pending = confirming === item && cancelDialog.open;
    const refocus = pending || document.activeElement === item.cancel;
    if (pending) cancelDialog.close();
    receipts.remove(item.job);
    item.job = "";
    delete item.line.dataset.job;
    item.cancel?.remove();
    item.cancel = null;
    if (refocus && runPanel.open) runStatus.focus({preventScroll:true});
  }

  function applyStatus(item, status, error) {
    const sentence = typeof status?.sentence === "string" ? status.sentence.trim() : "";
    if (status?.state === "finished") {
      item.settled = "finished";
      forgetJob(item);
      recordReply(item, "reply", "Finished.", sentence);
    } else if (status?.state === "failed") {
      forgetJob(item);
      recordReply(item, "issue", failedLabel(sentence || "The run stopped before it finished."), sentence);
    } else if (error?.status === 404) {
      forgetJob(item);
      recordReply(item, "issue", "Outcome unknown",
        "That start is no longer on this page. Check the results before trying again.");
    } else {
      recordReply(item, "issue", "Outcome unknown", "No confirmation. Check the results before trying again.");
    }
  }

  function pause(signal, ms) {
    return new Promise(resolve => {
      const timer = setTimeout(done, ms);
      function done() {
        clearTimeout(timer);
        signal.removeEventListener("abort", done);
        resolve();
      }
      signal.addEventListener("abort", done, {once: true});
    });
  }

  async function pollJob(item, signal) {
    if (signal.aborted || cancelling === item || !item.job || item.line.dataset.outcome !== "running") return;
    const token = item.job;
    const revision = item.revision;
    const read = item.statusRead = new AbortController();
    let status, error;
    try {
      status = await boundedRequest("/api/start-status?job=" + encodeURIComponent(token), undefined, signal, read);
    } catch (problem) { error = problem; }
    finally { if (item.statusRead === read) item.statusRead = undefined; }
    // A later explicit cancellation owns this row even if an old GET completes.
    if (signal.aborted || item.job !== token || revision !== item.revision || status?.state === "running") return;
    applyStatus(item, status, error);
  }

  async function watchRunning(actions, signal) {
    const running = () => actions.filter(item => item.job && item.line.dataset.outcome === "running");
    while (!signal.aborted && running().length) {
      const pending = running();
      for (let i = 0; i < pending.length && !signal.aborted; i += 4) {
        await Promise.all(pending.slice(i, i + 4).map(item => pollJob(item, signal)));
      }
      if (!signal.aborted && running().length) {
        summarize(actions);
        await pause(signal, 250);
      }
    }
    if (signal.aborted) {
      for (const item of running()) recordReply(item, "paused", "Tracking paused", "Check again to resume tracking.");
    }
    summarize(actions);
    runDetails.open = true;
  }

  function beginTracking(actions) {
    currentActions = actions;
    actions.forEach((item,index) => {
      if (!item.number) {
        item.number = node("b", "");
        item.line.prepend(item.number);
      }
      item.number.textContent = String(index + 1).padStart(2, "0");
    });
    starting = new AbortController();
    runDetails.hidden = false;
    syncJobControls();
    return starting.signal;
  }

  function endTracking() {
    starting = undefined;
    syncJobControls();
    showCount();
  }

  function resumeStoredJobs(explicit = false) {
    if (starting || cancelling || (!explicit && currentActions.length)) return;
    const entries = receipts.read();
    // Keep any visible paused job even when another window has already
    // removed its receipt. A final read can still tell us what happened.
    const actions = currentActions.filter(item => item.job);
    const visible = new Set(actions.map(item => item.job));
    for (const entry of entries) {
      if (visible.has(entry.token)) continue;
      const item = {line: node("li"), state: node("span")};
      item.line.append(node("strong", entry.label), item.state);
      attachJob(item, entry);
      actions.push(item);
    }
    if (!actions.length) return syncJobControls();
    element("start-subject").textContent = "Active jobs";
    element("start-log").replaceChildren(...actions.map(item => item.line));
    void watchStoredJobs(actions, explicit);
  }

  async function watchStoredJobs(actions, refocus) {
    if (starting || cancelling || !actions.some(item => item.job)) return;
    const signal = beginTracking(actions);
    for (const item of actions) {
      if (item.job) recordReply(item, "running", "Started.");
    }
    runDetails.open = true;
    if (refocus) stopWaiting.focus({preventScroll: true});
    try {
      summarize(actions);
      await watchRunning(actions, signal);
    } finally {
      const onStop = document.activeElement === stopWaiting;
      endTracking();
      if (onStop) runStatus.focus({preventScroll: true});
    }
  }

  window.addEventListener("storage", event => {
    if (receipts.matches(event.key)) syncJobControls();
  });
  activeButton.addEventListener("click", () => resumeStoredJobs(true));
  checkAgainButton.addEventListener("click", () => void watchStoredJobs(currentActions, true));
  stopWaiting.addEventListener("click", () => starting?.abort());
  element("start-keep").addEventListener("click", () => cancelDialog.close());
  cancelDialog.addEventListener("close", () => { if (!cancelDialog.open) confirming = undefined; });
  element("start-cancel").addEventListener("click", async () => {
    const item = confirming;
    if (!cancelDialog.open || cancelling || !item?.job || !currentActions.includes(item)) return;
    cancelling = item;
    item.revision = (item.revision || 0) + 1;
    // A slow GET for this row must not hold up tracking the other jobs.
    item.statusRead?.abort();
    cancelDialog.close();
    syncJobControls();
    recordReply(item, "pending", "Requesting cancellation…");
    runStatus.focus({preventScroll: true});
    let status, error;
    try {
      status = await boundedRequest("/api/start-cancel", {job: item.job});
    } catch (problem) { error = problem; }
    if (status?.state === "running" || (error && error.status !== 404)) {
      recordReply(item, "issue", "Cancellation unconfirmed", "Check again to resume tracking.");
    } else {
      applyStatus(item, status, error);
    }
    cancelling = undefined;
    syncJobControls();
    summarize(currentActions);
  });
  async function runSelected() {
    if (starting || cancelling) return;
    const chosen = checkedActions();
    if (!chosen.length) {
      return runError("action", "Select an action.");
    }
    const runId = window.gameRecords.selectedId();
    if (!runId) return runError("run", "Select a saved run in Generation Results.");
    const generations = generationCount();
    if (chosen.some(box => box.dataset.kind === "proteina") && generations === null) {
      countInput.closest("details").open = true;
      countInput.setAttribute("aria-invalid", "true");
      feedback("generations-error", "Generations per structure must be a positive whole number.", true);
      countInput.focus({preventScroll: true});
      element("generations-field").scrollIntoView({block: "center"});
      return;
    }
    clearCountError();
    const checkpoint = element("checkpoint-choice").value;
    const actions = chosen.map(box => captureAction(box, runId, generations, checkpoint));
    const total = actions.length;
    const log = element("start-log");
    element("start-subject").textContent = original(element("start-run"));
    log.replaceChildren(...actions.map(item => item.line));
    runDetails.open = false;
    const refocus = document.activeElement === runButton;
    const signal = beginTracking(actions);
    try {
      for (const item of actions) {
        recordReply(item, "pending", "Waiting for a reply…");
        const sent = actions.filter(row => row.line.dataset.outcome && row.line.dataset.outcome !== "pending").length;
        runMessage(`Sending request ${sent + 1} of ${total}…`);
        let answer;
        try {
          answer = await request("/api/start", {body: item.body, signal});
          signal.throwIfAborted();
        } catch (error) {
          if (signal.aborted) {
            recordReply(item, "issue", "Outcome unknown",
              "You stopped waiting. This request may still finish. Check the results before trying again.");
            break;
          }
          const rejected = error.status >= 400 && error.status < 500;
          recordReply(item, "issue", rejected ? "Request error" : "Outcome unknown",
            rejected ? error.message : "No confirmation. Check the results before trying again.");
          break;
        }
        const sentence = typeof answer?.sentence === "string" ? answer.sentence.trim() : "";
        const state = answer?.state;
        if (state === "failed") {
          recordReply(item, "issue", failedLabel(sentence || "That did not start."), sentence);
          break;
        }
        if (state === "finished" && sentence) {
          item.settled = "finished";
          recordReply(item, "reply", "Finished.", sentence);
          continue;
        }
        if (state === "running") {
          if (receipts.valid(answer.job)) {
            const entry = {token: answer.job, label: original(item.line.querySelector("strong")), started: Date.now()};
            attachJob(item, {...entry, storage:receipts.save(entry)});
            recordReply(item, "running", "Started.", sentence);
            runDetails.open = true;
            syncJobControls();
            continue;
          }
          recordReply(item, "issue", "Outcome unknown", "No confirmation. Check the results before trying again.");
          break;
        }
        // An empty 2xx response cannot establish that the action started.
        if (!sentence) {
          recordReply(item, "issue", "Outcome unknown", "No confirmation. Check the results before trying again.");
          break;
        }
        recordReply(item, "reply", "Reply received", sentence);
      }
      if (!signal.aborted) summarize(actions);
      await watchRunning(actions, signal);
      // Scroll inside the receipt only. Keep the affected row readable
      // even when a long batch ends below the first screen.
      const issue = log.querySelector('[data-outcome="issue"]');
      log.scrollTop = issue ? log.scrollTop + issue.getBoundingClientRect().top - log.getBoundingClientRect().top : 0;
    } finally {
      const onStop = document.activeElement === stopWaiting;
      endTracking();
      // Do not reclaim focus or drag the workspace back if the user left.
      if (onStop || (refocus && document.activeElement === document.body && runPanel.open && isVisibleAction())) {
        (onStop ? runStatus : runButton).focus({preventScroll: true});
      }
      if (runPanel.open && (isVisibleAction() || onStop)) revealStatus();
    }
  }

  function isVisibleAction(control = runButton) {
    const rect = control.getBoundingClientRect();
    const bounds = panelScroll.getBoundingClientRect();
    return rect.width > 0 && rect.top < bounds.bottom && rect.bottom > bounds.top;
  }

  const retryControls = element("retry-controls");
  retryControls.onclick = () => void loadStarts();
  async function loadStarts() {
    const refocus = document.activeElement === retryControls;
    retryControls.disabled = true;
    feedback("run-availability-message", "Checking available controls…");
    const { reply, signal, report } = readInventory("/api/starts", loadStarts, () => {
      feedback("run-availability-message", "Controls are still loading. You can wait or retry.");
      retryControls.hidden = retryControls.disabled = false;
    });
    try {
      const data = await reply;
      if (signal.aborted) return;
      element("start-proteina-label").textContent = data.proteina.label;
      showCheckpoints(data.checkpoints);
      for (const [kind, entries] of Object.entries({
        design: data.designs, screen: data.screens, refold: data.refolds, results: data.results, validation: data.validation,
      })) {
        element("start-" + kind + "-list").replaceChildren(...entries.map(item => startChoice(kind, item)));
        const count = element("start-" + kind + "-count");
        if (count) {
          count.textContent = String(entries.length);
          count.closest("details").hidden = !entries.length;
        }
      }
      usePlan(latestPlan && plannedRun === window.gameRecords.selectedId() ? latestPlan : {});
      element("run-availability").hidden = true;
      element("home-start").hidden = false;
      retryControls.hidden = true;
      report("ready");
      if (refocus && (document.activeElement === document.body || document.activeElement === retryControls))
        element("home-start-title").focus({preventScroll: true});
      resumeStoredJobs();
    } catch (error) {
      if (signal.aborted) return;
      const unsupported = [404, 405, 501].includes(error.status);
      report(unsupported ? "unsupported" : "error");
      retryControls.hidden = unsupported;
      retryControls.disabled = false;
      feedback("run-availability-message", unsupported
        ? "Run controls are unavailable on this server."
        : "Run controls couldn’t load. Check the local connection or open a saved report.", !unsupported);
      if (refocus && !unsupported && document.activeElement === document.body) retryControls.focus({preventScroll: true});
    }
  }

  for (const control of refreshButtons) control.addEventListener("click", loadLibrary);
  element("run-selected").addEventListener("click", () => void runSelected());
  element("screens-all").addEventListener("click", () => setChecks("screen", "all"));
  element("screens-recommended").addEventListener("click", () => setChecks("screen", "recommended"));
  element("screens-none").addEventListener("click", () => setChecks("screen", "none"));
  window.addEventListener("game-run", () => {
    showSelectedRun();
    void loadPlan();
  });

  let plannedRun = "";
  let planRequest;
  let latestPlan = null;
  function usePlan(plan) {
    applyPlan(plan);
    setChecks("screen", "recommended");
    setChecks("validation", "recommended");
  }
  async function loadPlan() {
    const runId = window.gameRecords.selectedId();
    if (planRequest?.runId === runId) return;
    planRequest?.controller.abort();
    planRequest = undefined;
    if (runId === plannedRun) return;
    plannedRun = "";
    latestPlan = null;
    // Never carry plan-dependent checks to another record while its plan
    // is loading or unavailable. Leave the prior request details intact.
    applyPlan({});
    showCount();
    feedback("start-plan-status", "");
    if (!runId) return;
    const controller = new AbortController();
    planRequest = { runId, controller };
    try {
      const plan = await request("/api/plan?runId=" + encodeURIComponent(runId), { signal: controller.signal });
      if (controller.signal.aborted || runId !== window.gameRecords.selectedId()) return;
      plannedRun = runId;
      latestPlan = plan;
      usePlan(plan);
    } catch (error) {
      if (!controller.signal.aborted) feedback("start-plan-status", error.message || "The run plan could not be read.", true);
    } finally {
      if (planRequest?.controller === controller) planRequest = undefined;
    }
  }
  renderOptions();
  restoreTab();
  // Never animate the temporary Home layout into a restored tab.
  requestAnimationFrame(() => requestAnimationFrame(() => delete workspace.dataset.starting));
  void loadSettings();
  void loadLibrary();
  void loadStarts();
})();

function distinctModelOptions(rows) {
  return Array.isArray(rows) && rows.every(item => typeof item?.id === "string" && item.id.trim() &&
    typeof item.label === "string" && item.label.trim()) && new Set(rows.map(item => item.id)).size === rows.length;
}

function setupAI(request, feedback, newUuid) {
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
  let saved = readSavedMessages() ?? [];
  let providerRequest;
  let loadingPresets = false;
  let sending = false;
  let saving = false;

  function readSavedMessages() {
    try {
      const data = JSON.parse(localStorage.getItem(savedKey) ?? "[]");
      if (Array.isArray(data) && data.every(item => item && typeof item.id === "string" && item.id &&
          typeof item.label === "string" && typeof item.message === "string" && typeof item.preset === "string") &&
          new Set(data.map(item => item.id)).size === data.length) return data;
    } catch { /* Saved messages are optional when browser storage is blocked. */ }
    // Never treat blocked or unreadable storage as an empty list when writing.
    return null;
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

  function refreshMessages(latest, selected = selectedSavedMessage()) {
    if (!latest) {
      feedback("ai-saved-status", "Could not read saved messages. Your draft is still here.", true);
      return false;
    }
    saved = latest;
    const current = selected && latest.find(item => item.id === selected.id);
    if (selected && (!current || current.label !== selected.label ||
        current.message !== selected.message || current.preset !== selected.preset)) {
      renderMessageChoices(selected.preset ? "preset:" + selected.preset : "");
      feedback("ai-saved-status", "The saved message changed in another tab. Your draft is still here. Select the message again or save under a different name.", true);
      return false;
    }
    renderMessageChoices();
    return true;
  }

  // Storage events can arrive after a click, or while a save is awaiting redaction.
  // Compare inside the lock so two app windows cannot write stale copies of the list.
  function editMessages(selected, edit) {
    const update = () => {
      const latest = readSavedMessages();
      if (!refreshMessages(latest, selected)) return false;
      const next = edit(latest);
      if (!next) return false;
      localStorage.setItem(savedKey, JSON.stringify(next));
      saved = next;
      return true;
    };
    return navigator.locks ? navigator.locks.request(savedKey, update) : update();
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
    provider.disabled = Boolean(providerRequest) || locked || providers.size === 0;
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
      if (typeof clean?.label !== "string" || !clean.label.trim() ||
          typeof clean.message !== "string" || !clean.message.trim()) throw Error("Missing saved message");
      let entry;
      stored = await editMessages(selected, latest => {
        const sameName = latest.find(item => item.label.toLowerCase() === clean.label.toLowerCase());
        if (sameName && sameName.id !== selected?.id) {
          feedback("ai-saved-status", "That name is already used. Choose a different name.", true);
          return;
        }
        entry = { id: sameName?.id || newUuid(), label: clean.label, message: clean.message, preset };
        return sameName ? latest.map(item => item.id === entry.id ? entry : item) : [...latest, entry];
      });
      if (!stored) return;
      message.value = entry.message;
      renderMessageChoices("saved:" + entry.id);
      showSaveFields(false);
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
  ui("delete-message").onclick = async () => {
    const selected = selectedSavedMessage();
    if (!selected || sending || saving) return;
    saving = true;
    syncSend();
    let deleted = false;
    try {
      deleted = await editMessages(selected, latest => latest.filter(item => item.id !== selected.id));
      if (!deleted) return;
      renderMessageChoices(selected.preset ? "preset:" + selected.preset : "");
      showSaveFields(false);
      feedback("ai-saved-status", "Saved message deleted. The draft is still in the composer.");
    } catch {
      feedback("ai-saved-status", "Could not delete the saved message.", true);
    } finally {
      saving = false;
      syncSend();
      if (deleted) choice.focus({preventScroll: true});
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
    refreshMessages(readSavedMessages());
    syncSend();
  });
  renderMessageChoices();
  syncSend();

  async function loadProviders() {
    // A settings change supersedes any list still in flight.
    providerRequest?.abort();
    const controller = providerRequest = new AbortController();
    syncSend();
    feedback("ai-providers-status", "Checking configured providers...");
    try {
      const data = await request("/api/ai/providers", {signal: controller.signal});
      if (controller !== providerRequest) return;
      if (!distinctModelOptions(data?.providers) || data.providers.some(item => typeof item.model !== "string" || !item.model.trim()))
        throw Error("Incomplete model settings. Try again.");
      const selected = provider.value;
      providers = new Map(data.providers.map(item => [item.id, item]));
      provider.replaceChildren(new Option("Choose a provider", ""), ...data.providers.map(
        item => new Option(item.label + " (" + item.model + ")", item.id)
      ));
      provider.value = providers.has(selected) ? selected : "";
      ui("keys").hidden = providers.size > 0;
      feedback("ai-providers-status", providers.size ? "" : "Add a provider key to send a message.");
    } catch {
      if (controller !== providerRequest) return;
      providers = new Map();
      provider.replaceChildren(new Option("Choose a provider", ""));
      ui("keys").hidden = false;
      feedback("ai-providers-status", "Could not load AI providers. Reopen this panel to retry.", true);
    } finally {
      if (controller === providerRequest) {
        providerRequest = undefined;
        syncSend();
      }
    }
  }

  window.addEventListener("game-providers-changed", () => {
    if (!panel.hidden) void loadProviders();
  });
  provider.addEventListener("change", syncSend);
  message.addEventListener("input", syncSend);
  ui("form").addEventListener("submit", async event => {
    event.preventDefault();
    if (send.disabled) return;
    const body = draft();
    const selected = providers.get(body.provider);
    sending = true;
    syncSend();
    const previous = ui("previous"), response = ui("answer");
    if (!response.hidden) {
      previous.open = false;
      previous.hidden = false;
      previous.append(response);
    }
    feedback("ai-status", "Waiting for " + selected.label + "...");
    try {
      const answer = await request("/api/ai/message", { body });
      if (typeof answer?.reply !== "string" || !answer.reply.trim()) throw Error("The message could not be sent.");
      ui("reply-heading").textContent = selected.label + " (" + answer.model + ")";
      ui("reply").textContent = answer.reply;
      previous.hidden = true;
      previous.after(response);
      response.hidden = false;
      feedback("ai-status", "Reply received.");
    } catch (error) {
      feedback("ai-status", error.message || "The message could not be sent.", true);
      if (error.status === 409) void loadProviders();
    } finally {
      sending = false;
      syncSend();
    }
  });

  // The workflow question and the ordinary single-provider draft stay separate.
  const views = ui("views"), longevity = ui("longevity");
  function showLongevity(show) {
    longevity.hidden = !show;
    ui("composer").hidden = show;
    ui("show-message").setAttribute("aria-pressed", String(!show));
    ui("show-longevity").setAttribute("aria-pressed", String(show));
    if (!panel.hidden) {
      if (show) {
        longevity.scrollTop = 0;
        longevity.querySelector("input:enabled, textarea")?.focus({preventScroll: true});
      } else {
        message.focus({preventScroll: true});
        void loadProviders();
        void loadPresets();
      }
    }
  }

  function setOpen(open, workflow = false) {
    panel.hidden = !open;
    toggle.setAttribute("aria-expanded", String(open));
    if (open) {
      showLongevity(!views.hidden && (workflow || !!document.querySelector(
        "#workspace-panel :is(#longevity, #power):not([hidden])"
      )));
    } else {
      toggle.focus({preventScroll: true});
    }
  }

  ui("show-message").onclick = () => showLongevity(false);
  ui("show-longevity").onclick = () => showLongevity(true);
  ui("power").onclick = () => setOpen(false);
  document.getElementById("power-ai-search").onclick = () => setOpen(true, true);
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
  return {
    openLongevity: () => setOpen(true, true),
    enableLongevity(available) {
      if (available === !views.hidden) return;
      views.hidden = !available;
      ui("heading").textContent = available ? "AI search" : "Send a message";
      if (!available && !longevity.hidden) {
        if (!panel.hidden) setOpen(false);
        showLongevity(false);
      }
    },
  };
}

// Machines keeps metadata only. The MP4 browser retains eligible files for
// explicit selection, and the recorder reads them only when export starts.
setupFolderExplorer("machine");
function setupFolderExplorer(prefix, accept, addFiles) {
  const el = id => document.getElementById(prefix + "-" + id);
  const fold = window.gameLocale?.fold ?? (text => text.toLowerCase());
  const picker = el("folder");
  const search = el("file-search");
  const list = el("files");
  const selected = new Set();
  const comparePaths = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" }).compare;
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
    if (addFiles) el("add").disabled = !selected.size;
    el("select-matching").disabled = matches.every(file => selected.has(file));
    el("selected").querySelector("summary").textContent = selected.size + (selected.size === 1 ? " file selected" : " files selected");
    el("selection").toggleAttribute("data-ui-notice", !selected.size);
    el("selection").textContent = el("selected").open
      ? Array.from(selected, file => file.path).join("\n") || "Select files to see their paths here."
      : "";
  }

  function showMore() {
    const page = document.createDocumentFragment();
    for (const entry of rows.slice(shown, shown + 100)) {
      const file = typeof entry === "string" ? null : entry;
      const name = file ? file.path.slice(folder.length) : entry;
      const row = document.createElement(file ? "label" : "button");
      const text = document.createElement("bdi");
      text.translate = false;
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
    const query = fold(search.value.trim());
    const folders = new Set();
    matches = [];
    for (const file of files) {
      if (!file.path.startsWith(folder)) continue;
      const slash = query ? -1 : file.path.indexOf("/", folder.length);
      if (slash >= 0) folders.add(file.path.slice(folder.length, slash));
      else if (!query || (file.key ??= fold(file.name)).includes(query)) matches.push(file);
    }
    // Reuse the selected file objects. Only the displayed page needs labels.
    rows = folders.size ? [...folders, ...matches] : matches;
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
    const chosen = Array.from(picker.files);
    files = (accept ? chosen.filter(accept) : chosen).map(file => ({
      name: file.name, path: file.webkitRelativePath || file.name, size: file.size,
      source: addFiles ? file : undefined,
    }));
    const path = chosen[0].webkitRelativePath || chosen[0].name;
    picker.value = "";
    files.sort((a, b) => comparePaths(a.path, b.path));
    root = path.slice(0, path.indexOf("/") + 1);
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
  if (addFiles) el("add").onclick = () => {
    addFiles(Array.from(selected, entry => entry.source));
    el("clear-selection").click();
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
}
