(() => {
  const workspace = document.getElementById("workspace");
  const railToggle = document.getElementById("rail-toggle");
  const compactRail = matchMedia("(max-width: 1100px)");
  const panels = document.getElementById("section-panel");
  const panelTitle = document.getElementById("panel-title");
  const panelIcon = document.getElementById("panel-icon");
  const panelScroll = document.getElementById("panel-scroll");
  const tabList = document.getElementById("section-tabs");
  const tabs = Array.from(tabList.querySelectorAll('[role="tab"]'));
  let activeTab = tabs[0];

  function setRail(expanded) {
    const action = expanded ? "Collapse navigation" : "Expand navigation";
    workspace.dataset.nav = expanded ? "full" : "compact";
    railToggle.setAttribute("aria-expanded", String(expanded));
    railToggle.setAttribute("aria-label", action);
    railToggle.title = action;
  }

  function openPanel(tab) {
    activeTab.setAttribute("aria-selected", "false");
    activeTab.tabIndex = -1;
    document.getElementById(activeTab.getAttribute("aria-controls")).hidden = true;

    activeTab = tab;
    activeTab.setAttribute("aria-selected", "true");
    activeTab.tabIndex = 0;
    document.getElementById(tab.getAttribute("aria-controls")).hidden = false;
    panelTitle.textContent = tab.dataset.title;
    window.previewArt.drawIcon(panelIcon, tab.dataset.iconName);
    workspace.dataset.panel = "open";
    panels.inert = false;
    panelScroll.scrollTop = 0;
  }

  function closePanel() {
    activeTab.focus();
    activeTab.setAttribute("aria-selected", "false");
    workspace.dataset.panel = "closed";
    panels.inert = true;
  }

  setRail(!compactRail.matches);
  compactRail.addEventListener("change", (event) => setRail(!event.matches));
  railToggle.addEventListener("click", () => setRail(workspace.dataset.nav === "compact"));
  document.getElementById("close-panel").addEventListener("click", closePanel);
  for (const tab of tabs) {
    tab.addEventListener("click", () => {
      openPanel(tab);
      if (compactRail.matches) setRail(false);
    });
  }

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

  document.addEventListener("keydown", (event) => {
    if (event.key === "Escape" && workspace.dataset.panel === "open") {
      event.preventDefault();
      closePanel();
    }
  });

  const sampleSearch = document.getElementById("sample-search");
  const sampleFile = document.getElementById("sample-file");
  const sampleStatus = document.getElementById("sample-status");
  const sampleOptions = Array.from(sampleFile.options);

  function describeSample() {
    sampleStatus.textContent = sampleFile.value ? `Selected sample: ${sampleFile.value}` : "No matching sample files.";
  }

  function normalizeSearch(value) {
    return value.trim().toLowerCase().replace(/[-_\s]+/g, " ");
  }

  sampleSearch.addEventListener("input", () => {
    const query = normalizeSearch(sampleSearch.value);
    const previous = sampleFile.value;
    const matches = sampleOptions.filter((option) => normalizeSearch(option.value).includes(query));
    sampleFile.replaceChildren(...matches);
    sampleFile.disabled = matches.length === 0;
    if (matches.some((option) => option.value === previous)) sampleFile.value = previous;
    describeSample();
  });
  sampleFile.addEventListener("change", describeSample);

  const fileButtons = document.querySelectorAll("#file-tree button[data-file]");
  const fileStatus = document.getElementById("file-status");
  for (const button of fileButtons) {
    button.addEventListener("click", () => {
      for (const option of fileButtons) option.setAttribute("aria-pressed", String(option === button));
      fileStatus.textContent = `Selected file: ${button.dataset.file}`;
    });
  }
})();
