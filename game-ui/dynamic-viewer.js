// Tab 05 hosts playback and the two existing result panels. Keep the workflow
// document intact so returning to a panel preserves the current form and run.
window.createDynamicViewer = ({ element, navigate, switchView }) => {
  const frame = element("workflow-frame");
  const steps = element("workflow-steps");
  const slot = element("dynamic-live");
  const motion = element("dynamic-motion");
  const results = element("dynamic-results");
  const archive = element("saved-dynamics");
  const browser = archive.querySelector("[data-records]");
  const tools = element("workflow-dynamics");
  const panels = [
    { id: "human", label: "HUMAN", title: "HUMAN Protocol", button: element("dynamic-human") },
    { id: "dynamics", label: "RBase", title: "RBase · Conformational dynamics", button: element("dynamic-rbase") },
  ];
  const playback = element("dynamic-playback");
  const canMove = typeof slot.moveBefore === "function";
  let form;
  let selected = null;
  let active = false;
  let mounted = null;
  let original = null;
  let owner = "Disease";
  let workflowScroll = 0;
  const scroll = new Map();

  for (const button of [playback, ...panels.map(panel => panel.button)]) {
    button.onclick = () => switchView("dynamics", button.id);
  }

  function bind(next) {
    form = next;
    original = null;
    scroll.clear();
    workflowScroll = 0;
    mounted = null;
    const group = form?.querySelector("#original-structure-folding");
    for (const panel of panels) {
      panel.radio = group?.querySelector("#results-tab-" + panel.id);
      panel.content = group?.querySelector(".results-panel-" + panel.id);
      panel.available = Boolean(panel.radio && panel.content);
    }
    tools.hidden = !panels.some(panel => panel.available);
    if (tools.hidden || !canMove) return;
    archive.open = false;
    form.addEventListener("change", event => {
      if (event.target.name === "dynamics_task") updateMode();
    });
    const returned = panels.find(panel => panel.radio?.checked);
    original = group.querySelector('input[name="results-tab"]:checked');
    if (returned) {
      original = group.querySelector("#results-tab-binder");
      if (original) original.checked = true;
    }
    const links = group.ownerDocument.createElement("div");
    links.className = "dynamic-links";
    for (const panel of panels) {
      if (!panel.available) continue;
      const label = group.querySelector('label[for="' + panel.radio.id + '"]');
      if (label) label.hidden = true;
      panel.radio.hidden = true;
      const link = group.ownerDocument.createElement("button");
      link.type = "button";
      link.className = "nav";
      link.dataset.dynamicView = panel.id;
      link.textContent = panel.label + " · 05";
      link.onclick = () => navigate("dynamics", panel.button.id);
      links.append(link);
    }
    group.querySelector(".results-panel")?.before(links);
    // Hidden navigation and Close buttons must never be triggered by Enter
    // inside a result panel. The workflow handles its own explicit actions.
    form.addEventListener("submit", event => {
      if (!mounted || mounted.content.contains(event.submitter)) return;
      event.preventDefault();
      event.stopImmediatePropagation();
    }, true);
  }

  function updateMode() {
    const value = mounted?.id === "dynamics" && mounted.content.querySelector('[name="dynamics_task"]:checked')?.value;
    element("dynamic-mode").hidden = !value;
    element("dynamic-mode").textContent = value || "";
  }

  function display() {
    const live = active && selected?.available && canMove ? selected : null;
    const inSlot = frame.parentElement === slot;
    if (mounted !== live || inSlot !== Boolean(live)) {
      if (mounted) scroll.set(mounted.id, frame.contentWindow.scrollY);
      if (live) {
        if (!inSlot) {
          original = form.querySelector('#original-structure-folding input[name="results-tab"]:checked');
          workflowScroll = frame.contentWindow.scrollY;
          slot.moveBefore(frame, null);
        }
        live.radio.checked = true;
        form.ownerDocument.documentElement.classList.add("dynamic-review");
        frame.contentWindow.scrollTo(0, scroll.get(live.id) || 0);
      } else if (inSlot) {
        if (mounted && original) original.checked = true;
        form?.ownerDocument.documentElement.classList.remove("dynamic-review");
        steps.moveBefore(frame, null);
        frame.contentWindow.scrollTo(0, workflowScroll);
      }
      mounted = live;
    }
    if (live) frame.title = live.title + " · " + owner;
    if (!active) return;
    motion.hidden = Boolean(selected);
    results.hidden = !selected;
    playback.setAttribute("aria-pressed", String(!selected));
    for (const panel of panels) panel.button.setAttribute("aria-pressed", String(selected === panel));
    browser.dataset.recordCategory = selected?.id || "dynamics";
    archive.querySelector("summary").textContent = selected?.id === "human" ?
      "Saved HUMAN records" : "Saved dynamics records";
    if (!selected) return;
    updateMode();
    element("rbase-modes").hidden = selected.id !== "dynamics" || Boolean(live);
    element("dynamic-title").textContent = selected.title;
    element("dynamic-return").hidden = frame.hidden;
    element("dynamic-context").textContent = live ? owner + " workflow results" :
      selected.available ? "Use the workflow link to view these results in this browser." :
      "No active workflow results. Browse a saved run or open a local report below.";
    if (!live) archive.open = true;
  }

  function activate(id, jump) {
    active = id === "dynamics";
    if (active && jump) {
      const target = element(jump);
      selected = panels.find(panel => panel.button === target) || null;
    }
    display();
  }

  function connect(next, state) {
    owner = state.owner === "longevity" ? "Longevity" : "Disease";
    if (form !== next) bind(next);
    display();
  }

  return { activate, connect };
};
