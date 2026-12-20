// Tab 05 hosts playback and the dynamics result panel. Keep the workflow
// document intact so returning to a panel preserves the current form and run.
window.createDynamicViewer = ({ element, navigate }) => {
  let frame = element("workflow-frame");
  const steps = element("workflow-steps");
  const slot = element("dynamic-live");
  const archive = element("saved-dynamics");
  const tools = element("workflow-dynamics");
  const heading = element("dynamic-title");
  const title = window.gameLocale?.original(heading) ?? heading.textContent;
  const canMove = typeof slot.moveBefore === "function";
  let form, radio, content;
  let active = false;
  let mounted = false;
  let original = null;
  let owner = "Disease";
  let workflowScroll = 0;
  let panelScroll = 0;

  function bind(next) {
    form = next;
    original = null;
    panelScroll = 0;
    workflowScroll = 0;
    mounted = false;
    const group = form?.querySelector("#original-structure-folding");
    radio = group?.querySelector("#results-tab-dynamics");
    content = group?.querySelector(".results-panel-dynamics");
    tools.hidden = !radio || !content;
    if (tools.hidden || !canMove) return;
    archive.open = false;
    if (group.querySelector("[data-dynamic-view]")) return;
    form.addEventListener("change", event => {
      if (event.target.name === "dynamics_task") updateMode();
    });
    original = group.querySelector('input[name="results-tab"]:checked');
    if (radio.checked) {
      original = group.querySelector("#results-tab-binder");
      if (original) original.checked = true;
    }
    const links = group.ownerDocument.createElement("div");
    links.className = "dynamic-links";
    const label = group.querySelector('label[for="results-tab-dynamics"]');
    if (label) label.hidden = true;
    radio.hidden = true;
    const link = group.ownerDocument.createElement("button");
    link.type = "button";
    link.className = "nav";
    link.dataset.dynamicView = "dynamics";
    link.textContent = title + " · 05";
    link.onclick = () => navigate("dynamics", heading.id);
    links.append(link);
    group.querySelector(".results-panel")?.before(links);
    // Hidden navigation and Close buttons must never be triggered by Enter
    // inside a result panel. The workflow handles its own explicit actions.
    form.addEventListener("submit", event => {
      if (!mounted || content.contains(event.submitter)) return;
      event.preventDefault();
      event.stopImmediatePropagation();
    }, true);
  }

  function updateMode() {
    const value = mounted && content.querySelector('[name="dynamics_task"]:checked')?.value;
    element("dynamic-mode").hidden = !value;
    element("dynamic-mode").textContent = value || "";
  }

  function display() {
    const live = active && !tools.hidden && canMove;
    const inSlot = frame.parentElement === slot;
    if (mounted !== live || inSlot !== live) {
      if (mounted) panelScroll = frame.contentWindow.scrollY;
      if (live) {
        if (!inSlot) {
          original = form.querySelector('#original-structure-folding input[name="results-tab"]:checked');
          workflowScroll = frame.contentWindow.scrollY;
          slot.moveBefore(frame, null);
        }
        radio.checked = true;
        form.ownerDocument.documentElement.classList.add("dynamic-review");
        frame.contentWindow.scrollTo(0, panelScroll);
      } else if (inSlot) {
        if (mounted && original) original.checked = true;
        form?.ownerDocument.documentElement.classList.remove("dynamic-review");
        steps.moveBefore(frame, null);
        frame.contentWindow.scrollTo(0, workflowScroll);
      }
      mounted = live;
    }
    if (live) frame.title = title + " · " + owner;
    if (!active) return;
    updateMode();
    element("dynamic-guide").hidden = live;
    element("dynamic-return").hidden = frame.hidden;
    element("dynamic-context").textContent = !tools.hidden ? "Use the workflow link to view these results in this browser." :
      "No active workflow results. Browse a saved run or open a local report below.";
    if (!live) archive.open = true;
  }

  function activate(id) {
    active = id === "dynamics";
    display();
  }

  function connect(next, state) {
    frame = element("workflow-frame");
    owner = state.owner === "longevity" ? "Longevity" : "Disease";
    if (form !== next) bind(next);
    display();
  }

  return { activate, connect };
};
