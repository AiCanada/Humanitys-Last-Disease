// Route a live workflow by the sections present in the current document.
// Keep one form and one set of native submit buttons, uploaded files and drafts.
window.createWorkflowPages = ({ element, button, navigate, refreshOptions, search }) => {
  const ui = name => element("workflow-" + name);
  const session = ui("session"), current = ui("current"), close = ui("close");
  const resultTabs = ui("result-tabs");
  let frame = ui("frame");
  const destinations = ui("destinations"), back = ui("owner"), jump = ui("jump");
  const dynamics = ui("dynamics"), afterDynamics = dynamics.nextElementSibling;
  const finder = ui("finder"), find = ui("find"), matches = ui("matches"), status = ui("match-status");
  const canMove = typeof session.moveBefore === "function";
  const locale = window.gameLocale;
  const sourceText = el => locale?.original(el) ?? el.textContent;
  const fold = locale?.fold ?? (text => text.toLowerCase());
  const resultTools = ".atom-views, #original-structure-folding, .results-save, .screen-board-page";
  const recommendations = [
    ["[data-screening-methods]", "Screening recommendations", "workflow-screening"],
    ["[data-retired-screen-history]", "Previous screens", "workflow-history"],
    ["[data-validation-checks]", "Validation recommendations", "workflow-validation"],
  ];
  const hosts = [
    ["structures", "Structures · 07", ".structure-rows, [name=all_targets]"],
    ["results", "Results · 08", [resultTools, ...recommendations.map(([selector]) => selector)].join(", ")],
  ];
  const sections = [
    [".notice, [role=alert]", "Notices"],
    [".panel-disease", "Disease and uploads"],
    [".panel-focus", "Options"],
    [".llm-ask", "Question"],
    [".llm-search, .llm-searches", "Research options"],
    [".llm-results", "Research replies"],
    [".llm-review", "Review"],
    [".campaign", "Selection options"],
    [".structure-view", "Filters and sorting"],
    [".structure-rows", "Structures"],
    ["[data-edit-summary]", "Manual edits"],
    [".structure-count", "Counts"],
    ["[data-hotspot-preview]", "Hotspot review"],
    ["[data-binder-settings]", "Model and manual edits"],
    ["[data-machine-settings]", "Machines"],
    ["[data-structure-directories]", "Directories"],
    ["[data-report-settings]", "PDF report"],
    [".results-save", "Downloads"],
    [".atom-views", "Structure views"],
    ["#original-structure-folding", "Result tools"],
    [".screen-board-page", "Results board"],
    ...recommendations,
  ];
  let owner = "disease";
  let parked = false;
  let active = "";
  let form = null;
  let setup = false;
  let title = "";
  let routes = [];
  let targets = [];
  let menu = [];
  let results;
  // A step is a document. Restoring the same form shouldn't scan every
  // result again or force the browser to measure sections mid-switch.
  const indexes = new WeakMap();

  function available(target) {
    if (!target || target.closest("[hidden], [inert], [aria-hidden=true]")) return false;
    // The outline can be built before the workflow stylesheet finishes loading.
    if (target.matches('[data-binder-settings="setup"]')) return false;
    return !setup || owner !== "longevity" || !target.closest(
      "[data-machine-settings], [data-structure-directories], [data-open-power], form > .notice"
    );
  }

  function visible(target) {
    return target.checkVisibility
      ? target.checkVisibility({ visibilityProperty: true, opacityProperty: true })
      : target.getClientRects().length > 0;
  }

  function sectionAvailable(target) {
    // A page can finish loading in a background tab or in a borrowed frame.
    // Keep its normal routes while the whole page is temporarily out of view.
    return available(target) && (!visible(frame) ||
      target.closest("details:not([open]), .manual-review, .dynamic-review") || visible(target));
  }

  function firstAvailable(selector) {
    for (const target of form.querySelectorAll(selector)) {
      if (sectionAvailable(target)) return target;
    }
    return null;
  }

  function reveal(target, center = false) {
    if (!form?.contains(target) || target.ownerDocument !== frame.contentDocument || !available(target)) return;
    ui("steps").open = true;
    for (let box = target.closest("details"); box; box = box.parentElement?.closest("details")) box.open = true;
    if (!target.hasAttribute("tabindex") && target.tabIndex < 0) target.tabIndex = -1;
    target.focus({ preventScroll: true });
    if (center || setup) {
      target.scrollIntoView({ block: center ? "center" : "start" });
      return;
    }
    frame.scrollIntoView({ block: "nearest" });
    const view = frame.contentWindow;
    view.scrollTo(0, target === form ? 0 : view.scrollY + target.getBoundingClientRect().top - 8);
  }

  jump.onchange = () => {
    const entry = targets[jump.selectedIndex - 1];
    jump.selectedIndex = 0;
    if (entry) reveal(entry.target);
  };
  ui("top").onclick = () => reveal(form);
  back.onclick = () => navigate(owner, current.id);

  // A wrapping label can include a textarea's initial text, every option of a
  // select, or a live output. Only read the caption's own text and formatting.
  const exclude = "input, textarea, select, option, output, script, style, [hidden], [aria-hidden=true]";
  function caption(source) {
    if (source.closest(exclude)) return "";
    // Skip excluded subtrees in one step, even for selects with thousands of options.
    const words = [];
    let node = source.firstChild;
    while (node) {
      if (node.nodeType === Node.TEXT_NODE) words.push(sourceText(node));
      else if (node.firstChild && !node.matches(exclude)) {
        node = node.firstChild;
        continue;
      }
      while (node !== source && !node.nextSibling) node = node.parentNode;
      node = node === source ? null : node.nextSibling;
    }
    return words.join(" ").replace(/\s+/g, " ").trim();
  }

  function controlName(control) {
    const label = (locale?.original(control, "aria-label") ?? control.getAttribute("aria-label"))?.trim();
    if (label) return label;
    const ids = control.getAttribute("aria-labelledby")?.trim();
    if (ids) {
      const names = ids.split(/\s+/).map(id => control.ownerDocument.getElementById(id))
        .filter(node => form.contains(node)).map(caption).filter(Boolean);
      if (names.length) return names.join(" ");
    }
    if (control.matches("button, summary, a")) return caption(control);
    const source = control.closest("label") || control.labels?.[0];
    return source ? caption(source) : "";
  }

  function discoverable(control) {
    return !control.matches(":disabled, [aria-disabled=true]") && available(control) && visible(control);
  }

  // Index captions only while searching this page. An explicit label can
  // live outside the form. Discard the index on the first relevant mutation.
  let controls, shownMatches;
  const edits = new MutationObserver(resetIndex);
  function resetIndex() {
    edits.disconnect();
    controls = shownMatches = null;
  }

  function findControls() {
    const query = fold(find.value.trim());
    if (!query || !form || form.ownerDocument !== frame.contentDocument) {
      resetIndex();
      matches.replaceChildren();
      status.textContent = "";
      return;
    }
    // A change event can follow a DOM edit in the same task.
    if (!controls || edits.takeRecords().length) {
      const selector = "button, input:not([type=hidden], [type=password]), select, textarea, summary, a[href]";
      controls = Array.from(form.querySelectorAll(selector), control => ({ control }));
      edits.observe(form.ownerDocument.documentElement, {
        subtree: true, childList: true, characterData: true,
        attributeFilter: ["aria-label", "aria-labelledby", "aria-hidden", "hidden", "id", "for", "type", "href"],
      });
    }
    const terms = query.split(/\s+/);
    const rows = [];
    const limit = 40;
    for (const entry of controls) {
      const { control } = entry;
      const label = entry.label ??= controlName(control);
      const text = entry.text ??= fold(label + " " + (locale?.translate(label) ?? ""));
      if (!terms.every(term => text.includes(term)) || !discoverable(control)) continue;
      rows.push(entry);
      if (rows.length > limit) break;
    }
    if (rows.length === shownMatches?.length && rows.every((row, i) => row === shownMatches[i])) return;
    shownMatches = rows;
    matches.replaceChildren(...rows.slice(0, limit).map(({ control, label }) => button(label, () => {
      if (form?.contains(control) && discoverable(control)) reveal(control, true);
      else findControls();
    }, "workflow-match")));
    status.textContent = rows.length > limit ? "Showing the first " + limit + " matches. Type more to narrow the list." :
      rows.length ? rows.length + (rows.length === 1 ? " match" : " matches") : "No matching controls.";
  }
  find.oninput = findControls;
  window.addEventListener("game-language-change", () => {
    resetIndex();
    if (finder.open) findControls();
  });
  finder.ontoggle = () => { if (finder.open) findControls(); };

  function indexSections() {
    targets = [];
    if (form) {
      for (const [selector, label, anchor] of sections) {
        const target = firstAvailable(selector);
        if (target) targets.push({ target, label, anchor });
      }
      // Include unmarked sections, even when an alert precedes the heading.
      for (const heading of form.querySelectorAll(":scope > h2, :scope > section > h2")) {
        if (!sectionAvailable(heading) || targets.some(entry => entry.target === heading.parentElement)) continue;
        const label = caption(heading);
        if (label) targets.push({ target: heading, label });
      }
      targets.sort((a, b) => (a.target.compareDocumentPosition(b.target) & Node.DOCUMENT_POSITION_FOLLOWING) ? -1 : 1);
    }
  }

  function showSections() {
    const options = document.createDocumentFragment();
    options.append(new Option("Jump to section…", ""));
    targets.forEach(({ label, anchor }, i) => {
      const option = new Option(label, String(i));
      if (anchor) option.id = anchor;
      options.append(option);
    });
    jump.replaceChildren(options);
    jump.hidden = !targets.length;
  }

  function pageName() {
    if (!form) return "";
    if (form.querySelector(".panel-disease, [data-open-longevity]")) {
      return owner === "longevity" ? "Longevity setup" : "Disease setup";
    }
    if (form.querySelector(".campaign") && form.querySelector(".structure-rows")) {
      return form.querySelector(".llm-ask") ? "Choose structures" : "Review structures";
    }
    const heading = form.querySelector(".step-title");
    const label = heading && sourceText(heading).trim();
    if (label) return label;
    if (form.querySelector('[data-binder-settings="review"]')) return "Final review";
    if (firstAvailable(resultTools)) return "Workflow results";
    if (form.querySelector("[data-screening-methods]")) return "Screening recommendations";
    if (form.querySelector("[data-validation-checks]")) return "Validation recommendations";
    return "Workflow results";
  }

  // Keep Home's page browser and search in step with the available tabs.
  function buildOptions() {
    if (!form) return [];
    if (!canMove || !routes.length) {
      const anchor = hideStepHeading(owner) ? frame.id : current.id;
      return [["Workflow", title, owner, anchor, targets.map(entry => entry.label).join(" · ")]];
    }
    const labels = { results: "Current results", structures: title };
    // Direct matches open the live section in Results, alongside the saved report shortcuts.
    const links = [];
    const keywords = new Map(routes.map(([id]) => [id, ["current step"]]));
    for (const { target, label, anchor } of targets) {
      if (anchor) {
        links.push(["Workflow", label, "results", anchor, "current step"]);
        continue;
      }
      const route = routes.find(([, , selector]) => target.closest(selector));
      if (route) keywords.get(route[0]).push(label);
      else for (const words of keywords.values()) words.push(label);
    }
    return routes.map(([id]) => ["Workflow", labels[id], id, current.id, keywords.get(id).join(" · ")]).concat(links);
  }

  // On older browsers, appending an ancestor of an iframe unloads its page.
  // Park the session outside all movable windows before opening a document.
  function prepare() {
    if (!canMove && session.parentElement !== element("panel-scroll")) element("panel-scroll").prepend(session);
  }

  function hideStepHeading(destination) {
    return setup || (destination === owner && title === "Choose structures") ||
      (destination === "disease" && title === "Choose a biological target");
  }

  // Stay in the workflow document so switching views preserves the live
  // canvases and the checked result tab. The browser also handles Escape.
  function enableFullScreen(target, controls) {
    if (!controls.length) return;
    const doc = target.ownerDocument;
    const host = doc.defaultView.frameElement;
    const scroll = element("panel-scroll");
    let previousTop;
    function sync() {
      const full = target.matches(":fullscreen, [data-fill-window]");
      for (const control of controls) control.textContent = full ? "Exit full screen" : "Full screen";
      if (!full && previousTop != null) {
        scroll.scrollTop = previousTop;
        previousTop = null;
      }
    }
    function restore() {
      target.removeAttribute("data-fill-window");
      host.removeAttribute("data-fill-window");
      doc.removeEventListener("keydown", escape);
      doc.defaultView.removeEventListener("pagehide", restore);
      sync();
    }
    function escape(event) {
      if (event.key === "Escape" && !event.defaultPrevented) {
        event.preventDefault();
        restore();
      }
    }
    async function toggle() {
      if (doc.fullscreenElement === target) return doc.exitFullscreen();
      if (target.hasAttribute("data-fill-window")) return restore();
      previousTop = scroll.scrollTop;
      if (doc.fullscreenEnabled) {
        try {
          await target.requestFullscreen();
          return;
        } catch { /* A browser may allow full screen only in the top document. */ }
      }
      // The workflow is normally as tall as its entire contents. Fit both
      // the iframe and the selected view to the visible browser viewport.
      host.setAttribute("data-fill-window", "");
      target.setAttribute("data-fill-window", "");
      doc.addEventListener("keydown", escape);
      doc.defaultView.addEventListener("pagehide", restore);
      sync();
    }
    for (const control of controls) {
      control.hidden = false;
      control.onclick = toggle;
    }
    target.addEventListener("fullscreenchange", sync);
  }

  // One display category per catalog ID. Existing result tabs retain their
  // own recorded states, even when a related method has a separate verdict.
  const screenCategories = [
    ["Proteome off-target", ["mmseqs", "uniref"]],
    ["Paralog", ["ensembl_paralog"]],
    ["Plasma fold", ["plasma_fold"]],
    ["Structure quality", ["molprobity_geometry", "chembl_structure_check", "stereochemistry", "ccd_geometry",
      "clashes", "pdbcheck", "bond_length", "bond_angle", "posebusters"]],
    ["Folds & alignment", ["esmfold2", "boltz2_msa", "opendde", "dssp4", "usalign", "foldseek_search",
      "foldseek_clustering", "lddt", "ca_rmsd", "cath_s95", "gearnet", "dynamics"]],
    ["Protein properties", ["metapredict", "picalculax", "gravy", "protein_composition", "protein_charge"]],
    ["Binding & interfaces", ["delphi_psr", "spyrmsd", "dockq", "geometric_fingerprint", "fnat", "interface_geometry",
      "octant", "bindingdb_exact", "bindingdb_chemprop", "contact_surface", "openfe", "alchemlyb"]],
    ["Ligand properties", ["qupkake", "dimorphite_dl", "crest", "jazzy", "espsim", "scscore", "msbuddy", "ligand_composition"]],
    ["Solubility", ["ligand_solubility", "fastsolv", "protein_sol", "solubility", "biogen_solubility", "aiki_sol"]],
    ["Exposure & metabolism", ["ligand_microsomal_clearance", "ligand_caco2", "sygma", "epa_httk", "cypstrate", "pknca", "bbbscope"]],
    ["Toxicology", ["ligand_ames", "toxscan", "toxscan_fingerprint_ames", "pybmds", "amesformer", "carcpnu",
      "chembl_panel", "bayesherg", "toxicology_table"]],
    ["Assays & alerts", ["ligand_alerts", "badapple2", "tcplfit2", "copairs", "thunor", "tox21_interference",
      "cellgemma", "liability_predictor", "lilly_medchem_rules"]],
  ];

  // The catalog supplies names, never evidence of execution. Keep one lookup
  // across the page, but only index results saved inside each structure.
  function listedScreens(page) {
    const categories = new Map(screenCategories.flatMap(([group, keys]) => keys.map(key => [key, group])));
    const byName = new Map(), byId = new Map();
    for (const input of page.querySelectorAll('[data-screening-methods] input[type=checkbox][name="screen_method"]')) {
      const label = input.closest("label")?.querySelector("strong");
      if (!label || !input.value) continue;
      const name = sourceText(label).trim();
      const method = { name, id: input.value, category: categories.get(input.value) || "Other screens" };
      byName.set(name, method);
      byId.set(input.value, method);
    }
    return { byName, byId };
  }

  // Follow the board's color key without changing any individual verdict.
  // A completed measurement alone cannot turn a card green.
  function methodCardState(methods) {
    let allPassed = true;
    for (const { records, status } of methods.values()) {
      let hasVerdict = false;
      for (const record of records) {
        for (const { dataset } of record.querySelectorAll("[data-decision]")) {
          if (dataset.decision === "fail") return { color: "chip-hit", label: "Hit" };
          if (dataset.decision !== "pass") allPassed = false;
          hasVerdict = true;
        }
      }
      if (!hasVerdict || status === "partial") allPassed = false;
    }
    return allPassed && methods.size ? { color: "chip-clear", label: "Clear" } :
      { color: "chip-untested", label: "Not decided" };
  }

  function savedScreenTabs(report, { byName, byId }) {
    const summary = report.querySelector(":scope > .status-grid");
    const panels = report.querySelector(":scope > .axis-panels");
    if (!summary || !panels || !panels.querySelector(".axis-status")) return;
    const doc = report.ownerDocument;
    const create = (tag, className, text) => {
      const node = doc.createElement(tag);
      node.className = className;
      if (text) node.textContent = text;
      return node;
    };
    const groups = new Map();
    function group(name) {
      if (!groups.has(name)) groups.set(name, { name, methods: new Map() });
      return groups.get(name);
    }
    // A measured but unresolved result has a chart. A missing input has
    // only an explanation, and a manual declaration alone is not a run.
    const checks = new Map(Array.from(panels.querySelectorAll(":scope > .axis-panel"), panel =>
      [sourceText(panel.querySelector("h3")).trim(), panel]));
    for (const chip of summary.querySelectorAll(":scope > .chip")) {
      const name = sourceText(chip.querySelector("span")).trim();
      const status = sourceText(chip.querySelector("strong")).trim();
      const panel = checks.get(name);
      const decided = chip.matches(".chip-hit, .chip-clear") && !status.includes("(declared)");
      if (!decided && !panel?.querySelector(".scale-chart")) continue;
      Object.assign(group(name), { chip, status, panel });
    }

    function record(method, node, status) {
      const saved = group(method.category).methods;
      if (!saved.has(method.id)) saved.set(method.id, { name: method.name, records: [], status });
      const entry = saved.get(method.id);
      if (status === "partial") entry.status = status;
      if (node) entry.records.push(node);
    }
    // Older open documents have captions and history entries but no IDs.
    // Never attribute a page-wide recommendation to a specific structure.
    let statuses;
    try {
      statuses = JSON.parse(panels.dataset.savedMethods || "{}");
    } catch { /* Still show the saved tables if the index is malformed. */ }
    for (const [id, status] of Object.entries(statuses || {})) {
      if (byId.has(id) && ["reported", "recorded", "partial"].includes(status)) record(byId.get(id), null, status);
    }
    for (const table of report.querySelectorAll(":scope > [data-candidate-decisions]")) {
      const caption = sourceText(table.querySelector("caption")).trim();
      const prefix = "Saved candidate verdicts · ";
      if (!caption.startsWith(prefix) || !table.querySelector("[data-decision]")) continue;
      const name = caption.slice(prefix.length);
      // The endpoint column is optional. Use each table's own headings for
      // the stacked rows in a narrow window, including translated headings.
      const headers = Array.from(table.querySelectorAll("thead th"), cell => sourceText(cell));
      for (const row of table.querySelectorAll("tbody tr")) {
        for (const cell of row.cells) {
          if (!headers[cell.cellIndex]) continue;
          const label = create("span", "screen-column", headers[cell.cellIndex]);
          label.setAttribute("aria-hidden", "true");
          cell.prepend(label);
        }
      }
      record(byId.get(table.dataset.methodKey) || byName.get(name) || { name, id: name, category: "Other screens" }, table);
    }
    // Some methods report a measurement without a verdict table.
    for (const history of report.querySelectorAll(":scope > [data-catalogue-history]")) {
      for (const item of history.querySelectorAll(":scope > ul > li")) {
        const title = item.querySelector(":scope > strong");
        if (!title) continue;
        const status = item.dataset.resultStatus || /^\s*\((reported|partial)\)\./.exec(sourceText(title.nextSibling))?.[1];
        if (status !== "reported" && status !== "partial") continue;
        const name = sourceText(title).trim();
        const method = byId.get(item.dataset.methodKey) || byName.get(name) ||
          [...byName.values()].find(entry => name.startsWith(entry.name + " ("));
        record(method || { name, id: name, category: "Other screens" }, item, status);
      }
    }

    const tabs = create("div", "screen-tabs");
    tabs.setAttribute("role", "group");
    tabs.setAttribute("aria-label", "Screening results");
    const chips = [], contents = [];
    function select(active) {
      for (const entry of groups.values()) {
        const selected = entry === active;
        entry.tab.setAttribute("aria-pressed", String(selected));
        entry.card.setAttribute("aria-pressed", String(selected));
        entry.content.hidden = !selected;
      }
    }
    for (const entry of groups.values()) {
      const { name, chip, status, panel, methods: saved } = entry;
      const count = saved.size === 1 ? "1 screen" : saved.size + " screens";
      const state = chip ? null : methodCardState(saved);
      const item = create("li", chip ? chip.className : "chip " + state.color);
      const card = entry.card = create("button", "screen-card");
      const tab = entry.tab = create("button", "screen-tab", name);
      card.type = tab.type = "button";
      card.append(create("span", "", name), create("strong", "", state ? state.label : status));
      if (state) card.append(create("small", "", count));
      item.append(card);
      chips.push(item);
      tabs.append(tab);
      const content = entry.content = create("div", "screen-category");
      if (panel) content.append(panel);
      else content.append(create("h3", "", name), create("p", "hint", status || count));
      for (const [id, method] of saved) {
        const section = create("div", "screen-method");
        section.dataset.screenId = id;
        section.append(create("h4", "", method.name));
        if (!method.records.length) {
          section.append(create("p", "hint", method.status === "partial" ? "Partial result" : "Measurement recorded"));
        }
        for (const node of method.records) {
          if (node.matches("li")) {
            const list = create("ul", "");
            list.append(node);
            section.append(list);
          } else section.append(node);
        }
        content.append(section);
      }
      contents.push(content);
      tab.onclick = () => select(entry);
      card.onclick = () => {
        tab.click();
        tab.focus({ preventScroll: true });
        tabs.scrollIntoView({ block: "start" });
      };
    }
    for (const history of report.querySelectorAll(":scope > [data-catalogue-history]")) {
      if (!history.querySelector("li")) history.hidden = true;
    }
    report.classList.add("screen-index");
    summary.replaceChildren(...chips);
    summary.after(tabs);
    panels.replaceChildren(...contents);
    if (groups.size) select(groups.values().next().value);
    else {
      summary.hidden = tabs.hidden = panels.hidden = true;
      report.querySelector(":scope > h3").append(create("small", "no-screens", "No completed screens for this structure."));
    }
  }

  // Keep the three real canvases side by side in the saved report. Small
  // panels share a full-width control area without moving any fields or
  // replacing the viewer, so pins and cameras survive a change of pane.
  function galleryPicker(grid) {
    const group = grid.ownerDocument.createElement("div");
    group.className = "report-picks";
    group.setAttribute("role", "group");
    group.setAttribute("aria-label", "Preview controls");
    const labels = { "atom-disease": "Disease", "atom-complex": "Complex", "atom-binder": "Binder" };
    const panes = Array.from(grid.querySelectorAll("figure > .atom-stage"));
    function select(stage) {
      for (const [index, item] of panes.entries()) {
        const active = stage === item;
        item.parentElement.toggleAttribute("data-report-active", active);
        group.children[index].setAttribute("aria-pressed", String(active));
      }
    }
    for (const stage of panes) {
      const figure = stage.parentElement;
      figure.id ||= stage.id + "-preview";
      const pick = button(labels[stage.id], () => select(stage), "report-focus");
      pick.setAttribute("aria-controls", figure.id);
      const caption = figure.querySelector("figcaption");
      if (caption?.id) pick.setAttribute("aria-describedby", caption.id);
      group.append(pick);
      const activate = () => {
        if (!figure.hasAttribute("data-report-active") && group.isConnected) select(stage);
      };
      stage.addEventListener("pointerdown", activate, true);
      stage.addEventListener("focusin", activate);
    }
    select(panes[0]);
    return group;
  }

  // A sample name can occur under several structures. The saved board
  // heading and the catalog's title both include the structure and chain.
  function diseaseResults(page) {
    const board = page.querySelector(".screen-board-page");
    const views = page.querySelector(".atom-views");
    if (!board && !views) return;
    const picker = views?.querySelector("#atom-sample");
    let catalog = [];
    try {
      const entries = JSON.parse(views?.querySelector("#atom-catalog")?.textContent || "[]");
      if (Array.isArray(entries)) catalog = entries;
    } catch {
      // A missing or unreadable viewer catalog must not hide saved reports.
    }
    if (views) {
      const [primary, ...duplicates] = views.querySelectorAll(".atom-refine");
      if (primary) {
        const explanation = primary.querySelector("p");
        if (explanation) explanation.textContent = "Proteina can noise and denoise the binder while the target stays fixed.";
        for (const other of primary.querySelectorAll(".atom-diversify, .atom-repack")) other.hidden = true;
        for (const duplicate of duplicates) duplicate.hidden = true;
      }
      if (catalog.length) window.gameViewer?.showSavedStructureViews?.(views, catalog, picker);
      // Older saved views leave these controls hidden. The current renderer
      // already owns the buttons it has made visible.
      for (const control of views.querySelectorAll(".atom-grid .atom-full[hidden]")) {
        enableFullScreen(control.closest("figure"), [control]);
      }
    }
    const groups = new Map();
    const methods = listedScreens(page);
    for (const report of board?.querySelectorAll(":scope > .axis-board") || []) {
      const heading = report.querySelector(":scope > h3");
      const name = heading && sourceText(heading).trim();
      if (!name) continue;
      savedScreenTabs(report, methods);
      const verdict = Array.from(report.querySelectorAll(":scope > [data-candidate-decisions]"))
        .find(region => sourceText(region.querySelector("caption") || region).trim() ===
          "Saved candidate verdicts · Element-dependent bond lengths");
      // Keep the original radios, labels and panels together. Their sibling
      // order determines which saved panel opens for each tab.
      const top = Array.from(report.querySelectorAll(":scope > :is(.status-grid, .screen-tabs, input[type=radio], label[for], .axis-panels)"));
      if (verdict) top.push(verdict);
      const original = Array.from(report.children).filter(node => top.includes(node))
        .reverse().map(node => [node, node.nextSibling]);
      const controls = Array.from(report.querySelectorAll(":scope > .axis-panels > :is(.axis-panel, .screen-category)"), panel => {
        const control = panel.ownerDocument.createElement("button");
        control.type = "button";
        control.className = "axis-full";
        control.textContent = "Full screen";
        control.hidden = true;
        panel.prepend(control);
        return control;
      });
      enableFullScreen(report, controls);
      if (!groups.has(name)) groups.set(name, { name, reports: [] });
      groups.get(name).reports.push({ report, heading, top, original });
    }
    if (!groups.size) return;
    const hint = board?.querySelector(":scope > p.hint");
    if (hint && board.querySelector(".screen-index")) {
      hint.textContent = "Only categories with saved results are shown. Choose a card or tab to see the individual checks.";
    }
    let selected, inDisease = false;
    // When the viewers fill the window, reveal the newly selected result
    // without scrolling its tab row out of reach.
    board.addEventListener("click", event => {
      if (!inDisease || !event.target.matches(".axis-board > input[type=radio], .screen-tab")) return;
      const article = event.target.closest(".axis-board");
      if (article.matches(":fullscreen, [data-fill-window]")) return;
      const panel = article.querySelector(":scope > .axis-panels");
      const first = article.querySelector(":scope > :is(.screen-tabs, label[for])");
      if (!panel || !first) return;
      const scroll = element("panel-scroll");
      const viewport = scroll.getBoundingClientRect();
      const offset = frame.getBoundingClientRect().top;
      const overflow = offset + panel.getBoundingClientRect().bottom - viewport.bottom;
      const available = offset + first.getBoundingClientRect().top - viewport.top - 6;
      if (overflow > 0 && available > 0) scroll.scrollTop += Math.min(overflow, available);
    });
    catalog.forEach((entry, i) => {
      const group = groups.get(entry.title);
      if (group) group.index ??= i;
    });
    const rows = [...groups.values()];
    // Move the existing figures and their controls as a unit, keeping the
    // saved check tabs immediately above the detail they select.
    const grid = views?.querySelector("#atom-disease")?.closest(".atom-grid");
    const gallery = grid && page.ownerDocument.createElement("div");
    const picks = grid && galleryPicker(grid);
    const options = grid && page.ownerDocument.createElement("div");
    const contents = grid ? Array.from(views.children) : [];
    const controls = contents.slice(0, contents.indexOf(grid)).filter(node => !node.matches("script, style"));
    const side = grid ? Array.from(grid.querySelectorAll("figure > .atom-refine:not([hidden])")) : [];
    const locations = grid ? [...controls, grid, ...side].reverse()
      .map(node => ({ node, parent: node.parentNode, next: node.nextSibling })) : [];
    function placeGallery() {
      if (!gallery) return;
      const report = selected.reports[0].report;
      const panels = inDisease && selected.index != null && report.querySelector(":scope > .axis-panels");
      if (!panels) {
        if (!gallery.parentNode) return;
        for (const { node, parent, next } of locations) parent.insertBefore(node, next);
        gallery.remove();
        return;
      }
      if (!gallery.parentNode) {
        gallery.className = "atom-views report-gallery";
        options.className = "report-view-options";
        options.append(...controls);
        gallery.append(picks, grid, options, ...side);
      }
      const firstTab = report.querySelector(":scope > :is(.screen-tabs, input[type=radio])") || panels;
      if (gallery.nextSibling === firstTab) return;
      if (gallery.isConnected && report.moveBefore) report.moveBefore(gallery, firstTab);
      else report.insertBefore(gallery, firstTab);
    }
    function select(group) {
      selected = group;
      for (const row of rows) {
        const chosen = row === group;
        row.tab.setAttribute("aria-selected", String(chosen));
        row.tab.tabIndex = chosen ? 0 : -1;
        for (const { report } of row.reports) report.toggleAttribute("data-other-structure", !chosen);
      }
      placeGallery();
      if (group.tab.isConnected && !resultTabs.hidden) {
        session.setAttribute("aria-labelledby", group.tab.id);
        group.tab.scrollIntoView({ block: "nearest", inline: "nearest" });
      }
    }
    const tabs = rows.map((row, i) => {
      const tab = button(row.name, () => {
        select(row);
        if (picker && row.index != null && picker.value !== String(row.index)) {
          picker.value = String(row.index);
          picker.dispatchEvent(new Event("change", { bubbles: true }));
        }
        const { report, heading } = row.reports[0];
        if (report.querySelector(":scope > .status-grid")) heading.scrollIntoView({ block: "start" });
        else element("panel-scroll").scrollTop = 0;
      }, "structure-result-tab");
      row.tab = tab;
      tab.id = "workflow-result-" + i;
      tab.setAttribute("role", "tab");
      tab.setAttribute("aria-controls", session.id);
      tab.onkeydown = event => {
        const n = rows.length;
        const next = { ArrowLeft: (i + n - 1) % n, ArrowRight: (i + 1) % n, Home: 0, End: n - 1 }[event.key];
        if (next == null) return;
        event.preventDefault();
        tabs[next].focus();
        tabs[next].click();
      };
      return tab;
    });
    function fromPicker() {
      const index = Number(picker?.value || 0);
      const group = groups.get(catalog[index]?.title);
      if (group) group.index = index;
      select(group || rows[0]);
    }
    picker?.addEventListener("change", fromPicker);
    fromPicker();
    return { tabs, position(disease) {
      inDisease = disease;
      for (const { reports } of rows) {
        for (const { report, heading, top, original } of reports) {
          if (disease) {
            heading.after(...top);
          } else {
            // Restore from the end so the next sibling is already back in place.
            for (const [node, next] of original) report.insertBefore(node, next);
          }
        }
      }
      placeGallery();
    } };
  }

  let shownDestination;
  function place() {
    const open = !frame.hidden;
    const here = canMove && open && routes.find(([id]) => id === active);
    const destination = here ? active : owner;
    const parent = element(destination + "-workflow");
    // Keep the live form just below its tab heading, ahead of imports and
    // reading lists. Moving the existing session keeps both documents alive.
    const before = open && !here ? parent.querySelector(":scope > .input-help") : null;
    if (session.parentElement !== parent || session.nextElementSibling !== before) {
      if (canMove) parent.moveBefore(session, before);
      else if (!open && !parked) parent.append(session);
    }
    const hidden = !canMove && open && active !== owner;
    if (session.hidden !== hidden) session.hidden = hidden;
    // The title bar is shared by all windows, including unrelated tabs.
    current.hidden = !form || active !== destination || hideStepHeading(destination);
    const showTabs = Boolean(results && !current.hidden && destination === "disease");
    if (resultTabs.hidden === showTabs || (showTabs && shownDestination == null)) {
      resultTabs.hidden = !showTabs;
      if (showTabs) {
        resultTabs.setAttribute("role", "tablist");
        session.setAttribute("role", "tabpanel");
        session.setAttribute("aria-labelledby", resultTabs.querySelector('[aria-selected="true"]').id);
      } else {
        resultTabs.removeAttribute("role");
        session.removeAttribute("role");
        session.removeAttribute("aria-labelledby");
      }
    }
    // Switching between unrelated tabs leaves the workflow's routes intact.
    if (shownDestination === destination) return;
    shownDestination = destination;
    // One close handler follows the active session, including borrowed steps.
    const actions = parent.querySelector(".workflow-actions") || session.querySelector(".workflow-tools");
    if (close.parentElement !== actions) actions.append(close);
    const toolbar = !here && Boolean(form?.querySelector(".step-nav [data-workflow-open]"));
    form?.classList.toggle("workflow-toolbar", toolbar);
    session.toggleAttribute("data-toolbar", toolbar);
    search?.place(destination);
    session.toggleAttribute("data-longevity", destination === "longevity");
    session.toggleAttribute("data-disease", destination === "disease");
    form?.ownerDocument.documentElement.classList.toggle("disease-page", destination === "disease");
    results?.position(destination === "disease");
    // Without moveBefore a live frame stays with its owning tab. Keep
    // section jumps and control search with that same document.
    const stationary = !canMove && open && !setup && routes.length > 0;
    ui("outline").hidden = finder.hidden = !form || !(here || stationary);
    for (const [id] of hosts) element(id + "-workflow").hidden = destination !== id;
    back.hidden = !here;
    back.textContent = owner === "longevity" ? "Longevity · 03" : "Disease · 02";
    // Keep one simulation button so the live viewer still controls its
    // visibility. Other pages use its original slot in the tools row.
    if (dynamics.parentElement === destinations) afterDynamics.before(dynamics);
    destinations.replaceChildren();
    for (const [id, label] of routes) {
      if (id === destination || !canMove) continue;
      if (id === "structures" && destination === owner && title === "Choose structures") continue;
      const link = button(label, () => navigate(id, current.id), "action");
      link.dataset.workflowTab = id;
      destinations.append(link);
      if (id === "results") {
        if (destination === owner) {
          const pdf = button("Create PDF report", () => navigate("pdf", "pdf-title"), "action");
          pdf.id = "workflow-create-pdf";
          destinations.append(pdf, dynamics);
        }
        for (const { label, anchor } of targets) {
          if (anchor) destinations.append(button(label, () => navigate(id, anchor), "action"));
        }
      }
    }
    destinations.hidden = !destinations.childElementCount;
    ui("stage").hidden = !form || setup || (back.hidden && destinations.hidden);
  }

  function connect(next, state) {
    frame = ui("frame");
    parked = state.parked;
    const previous = session.parentElement;
    const changed = form !== next || owner !== state.owner;
    if (form !== next) {
      form?.removeEventListener("change", findControls);
      next?.addEventListener("change", findControls);
    }
    form = next;
    owner = state.owner;
    setup = Boolean(form?.querySelector("[data-open-longevity]"));
    if (changed) {
      // Setup starts with the form controls. Later steps need the links to
      // the current Structures or Results page ahead of a long document.
      const steps = ui("steps");
      if (canMove && (session.firstElementChild === steps) !== setup) {
        session.moveBefore(steps, setup ? session.firstElementChild : null);
      }
      find.value = "";
      finder.open = false;
      findControls();
      const saved = indexes.get(form);
      if (saved?.owner === owner) {
        ({ routes, targets, menu, title, results } = saved);
      } else {
        const board = form?.querySelector(".screen-board-page > h2");
        if (board && sourceText(board).trim() === "Panel closed" && form.dataset.closed !== "true") {
          board.textContent = "Results board";
        }
        routes = form ? hosts.filter(([, , selector]) => firstAvailable(selector)) : [];
        title = pageName();
        indexSections();
        menu = buildOptions();
        results = form && owner === "disease" ? diseaseResults(form) : null;
        if (form) indexes.set(form, { owner, routes, targets, menu, title, results });
      }
      current.textContent = title;
      resultTabs.replaceChildren(...(results?.tabs || []));
      shownDestination = null;
      showSections();
    }
    place();
    if (changed) refreshOptions?.();
    if (state.open && previous.classList.contains("workflow-host") && previous !== session.parentElement &&
        previous.id === active + "-workflow") {
      // The next page has no controls for this tab. Follow the live document
      // back to its owner without repeating the action that produced it.
      navigate(owner, form ? current.id : "workflow-recover");
    }
  }

  function activate(id, anchor) {
    active = id;
    const previous = session.parentElement;
    place();
    if (form && previous !== session.parentElement && (!anchor || anchor === current.id)) {
      const route = routes.find(([tab]) => tab === active);
      if (route && routes.length > 1) {
        const target = firstAvailable(route[2]);
        const view = frame.contentWindow;
        if (target) view.scrollTo(0, view.scrollY + target.getBoundingClientRect().top - 8);
      }
    }
  }
  return { activate, prepare, connect, options: () => menu };
};
