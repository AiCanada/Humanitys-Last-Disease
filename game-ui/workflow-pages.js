// Route a live workflow by the sections present in the current document.
// Keep one form and one set of native submit buttons, uploaded files and drafts.
window.createWorkflowPages = ({ element, button, navigate, refreshOptions }) => {
  const session = element("workflow-session");
  const frame = element("workflow-frame");
  const stage = element("workflow-stage");
  const current = element("workflow-current");
  const destinations = element("workflow-destinations");
  const back = element("workflow-owner");
  const outline = element("workflow-outline");
  const jump = element("workflow-jump");
  const top = element("workflow-top");
  const finder = element("workflow-finder");
  const find = element("workflow-find");
  const matches = element("workflow-matches");
  const status = element("workflow-match-status");
  const canMove = typeof session.moveBefore === "function";
  const locale = window.gameLocale;
  const sourceText = el => locale?.original(el) ?? el.textContent;
  const fold = locale?.fold ?? (text => text.toLowerCase());
  const hosts = [
    ["structures", "Structures · 03", ".structure-rows, [name=all_targets]"],
    ["screening", "Screening · 07", "[data-screening-methods], [data-retired-screen-history]"],
    ["refolding", "Refolding · 08", "[data-validation-checks]"],
    ["results", "Results · 11", ".atom-views, #original-structure-folding, .results-save, .screen-board-page"],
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
    ["[data-screening-methods]", "Screening recommendations"],
    ["[data-retired-screen-history]", "Previous screens"],
    ["[data-validation-checks]", "Validation recommendations"],
  ];
  let owner = "disease";
  let active = "";
  let form = null;
  let longevitySetup = false;
  let routes = [];
  let targets = [];

  function available(target) {
    if (!target || target.closest("[hidden], [inert], [aria-hidden=true]")) return false;
    // The outline can be built before the Longevity stylesheet finishes loading.
    return !longevitySetup || !target.closest(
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
    element("workflow-steps").open = true;
    for (let box = target.closest("details"); box; box = box.parentElement?.closest("details")) box.open = true;
    if (!target.hasAttribute("tabindex") && target.tabIndex < 0) target.tabIndex = -1;
    target.focus({ preventScroll: true });
    if (center || longevitySetup) {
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
  top.onclick = () => reveal(form);
  back.onclick = () => navigate(owner, current.id);

  // A wrapping label can include a textarea's initial text, every option of a
  // select, or a live output. Only read the caption's own text and formatting.
  function caption(source) {
    const walker = source.ownerDocument.createTreeWalker(source, NodeFilter.SHOW_TEXT);
    const exclude = "input, textarea, select, option, output, script, style, [hidden], [aria-hidden=true]";
    const words = [];
    while (walker.nextNode()) {
      const text = walker.currentNode;
      if (!text.parentElement.closest(exclude)) words.push(sourceText(text));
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

  function findControls() {
    matches.replaceChildren();
    status.textContent = "";
    const query = fold(find.value.trim());
    if (!query || !form || form.ownerDocument !== frame.contentDocument) return;
    const terms = query.split(/\s+/);
    const rows = [];
    const limit = 40;
    const controls = "button, input:not([type=hidden], [type=password]), select, textarea, summary, a[href]";
    for (const control of form.querySelectorAll(controls)) {
      const label = controlName(control);
      const text = fold(label + " " + (locale?.translate(label) ?? ""));
      if (!terms.every(term => text.includes(term)) || !discoverable(control)) continue;
      if (rows.length === limit) {
        status.textContent = "Showing the first " + limit + " matches. Type more to narrow the list.";
        break;
      }
      rows.push(button(label, () => {
        if (form?.contains(control) && discoverable(control)) reveal(control, true);
        else findControls();
      }, "workflow-match"));
    }
    matches.replaceChildren(...rows);
    if (!status.textContent) status.textContent = rows.length
      ? rows.length + (rows.length === 1 ? " match" : " matches") : "No matching controls.";
  }
  find.oninput = findControls;
  window.addEventListener("game-language-change", () => {
    if (finder.open) findControls();
  });
  finder.ontoggle = () => { if (finder.open) findControls(); };

  function indexSections() {
    targets = [];
    jump.replaceChildren(new Option("Jump to section…", ""));
    if (form) {
      for (const [selector, label] of sections) {
        const target = firstAvailable(selector);
        if (target) targets.push({ target, label });
      }
      // Include unmarked sections, even when an alert precedes the heading.
      for (const heading of form.querySelectorAll(":scope > h2, :scope > section > h2")) {
        if (!sectionAvailable(heading) || targets.some(entry => entry.target === heading.parentElement)) continue;
        const label = caption(heading);
        if (label) targets.push({ target: heading, label });
      }
      targets.sort((a, b) => (a.target.compareDocumentPosition(b.target) & Node.DOCUMENT_POSITION_FOLLOWING) ? -1 : 1);
      targets.forEach(({ label }, i) => jump.add(new Option(label, String(i))));
    }
    outline.hidden = !form;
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
    if (routes.some(([id]) => id === "results")) return "Workflow results";
    if (form.querySelector("[data-screening-methods]")) return "Screening recommendations";
    if (form.querySelector("[data-validation-checks]")) return "Validation recommendations";
    return "Workflow results";
  }

  // Keep Home's page browser and search in step with the available tabs.
  function options() {
    if (!form) return [];
    if (!canMove || !routes.length) {
      return [["Workflow", sourceText(current), owner, current.id, targets.map(entry => entry.label).join(" · ")]];
    }
    const labels = {
      screening: "Screening recommendations", refolding: "Validation recommendations",
      results: "Current results", structures: sourceText(current),
    };
    // Keep shared headings searchable everywhere, and tab-specific sections
    // such as previous screens or downloads on their own tab.
    return routes.map(([id]) => {
      const keywords = targets.filter(({ target }) => {
        const route = routes.find(([, , selector]) => target.closest(selector));
        return !route || route[0] === id;
      }).map(entry => entry.label);
      return ["Workflow", labels[id], id, current.id, ["current step", ...keywords].join(" · ")];
    });
  }

  // On older browsers, appending an ancestor of an iframe unloads its page.
  // Park the session outside all movable windows before opening a document.
  function prepare() {
    if (!canMove) element("panel-scroll").prepend(session);
  }

  function place() {
    const open = !frame.hidden;
    const here = canMove && open && routes.find(([id]) => id === active);
    const destination = here ? active : owner;
    const parent = element(destination + "-workflow");
    if (session.parentElement !== parent) {
      if (canMove) parent.moveBefore(session, null);
      else if (!open) parent.append(session);
    }
    session.hidden = !canMove && open && active !== owner;
    for (const [id] of hosts) element(id + "-workflow").hidden = destination !== id;
    back.hidden = !here;
    back.textContent = owner === "longevity" ? "Longevity · 10" : "Disease · 02";
    destinations.replaceChildren();
    for (const [id, label] of routes) {
      if (id === destination || !canMove) continue;
      const link = button(label, () => navigate(id, current.id), "action");
      link.dataset.workflowTab = id;
      destinations.append(link);
    }
    destinations.hidden = !destinations.childElementCount;
  }

  function connect(next, state) {
    const previous = session.parentElement;
    const changed = form !== next || owner !== state.owner;
    if (form !== next) {
      form?.removeEventListener("change", findControls);
      next?.addEventListener("change", findControls);
    }
    form = next;
    owner = state.owner;
    longevitySetup = owner === "longevity" && Boolean(form?.querySelector("[data-open-longevity]"));
    stage.hidden = !form;
    finder.hidden = !form;
    if (changed) {
      find.value = "";
      finder.open = false;
      findControls();
      const board = form?.querySelector(".screen-board-page > h2");
      if (board && sourceText(board).trim() === "Panel closed" && form.dataset.closed !== "true") {
        board.textContent = "Results board";
      }
      routes = form ? hosts.filter(([, , selector]) => firstAvailable(selector)) : [];
      current.textContent = pageName();
      indexSections();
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
  return { activate, prepare, connect, options };
};
