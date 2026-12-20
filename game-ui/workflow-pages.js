// Route a live workflow by the sections present in the current document.
// Keep one form and one set of native submit buttons, uploaded files and drafts.
window.createWorkflowPages = ({ element, button, navigate, refreshOptions, search }) => {
  const ui = name => element("workflow-" + name);
  const session = ui("session"), current = ui("current"), close = ui("close");
  let frame = ui("frame");
  const destinations = ui("destinations"), back = ui("owner"), jump = ui("jump");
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
  let routes = [];
  let targets = [];
  let menu = [];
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
    ui("outline").hidden = !form;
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
      const anchor = ui("stage").hidden ? frame.id : current.id;
      return [["Workflow", sourceText(current), owner, anchor, targets.map(entry => entry.label).join(" · ")]];
    }
    const labels = { results: "Current results", structures: sourceText(current) };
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
    finder.hidden = !form || destination === "longevity" || destination === "disease";
    for (const [id] of hosts) element(id + "-workflow").hidden = destination !== id;
    back.hidden = !here;
    back.textContent = owner === "longevity" ? "Longevity · 03" : "Disease · 02";
    destinations.replaceChildren();
    for (const [id, label] of routes) {
      if (id === destination || !canMove) continue;
      const link = button(label, () => navigate(id, current.id), "action");
      link.dataset.workflowTab = id;
      destinations.append(link);
      if (id === "results") {
        for (const { label, anchor } of targets) {
          if (anchor) destinations.append(button(label, () => navigate(id, anchor), "action"));
        }
      }
    }
    destinations.hidden = !destinations.childElementCount;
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
    ui("stage").hidden = !form || setup;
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
        ({ routes, targets, menu } = saved);
        current.textContent = saved.title;
      } else {
        const board = form?.querySelector(".screen-board-page > h2");
        if (board && sourceText(board).trim() === "Panel closed" && form.dataset.closed !== "true") {
          board.textContent = "Results board";
        }
        routes = form ? hosts.filter(([, , selector]) => firstAvailable(selector)) : [];
        const title = pageName();
        current.textContent = title;
        indexSections();
        menu = buildOptions();
        if (form) indexes.set(form, { owner, routes, targets, menu, title });
      }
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
