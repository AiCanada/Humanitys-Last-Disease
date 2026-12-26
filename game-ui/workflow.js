// Each workflow keeps its own live document. The active document supplies the
// shared toolbar and editors. Only an explicit Search submits Longevity.
window.createGameWorkflow = ({
  element, node, button, request, feedback, moveSection, navigate, connectWorkflowSettings, switchView, refreshOptions, aiSearch,
  customModels = () => [], resetPageScroll,
}) => {
  const ui = name => element("workflow-" + name);
  const recover = ui("recover"), steps = ui("steps"), close = ui("close");
  const leave = ui("leave");
  let closeIntent;
  let frame = ui("frame");
  const diseaseOpen = ui("open"), longevityOpen = element("longevity-open");
  const switchBack = element("longevity-switch-disease"), start = element("longevity-start");
  const diseaseStart = element("disease-start"), imports = ui("imports"), ids = ui("ids");
  const idsPlaceholder = ids.placeholder;
  const evidence = element("longevity-evidence"), attachments = element("longevity-attachments");
  const returns = ["directory", "machine", "power", "report", "model", "edits", "dynamic"].map(id => element(id + "-return"));
  const search = createLongevitySearch({ element, button, request, aiSearch, customModels });
  const pages = window.createWorkflowPages?.({ element, button, navigate, refreshOptions, search });
  const binderSettings = window.createBinderSettings?.({ element, feedback });
  if (!binderSettings) feedback("binder-status", "Restart the Game UI launcher to load Model settings.", true);
  const edits = window.createManualEdits?.({ element, feedback, switchEditView: jump => switchView("edits", jump) });
  const dynamics = window.createDynamicViewer?.({ element, navigate });
  if (!edits) {
    element("hotspot-mode").disabled = true;
    feedback("workflow-status", "Restart the Game UI launcher to load Manual Edits.", true);
  }
  const uploads = [
    ["target_structure", element("longevity-add-structures")],
    ["structures_csv", element("longevity-add-csv")],
  ];
  const firstPage = { disease: element("disease-intro"), longevity: element("longevity-library") };
  let owner = "disease";
  const attached = document.documentElement.hasAttribute("data-attached-workflow");
  let live = { frame }, parked = null;
  let form = null;
  let shortcut = null;
  let watch;
  const measureFrame = new ResizeObserver(([entry]) => {
    const { width, height } = entry.contentRect;
    if (entry.target === frame && width && height) live.size = { width, height };
  });
  measureFrame.observe(frame);
  // Disease and both setup pages scroll with the outer panel. Measure the
  // body so the frame can shrink too, for example after filtering a list.
  let fitRequest;
  function sizePage(height) {
    if (!height) return;
    const value = Math.ceil(height) + 2 + "px"; // Include the frame border.
    if (frame.style.getPropertyValue("--workflow-height") !== value) {
      frame.style.setProperty("--workflow-height", value);
    }
  }
  const fitPage = new ResizeObserver(([entry]) => {
    if (entry.target !== form?.ownerDocument.body || !entry.contentRect.height) return;
    // Resizing an iframe during a resize delivery can resize the very
    // document being observed. Apply only the last reading, next frame.
    cancelAnimationFrame(fitRequest);
    fitRequest = requestAnimationFrame(() => {
      if (entry.target === frame.contentDocument?.body) sizePage(entry.contentRect.height);
    });
  });

  // The embedded pages already poll for progress. Keep both live readings
  // above the scrolling work area, including the one in a background tab.
  const progressChanges = new MutationObserver(showProgress);
  function watchProgress() {
    progressChanges.disconnect();
    for (const entry of [live, parked]) {
      if (!entry?.url) continue;
      entry.status = entry.frame.contentDocument?.getElementById("run-status");
      if (entry.status) progressChanges.observe(entry.status, {
        subtree: true, childList: true, characterData: true, attributeFilter: ["hidden", "value", "max"],
      });
    }
    showProgress();
  }

  for (const id of ["disease", "longevity"]) {
    element(id + "-progress-link").onclick = () => navigate(id, "workflow-frame");
  }

  function showProgress() {
    for (const id of ["disease", "longevity"]) {
      const entry = owner === id ? live : parked?.owner === id ? parked : null;
      const source = entry?.status;
      const bar = source?.hidden ? null : source?.querySelector("#run-progress:not([hidden])");
      const row = element(id + "-progress");
      row.toggleAttribute("hidden", !entry || Boolean(entry.ended) || (!bar && !entry.waiting));
      if (row.hidden) continue;
      const caption = bar && source.querySelector("#run-status-label");
      const text = (window.gameLocale?.original(caption) ?? caption?.textContent) || "Waiting for a reply…";
      const label = row.querySelector("span");
      if ((window.gameLocale?.original(label) ?? label.textContent) !== text) label.textContent = label.title = text;
      const display = row.querySelector("progress");
      // HTML uses an absent value for indeterminate progress. Its .value
      // getter returns zero in both cases, which can misrepresent a wait.
      if (!bar?.hasAttribute("value")) {
        display.removeAttribute("value");
      } else {
        if (display.max !== bar.max) display.max = bar.max;
        if (!display.hasAttribute("value") || display.value !== bar.value) display.value = bar.value;
      }
    }
  }

  function clearWaiting(entry) {
    clearTimeout(entry.waitTimer);
    entry.waiting = false;
  }

  // The remaining shared settings live in a separate document. Give them
  // the same palette as the current tab without changing the standalone UI.
  function syncTheme() {
    if (!form) return;
    const root = form.ownerDocument.documentElement;
    const modes = ["classic","display-contrast","display-still"].filter(key=>document.documentElement.classList.contains(key));
    const signature = modes.join(" ");
    if (live.themeRoot === root && live.themeSignature === signature) return;
    live.themeRoot = root;
    live.themeSignature = signature;
    for (const name of ["classic","display-contrast","display-still"]) root.classList.toggle(name,modes.includes(name));
    const theme = getComputedStyle(document.documentElement);
    for (const name of ["--ink", "--muted", "--line", "--mint", "--soft"]) {
      root.style.setProperty(name, theme.getPropertyValue(name));
    }
  }
  new MutationObserver(syncTheme).observe(document.documentElement, { attributes: true, attributeFilter: ["class"] });

  function mount(id) {
    if (owner === id) return;
    owner = id;
    if ((frame.hidden && !frame.hasAttribute("src") && !parked) || !pages) {
      ui("session").toggleAttribute("data-longevity", id === "longevity");
      moveSection(element(id + "-workflow"), ui("session"));
    }
    frame.title = id === "longevity" ? "Longevity workflow" : "Disease workflow";
  }

  // The file inputs stay in the multipart form. Reusing them keeps a draft
  // intact on tab switches and preserves the server's retained-file controls.
  function fileInput(name) {
    return form?.querySelector('input[type="file"][name="' + name + '"]');
  }
  for (const [name, choose] of uploads) choose.onclick = () => fileInput(name)?.click();

  function updateSearch() {
    if (!shortcut) return;
    const hasIds = /[^\s,;]/.test(live.ids);
    const hasFiles = attachments.childElementCount > 0;
    // The embedded page normally requires a disease name. As with a CSV
    // import, a list of IDs can stand alone. A catalog still needs a name.
    const { disease, catalog } = form.elements;
    if (owner === "disease") {
      disease.toggleAttribute("required", Boolean(catalog.value.trim()) || !(hasIds || hasFiles));
    }
    diseaseStart.toggleAttribute("disabled", Boolean(live.ended) || live.submitting || !(hasIds || hasFiles));
  }

  ids.oninput = () => {
    if (!shortcut || live.submitting) return;
    live.ids = ids.value;
    syncExitWarning();
    updateSearch();
  };

  // Keep typed IDs on the same validated CSV path as file uploads. Compose
  // the file only at submission so typing and switching never read a file.
  function bindIds(entry) {
    const csv = fileInput("structures_csv");
    const saved = form.querySelector('input[type="hidden"][name="structures_csv"]');
    const previous = entry.postedIds;
    entry.ids = "";
    const savedName = saved?.value.split(/[\\/]/).pop();
    if (previous && (savedName === previous.name ||
        (previous.name === "entered-ids.csv" && /^entered-ids-\d+\.csv$/.test(savedName)))) {
      // A validation retry has retained the combined upload. Restore its
      // editable sources, without appending the same IDs a second time.
      form.elements.clear_structures_csv.checked = true;
      entry.ids = previous.text;
      if (previous.file) {
        const files = new DataTransfer();
        files.items.add(previous.file);
        csv.files = files.files;
      }
    }
    entry.postedIds = null;
    form.elements.catalog.addEventListener("input", () => {
      if (live === entry) updateSearch();
    });
    form.addEventListener("formdata", event => {
      entry.postedIds = null;
      const rows = entry.ids.split(/[\r\n,;\t]+/).map(id => id.trim()).filter(Boolean);
      if (!rows.length) return;
      const file = csv.files[0];
      // The server sanitizes filenames and numbers repeats. Give the new
      // combined CSV a stable name, preserving invalid extensions for validation.
      const name = file && !/\.csv$/i.test(file.name) ? file.name : "entered-ids.csv";
      const lines = rows.map(id => '"' + id.replaceAll('"', '""') + '"').join("\r\n");
      const parts = [file?.size ? file : "Gene ID", "\r\n", lines, "\r\n"];
      event.formData.set("structures_csv", new File(parts, name, { type: "text/csv" }));
      entry.postedIds = { name, file, text: entry.ids };
    });
  }

  function renderFiles() {
    const { submitting } = live;
    attachments.replaceChildren();
    // A checklist supplied by --structures-json is already part of this form.
    const checklist = form.elements.structures_json?.value;
    if (checklist) {
      const row = node("div", "", "attachment");
      row.append(node("span", checklist.split(/[\\/]/).pop()));
      attachments.append(row);
    }
    let savedCsv = false;
    for (const [name, choose] of uploads) {
      const field = fileInput(name);
      choose.disabled = !field || submitting;
      const retained = form.querySelector('[name="clear_' + name + '"]');
      const names = Array.from(field?.files || [], file => file.name);
      if (!names.length && !retained?.checked) {
        const saved = form.querySelectorAll('input[type="hidden"][name="' + name + '"]');
        for (const input of saved) names.push(input.value.split(/[\\/]/).pop());
        if (name === "structures_csv" && saved.length) savedCsv = true;
      }
      if (!names.length) continue;
      const row = node("div", "", "attachment");
      const remove = button("Clear", () => {
        if (field.files.length) {
          field.value = "";
          if (retained) retained.checked = true;
          field.dispatchEvent(new Event("change", { bubbles: true }));
        } else if (retained) retained.click();
      }, "text-button");
      remove.disabled = submitting;
      remove.setAttribute("aria-label", "Clear " + (name === "structures_csv" ? "ID CSV" : "structure files"));
      row.append(node("span", names.join(", ")), remove);
      attachments.append(row);
    }
    ids.disabled = Boolean(submitting || savedCsv);
    ids.placeholder = savedCsv ? "Clear the saved CSV to enter IDs" : idsPlaceholder;
    updateSearch();
  }

  function configurePage() {
    syncExitWarning();
    watchProgress();
    connectionMessage();
    const { submitting = false } = live;
    const longevity = owner === "longevity";
    const setup = longevity && Boolean(shortcut);
    const canSwitch = Boolean(shortcut) && !submitting && !live.ended;
    const open = !frame.hidden;
    const state = { open, owner, submitting, parked: Boolean(parked) };
    for (const panel of [binderSettings, edits, dynamics, search]) panel?.connect(form, state);
    fitPage.disconnect();
    cancelAnimationFrame(fitRequest);
    if (form && (!longevity || shortcut)) fitPage.observe(form.ownerDocument.body);
    else frame.style.removeProperty("--workflow-height");
    close.hidden = steps.hidden = !open;
    steps.querySelector("summary").hidden = !setup;
    steps.open = true;
    element("longevity-uploads").hidden = !setup;
    // Keep each workflow's first-page content in place while its form is parked.
    for (const [id, content] of Object.entries(firstPage)) {
      if (parked?.owner !== id) content.hidden = owner === id && open && !shortcut;
    }
    element("disease-uploads").hidden = longevity || !shortcut;
    if (shortcut) {
      const host = element(owner + "-uploads");
      if (imports.parentElement !== host) host.prepend(imports);
      if (ids.value !== live.ids) ids.value = live.ids;
    } else {
      ids.value = "";
      attachments.replaceChildren();
    }
    const single = attached && open && !canSwitch;
    diseaseOpen.textContent = single && longevity ? "Return to longevity workflow" : "Open disease workflow";
    longevityOpen.textContent = single && !longevity ? "Return to disease workflow" : "Open longevity workflow";
    const opener = form?.querySelector("[data-workflow-open]");
    if (opener) {
      const label = longevity ? "Open longevity workflow" : "Open disease workflow";
      opener.title = opener.lastChild.textContent = label;
    }
    switchBack.hidden = !setup || !canSwitch;
    start.hidden = !setup;
    start.disabled = submitting || Boolean(live.ended);
    const destination = open ? owner : "disease";
    // Return to the settings at the top, even when the search button is below the fold.
    const jump = open ? "workflow-frame" : "workflow-open";
    for (const link of returns) {
      if (link.dataset.open !== destination) {
        link.dataset.open = destination;
        link.textContent = destination === "longevity" ? "Longevity workflow" : "Disease workflow";
      }
      if (link.dataset.jump !== jump) link.dataset.jump = jump;
    }
    // Restore the setup fields before the section menu checks visibility.
    if (shortcut) configureSetup(longevity);
    if (live.ended) disableStaleActions();
    pages?.connect(form, state);
  }

  function configureSetup(longevity) {
    // Once confirmation and PDF settings move out, only Disease fields
    // remain in this section. Keep it out of Longevity's section menu too.
    for (const block of form.querySelectorAll("[data-disease-only], .workflow-options ~ .stack > .panel-disease")) {
      block.hidden = longevity;
    }
    for (const field of form.querySelectorAll('[name="disease"], [name="catalog"]')) field.disabled = longevity;
    const proceed = form.querySelector('.page-actions-top > button[type="submit"]:not([name])');
    if (proceed) proceed.hidden = longevity;
    const search = form.querySelector("[data-longevity-continue]");
    if (search) {
      search.hidden = !longevity;
      search.disabled = start.disabled;
    }
    const retry = form.querySelector('[name="longevity_search"]');
    if (!longevity && retry) {
      // Explicitly leaving a retry restores normal Disease validation.
      retry.remove();
      form.elements.catalog.dispatchEvent(new Event("input"));
    }
    form.ownerDocument.documentElement.classList.toggle("longevity-setup", longevity);
    renderFiles();
  }

  function showNotice() {
    const notice = owner === "longevity" && shortcut ? form.querySelector(".notice") : null;
    feedback("workflow-status", notice ? (window.gameLocale?.original(notice) ?? notice.textContent).trim() : "", Boolean(notice));
  }

  function switchSetup(id) {
    if (!shortcut || live.submitting || live.ended || live.interrupted) return;
    if (live.independent) {
      // The setup shortcut may carry the draft over to an unused tab. A
      // Longevity retry already belongs to its own search and stays there.
      void open(id, !shortcut.hasAttribute("data-longevity-retry"));
      return;
    }
    moveDraft(id);
  }

  function moveDraft(id) {
    mount(id);
    configurePage();
    showNotice();
    navigate(id, "workflow-frame");
  }

  function renderEvidence(template) {
    const previous = evidence.querySelector("[data-longevity-question]")?.value;
    evidence.hidden = !template;
    evidence.replaceChildren();
    if (!template) return;
    // The same escaped, server-rendered study sections also serve the standalone panel.
    evidence.append(document.importNode(template.content, true));
    const question = evidence.querySelector("[data-longevity-question]");
    if (!question) return;
    if (Array.from(question.options).some(option => option.value === previous)) question.value = previous;
    question.onchange = () => {
      for (const group of evidence.querySelectorAll("[data-longevity-reviews]")) {
        group.hidden = group.dataset.longevityReviews !== question.value;
      }
    };
    question.onchange();
  }

  // Keep citation anchors local to this panel. The application hash names the active tab.
  evidence.addEventListener("click", event => {
    const link = event.target.closest('a[href^="#longevity-"]');
    if (!link) return;
    event.preventDefault();
    const target = element(link.getAttribute("href").slice(1));
    if (!target || !evidence.contains(target)) return;
    const papers = evidence.querySelector("#longevity-papers");
    if (papers?.contains(target)) papers.open = true;
    target.tabIndex = -1;
    target.focus({ preventScroll: true });
    target.scrollIntoView({ block: "nearest" });
  });

  // The browser's native file button follows the operating system language.
  // Keep the actual input for keyboard, drop and multipart behavior. Its
  // visual caption follows the workspace language and never edits file names.
  function labelUploads(page) {
    for (const input of page.querySelectorAll('.uploads input[type="file"]')) {
      const row = page.createElement("span");
      row.className = "upload-picker";
      const button = page.createElement("span");
      button.textContent = input.multiple ? "Choose files" : "Choose a file";
      const status = page.createElement("span");
      button.setAttribute("aria-hidden", "true");
      status.setAttribute("aria-hidden", "true");
      function refresh() {
        status.translate = !input.files.length;
        status.textContent = Array.from(input.files, file => file.name).join(", ") || "No file selected";
      }
      input.before(row);
      row.append(input, button, status);
      input.addEventListener("change", refresh);
      input.form?.addEventListener("reset", () => queueMicrotask(refresh));
      refresh();
    }
  }

  // The labels remain the accessible names when the panel only fits icons.
  function toolbarIcon(control, path) {
    const svg = control.ownerDocument.createElementNS("http://www.w3.org/2000/svg", "svg");
    svg.setAttribute("viewBox", "0 0 24 24");
    svg.setAttribute("aria-hidden", "true");
    const line = svg.ownerDocument.createElementNS(svg.namespaceURI, "path");
    line.setAttribute("d", path);
    svg.append(line);
    control.title = control.textContent.trim();
    control.prepend(svg);
  }

  // Move the actual controls once per document. Keep the primary submitter
  // last in the form, as required for Enter and the workflow's busy state.
  function placeWorkflowControls() {
    const title = form.querySelector(":scope > .title-row");
    const nav = title?.querySelector(".step-nav");
    const actions = form.querySelector(":scope > .page-actions-top");
    if (nav && actions) {
      for (const value of ["fresh", "start"]) {
        const control = actions.querySelector('button[name="__nav"][value="' + value + '"]');
        if (control) nav.append(control);
      }
      // The session belongs to the shell. Put its buttons beside this form's
      // native navigation without changing the order of any submit buttons.
      const page = form;
      function sessionButton(name, label, target) {
        const control = page.ownerDocument.createElement("button");
        control.type = "button";
        control.setAttribute(name, "");
        control.textContent = label;
        control.onclick = () => {
          if (page === form && frame.contentDocument === page.ownerDocument) target().click();
        };
        return control;
      }
      const directions = {
        fresh: "M4 4v6h6 M4 10a8 8 0 1 1 1 7",
        start: "M3 11l9-8 9 8 M5 10v10h5v-6h4v6h5V10",
        forward: "M4 12h16 M13 5l7 7-7 7",
        back: "M20 12H4 M11 5l-7 7 7 7",
      };
      for (const control of nav.querySelectorAll("button")) {
        const direction = control.value || control.textContent.trim().toLowerCase();
        const path = directions[direction === "review_selection" ? "back" : direction];
        if (path) toolbarIcon(control, path);
      }
      const opener = sessionButton("data-workflow-open", "Open disease workflow", () => owner === "longevity" ? longevityOpen : diseaseOpen);
      const closer = sessionButton("data-workflow-close", "Close workflow", () => close);
      toolbarIcon(opener, "M3 18V5h7l2 3h8v3 M3 19l3-8h16l-3 8z");
      toolbarIcon(closer, "M6 6l12 12 M18 6L6 18");
      nav.prepend(opener, closer);
      const primary = actions.querySelector(':scope > button[type="submit"]:not([name])');
      if (primary?.textContent.trim() === "Continue" && actions.childElementCount === 1) {
        actions.classList.add("workflow-continue");
        if (shortcut) {
          // Longevity's explicit action is Search structures. Its hidden
          // Disease submitter must never be used, including on a retry.
          const next = sessionButton("data-longevity-continue", "Continue", () => start);
          next.title = "Search structures";
          actions.prepend(next);
        }
      }
    }
    const confirm = form.querySelector('input[type="checkbox"][name="confirm_inference"]')?.closest("label");
    const report = form.querySelector("[data-report-settings]");
    if (!confirm && !report) return;
    const settings = form.ownerDocument.createElement("div");
    settings.className = "workflow-options";
    if (confirm) settings.append(confirm.closest(".ticks") || confirm);
    if (report) settings.append(report);
    if (title) title.after(settings);
    else form.prepend(settings);
  }

  // Keep the original document and FileLists on a passive step change.
  // A top-level reload also drops the parked document and its file inputs.
  // Only ask the browser to warn while one of the two drafts has changes.
  function pendingDraft() {
    return live.hasDraft?.() || parked?.hasDraft?.();
  }
  function warnOnExit(event) {
    if (!pendingDraft()) return;
    event.preventDefault();
    event.returnValue = true;
  }
  function syncExitWarning() {
    if (pendingDraft()) window.addEventListener("beforeunload", warnOnExit);
    else window.removeEventListener("beforeunload", warnOnExit);
  }

  // Stop asking a closing session for updates. A failed close or a
  // successful identity check can resume the same document exactly once.
  function pauseReads(entry, paused) {
    const panel = entry.frame.contentDocument?.querySelector("form.landing");
    if (!panel || (paused ? entry.pausedPanel === panel : !entry.pausedPanel)) return;
    const previous = entry.pausedPanel;
    entry.pausedPanel = paused ? panel : null;
    if (paused || previous === panel) {
      panel.dispatchEvent(new CustomEvent("workflow-polling", {detail: !paused}));
    }
  }

  // Track controls, never copies of their contents. An untouched page or
  // a field that was restored to its initial value should still follow.
  function protectDraft(entry, pageForm, setup) {
    const touched = new Set();
    function track({target}) {
      if (!target.matches('textarea, select, input:not([type="hidden"])')) return;
      // Results shares a form with real draft fields. Inspecting a residue
      // or switching the displayed model changes only the camera preview.
      if (target.matches(".atom-views :is([data-secondary-position], #atom-sample, #atom-representation, #atom-color-mode, .atom-models select)")) return;
      touched.add(target);
      syncExitWarning();
    }
    function changed(control) {
      if (!pageForm.contains(control)) return false;
      if (control.type === "file") return Boolean(control.files.length);
      if (control.type === "checkbox" || control.type === "radio") {
        return control.checked !== control.defaultChecked;
      }
      if (control.tagName === "SELECT") {
        const options = Array.from(control.options);
        const implicitFirst = !control.multiple && !options.some(option => option.defaultSelected);
        return options.some((option, index) => option.selected !== (option.defaultSelected || (implicitFirst && !index)));
      }
      return control.value !== control.defaultValue;
    }
    entry.hasDraft = () => {
      if (entry.frame.contentDocument !== pageForm.ownerDocument) return false;
      if (setup && entry.ids) return true;
      for (const control of touched) if (changed(control)) return true;
      return false;
    };
    syncExitWarning();
    pageForm.addEventListener("input", track, true);
    pageForm.addEventListener("change", track, true);
    pageForm.addEventListener("reset", () => setTimeout(syncExitWarning, 0));
    pageForm.addEventListener("workflow-progress-conflict", () => {
      if ((entry !== live && entry !== parked) || entry.frame.contentDocument !== pageForm.ownerDocument ||
          entry.ended || entry.closing) return;
      pauseReads(entry, true);
      entry.interrupted = true;
      // A parked or hidden page gets the same check when it returns.
      if (entry === live) {
        connectionMessage();
        watchCurrent(true);
      }
    });
    pageForm.addEventListener("workflow-before-replace", event => {
      if ((entry !== live && entry !== parked) || entry.lastDocument !== pageForm.ownerDocument ||
          entry.submitting || entry.closing || (entry.pending && !entry.pending.event.defaultPrevented)) return;
      // Another window can close the session while its last progress
      // response is in flight. Its /closed URL may already be retired.
      // Keep the current document until the user dismisses it, including
      // untouched or parked pages. Ordinary step changes can still follow.
      if (event.detail !== "closed" && !entry.ended && !entry.hasDraft?.()) return;
      event.preventDefault();
      if (!entry.ended) endSession(event.detail === "closed" ? "closed" : "advanced", entry);
    });
  }

  function connect(resuming = false) {
    if (frame.hidden) return;
    const page = frame.contentDocument;
    const same = page && live.lastDocument === page;
    if (page?.URL === "about:blank" || (same && !resuming)) return;
    const borrowed = frame.parentElement !== steps;
    // A new step starts at the top. Returning to an existing draft
    // keeps the panel position saved when switching tabs.
    if (!same && live.lastDocument) resetPageScroll?.(owner);
    live.lastDocument = page;
    form = page?.querySelector("form.landing") || null;
    shortcut = form?.querySelector("[data-open-longevity]");
    // Only reset on arrival at setup after a successful explicit restart.
    // The previous document may already have lost its event listeners.
    const fresh = Boolean(shortcut && live.pending?.fresh && !live.pending.event.defaultPrevented);
    if (!same) {
      if (leave.open) answerClose(false);
      clearWaiting(live);
      live.pausedPanel = null;
      live.hasDraft = null;
      live.pending = null;
      live.submitting = false;
    }
    const reset = fresh || resuming || live.reset;
    live.reset = false;
    if (reset) binderSettings?.reset();
    const template = !same && page?.querySelector("template[data-longevity-evidence]");
    const longevity = template || shortcut?.hasAttribute("data-longevity-retry");
    if (!live.independent && longevity && owner !== "longevity") {
      // A legacy launcher can hand a new Disease window its already-open
      // Longevity form. Only follow an attachment or a later in-form retry.
      if (!attached && !live.connected) {
        hide("Restart the Game UI launcher to open Disease and Longevity separately.");
        return;
      }
    }
    const follow = !live.independent && longevity && owner === "disease" && !element("disease").hidden;
    if (!live.independent && longevity) mount("longevity");
    if (form) live.connected = true;
    if (form && !same) placeWorkflowControls();
    if (shortcut && !same) bindIds(live);
    // Hidden settings remain in the form so edits from the dedicated tabs
    // still take effect. Hide them before building the section menu.
    if (form && !same && (shortcut || owner === "disease")) {
      for (const section of form.querySelectorAll("[data-open-power], [data-machine-settings], [data-structure-directories]")) {
        section.hidden = true;
      }
    }
    if (owner === "longevity" && !same) renderEvidence(template);
    connectWorkflowSettings(form, true, reset);
    recover.hidden = Boolean(form);
    configurePage();
    if (follow) navigate("longevity", shortcut ? "workflow-frame" : "workflow-current");
    showNotice();
    if (form && !same) labelUploads(page);
    window.gameLocale?.attach(page);
    if (!form) {
      if (borrowed) navigate(owner, recover.id);
      const conflict = page?.querySelector("[data-workflow-conflict]");
      feedback("workflow-status", conflict ?
        "The workflow changed. Your action was not applied. Reload the current step to continue." :
        "The page could not be displayed. Reload the current step to check its status. Unsaved entries may need to be reentered.", true);
      return;
    }
    syncTheme();
    if (pages) page.documentElement.classList.add("game-workflow");
    if (!same && !page.head.querySelector("link[data-workflow-style]")) {
      // Compatibility with a launcher still serving the previous shell.
      const style = page.createElement("link");
      style.rel = "stylesheet";
      style.href = "/workflow.css";
      page.head.append(style);
    }
    // Size new and resumed pages before restoring scroll or letting a
    // click land on the controls below the frame. A parked document can
    // finish styling while its observer is detached.
    if (owner !== "longevity" || shortcut) sizePage(page.body.getBoundingClientRect().height);
    if (same) return;
    window.gameViewer?.watchWorkflowScroll?.(page);
    const entry = live;
    protectDraft(entry, form, Boolean(shortcut));
    if (shortcut) {
      shortcut.onclick = () => switchSetup("longevity");
      form.addEventListener("change", event => {
        if (live !== entry) return;
        if (event.target.matches('input[type="file"], input[name^="clear_"]')) renderFiles();
        else updateSearch();
      });
    }
    // Some browsers do not focus clicked buttons. The panel distinguishes
    // explicit navigation from Enter in a text field using the focused button.
    form.addEventListener("click", event => {
      const nav = event.target.closest('button[name="__nav"]');
      if (nav && event.detail > 0) nav.focus({ preventScroll: true });
    }, true);
    form.addEventListener("submit", event => {
      if (live !== entry || entry.submitting || (entry.pending && !entry.pending.event.defaultPrevented) ||
          entry.ended || entry.interrupted || entry.moving || entry.closing) {
        event.preventDefault();
        event.stopImmediatePropagation();
        if (live === entry && (entry.ended || entry.interrupted)) {
          (entry.ended ? release : check).focus({preventScroll: true});
        }
        return;
      }
      if (shortcut && owner === "longevity") {
        // Enter in a shared setup field must not submit Disease's default action.
        const pressed = event.submitter;
        if (!pressed?.name || (pressed.name === "__nav" && page.activeElement !== pressed)) {
          event.preventDefault();
          event.stopImmediatePropagation();
          start.focus();
          return;
        }
      }
      const fresh = event.submitter?.name === "__nav" && event.submitter.value === "fresh" &&
        page.activeElement === event.submitter;
      const pending = entry.pending = { fresh, event };
      setTimeout(() => {
        if (entry.pending !== pending) return;
        if (event.defaultPrevented) {
          entry.pending = null;
          return;
        }
        entry.submitting = true;
        // Fast redirects should not flash a progress bar. Keep a slow POST
        // visible even while this frame is parked behind its sibling.
        entry.waitTimer = setTimeout(() => {
          if (entry.pending !== pending || (live !== entry && parked !== entry)) return;
          entry.waiting = true;
          showProgress();
        }, 450);
        if (live !== entry) return;
        configurePage();
        if (shortcut && owner === "longevity") feedback("workflow-status", "Waiting for search results…");
      });
    }, true);
  }
  function onLoad(event) {
    if (event.target === frame) connect();
    else if (event.target === parked?.frame) {
      clearWaiting(parked);
      if (parked.frame.contentDocument !== parked.lastDocument) parked.hasDraft = null;
      syncExitWarning();
      watchProgress();
    }
  }
  frame.addEventListener("load", onLoad);

  diseaseStart.onclick = () => {
    if (!shortcut || live.submitting || live.ended || owner !== "disease") return;
    form.querySelector('.page-actions-top > button[type="submit"]:not([name])')?.click();
  };

  start.onclick = () => {
    if (!shortcut || live.submitting || live.ended || owner !== "longevity") return;
    // Do not leave a hidden submitter in the form. It would intercept Enter
    // on normal Disease pages. Keep Continue last for the panel's busy handler.
    const action = form.ownerDocument.createElement("button");
    action.type = "submit";
    action.hidden = true;
    action.name = "__action";
    action.value = shortcut.dataset.longevityAction;
    action.formNoValidate = true;
    form.prepend(action);
    try {
      form.requestSubmit(action);
    } finally {
      action.remove();
    }
  };
  switchBack.onclick = () => switchSetup("disease");

  function hide(message) {
    window.gameLocale?.attach(null);
    stopWatch();
    clearWaiting(live);
    live = { frame };
    recover.hidden = true;
    frame.hidden = true;
    frame.removeAttribute("src");
    form = shortcut = null;
    if (owner === "longevity") renderEvidence(null);
    connectWorkflowSettings(null, false);
    if (!parked) mount("disease");
    configurePage();
    feedback("workflow-status", message);
  }

  // Recovery is a new GET of the current page. Never reload a failed POST.
  function loadCurrent() {
    const url = new URL(live.url, location.origin);
    if (live.session) url.searchParams.set("session", live.session);
    url.searchParams.set("open", String(Date.now()));
    recover.hidden = true;
    frame.src = url.href;
  }
  recover.onclick = () => {
    if (!live.url || frame.hidden || live.ended || live.interrupted) return;
    feedback("workflow-status", "Loading the current step…");
    loadCurrent();
  };

  // A failed read is not proof of a closed session. Keep the actual document
  // mounted, including FileLists. Never reopen or replay a form in a retry.
  const connection = ui("connection");
  const check = ui("check");
  const release = ui("release");
  const confirm = ui("confirm");
  const keep = ui("keep");
  const discard = ui("discard");

  function connectionMessage() {
    const hidden = !live.ended && !live.interrupted;
    connection.toggleAttribute("hidden", hidden);
    if (hidden) return;
    const reason = live.confirmDiscard ? "Discard this local draft and its file selections?" :
      live.ended === "closed" ? "The session closed. Copy any unsaved text before closing this draft." :
      live.ended === "changed" ? "The session changed. Copy any unsaved text before closing this draft." :
      live.ended === "advanced" ? "The page changed elsewhere. Copy any unsaved text before closing this draft." :
      live.checking ? "Checking the connection…" : "Connection interrupted. Your draft is still here.";
    for (const [part, text] of [
      [ui("connection-owner"), owner === "longevity" ? "Longevity" : "Disease"],
      [ui("connection-text"), reason],
    ]) {
      if ((window.gameLocale?.original(part) ?? part.textContent) !== text) part.textContent = text;
    }
    check.hidden = Boolean(live.ended);
    check.disabled = Boolean(live.checking);
    release.hidden = !live.ended || Boolean(live.confirmDiscard);
    confirm.hidden = !live.confirmDiscard;
  }

  function confirmDiscard(value) {
    if (!live.ended) return;
    live.confirmDiscard = value;
    connectionMessage();
    (value ? keep : release).focus({preventScroll: true});
  }
  release.onclick = () => confirmDiscard(true);
  keep.onclick = () => confirmDiscard(false);
  discard.onclick = () => {
    if (!live.ended || !live.confirmDiscard) return;
    const opener = owner === "longevity" ? longevityOpen : diseaseOpen;
    hide("The local draft was discarded.");
    opener.focus({preventScroll: true});
  };
  check.onclick = () => {
    if (live.interrupted && !live.ended && !live.checking) watchCurrent(true);
  };

  function stopWatch() {
    if (!watch) return;
    clearTimeout(watch.timer);
    watch.controller?.abort();
    watch.entry.checking = false;
    watch = null;
  }

  function disableStaleActions() {
    // Leave editable fields selectable for copying. A replacement session
    // must never receive the old page's submit or close requests.
    for (const control of form?.querySelectorAll(
      'button[type="submit"], input[type="submit"], [data-longevity-continue], [data-open-longevity]'
    ) || []) control.disabled = true;
    const closer = form?.querySelector("[data-workflow-close]");
    if (closer) closer.title = closer.lastChild.textContent = "Close draft";
    diseaseStart.disabled = start.disabled = true;
    switchBack.hidden = true;
  }

  function endSession(reason, entry = live) {
    clearWaiting(entry);
    pauseReads(entry, true);
    entry.ended = reason;
    entry.interrupted = false;
    if (entry === live) {
      stopWatch();
      disableStaleActions();
      connectionMessage();
      if (leave.open) answerClose(false);
    }
    showProgress();
  }

  // A slow status endpoint must not accumulate overlapping reads. Cancel
  // obsolete reads on owner/visibility changes and check promptly on return.
  function watchCurrent(immediate = false) {
    stopWatch();
    if (!live.url || frame.hidden || document.hidden || live.ended) return;
    const entry = live;
    const current = watch = {entry};
    async function poll() {
      const tab = owner;
      const controller = current.controller = new AbortController();
      const deadline = setTimeout(() => controller.abort(), 8000);
      const valid = () => watch === current && entry === live && owner === tab && !entry.moving && !entry.closing;
      try {
        if (!valid()) return;
        const url = "/api/workflow" + (entry.independent ? "?owner=" + tab : "");
        const status = await request(url, {signal: controller.signal});
        if (!valid()) return;
        if (typeof status?.running !== "boolean" || (status.running && entry.session && !status.session)) {
          throw new Error("Incomplete workflow status");
        }
        if (!status.running || (entry.session && status.session !== entry.session)) {
          endSession(status.running ? "changed" : "closed");
          return;
        }
        entry.interrupted = false;
        pauseReads(entry, false);
      } catch {
        if (valid()) entry.interrupted = true;
      } finally {
        clearTimeout(deadline);
        if (watch === current) {
          current.controller = null;
          entry.checking = false;
          connectionMessage();
          current.timer = setTimeout(poll, 3000);
        }
      }
    }
    if (immediate) {
      entry.checking = entry.interrupted;
      connectionMessage();
      void poll();
    } else current.timer = setTimeout(poll, 3000);
  }
  document.addEventListener("visibilitychange", () => watchCurrent(true));

  // Preserve the parked document and its viewport. Collapsing a long results
  // page to zero width forces a full layout on every trip between tabs.
  function select(id, next) {
    if (leave.open) answerClose(false);
    const previous = live;
    previous.confirmDiscard = false;
    previous.owner = owner;
    measureFrame.disconnect();
    parked = previous.session ? previous : null;
    if (parked) {
      frame.removeAttribute("id");
      frame.inert = true;
      if (previous.size) {
        frame.style.setProperty("--parked-width", previous.size.width + "px");
        frame.style.setProperty("--parked-height", previous.size.height + "px");
      } else frame.hidden = true;
    } else frame.remove();
    live = next;
    frame = next.frame;
    frame.id = "workflow-frame";
    frame.inert = false;
    measureFrame.observe(frame);
    form = shortcut = null;
    mount(id);
    frame.hidden = false;
    recover.hidden = true;
    feedback("workflow-status", "");
    if (frame.hasAttribute("src") && frame.contentDocument?.URL !== "about:blank" &&
        frame.contentDocument?.readyState === "complete") {
      connect(true);
    } else {
      live.reset = true;
      window.gameLocale?.attach(null);
      binderSettings?.reset();
      connectWorkflowSettings(null, true, true);
      configurePage();
    }
    watchCurrent(true);
  }

  async function open(id, transfer) {
    if (diseaseOpen.disabled) return;
    if (parked?.owner === id) {
      navigate(id, "workflow-frame");
      return;
    }
    if (!frame.hidden && (id === owner || attached)) {
      if (id !== owner && shortcut && !live.submitting) switchSetup(id);
      else navigate(owner, "workflow-frame");
      return;
    }
    if (frame.hidden) mount(id);
    const previous = live;
    diseaseOpen.disabled = longevityOpen.disabled = true;
    switchBack.disabled = close.disabled = true;
    feedback("workflow-status", "Opening the workflow…");
    try {
      const body = { owner: id };
      if (transfer) {
        previous.moving = true;
        body.transfer = previous.session;
      }
      const { url, session, owner: opened } = await request("/api/workflow", { body });
      if (typeof url !== "string" || !url.startsWith("/workflow/live/")) {
        throw new Error("The workflow did not open. Restart the Game UI launcher and try again.");
      }
      if (live !== previous) return;
      if (transfer && opened === id && session === previous.session) {
        moveDraft(id);
        return;
      }
      const independent = opened === id;
      if (!frame.hidden) {
        if (!independent || !session || session === live.session) {
          throw new Error("Restart the Game UI launcher to open Disease and Longevity separately.");
        }
        const next = document.createElement("iframe");
        next.hidden = true;
        next.addEventListener("load", onLoad);
        steps.append(next);
        select(id, { frame: next, session, url, independent });
      } else {
        live = { frame, session, url, independent };
        pages?.prepare();
        frame.hidden = false;
        configurePage();
        watchCurrent();
      }
      loadCurrent();
      if (transfer !== undefined || element(id).hidden) navigate(id, "workflow-frame");
    } catch (error) {
      feedback("workflow-status", error.message, true);
    } finally {
      previous.moving = false;
      diseaseOpen.disabled = longevityOpen.disabled = false;
      switchBack.disabled = close.disabled = false;
    }
  }
  diseaseOpen.onclick = () => open("disease");
  longevityOpen.onclick = () => open("longevity");
  // A console launch already owns a waiting form. Attach once, without
  // posting any of its fields or starting a second workflow.
  if (attached) {
    window.addEventListener("DOMContentLoaded", () => {
      if (frame.hidden && !diseaseOpen.disabled) void open("disease");
    }, { once: true });
  }
  // Closing a live session and releasing a detached copy are different
  // decisions. A confirmation belongs only to the page that opened it.
  close.onclick = () => {
    if (leave.open || live.closing) return;
    if (live.ended) return confirmDiscard(true);
    if (!live.hasDraft?.()) return closeSession();
    closeIntent = {entry: live, page: frame.contentDocument};
    ui("leave-title").textContent = owner === "longevity" ?
      "Close the Longevity workflow?" : "Close the Disease workflow?";
    leave.showModal();
  };
  function answerClose(discardChanges) {
    const intent = closeIntent;
    closeIntent = null;
    leave.close();
    if (intent?.entry !== live || intent.page !== frame.contentDocument || live.closing) return;
    if (live.ended) return release.focus({preventScroll: true});
    if (discardChanges) return closeSession();
    form?.querySelector("[data-workflow-close]")?.focus({preventScroll: true});
  }
  leave.addEventListener("cancel", event => {
    event.preventDefault();
    answerClose(false);
  });
  ui("stay").onclick = () => answerClose(false);
  ui("end").onclick = () => answerClose(true);

  async function closeSession() {
    close.disabled = true;
    const closing = live;
    closing.closing = true;
    pauseReads(closing, true);
    try {
      await request("/api/workflow/stop", { body: { owner: live.independent ? owner : "disease", session: live.session } });
      if (closing === live) hide("The workflow is closed.");
      else if (closing === parked) {
        clearWaiting(parked);
        parked.frame.remove();
        firstPage[parked.owner].hidden = false;
        if (parked.owner === "longevity") renderEvidence(null);
        parked = null;
        syncExitWarning();
        watchProgress();
      }
    } catch (error) {
      if (closing !== live && closing !== parked) return;
      if (error.status === 409) endSession("changed", closing);
      else {
        pauseReads(closing, false);
        if (closing === live) feedback("workflow-status", error.message, true);
      }
    } finally {
      closing.closing = false;
      close.disabled = false;
    }
  }
  return {
    options: () => pages?.options() || [],
    activate(id, jump) {
      const hotspots = edits?.activate(id, jump);
      dynamics?.activate(id);
      pages?.activate(id, jump);
      if (parked?.owner === id) select(id, parked);
      return hotspots;
    },
  };
};

// Keep the original checkboxes in the multipart form. Both external pickers
// use the workflow's keyed list and its separate, question-only Grok Bot.
function createLongevitySearch({ element, button, request, aiSearch, customModels }) {
  const power = element("power-llm");
  const lists = [element("ai-llm-models"), element("power-llm-models")];
  const question = element("ai-question"), ask = element("ai-ask");
  const modelNotice = element("ai-model-notice");
  let current = null, busy = false, refresh = 0;
  let sync, place, updateProviders, updateCustom;
  let release;
  window.addEventListener("game-custom-models-changed", () => updateCustom?.());

  // A key can be removed in Power-Ups while this step is open. The server
  // only accepts providers that were listed when it issued the form.
  window.addEventListener("game-providers-changed", async () => {
    const update = updateProviders;
    if (!update) return;
    const revision = ++refresh;
    try {
      const { providers } = await request("/api/ai/providers");
      if (revision === refresh && update === updateProviders) update(new Set(providers.map(provider => provider.id)));
    } catch { /* The workflow rechecks keys on submit. Keep its original list. */ }
  });

  function bind(form) {
    release?.();
    release = null;
    const checkedModels = '[name="model"]:checked, [name="custom_model"]:checked';
    const selected = new Set(Array.from(current?.querySelectorAll(checkedModels) || [], box => box.value));
    current = form;
    sync = place = updateProviders = updateCustom = null;
    modelNotice.hidden = true;
    for (const list of lists) list.replaceChildren();
    power.hidden = !form;
    aiSearch.enableLongevity(Boolean(form));
    question.value = "";
    question.oninput = ask.onclick = null;
    if (!form) return;

    const keyed = form.querySelector(".llm-search");
    const grok = form.querySelector(".llm-grok-bot");
    const original = form.querySelector(".llm-question");
    const submit = form.querySelector('button[name="next"][value="ask"]');
    const rank = form.querySelector('.llm-searches [value="rank"]');
    const rankLabel = rank?.textContent;
    const all = keyed.querySelector('[name="all_models"]');
    const custom = form.querySelector(".llm-custom") || form.ownerDocument.createElement("div");
    custom.className = "llm-custom";
    keyed.after(custom);
    let models = [...keyed.querySelectorAll('[name="model"]')];
    const listedProviders = new Set(models.map(box => box.value.split("|")[0]));
    const groups = [keyed, custom, grok].filter(Boolean);
    const copies = [];
    let registered = new Set();
    updateCustom = () => {
      const items = customModels();
      const next = new Set(items.map(item => item.provider + "|" + item.model));
      for (const box of models) {
        if (registered.has(box.value) && !next.has(box.value)) box.closest("label").remove();
      }
      registered = next;
      const kept = new Set(Array.from(custom.querySelectorAll(":checked"), box => box.value));
      custom.replaceChildren();
      const existing = new Set(models.map(box => box.value));
      for (const item of items) {
        const server = item.provider === "custom";
        const value = server ? item.id : item.provider + "|" + item.model;
        if (!server && (!listedProviders.has(item.provider) || existing.has(value))) continue;
        const label = form.ownerDocument.createElement("label");
        const box = form.ownerDocument.createElement("input");
        box.type = "checkbox";
        box.name = server ? "custom_model" : "model";
        box.value = value;
        box.checked = kept.has(value);
        if (!server) box.dataset.saved = "yes";
        label.translate = false;
        const name = item.label === item.model ? item.model : item.label + " (" + item.model + ")";
        label.append(box, " " + (server ? name + " · " + new URL(item.url).host : item.provider + " " + item.model));
        (server ? custom : keyed).append(label);
      }
      models = [...keyed.querySelectorAll('[name="model"]')];
      copies.length = 0;
      for (const list of lists) list.replaceChildren();
      for (const group of groups) {
        const sources = group.querySelectorAll('input[type="checkbox"]');
        for (const source of sources) if (selected.has(source.value)) source.checked = true;
        for (const list of lists) {
          const copy = document.importNode(group, true);
          copy.hidden = false;
          for (const label of copy.querySelectorAll("label")) label.classList.add("check-line");
          copy.querySelector(".hint")?.classList.add("input-help");
          copy.querySelectorAll('input[type="checkbox"]').forEach((box, index) => {
            const source = sources[index];
            box.onchange = () => { if (source.checked !== box.checked) source.click(); };
            copies.push({ source, box });
          });
          list.append(copy);
        }
      }
      selected.clear();
      sync?.();
    };
    updateCustom();
    const heading = keyed.previousElementSibling;
    const open = button("AI search", aiSearch.openLongevity, "nav");
    const count = document.createElement("span");
    open.append(" · ", count);
    const actions = form.querySelector(".llm-ask-actions");
    if (actions) actions.append(open);
    else keyed.before(open);
    place = destination => {
      const compact = destination === "longevity";
      for (const group of groups) group.hidden = compact;
      if (heading?.matches("h2")) heading.hidden = compact;
      // With no matched studies the shared page uses the generic rank label.
      if (rank && !rank.hasAttribute("aria-busy")) rank.textContent = compact
        ? "Ask selected models to rank structures separately from the longevity studies" : rankLabel;
      open.hidden = !compact;
    };
    place("longevity");

    const readQuestion = () => { question.value = original.value; };
    readQuestion();
    const listeners = new AbortController();
    const { signal } = listeners;
    release = () => {
      listeners.abort();
      open.remove();
      if (rank && !rank.hasAttribute("aria-busy")) rank.textContent = rankLabel;
    };
    original.addEventListener("input", readQuestion, { signal });
    form.querySelector(".llm-add-structures")?.addEventListener("click", readQuestion, { signal });
    question.oninput = () => { original.value = question.value; };
    ask.onclick = () => submit.click();

    // Custom servers require an individual tick, outside the keyed select-all.
    const hasSearchModel = () => models.some(box => box.checked && !box.disabled) || custom.querySelector(":checked");
    function promptForModel() {
      modelNotice.hidden = false;
      aiSearch.openLongevity();
      if (!models.some(box => !box.disabled)) element("ai-power").focus({ preventScroll: true });
    }
    form.addEventListener("submit", event => {
      if (open.hidden || hasSearchModel() ||
          !event.submitter?.matches('.llm-searches [name="next"]:is([value="missing"], [value="rank"])')) return;
      event.preventDefault();
      event.stopImmediatePropagation();
      promptForModel();
    }, { capture: true, signal });

    // The server can also report a key that disappeared after selection.
    const notice = form.querySelector(".llm-searches + .notice");
    if (notice?.textContent.trim() === (window.gameLocale?.original(modelNotice) ?? modelNotice.textContent)) {
      notice.remove();
      if (!hasSearchModel()) promptForModel();
    }

    sync = () => {
      for (const model of models) if (model.disabled) model.checked = false;
      const available = models.filter(box => !box.disabled);
      const checked = available.filter(box => box.checked).length;
      if (hasSearchModel()) modelNotice.hidden = true;
      if (all) all.checked = checked > 0 && checked === available.length;
      for (const { source, box } of copies) {
        box.checked = source.checked;
        box.indeterminate = source === all && checked > 0 && !all.checked;
        box.disabled = busy || source.disabled || (source === all && !available.length);
        box.closest("label").hidden = source.disabled;
      }
      count.textContent = form.querySelectorAll(checkedModels).length + " selected";
      open.disabled = question.readOnly = busy;
      ask.disabled = busy || submit.disabled;
      ask.textContent = submit.hasAttribute("aria-busy") ? "Processing" : "Submit question";
    };
    for (const group of groups) group.addEventListener("change", sync, { signal });
    updateProviders = providers => {
      const listed = new Set();
      for (const model of models) {
        const provider = model.value.split("|")[0];
        listed.add(provider);
        model.disabled = !providers.has(provider);
        model.closest("label").hidden = model.disabled;
      }
      const added = [...providers].some(provider => !provider.startsWith("custom-") && !listed.has(provider));
      for (const list of lists) {
        list.querySelector(".provider-update")?.remove();
        if (!added) continue;
        const note = document.createElement("p");
        note.className = "provider-update input-help";
        note.textContent = "New providers appear the next time you open Choose structures.";
        list.prepend(note);
      }
      sync();
    };
  }

  return {
    place: destination => { if (!power.hidden) place?.(destination); },
    connect(form, { owner, submitting, parked }) {
      // Keep the mirrored model controls and listeners with the parked
      // Longevity form. Rebuilding both lists is costly for large accounts.
      if (current && parked && owner === "disease") {
        power.hidden = true;
        aiSearch.enableLongevity(false);
        return;
      }
      const next = owner === "longevity" && form?.querySelector(".llm-search") &&
        form.querySelector(".llm-question") && form.querySelector('button[name="next"][value="ask"]') ? form : null;
      busy = submitting;
      if (current !== next) bind(next);
      else if (next && power.hidden) {
        power.hidden = false;
        aiSearch.enableLongevity(true);
      }
      sync?.();
    },
  };
}
