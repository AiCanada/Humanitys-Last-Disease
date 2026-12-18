// The launcher owns one session. Both tabs use the same form, files, progress
// stream and history. Only an explicit Search submits the Longevity action.
window.createGameWorkflow = ({
  element, node, button, request, feedback, moveSection, navigate, connectWorkflowSettings, switchView, refreshOptions,
}) => {
  const ui = name => element("workflow-" + name);
  const frame = ui("frame"), recover = ui("recover"), steps = ui("steps"), close = ui("close");
  const diseaseOpen = ui("open"), longevityOpen = element("longevity-open");
  const switchBack = element("longevity-switch-disease"), start = element("longevity-start");
  const evidence = element("longevity-evidence"), attachments = element("longevity-attachments");
  const returns = ["directory", "machine", "power", "report", "model", "edits", "dynamic"].map(id => element(id + "-return"));
  const pages = window.createWorkflowPages?.({ element, button, navigate, refreshOptions });
  const binderSettings = window.createBinderSettings?.({ element, feedback });
  if (!binderSettings) feedback("binder-status", "Restart the Game UI launcher to load Model settings.", true);
  const edits = window.createManualEdits?.({ element, feedback, switchEditView: jump => switchView("edits", jump) });
  const dynamics = window.createDynamicViewer?.({ element, navigate, switchView });
  if (!edits) {
    element("hotspot-mode").disabled = true;
    feedback("workflow-status", "Restart the Game UI launcher to load Manual Edits.", true);
  }
  const uploads = [
    ["target_structure", element("longevity-add-structures")],
    ["structures_csv", element("longevity-add-csv")],
  ];
  let owner = "disease";
  let form = null;
  let shortcut = null;
  let watch;
  let submitting = false;
  let currentUrl = "", sessionId = "";
  let lastDocument = null, pendingSubmit = null;
  const fitSettings = new ResizeObserver(([entry]) => {
    if (owner === "longevity" && shortcut && entry.target === form.ownerDocument.body && entry.contentRect.height) {
      frame.style.height = Math.ceil(entry.contentRect.height) + 2 + "px";
    }
  });

  // The remaining shared settings live in a separate document. Give them
  // the same palette as the current tab without changing the standalone UI.
  function syncTheme() {
    if (!form) return;
    const root = form.ownerDocument.documentElement;
    root.classList.toggle("classic", document.documentElement.classList.contains("classic"));
    const theme = getComputedStyle(document.documentElement);
    for (const name of ["--ink", "--muted", "--line", "--mint", "--soft"]) {
      root.style.setProperty(name, theme.getPropertyValue(name));
    }
  }
  new MutationObserver(syncTheme).observe(document.documentElement, { attributes: true, attributeFilter: ["class"] });

  function mount(id) {
    if (owner === id) return;
    owner = id;
    if (frame.hidden || !pages) moveSection(element(id + "-workflow"), ui("session"));
    frame.title = id === "longevity" ? "Longevity workflow" : "Disease workflow";
  }

  // The file inputs stay in the multipart form. Reusing them keeps a draft
  // intact on tab switches and preserves the server's retained-file controls.
  function fileInput(name) {
    return form?.querySelector('input[type="file"][name="' + name + '"]');
  }
  for (const [name, choose] of uploads) choose.onclick = () => fileInput(name)?.click();

  function renderFiles() {
    attachments.replaceChildren();
    for (const [name, choose] of uploads) {
      const field = fileInput(name);
      choose.disabled = !field || submitting;
      const retained = form.querySelector('[name="clear_' + name + '"]');
      const names = Array.from(field?.files || [], file => file.name);
      if (!names.length && !retained?.checked) {
        const saved = form.querySelectorAll('input[type="hidden"][name="' + name + '"]');
        for (const input of saved) names.push(input.value.split(/[\\/]/).pop());
      }
      if (!names.length) continue;
      const row = node("div", "", "attachment");
      const remove = button("Clear", () => {
        if (field.files.length) {
          field.value = "";
          field.dispatchEvent(new Event("change", { bubbles: true }));
        } else if (retained) retained.click();
      }, "text-button");
      remove.disabled = submitting;
      remove.setAttribute("aria-label", "Clear " + (name === "structures_csv" ? "ID CSV" : "structure files"));
      row.append(node("span", names.join(", ")), remove);
      attachments.append(row);
    }
  }

  function configurePage() {
    const longevity = owner === "longevity";
    const setup = longevity && Boolean(shortcut);
    const canSwitch = Boolean(shortcut) && !submitting;
    const open = !frame.hidden;
    const state = { open, owner, submitting };
    for (const panel of [binderSettings, edits, dynamics]) panel?.connect(form, state);
    fitSettings.disconnect();
    if (setup) fitSettings.observe(form.ownerDocument.body);
    else frame.style.removeProperty("height");
    close.hidden = steps.hidden = !open;
    steps.querySelector("summary").hidden = !setup;
    steps.open = true;
    element("longevity-uploads").hidden = !setup;
    if (!setup) attachments.replaceChildren();
    longevityOpen.hidden = open && longevity;
    element("workflow-longevity").dataset.jump = setup ? "longevity-start" :
      open && longevity ? "workflow-frame" : "longevity-open";
    diseaseOpen.textContent = open && !canSwitch && longevity ? "Return to longevity workflow" : "Open disease workflow";
    longevityOpen.textContent = open && !canSwitch && !longevity ? "Return to disease workflow" : "Open longevity workflow";
    switchBack.hidden = !setup || submitting;
    start.hidden = !setup;
    start.disabled = submitting;
    const destination = open ? owner : "disease";
    const jump = !open ? "workflow-open" : setup ? "longevity-start" : "workflow-frame";
    for (const link of returns) {
      if (link.dataset.open !== destination) {
        link.dataset.open = destination;
        link.textContent = destination === "longevity" ? "Longevity workflow" : "Disease workflow";
      }
      if (link.dataset.jump !== jump) link.dataset.jump = jump;
    }
    // Restore the setup fields before the section menu checks visibility.
    if (shortcut) configureSetup(longevity);
    pages?.connect(form, state);
  }

  function configureSetup(longevity) {
    for (const block of form.querySelectorAll("[data-disease-only]")) block.hidden = longevity;
    for (const field of form.querySelectorAll('[name="disease"], [name="catalog"]')) field.disabled = longevity;
    const proceed = form.querySelector('.page-actions-top > button[type="submit"]:not([name])');
    if (proceed) proceed.hidden = longevity;
    const retry = form.querySelector('[name="longevity_search"]');
    if (!longevity && retry) {
      // Explicitly leaving a retry restores normal Disease validation.
      retry.remove();
      form.elements.catalog.dispatchEvent(new Event("input"));
    }
    form.ownerDocument.documentElement.classList.toggle("longevity-setup", longevity);
    if (longevity) renderFiles();
  }

  function showNotice() {
    const notice = owner === "longevity" && shortcut ? form.querySelector(".notice") : null;
    feedback("workflow-status", notice ? (window.gameLocale?.original(notice) ?? notice.textContent).trim() : "", Boolean(notice));
  }

  function switchSetup(id) {
    if (!shortcut || submitting) return;
    mount(id);
    configurePage();
    showNotice();
    navigate(id, id === "longevity" ? "longevity-start" : "workflow-frame");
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

  function connect() {
    if (frame.hidden) return;
    const page = frame.contentDocument;
    if (page?.URL === "about:blank" || (page && lastDocument === page)) return;
    const borrowed = frame.parentElement !== steps;
    lastDocument = page;
    form = page?.querySelector("form.landing") || null;
    shortcut = form?.querySelector("[data-open-longevity]");
    // Only reset on arrival at setup after a successful explicit restart.
    // The previous document may already have lost its event listeners.
    const fresh = Boolean(shortcut && pendingSubmit?.fresh && !pendingSubmit.event.defaultPrevented);
    pendingSubmit = null;
    if (fresh) binderSettings?.reset();
    submitting = false;
    const template = page?.querySelector("template[data-longevity-evidence]");
    const longevity = template || shortcut?.hasAttribute("data-longevity-retry");
    const follow = longevity && owner === "disease" && !element("disease").hidden;
    if (longevity) mount("longevity");
    renderEvidence(template);
    connectWorkflowSettings(form, true, fresh);
    recover.hidden = Boolean(form);
    configurePage();
    if (follow) navigate("longevity", shortcut ? "longevity-start" : "workflow-current");
    showNotice();
    if (form) labelUploads(page);
    window.gameLocale?.attach(page);
    if (!form) {
      if (borrowed) navigate(owner, recover.id);
      const conflict = page?.querySelector("[data-workflow-conflict]");
      feedback("workflow-status", conflict ?
        "The workflow changed. Your action was not applied. Reload the current step to continue." :
        "The page could not be displayed. Reload the current step to check its status. Unsaved entries may need to be reentered.", true);
      return;
    }
    if (pages) page.documentElement.classList.add("game-workflow");
    const style = page.createElement("link");
    style.rel = "stylesheet";
    style.href = "/workflow.css";
    page.head.append(style);
    syncTheme();
    if (shortcut) {
      shortcut.onclick = () => switchSetup("longevity");
      form.addEventListener("change", event => {
        if (owner === "longevity" && event.target.matches('input[type="file"], input[name^="clear_"]')) renderFiles();
      });
    }
    // Some browsers do not focus clicked buttons. The panel distinguishes
    // explicit navigation from Enter in a text field using the focused button.
    form.addEventListener("click", event => {
      const nav = event.target.closest('button[name="__nav"]');
      if (nav && event.detail > 0) nav.focus({ preventScroll: true });
    }, true);
    form.addEventListener("submit", event => {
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
      const pending = pendingSubmit = { fresh, event };
      setTimeout(() => {
        if (pendingSubmit !== pending) return;
        if (event.defaultPrevented) {
          pendingSubmit = null;
          return;
        }
        submitting = true;
        configurePage();
        if (shortcut && owner === "longevity") feedback("workflow-status", "Waiting for search results…");
      });
    }, true);
  }
  frame.addEventListener("load", connect);

  start.onclick = () => {
    if (!shortcut || submitting || owner !== "longevity") return;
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
    clearInterval(watch);
    watch = undefined;
    lastDocument = null;
    pendingSubmit = null;
    sessionId = currentUrl = "";
    recover.hidden = true;
    frame.hidden = true;
    frame.removeAttribute("src");
    form = shortcut = null;
    submitting = false;
    renderEvidence(null);
    connectWorkflowSettings(null, false);
    mount("disease");
    configurePage();
    feedback("workflow-status", message);
  }

  // Recovery is a new GET of the current page. Never reload a failed POST.
  function loadCurrent() {
    const url = new URL(currentUrl, location.origin);
    if (sessionId) url.searchParams.set("session", sessionId);
    url.searchParams.set("open", String(Date.now()));
    recover.hidden = true;
    frame.src = url.href;
  }
  recover.onclick = () => {
    if (!currentUrl || frame.hidden) return;
    feedback("workflow-status", "Loading the current step…");
    loadCurrent();
  };

  async function open(id) {
    if (!frame.hidden) {
      if (id !== owner && shortcut && !submitting) switchSetup(id);
      else navigate(owner, owner === "longevity" && shortcut ? "longevity-start" : "workflow-frame");
      return;
    }
    mount(id);
    diseaseOpen.disabled = longevityOpen.disabled = true;
    feedback("workflow-status", "Opening the workflow…");
    try {
      const { url, session: id } = await request("/api/workflow", { body: {} });
      if (typeof url !== "string" || !url.startsWith("/workflow/live/")) {
        throw new Error("The workflow did not open. Restart the Game UI launcher and try again.");
      }
      currentUrl = url;
      sessionId = id || "";
      pages?.prepare();
      loadCurrent();
      frame.hidden = false;
      configurePage();
      const timer = watch = setInterval(async () => {
        try {
          const current = await request("/api/workflow");
          if (watch !== timer) return;
          if (!current.running) hide("The workflow has closed.");
          else if (sessionId && current.session !== sessionId) hide("The workflow changed in another window. Reopen to reconnect.");
        } catch { /* A failed status check should leave the form intact. */ }
      }, 3000);
    } catch (error) {
      feedback("workflow-status", error.message, true);
    } finally {
      diseaseOpen.disabled = longevityOpen.disabled = false;
    }
  }
  diseaseOpen.onclick = () => open("disease");
  longevityOpen.onclick = () => open("longevity");
  // A console launch already owns a waiting form. Attach once, without
  // posting any of its fields or starting a second workflow.
  if (document.documentElement.hasAttribute("data-attached-workflow")) {
    window.addEventListener("DOMContentLoaded", () => {
      if (frame.hidden && !diseaseOpen.disabled) void open("disease");
    }, { once: true });
  }
  close.onclick = async () => {
    close.disabled = true;
    const closing = watch;
    try {
      await request("/api/workflow/stop", { body: sessionId ? { session: sessionId } : {} });
      if (closing === watch) hide("The workflow is closed.");
    } catch (error) {
      if (closing !== watch) return;
      if (error.status === 409) hide("The workflow changed in another window. Reopen to reconnect.");
      else feedback("workflow-status", error.message, true);
    } finally {
      close.disabled = false;
    }
  };
  return {
    options: () => pages?.options() || [],
    activate(id, jump) {
      const hotspots = edits?.activate(id, jump);
      dynamics?.activate(id, jump);
      pages?.activate(id, jump);
      return hotspots;
    },
  };
};
