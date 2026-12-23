// Each tab owns its own input mode. The workflow review stays in its document.
window.createManualEdits = ({ element, feedback, switchEditView }) => {
  let frame = element("workflow-frame");
  const linked = new WeakSet();
  const steps = element("workflow-steps");
  const slot = element("hotspot-review");
  const sites = element("target-hotspots");
  const hotspots = element("edit-hotspots");
  const highlights = element("edit-highlights");
  const showHotspots = element("hotspot-mode");
  const showHighlights = element("highlight-mode");
  const structure = element("edit-structure");
  const showStructure = element("structure-mode");
  const views = [[showHotspots, hotspots], [showHighlights, highlights], [showStructure, structure]];
  const canMove = typeof slot.moveBefore === "function";
  let selected = null;
  let active = false;
  let form = null;
  let preview = null;
  let workflowTitle = frame.title;
  let reviewScroll = 0;
  let editScroll = 0;

  showHotspots.onclick = () => switchEditView(showHotspots.id);
  showHighlights.onclick = () => switchEditView(showHighlights.id);
  showStructure.onclick = () => element("viewer-edit-structure").click();

  // moveBefore preserves the document, including pending requests, listeners,
  // field state and the embedded canvas. Appending an iframe would reload it.
  function displayReview() {
    const show = Boolean(active && preview && canMove);
    const mounted = frame.parentElement === slot;
    if (show !== mounted) {
      if (mounted) editScroll = frame.contentWindow.scrollY;
      else reviewScroll = frame.contentWindow.scrollY;
      (show ? slot : steps).moveBefore(frame, null);
    }
    if (preview) {
      preview.hidden = canMove && !show;
      form.ownerDocument.documentElement.classList.toggle("manual-review", show);
      if (show !== mounted) frame.contentWindow.scrollTo(0, show ? editScroll : reviewScroll);
    }
    frame.title = show ? "Hotspots · " + workflowTitle : workflowTitle;
  }

  function activate(id, jump) {
    if (id === "edits") {
      const target = jump && element(jump);
      if (target) selected = views.find(([button, body]) => button === target || body.contains(target))?.[1];
      if (selected === structure && !window.StructureEditor?.active) selected = null;
      const visible = selected ?? (frame.hidden ? highlights : hotspots);
      for (const [button, body] of views) {
        body.hidden = visible !== body;
        button.setAttribute("aria-pressed", String(visible === body));
      }
    }
    active = id === "edits" && !hotspots.hidden;
    window.StructureEditor?.setEditing(id === "edits" && !structure.hidden);
    displayReview();
    return active;
  }

  function bind(next) {
    form = next;
    preview = form?.querySelector("[data-hotspot-preview]") ?? null;
    reviewScroll = editScroll = 0;
    if (!form) return;
    const summary = form.querySelector("[data-edit-summary]");
    if (summary) sites.value = summary.dataset.manualEntry || "";
    if (linked.has(form)) return;
    linked.add(form);
    const shortcut = form.querySelector("[data-open-edits]");
    if (shortcut) shortcut.onclick = () => element("workflow-edits").click();
    if (summary) {
      const retry = preview?.querySelector(".hotspot-retry");
      if (retry) {
        const notice = form.ownerDocument.createElement("p");
        notice.className = "notice";
        notice.setAttribute("role", "alert");
        notice.textContent = retry.textContent;
        summary.prepend(notice);
      }
    }
    if (!preview) return;
    // The only place to submit a review is the workflow, even when the
    // embedded page handles Enter as a click on its primary button.
    form.addEventListener("submit", event => {
      if (frame.parentElement !== slot) return;
      event.preventDefault();
      event.stopImmediatePropagation();
    }, true);
    if (!canMove) {
      // Older browsers cannot relocate a live iframe without losing edits.
      // Keep this review reachable at its original position.
      if (summary) summary.hidden = true;
    }
  }

  function connect(next, { open, owner, submitting }) {
    frame = element("workflow-frame");
    if (form !== next) bind(next);
    const name = owner === "longevity" ? "Longevity" : "Disease";
    workflowTitle = name + " workflow";
    const review = Boolean(form?.querySelector('[data-binder-settings="review"]'));
    const setup = !sites.disabled;
    element("hotspot-stage").textContent = !open ? "Next workflow" :
      submitting ? "Submitted" : review ? "Final review" : setup ? name + " setup" : "Read only";
    element("hotspot-context").textContent = !open ? "These settings apply to the next Disease or Longevity workflow." :
      setup ? "Changes update the open " + name + " form immediately." :
      preview && !canMove ? "Open the " + name + " workflow to review hotspots in this browser." :
      preview ? "Review your changes here, then return to " + name + " to continue." :
      review ? "No additional hotspot controls are available for this review." :
      "Manual entry is available on the first workflow page.";
    element("edits-longevity").hidden = open;
    element("hotspot-draft").hidden = !setup && !sites.value;
    element("hotspots-help").hidden = !setup;
    const notice = form?.querySelector("[data-hotspot-error]:not([hidden])");
    const error = (window.gameLocale?.original(notice) ?? notice?.textContent)?.trim();
    feedback("hotspot-status", error || "", Boolean(error));
    sites.setAttribute("aria-invalid", String(Boolean(error)));
    if (!open && selected !== structure) selected = null;
    displayReview();
  }

  return { connect, activate };
};
