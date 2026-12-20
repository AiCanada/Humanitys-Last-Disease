// One setup draft spans Power-Ups / Models and Manual Edits via the input's form attribute.
// Research provider defaults in #model-form are saved independently by game.js.
window.createBinderSettings = ({ element, feedback }) => {
  const editor = element("binder-form");
  const setup = element("binder-setup");
  const kind = element("binder-kind");
  const checkpoint = element("modified-checkpoint");
  const sites = element("target-hotspots");
  const clear = element("clear-checkpoint");
  const review = element("review-model");
  const shortcut = element("workflow-model");
  const setupFields = [kind, checkpoint, sites];
  const sitePlaceholder = sites.placeholder;
  const pathPlaceholder = checkpoint.placeholder;
  const edited = new Set();
  let section = null;
  let boundForm = null;
  let sawSetup = false;

  function summary() {
    clear.hidden = setup.disabled || !checkpoint.value;
    if (!section) return;
    const text = section.querySelector("[data-binder-summary]");
    if (section.dataset.binderSettings === "review") {
      const selected = review.selectedOptions[0];
      text.textContent = window.gameLocale?.original(selected) ?? selected.text;
    } else {
      const parts = [kind.value, checkpoint.value.trim() ? "Modified checkpoint supplied" : "Original release"];
      if (sites.value.trim()) parts.push("Custom hotspots");
      text.textContent = parts.join(" · ");
    }
  }

  function update(field) {
    if (field.matches(":disabled")) return;
    if (field === checkpoint && field.value.includes("\n")) field.value = field.value.replaceAll("\n", "");
    if (field !== review) edited.add(field.name);
    if (section) {
      const posted = section.querySelector('[name="' + field.name + '"]');
      if (posted) posted.value = field.value;
      const notice = section.querySelector(field === sites ? "[data-hotspot-error]" : "[data-binder-error]");
      if (notice) {
        notice.hidden = true;
        if (field === sites) sites.setAttribute("aria-invalid", "false");
        feedback(field === sites ? "hotspot-status" : "binder-status", "");
        if (element("workflow-status").textContent === notice.textContent.trim()) feedback("workflow-status", "");
      }
    }
    summary();
  }

  editor.addEventListener("submit", event => event.preventDefault());
  for (const field of [...setupFields, review]) {
    field.addEventListener("input", () => update(field));
    field.addEventListener("change", () => update(field));
  }
  checkpoint.addEventListener("keydown", event => {
    if (event.key === "Enter" && !event.isComposing) event.preventDefault();
  });
  clear.onclick = () => {
    checkpoint.value = "";
    update(checkpoint);
    checkpoint.focus();
  };

  function reset() {
    edited.clear();
    editor.reset();
    sawSetup = false;
  }

  function bind(workflow, next) {
    boundForm = workflow;
    section = next;
    if (!section) return;
    section.querySelector("[data-open-model]").onclick = () => shortcut.click();
    if (section.dataset.binderSettings === "setup") {
      sawSetup = true;
      // Only override fields actually edited before opening this document.
      // A single change must not replace the other launcher-supplied defaults.
      for (const field of setupFields) {
        const posted = section.querySelector('[name="' + field.name + '"]');
        if (edited.has(field.name)) posted.value = field.value;
        else field.value = posted.value;
      }
    } else {
      // Availability and any previous review choice come from this page.
      review.value = section.querySelector('[name="generate_with"]').value;
    }
  }

  function connect(workflow, { open, owner, submitting }) {
    const next = workflow?.querySelector("[data-binder-settings]") ?? null;
    if (!open) reset();
    if (workflow !== boundForm) bind(workflow, next);
    const mode = section?.dataset.binderSettings;
    const atReview = mode === "review";
    const available = section?.dataset.modifiedAvailable === "true";
    const name = owner === "longevity" ? "Longevity" : "Disease";
    setup.disabled = submitting || (open && mode !== "setup");
    sites.disabled = setup.disabled;
    setup.hidden = open && !sawSetup && mode !== "setup";
    sites.placeholder = setup.disabled ? "None entered" : sitePlaceholder;
    checkpoint.placeholder = setup.disabled ? "None supplied" : pathPlaceholder;
    element("model-review").hidden = !atReview;
    review.querySelector('[value="modified"]').disabled = !available;
    review.disabled = submitting || !atReview || !available;
    element("model-longevity").hidden = open;
    shortcut.dataset.jump = !setup.disabled ? "binder-kind" : !review.disabled ? "review-model" : "binder-title";
    element("edits-model").dataset.jump = shortcut.dataset.jump;
    element("workflow-edits").dataset.jump = element("binder-edits").dataset.jump =
      sites.disabled ? "hotspot-title" : "target-hotspots";
    element("binder-stage").textContent = !open ? "Next workflow" :
      submitting ? "Submitted" : atReview ? "Final review" : mode === "setup" ? name + " setup" : "Read only";
    element("binder-context").textContent = !open ? "These settings apply to the next Disease or Longevity workflow." :
      !setup.disabled ? "Changes update the open " + name + " form immediately." :
      atReview ? "Review the model for this " + name + " workflow. Setup fields are locked." :
        "These fields can be edited on the first workflow page.";
    element("review-model-help").textContent = available ? "One model is used for this workflow." :
      "Only the original release is available for this workflow.";
    const notice = section?.querySelector("[data-binder-error]:not([hidden])");
    const error = (window.gameLocale?.original(notice) ?? notice?.textContent)?.trim();
    const missing = atReview && sawSetup && checkpoint.value.trim() && !available;
    feedback("binder-status", error || (missing ? "The workflow could not use the supplied checkpoint." : ""),
      Boolean(error || missing));
    summary();
  }

  setup.disabled = false;
  return { connect, reset };
};
