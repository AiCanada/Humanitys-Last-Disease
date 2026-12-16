// All report tabs share one saved run. Only its document index is fetched on entry.
(() => {
  const el = id => document.getElementById(id);
  const dialog = el("record-dialog");
  const filter = el("record-filter");
  const form = el("pdf-form");
  const selection = el("pdf-runs");
  const create = el("pdf-create");
  const download = el("pdf-download");
  const labels = {
    screening: "screening", refolding: "refolding or confidence", human: "HUMAN Protocol",
    generation: "generation", pdf: "PDF", dynamics: "dynamics",
  };
  const sections = new Map();
  let runs = [];
  let activeId = "";
  let index;
  let currentTab;
  let lines = [];
  let pdfURL;
  let pending = false;

  function node(tag, text = "", style = "") {
    const item = document.createElement(tag);
    item.textContent = text;
    item.className = style;
    return item;
  }

  function showRecord(title, text) {
    el("record-title").textContent = title;
    filter.value = "";
    lines = text.split("\n");
    el("record-body").textContent = text;
    dialog.showModal();
    el("record-body").scrollTop = 0;
    filter.focus();
  }
  filter.oninput = () => {
    const query = filter.value.trim().toLowerCase();
    el("record-body").textContent = lines.filter(line => line.toLowerCase().includes(query)).join("\n") || "No matches";
  };
  el("record-close").onclick = () => dialog.close();
  dialog.addEventListener("keydown", event => {
    if (event.key === "Escape" && (event.target !== filter || !filter.value)) {
      event.preventDefault();
      dialog.close();
    }
  });
  dialog.onclose = () => { lines = []; el("record-body").textContent = ""; };

  function populate(section) {
    const category = section.dataset.records;
    const select = document.createElement("select");
    const label = node("label", "Saved run", "field");
    label.htmlFor = select.id = category + "-run";
    const note = node("p", "", "feedback");
    note.setAttribute("role", "status");
    const documents = node("div", "", "results");
    section.append(label, select, note, documents);
    select.onchange = () => selectRun(select.value);
    if (category !== "pdf") {
      const input = document.createElement("input");
      input.type = "file";
      input.accept = ".json,.csv,.tsv,.txt";
      const open = node("label", "Open local report", "action file-action");
      open.append(input);
      input.onchange = async () => {
        const file = input.files[0];
        input.value = "";
        if (!file) return;
        if (file.size > 2 * 1024 * 1024) {
          note.textContent = "Local preview supports files up to 2 MiB.";
          return;
        }
        try {
          const text = await file.text();
          const body = /\.json$/i.test(file.name) ? JSON.stringify(JSON.parse(text), null, 2) : text;
          if (currentTab === tab && !dialog.open) showRecord(file.name, body);
        } catch {
          note.textContent = "This local report could not be read.";
        }
      };
      section.append(open);
    }
    const tab = section.closest("[role=tabpanel]").id;
    sections.set(tab, { select, category, documents, note });
  }
  document.querySelectorAll("[data-records]").forEach(populate);

  async function show(tab) {
    currentTab = tab;
    const section = sections.get(tab);
    if (!section) return;
    const { select, category, documents, note } = section;
    documents.replaceChildren();
    select.value = activeId;
    if (!activeId) {
      note.textContent = "No saved run selected.";
      return;
    }
    const runId = activeId;
    const url = "/api/reports/" + runId;
    note.textContent = "Checking saved records…";
    try {
      index ??= fetch(url).then(reply => {
        if (!reply.ok) throw Error();
        return reply.json();
      });
      const request = index;
      const data = await request;
      if (currentTab !== tab || index !== request) return;
      const files = data.reports.filter(item => item.category === category);
      note.textContent = files.length ? "Saved records · " + files.length : "No saved " + labels[category] + " report for this run.";
      const rows = files.map(file => {
        const link = url + "/" + file.id;
        if (category === "pdf") {
          const button = node("a", file.name, "result-button");
          button.href = link;
          button.download = "generation-report.pdf";
          return button;
        }
        const button = node("button", file.name, "result-button");
        button.type = "button";
        button.onclick = async () => {
          button.disabled = true;
          try {
            const response = await fetch(link);
            if (!response.ok) throw Error();
            const body = await response.text();
            if (button.isConnected && currentTab === tab && !dialog.open) showRecord(file.name, body);
          } catch {
            note.textContent = "Could not display the record. Refresh the archive and try again.";
          } finally {
            button.disabled = false;
          }
        };
        return button;
      });
      documents.replaceChildren(...rows);
    } catch {
      if (activeId !== runId) return;
      index = undefined;
      note.textContent = "Records unavailable. Refresh the archive and try again.";
    }
  }

  function checked() {
    return Array.from(selection.querySelectorAll(":checked"), item => item.value);
  }
  function updatePDF() {
    const count = checked().length;
    create.disabled = !count || pending;
    el("pdf-all").disabled = !runs.length || pending;
    el("pdf-all").textContent = count === runs.length ? "Clear all" : "Select all";
    create.textContent = pending ? "Creating PDF…" : "Create PDF report · " + count;
    if (pdfURL) URL.revokeObjectURL(pdfURL);
    pdfURL = undefined;
    download.hidden = true;
    download.removeAttribute("href");
    el("pdf-status").textContent = "";
  }
  el("pdf-all").onclick = () => {
    const next = checked().length !== runs.length;
    for (const box of selection.querySelectorAll("input")) box.checked = next;
    updatePDF();
  };
  form.oninput = updatePDF;
  form.onsubmit = async event => {
    event.preventDefault();
    if (pending || !checked().length) return;
    const body = {
      runs: checked(), title: el("pdf-title").value, review: el("pdf-layout").value === "review",
      benchmarks: el("pdf-benchmarks").checked,
    };
    pending = true;
    updatePDF();
    for (const control of form.elements) control.disabled = true;
    const status = el("pdf-status");
    status.textContent = "Rendering the selected saved runs…";
    try {
      const response = await fetch("/api/pdf", {
        method: "POST", headers: { "Content-Type": "application/json", "X-Game-UI": "1" },
        body: JSON.stringify(body),
      });
      if (!response.ok) throw Error((await response.json()).error);
      const pdf = await response.blob();
      if (pdf.type !== "application/pdf") throw Error("No PDF received.");
      download.href = pdfURL = URL.createObjectURL(pdf);
      download.hidden = false;
      status.textContent = "Report ready · " + Math.ceil(pdf.size / 1024) + " KiB";
      if (currentTab === "pdf") download.focus();
    } catch (error) {
      status.textContent = error.message || "The report could not be created.";
    } finally {
      pending = false;
      for (const control of form.elements) control.disabled = false;
      create.textContent = "Create PDF report · " + checked().length;
      create.disabled = !checked().length;
    }
  };

  function publishRun() {
    window.dispatchEvent(new CustomEvent("game-run"));
  }

  function selectRun(id) {
    if (activeId !== id) {
      activeId = id;
      index = undefined;
      if (!pending && checked().length <= 1) {
        for (const box of selection.querySelectorAll("input")) box.checked = box.value === id;
        updatePDF();
      }
    }
    publishRun();
    void show(currentTab);
  }

  function setLibrary(next) {
    runs = next;
    index = undefined;
    if (!runs.some(run => run.id === activeId)) activeId = runs[0]?.id || "";
    const label = run => [run.disease, run.target, run.name].join(" · ");
    for (const { select } of sections.values()) {
      select.replaceChildren(...runs.map(run => new Option(label(run), run.id)));
      select.disabled = !runs.length;
    }
    const previous = checked();
    selection.replaceChildren(...runs.map(run => {
      const row = node("label", "", "check-line");
      const box = node("input");
      box.type = "checkbox";
      box.value = run.id;
      box.disabled = pending;
      box.checked = previous.length ? previous.includes(run.id) : run.id === activeId;
      row.append(box, node("span", label(run)));
      return row;
    }));
    if (!pending) updatePDF();
    publishRun();
    void show(currentTab);
  }
  window.gameRecords = { setLibrary, selectRun, show, selectedId: () => activeId };
})();
