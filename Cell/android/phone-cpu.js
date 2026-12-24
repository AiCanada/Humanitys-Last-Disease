// Shared by the independent Android app and the on-device iPhone guest.
(() => {
  const connection = document.getElementById("phone-connection");
  if (!connection || !["http://127.0.0.1:4181", "http://127.0.0.1:4184"].includes(location.origin)) return;
  document.documentElement.setAttribute("data-phone-cpu", "");
  const where = document.getElementById("machine-where");
  for (const option of Array.from(where.options)) if (option.value !== "local") option.remove();
  document.getElementById("machine-remotes").hidden = true;
  document.getElementById("machine-remote-workers").closest(".machine-workers").hidden = true;
  // Restore only a known panel. Never save requests, form entries, or file pickers.
  const tabKey = "human.phone.lastTab";
  const tabs = document.getElementById("tabs");
  const controls = Array.from(tabs.querySelectorAll('[role="tab"]'), item => item.getAttribute("aria-controls"));
  try {
    const stored = localStorage.getItem(tabKey);
    if (!location.hash && stored && controls.includes(stored)) {
      history.replaceState(history.state, "", "#" + stored);
    }
  } catch { /* Private browsing may disable storage. */ }
  new MutationObserver(() => {
    const selected = tabs.querySelector('[role="tab"][aria-selected="true"]')?.getAttribute("aria-controls");
    if (selected && controls.includes(selected)) {
      try { localStorage.setItem(tabKey, selected); } catch { /* Ephemeral workspace. */ }
    }
  }).observe(tabs, {subtree: true, attributes: true, attributeFilter: ["aria-selected"]});
  if (connection.getAttribute("href") === "#machines") {
    connection.addEventListener("click", event => {
      event.preventDefault();
      const tab = document.getElementById("tab-machines");
      if (tab.getAttribute("aria-selected") === "true") return;
      const pick = tab.getAttribute("aria-expanded") === "true" &&
        document.querySelector('.window-pick[aria-controls="machines"]');
      (pick || tab).click();
    });
  }
  const label = document.createElement("span");
  label.translate = false;
  label.lang = "en";
  label.textContent = "Cell CPU";
  connection.replaceChildren(label);
  function connectionStatus(available) {
    const state = available == null ? "checking" : available ? "ready" : "unavailable";
    if (connection.dataset.cpu === state) return;
    connection.dataset.cpu = state;
    connection.title = state === "checking" ? "Checking phone service…" :
      available ? "Phone CPU connection" : "Phone CPU engine unavailable";
    connection.setAttribute("aria-label", state === "checking" ? "Cell CPU · Checking" :
      available ? "Cell CPU" : "Cell CPU · Unavailable");
  }
  // The packaged viewer can open even if the phone service is offline.
  connectionStatus(null);

  const panel = document.getElementById("phone-cpu-test");
  const run = document.getElementById("phone-cpu-run");
  const residues = document.getElementById("phone-cpu-residues");
  const status = document.getElementById("phone-cpu-status");
  const result = document.getElementById("phone-cpu-result");
  const profile = document.getElementById("phone-cpu-profile");
  const check = document.getElementById("phone-tools-check");
  const tools = document.getElementById("phone-tools");
  let current;
  let timer;
  let viewerError;

  async function request(path, options) {
    const response = await fetch(path, {cache: "no-store", ...options});
    const data = await response.json();
    if (!response.ok) throw Error(data.error || "Phone CPU engine unavailable.");
    return data;
  }

  check.addEventListener("click", async () => {
    if (check.disabled) return;
    check.disabled = true;
    tools.hidden = false;
    tools.textContent = "Checking local software and model files…";
    try {
      const inventory = await request("/api/phone-engine/tools");
      const contents = document.createDocumentFragment();
      for (const [key, title] of [["screens", "Screens"], ["refolds", "Refolding"], ["validation", "Validation"]]) {
        const rows = inventory[key];
        if (!Array.isArray(rows)) throw Error("Tool list unavailable.");
        const group = document.createElement("details");
        const heading = document.createElement("summary");
        const count = rows.filter(item => item.installed === true).length;
        heading.textContent = title + " · " + count + "/" + rows.length + " installed";
        group.append(heading);
        for (const item of rows) {
          const line = document.createElement("div");
          const state = document.createElement("span");
          state.textContent = item.installed === true ? "Installed" : item.installed === false ? "Missing" : "Unchecked";
          state.dataset.available = String(item.installed === true);
          line.append(item.label, state);
          group.append(line);
        }
        contents.append(group);
      }
      const note = document.createElement("p");
      note.textContent = "This checks installation only. Select a saved run to see which tools apply.";
      tools.replaceChildren(contents, note);
    } catch {
      tools.textContent = "The phone couldn’t check installed tools. Try again when the engine is ready.";
    } finally {
      check.disabled = false;
    }
  });

  function showProfile(data) {
    const test = data.test;
    const done = test.state === "complete";
    profile.hidden = !done && test.state !== "running";
    if (profile.hidden) return;
    const seconds = test.elapsedSeconds || 0;
    const rows = [
      ["Processor", data.architecture === "aarch64" ? "ARM64 CPU" : data.architecture + " CPU"],
      ["CPU threads", data.threads],
      [done ? "Generation time" : "Elapsed time", Math.floor(seconds / 60) + " min " + seconds % 60 + " sec"],
      ["Generated structure", done ? test.residues + " residues, " + test.atoms + " atoms" : "Running"],
      ["Verification", done ? "Passed" : "Pending"],
    ];
    for (const [key, label] of [["sampledRssKiB", "Highest sampled memory"], ["peakRssKiB", "Peak memory (OS)"]]) {
      if (test[key] > 0) rows.push([label, (test[key] / 1048576).toFixed(2) + " GiB"]);
    }
    profile.querySelector("tbody").replaceChildren(...rows.map(([name, value]) => {
      const line = document.createElement("tr");
      const label = document.createElement("th");
      label.scope = "row";
      label.textContent = name;
      const result = document.createElement("td");
      result.textContent = value;
      line.append(label, result);
      return line;
    }));
  }

  function show(data) {
    if (data.mode !== "phone-cpu" || !data.test) throw Error("Phone CPU engine unavailable.");
    connectionStatus(Number.isSafeInteger(data.threads) && data.threads > 0 &&
      ["idle", "running", "complete", "failed"].includes(data.test.state));
    clearTimeout(timer);
    current = data.test;
    panel.hidden = false;
    showProfile(data);
    run.disabled = current.state === "running";
    residues.disabled = current.state === "running";
    result.hidden = current.state !== "complete";
    status.dataset.error = String(current.state === "failed");
    if (current.state === "running") {
      const seconds = current.elapsedSeconds || 0;
      residues.value = String(current.requestedResidues || 100);
      status.textContent = `Running · ${residues.value} residues · ${Math.floor(seconds / 60)}m ${seconds % 60}s`;
    } else if (current.state === "complete") {
      status.textContent = `Complete · ${current.residues} residues · ${current.atoms} atoms`;
      if (viewerError?.sampleId === current.sampleId) {
        status.dataset.error = "true";
        status.textContent += " · " + viewerError.message;
      }
    } else if (current.state === "failed") {
      status.textContent = current.message || "The generation test failed.";
    } else {
      status.textContent = `Ready · ${data.threads} CPU threads`;
    }
    timer = setTimeout(refresh, current.state === "running" ? 5000 : 15000);
  }

  async function refresh() {
    // The dot can report an overdue read without cancelling or replaying work.
    const overdue = setTimeout(() => connectionStatus(false), 7000);
    try {
      show(await request("/api/phone-engine"));
    } catch (error) {
      connectionStatus(false);
      panel.hidden = false;
      result.hidden = true;
      profile.hidden = true;
      run.disabled = true;
      residues.disabled = true;
      status.dataset.error = "true";
      status.textContent = "The phone service didn’t respond. You can still open local files, edit and save copies on this phone.";
      timer = setTimeout(refresh, 5000);
    } finally {
      clearTimeout(overdue);
    }
  }

  run.addEventListener("click", async () => {
    run.disabled = true;
    residues.disabled = true;
    try {
      show(await request("/api/phone-engine/test", {
        method: "POST", headers: {"Content-Type": "application/json", "X-Game-UI": "1"},
        body: JSON.stringify({residues: Number(residues.value)}),
      }));
    } catch (error) {
      status.dataset.error = "true";
      status.textContent = error.message;
      run.disabled = false;
      residues.disabled = false;
    }
  });

  result.addEventListener("click", async () => {
    if (current?.state !== "complete") return;
    const sample = current;
    viewerError = null;
    result.disabled = true;
    try {
      await request("/api/library");
      const response = await fetch("/api/structure/" + encodeURIComponent(sample.sampleId), {cache: "no-store"});
      if (!response.ok) throw Error("Could not open the completed structure.");
      await window.gameViewer.load(await response.text(), "cif", sample.sampleName);
    } catch (error) {
      viewerError = {sampleId: sample.sampleId, message: error.message};
      status.dataset.error = "true";
      status.textContent = error.message;
    } finally {
      result.disabled = false;
    }
  });

  void refresh();
})();
