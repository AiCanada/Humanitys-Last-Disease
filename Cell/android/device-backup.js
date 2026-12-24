// Loaded only by the standalone bundle. The archive service, draft history
// and the paired desktop have no role in a device backup or restore.
(() => {
  "use strict";
  if (!window.deviceStructureCopies) return;

  window.mountDeviceBackup = refresh => {
    const el = id => document.getElementById("device-" + id);
    const section = document.createElement("details");
    section.id = "device-backup";
    section.innerHTML = `
      <summary>Back up or restore device copies</summary>
      <p class="input-help">Includes all named copies on this device. Drafts and settings stay out of the backup.</p>
      <p class="input-help">The JSON file is unencrypted. Keep it private and restore only backups you trust.</p>
      <button type="button" id="device-download" class="action">Back up all copies</button>
      <input id="device-file" type="file" hidden accept=".json,application/json" aria-label="Choose a backup">
      <button type="button" id="device-review" class="action" aria-haspopup="dialog" aria-controls="device-preview">Choose a backup</button>
      <p id="device-message" class="feedback" role="status"></p>
      <dialog id="device-preview" aria-labelledby="device-title" aria-describedby="device-note device-tally">
        <h2 id="device-title">Copies in this backup</h2>
        <p class="input-help" id="device-note">Only new copies will be added. Existing files stay unchanged.</p>
        <p id="device-tally"><span>New copies</span> <b id="device-count" translate="no"></b></p>
        <ul id="device-items" tabindex="0" aria-labelledby="device-title"></ul>
        <p id="device-progress" class="feedback" role="status"></p>
        <div>
          <button type="button" id="device-cancel" class="action" autofocus>Cancel</button>
          <button type="button" id="device-confirm" class="action primary">Add new copies</button>
        </div>
      </dialog>`;
    el("copy-status").after(section);

    const file = el("file"), list = el("items"), preview = el("preview"), notice = el("message");
    document.body.append(preview);
    const add = el("confirm"), cancel = el("cancel"), save = el("download"), review = el("review");
    const failed = "Could not read device storage. Close the backup panel and try again.";
    let worker, task;
    function status(message, error = false) {
      notice.dataset.error = String(error);
      notice.textContent = message;
    }

    function finish(message, error = false) {
      const target = task === "backup" ? save : review;
      const refocus = preview.open || section.contains(document.activeElement) || document.activeElement === document.body;
      worker?.terminate();
      worker = task = undefined;
      if (preview.open) preview.close();
      el("progress").textContent = "";
      list.replaceChildren();
      el("count").textContent = "";
      save.disabled = review.disabled = cancel.disabled = false;
      section.removeAttribute("aria-busy");
      status(message, error);
      if (refocus && section.open && section.getClientRects().length) {
        target.focus({preventScroll: true});
        (message ? notice : target).scrollIntoView({block: "nearest"});
      }
    }

    function show(rows) {
      const labels = {new: "New copy", same: "Already saved", conflict: "Different content, skipped"};
      const count = rows.filter(row => row.status === "new").length;
      const items = document.createDocumentFragment();
      for (const row of rows) {
        const li = document.createElement("li");
        const name = document.createElement("bdi"), state = document.createElement("span");
        name.translate = false;
        name.textContent = row.name;
        state.textContent = labels[row.status];
        li.dataset.state = row.status;
        li.append(name, state);
        items.append(li);
      }
      list.replaceChildren(items);
      el("count").textContent = count + " / " + rows.length;
      add.disabled = !count;
      task = "reviewed";
      section.removeAttribute("aria-busy");
      if (!section.open || !section.getClientRects().length || document.querySelector("dialog[open]")) {
        return finish("Choose a backup");
      }
      status("");
      if (!count) el("progress").textContent = "No new copies to add.";
      preview.showModal();
      list.scrollTop = 0;
    }

    function receive({data}) {
      if (data.error) return finish(data.error, true);
      if (data.rows) return show(data.rows);
      if (data.file) {
        try {
          window.deviceStructureCopies.backupDownload(data.file);
          finish("Backup prepared. Check Downloads for the JSON file.");
        } catch { finish("Could not download the backup.", true); }
      } else if (data.added) {
        finish("New copies were added to Edited structures.");
        void refresh();
      } else finish(failed, true);
    }

    function start(action, input) {
      if (task) return;
      save.disabled = review.disabled = true;
      task = action;
      section.setAttribute("aria-busy", "true");
      status(action === "backup" ? "Preparing a local backup…" : "Checking the backup…");
      try {
        worker = new Worker("/device-copies.js");
        worker.onerror = worker.onmessageerror = () => finish(failed, true);
        worker.onmessage = receive;
        worker.postMessage({action, file: input});
      } catch { finish(failed, true); }
    }

    save.onclick = () => start("backup");
    review.onclick = () => file.click();
    file.onchange = () => {
      const input = file.files[0];
      file.value = "";
      if (input) start("review", input);
    };
    cancel.onclick = () => finish("");
    preview.oncancel = event => {
      event.preventDefault();
      if (task !== "commit") finish("");
    };
    add.onclick = () => {
      if (task !== "reviewed" || add.disabled) return;
      task = "commit";
      add.disabled = cancel.disabled = true;
      section.setAttribute("aria-busy", "true");
      el("progress").textContent = "Adding new copies…";
      try { worker.postMessage({action: "commit"}); }
      catch { finish(failed, true); }
    };
    section.ontoggle = () => {
      // Closing a review releases private names and the worker's file bytes.
      // Never interrupt an explicit save or the atomic commit.
      if (!section.open && (task === "review" || task === "reviewed")) finish("");
    };
  };
})();
