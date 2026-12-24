// The standalone app serves its interface from the APK. Its local service
// may predate the desktop copy endpoint. Keep explicit saves in this WebView.
(() => {
  "use strict";
  const limit = 12 * 1024 * 1024;
  const duplicate = "That name already exists. Choose another name.";
  const unavailable = "Device storage is unavailable. Download a copy before leaving the editor.";
  const full = "Device storage is full. Free up space or download a copy.";

  function fileName(name, format) {
    // Match the desktop's portable names, including accents and reserved names.
    const stem = name.trim().normalize("NFC").replace(/\.(?:mmcif|cif|pdb)$/i, "");
    if (!/^[\p{L}\p{N}_ -][\p{L}\p{N}_ .()-]{0,79}$/u.test(stem) ||
        /[ .]$|\.\.|^(?:CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\.|$)/i.test(stem) ||
        new TextEncoder().encode(stem + "." + format).length > 220) {
      throw Error("Use a name of up to 80 letters, numbers, spaces, hyphens or underscores.");
    }
    return stem + "." + format;
  }

  // The index never needs to load coordinate files. Both inserts commit
  // atomically, even if another window saves under the same name.
  function access(stores, mode, run) {
    return new Promise((resolve, reject) => {
      const fail = error => reject(Error(error?.name === "ConstraintError" ? duplicate :
        error?.name === "QuotaExceededError" ? full : unavailable));
      let open, blocked = false;
      try { open = indexedDB.open("human-edited-structures", 1); }
      catch (error) { fail(error); return; }
      open.onblocked = () => { blocked = true; fail(); };
      open.onerror = () => fail(open.error);
      open.onupgradeneeded = () => {
        open.result.createObjectStore("index");
        open.result.createObjectStore("files");
      };
      open.onsuccess = () => {
        const db = open.result;
        try {
          if (blocked) return;
          const tx = db.transaction(stores, mode, {durability: "strict"});
          tx.onabort = () => fail(tx.error);
          let result;
          try { result = run(tx); }
          catch (error) { tx.abort(); fail(error); return; }
          // A successful request can still be followed by a failed commit.
          tx.oncomplete = () => resolve(result?.result);
        } catch (error) {
          fail(error);
        } finally {
          db.close();
        }
      };
    });
  }

  // A new worker owns each backup or review. No file contents go to the
  // main thread during restore. Only a confirmed review can start a write.
  function backupWorker() {
    const bytesLimit = 48 * 1024 * 1024;
    const countLimit = 512;
    const signature = "human.device-copies.v1";
    const invalid = "This file is not a valid H.U.M.A.N backup.";
    const corrupt = "The backup is incomplete or has changed. No copies were added.";
    const capacity = "One backup holds up to 512 copies and 48 MiB. Download individual copies for larger collections.";
    const empty = "There are no saved copies on this device.";
    const conflict = "A copy was saved while you were reviewing this backup. Review the file again.";
    const safeMessages = new Set([invalid, corrupt, capacity, empty, full, unavailable, conflict]);
    const keyOf = row => row.name.toLowerCase();
    let pending;

    async function digest(blob) {
      const bytes = await blob.arrayBuffer();
      const hash = await crypto.subtle.digest("SHA-256", bytes);
      return Array.from(new Uint8Array(hash), n => n.toString(16).padStart(2, "0")).join("");
    }

    function validate(row, seen) {
      if (row === null || typeof row !== "object" || Object.keys(row).length !== 4 ||
          typeof row.name !== "string" || row.name.length > 220 ||
          !["cif", "pdb"].includes(row.format) || typeof row.content !== "string" || !row.content ||
          !Number.isSafeInteger(row.savedAt) || row.savedAt < 0 || row.savedAt > 8640000000000000 ||
          new Blob([row.content]).size > limit || seen.has(keyOf(row))) throw Error(invalid);
      try {
        // Strip exactly the final suffix. The name stem can itself end in .cif.
        if (fileName(row.name, row.format) !== row.name) throw Error(invalid);
      } catch { throw Error(invalid); }
      seen.add(keyOf(row));
    }

    async function backup() {
      const rows = await access("index", "readonly", tx => tx.objectStore("index").getAll(null, countLimit + 1));
      if (!rows.length) throw Error(empty);
      if (rows.length > countLimit) throw Error(capacity);
      // Saved copies are immutable. Read just one at a time, with an upper
      // bound on the serialized file even for heavily escaped UTF-8 text.
      const pieces = ["["], seen = new Set();
      let bytes = 0;
      for (const {name, format, savedAt} of rows) {
        const content = await access("files", "readonly", tx => tx.objectStore("files").get(name.toLowerCase()));
        const row = {name, format, savedAt, content};
        validate(row, seen);
        const piece = new Blob([JSON.stringify(row)]);
        bytes += piece.size;
        if (bytes > bytesLimit) throw Error(capacity);
        if (pieces.length > 1) pieces.push(",");
        pieces.push(piece);
      }
      pieces.push("]");
      const body = new Blob(pieces);
      const header = JSON.stringify({format: signature, sha256: await digest(body)});
      const file = new Blob([header.slice(0, -1), ',"files":', body, "}"], {type: "application/json"});
      if (file.size > bytesLimit) throw Error(capacity);
      return file;
    }

    async function review(file) {
      if (!(file instanceof Blob) || !file.size) throw Error(invalid);
      if (file.size > bytesLimit) throw Error(capacity);
      let data;
      try {
        const raw = new TextDecoder("utf-8", {fatal: true}).decode(await file.arrayBuffer());
        data = JSON.parse(raw);
      } catch { throw Error(invalid); }
      if (data?.format !== signature || Object.keys(data).length !== 3 || !Array.isArray(data.files) ||
          !data.files.length || typeof data.sha256 !== "string" || !/^[a-f0-9]{64}$/.test(data.sha256)) throw Error(invalid);
      if (data.files.length > countLimit) throw Error(capacity);
      const seen = new Set();
      for (const row of data.files) validate(row, seen);
      // This checksum detects accidental corruption. It cannot authenticate
      // a sender. Restore only user-selected files from a trusted source.
      if (await digest(new Blob([JSON.stringify(data.files)])) !== data.sha256) throw Error(corrupt);
      const names = new Set(await access("index", "readonly", tx => tx.objectStore("index").getAllKeys()));
      const rows = [];
      pending = [];
      for (const row of data.files) {
        let status = "new";
        if (names.has(keyOf(row))) {
          const text = await access("files", "readonly", tx => tx.objectStore("files").get(keyOf(row)));
          status = text === row.content ? "same" : "conflict";
        } else pending.push(row);
        rows.push({name: row.name, status});
      }
      return rows;
    }

    async function commit() {
      if (!pending?.length) throw Error(invalid);
      const entries = pending;
      pending = undefined;
      try {
        await access(["index", "files"], "readwrite", tx => {
          for (const {name, format, savedAt, content} of entries) {
            const key = name.toLowerCase();
            tx.objectStore("index").add({name, format, savedAt}, key);
            tx.objectStore("files").add(content, key);
          }
        });
      } catch (error) {
        throw Error(error.message === duplicate ? conflict : error.message);
      }
      return entries.length;
    }

    let phase = "idle";
    self.onmessage = async ({data}) => {
      const action = data?.action;
      if (phase === "idle" ? !["backup", "review"].includes(action) : phase !== "reviewed" || action !== "commit") return;
      phase = "busy";
      try {
        if (action === "backup") self.postMessage({file: await backup()});
        else if (action === "review") {
          const rows = await review(data.file);
          phase = "reviewed";
          self.postMessage({rows});
        } else self.postMessage({added: await commit()});
      } catch (error) {
        self.postMessage({error: safeMessages.has(error.message) ? error.message : unavailable});
      }
    };
  }

  if (typeof document === "undefined") {
    backupWorker();
    return;
  }
  if (!document.getElementById("phone-connection") ||
      !(document.documentElement.hasAttribute("data-phone-cpu") ||
        location.origin === "https://appassets.androidplatform.net")) return;

  function download(file, name) {
    const url = URL.createObjectURL(file);
    const link = document.createElement("a");
    link.href = url;
    link.download = name;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 30000);
  }

  window.deviceStructureCopies = Object.freeze({
    backupDownload(file) {
      const stamp = new Date().toISOString().slice(0,19).replaceAll(":", "-");
      download(file, "HUMAN-copies-" + stamp + "Z.json");
    },
    async download(entry) {
      const text = await entry.read();
      const type = entry.format === "pdb" ? "chemical/x-pdb" : "chemical/x-mmcif";
      download(new Blob([text], {type}), entry.name);
    },
    async save(name, format, content) {
      if (!["cif","pdb"].includes(format) || typeof content !== "string" || !content) {
        throw Error("Choose a name and a supported coordinate format.");
      }
      if (new Blob([content]).size > limit) throw Error("The edited copy exceeds the 12 MiB structure limit.");
      const file = fileName(name, format);
      const key = file.toLowerCase();
      await access(["index", "files"], "readwrite", tx => {
        tx.objectStore("index").add({name: file, format, savedAt: Date.now()}, key);
        tx.objectStore("files").add(content, key);
      });
      return {name: file};
    },
    async list() {
      const rows = await access("index", "readonly", tx => tx.objectStore("index").getAll());
      return rows.sort((a, b) => b.savedAt - a.savedAt).map(({name, format}) => ({
        name, format, category: "edited",
        async read() {
          const text = await access("files", "readonly", tx => tx.objectStore("files").get(name.toLowerCase()));
          if (typeof text !== "string" || !text) throw Error("This copy is no longer available on this device.");
          return text;
        },
      }));
    },
  });
})();
