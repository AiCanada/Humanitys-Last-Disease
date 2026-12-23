// The standalone app serves its interface from the APK. Its local service
// may predate the desktop copy endpoint. Keep explicit saves in this WebView.
(() => {
  "use strict";
  if (!document.getElementById("phone-connection") ||
      !(document.documentElement.hasAttribute("data-phone-cpu") ||
        location.origin === "https://appassets.androidplatform.net")) return;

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

  window.deviceStructureCopies = Object.freeze({
    async download(entry) {
      const text = await entry.read();
      const type = entry.format === "pdb" ? "chemical/x-pdb" : "chemical/x-mmcif";
      const url = URL.createObjectURL(new Blob([text], {type}));
      const link = document.createElement("a");
      link.href = url;
      link.download = entry.name;
      link.click();
      setTimeout(() => URL.revokeObjectURL(url), 30000);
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
