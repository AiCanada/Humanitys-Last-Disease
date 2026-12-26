// Each accepted job owns one key. A window that finishes a job must never
// rewrite another window's list, or restore a token that it already cleared.
(() => {
  const prefix = "game-start-job:";
  const legacy = "game-start-jobs";
  const valid = token => typeof token === "string" && /^[A-Za-z0-9_-]{1,80}$/.test(token);
  const labelOf = value => {
    const name = typeof value === "string" ? value.trim() : "";
    return name && name.length <= 80 && !/[\\/:<>\x00-\x1f]/.test(name) ? name : "Run";
  };

  function create(scope) {
    const memory = new Map();
    const stores = ["localStorage", "sessionStorage"];
    const available = name => {
      try { return scope[name]; } catch { return null; }
    };
    function entryOf(data) {
      if (!valid(data?.token)) return null;
      const {token, started} = data;
      return {token, label: labelOf(data.label),
        started: Number.isSafeInteger(started) && started > 0 && started < 8640000000000000 ? started : 0};
    }
    function save(data) {
      const entry = entryOf(data);
      if (!entry) return false;
      for (const name of stores) {
        try {
          const store = available(name);
          if (!store) continue;
          store.setItem(prefix + entry.token, JSON.stringify(entry));
          memory.delete(entry.token);
          return name;
        } catch { /* Fall back to the current tab. */ }
      }
      memory.set(entry.token, entry);
      return "memory";
    }
    function stored(store, token) {
      try {
        const row = entryOf(JSON.parse(store?.getItem(prefix + token)));
        return row?.token === token ? row : null;
      } catch { return null; }
    }
    // Older versions kept every job in one record. If quota runs out
    // halfway through migration, leave the remaining entries in that
    // same store. Never replace a newer receipt with its old label.
    function legacyJobs(store) {
      try {
        const raw = store?.getItem(legacy);
        const jobs = raw && JSON.parse(raw)?.jobs;
        if (Array.isArray(jobs)) return {raw,jobs};
      } catch { /* Leave a damaged snapshot intact. */ }
      return {jobs:[]};
    }
    function trimLegacy(store, keep) {
      const {raw,jobs} = legacyJobs(store);
      if (!jobs.length) return;
      try {
        const retained = jobs.filter(keep);
        if (retained.length === jobs.length || raw !== store.getItem(legacy)) return;
        if (retained.length) store.setItem(legacy, JSON.stringify({jobs:retained}));
        else store.removeItem(legacy);
      } catch { /* A read-only snapshot stays intact. */ }
    }
    function remove(token) {
      if (!valid(token)) return;
      memory.delete(token);
      for (const name of stores) {
        const store = available(name);
        trimLegacy(store, job => job?.token !== token);
        try { store?.removeItem(prefix + token); } catch { /* A closed store can be retried on reload. */ }
      }
    }
    function migrate() {
      for (const name of stores) {
        const store = available(name);
        trimLegacy(store, job => {
          const entry = entryOf(job);
          if (!entry) return false;
          if (stored(store,entry.token)) return false;
          for (const destination of stores) {
            const target = available(destination);
            if (target) {
              try {
                if (!stored(target, entry.token)) target.setItem(prefix + entry.token, JSON.stringify(entry));
                return false;
              } catch { /* A tab snapshot can still be moved within that tab. */ }
            }
            if (destination === name) break;
          }
          return true;
        });
      }
    }
    function read() {
      // Recompute where each entry lives on every read. A tab-only entry
      // still needs its warning after reload, even if storage now works.
      const all = new Map();
      for (const name of stores) {
        const store = available(name);
        if (!store) continue;
        try {
          for (let i = 0, size = store.length; i < size; ++i) {
            const key = store.key(i);
            if (!key?.startsWith(prefix)) continue;
            const token = key.slice(prefix.length);
            if (!valid(token) || all.has(token)) continue;
            const data = stored(store, token);
            if (data) all.set(token, {...data, storage:name});
          }
        } catch { /* An in-memory receipt still works when storage is denied. */ }
        for (const job of legacyJobs(store).jobs) {
          const data = entryOf(job);
          if (data && !all.has(data.token)) all.set(data.token, {...data, storage:name});
        }
      }
      for (const [token,data] of memory) if (!all.has(token)) all.set(token, {...data, storage:"memory"});
      return [...all.values()].sort((a, b) => a.started - b.started || a.token.localeCompare(b.token));
    }
    migrate();
    return {read, remove, save, valid, matches: key => key === null || key === legacy || key?.startsWith(prefix)};
  }

  window.gameJobReceipts = create(window);
})();
