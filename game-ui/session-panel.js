// Snapshot only the outcome of each list read. No filenames, connection
// details, form values, job IDs or exception text enter this panel.
(() => {
  const el = id => document.getElementById("session-"+id);
  const dialog = el("dialog");
  if (!dialog) return;
  const root = document.documentElement;
  const indicator = document.getElementById("local-signal");
  // Android keeps its top inset until the loaded header confirms a fit.
  // The bridge is one way. A normal browser never supplies a cutout.
  const masthead = document.querySelector(".masthead");
  if (masthead?.querySelector("#phone-connection, #mirror-label")) {
    window.gameCameraHeader = (pixels, left, right, bottom) => {
      const reset = () => {
        root.removeAttribute("data-camera");
        root.style.removeProperty("--camera-left");
        root.style.removeProperty("--camera-safe");
        return false;
      };
      if (![pixels,left,right,bottom].every(Number.isSafeInteger) ||
          !(0 < left && left < right && right < pixels && bottom > 0) ||
          !matchMedia("(orientation: portrait) and (min-height: 600px) and (max-width: 800px)").matches ||
          Math.abs((window.visualViewport?.scale ?? 1)-1) > .01) return reset();
      const scale = document.documentElement.clientWidth / pixels;
      const safe = Math.ceil(bottom * scale);
      const before = Math.floor(left * scale) - 6;
      const after = Math.ceil(right * scale) + 6;
      if (safe > 41 || before < 135 || innerWidth-after < 120) return reset();
      root.style.setProperty("--camera-left", before+"px");
      root.style.setProperty("--camera-safe", (safe + 4)+"px");
      root.setAttribute("data-camera", "");
      const rect = selector => masthead.querySelector(selector).getBoundingClientRect();
      const brand = rect(".brand"), tools = rect(".session-tools"), title = rect(".workspace-title");
      const theme = rect("#theme-switch");
      const labels = masthead.querySelectorAll(".wordmark, .brand p, #phone-connection span, #mirror-label");
      if (brand.left < 0 || brand.right > before || tools.left < after || tools.right > innerWidth ||
          theme.right > innerWidth || (theme.top < safe && theme.left < after) ||
          (theme.top < title.bottom && theme.bottom > title.top && theme.left < title.right + 4) ||
          !title.height || title.top < Math.max(safe + 4, brand.bottom, tools.bottom) ||
          [...labels].some(item => item.scrollWidth > item.clientWidth + 1)) return reset();
      return true;
    };
  }
  const mirror = document.getElementById("mirror-label");
  const sessionName = mirror ? "Desktop session" : "Local session";
  const phone = document.getElementById("phone-connection");
  const phoneOffline = () => phone?.dataset.cpu === "unavailable";
  const offlineHelp = location.port === "4181" ?
    "The separate phone service didn’t respond. You can still open local files, edit and save copies on this phone." :
    "The phone service didn’t respond. You can still open local files, edit and save copies on this phone.";
  const states = {
    idle:"Not checked", loading:"Checking…", ready:"Loaded", slow:"Slow response",
    error:"Unavailable", unsupported:"Not offered", warning:"Needs attention",
  };
  const entries = new Map();
  const retryable = state => state==="slow" || state==="error";
  const localTime = date => {
    const pad = n => String(n).padStart(2,"0");
    return [date.getFullYear(),pad(date.getMonth()+1),pad(date.getDate())].join("-")+" · "+
      [date.getHours(),date.getMinutes(),date.getSeconds()].map(pad).join(":");
  };
  const set = (item,text) => {
    if ((window.gameLocale?.original(item) ?? item.textContent)!==text) item.textContent = text;
  };

  function show(entry) {
    const {row,stamp,label,retry,state,success} = entry;
    row.dataset.state = state;
    if (state !== "loading") entry.needsAttention = retryable(state) || state === "warning";
    const desktop = entries.get("desktop");
    const message = entry===desktop && state==="ready" ? "Connected" :
      entry===desktop && state==="error" ? "Disconnected" :
      state==="error" && success ? "Refresh failed" : states[state];
    set(label,message);
    if (success) {
      const value = localTime(success);
      if (stamp.textContent!==value) {
        stamp.dateTime = success.toISOString();
        stamp.textContent = value;
      }
      stamp.hidden = false;
    }
    if (!retryable(state) && document.activeElement===retry) el("close").focus({preventScroll:true});
    retry.hidden = !retryable(state);
    const items = [...entries.values()];
    const warning = phoneOffline() || items.some(item=>item.needsAttention);
    const pending = items.some(({state})=>state==="loading");
    const status = warning ? "error" : pending ? "loading" : "ready";
    if (indicator.dataset.status!==status) indicator.dataset.status = status;
    set(el("label"),warning ? "Check session" : pending ? "Connecting" : sessionName);
    if (dialog.open) set(el("feedback"),phoneOffline() ? offlineHelp :
      desktop?.needsAttention ? "Mirror is trying to reconnect to the desktop. You can leave this window open." :
      desktop?.state==="loading" ? "Checking the desktop connection…" :
      warning ? "Some information may be out of date." :
      pending ? "Checking local information…" : entries.get("machines").state==="idle" ?
        "The machine list loads when you open Machines." : "Local checks complete.");
  }

  function add(key,name) {
    const row = document.createElement("li");
    row.dataset.read = key;
    const group = document.createElement("div");
    const title = document.createElement("strong");
    title.id = "session-name-"+key;
    title.textContent = name;
    const stamp = document.createElement("time");
    stamp.hidden = true;
    stamp.translate = false;
    group.append(title,stamp);
    const label = document.createElement("span");
    const retry = document.createElement("button");
    retry.type = "button";
    retry.className = "action";
    const action = document.createElement("span");
    action.id = "session-action-"+key;
    action.textContent = "Retry";
    retry.append(action);
    retry.setAttribute("aria-labelledby",action.id+" "+title.id);
    row.append(group,label,retry);
    el("reads").append(row);
    const entry = {row,label,stamp,retry,state:key==="machines" ? "idle" : "loading"};
    entries.set(key,entry);
    retry.onclick = () => {
      if (retryable(entry.state)) entry.reload();
    };
    show(entry);
  }

  add("settings","Model settings");
  add("library","Saved archive");
  add("starts","Run controls");
  add("machines","Machine list");

  if (phone) {
    const updateConnection = () => {
      if (phoneOffline()) phone.setAttribute("aria-description",offlineHelp);
      else phone.removeAttribute("aria-description");
      show(entries.get("settings"));
    };
    new MutationObserver(updateConnection).observe(phone,{attributes:true,attributeFilter:["data-cpu"]});
    updateConnection();
  }

  el("open").onclick = el("home").onclick = () => {
    dialog.showModal();
    show(entries.get("desktop") || entries.get("settings"));
  };
  el("close").onclick = () => dialog.close();

  // Only a validated read can advance its time. The caller may supersede a
  // slow request with another GET. An older callback cannot overwrite it.
  window.gameSession = {
    // Only the Mirror client can supply a live connection. Keep its last
    // successful read independent of the local settings and archive.
    attachDesktop(recheck) {
      if (!mirror || entries.has("desktop")) return;
      add("desktop","Desktop connection");
      const entry = entries.get("desktop");
      el("reads").prepend(entry.row);
      entry.reload = recheck;
      return link => {
        const state = link==="ready" ? "ready" : link==="lost" ? "error" : "loading";
        if (state==="ready") entry.success = new Date();
        // Polls repeat even behind a modal. Refresh the timestamp when
        // visible, without mutating the live region for every heartbeat.
        if (state===entry.state && !dialog.open) return;
        entry.state = state;
        show(entry);
      };
    },
    start(key,reload) {
      const entry = entries.get(key);
      const token = entry.token = {};
      entry.state = "loading";
      entry.reload = reload;
      show(entry);
      return state => {
        if (entry.token!==token) return;
        if (state==="ready" || state==="warning") entry.success = new Date();
        if (state!=="slow") entry.token = null;
        entry.state = state;
        show(entry);
      };
    },
  };

  const memoryKey = "game-ui-display";
  const options = ["contrast","still","clean"];
  const temporary = () => set(el("storage"),"Storage unavailable. Changes apply in this window only.");
  function apply(preferences) {
    for (const key of options) {
      const selected = preferences?.[key]===true;
      el(key).checked = selected;
      root.classList.toggle("display-"+key,selected);
    }
    window.dispatchEvent(new Event("display-preferences"));
  }
  try { apply(JSON.parse(localStorage.getItem(memoryKey))); }
  catch { apply(null); temporary(); }
  for (const key of options) {
    el(key).onchange = () => {
      const preferences = Object.fromEntries(options.map(key=>[key,el(key).checked]));
      apply(preferences);
      try { localStorage.setItem(memoryKey,JSON.stringify(preferences)); }
      catch { temporary(); }
    };
  }
  window.addEventListener("storage",event=>{
    if (event.key!==memoryKey && event.key!==null) return;
    try { apply(JSON.parse(event.newValue)); }
    catch { /* Ignore invalid data from another window. */ }
  });
})();
