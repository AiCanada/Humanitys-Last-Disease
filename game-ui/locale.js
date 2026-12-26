// Localize presentation only. Keep the original text on the node's lifetime,
// never in the submitted form, search history or browser storage.
(() => {
  const key = "human-ui-language";
  const controls = document.getElementById("language-switch");
  const error = document.getElementById("language-error");
  // Standalone Results shares the editor and the locale renderer. An
  // embedded Results page is already observed by its enclosing workspace.
  const standalone = !controls;
  if (standalone && window.parent !== window) return;
  // This first deferred script can apply the saved appearance while the
  // large viewer bundle is still loading. The workspace later wires the
  // controls, rechecking width so a resize during loading also takes effect.
  if (!standalone) {
    const workspace = document.getElementById("workspace");
    if (workspace && matchMedia("(max-width: 1130px)").matches) workspace.dataset.rail = "compact";
    try {
      document.documentElement.classList.toggle("classic", localStorage.getItem("game-ui-theme") === "classic");
    } catch { /* Storage is optional. */ }
  }
  // A modal makes the masthead inert. Keep the switch available without
  // closing a preview or discarding a value in the key editor.
  const switches = controls ? [controls] : [];
  const notices = error ? [error] : [];
  for (const heading of standalone ? [] : document.querySelectorAll("dialog .panel-head h2")) {
    const group = controls.cloneNode(true);
    group.removeAttribute("id");
    // Keep each modal's language names local, even while the masthead is inert.
    for (const button of group.querySelectorAll("button[aria-labelledby]")) {
      const labels = [...button.querySelectorAll("[id]")];
      for (const label of labels) label.id += "-" + switches.length;
      button.setAttribute("aria-labelledby", labels.map(label => label.id).join(" "));
    }
    heading.after(group);
    switches.push(group);
    const notice = error.cloneNode(true);
    notice.removeAttribute("id");
    notice.className = "feedback";
    notice.dataset.error = "true";
    heading.closest("dialog").querySelector(".panel-content").prepend(notice);
    notices.push(notice);
  }
  const textSources = new WeakMap();
  const attributeSources = new WeakMap();
  const attributes = ["title", "aria-label", "aria-description", "aria-valuetext", "placeholder", "alt", "label", "data-count"];
  const ignore = [
    "[translate=no]", "[contenteditable]", "script", "style", "noscript", "pre:not([data-ui-notice])", "code", "kbd",
    "svg > *", "#ai-answer", "#record-grid table", "#record-file option", "#record-print-document",
    "#output-entries .output-entry span", "#directory-reports", "#local-file option:not([hidden])", "#machine-path", "#machine-files bdi",
    "#scope-name", ".host-list li", ".prior-reply", ".llm-results",
    ".llm-review", "#longevity-papers li", "#longevity-papers .comparison", ".attachment span", "#mark-list",
    "#model-fields option", ".provider option",
    "#key-model option:not([value=''])", "#ai-provider option:not([value=''])",
    "#ai-message-choice option[value^='saved:']",
  ].join(",");
  let language = "en";
  let choice = 0;
  let ready;
  let dictionary;
  let embedded;
  const patterns = [];
  const multiSentence = [];
  const first = new Set(), last = new Set(), buckets = new Map();
  const tokens = /\{(\d+)\}/g;

  function prepare(catalog) {
    if (!catalog || typeof catalog !== "object" || catalog.Home !== "Accueil") throw new Error("Invalid catalog");
    dictionary = new Map(Object.entries(catalog));
    for (const [phrase, translation] of dictionary) {
      if (!phrase.includes("{")) continue;
      const parts = phrase.split(tokens);
      if (parts.length === 1) continue;
      const prefix = parts[0], suffix = parts.at(-1);
      if (prefix) first.add(prefix[0]);
      if (suffix) last.add(suffix.at(-1));
      patterns.push({ phrase, parts, prefix, suffix, translation, weight: phrase.replace(tokens, "").length });
    }
    patterns.sort((a, b) => b.weight - a.weight);
    multiSentence.push(...patterns.filter(entry => /[.?!] /.test(entry.phrase)));
  }

  // Retain the most-specific-first order, including templates with no
  // literal prefix or suffix. Only characters from the catalog become keys.
  function candidatesFor(text) {
    const a = first.has(text[0]) ? text[0] : "";
    const b = last.has(text.at(-1)) ? text.at(-1) : "";
    const key = a + ":" + b;
    if (!buckets.has(key)) buckets.set(key, patterns.filter(({prefix, suffix}) =>
      (!prefix || prefix[0] === a) && (!suffix || suffix.at(-1) === b)));
    return buckets.get(key);
  }

  // Match literal delimiters, with a bounded linear scan of variable inserts.
  // Never interpret a filename, caption or catalog entry as markup or a regex.
  const number = /^[\d,. \u00a0\u202f]+$/;
  const actionResult = /^\{0\} (?:finished|did not start|was not started|The text is in home-results)/;
  function interpolate(text, depth = 0, candidates = candidatesFor(text)) {
    for (const { phrase, parts, prefix, suffix, translation } of candidates) {
      if (!text.startsWith(prefix) || !text.endsWith(suffix)) continue;
      const values = [];
      let at = parts[0].length;
      for (let i = 1; i < parts.length; i += 2) {
        const end = i === parts.length - 2 ? text.length - parts[i + 1].length : text.indexOf(parts[i + 1], at);
        if (end <= at) { at = -1; break; }
        values[parts[i]] = text.slice(at, end);
        at = end + parts[i + 1].length;
      }
      if (at !== text.length) continue;
      // Do not let one counter consume the adjacent status or a file name.
      if (parts[0] === "" && /^ (?:atoms?|files?|folders?|match(?:es|ed)?|saved|active|indexed|of|shown|ready|logical CPUs?|B|KiB|MiB|GiB|TiB)\b/.test(parts[2])
          && !number.test(values[0])) continue;
      if (/^(?:Local|Frame|Model|Sample|Design) \{0\}$/.test(phrase) && !number.test(values[0])) continue;
      if (candidates === multiSentence && values.some(value => /[.?!] /.test(value))) continue;
      if (values.some(value => value.includes(" · ")) &&
          !/^(?:Selected[ :]|Open in tab ·|Select |Folder |Parent folder |File |Viewing |Download |Start · |End · )/.test(phrase)) continue;
      return translation.replace(tokens, (_, index) => {
        const value = values[index];
        // Translate nested UI captions only. Keep user and file data verbatim.
        if (depth < 2 && /^(Bring |Close |Open in tab |Refresh |View |Save |Saved run · |Local report · |(?:Method reference|Evidence source|Validation source) for )/.test(parts[0])) {
          return dictionary.get(value) ?? interpolate(value, depth + 1) ?? value;
        }
        if (phrase.startsWith("The run folder needs a file named ")) return value.replaceAll(" or ", " ou ");
        // Convert decimal points only in numeric values rendered by the UI.
        if (number.test(value) && (
          (index === "0" && (/^\{0\} (?:B|KiB|MiB|GiB|TiB)$/.test(phrase) || phrase === "{0}% passed" ||
            phrase === "{0}× · Pan with two fingers")) ||
          (index === "2" && phrase.startsWith("{0}/{1} passed (")) ||
          (phrase.startsWith("MP4 ready · ") && (index === "0" || index === "3"))
        )) return value.replace(".", ",");
        if (actionResult.test(phrase)) {
          if (depth < 2 && index === "0") return dictionary.get(value) ?? interpolate(value, depth + 1) ?? value;
          // Known service notices can follow a status. Do not reinterpret a status code.
          return parts.at(-2) === index && !phrase.endsWith(".") ? dictionary.get(value) ?? value : value;
        }
        if ((index === "0" && phrase.startsWith("{0} · ")) || (phrase.startsWith("Edit or remove ") && value === "Any model"))
          return dictionary.get(value) ?? value;
        return value;
      });
    }
  }

  function translate(raw, reason = false) {
    if (language === "en" || !raw || raw.length > 4096) return raw;
    const hasLetters = /[a-z]/i.test(raw);
    const exact = dictionary.get(raw);
    if (exact) return hasLetters ? exact : raw;
    const trimmed = raw.trim();
    if (!trimmed) return raw;
    // Normalize only repeated or nonstandard whitespace. Keep inserts verbatim for interpolation.
    const base = trimmed.replace(/\s{2,}|[^\S ]/g, " ");
    let value = base === raw ? undefined : dictionary.get(base);
    if (!value && reason === true) {
      const parts = base.split(/(?<=[.?!]) +/);
      if (parts.length > 1 && parts.length <= 32) return translateSentences(parts);
    }
    if (!hasLetters) return raw;
    value ??= interpolate(trimmed);
    if (!value && trimmed.includes(" · ")) {
      value = trimmed.split(" · ").map(part => dictionary.get(part) ?? interpolate(part) ?? part).join(" · ");
    }
    return value && value !== base ? raw.slice(0, raw.length - raw.trimStart().length) + value +
      raw.slice(raw.trimEnd().length) : raw;
  }

  // Tool cards join a purpose, an availability notice and a reason in one
  // text node. Match the longest known phrases first, including captions
  // with several sentences. Never split file extensions or decimal numbers.
  function translateSentences(parts) {
    const result = [];
    for (let start = 0; start < parts.length;) {
      let match;
      let end = parts.length;
      for (; end > start + 1; end--) {
        const phrase = parts.slice(start, end).join(" ");
        match = dictionary.get(phrase) ?? interpolate(phrase, 0, multiSentence);
        if (match) break;
      }
      result.push(match ?? translate(parts[start]));
      start = end;
    }
    return result.join(" ");
  }

  function original(node, name) {
    if (!node) return "";
    if (!name && node.nodeType === Node.ELEMENT_NODE) {
      return Array.from(node.childNodes, child => original(child)).join("");
    }
    const saved = name ? attributeSources.get(node)?.get(name) : textSources.get(node);
    const current = name ? node.getAttribute(name) : node.data;
    return saved && saved.display === current ? saved.source : current;
  }

  function updateAttribute(node, name) {
    if (!attributes.includes(name) || (name === "label" && !node.matches("option, optgroup"))) return;
    if (name === "title" && node.matches("#output-directory, #download-directory, .output-entry")) return;
    if (name === "data-count" && !node.matches("#mark-options label")) return;
    const source = original(node, name);
    const display = translate(source, name === "title" && node.matches("#home-start input[data-kind]"));
    if (source === display) attributeSources.get(node)?.delete(name);
    else {
      if (!attributeSources.has(node)) attributeSources.set(node, new Map());
      attributeSources.get(node).set(name, { source, display });
    }
    if (display !== node.getAttribute(name)) node.setAttribute(name, display);
  }

  function updateText(node) {
    if (language === "en" && !textSources.has(node)) return;
    const parent = node.parentElement;
    // Keep raw filenames and numbered structure titles intact. Their child
    // badges and the unnumbered select-all control are interface text.
    if (!parent || parent.matches(
      "textarea, .result-button, .structure-rows label[data-kind], .screen-board-page .results-tools th[scope=row]"
    )) return;
    const source = original(node);
    let display = translate(source, parent.id.startsWith("screen-reason-"));
    if (language === "fr-CA" && parent.matches(".atom-detail")) {
      // Translate the role preceding each list. Chain IDs are file data,
      // even when they happen to spell an English word in the catalog.
      display = source.replace(/(^| · )(Chains?|Disease|Binder)(?= )/g,
        (_, start, role) => start + translate(role));
    }
    // The identical button caption is a command. Here it is a recorded status.
    if (language === "fr-CA" && source === "Clear" && parent.matches(".chip-clear strong"))
      display = translate("No signal detected");
    if (display === source) textSources.delete(node);
    else textSources.set(node, { source, display });
    if (node.data === display) return;
    // Without an explicit value, changing the text would change the submitted
    // option. Pin the original value before touching its visible caption.
    if (parent.localName === "option" && !parent.hasAttribute("value")) parent.setAttribute("value", parent.value);
    node.data = display;
  }

  function updateTree(root) {
    if (root.nodeType === Node.TEXT_NODE) {
      if (!root.parentElement?.closest(ignore)) updateText(root);
      return;
    }
    if (root.nodeType !== Node.ELEMENT_NODE || root.closest(ignore)) return;
    const walker = root.ownerDocument.createTreeWalker(root, NodeFilter.SHOW_ELEMENT | NodeFilter.SHOW_TEXT, {
      acceptNode(node) {
        return node.nodeType === Node.ELEMENT_NODE && node.matches(ignore)
          ? NodeFilter.FILTER_REJECT : NodeFilter.FILTER_ACCEPT;
      },
    });
    for (let node = root; node; node = walker.nextNode()) {
      if (node.nodeType === Node.TEXT_NODE) updateText(node);
      else if (language !== "en" || attributeSources.has(node)) {
        for (const name of attributes) if (node.hasAttribute(name)) updateAttribute(node, name);
      }
    }
  }

  // Opening a window moves an existing panel between the workspace, Home
  // and a preview. Its edits have their own mutation records in every host.
  const panels = new Set(document.querySelectorAll("#panel-scroll > .panel-content"));
  function observe(page) {
    const root = page.documentElement;
    let rendered = root.lang === "fr-CA" ? null : "en";
    const changes = new MutationObserver(records => {
      // A background workflow can receive fresh content after a language switch.
      if (rendered !== language) return render();
      const roots = new Set();
      for (const {target, type, attributeName, addedNodes} of records) {
        if (!target.isConnected) continue;
        // Ignore our own translated writes, but still process intervening edits and moves.
        if (type === "attributes") {
          if (attributeSources.get(target)?.get(attributeName)?.display === target.getAttribute(attributeName)) continue;
          if (!target.closest(ignore)) updateAttribute(target, attributeName);
        } else if (type === "characterData") {
          if (textSources.get(target)?.display !== target.data) roots.add(target);
        } else if (!target.matches("[translate=no]")) {
          for (const node of addedNodes) if (node.isConnected && !panels.has(node)) roots.add(node);
        }
      }
      // Populating a new container can report both the container and all its rows.
      for (const node of roots) {
        let parent = node.parentNode;
        while (parent && !roots.has(parent)) parent = parent.parentNode;
        if (!parent) updateTree(node);
      }
    });
    function render() {
      if (rendered === language) return;
      rendered = language;
      changes.disconnect();
      if (root.lang !== language) root.lang = language;
      updateTree(root);
      if (language !== "en") changes.observe(root, {
        subtree: true, childList: true, characterData: true, attributeFilter: attributes,
      });
    }
    return { page, render };
  }

  const main = observe(document);
  // Each live document keeps translating its own edits while parked. Reusing
  // its observer avoids walking and restyling the whole page on every switch.
  const workflows = new WeakMap();
  function attach(page) {
    if (embedded?.page === page) return;
    if (page?.documentElement && !workflows.has(page)) workflows.set(page, observe(page));
    embedded = workflows.get(page);
    embedded?.render();
  }

  function loadFrench() {
    const url = standalone ? "/viewer/structure-editor.fr-CA.json" : "/api/locale/fr-CA";
    return ready ??= fetch(url, { credentials: "same-origin", signal: AbortSignal.timeout?.(15000) }).then(reply => {
      if (!reply.ok) throw new Error("Language unavailable");
      return reply.json();
    }).then(prepare);
  }

  function languageError(visible) {
    // An editor can open after the saved preference was read, without a
    // masthead of its own. Keep the failure visible until the next choice.
    document.documentElement.toggleAttribute("data-language-error",visible);
    for (const notice of notices) notice.hidden = !visible;
  }

  async function select(next, save = true) {
    const request = ++choice;
    languageError(false);
    if (next === "fr-CA" && !dictionary) {
      try {
        await loadFrench();
      } catch {
        ready = undefined;
        if (request === choice) languageError(true);
        return;
      }
    }
    if (request !== choice) return;
    if (save) {
      try { localStorage.setItem(key, next); } catch { /* The current window still works without storage. */ }
    }
    if (next === language) return;
    language = next;
    for (const button of document.querySelectorAll(".language-switch button")) {
      button.setAttribute("aria-pressed", String(button.dataset.language === language));
    }
    embedded?.render();
    main.render();
    window.dispatchEvent(new Event("game-language-change"));
  }

  function fold(text) {
    if (!/[^\x00-\x7f]/.test(text)) return text.toLowerCase();
    return text.normalize("NFD").replace(/\p{Mark}/gu, "").toLowerCase().replace(/[’]/g, "'");
  }
  window.gameLocale = { attach, original, translate, fold, select };
  for (const group of switches) {
    group.hidden = false;
    for (const button of group.querySelectorAll("button")) button.onclick = () => select(button.dataset.language);
  }
  window.addEventListener("storage", event => {
    if (event.key === key) void select(event.newValue === "fr-CA" ? "fr-CA" : "en", false);
  });
  // Keep observing nodes created by later deferred scripts. An explicit
  // language change while the catalog is in flight always takes precedence.
  try { if (localStorage.getItem(key) === "fr-CA") void select("fr-CA", false); } catch { /* English is the default. */ }
})();
