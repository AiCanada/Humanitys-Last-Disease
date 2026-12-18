// Localize presentation only. Keep the original text on the node's lifetime,
// never in the submitted form, search history or browser storage.
(() => {
  const key = "human-ui-language";
  const controls = document.getElementById("language-switch");
  const error = document.getElementById("language-error");
  const textSources = new WeakMap();
  const attributeSources = new WeakMap();
  const attributes = ["title", "aria-label", "aria-description", "placeholder", "alt", "label", "data-count"];
  const ignore = [
    "[translate=no]", "[contenteditable]", "script", "style", "noscript", "pre", "code", "kbd", "svg", "canvas",
    "#ai-answer", "#record-grid table", "#record-title", "#record-print-document", "#checkpoint-name",
    "#output-entries li", "#directory-reports", "#local-file", "#machine-selection", "#machine-path", "#machine-files bdi",
    "#scope-name",
    ".result-button", ".host-list li", ".disease-card", ".structure-rows label", ".prior-reply", ".llm-results",
    ".llm-review", "#longevity-papers", ".attachment span", "#pdf-runs", "#mark-list",
    "[data-records] select:not(#report-category)", "#model-fields select", ".provider select", "#key-model",
    "#ai-message-choice option[value^='saved:']",
  ].join(",");
  let language = "en";
  let choice = 0;
  let ready;
  let dictionary;
  let embedded;
  const patterns = [];
  const normalize = text => text.replace(/\s+/g, " ").trim();
  const tokens = /\{(\d+)\}/g;

  function prepare(catalog) {
    if (!catalog || typeof catalog !== "object" || catalog.Home !== "Accueil") throw new Error("Invalid catalog");
    dictionary = new Map(Object.entries(catalog));
    for (const [phrase, translation] of dictionary) {
      const parts = phrase.split(tokens);
      if (parts.length === 1) continue;
      patterns.push({ parts, translation, weight: phrase.replace(tokens, "").length });
    }
    patterns.sort((a, b) => b.weight - a.weight);
  }

  // Match literal delimiters, with a bounded linear scan of variable inserts.
  // Never interpret a filename, caption or catalog entry as markup or a regex.
  function interpolate(text) {
    for (const { parts, translation } of patterns) {
      if (!text.startsWith(parts[0]) || !text.endsWith(parts.at(-1))) continue;
      const values = [];
      let at = parts[0].length;
      for (let i = 1; i < parts.length; i += 2) {
        const end = i === parts.length - 2 ? text.length - parts[i + 1].length : text.indexOf(parts[i + 1], at);
        if (end <= at) { at = -1; break; }
        values[parts[i]] = text.slice(at, end);
        at = end + parts[i + 1].length;
      }
      if (at !== text.length) continue;
      // Short count templates must not match arbitrary prose ending in "files", etc.
      if (parts[0] === "" && /^ (?:atoms?|files?|folders?|match(?:es)?|saved|active)\b/.test(parts[2])
          && !/^[\d,. ]+$/.test(values[0])) continue;
      return translation.replace(tokens, (_, index) => {
        const value = values[index];
        // Only navigation templates may contain another translatable label.
        if (/^(Bring |Close |Open in tab |Refresh |View |Save |Download |Saved run · |Local report · )/.test(parts[0])) {
          return dictionary.get(value) ?? value;
        }
        return value;
      });
    }
  }

  function translate(raw) {
    if (language === "en" || !raw || raw.length > 4096) return raw;
    const base = normalize(raw);
    if (!base || !/[a-z]/i.test(base)) return raw;
    let value = dictionary.get(base) ?? interpolate(base);
    if (!value && base.includes(" · ")) {
      value = base.split(" · ").map(part => dictionary.get(part) ?? interpolate(part) ?? part).join(" · ");
    }
    return value && value !== base ? raw.slice(0, raw.length - raw.trimStart().length) + value +
      raw.slice(raw.trimEnd().length) : raw;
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
    if (name === "title" && node.matches("#output-directory, #download-directory")) return;
    if (name === "data-count" && !node.matches("#mark-options label")) return;
    const source = original(node, name);
    const display = translate(source);
    if (source === display) attributeSources.get(node)?.delete(name);
    else {
      if (!attributeSources.has(node)) attributeSources.set(node, new Map());
      attributeSources.get(node).set(name, { source, display });
    }
    if (display !== node.getAttribute(name)) node.setAttribute(name, display);
  }

  function updateText(node) {
    const parent = node.parentElement;
    if (!parent || parent.localName === "textarea") return;
    const source = original(node);
    const display = translate(source);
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
      else for (const name of attributes) if (node.hasAttribute(name)) updateAttribute(node, name);
    }
  }

  function observe(page) {
    const root = page.documentElement;
    const changes = new MutationObserver(records => {
      for (const record of records) {
        if (!record.target.isConnected) continue;
        if (record.type === "attributes") {
          if (!record.target.closest(ignore)) updateAttribute(record.target, record.attributeName);
        } else if (record.type === "characterData") updateTree(record.target);
        else for (const node of record.addedNodes) if (node.isConnected) updateTree(node);
      }
    });
    function render() {
      changes.disconnect();
      root.lang = language;
      updateTree(root);
      if (language !== "en") changes.observe(root, {
        subtree: true, childList: true, characterData: true, attributeFilter: attributes,
      });
    }
    return { page, render, disconnect: () => changes.disconnect() };
  }

  const main = observe(document);
  function attach(page) {
    if (embedded?.page === page) return;
    embedded?.disconnect();
    embedded = page?.documentElement ? observe(page) : null;
    if (language !== "en") embedded?.render();
  }

  async function select(next, save = true) {
    const request = ++choice;
    error.hidden = true;
    if (next === "fr-CA" && !dictionary) {
      try {
        ready ??= fetch("/api/locale/fr-CA", { credentials: "same-origin" }).then(reply => {
          if (!reply.ok) throw new Error("Language unavailable");
          return reply.json();
        }).then(prepare);
        await ready;
      } catch {
        ready = undefined;
        if (request === choice) error.hidden = false;
        return;
      }
    }
    if (request !== choice) return;
    if (save) {
      try { localStorage.setItem(key, next); } catch { /* The current window still works without storage. */ }
    }
    if (next === language) return;
    language = next;
    for (const button of controls.querySelectorAll("button")) {
      button.setAttribute("aria-pressed", String(button.dataset.language === language));
    }
    embedded?.render();
    main.render();
    window.dispatchEvent(new Event("game-language-change"));
  }

  function fold(text) {
    return text.normalize("NFD").replace(/\p{Mark}/gu, "").toLowerCase().replace(/[’]/g, "'");
  }
  window.gameLocale = { attach, original, translate, fold };
  controls.hidden = false;
  for (const button of controls.querySelectorAll("button")) button.onclick = () => select(button.dataset.language);
  window.addEventListener("storage", event => {
    if (event.key === key) void select(event.newValue === "fr-CA" ? "fr-CA" : "en", false);
  });
  document.addEventListener("DOMContentLoaded", () => {
    try { if (localStorage.getItem(key) === "fr-CA") void select("fr-CA", false); } catch { /* English is the default. */ }
  }, { once: true });
})();
