// Local enhancement only. Read the same validated bytes as the full CSV download,
// once on first open, and never send the query or rows to a service.
(function () {
  "use strict";
  const prefix = "data:text/csv;base64,";
  const header = "gene,predicted_expression,predicted_lfc,residual_source";
  const numeric = /^-?[0-9]+(?:\.[0-9]+)?(?:e[+-]?[0-9]+)?$/i;
  const pageSize = 25;

  function readProfile(panel, link) {
    const url = link.getAttribute("href") || "";
    if (!url.startsWith(prefix)) throw new Error("Missing local profile");
    const lines = atob(url.slice(prefix.length)).trimEnd().split("\r\n");
    if (lines.shift() !== header || !lines.length || lines.length !== Number(panel.dataset.genes))
      throw new Error("Profile size mismatch");
    let decoded = 0;
    const seen = new Set();
    const rows = lines.map(line => {
      const fields = line.split(",");
      const [gene, value, delta, source] = fields;
      if (fields.length !== 4 || !/^[A-Z0-9][A-Z0-9.-]{0,31}$/.test(gene) || seen.has(gene) ||
          !numeric.test(value) || !numeric.test(delta) || !Number.isFinite(+value) || +value < 0 ||
          !Number.isFinite(+delta) || !["decoder", "mean_baseline"].includes(source))
        throw new Error("Invalid profile row");
      seen.add(gene);
      if (source === "decoder") decoded++;
      return { gene, source, value: +value, delta: +delta, line };
    });
    if (decoded !== Number(panel.dataset.decoded)) throw new Error("Decoder count mismatch");
    return rows;
  }

  function explore(panel, rows) {
    const find = key => panel.querySelector('[data-cg="' + key + '"]');
    const query = find("query"), source = find("source"), sign = find("sign"), order = find("order");
    const page = find("page"), previous = find("prev"), next = find("next"), save = find("save");
    const body = panel.querySelector("tbody");
    const scroll = panel.querySelector(".cg-table");
    const maxChange = rows.reduce((n, row) => Math.max(n, Math.abs(row.delta)), 0);
    const sort = {
      gene: (a, b) => a.gene < b.gene ? -1 : a.gene > b.gene ? 1 : 0,
      expression: (a, b) => b.value - a.value,
      magnitude: (a, b) => Math.abs(b.delta) - Math.abs(a.delta),
      increase: (a, b) => b.delta - a.delta,
      decrease: (a, b) => a.delta - b.delta,
    };
    const format = x => x === 0 ? "0" : Number(x.toPrecision(5)).toString();
    let matches, current, pages;

    function display(target) {
      current = Math.max(1, Math.min(target, pages));
      page.value = String(current);
      find("pages").textContent = String(pages);
      previous.disabled = current === 1;
      next.disabled = current === pages;
      const start = (current - 1) * pageSize;
      const fragment = document.createDocumentFragment();
      for (const row of matches.slice(start, start + pageSize)) {
        const tr = document.createElement("tr");
        const th = document.createElement("th");
        th.scope = "row";
        const gene = document.createElement("span");
        gene.translate = false;
        gene.textContent = row.gene;
        const tag = document.createElement("small");
        tag.textContent = row.source === "decoder" ? "Decoded" : "Baseline only";
        th.append(gene, tag);
        tr.append(th);
        const value = tr.insertCell(), change = tr.insertCell();
        value.translate = change.translate = false;
        value.textContent = format(row.value);
        change.textContent = (row.delta > 0 ? "+" : "") + format(row.delta);
        const [, rawValue, rawDelta] = row.line.split(",");
        value.title = rawValue;
        change.title = rawDelta;
        const bar = document.createElement("span");
        bar.className = "cg-bar";
        bar.setAttribute("aria-hidden", "true");
        bar.style.setProperty("--length", (maxChange ? Math.abs(row.delta) / maxChange * 50 : 0) + "%");
        if (row.delta < 0) bar.classList.add("cg-negative");
        change.append(bar);
        fragment.append(tr);
      }
      body.replaceChildren(fragment);
      scroll.scrollTop = 0;
      const number = new Intl.NumberFormat(document.documentElement.lang || "en");
      find("count").textContent = number.format(matches.length) + (matches.length > pageSize ?
        "  ·  " + number.format(start + 1) + "–" + number.format(Math.min(start + pageSize, matches.length)) : "");
    }

    function filter() {
      const term = query.value.trim().toUpperCase(), kind = source.value, direction = sign.value;
      matches = rows.filter(row => (!term || row.gene.includes(term)) &&
        (kind === "all" || row.source === kind) &&
        (direction === "all" || (direction === "positive" && row.delta > 0) ||
          (direction === "negative" && row.delta < 0) || (direction === "zero" && row.delta === 0)));
      if (sort[order.value]) matches.sort(sort[order.value]);
      pages = Math.max(1, Math.ceil(matches.length / pageSize));
      save.disabled = find("results").hidden = !matches.length;
      find("empty").hidden = Boolean(matches.length);
      display(1);
    }

    function jump() {
      const n = Number(page.value.trim());
      display(page.value.trim() && Number.isInteger(n) ? n : current);
    }

    // This section lives in the Results form. Enter must never close it or
    // submit a screening run, including when a page number is being edited.
    panel.addEventListener("keydown", event => {
      if (event.key === "Enter" && (event.target === query || event.target === page)) {
        event.preventDefault();
        if (event.target === page) jump();
      }
    });
    query.addEventListener("input", filter);
    for (const control of [source, sign, order]) control.addEventListener("change", filter);
    previous.addEventListener("click", () => display(current - 1));
    next.addEventListener("click", () => display(current + 1));
    page.addEventListener("change", jump);
    find("reset").addEventListener("click", () => {
      query.value = "";
      source.value = sign.value = "all";
      order.value = "panel";
      filter();
      query.focus();
    });
    save.addEventListener("click", () => {
      // Preserve original numeric strings and include every page in the active sort.
      const csv = header + "\r\n" + matches.map(row => row.line).join("\r\n") + "\r\n";
      const url = URL.createObjectURL(new Blob([csv], { type: "text/csv;charset=utf-8" }));
      const link = document.createElement("a");
      link.href = url;
      link.download = "cellgemma-matches.csv";
      link.click();
      window.setTimeout(() => URL.revokeObjectURL(url), 30000);
    });
    filter();
  }

  for (const panel of document.querySelectorAll("details.cellgemma-profile")) {
    const link = panel.previousElementSibling;
    if (!link || !link.matches("a.cellgemma-download")) continue;
    panel.hidden = false;
    function start() {
      if (!panel.open) return;
      panel.removeEventListener("toggle", start);
      try {
        explore(panel, readProfile(panel, link));
      } catch {
        panel.querySelector(".cg-body").hidden = true;
        panel.querySelector('[data-cg="error"]').hidden = false;
      }
    }
    panel.addEventListener("toggle", start);
    start();
  }
})();
