// Run with node --test tests/ui/test_cellgemma_profile.mjs. No model or browser required.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import test from "node:test";
import { runInNewContext } from "node:vm";

const code = readFileSync(new URL("../../src/rfproteina/disease/cellgemma_profile.js", import.meta.url), "utf8");
const header = "gene,predicted_expression,predicted_lfc,residual_source";
const fixture = Array.from({ length: 78 }, (_, i) =>
  ["EX." + i, i === 5 ? "1.0000000000000002" : i, i - 39, i % 2 ? "decoder" : "mean_baseline"].join(","));

class Element extends EventTarget {
  children = [];
  style = { setProperty() {} };
  classList = { add() {} };
  value = "";
  setAttribute(name, value) { this[name] = value; }
  append(...nodes) { this.children.push(...nodes); }
  insertCell() { const cell = new Element(); this.append(cell); return cell; }
  replaceChildren(fragment) { this.children = fragment.children; }
  focus() { this.focused = true; }
  send(name) { this.dispatchEvent(new Event(name)); }
}

function setup(lines = fixture, { count = lines.length, decoded = 39, open = false } = {}) {
  const controls = Object.fromEntries(
    "query source order sign save page prev next count pages results empty reset error".split(" ").map(k => [k, new Element()]),
  );
  controls.source.value = controls.sign.value = "all";
  controls.order.value = "panel";
  const table = new Element(), wrapper = new Element(), scroll = new Element();
  const panel = new Element();
  let reads = 0;
  const data = [header, ...lines, ""].join("\r\n");
  const link = {
    matches: selector => selector === "a.cellgemma-download",
    getAttribute(name) {
      assert.equal(name, "href");
      reads++;
      return "data:text/csv;base64," + Buffer.from(data).toString("base64");
    },
  };
  const enter = target => {
    const event = new Event("keydown", { cancelable: true });
    Object.defineProperties(event, { target: { value: target }, key: { value: "Enter" } });
    panel.dispatchEvent(event);
    return event.defaultPrevented;
  };
  Object.assign(panel, {
    open, hidden: true, previousElementSibling: link,
    dataset: { genes: String(count), decoded: String(decoded) },
    querySelector(selector) {
      return ({ tbody: table, ".cg-table": scroll, ".cg-body": wrapper })[selector]
        ?? controls[/data-cg="(\w+)"/.exec(selector)[1]];
    },
  });
  const download = {};
  const document = {
    documentElement: { lang: "en" },
    querySelectorAll: selector => selector === "details.cellgemma-profile" ? [panel] : [],
    createDocumentFragment: () => new Element(),
    createElement: tag => tag === "a" ? { click() { download.name = this.download; } } : new Element(),
  };
  const url = { createObjectURL(blob) { download.blob = blob; return "blob:local"; }, revokeObjectURL() {} };
  runInNewContext(code, { document, atob, Blob, URL: url, window: { setTimeout() {} } });
  return {
    panel, controls, wrapper, table, enter, download, reads: () => reads,
    genes: () => table.children.map(row => row.children[0].children[0].textContent),
  };
}

test("lazy activation keeps the page and reads the existing CSV only once", () => {
  const { panel, controls, table, genes, reads } = setup();
  assert.equal(panel.hidden, false);
  assert.equal(reads(), 0);
  panel.open = true;
  panel.send("toggle");
  assert.equal(table.children.length, 25);
  assert.equal(controls.pages.textContent, "4");
  assert.equal(controls.prev.disabled, true);
  controls.next.send("click");
  panel.open = false;
  panel.send("toggle");
  panel.open = true;
  panel.send("toggle");
  assert.equal(reads(), 1);
  assert.equal(genes()[0], "EX.25");
  controls.prev.send("click");
  assert.equal(genes()[0], "EX.0");
});

test("page entry and search prevent form submission, preserve zeros and recover from no matches", () => {
  const { controls: c, genes, enter, table } = setup(fixture, { open: true });
  c.page.value = "999";
  assert.equal(enter(c.page), true);
  assert.equal(c.page.value, "4");
  assert.equal(c.next.disabled, true);
  assert.deepEqual(genes(), ["EX.75", "EX.76", "EX.77"]);
  c.page.value = "nan";
  c.page.send("change");
  assert.equal(c.page.value, "4");
  c.query.value = "  ex.39  ";
  c.query.send("input");
  assert.equal(enter(c.query), true);
  assert.equal(enter(c.save), false);
  assert.deepEqual(genes(), ["EX.39"]);
  assert.equal(table.children[0].children[2].textContent, "0");
  c.sign.value = "negative";
  c.sign.send("change");
  assert.equal(c.save.disabled, true);
  assert.equal(c.empty.hidden, false);
  assert.equal(c.results.hidden, true);
  c.reset.send("click");
  assert.equal(c.page.value, "1");
  assert.equal(c.query.focused, true);
  assert.equal(c.save.disabled, false);
  assert.equal(genes().length, 25);
});

test("filtered CSV includes every page in numeric sort order with original precision", async () => {
  const { controls: c, download, genes } = setup(fixture, { open: true });
  c.source.value = "decoder";
  c.source.send("change");
  c.order.value = "expression";
  c.order.send("change");
  assert.equal(genes()[0], "EX.77");
  c.next.send("click");
  assert.equal(genes().length, 14);
  c.save.send("click");
  assert.equal(download.name, "cellgemma-matches.csv");
  // EX.5 has an expression just above 1. Its full value must survive display rounding.
  const expected = fixture.filter(line => line.endsWith("decoder")).sort(
    (a, b) => Number(b.split(",")[1]) - Number(a.split(",")[1]),
  );
  assert.deepEqual(expected.slice(-3), [fixture[3], fixture[5], fixture[1]]);
  assert.equal(await download.blob.text(), [header, ...expected, ""].join("\r\n"));
  c.sign.value = "zero";
  c.sign.send("change");
  assert.deepEqual(genes(), ["EX.39"]);
});

test("damaged CSV, incorrect coverage and non-numeric values never become a filtered export", () => {
  for (const [data, options] of [
    [fixture, { count: 77 }], [fixture, { decoded: 38 }], [[...fixture, fixture[0]], {}],
    [["=BAD,1,0,decoder"], { decoded: 1 }], [["EX.1,1e999,1,decoder"], { decoded: 1 }],
    [["EX.1,-1,1,decoder"], { decoded: 1 }], [["EX.1,1,0,other"], { decoded: 0 }],
    [["EX.1,1,+1+1,decoder"], { decoded: 1 }],
  ]) {
    const { controls, wrapper, download } = setup(data, { ...options, open: true });
    assert.equal(controls.error.hidden, false);
    assert.equal(wrapper.hidden, true);
    controls.save.send("click");
    assert.equal(download.blob, undefined);
  }
});
