import assert from "node:assert/strict";
import test from "node:test";
import groups from "./viewer.js";

const {build, selectMarks} = groups;
const secondary = {get: atom => atom.code ? {code: atom.code} : null};
const row = (serial, number, chain = "A", model = "1") => [serial, model, chain, number, [serial, serial]];
const localAtom = (resi, ss, options) => ({chain: "A", resi, resn: "ALA", ss, ...options});
const filters = {whole: false, first: null, last: null, names: new Set()};

test("custom group counts skip incomplete matches and use separate atom types", () => {
  const atoms = [..."hshhch"].flatMap((ss, i) =>
    (i === 0 ? ["C"] : ["C", "N", "O", "C"]).map(elem => localAtom(i + 1, ss, {elem})));
  const index = build(atoms, null, secondary);
  const rules = {
    H: {maxGroups: 1, limit: 2, element: "C"},
    E: {element: "O"},
    C: {element: "", limit: 3},
  };
  const selection = selectMarks(index, new Set(index.segments), {...filters, element: "N", limit: 1, rules});
  assert.equal(selection.skipped, 1);
  assert.deepEqual(selection.counts, [3, 3, 1, 3]);
  assert.deepEqual([...selection.atoms].map(a => [a.resi, a.elem]),
    [[2, "O"], [3, "C"], [3, "C"], [5, "C"], [5, "N"], [5, "O"]]);
  assert.deepEqual(index.segments.map(s => selection.perSegment.get(s) || 0), [0, 1, 2, 3, 0]);
  const all = selectMarks(index, new Set(index.segments), {...filters, whole: true, element: "N", limit: 2, rules});
  assert.deepEqual([...all.atoms].map(a => [a.resi, a.elem]), [[2, "N"], [3, "N"]]);
});

test("local CIF integer labels and blank chain values work with range filters", () => {
  const atoms = ["-1", "0", 0, "1", "2A", "?", ".", " "].map(n => localAtom(n, "h", {chain: " "}));
  const index = build(atoms, null, secondary);
  const selection = selectMarks(index, new Set(index.segments), {...filters, first: -1, last: 0});
  assert.deepEqual([...selection.atoms], atoms.slice(0, 3));
  assert.deepEqual(selection.counts, [1, 2, 0, 0]);
  assert.equal(index.segments.length, 1);
  for (const atom of atoms.slice(4)) assert.equal(index.byAtom.get(atom).residue, null);
});

test("multiple segment types take exactly N after filtering and count unique matches", () => {
  const atoms = [..."hhsc"].flatMap((code, i) => ["C", "O", "C"].map((elem, j) =>
    localAtom(i + 1, code, {chain: i > 1 ? "B" : "A", atom: ["CA", "O", "C"][j], elem})));
  const index = build(atoms, null, secondary);
  const chosen = new Set(index.segments);
  const result = selectMarks(index, chosen, {...filters, limit: 2, element: "C"});
  assert.deepEqual([...result.atoms], [0, 2, 6, 8, 9, 11].map(i => atoms[i]));
  assert.deepEqual(result.counts, [3, 3, 2, 1]);
  assert.equal(result.skipped, 0);
  const smaller = selectMarks(index, chosen, {...filters, limit: 2, names: new Set(["CA"])});
  assert.deepEqual([...smaller.atoms], [atoms[0], atoms[3]]);
  assert.equal(smaller.skipped, 2);
  assert.deepEqual(smaller.counts, [1, 2, 1, 1]);
});

test("chain, inclusive endpoints and name filters intersect without changing the input", () => {
  const atoms = ["A", "B"].flatMap(chain => [-1, 0, 1].flatMap(resi =>
    ["N", "C", "O"].map(atom => Object.freeze(localAtom(resi, "s", {atom, elem: atom, chain})))));
  const index = build(atoms, null, secondary);
  const selected = new Set(index.segments);
  const matches = selectMarks(index, selected, {...filters, chain: "B", first: -1, last: 0, names: new Set(["N", "O"])});
  assert.deepEqual([...matches.atoms], [9, 11, 12, 14].map(i => atoms[i]));
  assert.deepEqual(matches.counts, [1, 2, 1, 2]);
  assert.equal(selectMarks(index, new Set(), filters).atoms.size, 0);
  assert.equal(selectMarks(index, selected, filters).atoms.size, atoms.length);
});

test("whole model includes unassigned atoms without inventing residues or segments", () => {
  const atoms = [{elem: "He"}, {elem: "C"}, {elem: "HE"}];
  const index = build(atoms, null, secondary);
  const params = {...filters, whole: true, element: "HE", limit: 2};
  const result = selectMarks(index, new Set(), params);
  assert.deepEqual([...result.atoms], [atoms[0], atoms[2]]);
  assert.deepEqual(result.counts, [0, 0, 0, 1]);
  assert.equal(selectMarks(index, new Set(), {...params, limit: 3}).atoms.size, 0);
  assert.equal(selectMarks(index, new Set(), {...params, first: 0}).atoms.size, 0);
});

test("segments use visible source rows and preserve the exact atom objects", () => {
  const atoms = [8, 2, 4, 5, 7].map(serial => Object.freeze({serial, code: "H", chain: "author"}));
  const data = {secondary_residues: [[2, "1", "A", 11, [2, 3, 5, 5]], row(8, 12)]};
  const {segments, byAtom} = build(Object.freeze(atoms), data, secondary);
  assert.equal(segments.length, 1);
  assert.deepEqual(segments[0], {chain: "A", code: "H", start: 11, end: 12, atoms: [atoms[1], atoms[3], atoms[0]]});
  assert.equal(byAtom.get(atoms[1]).chain, "A");
  assert.equal(byAtom.get(atoms[1]).residue, byAtom.get(atoms[3]).residue);
  assert.notEqual(byAtom.get(atoms[0]).residue, byAtom.get(atoms[3]).residue);
  assert.equal(byAtom.get(atoms[0]).segment, segments[0]);
  assert.equal(byAtom.get(atoms[2]).segment, null);
  assert.equal(byAtom.get(atoms[4]).segment, null);
});

test("type, missing residue, chain, model, begin and end flags all split runs", () => {
  const atoms = [..."HEECCCCCC"].map((code, serial) => ({code, serial}));
  atoms[6].ssbegin = true;
  atoms[6].ssend = true;
  const data = {secondary_residues: [
    row(0, 1), row(1, 2), row(2, 3), row(3, 4), row(4, 6),
    row(5, 7, "B"), row(6, 8, "B"), row(7, 9, "B"), row(8, 10, "B", "2"),
  ]};
  const {segments} = build(atoms, data, secondary);
  assert.deepEqual(segments.map(s => [s.code, s.start, s.end]), [
    ["H", 1, 1], ["E", 2, 3], ["C", 4, 4], ["C", 6, 6],
    ["C", 7, 7], ["C", 8, 8], ["C", 9, 9], ["C", 10, 10],
  ]);
});

test("absent or invalid indexed assignments never fall back to raw coil labels", () => {
  const atoms = [localAtom(1, "c", {serial: 0}), localAtom(2, "c", {serial: 1, code: "C", lchain: "B"})];
  for (const rows of [undefined, [], [row(0, 1), row(1, 2)], [row(1, 1, "B"), row(1, 2, "B")],
    [null, [1, "1", "B", 1, [1, 0]], [1, "1", "B", 2, [1]]]]) {
    const {segments, byAtom} = build(atoms, {secondary_residues: rows}, secondary);
    assert.equal(segments.length, 0);
    assert.equal(byAtom.size, atoms.length);
    for (const atom of atoms) assert.equal(byAtom.get(atom).segment, null);
  }
});

test("local labels keep residue identity across insertion codes and break at gaps", () => {
  const atoms = [localAtom(0, "h"), localAtom(0, "h"), localAtom(0, "h", {icode: "A"}),
    localAtom(0, "h", {icode: "C"}), localAtom(1, "h"), localAtom(2, "s"), localAtom(3, "c")];
  const {segments, byAtom} = build([...atoms, atoms[0]], null, secondary);
  assert.deepEqual(segments.map(s => [s.code, s.atoms.length]), [["H", 3], ["H", 2], ["E", 1], ["C", 1]]);
  assert.equal(byAtom.get(atoms[0]).residue, byAtom.get(atoms[1]).residue);
  assert.notEqual(byAtom.get(atoms[0]).residue, byAtom.get(atoms[2]).residue);
  assert.equal(byAtom.get(atoms[2]).residue.insertion, "A");
});

test("local atoms without protein labels remain individually addressable", () => {
  const cage = {elem: "C", index: 0};
  const atoms = [cage, localAtom(1), localAtom(2, "c", {hetflag: true}), localAtom(3, "c", {resn: "HOH"}),
    localAtom(4, "x"), localAtom(5, "h", {resn: "DA"})];
  const {segments, byAtom} = build(atoms, null, secondary);
  assert.deepEqual(segments, []);
  assert.deepEqual(byAtom.get(cage), {chain: "", residue: null, segment: null});
  assert.equal(byAtom.size, atoms.length);
});
