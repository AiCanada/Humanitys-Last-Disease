import test from "node:test";
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import vm from "node:vm";

const source = readFileSync(new URL("./report-reader.js",import.meta.url),"utf8");
const window = {};
vm.runInNewContext(source,{window,document:{}});
const open = (text,name="sample.csv",local=true) => new window.ReportReader(text,name,local);
const field = value => '"' + value.replaceAll('"','""') + '"';

test("quoted separators, mixed newlines, empty fields and accented searches stay in their cells", () => {
  for (const [file,sep] of [["sample.csv",","],["sample.tsv","\t"]]) {
    const values = [["Original","Notes",""],["A"+sep+" B",'He said "yes"\r\nÉté',""],["","a\u0301","<em>"]];
    const text = values.map(row=>row.map(field).join(sep)).join("\r");
    const report = open(text,file);
    assert.deepEqual(structuredClone(report.page().rows),values.slice(1));
    assert.equal(report.page({search:"ete"}).matches,1);
    assert.equal(report.page({search:"b"+sep+"he"}).matches,0);
    assert.equal(report.page({search:"A"}).matches,2);
    assert.equal(report.page({grid:false}).text,text);
    assert.equal(report.page({grid:false,search:"ete"}).text,'Été"'+sep+'""');
  }
});

test("invalid CSV including a bad last row falls back to the entire original text", () => {
  for (const tail of ["x", "a,b,c", 'x,"no end', 'a"b,c', '"ab"x,c']) {
    const text = "name,note\n"+"1,2\n".repeat(82)+tail;
    const page = open(text).page();
    assert.equal(page.grid,false);
    assert.equal(page.text,text);
  }
  assert.equal(open("a,b,\nx,y,").page().columns.length,3);
  assert.equal(open("one\ntwo").page().grid,false);
});

test("sparse checkpoints retain every row and find matches outside the first 16 columns", () => {
  const rows = Array.from({length:219},(_,i) => Array.from({length:49},(_,j)=>
    i%2 && (j===36||j===48) ? "Été" : String(i)+"/"+j));
  const reader = open(rows.map(row=>row.join(",")).join("\n"));
  const first = reader.page({search:"ete"});
  assert.equal(first.pages,3);
  assert.equal(first.total,218);
  assert.equal(first.matches,109);
  assert.equal(first.first,1);
  assert.equal(first.last,50);
  assert.equal(first.column,33);
  assert.deepEqual(Array.from(first.hitColumns),[37,49]);
  assert.equal(first.rows[0][4],"Été");
  const tail = reader.page({search:"ETE",number:3,column:49});
  assert.equal(tail.column,49);
  assert.equal(tail.rows.length,9);
  assert.equal(tail.rows.at(-1)[0],"Été");
  const all = [];
  for (let number=1;number<=5;number++) {
    const pages = [1,17,33,49].map(column=>reader.page({number,column}));
    assert.ok(pages.every(page=>page.rows.length*page.columns.length<=800));
    for (let i=0;i<pages[0].rows.length;i++) all.push(pages.flatMap(page=>page.rows[i]));
  }
  assert.deepEqual(all,rows.slice(1));
  assert.equal(reader.page({search:"absent",number:121}).rows.length,0);
  assert.equal(reader.page({column:0,number:800}).last,218);
});

test("200-line pages preserve exact raw bytes as text and page filtered results", () => {
  const source = ("first\rsecond\r\nthird\n").repeat(1103);
  const reader = open(source,"test.txt");
  let all = "";
  for (let i=1;i<=reader.page().pages;i++) all += reader.page({number:i}).text;
  assert.equal(all,source);
  const filtered = reader.page({search:"second",number:6});
  assert.equal(filtered.matches,1103);
  assert.equal(filtered.total,3309);
  assert.equal(filtered.last,1103);
  assert.equal(filtered.text,"second\n".repeat(102)+"second");
  assert.equal(reader.page({search:"unknown"}).matches,0);
  assert.equal(reader.page({search:"first",number:2}).first,201);
});

test("very long lines never cut a surrogate pair and cannot create an unbounded page", () => {
  const source = "x".repeat(96*1024-1)+"🌍" + "j".repeat(330000);
  const reader = open(source,"sample.txt");
  const n = reader.page().pages;
  assert.ok(n>=5);
  const sections = Array.from({length:n},(_,i)=>reader.page({number:i+1}));
  assert.ok(sections.every(row=>row.text.length<=96*1024 && row.text.isWellFormed() && row.part));
  assert.equal(sections.map(row=>row.text).join(""),source);
  assert.equal(reader.page({search:"x🌍j"}).matches,1);
});

test("a long line opens at a match, including a decomposed accent or emoji across the page break", () => {
  const size = 96*1024;
  for (const index of [size-7,size-4,size-3,size-2,size-1,size,size+1,2*size-2]) {
    const field = "e\u0301🌎té";
    const text = "not found\r\n"+"A".repeat(index)+field+"x".repeat(size*2)+field+"last\r\ndone";
    const reader = open(text, "raw.txt");
    const first = reader.page({search:"E🌎te"});
    assert.equal(first.total,3);
    assert.equal(first.matches,1);
    assert.equal(first.pages,2);
    for (const result of [first,reader.page({search:"E🌎te",number:2})]) {
      assert.ok(result.part && result.text.length<=size && result.text.isWellFormed());
      assert.equal(result.text.slice(...result.hit),field);
      assert.ok(result.hit[0]<=97);
    }
    const pages=Array.from({length:reader.page().pages},(_,i)=>reader.page({number:i+1}).text);
    assert.equal(pages.join(""),text);
  }
});

test("raw pages retain CR, LF and CRLF exactly, even beside a full page of text", () => {
  for (const stop of ["\n","\r","\r\n"]) for (const length of [96*1024-1,96*1024,96*1024+1]) {
    const source = "A".repeat(length)+stop+"end"+stop;
    const reader = open(source,"notes.txt");
    const pages = Array.from({length:reader.page().pages},(_,i)=>reader.page({number:i+1}).text);
    assert.ok(pages.every(page=>page.length<=96*1024));
    assert.equal(pages.join(""),source);
    if (stop==="\r\n") assert.ok(pages.every(page=>!page.endsWith("\r")));
  }
});

test("an unsafe JSON reformat never replaces the original numbers or duplicate keys with a table", () => {
  const texts = ["-0","0.00000000000000000012340","1e400","2e-500","0.1234567890123456789"].map(
    n=>'{"columns":["A"],"rows":[['+n+']]}');
  texts.push('{"columns":["A"],"rows":[["first"]],"rows":[["second"]]}');
  for (const value of texts) {
    const doc=open(value,"data.json").page({grid:true});
    assert.equal(doc.canSwitch,false);
    assert.equal(doc.text,value);
  }
  const valid = '{ "columns" : [ "an \\"a\\" " ], "rows" : [ [ " a  b " ] ] }';
  assert.equal(open(valid,"table.json").page().rows[0][0]," a  b ");
});

test("escaped Unicode in a saved table preserves literal backslashes and precision safeguards", () => {
  const encoded = '{"columns":["\\u00c9cole"],"rows":[["\\u00e9t\\u00e9 \\ud83d\\udfe2"],["\\\\u00e9"]],"moreRows":true}';
  const reader = open(encoded,"sample.csv",false);
  const page = reader.page();
  assert.ok(page.grid && page.limited);
  assert.equal(page.columns[0],"École");
  assert.equal(page.rows[0][0],"été 🟢");
  assert.equal(page.rows[1][0],"\\u00e9");
  assert.equal(reader.page({search:"ete"}).matches,1);
  assert.equal(reader.page({grid:false}).text,encoded);
  for (const tail of ['"rows":[[-0]]','"rows":[[0.100000000000000001]]','"rows":[[1]],"rows":[[2]]']) {
    const text = '{"columns":["\\u00c9cole"],'+tail+'}';
    const result = open(text,"sample.csv",false).page();
    assert.equal(result.canSwitch,false);
    assert.equal(result.text,text);
  }
});

test("metadata, redaction envelope, invalid JSON and unusually deep nesting", () => {
  const table = {columns:["A"],rows:[[null],[3]],moreRows:true};
  const saved = open(JSON.stringify(table),"test.csv",false).page();
  assert.ok(saved.grid && saved.limited);
  assert.equal(saved.matches,2);
  const withNotes = open(JSON.stringify({...table,note:"Été"}),"local.json");
  assert.match(withNotes.page().text,/Été/);
  assert.equal(withNotes.page({grid:true}).rows.length,2);
  const deep = "[".repeat(3000)+"0"+"]".repeat(3000);
  assert.equal(open(deep,"deep.json").page().text,deep);
  assert.throws(()=>open("{","invalid.json"),/JSON|property/);
  const exact = '{"columns":["ID"],"rows":[[99999999999999999]]}';
  assert.equal(open(exact,"ids.json").page().text,exact);
});

test("large-file entry accepts a local file and returns only the requested slice", async () => {
  let reply;
  const self = {postMessage(data){reply=data;}};
  vm.runInNewContext(source,{self});
  const block = "a,b\n"+"line,note\n".repeat(250000)+"last,été\n";
  await self.onmessage({data:{file:new File([block],"large.csv")}});
  assert.equal(reply.page.pages,5001);
  assert.equal(reply.page.rows.length,50);
  assert.equal(reply.page.text,undefined);
  await self.onmessage({data:{request:{search:"ete"}}});
  assert.deepEqual(structuredClone(reply.page.rows),[["last","été"]]);
  await self.onmessage({data:{file:{size:64*1024*1024+1}}});
  assert.equal(reply.error,"read");
});
