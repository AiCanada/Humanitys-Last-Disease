// Exercise the local report reader with synthetic text. No local library,
// external services or structure files are used.
import assert from "node:assert/strict";
import {setTimeout as delay} from "node:timers/promises";
import {withTestPage} from "./smoke-page.mjs";

const [binary,port,...opts] = process.argv.slice(2);
assert.ok(binary && /^\d{1,5}$/.test(port),"Pass a browser binary and smoke-workflows.py port");
const origin = "http://127.0.0.1:"+port;
assert.equal((await (await fetch(origin+"/ui-check",{redirect:"error"})).json()).fixture,"two-sample-panels");
const mobile = opts.includes("--touch");
const max = opts.includes("--max");

function helpers() {
  const el = id=>document.getElementById(id);
  const one = selector=>document.querySelector(selector);
  const dlg = el("record-dialog"), grid = el("record-grid"), raw = el("record-body");
  const visible = id=>Boolean(el(id).getClientRects().length);
  const ready = ()=>dlg.open && dlg.getAttribute("aria-busy")==="false" && !el("record-filter").disabled;
  const count = ()=>el("record-count").textContent;
  const cell = ()=>one("#record-rows td")?.textContent;
  const input = (id,value,signal="input")=>{
    el(id).value = value;
    el(id).dispatchEvent(new Event(signal,{bubbles:true}));
  };
  const filter = text=>input("record-filter",text);
  const select = n=>input("record-file",String(n),"change");
  const head = ()=>one("#record-head .record-focus");
  const contained = ()=>{
    const cell = head()?.getBoundingClientRect(), host = grid.getBoundingClientRect();
    return cell && cell.left>=host.left-1 && cell.right<=host.right+1;
  };
  return {el,one,dlg,grid,raw,visible,ready,count,cell,input,filter,select,head,contained};
}

function choose(max) {
  const transfer = new DataTransfer();
  const add = (parts,name)=>transfer.items.add(new File(parts,name));
  const header = Array.from({length:1024},(_,i)=>"field"+(i+1)).join(",")+"\n";
  // Keep 50 rows below the per-page character budget while exercising
  // all 1,024 columns in the worker, including sparse fields.
  const row = Array.from({length:1024},(_,i)=>i%2 ? "v" : "");
  const rows = [header];
  for (let i=1;i<=103;i++) {
    row[0] = "row"+i;
    row[718] = i%2 ? '"Été ""A""\r\njour"' : "v";
    row[1023] = i%3 ? "v" : "Été";
    rows.push(row.join(",")+"\r\n");
  }
  add(rows,"sample.csv");
  add(["name,note\n2,<i>"],"sample.csv");
  const lines=max ? 1048576 : 131072;
  // Exactly 8 or 64 MiB, including line terminators.
  const many = new Array(lines/4096).fill(("log".padEnd(63,"x")+"\n").repeat(4096));
  many[many.length-1] = many.at(-1).slice(0,-64)+"final-line".padEnd(63,"!")+"\n";
  add(many,"long.txt");
  add(["x,y\n"+"a,b\n".repeat(250000)+"final,Été"],"million-bytes.csv");
  add(["first\rsecond\r\nthird\n"],"notes.txt");
  add(["{"+" ".repeat(180000)],"broken.json");
  if (max) {
    const largest=transfer.files[2];
    if (largest.size!==64*1024*1024) throw Error("Unexpected test fixture size");
    add([largest,"!"],"over-limit.txt");
  }
  add(["x".repeat(23*96*1024-3)+"Été 🟢"+"y".repeat(1024*1024)+"Été 🟢 \r\nend"],"single-line.txt");
  add(['{"columns":["id"],"rows":[[0.0001234567890123456789]],"rows":[[-0]]}'],"exact.json");
  const input = document.querySelector('#results input[type=file][accept*=".txt"]');
  input.files = transfer.files;
  input.dispatchEvent(new Event("change",{bubbles:true}));
}

await withTestPage(binary, async page=>{
  console.log(page.version, mobile ? "touch" : "desktop", max ? "64 MiB" : "8 MiB");
  const bindings="const {el,one,dlg,grid,raw,visible,ready,count,cell,input,filter,select,head,contained}=("+helpers+")();";
  const act=code=>page.evaluate("(()=>{"+bindings+code+"})()");
  const read=expr=>act("return ("+expr+")");
  const diagnostic=()=>read('[dlg.open,document.activeElement?.id,el("record-file").selectedIndex,count(),raw.textContent.slice(0,95),cell(),head()?.textContent,dlg.getAttribute("aria-busy")]');
  const expect=async expr=>{
    if (!await read(expr)) assert.fail(expr+" "+JSON.stringify(await diagnostic()));
  };
  async function until(expr,ms=24000) {
    const end=Date.now()+ms;
    do {
      if (await read(expr)) return;
      await delay(40);
    } while (Date.now()<end);
    assert.fail(expr+" "+JSON.stringify(await diagnostic())+" "+JSON.stringify(page.errors.slice(0,2)));
  }
  const tap=async id=>{
    const point=await act('const target=el("'+id+'");target.scrollIntoView({block:"center",behavior:"instant"});'+
      'const box=target.getBoundingClientRect(), x=box.left+box.width/2,y=box.top+box.height/2;'+
      'return target.contains(document.elementFromPoint(x,y)) ? [x,y] : null');
    assert.ok(point,id+" was not reachable");
    await page.click(...point);
  };
  const size=(w,h)=>page.viewport(w,h,mobile);
  await size(1366,820);
  await page.navigate(origin+"/#results");
  await until('window.gameRecords && one("#results input[accept]")');
  await act('const tab=el("tab-results");if(tab.ariaSelected!=="true") (tab.ariaExpanded==="true" ? one(\'.window-pick[aria-controls="results"]\') : tab).click()');
  await until('el("tab-results").ariaSelected==="true"');
  if (opts.includes("--tables")) {
    await until('one("#results [data-records] .result-button")');
    await act('Array.from(document.querySelectorAll("#results [data-records] .result-button")).find(n=>n.textContent.includes("per_example_metrics")).click()');
    await until('ready() && visible("record-more") && cell()==="row1"');
    await expect('count().includes("first 50 rows") && !grid.textContent.includes("private field")');
    await act('filter("ecole")');
    await until('ready() && head()?.textContent==="field57" && one(".record-match")?.textContent.includes("École")');
    await expect('contained() && visible("record-more")');
    if (opts.includes("--failures")) {
      // Simulate both sides of a stalled read. Use the actual deadlines,
      // then retry with an unmodified request and worker below.
      const restored = 'ready() && !el("record-more").disabled && visible("record-more-note") && '+
        'el("record-more-note").textContent.includes("preview is still available") && '+
        'el("record-filter").value==="ecole" && head()?.textContent==="field57" && contained()';
      await act(`const normal=window.fetch;
        window.fetch=function(url,options) {
          if (!String(url).endsWith("/table")) return normal.call(this,url,options);
          window.fetch=normal;
          return new Promise((_,reject)=>options.signal.addEventListener("abort",()=>{
            window.testReadAborted=true;
            reject(options.signal.reason);
          },{once:true}));
        }`);
      await tap("record-more");
      await until('window.testReadAborted && '+restored,32000);
      for (const stuck of [false,true]) {
        await act(`const normal=window.Worker;
          window.testWorkerStopped=false;
          window.Worker=class {
            constructor() { window.Worker=normal; }
            postMessage() { if (!${stuck}) throw Error("Test clone failure"); }
            terminate() { window.testWorkerStopped=true; }
          }`);
        await tap("record-more");
        await until('window.testWorkerStopped && '+restored,32000);
      }
      console.log("Aborted read, rejected worker message and stalled worker preserved the filtered preview.");
    }
    await act('filter("ete")');
    await until('ready() && count().includes("No matches")');
    await tap("record-more");
    await until('ready() && !visible("record-more") && head()?.textContent==="field57"');
    await expect('one(".record-match").textContent.includes("Été") && contained() && !grid.textContent.includes("private field")');
    await act('filter("")');
    await until('ready() && el("record-page").max==="12" && cell()==="row1"');
    await expect('count().includes("Rows 1–50 of 560") && grid.textContent.includes("[redacted]")');
    await act('el("record-page").focus()');
    await page.key("End");
    await until('ready() && count().includes("Rows 551–560 of 560")');
    await expect('el("record-rows").rows[9].cells[0].textContent==="row560" && el("record-page-next").disabled');
    await tap("record-prev");
    await until('ready() && cell()==="second" && !visible("record-more")');
    await tap("record-close");
    await until('!dlg.open');
    console.log("Saved 560 × 57 archive, redaction, retained search beyond row 50, final page and file switch passed.");
  }
  await act('const target=one("#results .record-drop"), files=new DataTransfer();'+
    'files.items.add(new File(["skip"],"invalid.bin"));'+
    'target.dispatchEvent(new DragEvent("drop",{dataTransfer:files,bubbles:true,cancelable:true}));');
  await expect('!dlg.open && one("#results .record-drop-help").dataset.error==="true"');
  await act('const target=one("#results .record-drop"), files=new DataTransfer();'+
    'files.items.add(new File(["id,note\\ndropped,local"],"example.csv"));'+
    'target.dispatchEvent(new DragEvent("drop",{dataTransfer:files,bubbles:true,cancelable:true}));');
  await until('ready() && cell()==="dropped" && !visible("record-more")');
  await tap("record-close");
  await until('!dlg.open');
  await page.evaluate("("+choose+")("+max+")");
  await until('ready() && cell()==="row1"');
  await expect('grid.querySelectorAll("td").length===800 && el("record-page").max==="3" && el("record-column").max==="1024"');
  await act('el("record-page").focus();el("record-page").value="3"');
  await page.key("Enter");
  await until('ready() && cell()==="row101"');
  await expect('document.activeElement===el("record-page") && el("record-page-next").disabled');
  await act('input("record-column",1024,"change")');
  await until('ready() && head()?.textContent==="field1024" && contained()');
  await tap("record-page-prev");
  await until('ready() && el("record-page").value==="2" && head()?.textContent==="field1024" && contained()');
  await act('filter("obsolete"); filter("été"); filter("ete")');
  await until('ready() && head()?.textContent==="field719" && contained()');
  await expect('count().includes("Rows 1–50 of 69") && one(".record-match").textContent.includes("Été")');
  await tap("record-hit");
  await until('ready() && head()?.textContent==="field1024" && contained()');
  await act('one("#record-dialog [data-language=fr-CA]").click()');
  await until('count().includes("Colonnes") && el("record-hit").textContent.includes("Colonne")');
  for (const [width,height] of [[320,640],[344,882],[882,344],[768,936],[936,768]]) {
    await size(width,height);
    await delay(190);
    await until('ready() && contained()');
    await tap("record-hit");
    await until('ready() && contained()');
    await expect('dlg.scrollWidth<=dlg.clientWidth+1 && ["page","column"].every(k=>Math.abs(el("record-"+k+"-prev").getBoundingClientRect().y-el("record-"+k+"-next").getBoundingClientRect().y)<2)');
    if (mobile) await expect('["record-page-next","record-column-prev","record-hit"].every(id=>el(id).offsetHeight>=48)');
  }
  console.log("1,024 columns, 800-cell ceiling, keyboard jumps, hidden matches and French reflow passed.");
  await size(1280,800);
  await act('el("record-switch").click()');
  await until('ready() && !raw.hidden && raw.textContent.includes("Été")');
  await act('select(1)');
  await until('ready() && cell()==="2"');
  await expect('!grid.querySelector("i") && grid.querySelector("td:last-child").textContent==="<i>" && !el("record-filter").value');
  const lines=max?1048576:131072;
  await act('select(2)');
  await until('visible("record-large") && raw.textContent.includes("2") && el("record-filter").disabled');
  await act('window.ticks=0;window.tick=setInterval(()=>window.ticks++,10)');
  const start=Date.now();
  await tap("record-large");
  await until('ready() && raw.textContent.startsWith("log")',45000);
  const ticks=await act("clearInterval(window.tick);return window.ticks");
  console.log("Indexed",lines,"lines in",Date.now()-start,"ms with",ticks,"main-thread timer ticks");
  assert.ok(ticks>0);
  await expect('raw.textContent.length<=98304 && Number(el("record-page").max)==='+Math.ceil(lines/200));
  await act('input("record-page",el("record-page").max,"change")');
  await until('ready() && raw.textContent.includes("final-line")');
  await act('filter("log")');
  await delay(170);
  await act('filter("missing"); filter("final-line")');
  await until('ready() && raw.textContent.startsWith("final-line") && !visible("record-pages")',45000);
  await expect('count().includes("'+lines+'")');
  await act('filter("log")');
  await delay(165);
  await act('select(3); select(4)');
  await until('ready() && raw.textContent.includes("third")');
  await delay(300);
  await expect('!el("record-filter").value && !grid.querySelector("td") && raw.textContent==="first\\rsecond\\r\\nthird\\n"');
  await act('select(3)');
  await until('ready() && cell()==="a"');
  await act('filter("ete")');
  await until('ready() && cell()==="final" && !visible("record-pages")');
  await act('select(5)');
  await until('raw.textContent.includes("JSON") && el("record-filter").disabled');
  if (max) {
    await act('select(6)');
    await until('raw.textContent.includes("64") && !visible("record-large") && el("record-filter").disabled');
  }
  await size(369,869);
  await act('select('+(max?7:6)+')');
  await until('visible("record-large")');
  await tap("record-large");
  await until("ready()");
  await act('filter("ete 🟢")');
  const hit = 'ready() && raw.querySelector("mark")?.textContent==="Été 🟢" && raw.textContent.length<=96*1024';
  await until(hit);
  await expect('raw.querySelector("mark").getBoundingClientRect().bottom<=raw.getBoundingClientRect().bottom+1');
  await expect('el("record-page").max==="2"');
  await tap("record-page-next");
  await until(hit+' && el("record-page").value==="2"');
  await act('select('+(max?8:7)+')');
  await until('ready() && raw.textContent.includes("0.0001234567890123456789")');
  await expect('raw.textContent.includes("[[-0]]") && !visible("record-switch")');
  console.log("Cross-page matches in long lines, duplicate JSON keys and number preservation passed.");
  await size(1280,800);
  await act('select(2)');
  await until('visible("record-large")');
  await tap("record-large");
  await page.key("Escape");
  await until('!dlg.open && !el("record-file").childElementCount');
  await delay(250);
  await expect('!raw.textContent && !visible("record-pages") && !grid.querySelector("td")');
  console.log("File boundaries, stale reads, search replacement, identical names, malformed JSON and close passed.");
});
