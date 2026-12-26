// The same reader runs synchronously for small previews and in a dedicated
// worker for larger local files. Retain sparse page offsets, never a second
// copy of a delimited file or a list of every matching line.
(() => {
  const KiB = 1024;
  const autoLimit = 2048 * KiB, fileLimit = 64 * 1024 * KiB;
  const columnLimit = 1024, visibleColumns = 16;
  const pageChars = 96 * KiB;
  const fold = globalThis.gameLocale?.fold ?? (text => {
    if (!/[^\x00-\x7f]/.test(text)) return text.toLowerCase();
    return text.normalize("NFD").replace(/\p{Mark}/gu, "").toLowerCase().replace(/[’]/g, "'");
  });

  // A quoted field may contain separators, doubled quotes and line breaks.
  // Reject the table as a whole on malformed input. Text stays available.
  function delimited(text, separator) {
    const plain = !text.includes('"');
    const boundary = plain ? /[\r\n]/g : separator === "\t" ? /[\t\r\n]/g : /[,\r\n]/g;
    return start => {
      let row = [];
      for (let i=start; i<text.length || row.length;) {
        const first = i;
        if (text[i] === '"') {
          do {
            const end = text.indexOf('"', i+1);
            if (end < 0 || end-start > pageChars) return;
            i = end+1;
          } while (text[i] === '"');
          row.push(text.slice(first+1, i-1).replaceAll('""','"'));
        } else {
          boundary.lastIndex = i;
          i = boundary.test(text) ? boundary.lastIndex-1 : text.length;
          if (i-start > pageChars) return;
          const value = text.slice(first,i);
          if (plain) row = value.split(separator, columnLimit+1);
          else if (value.includes('"')) return;
          else row.push(value);
        }
        if (row.length > columnLimit) return;
        const c = text[i++];
        if (c === separator) continue;
        if (c !== undefined && c !== "\n" && c !== "\r") return;
        if (c === "\r" && text[i] === "\n") i++;
        return {row, next:i};
      }
    };
  }

  // JSON.parse can silently replace repeated keys, negative zero or precise
  // numbers. A table or reformat is safe only if compacting the original
  // preserves every token in order, including whitespace inside strings.
  function roundTrips(text, data, savedCsv) {
    let compact;
    try { compact = JSON.stringify(data); } catch { return false; }
    if (compact === text) return true;
    let quoted = false, escaped = false, at = 0;
    for (let i=0; i<text.length; ++i) {
      const c = text[i];
      if (!quoted && (c === " " || c === "\r" || c === "\n" || c === "\t")) continue;
      // The saved CSV endpoint escapes non-ASCII text in JSON. Match one
      // UTF-16 unit at a time, only inside string tokens. Keep literal
      // backslashes, duplicate keys and numeric token checks unchanged.
      if (savedCsv && quoted && !escaped && c === "\\" && text[i+1] === "u") {
        const code = parseInt(text.slice(i+2,i+6),16);
        if (code >= 128 && code === compact.charCodeAt(at)) {
          i += 5;
          at++;
          continue;
        }
      }
      if (c !== compact[at++]) return false;
      if (escaped) escaped = false;
      else if (c === "\\") escaped = true;
      else if (c === '"') quoted = !quoted;
    }
    return at === compact.length;
  }

  // Bound the whitespace added by pretty-printing deeply nested documents.
  function formatted(text, data) {
    if (text.length > 192 * KiB || /\d{16}/.test(text)) return text;
    let depth = 0, estimate = text.length;
    for (const token of text.matchAll(/"(?:[^"\\]|\\.)*"|[[\]{},]/g)) {
      if (token[0].length !== 1) continue;
      if (token[0] === "[" || token[0] === "{") depth++;
      if (token[0] === "]" || token[0] === "}") depth--;
      estimate += 2*depth + 2;
      if (depth > 32 || estimate > autoLimit) return text;
    }
    return JSON.stringify(data, null, 2);
  }

  function jsonTable(data) {
    if (!data || typeof data !== "object") return;
    const {columns,rows} = data;
    const simple = value => value === null || (typeof value !== "object" &&
      (typeof value !== "number" || (Number.isFinite(value) && (!Number.isInteger(value) || Number.isSafeInteger(value)))));
    const fits = values => Array.isArray(values) && values.every(simple) &&
      values.reduce((sum,value) => sum + String(value).length, 0) <= pageChars;
    if (!Array.isArray(columns) || !columns.length || columns.length > columnLimit || !fits(columns) ||
        !Array.isArray(rows) || !rows.every(row=>row?.length===columns.length && fits(row))) return;
    return {columns, start:0, end:rows.length, read:i=>({row:rows[i], next:i+1}),
      limited:data.moreRows===true, metadata:Object.keys(data).some(key=>!["columns","rows","moreRows"].includes(key))};
  }

  const between = (n, min, max) => Math.min(max, Math.max(min, Number.isSafeInteger(n) ? n : min));
  const newIndex = query => ({query, pages:[], total:0, matches:0});

  function boundary(text, to, end) {
    if (to >= end) return end;
    return /[\ud800-\udbff]/.test(text[to-1]) || (text[to-1]==="\r" && text[to]==="\n") ? to-1 : to;
  }

  // Search long, unwrapped lines in bounded chunks. Carry just enough of
  // the normalized text to find a match that crosses a page boundary.
  function* matchingParts(text, start, end, query) {
    const blocks = [];
    let prefix = "", count = 0, shown = start;
    function original(position) {
      const block = blocks.find(b=>b.limit>position);
      if (!block) return blocks.at(-1).end;
      let lo = block.start, hi = block.end;
      const within = position-block.offset;
      if (block.ascii) return lo+within;
      // Decomposed accents may occupy several code units in the source.
      while (lo < hi) {
        const middle = Math.floor((lo+hi)/2);
        if (fold(text.slice(block.start,middle)).length<=within) lo = middle+1;
        else hi = middle;
      }
      return boundary(text,lo-1,end);
    }
    for (let from=start; from<end;) {
      const to = boundary(text,from+pageChars,end);
      const raw = text.slice(from,to), part = fold(raw);
      const span = prefix+part;
      const printed = shown>from ? prefix.length+fold(text.slice(from,Math.min(shown,to))).length : 0;
      const hit = span.indexOf(query, Math.max(0,printed-query.length+1));
      blocks.push({start:from,end:to,offset:count,limit:count+part.length,ascii:!/[\x80-\uffff]/.test(raw)});
      if (hit >= 0) {
        const offset = count-prefix.length+hit;
        const left = original(offset), right = original(offset+query.length);
        if (right>shown) {
          const first = boundary(text,Math.min(left,Math.max(shown,left-96,right-pageChars)),end);
          shown = boundary(text,first+pageChars,end);
          yield {start:first,end:shown,hit:[left-first,Math.min(shown,right)-first]};
        }
      }
      count += part.length;
      prefix = query.length>1 ? span.slice(1-query.length) : "";
      from = to;
    }
  }

  class ReportReader {
    static autoLimit = autoLimit;
    static fileLimit = fileLimit;
    constructor(text, name, local, large = false) {
      this.text = text;
      if (local && /\.(csv|tsv)$/i.test(name)) {
        const read = delimited(text, /\.tsv$/i.test(name) ? "\t" : ",");
        const header = read(0);
        if (header?.row.length > 1 && header.next < text.length) {
          this.table = {columns:header.row, start:header.next, end:text.length, read};
          this.rows = this.scanRows("");
          if (!this.rows) this.table = null;
        }
      } else if (!large) {
        const json = local && /\.json$/i.test(name);
        if (json || text.trimStart().startsWith("{")) {
          let data;
          try { data = JSON.parse(text); } catch (error) { if (json) throw error; }
          if (data !== undefined && roundTrips(text, data, !local && /\.csv$/i.test(name))) {
            if (json) this.text = formatted(text, data);
            this.table = jsonTable(data);
          }
        }
      }
      this.initialTable = Boolean(this.table && !this.table.metadata);
    }

    scanRows(query) {
      const {columns,start,end,read} = this.table;
      const index = newIndex(query);
      const pages = index.pages;
      let chars = 0;
      for (let at=start; at<end;) {
        const entry = read(at);
        if (!entry || entry.row.length !== columns.length) return;
        const {row,next} = entry;
        index.total++;
        if (!query || row.some(value=>fold(String(value)).includes(query))) {
          // JSON's offsets are row numbers. Delimited offsets count characters.
          const size = next-at > 1 ? next-at : row.reduce((n,v)=>n+String(v).length,0);
          if (!pages.length || index.matches-pages.at(-1).first >= 50 || chars+size > pageChars) {
            pages.push({start:at,first:index.matches});
            chars = 0;
          }
          index.matches++;
          chars += size;
        }
        at = next;
      }
      return index;
    }

    scanLines(query) {
      const index = newIndex(query);
      const {text} = this;
      const newline = /\r\n?|\n/g;
      let page;
      for (let at=0; at<text.length;) {
        newline.lastIndex = at;
        const end = newline.exec(text)?.index ?? text.length;
        const next = newline.lastIndex || end;
        index.total++;
        if (next-at > pageChars) {
          page = null;
          const parts = index.pages.length;
          const section = {first:index.matches,last:index.matches+1,part:true};
          if (query) {
            for (const part of matchingParts(text,at,end,query)) index.pages.push({...section,...part});
          } else for (let from=at; from<next;) {
            const to = boundary(text,from+pageChars,next);
            index.pages.push({...section,start:from,end:to});
            from = to;
          }
          if (index.pages.length>parts) index.matches++;
        } else if (!query || fold(text.slice(at,end)).includes(query)) {
          if (!page || index.matches-page.first >= 200 || next-page.start > pageChars) {
            page = {start:at,first:index.matches};
            index.pages.push(page);
          }
          page.end = next;
          page.last = index.matches+1;
          index.matches++;
        }
        at = next;
      }
      return index;
    }

    page({grid=this.initialTable, search="", number=1, column=0} = {}) {
      const query = fold(search.trim());
      grid = Boolean(grid && this.table);
      const key = grid ? "rows" : "lines";
      if (this[key]?.query !== query) this[key] = grid ? this.scanRows(query) : this.scanLines(query);
      const {pages,total,matches} = this[key];
      const pageNo = between(number,1,pages.length || 1);
      const page = pages[pageNo-1];
      const result = {grid,canSwitch:!!this.table,filtered:!!query,total,matches,pages:pages.length,number:pageNo,
        first:page ? page.first+1 : 0,last:page?.last ?? pages[pageNo]?.first ?? matches};
      if (!grid) {
        result.part = Boolean(page?.part);
        if (page?.hit) result.hit = page.hit;
        const text = page ? this.text.slice(page.start,page.end) : "";
        if (!query || result.part) result.text = text;
        else {
          const lines = text.split(/\r\n?|\n/);
          result.text = lines.filter(line=>fold(line).includes(query)).join("\n");
        }
        return result;
      }

      const {columns,read,limited} = this.table;
      const rows = [];
      const hits = new Set();
      for (let at=page?.start; rows.length < result.last-(page?.first ?? 0);) {
        const {row,next} = read(at);
        at = next;
        let match = !query;
        if (query) row.forEach((value,i)=>{
          if (fold(String(value)).includes(query)) { hits.add(i); match = true; }
        });
        if (match) rows.push(row);
      }
      const focus = column || (hits.size ? Math.min(...hits)+1 : 1);
      const start = Math.floor((between(focus,1,columns.length)-1) / visibleColumns) * visibleColumns;
      const end = Math.min(columns.length, start+visibleColumns);
      return {...result, limited, width:columns.length, column:start+1, through:end,
        columns:columns.slice(start,end), rows:rows.map(row=>row.slice(start,end)),
        hitColumns:Array.from(hits,i=>i+1).sort((a,b)=>a-b)};
    }
  }

  if (typeof document !== "undefined") {
    window.ReportReader = ReportReader;
  } else {
    let reader;
    self.onmessage = async ({data}) => {
      try {
        if (data.file) {
          if (data.file.size > fileLimit) throw Error();
          const text = await data.file.text();
          reader = new ReportReader(text, data.file.name, true, data.file.size > autoLimit);
        }
        self.postMessage({page:reader.page(data.request)});
      } catch (error) {
        self.postMessage({error:error instanceof SyntaxError ? "json" : "read"});
      }
    };
  }
})();
