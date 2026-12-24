// Export previews only hold the encoded result for the lifetime of the
// dialog. An export never saves an edit, changes selection or clears undo.
(() => {
  "use strict";
  const text = value=>window.gameLocale?.translate(value) ?? value;
  const $ = (root,selector)=>root.querySelector(selector);
  const number = (value,places)=>value.toLocaleString(document.documentElement.lang || "en",
    {maximumFractionDigits:places});
  function printSize(width,height,density) {
    if (!density) return "";
    const mm = pixels=>number(pixels*25.4/density,1);
    return mm(width)+" × "+mm(height)+" mm · "+density+" "+text("ppi");
  }
  function details(width,height,blob,density) {
    return [width+" × "+height+" px",printSize(width,height,density),
      number(blob.size/1e6,2)+" "+text("MB")].filter(Boolean).join(" · ");
  }
  function buttons(entries) {
    return entries.map(([key,title])=>'<button type="button" data-tool="'+key+'">'+title+'</button>').join("");
  }
  class Preview {
    constructor(title) {
      const dialog = this.dialog = document.createElement("dialog");
      dialog.className = "sv-proof";
      dialog.setAttribute("aria-labelledby","sv-proof-title");
      dialog.innerHTML =
        '<header><div><strong id="sv-proof-title"></strong><div class="sv-file-info" translate="no"></div></div>'+
        '<button type="button" class="sv-dismiss" autofocus></button></header>'+
        '<div class="sv-proof-area" tabindex="0" role="region" aria-labelledby="sv-proof-title"></div>'+
        '<footer><div class="sv-proof-tools"></div><a class="sv-file" hidden></a></footer>';
      this.title = $(dialog,"strong");
      this.title.textContent = title;
      this.info = $(dialog,".sv-file-info");
      this.area = $(dialog,".sv-proof-area");
      this.tools = $(dialog,".sv-proof-tools");
      this.file = $(dialog,".sv-file");
      this.dismiss = $(dialog,".sv-dismiss");
      this.dismiss.textContent = "Close";
      this.dismiss.onclick = ()=>this.close();
      // Handle Escape here before a native close request can also dismiss
      // the standalone dialog underneath a preview opened asynchronously.
      dialog.onkeydown = event=>{
        if (event.key!=="Escape" || event.defaultPrevented || dialog.contains(document.fullscreenElement)) return;
        event.preventDefault();
        event.stopPropagation();
        this.close();
      };
      dialog.oncancel = event=>{ event.preventDefault(); this.close(); };
      dialog.onclose = ()=>this.close();
      this.hide = ()=>this.close();
      window.addEventListener("pagehide",this.hide);
      (document.fullscreenElement || document.body).append(dialog);
      try { dialog.showModal(); }
      catch (error) { this.close(); throw error; }
    }
    close() {
      if (this.closed) return;
      this.closed = true;
      window.removeEventListener("pagehide",this.hide);
      this.cleanup?.();
      if (this.dialog.open) this.dialog.close();
      this.dialog.remove();
      this.area.replaceChildren();
      this.file.removeAttribute("href");
      this.onDismiss?.();
      // WebView reads a blob through the download bridge after the click.
      const url = this.url;
      if (url) setTimeout(()=>URL.revokeObjectURL(url),this.downloading ? 60000 : 0);
    }
    attach(blob,name,label) {
      const url = this.url = URL.createObjectURL(blob);
      this.file.href = url;
      this.file.download = name;
      this.file.textContent = label;
      this.file.onclick = ()=>{ this.downloading = true; };
      this.file.hidden = false;
      return url;
    }
    async image(blob,width,height,density,transparent,view,snapshot) {
      const image = document.createElement("img");
      const reference = view.pin;
      image.alt = text("Exported structure");
      image.draggable = false;
      this.info.textContent = details(width,height,blob,density);
      const area = this.area;
      const hasMatte = transparent || reference?.transparent;
      const paper = hasMatte ? buttons([["matte","Background"]]) : "";
      this.tools.innerHTML = '<div class="sv-magnify">'+buttons([["fit","Fit"],["actual","100%"]])+
        '<span class="sv-scale-readout" translate="no"></span></div>'+paper+buttons([["pin","Pin as A"]]);
      area.dataset.matte = hasMatte ? "grid" : "dark";
      const sheet = document.createElement("div");
      sheet.className = "sv-sheet";
      sheet.append(image);
      area.append(sheet);
      const fit = $(this.tools,'[data-tool="fit"]'), actual = $(this.tools,'[data-tool="actual"]');
      const zoomLabel = $(this.tools,".sv-scale-readout");
      let actualSize = false;
      const resize = ()=>{
        if (!area.clientWidth || !area.clientHeight) return;
        const scale = actualSize ? 1 : Math.min(1,area.clientWidth/width,area.clientHeight/height);
        sheet.style.width = Math.max(1,Math.floor(width*scale))+"px";
        sheet.style.height = Math.max(1,Math.floor(height*scale))+"px";
        fit.setAttribute("aria-pressed",String(!actualSize));
        actual.setAttribute("aria-pressed",String(actualSize));
        zoomLabel.textContent = actualSize ? "" : Math.round(scale*100)+"%";
      };
      const zoom = (value,x=.5,y=.5)=>{
        actualSize = value;
        area.toggleAttribute("data-actual",actualSize);
        resize();
        area.scrollLeft = x*image.clientWidth-area.clientWidth/2;
        area.scrollTop = y*image.clientHeight-area.clientHeight/2;
      };
      // The decoded image scrolls natively under touch and arrow keys.
      fit.onclick = ()=>zoom(false);
      actual.onclick = ()=>zoom(true);
      let drag;
      area.onpointerdown = e=>{
        if (!actualSize || e.button || e.pointerType==="touch") return;
        drag = {id:e.pointerId,x:e.clientX+area.scrollLeft,y:e.clientY+area.scrollTop};
        area.setPointerCapture(e.pointerId);
      };
      area.onpointermove = e=>{
        if (e.pointerId!==drag?.id) return;
        area.scrollLeft = drag.x-e.clientX;
        area.scrollTop = drag.y-e.clientY;
      };
      area.onlostpointercapture = ()=>{ drag = null; };
      sheet.ondblclick = e=>zoom(!actualSize,e.offsetX/image.clientWidth,e.offsetY/image.clientHeight);
      if (hasMatte) {
        const matte = $(this.tools,'[data-tool="matte"]');
        const backdrops = {grid:"Checkerboard",light:"White",dark:"Black"};
        const label = ()=>{
          matte.textContent = backdrops[area.dataset.matte];
          matte.title = text("Change preview background");
          matte.setAttribute("aria-label",matte.title+" · "+text(matte.textContent));
        };
        matte.onclick = ()=>{
          area.dataset.matte = {grid:"light",light:"dark",dark:"grid"}[area.dataset.matte];
          label();
        };
        label();
      }
      const observer = new ResizeObserver(resize);
      observer.observe(area);
      this.cleanup = ()=>{
        observer.disconnect();
        if (this.referenceURL) URL.revokeObjectURL(this.referenceURL);
        this.dropComparison = null;
        area.onpointerdown = area.onpointermove = area.onlostpointercapture = null;
        this.tools.replaceChildren();
      };
      resize();
      const pin = $(this.tools,"[data-tool=pin]");
      pin.disabled = true;
      image.src = this.attach(blob,"atomic-view.png","Save PNG");
      this.file.hidden = true;
      await image.decode();
      if (this.closed) return;
      if (image.naturalWidth!==width || image.naturalHeight!==height) throw new Error("Missing PNG pixels");
      if (reference) await this.compare(sheet,image,reference,density);
      if (this.closed) return;
      const sync = ()=>{
        pin.textContent = view.pin ? "Remove pin" : "Pin as A";
        pin.title = text("Compare with the next PNG preview. The pin clears when you leave the file.");
        pin.setAttribute("aria-pressed",String(!!view.pin));
      };
      pin.disabled = false;
      pin.onclick = ()=>{
        this.dropComparison?.();
        view.setPin(view.pin ? null : {blob,transparent,...snapshot});
        this.title.textContent = view.pin ? "Pinned for the next preview" : "PNG preview";
        sync();
      };
      sync();
      this.file.hidden = false;
    }
    async compare(sheet,image,reference,density) {
      const prior = document.createElement("img");
      prior.draggable = false;
      prior.alt = text("Pinned image");
      prior.src = this.referenceURL = URL.createObjectURL(reference.blob);
      await prior.decode();
      if (this.closed) return;
      const group = document.createElement("div"), handle = document.createElement("div");
      group.className = "sv-split-tools";
      group.innerHTML = '<button type="button" data-tool="a">A</button>'+
        '<input type="range" min="0" max="100" step="1" value="50">'+
        '<button type="button" data-tool="b">B</button>';
      const bar = $(group,"input");
      bar.setAttribute("aria-label",text("Comparison divider"));
      const left = $(group,"[data-tool=a]"), right = $(group,"[data-tool=b]");
      left.title = text("A · Pinned");
      right.title = text("B · Current");
      left.setAttribute("aria-label",left.title);
      right.setAttribute("aria-label",right.title);
      handle.className = "sv-divider";
      handle.setAttribute("aria-hidden","true");
      handle.innerHTML = '<span>‹ ›</span>';
      sheet.append(prior,handle);
      const pct = value=>Math.max(0,Math.min(100,Math.round(value)));
      const divide = value=>{
        const t = pct(value);
        bar.value = t;
        const label = "A "+t+"% · B "+(100-t)+"%";
        bar.setAttribute("aria-valuetext",label);
        bar.title = label;
        image.style.clipPath = "inset(0 0 0 "+t+"%)";
        prior.style.clipPath = "inset(0 "+(100-t)+"% 0 0)";
        handle.hidden = !t || t===100;
        handle.style.left = t+"%";
        left.setAttribute("aria-pressed",String(t===100));
        right.setAttribute("aria-pressed",String(t===0));
      };
      const move = e=>{
        if (handle.hasPointerCapture(e.pointerId)) {
          const box = sheet.getBoundingClientRect();
          divide((e.clientX-box.left)/box.width*100);
        }
      };
      handle.onpointerdown = e=>{
        if (e.button || !e.isPrimary) return;
        e.stopPropagation();
        handle.setPointerCapture(e.pointerId);
      };
      handle.onpointermove = move;
      handle.ondblclick = e=>{ e.stopPropagation(); divide(50); };
      bar.oninput = ()=>divide(bar.valueAsNumber);
      left.onclick = ()=>divide(bar.value==="100" ? 50 : 100);
      right.onclick = ()=>divide(bar.value==="0" ? 50 : 0);
      this.tools.prepend(group);
      const pair = document.createElement("button");
      pair.type = "button";
      pair.dataset.tool = "pair";
      pair.textContent = "Save pair";
      pair.title = text("Save both images side by side at their original pixel sizes.");
      this.tools.append(pair);
      const pin = $(this.tools,"[data-tool=pin]");
      const note = document.createElement("div");
      note.className = "sv-pair-note";
      note.setAttribute("role","status");
      const width = image.naturalWidth+prior.naturalWidth;
      const height = Math.max(image.naturalHeight,prior.naturalHeight);
      this.info.after(note);
      const initial = this.info.textContent;
      const info = "A · "+prior.naturalWidth+" × "+prior.naturalHeight+" px   /   B · "+initial;
      this.info.textContent = info;
      this.title.textContent = "A · Pinned / B · Current";
      this.file.textContent = "Save B";
      divide(50);
      const mismatched = image.naturalWidth!==prior.naturalWidth || image.naturalHeight!==prior.naturalHeight;
      const explain = ()=>note.textContent = mismatched ?
        "Different sizes. The preview fits A inside B. The pair keeps the original pixel sizes." : "";
      explain();
      pair.onclick = async()=>{
        if (pair.disabled) return;
        pin.disabled = pair.disabled = true;
        note.textContent = "Preparing pair…";
        const canvas = document.createElement("canvas");
        try {
          canvas.width = width;
          canvas.height = height;
          const context = canvas.getContext("2d");
          context.drawImage(prior,0,Math.floor((height-prior.naturalHeight)/2));
          context.drawImage(image,prior.naturalWidth,Math.floor((height-image.naturalHeight)/2));
          const blob = await window.StructureExport.png(canvas,density);
          if (this.closed) return;
          const link = document.createElement("a"), url = URL.createObjectURL(blob);
          link.href = url;
          link.download = "atomic-comparison.png";
          link.click();
          setTimeout(()=>URL.revokeObjectURL(url),60000);
          note.textContent = text("Pair ready")+" · "+width+" × "+height+" px";
        } catch {
          note.textContent = "Pair unavailable. Try two smaller PNGs.";
        } finally {
          canvas.width = canvas.height = 0;
          pin.disabled = pair.disabled = false;
        }
      };
      this.dropComparison = ()=>{
        this.dropComparison = null;
        prior.remove();
        handle.remove();
        group.remove();
        pair.remove();
        note.remove();
        image.style.clipPath = "";
        this.info.textContent = initial;
        this.title.textContent = "PNG preview";
        this.file.textContent = "Save PNG";
        URL.revokeObjectURL(this.referenceURL);
        this.referenceURL = null;
      };
    }
  }
  const fps = 24;
  const field = (name,caption,values)=>'<label><span>'+caption+'</span><select data-turn="'+name+'">'+
    values.map(([value,label])=>'<option value="'+value+'">'+label+'</option>').join("")+'</select></label>';
  function turnControls() {
    if (!window.StructureExport) return "";
    return '<details class="sv-turn"><summary>360° export</summary><div class="sv-stack">'+
      field("format","Format",[["mp4","MP4"],["png","Animated PNG"]])+
      '<div class="sv-row">'+field("size","Square size",[512,720,1080,1440,2160].map(n=>[n,n+" px"]))+
      field("seconds","Duration",[2,4,6,10].map(n=>[n,n+" s"]))+'</div>'+
      '<label class="sv-toggle" hidden><input type="checkbox" data-turn="fine" checked><span>High detail</span></label>'+
      '<small class="sv-estimate" translate="no" hidden></small>'+
      '<label class="sv-toggle" hidden><input type="checkbox" data-turn="alpha"><span>Transparent background</span></label>'+
      '<small>One full turn at 24 fps. Fits the whole structure and hides tools and labels.</small>'+
      '<small class="sv-turn-info" hidden>Lossless animation up to 128 MiB. Choose a smaller size for long clips.</small>'+
      '<small role="status" class="sv-turn-support"></small>'+
      '<button type="button" class="sv-render">Create preview</button></div></details>';
  }
  async function supportsMP4(size,fine) {
    if (window.gameMovie?.phoneEncoder) return size===720 && (!fine || window.gameMovie.phoneDetail);
    return window.packMP4.supports(window.packMP4.configuration(size,fps,"no-preference",fine));
  }
  function bindTurn(root,view) {
    const panel = $(root,".sv-turn");
    if (!panel) return;
    const control = name=>$(panel,'[data-turn="'+name+'"]');
    const format = control("format"), size = control("size"), seconds = control("seconds");
    const alpha = control("alpha"), button = $(panel,".sv-render"), status = $(panel,".sv-turn-support");
    const mp4 = format.options[0], preset = {mp4:720,png:720};
    const fine = control("fine"), estimate = $(panel,".sv-estimate");
    const detailed = ()=>!fine.parentElement.hidden && fine.checked;
    let available, high;
    seconds.value = "4";
    size.value = "720";
    button.disabled = true;
    const sync = ()=>{
      const png = format.value==="png";
      for (const option of size.options) {
        const n = +option.value;
        option.hidden = option.disabled = png ? n>1080 : !available?.includes(n);
      }
      size.value = String(preset[format.value]);
      if (size.selectedOptions[0]?.disabled) size.value = String(available?.[0] || 720);
      alpha.parentElement.hidden = $(panel,".sv-turn-info").hidden = !png;
      fine.parentElement.hidden = png || !high?.includes(+size.value);
      estimate.hidden = png || !available?.length;
      if (!estimate.hidden) estimate.textContent = window.packMP4.estimate(
        window.packMP4.configuration(+size.value,fps,"no-preference",detailed()),+seconds.value);
      status.textContent = !available ? "Checking video support…" :
        mp4.disabled ? "MP4 is unavailable here. Animated PNG works offline." : "";
      button.disabled = !png && !available?.length;
    };
    panel.addEventListener("toggle",async()=>{
      if (!panel.open || available?.length) return;
      sync();
      const sizes = window.packMP4?.sizes || [];
      const [support,detail] = await Promise.all([false,true].map(mode=>
        Promise.all(sizes.map(size=>supportsMP4(size,mode)))));
      available = sizes.filter((_,i)=>support[i]);
      high = sizes.filter((_,i)=>detail[i]);
      mp4.disabled = !available.length;
      if (mp4.disabled) format.value = "png";
      sync();
    });
    format.onchange = seconds.onchange = fine.onchange = sync;
    size.onchange = ()=>{ preset[format.value] = +size.value; sync(); };
    button.onclick = ()=>render(view,{size:+size.value,seconds:+seconds.value,png:format.value==="png",
      transparent:format.value==="png" && alpha.checked,fine:detailed()});
  }
  // Encoding can continue after the dialog closes. Settle promptly on
  // cancellation and ignore any late callbacks from an old job.
  function step(work,signal) {
    return new Promise((resolve,reject)=>{
      signal.throwIfAborted();
      const clear = ()=>{
        clearTimeout(timer);
        signal.removeEventListener("abort",abort);
      };
      const abort = ()=>{ clear(); reject(signal.reason); };
      const timer = setTimeout(()=>{
        clear();
        reject(new Error("Encoder timed out"));
      },35000);
      signal.addEventListener("abort",abort,{once:true});
      Promise.resolve().then(work).then(value=>{ clear(); resolve(value); },error=>{ clear(); reject(error); });
    });
  }
  function progress(dialog,signal,size,count) {
    const canvas = document.createElement("canvas");
    canvas.width = canvas.height = size;
    canvas.className = "sv-motion";
    const context = canvas.getContext("2d");
    dialog.area.append(canvas);
    dialog.dismiss.textContent = "Cancel";
    dialog.tools.innerHTML = buttons([["pause","Pause recording"]])+
      '<progress aria-label="Frames rendered"></progress><span class="sv-counter" translate="no"></span>';
    const pause = $(dialog.tools,"button"), bar = $(dialog.tools,"progress"), countLabel = $(dialog.tools,"span");
    bar.max = count;
    let manual = false, wake;
    const resume = ()=>{
      if (document.hidden || manual) return;
      wake?.();
    };
    pause.onclick = ()=>{
      manual = !manual;
      pause.textContent = manual ? "Resume recording" : "Pause recording";
      resume();
    };
    document.addEventListener("visibilitychange",resume,{signal});
    return {
      canvas,context,
      update(done) {
        bar.value = done;
        countLabel.textContent = done+" / "+count;
      },
      async next() {
        signal.throwIfAborted();
        if (manual || document.hidden) {
          await new Promise((resolve,reject)=>{
            const abort = ()=>reject(signal.reason);
            signal.addEventListener("abort",abort,{once:true});
            wake = ()=>{ signal.removeEventListener("abort",abort); wake = null; resolve(); };
          });
        }
        // Yield to paint and input even when the encoder is synchronous.
        await new Promise(resolve=>setTimeout(resolve,0));
        signal.throwIfAborted();
        if (manual || document.hidden) return this.next();
      },
      finish() {
        if (document.activeElement===pause) dialog.dismiss.focus();
        pause.disabled = true;
        dialog.title.textContent = "Checking preview…";
        document.removeEventListener("visibilitychange",resume);
      },
    };
  }
  async function showClip(dialog,blob,png,size,seconds,canvas,signal) {
    const media = document.createElement(png ? "img" : "video");
    media.className = "sv-motion";
    dialog.info.textContent = [details(size,size,blob),seconds+" s",fps+" "+text("fps")].join(" · ");
    const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
    dialog.tools.replaceChildren();
    if (png) {
      media.alt = text("Rotating structure");
      media.src = dialog.attach(blob,"atomic-turn.png","Save animated PNG");
      dialog.file.hidden = true;
      await step(()=>media.decode(),signal);
      if (media.naturalWidth!==size || media.naturalHeight!==size) throw Error("Missing animation");
      const toggle = document.createElement("button");
      toggle.type = "button";
      toggle.dataset.tool = "motion";
      const play = motion=>{
        toggle.textContent = motion ? "Show still" : "Play animation";
        dialog.area.replaceChildren(motion ? media : canvas);
      };
      toggle.onclick = ()=>play(!media.isConnected);
      dialog.tools.append(toggle);
      play(!reduce);
      dialog.file.hidden = false;
    } else {
      media.controls = media.muted = media.loop = media.playsInline = true;
      media.setAttribute("aria-label",text("Rotating structure"));
      media.src = dialog.attach(blob,"atomic-turn.mp4","Save MP4");
      dialog.area.replaceChildren(media);
      if (!reduce) media.play().catch(()=>{});
    }
    dialog.cleanup = ()=>{
      if (!png) media.pause();
      media.removeAttribute("src");
      if (!png) media.load();
    };
    dialog.title.textContent = png ? "Animated PNG" : "MP4 preview";
    dialog.dismiss.textContent = "Close";
  }
  async function render(view,{size,seconds,png,transparent,fine}) {
    const editor = view.editor?.editor;
    if (view.locked || view.exporting || view.previewWindow || !view.model || view.editor?.drag || editor?.busy) return;
    view.flushSlides();
    if (view.surface.job) return view.status("Wait for the surface to finish.");
    if (editor?.inserting) return view.status("Finish placement before recording.");
    const count = seconds*fps;
    const controller = new AbortController(), {signal} = controller;
    let dialog, frames, encoder, resume;
    let released = false;
    const release = ()=>{
      if (released) return;
      released = true;
      try { encoder?.close?.(); }
      finally {
        try { frames?.restore(); }
        finally {
          view.exporting = false;
          if (editor) editor.busy = false;
        }
      }
    };
    try {
      view.interaction(false);
      view.exporting = true;
      if (editor) editor.busy = true;
      resume = view.host.suspend?.();
      dialog = view.previewWindow = new Preview("Rendering 360°…");
      dialog.onDismiss = ()=>{
        if (view.previewWindow===dialog) view.previewWindow = null;
        resume?.();
      };
      dialog.cleanup = ()=>{
        controller.abort();
        release();
      };
      if (transparent) dialog.area.dataset.matte = "grid";
      const ui = progress(dialog,signal,size,count);
      ui.update(0);
      frames = view.captureFrames(size,size,transparent,true);
      dialog.info.textContent = [png ? text("Animated PNG") : "MP4",size+" × "+size+" px",
        seconds+" s",fps+" "+text("fps"),frames.smooth ? "4×" : ""].filter(Boolean).join(" · ");
      const api = window.StructureExport;
      encoder = png ? new api.Animation(size,size,count,fps) :
        new api.Movie(size,count,fps,window.gameMovie?.phoneEncoder,fine);
      if (encoder.connected) await step(()=>encoder.connected,signal);
      for (let i=0;i<count;i++) {
        await ui.next();
        frames.draw(ui.context,i,count);
        await step(()=>encoder.add(ui.canvas),signal);
        ui.update(i+1);
      }
      ui.finish();
      const blob = await step(()=>encoder.finish(),signal);
      release();
      if (!png) await api.verifyMovie(blob,size,count,fps,signal);
      signal.throwIfAborted();
      await showClip(dialog,blob,png,size,seconds,ui.canvas,signal);
      view.status(text("Preview ready")+" · "+size+" × "+size);
    } catch (error) {
      const cancelled = signal.aborted;
      dialog?.close();
      if (!dialog) resume?.();
      if (cancelled) {
        if (view.model && !view.exporting && !view.previewWindow) view.status("Recording cancelled.");
      } else if (error.name==="QuotaExceededError") {
        view.status("Animation exceeds 128 MiB. Try a smaller size or shorter duration.");
      } else view.status(png ? "Animation unavailable. Try a smaller size." :
        "MP4 could not be verified. Try a smaller size or animated PNG.");
    } finally {
      release();
      controller.abort();
    }
  }
  window.StructureStudio = {Preview,printSize,turnControls,bindTurn};
})();
