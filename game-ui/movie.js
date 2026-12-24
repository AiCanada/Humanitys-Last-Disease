// Render the current view or a sequence of local files without screen or microphone access.
(() => {
  const control = (name) => document.getElementById("movie-" + name);
  const mode = control("mode");
  const picker = control("files");
  const fileCount = control("file-count");
  const duration = control("duration");
  const custom = control("custom");
  const customSeconds = control("seconds");
  const cycles = control("cycles");
  const dimension = control("size");
  const preference = control("encoder");
  const detail = control("fine");
  const estimate = control("estimate");
  const smooth = control("smooth");
  const loop = control("loop");
  const sampling = control("sampling");
  const start = control("start");
  const pause = control("pause");
  const progress = control("progress");
  const counter = control("count");
  const cancel = control("cancel");
  const download = control("download");
  const preview = control("preview");
  const status = control("status");
  const fps = 24;
  const {sizes,configuration} = window.packMP4 || {};
  const supported = new Map();
  const fineModes = new Map();
  let available = false;
  let phoneEncoder;
  let phoneDetail = false;
  let loading = true;
  let viewer;
  let active = null;
  let clipURL = "";
  let generations = [];
  let invalidFiles = false;

  function message(text, error = false) {
    status.textContent = text;
    status.dataset.error = String(error);
    if (active?.started) viewer.describe?.(text);
  }

  function clipSeconds() {
    if (mode.value === "generations") return generations.length ? Number((generations.length / fps).toFixed(2)) : null;
    const value = Number(duration.value === "custom" ? customSeconds.value : duration.value);
    return Number.isInteger(value) && value >= 1 && value <= 30 ? value : null;
  }

  function showSampling() {
    const seconds = clipSeconds();
    const frames = viewer?.frameCount;
    const perCycle = Math.floor(seconds * fps / Number(cycles.value));
    sampling.hidden = !frames || !seconds || frames <= perCycle;
    sampling.textContent = sampling.hidden ? "" :
      "Each cycle will show " + perCycle + " of " + frames + " frames. A longer clip or fewer cycles shows more frames.";
  }

  const settings = ()=>configuration(Number(dimension.value),fps,preference.value,
    detail.checked && !detail.parentElement.hidden);
  function controls() {
    start.hidden = Boolean(active);
    pause.hidden = !active;
    pause.disabled = Boolean(active?.finishing);
    control("meter").hidden = !active;
    cancel.hidden = !active;
    const locked = loading || !available || !viewer || Boolean(active);
    const sequence = mode.value === "generations";
    for (const item of dimension.options) {
      const size = Number(item.value);
      item.disabled = phoneEncoder ? size!==720 : !supported.has(size) || (size!==720 && !viewer?.highResolution);
    }
    if (available && viewer && dimension.selectedOptions[0]?.disabled) {
      dimension.value = Array.from(dimension.options).find(item=>!item.disabled)?.value || "720";
    }
    dimension.disabled = locked;
    const options = supported.get(Number(dimension.value));
    const choices = Array.from(preference.options);
    for (const item of choices) item.disabled = !options?.has(item.value);
    if (preference.selectedOptions[0]?.disabled) {
      preference.value = choices.find(item=>!item.disabled)?.value || "no-preference";
    }
    control("encoding").hidden = Boolean(phoneEncoder) || !(options?.size > 1);
    preference.disabled = locked || control("encoding").hidden;
    detail.parentElement.hidden = phoneEncoder ? !phoneDetail :
      !fineModes.get(Number(dimension.value))?.has(preference.value);
    detail.disabled = locked || detail.parentElement.hidden;
    estimate.hidden = !available || !viewer || !clipSeconds() || (sequence && !generations.length);
    if (!estimate.hidden) estimate.textContent = window.packMP4.estimate(settings(),clipSeconds());
    smooth.disabled = locked || !viewer?.smoothing;
    smooth.parentElement.hidden = !viewer?.smoothing;
    picker.disabled = locked;
    control("explorer").inert = locked;
    fileCount.hidden = !sequence;
    fileCount.dataset.error = String(invalidFiles);
    fileCount.textContent = !sequence ? "" : invalidFiles ? "Choose nonempty PDB or mmCIF files up to 12 MiB each." :
      !generations.length ? "Choose at least one generation file." :
      generations.length === 1 ? `1 file · 1 frame · ${clipSeconds()}s` :
      `${generations.length} files · ${generations.length} frames · ${clipSeconds()}s`;
    start.disabled = locked || !viewer.canRecord || dimension.selectedOptions[0]?.disabled || (sequence && !generations.length);
    control("timing").hidden = sequence;
    duration.disabled = cycles.disabled = locked || sequence;
    custom.hidden = duration.value !== "custom";
    customSeconds.disabled = locked || sequence || custom.hidden;
    loop.disabled = locked && !clipURL;
    download.hidden = !clipURL || Boolean(active);
    preview.hidden = download.hidden;
    preview.loop = loop.checked;
    showSampling();
  }

  function finish(job, text, error = false) {
    if (!job || job !== active) return;
    const restoreFocus = [pause,cancel].includes(document.activeElement);
    active = null;
    job.controller.abort();
    clearTimeout(job.watchdog);
    job.wake?.();
    try {
      if (job.encoder && job.encoder.state !== "closed") job.encoder.close();
    } catch { /* A backgrounded codec may already have been reclaimed. */ }
    try {
      if (job.started) viewer.end();
    } finally {
      controls();
      message(text, error);
      if (restoreFocus) start.focus({preventScroll:true});
    }
  }

  // A stalled queue, missing worker reply or pending flush must never
  // permanently lock the viewer. Paused time does not count as a stall.
  function watch(job) {
    clearTimeout(job.watchdog);
    if (job !== active || job.paused || document.hidden) return;
    job.watchdog = setTimeout(() => {
      finish(job, "Recording stopped after 45 seconds without progress. Try a smaller size or another encoder.", true);
    }, 45000);
  }

  function updatePause() {
    const job = active;
    if (!job) return;
    job.paused = !job.finishing && (job.manual || document.hidden);
    watch(job);
    if (job.finishing) return;
    pause.textContent = job.manual ? "Resume recording" : "Pause recording";
    message(job.paused ? "Recording paused." : "Recording MP4");
    if (!job.paused) job.wake?.();
  }

  async function waitForResume(job) {
    while (active === job && job.paused) {
      await new Promise(resolve => { job.wake = resolve; });
      job.wake = null;
    }
  }

  function advance(job, value) {
    progress.value = value;
    counter.textContent = value + " / " + progress.max;
    watch(job);
  }

  function stop() {
    finish(active, "Recording cancelled.");
  }

  async function record() {
    if (loading || !available || !viewer?.canRecord || active) return;
    const files = mode.value === "generations" ? generations : null;
    if (files && !files.length) return;
    const size = Number(dimension.value);
    if (!sizes?.includes(size) || dimension.selectedOptions[0]?.disabled) return;
    const config = settings();
    const seconds = clipSeconds();
    if (seconds === null) {
      message("Enter a whole number of seconds from 1 to 30.", true);
      customSeconds.focus();
      return;
    }
    const repeats = files ? 1 : Number(cycles.value);
    if (!Number.isInteger(repeats) || repeats < 1 || repeats > 4) {
      message("Choose 1 to 4 cycles.", true);
      return;
    }

    const count = files ? files.length : Math.round(seconds * fps);
    const focusAction = document.activeElement === start;
    const job = {manual:false, paused:false, finishing:false,controller:new AbortController()};
    active = job;
    const fail = () => finish(job, "Could not record an MP4. Check the 3D view and browser video support.", true);
    try {
      if (viewer.begin(size,smooth.checked && !smooth.disabled) === false) {
        finish(job, "The 3D viewer is busy. Try again when it is ready.", true);
        return;
      }
      job.started = true;
      preview?.pause();
      progress.max = count;
      advance(job, 0);
      controls();
      updatePause();
      if (focusAction) pause.focus({preventScroll:true});

      // A fixed-size opaque frame keeps a transparent WebGL view readable and
      // prevents panel resizes from changing the encoder's dimensions mid-clip.
      const frame = document.createElement("canvas");
      frame.width = frame.height = size;
      const context = frame.getContext("2d", { alpha: false });
      let backdrop = viewer.backdrop(context,size);
      if (!backdrop) {
        const center = size / 2;
        backdrop = context.createRadialGradient(center, center, 0, center, center, center * Math.SQRT2);
        backdrop.addColorStop(0, "#123840");
        backdrop.addColorStop(1, "#04080c");
      }
      context.fillStyle = backdrop;
      context.imageSmoothingQuality = "high";
      const chunks = [];
      let description;
      const local = phoneEncoder;
      const encoder = job.encoder = local ? local() : new VideoEncoder({
        output(chunk, metadata) {
          if (active !== job) return;
          description ??= metadata?.decoderConfig?.description;
          chunks.push(chunk);
          watch(job);
        },
        error: fail,
      });
      if (local) await encoder.configure(config);
      else encoder.configure(config);
      // At 24 fps every allowed cycle count divides a whole second evenly.
      const perCycle = count / repeats;
      const frames = viewer.frameCount;
      // Fixed timestamps decouple playback from display refresh. On a fast
      // renderer, encode a few frames per repaint while leaving time for input.
      let yieldAt = 0;
      for (let i = 0; i < count; i++) {
        if (job.paused || i % 4 === 0 || performance.now() >= yieldAt || encoder.encodeQueueSize > 5) {
          do {
            await new Promise(requestAnimationFrame);
            if (job.paused) await waitForResume(job);
            if (active !== job) return;
          } while (encoder.encodeQueueSize > 5);
          yieldAt = performance.now() + 8;
        }
        let source;
        if (files) {
          // Read only the next generation. Never sample, skip or repeat files.
          const {file, format} = files[i];
          try {
            const text = await file.text();
            if (job.paused) await waitForResume(job);
            if (active !== job) return;
            source = viewer.generation(text, format, size);
          } catch {
            finish(job, `Cannot read ${file.name}. Choose one model with valid coordinates per file.`, true);
            return;
          }
        } else {
          // Downsampling still shows both selected endpoints. Longer clips hold
          // saved frames for equal intervals without inventing intermediate poses.
          const sample = i % perCycle;
          const offset = frames > perCycle
            ? Math.round(sample * (frames - 1) / (perCycle - 1))
            : Math.floor(sample * frames / perCycle);
          source = await viewer.turn(i ? 360 * repeats / count : 0, offset);
          if (job.paused) await waitForResume(job);
          if (active !== job) return;
        }
        if (!source.width || !source.height) throw new Error("Viewer canvas unavailable");
        const scale = size / Math.max(source.width, source.height);
        const width = source.width * scale;
        const height = source.height * scale;
        context.fillRect(0, 0, size, size);
        context.drawImage(source, (size - width) / 2, (size - height) / 2, width, height);
        const timestamp = Math.round(1e6 * i / fps);
        const keyFrame = i % (2 * fps) === 0;
        if (local) {
          await encoder.encodeCanvas(frame, timestamp, keyFrame);
          if (active !== job) return;
        } else {
          const videoFrame = new VideoFrame(frame, { timestamp });
          try {
            encoder.encode(videoFrame, { keyFrame });
          } finally {
            videoFrame.close();
          }
        }
        if (active !== job) return;
        advance(job, i + 1);
      }
      if (job.paused) await waitForResume(job);
      if (active !== job) return;
      job.finishing = true;
      if (document.activeElement === pause) cancel.focus({preventScroll:true});
      pause.disabled = true;
      message("Finalizing MP4…");
      const phoneClip = local ? await encoder.flush(count) : await encoder.flush();
      if (active !== job) return;
      if (!local && (chunks.length !== count || !description)) return fail();
      const clip = local ? phoneClip : window.packMP4({ chunks, description, width: size, height: size, fps });
      if (!clip?.size || clip.type !== "video/mp4") return fail();
      if (window.StructureExport) {
        try { await window.StructureExport.verifyMovie(clip,size,count,fps,job.controller.signal); }
        catch {
          finish(job,"The new MP4 failed its playback check. Try another size or encoder.",true);
          return;
        }
        if (active!==job) return;
      }
      const previous = clipURL;
      clipURL = URL.createObjectURL(clip);
      if (previous) URL.revokeObjectURL(previous);
      download.href = clipURL;
      download.download = "atomic-view.mp4";
      preview.src = clipURL;
      finish(job, `MP4 ready · ${seconds}s · ${size} × ${size} · ${(clip.size / 1e6).toFixed(2)} MB`);
    } catch {
      fail();
    }
  }

  start.addEventListener("click", record);
  pause.addEventListener("click", () => {
    if (!active || active.finishing) return;
    active.manual = !active.manual;
    updatePause();
  });
  cancel.addEventListener("click", stop);
  dimension.addEventListener("change", controls);
  preference.addEventListener("change", controls);
  detail.addEventListener("change", controls);
  window.addEventListener("game-language-change", controls);
  duration.addEventListener("change", controls);
  cycles.addEventListener("change", showSampling);
  mode.addEventListener("change", controls);
  customSeconds.addEventListener("input", showSampling);
  loop.addEventListener("change", () => { preview.loop = loop.checked; });
  document.addEventListener("visibilitychange", updatePause);
  window.addEventListener("pagehide", stop);
  controls();
  async function checkSupport() {
    if (sizes && window.VideoFrame && window.VideoEncoder) {
      await Promise.all(sizes.map(async size=>{
        const choices = new Set(), fine = new Set();
        await Promise.all(Array.from(preference.options,async ({value})=>{
          const [normal,high] = await Promise.all([false,true].map(mode=>
            window.packMP4.supports(configuration(size,fps,value,mode))));
          if (normal) choices.add(value);
          if (normal && high) fine.add(value);
        }));
        if (choices.size) supported.set(size, choices);
        if (fine.size) fineModes.set(size,fine);
      }));
    }
    available = !!phoneEncoder || supported.size>0;
    controls();
    if (!available) message("MP4 requires a browser with H.264 video encoding support.");
    else message(viewer ? ready : "Recording requires a live 3D view.");
  }
  const ready = "Render locally. Switching tabs pauses recording until you return.";
  void checkSupport();
  window.gameMovie = {
    refresh: controls,
    get phoneEncoder() { return phoneEncoder; },
    get phoneDetail() { return phoneDetail; },
    // The installed Android app can encode rendered frames locally while the
    // connected page is on an HTTP Tailscale origin without WebCodecs.
    setPhoneEncoder(factory,fine=false) {
      if (active || window.VideoEncoder || typeof factory !== "function") return;
      phoneEncoder = factory;
      phoneDetail = fine===true;
      available = true;
      controls();
      message(ready);
    },
    setGenerations(files, invalid) {
      if (active) return;
      generations = files;
      invalidFiles = invalid;
      mode.value = "generations";
      controls();
      if (available && viewer) message(ready);
    },
    setLoading(value) {
      loading = value;
      controls();
    },
    connect(hooks) {
      stop();
      viewer = hooks;
      controls();
      if (available) message(ready);
    },
    get recording() { return Boolean(active); },
    get phase() { return active?.finishing ? "Finalizing MP4…" : active?.paused ? "Recording paused." : "Recording MP4"; },
    get seconds() { return clipSeconds(); },
    cancel: stop,
  };
})();
