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
  const smooth = control("smooth");
  const loop = control("loop");
  const sampling = control("sampling");
  const start = control("start");
  const cancel = control("cancel");
  const download = control("download");
  const preview = control("preview");
  const status = control("status");
  const fps = 24;
  // Constrained to the current encoder's supported H.264 levels. Give
  // each size the same bit budget per pixel as the original 720 clip.
  const levels = {720:"1f",1080:"28",1440:"2a",2160:"33"};
  const supported = new Set();
  function formatFor(size) {
    return {codec:"avc1.4200"+levels[size],width:size,height:size,framerate:fps,
      bitrate:Math.round(4_000_000*(size/720)**2),avc:{format:"avc"},latencyMode:"realtime"};
  }
  let available = false;
  let phoneEncoder;
  let loading = true;
  let viewer;
  let active = null;
  let clipURL = "";
  let generations = [];
  let invalidFiles = false;

  function message(text, error = false) {
    status.textContent = text;
    status.dataset.error = String(error);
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

  function controls() {
    start.hidden = Boolean(active);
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
    active = null;
    if (job.encoder && job.encoder.state !== "closed") job.encoder.close();
    if (job.started) viewer.end();
    controls();
    message(text, error);
  }

  function stop() {
    finish(active, "Recording cancelled.");
  }

  async function record() {
    if (loading || !available || !viewer?.canRecord || active) return;
    const files = mode.value === "generations" ? generations : null;
    if (files && !files.length) return;
    const size = Number(dimension.value);
    if (!levels[size] || dimension.selectedOptions[0]?.disabled) return;
    const config = formatFor(size);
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

    const job = {};
    active = job;
    const fail = () => finish(job, "Could not record an MP4. Check the 3D view and browser video support.", true);
    try {
      if (viewer.begin(size,smooth.checked && !smooth.disabled) === false) {
        finish(job, "The 3D viewer is busy. Try again when it is ready.", true);
        return;
      }
      job.started = true;
      preview?.pause();
      controls();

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
        },
        error: fail,
      });
      if (local) await encoder.configure(config);
      else encoder.configure(config);
      const count = files ? files.length : Math.round(seconds * fps);
      // At 24 fps every allowed cycle count divides a whole second evenly.
      const perCycle = count / repeats;
      const frames = viewer.frameCount;
      // Fixed timestamps decouple playback from display refresh. On a fast
      // renderer, encode a few frames per repaint while leaving time for input.
      let yieldAt = 0;
      for (let i = 0; i < count; i++) {
        if (i % 4 === 0 || performance.now() >= yieldAt || encoder.encodeQueueSize > 5) {
          do {
            await new Promise(requestAnimationFrame);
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
        message(`Rendering frame ${i + 1} of ${count} · ${seconds}s clip`);
      }
      const phoneClip = local ? await encoder.flush(count) : await encoder.flush();
      if (active !== job) return;
      if (!local && (chunks.length !== count || !description)) return fail();
      const clip = local ? phoneClip : window.packMP4({ chunks, description, width: size, height: size, fps });
      if (!clip?.size || clip.type !== "video/mp4") return fail();
      if (clipURL) URL.revokeObjectURL(clipURL);
      clipURL = URL.createObjectURL(clip);
      download.href = clipURL;
      download.download = "atomic-view.mp4";
      preview.src = clipURL;
      finish(job, `MP4 ready · ${seconds}s · ${size} × ${size} · ${(clip.size / 1e6).toFixed(2)} MB`);
    } catch {
      fail();
    }
  }

  start.addEventListener("click", record);
  cancel.addEventListener("click", stop);
  duration.addEventListener("change", controls);
  cycles.addEventListener("change", showSampling);
  mode.addEventListener("change", controls);
  customSeconds.addEventListener("input", showSampling);
  loop.addEventListener("change", () => { preview.loop = loop.checked; });
  document.addEventListener("visibilitychange", () => { if (document.hidden) stop(); });
  window.addEventListener("pagehide", stop);
  controls();
  async function checkSupport() {
    if (window.packMP4 && window.VideoFrame && window.VideoEncoder) {
      await Promise.all(Object.keys(levels).map(async key=>{
        const size = Number(key);
        try {
          if ((await window.VideoEncoder.isConfigSupported(formatFor(size)))?.supported) supported.add(size);
        } catch { /* Keep the other encoder sizes available. */ }
      }));
    }
    available = !!phoneEncoder || supported.size>0;
    controls();
    if (!available) message("MP4 requires a browser with H.264 video encoding support.");
    else message(viewer ? "Render the current view locally. Keep this tab visible." : "Recording requires a live 3D view.");
  }
  void checkSupport();
  window.gameMovie = {
    refresh: controls,
    // The installed Android app can encode rendered frames locally while the
    // connected page is on an HTTP Tailscale origin without WebCodecs.
    setPhoneEncoder(factory) {
      if (active || window.VideoEncoder || typeof factory !== "function") return;
      phoneEncoder = factory;
      available = true;
      controls();
      message("Render the current view locally. Keep this tab visible.");
    },
    setGenerations(files, invalid) {
      if (active) return;
      generations = files;
      invalidFiles = invalid;
      mode.value = "generations";
      controls();
      if (available && viewer) message("Keep this tab visible while recording.");
    },
    setLoading(value) {
      loading = value;
      controls();
    },
    connect(hooks) {
      stop();
      viewer = hooks;
      controls();
      if (available) message("Render the current view locally. Keep this tab visible.");
    },
    get recording() { return Boolean(active); },
    get seconds() { return clipSeconds(); },
    cancel: stop,
  };
})();
