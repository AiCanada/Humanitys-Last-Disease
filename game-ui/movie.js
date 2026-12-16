// Record the displayed model only. No screen, microphone or server access.
(() => {
  const control = (name) => document.getElementById("movie-" + name);
  const duration = control("duration");
  const start = control("start");
  const cancel = control("cancel");
  const download = control("download");
  const preview = control("preview");
  const status = control("status");
  const fps = 24;
  const size = 720;
  const config = {
    codec: "avc1.42001f", width: size, height: size, framerate: fps, bitrate: 4_000_000,
    avc: { format: "avc" }, latencyMode: "realtime",
  };
  let available = false;
  let loading = true;
  let viewer;
  let active = null;
  let clipURL = "";

  function message(text, error = false) {
    status.textContent = text;
    status.dataset.error = String(error);
  }

  function controls() {
    start.hidden = Boolean(active);
    cancel.hidden = !active;
    start.disabled = duration.disabled = loading || !available || !viewer || Boolean(active);
    download.hidden = !clipURL || Boolean(active);
    if (preview) preview.hidden = download.hidden;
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
    if (loading || !available || !viewer || active) return;
    const seconds = Number(duration.value);
    if (!Number.isFinite(seconds) || seconds < 1 || seconds > 30) {
      message("Choose a duration from 1 to 30 seconds.", true);
      return;
    }

    const job = {};
    active = job;
    const fail = () => finish(job, "Could not record an MP4. Check the 3D view and browser video support.", true);
    try {
      if (viewer.begin() === false) {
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
      const center = size / 2;
      const backdrop = context.createRadialGradient(center, center, 0, center, center, center * Math.SQRT2);
      backdrop.addColorStop(0, "#123840");
      backdrop.addColorStop(1, "#04080c");
      context.fillStyle = backdrop;
      const chunks = [];
      let description;
      const encoder = job.encoder = new VideoEncoder({
        output(chunk, metadata) {
          if (active !== job) return;
          description ??= metadata?.decoderConfig?.description;
          chunks.push(chunk);
        },
        error: fail,
      });
      encoder.configure(config);
      const count = Math.round(seconds * fps);
      // Give every rendered pose a frame, even when rendering is slower than playback.
      // Fixed presentation times keep the chosen duration independent of GPU throughput.
      for (let i = 0; i < count; i++) {
        do {
          await new Promise(requestAnimationFrame);
          if (active !== job) return;
        } while (encoder.encodeQueueSize > 5);
        viewer.turn(i ? 360 / count : 0);
        const source = viewer.canvas;
        if (!source.width || !source.height) throw new Error("Viewer canvas unavailable");
        const scale = size / Math.max(source.width, source.height);
        const width = source.width * scale;
        const height = source.height * scale;
        context.fillRect(0, 0, size, size);
        context.drawImage(source, (size - width) / 2, (size - height) / 2, width, height);
        const videoFrame = new VideoFrame(frame, { timestamp: Math.round(1e6 * i / fps) });
        try {
          encoder.encode(videoFrame, { keyFrame: i % (2 * fps) === 0 });
        } finally {
          videoFrame.close();
        }
        message(`Rendering frame ${i + 1} of ${count} · ${seconds}s clip`);
      }
      await encoder.flush();
      if (active !== job) return;
      if (chunks.length !== count || !description) return fail();
      const clip = window.packMP4({ chunks, description, width: size, height: size, fps });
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
  document.addEventListener("visibilitychange", () => { if (document.hidden) stop(); });
  window.addEventListener("pagehide", stop);
  controls();
  async function checkSupport() {
    try {
      available = Boolean(window.packMP4 && window.VideoFrame && (await window.VideoEncoder?.isConfigSupported(config))?.supported);
    } catch {
      available = false;
    }
    controls();
    if (!available) message("MP4 requires a browser with H.264 video encoding support.");
    else message(viewer ? "Render the current view locally. Keep this tab visible." : "Recording requires a live 3D view.");
  }
  void checkSupport();
  window.gameMovie = {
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
    cancel: stop,
  };
})();
