// Encode a single 720p-square stream at a time. No file paths, addresses or
// scripts are accepted over this channel.
(() => {
  const config = window.packMP4.configuration(720,24);
  const detail = window.packMP4.configuration(720,24,'no-preference',true);
  window.addEventListener('message', async event => {
    const port = event.ports[0];
    if (!port || event.source || event.data !== 'encode') return;
    if (!(await window.packMP4.supports(config))) return;
    const fine = await window.packMP4.supports(detail);
    let active;
    function end(job) {
      if (job !== active || !job) return;
      active = null;
      if (job.encoder.state !== 'closed') job.encoder.close();
    }
    function fail(job) {
      if (job !== active || !job) return;
      end(job);
      port.postMessage({id: job.id, error: true});
    }
    port.onmessage = async ({data}) => {
      const {id, action, image} = data;
      try {
        if (action === 'begin') {
          end(active);
          const job = {id, chunks: [], count: 0};
          job.encoder = new VideoEncoder({
            output(chunk, meta) {
              if (active !== job) return;
              job.description ??= meta?.decoderConfig?.description;
              job.chunks.push(chunk);
            },
            error: () => fail(job)
          });
          active = job;
          job.encoder.configure(fine && data.fine === true ? detail : config);
        }
        const job = active;
        if (!job || job.id !== id) return;
        if (action === 'cancel') return end(job);
        if (action === 'frame') {
          if (!(image instanceof ImageBitmap) || image.width !== 720 || image.height !== 720) return fail(job);
          const frame = new VideoFrame(image, {timestamp: Math.round(1e6 * job.count / 24)});
          try { job.encoder.encode(frame, {keyFrame: job.count % 48 === 0}); }
          finally { frame.close(); }
          job.count++;
          if (job.encoder.encodeQueueSize > 5) await job.encoder.flush();
        } else if (action === 'flush') {
          await job.encoder.flush();
          if (job !== active) return;
          if (job.count !== data.count || job.chunks.length !== job.count) return fail(job);
          const clip = window.packMP4({...job, width: 720, height: 720, fps: 24});
          end(job);
          port.postMessage({id, clip});
          return;
        } else if (action !== 'begin') return fail(job);
        if (job === active) port.postMessage({id});
      } catch {
        if (active?.id === id) fail(active);
        else port.postMessage({id, error: true});
      } finally {
        image?.close();
      }
    };
    port.postMessage({ready: true, fine});
  });
})();
