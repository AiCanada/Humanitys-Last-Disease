// Single-track AVC MP4 for short, constant-rate WebCodecs recordings.
// The encoder supplies length-prefixed NAL units and an AVC configuration record.
(() => {
  function words(...values) {
    const data = new DataView(new ArrayBuffer(values.length * 4));
    values.forEach((value, i) => data.setUint32(i * 4, value));
    return data.buffer;
  }

  // Keep the header as byte ranges until its size is known. All text in
  // these boxes is fixed ASCII, so each character occupies one byte.
  const sizeOf = parts => parts.reduce((size, part) => size + (part.byteLength ?? part.length), 0);
  function box(type, ...parts) {
    const payload = parts.flat();
    const size = sizeOf(payload) + 8;
    if (size > 0xffffffff) throw new Error("Video exceeds the MP4 size limit.");
    return [words(size), type, ...payload];
  }

  // All full boxes below use version zero. Flags occupy the lower 24 bits.
  const full = (type, flags, ...parts) => box(type, words(flags), ...parts);
  const identity = words(0x10000, 0, 0, 0, 0x10000, 0, 0, 0, 0x40000000);

  window.packMP4 = ({ chunks, description, width, height, fps }) => {
    if (!description?.byteLength || chunks[0]?.type !== "key" ||
        ![width, height, fps].every((n) => Number.isInteger(n) && n > 0 && n <= 65535)) {
      throw new Error("Missing or invalid AVC video configuration.");
    }
    const count = chunks.length;
    const sizes = new DataView(new ArrayBuffer(count * 4));
    const keys = [];
    const frames = chunks.map((chunk, i) => {
      // The time table below has a constant one-tick step. Reject missing
      // or substituted frames before publishing a plausible but mistimed MP4.
      if (!chunk.byteLength || chunk.timestamp!==Math.round(1e6*i/fps))
        throw new Error("Video frames are missing or out of order.");
      if (chunk.type === "key") keys.push(i + 1); // MP4 uses one-based sample numbers.
      const frame = new Uint8Array(chunk.byteLength);
      chunk.copyTo(frame);
      sizes.setUint32(4 * i, frame.byteLength);
      return frame;
    });

    // Both clocks use one tick per frame. No frame reordering or edit list.
    const movie = full("mvhd", 0, words(0, 0, fps, count, 0x10000, 0x01000000, 0, 0),
      identity, new Uint8Array(24), words(2));
    const track = full("tkhd", 7, words(0, 0, 1, 0, count, 0, 0, 0, 0), identity,
      words(width << 16, height << 16));
    const media = full("mdhd", 0, words(0, 0, fps, count, 0x55c40000)); // Language "und".
    const handler = full("hdlr", 0, words(0), "vide", words(0, 0, 0), "VideoHandler\0");
    const data = box("dinf", full("dref", 0, words(1), full("url ", 1)));
    const avc = box("avc1", words(0, 1, 0, 0, 0, 0, (width << 16) | height, 72 << 16, 72 << 16, 0),
      new Uint8Array([0, 1]), new Uint8Array(32), words(0x0018ffff), box("avcC", description));

    const fileType = box("ftyp", "isom", words(512), "isomiso2avc1mp41");
    const offset = new DataView(words(0));
    const samples = box("stbl",
      full("stsd", 0, words(1), avc),
      full("stts", 0, words(1, count, 1)),
      full("stss", 0, words(keys.length, ...keys)),
      full("stsc", 0, words(1, 1, count, 1)),
      full("stsz", 0, words(0, count), sizes),
      full("stco", 0, words(1), offset));
    const info = box("minf", full("vmhd", 1, words(0, 0)), data, samples);
    const header = [...fileType, ...box("moov", movie, box("trak", track, box("mdia", media, handler, info)))];

    // Put metadata first for streaming playback. The single media chunk
    // starts after both header boxes and the eight-byte mdat header.
    offset.setUint32(0, sizeOf(header) + 8);
    return new Blob([...header, ...box("mdat", frames)], { type: "video/mp4" });
  };
  const levels = {720:"1f",1080:"28",1440:"2a",2160:"33"};
  const fineRates = {720:12,1080:18,1440:40,2160:80};
  window.packMP4.sizes = Object.keys(levels).map(Number);
  window.packMP4.configuration = (size,framerate,hardwareAcceleration="no-preference",fine=false)=>{
    if (!Object.hasOwn(levels,size)) throw new Error("Unsupported MP4 size.");
    return {codec:"avc1.4200"+levels[size],width:size,height:size,framerate,
      bitrate:fine ? 1e6*fineRates[size] : Math.round(4_000_000*(size/720)**2),
      avc:{format:"avc"},latencyMode:fine ? "quality" : "realtime",hardwareAcceleration};
  };
  // Probe the actual request. An encoder may allow one size or speed
  // preference and reject another, or never answer during driver recovery.
  window.packMP4.supports = async config=>{
    if (!window.VideoEncoder?.isConfigSupported || !window.VideoFrame) return false;
    let timer;
    try {
      const result = await Promise.race([window.VideoEncoder.isConfigSupported(config),
        new Promise(resolve=>{ timer = setTimeout(resolve,4500); })]);
      return !!result?.supported && (config.hardwareAcceleration==="no-preference" ||
        result.config?.hardwareAcceleration===config.hardwareAcceleration);
    } catch { return false; }
    finally { clearTimeout(timer); }
  };
  window.packMP4.estimate = (config,seconds)=>{
    const unit = key=>window.gameLocale?.translate(key) || key;
    const amount = (config.bitrate*seconds/8e6).toLocaleString(document.documentElement.lang || "en",
      {maximumFractionDigits:1});
    return config.bitrate/1e6+" "+unit("Mb/s")+" · ≈ "+amount+" "+unit("MB");
  };
})();
