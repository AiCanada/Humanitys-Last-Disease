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
      if (i && chunk.timestamp <= chunks[i - 1].timestamp) throw new Error("Video frames are out of order.");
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
})();
