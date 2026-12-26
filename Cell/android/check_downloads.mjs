// The test browser runs the packaged bridge unmodified. Only the native
// MessagePort receiver is simulated. Keep the entire transfer in memory.
import assert from 'node:assert/strict';

function receiver() {
  const connect = (data, port) => window.dispatchEvent(new MessageEvent('message', {
    data, ports: [port], origin: location.origin,
  }));
  const requests = new MessageChannel();
  window.receipts = [];
  requests.port1.onmessage = ({data: url}) => {
    const receipt = {chunks: 0, bytes: 0};
    receipts.push(receipt);
    const {port1, port2} = new MessageChannel();
    const fail = reason => { receipt.error = reason; port1.close(); };
    if (typeof url !== 'string' || !url.startsWith('blob:' + location.origin + '/')) return fail('URL');
    const parts = [];
    port1.onmessage = async ({data}) => {
      try {
        const msg = JSON.parse(data);
        if (msg.type === 'start') {
          if (receipt.name || !msg.size || !msg.name) return fail('Header');
          Object.assign(receipt, {name: msg.name, mime: msg.mime, size: msg.size});
        } else if (msg.type === 'chunk') {
          if (!receipt.name || !msg.data.length || msg.data.length > 65536) return fail('Chunk');
          const part = Uint8Array.from(atob(msg.data), c => c.charCodeAt(0));
          receipt.bytes += part.byteLength;
          if (receipt.bytes > receipt.size) return fail('Overflow');
          receipt.chunks++;
          parts.push(part);
        } else if (msg.type === 'done') {
          if (receipt.bytes !== receipt.size) return fail('Short file');
          const file = new Blob(parts, {type: receipt.mime});
          if (file.type === 'application/json' && receipt.name === 'working-copy.human-draft.json') {
            const envelope = JSON.parse(await file.text());
            if (envelope.format !== 'human-editor-draft' || envelope.version !== 1 ||
                !envelope.payload?.history?.steps?.length) return fail('Draft content');
            window.testDraftFile = new File([file],receipt.name,{type:file.type});
            receipt.done = true;
            port1.close();
            return;
          }
          if (file.type === 'application/json') {
            if (!/^HUMAN-copies-[0-9TZ-]+\.json$/.test(receipt.name)) return fail('Backup name');
            const text = await file.text();
            const data = JSON.parse(text);
            const copies = await deviceStructureCopies.list();
            if (copies.length !== data.files.length) return fail('Wrong copy count');
            for (const copy of copies) {
              if (data.files.find(entry => entry.name === copy.name)?.content !== await copy.read()) {
                return fail('Altered copy');
              }
            }
            window.testBackupText = text;
            receipt.done = true;
            port1.close();
            return;
          }
          if (['chemical/x-pdb', 'chemical/x-mmcif'].includes(file.type)) {
            const doc = StructureIO.read(await file.text(), file.type === 'chemical/x-pdb' ? 'pdb' : 'cif');
            const saved = (await deviceStructureCopies.list()).find(row => row.name === receipt.name);
            if (saved) {
              const expected = new TextEncoder().encode(await saved.read());
              const bytes = new Uint8Array(await file.arrayBuffer());
              receipt.exact = expected.length === bytes.length && expected.every((b, i) => bytes[i] === b);
            }
            Object.assign(receipt, {atoms: doc.atoms.length, firstX: doc.atoms[0].p[0], done: true});
            port1.close();
            return;
          }
          if (file.type === 'video/mp4') {
            const bytes = await file.arrayBuffer();
            const table = new TextDecoder('latin1').decode(bytes.slice(0, 8192)).indexOf('stsz');
            if (table < 4) return fail('Missing MP4 samples');
            const media = document.createElement('video');
            media.muted = true;
            const url = URL.createObjectURL(file);
            try {
              await new Promise((resolve, reject) => {
                media.onloadeddata = resolve;
                media.onerror = () => reject(Error('Video decode'));
                media.src = url;
              });
              const canvas = document.createElement('canvas');
              canvas.width = canvas.height = 120;
              const ctx = canvas.getContext('2d');
              // Chromium can signal loadeddata before a paused video has
              // a paintable frame. H.264 here is opaque. Require evidence
              // of an actual draw after a seek, then measure its content.
              media.currentTime = media.duration / 2;
              let pixels;
              for (let i = 0; i < 120; i++) {
                await new Promise(resolve => requestAnimationFrame(resolve));
                if (media.seeking || media.readyState < 2) continue;
                ctx.drawImage(media, 0, 0, 120, 120);
                pixels = ctx.getImageData(0, 0, 120, 120).data;
                if (pixels[3] === 255) break;
              }
              if (pixels?.[3] !== 255) return fail('Video did not paint');
              let ink = 0;
              for (let i = 0; i < pixels.length; i += 4) {
                if (Math.abs(pixels[i]-pixels[0])+Math.abs(pixels[i+1]-pixels[1])+Math.abs(pixels[i+2]-pixels[2])>160) ink++;
              }
              Object.assign(receipt, {width:media.videoWidth, height:media.videoHeight, duration:media.duration,
                frames:new DataView(bytes).getUint32(table + 12), ink, done:true});
            } finally {
              URL.revokeObjectURL(url);
              port1.close();
            }
            return;
          }
          const image = await createImageBitmap(file);
          const canvas = document.createElement('canvas');
          canvas.width = canvas.height = 160;
          const ctx = canvas.getContext('2d');
          ctx.drawImage(image, 0, 0, 160, 160);
          const pixels = ctx.getImageData(0, 0, 160, 160).data;
          let ink = 0;
          for (let i = 0; i < pixels.length; i += 4) {
            if (pixels[i+3] > 100 && Math.max(pixels[i], pixels[i+1], pixels[i+2]) > 100) ink++;
          }
          Object.assign(receipt, {width: image.width, height: image.height, alpha: pixels[3], ink});
          image.close();
          port1.close();
          receipt.done = true;
          return;
        } else return fail('Bridge refused transfer');
        port1.postMessage('next');
      } catch (error) { fail(error.message); }
    };
    connect(JSON.stringify({type: 'human-cell-download', url}), port2);
  };
  connect('human-cell-download-port', requests.port2);
  return !!window.__humanCellDownloads;
}

// The standalone page normally has its own encoder on loopback. Exercise
// PhoneRecorder's message channel as well, in a profile without a page
// encoder. The separate EventTarget represents its second WebView.
export async function checkMovieTransfer(resources, controls, fallback=false) {
  const {read, evaluate, until, tap, tab, change, verifyDrawing} = controls;
  if (fallback) {
    assert.equal(await read('return typeof window.VideoEncoder'), 'undefined');
    const source = await fetch(resources + '/android-test/recorder.js', {redirect: 'error'});
    assert.ok(source.ok);
    const program = await source.text();
    await evaluate(`(() => {
      const host = Object.assign(new EventTarget(), {VideoFrame, VideoEncoder: window.phoneHostEncoder});
      ((window, VideoEncoder) => {
        ${program}
      })(host, host.VideoEncoder);
      const ports = new MessageChannel();
      const notify = (target, data, port) => target.dispatchEvent(new MessageEvent('message', {
        data, ports: [port], origin: location.origin
      }));
      notify(window, 'human-cell-video', ports.port1);
      notify(host, 'encode', ports.port2);
    })()`);
    await until('window.__phoneMovieConnected', 'Phone video connection');
  }
  await tab('dynamics');
  const size = fallback ? 720 : 1080;
  await until('!el("movie-start").disabled', 'Recorder ready');
  const sizes = await read('return Array.from(el("movie-size").options).filter(o=>!o.disabled).map(o=>+o.value)');
  if (fallback) assert.deepEqual(sizes, [720]);
  else assert.ok(sizes.includes(size));
  await change('#movie-size', String(size));
  await change('#movie-duration', 'custom');
  await change('#movie-seconds', '1');
  await tap('label:has(#movie-smooth)');
  await until('el("movie-smooth").checked', 'Movie smoothing');
  const pose = await read('return canvas._3dmol_viewer.getView()');
  await tap('#movie-start');
  await until('!gameMovie.recording', 'Movie completion');
  assert.ok(await read('return !el("movie-download").hidden'), await read('return el("movie-status").textContent'));
  assert.deepEqual(await read('return canvas._3dmol_viewer.getView()'), pose);
  const index = await evaluate('receipts.length');
  await tap('#movie-download');
  await until('receipts[' + index + ']?.done || receipts[' + index + ']?.error', 'MP4 transfer');
  const file = await evaluate('receipts[' + index + ']');
  assert.ok(file.done && file.ink > 60, JSON.stringify(file));
  assert.equal(file.mime, 'video/mp4');
  assert.equal(file.name, 'atomic-view.mp4');
  assert.equal(file.chunks, Math.ceil(file.size / 49152));
  assert.deepEqual([file.width, file.height, file.duration, file.frames], [size, size, 1, 24]);
  assert.equal(await evaluate('receipts.length'), index + 1);
  console.log(fallback ? 'Phone encoder bridge' : 'Page encoder', size + 'px MP4, 24 frames, ' + file.chunks + ' WebView chunks.');
  await tab('viewer');
  await verifyDrawing('After clip transfer');
}

export async function listenForPng(resources, evaluate) {
  const response = await fetch(resources + '/android-test/downloads.js', {redirect: 'error'});
  assert.ok(response.ok, 'Missing packaged download bridge');
  await evaluate(await response.text());
  assert.equal(await evaluate('(' + receiver + ')()'), true);
  return async (tap, until, selector, edge, alpha) => {
    const index = await evaluate('receipts.length');
    await tap(selector);
    await until('receipts[' + index + ']?.done || receipts[' + index + ']?.error', 'PNG transfer');
    const file = await evaluate('receipts[' + index + ']');
    assert.ok(file.done, JSON.stringify(file));
    assert.equal(file.name, 'atomic-view.png');
    assert.equal(file.mime, 'image/png');
    assert.equal(file.chunks, Math.ceil(file.size / 49152));
    assert.ok(file.ink > 40, JSON.stringify(file));
    if (edge) assert.equal(Math.max(file.width, file.height), edge);
    if (alpha !== undefined) assert.equal(file.alpha, alpha);
    assert.equal(await evaluate('receipts.length'), index + 1);
    console.log(file.width + ' × ' + file.height + ' PNG decoded from ' + file.chunks + ' WebView chunks.');
  };
}
