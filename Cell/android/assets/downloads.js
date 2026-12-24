// Connect a user-requested WebView blob download to Android's Downloads collection.
(() => {
  if (window.__humanCellDownloads) return;
  window.__humanCellDownloads = true;
  const names = new Map();
  const objects = new Map();
  let requests;
  const ownBlob = url => url.startsWith('blob:' + location.origin + '/');
  // Keep the original bytes available without fetching a blob through the
  // document's network policy. Release each reference when its URL is revoked.
  const create = URL.createObjectURL.bind(URL);
  const revoke = URL.revokeObjectURL.bind(URL);
  URL.createObjectURL = object => {
    const url = create(object);
    if (object instanceof Blob) objects.set(url, object);
    return url;
  };
  URL.revokeObjectURL = url => {
    objects.delete(url);
    names.delete(url);
    revoke(url);
  };
  const save = link => {
    if (!link?.download || !ownBlob(link.href) || !requests) return false;
    names.set(link.href, link.download);
    if (names.size > 32) names.delete(names.keys().next().value);
    requests.postMessage(link.href);
    return true;
  };
  document.addEventListener('click', event => {
    if (!event.defaultPrevented && save(event.target.closest?.('a[download]'))) event.preventDefault();
  });
  const click = HTMLAnchorElement.prototype.click;
  HTMLAnchorElement.prototype.click = function () {
    if (!this.isConnected && save(this)) return;
    return click.call(this);
  };

  // One transferable bitmap per acknowledgement prevents an entire animation
  // from accumulating in memory. The visible viewer owns all rendering.
  function connectVideo(port) {
    let nextId = 0;
    port.onmessage = event => {
      if (!event.data?.ready || !window.gameMovie?.setPhoneEncoder) return;
      window.__phoneMovieConnected = true;
      window.gameMovie.setPhoneEncoder(() => {
        const id = ++nextId;
        let pending;
        function send(action, fields = {}, transfers = []) {
          return new Promise((resolve, reject) => {
            if (pending) return reject(Error('Video transfer in progress'));
            const timer = setTimeout(() => reject(Error('Phone encoder timed out')), 30000);
            pending = {resolve, reject, timer};
            port.postMessage({id, action, ...fields}, transfers);
          });
        }
        port.onmessage = ({data}) => {
          if (data.id !== id || !pending) return;
          const {resolve, reject, timer} = pending;
          pending = null;
          clearTimeout(timer);
          if (data.error) reject(Error('Phone encoder failed'));
          else resolve(data.clip);
        };
        return {
          encodeQueueSize: 0,
          configure: config => send('begin', {fine:config?.latencyMode === 'quality'}),
          async encodeCanvas(canvas) {
            const image = await createImageBitmap(canvas);
            if (this.state === 'closed') return image.close();
            return send('frame', {image}, [image]);
          },
          flush: count => send('flush', {count}),
          close() {
            this.state = 'closed';
            if (pending) {
              clearTimeout(pending.timer);
              pending.reject(Error('Video cancelled'));
              pending = null;
            }
            port.postMessage({id, action: 'cancel'});
          }
        };
      },event.data.fine === true);
    };
  }

  window.addEventListener('message', async event => {
    if (event.data === 'human-cell-video' && event.ports.length && !event.source) {
      connectVideo(event.ports[0]);
      return;
    }
    if (event.data === 'human-cell-download-port' && event.ports.length && !event.source) {
      requests?.close();
      requests = event.ports[0];
      return;
    }
    let request;
    try { request = JSON.parse(event.data); } catch { return; }
    const port = event.ports[0];
    if (event.source || request?.type !== 'human-cell-download' || !port || !ownBlob(request.url || '')) return;
    const fail = () => { port.postMessage(JSON.stringify({type: 'error'})); port.close(); };
    try {
      let blob = objects.get(request.url);
      if (!blob) {
        const response = await fetch(request.url);
        if (!response.ok) throw Error('Blob unavailable');
        blob = await response.blob();
      }
      let offset = 0;
      port.onmessage = async message => {
        if (message.data !== 'next') return;
        try {
          if (offset === blob.size) {
            port.postMessage(JSON.stringify({type: 'done'}));
            port.close();
            return;
          }
          // Acknowledge each bounded chunk before sending another across the WebView.
          const bytes = new Uint8Array(await blob.slice(offset, offset + 49152).arrayBuffer());
          offset += bytes.length;
          port.postMessage(JSON.stringify({type: 'chunk', data: btoa(String.fromCharCode(...bytes))}));
        } catch { fail(); }
      };
      const name = names.get(request.url) || request.name;
      names.delete(request.url);
      port.postMessage(JSON.stringify({type: 'start', name, mime: blob.type || request.mime, size: blob.size}));
    } catch { fail(); }
  });
})();
