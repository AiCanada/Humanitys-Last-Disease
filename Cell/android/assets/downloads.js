// Connect a user-requested WebView blob download to Android's Downloads collection.
(() => {
  if (window.__humanCellDownloads) return;
  window.__humanCellDownloads = true;
  const names = new Map();
  const ownBlob = url => url.startsWith('blob:' + location.origin + '/');
  const remember = link => {
    if (link?.download && ownBlob(link.href)) {
      names.set(link.href, link.download);
      if (names.size > 32) names.delete(names.keys().next().value);
    }
  };
  document.addEventListener('click', event => remember(event.target.closest?.('a[download]')), true);
  const click = HTMLAnchorElement.prototype.click;
  HTMLAnchorElement.prototype.click = function () {
    remember(this);
    return click.call(this);
  };

  window.addEventListener('message', async event => {
    let request;
    try { request = JSON.parse(event.data); } catch { return; }
    const port = event.ports[0];
    if (request?.type !== 'human-cell-download' || !port || !ownBlob(request.url || '')) return;
    const fail = () => { port.postMessage(JSON.stringify({type: 'error'})); port.close(); };
    try {
      const response = await fetch(request.url);
      if (!response.ok) throw Error('Blob unavailable');
      const blob = await response.blob();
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
