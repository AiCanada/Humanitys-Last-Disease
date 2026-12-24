// Keep navigation in step with the shared window without cloning application actions.
(() => {
  const selected = () => document.querySelector('#tabs [role=tab][aria-selected=true]')?.id.slice(4);
  let previous = selected(), pending, busy = false, timer, visibility = 0;
  const tabs = document.getElementById('tabs');
  if (!tabs) return;
  const label = document.getElementById('mirror-label');
  const report = globalThis.gameSession?.attachDesktop?.(recheck);
  function connection(state) {
    report?.(state);
    if (!label?.dataset || label.dataset.link === state) return;
    label.dataset.link = state;
    const description = state === 'ready' ? 'Desktop connected' :
      state === 'lost' ? 'Desktop connection interrupted' : 'Connecting';
    document.getElementById('session-open')?.setAttribute('aria-description', description);
  }
  connection('connecting');

  function schedule(ms) {
    clearTimeout(timer);
    if (!document.hidden) timer = setTimeout(sync, ms);
  }

  // A manual check follows the same read-only path as resuming the app.
  // Discard queued navigation and ignore any response already in flight.
  function recheck() {
    visibility++;
    previous = selected();
    pending = null;
    connection('connecting');
    schedule(0);
  }

  function changed() {
    const tab = selected();
    if (document.hidden) {
      previous = tab;
      pending = null;
    } else if (tab && tab !== previous) {
      previous = pending = tab;
      schedule(0);
    }
  }

  async function sync() {
    if (busy || document.hidden) return;
    busy = true;
    const current = visibility;
    const sending = pending;
    pending = null;
    let interval = 600;
    try {
      const headers = {'X-Cell':'1'};
      if (sending) headers['X-Cell-Tab'] = sending;
      const response = await fetch('/shared-navigation', {
        headers, method: sending ? 'POST' : 'GET', signal: AbortSignal.timeout(4000)
      });
      if (current !== visibility || document.hidden) return;
      if (response.status === 403 && response.headers.get('X-Cell-Session') === 'expired') {
        connection('connecting');
        // A restarted relay can issue a fresh cookie only to its pinned phone.
        // Keep forms in place and discard stale actions, including this POST.
        pending = null;
        const page = await fetch('/', {cache: 'no-store', redirect: 'error', signal: AbortSignal.timeout(4000)});
        if (!page.ok) throw Error();
        await page.body?.cancel();
        interval = 1000;
        return;
      }
      if (!response.ok) throw Error();
      const {tab} = await response.json();
      if (current !== visibility || document.hidden) return;
      const button = typeof tab==='string' && tab && document.getElementById('tab-' + tab);
      if (!button || tabs.contains?.(button)===false) throw Error();
      connection('ready');
      if (pending || selected()===tab || button.disabled || document.querySelector('dialog[open]')) return;
      const pick = button.getAttribute('aria-expanded') === 'true' &&
        document.querySelector('.window-pick[aria-controls="' + tab + '"]');
      (pick || button).click();
      previous = selected();
    } catch {
      if (current === visibility && !document.hidden) connection('lost');
      interval = 1800;
    } finally {
      busy = false;
      schedule(current !== visibility || pending ? 0 : interval);
    }
  }
  new MutationObserver(changed).observe(tabs, {
    subtree:true, attributes:true, attributeFilter:['aria-selected']
  });
  document.addEventListener('visibilitychange', () => {
    // When the phone returns from standalone, read the desktop's current tab.
    // A selection queued before suspension must never move the desktop later.
    recheck();
  });
  schedule(0);
})();
