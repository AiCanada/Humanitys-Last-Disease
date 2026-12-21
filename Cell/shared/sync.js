// Keep navigation in step with the shared window without cloning application actions.
(() => {
  const selected = () => document.querySelector('#tabs [role=tab][aria-selected=true]')?.id.slice(4);
  let previous = selected(), pending, busy = false, timer;
  const tabs = document.getElementById('tabs');
  if (!tabs) return;

  function schedule(ms) {
    clearTimeout(timer);
    if (!document.hidden) timer = setTimeout(sync, ms);
  }

  function changed() {
    const tab = selected();
    if (tab && tab !== previous) {
      previous = pending = tab;
      schedule(0);
    }
  }

  async function sync() {
    if (busy) return;
    busy = true;
    const sending = pending;
    pending = null;
    let interval = 600;
    try {
      const headers = {'X-Cell':'1'};
      if (sending) headers['X-Cell-Tab'] = sending;
      const response = await fetch('/shared-navigation', {
        headers, method: sending ? 'POST' : 'GET', signal: AbortSignal.timeout(4000)
      });
      if (!response.ok) throw Error();
      const {tab} = await response.json();
      if (pending || document.hidden || !tab || selected() === tab) return;
      const button = document.getElementById('tab-' + tab);
      if (!button || button.disabled || document.querySelector('dialog[open]')) return;
      const pick = button.getAttribute('aria-expanded') === 'true' &&
        document.querySelector('.window-pick[aria-controls="' + tab + '"]');
      (pick || button).click();
      previous = selected();
    } catch {
      interval = 1800;
    } finally {
      busy = false;
      schedule(pending ? 0 : interval);
    }
  }
  new MutationObserver(changed).observe(tabs, {
    subtree:true, attributes:true, attributeFilter:['aria-selected']
  });
  document.addEventListener('visibilitychange', () => schedule(0));
  schedule(0);
})();
