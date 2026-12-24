// Test-only dependency. Never serve or load axe in the application.
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';

async function scan(details) {
  // The embedded form is a new document after every native submit. The
  // parent alone cannot report contrast or labels inside that document.
  const frame = document.getElementById('workflow-frame');
  const doc = frame?.contentDocument;
  const sample = !!doc?.querySelector('form.landing[data-step]') && frame.getClientRects().length > 0;
  if (sample && !frame.contentWindow.axe) {
    const script = doc.createElement('script');
    script.textContent = window.smokeAxeSource;
    doc.head.append(script);
    script.remove();
    if (frame.contentWindow.axe?.version !== window.axe.version) throw Error('Missing frame audit');
  }
  // Complete the panel transition before measuring contrast and hit areas.
  await document.fonts.ready;
  if (sample) await doc.fonts.ready;
  await new Promise(resolve => requestAnimationFrame(resolve));
  const transitions = document.getAnimations().filter(a =>
    a.playState === 'running' && a.effect.getComputedTiming().endTime < 1000);
  await Promise.allSettled(transitions.map(a => a.finished));
  const tags = ['wcag2a', 'wcag2aa', 'wcag21a', 'wcag21aa', 'wcag22aa'];
  const options = {runOnly: {type: 'tag', values: tags}, resultTypes: ['violations', 'incomplete']};
  const {violations, incomplete, passes} = await window.axe.run(document, options);
  return {
    pass: passes.length, manual: incomplete.map(row => row.id),
    // Only selectors and rule names from the local sample pages.
    ...(details && {review: Object.fromEntries(incomplete.map(row =>
      [row.id, row.nodes.map(n => n.target.join(' '))]))}),
    ...(sample && {frame: true}),
    violations: violations.map(row => ({
      id: row.id, impact: row.impact,
      targets: row.nodes.map(n => n.target.join(' ')), reason: row.nodes[0].failureSummary,
    })),
  };
}

export async function installAudit(page, path, editorOrigin = null) {
  const {evaluate} = page;
  const readable = process.argv.includes('--readability') && (await import('./smoke-readable.mjs')).readability;
  const source = await readFile(path, 'utf8');
  async function reload() {
    if (editorOrigin) {
      assert.match(editorOrigin, /^http:\/\/127\.0\.0\.1:\d+$/);
      assert.equal(await evaluate("location.origin"), editorOrigin);
      const fixture = await evaluate('fetch("/editor-test-fixture").then(response=>response.json())');
      assert.ok(fixture?.temporary && fixture.source && Number.isInteger(fixture.results), 'Use smoke-editor.py');
    } else assert.equal(await evaluate('document.title.startsWith("UI test")'), true);
    return evaluate('(() => {\n' + source +
      '\nwindow.smokeAxeSource = ' + JSON.stringify(source) + ';return window.axe.version;})()');
  }
  const axe = await reload();
  let count = 0;
  return {
    axe,
    reload,
    async check(id, frame = false) {
      const report = await evaluate('(' + scan + ')(' + process.argv.includes('--manual') + ')');
      if (frame) assert.equal(report.frame, true, 'Expected an embedded form in ' + id);
      count += report.violations.reduce((n, violation) => n + violation.targets.length, 0);
      console.log(JSON.stringify({id, ...report}));
      if (readable) count += await readable(page, id, editorOrigin);
    },
    finish() {
      console.log(JSON.stringify({count}));
      if (count) process.exitCode = 1;
    },
  };
}
