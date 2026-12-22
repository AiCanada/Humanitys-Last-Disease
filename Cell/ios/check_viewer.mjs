// Exercise the real bundled parser and CPU canvas in a disposable browser.
// Intercept every request before navigation. No live workspace or model is needed.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {withBrowser} from '../../game-ui/smoke-browser.mjs';

const binary = process.argv[2];
if (!binary) throw Error('Pass the path of Chrome or Edge.');
const read = file => readFileSync(new URL(file, import.meta.url));
const cage = JSON.parse(read('../../game-ui/assets/cage.json'));
const html = Buffer.from(`<!doctype html><meta charset="utf-8">
  <select id="display-style"><option value="auto">Automatic</option>
  <option value="cartoon">Cartoon</option></select>
  <div id="host" style="width:420px;height:360px"></div>
  <script src="/mol.js"></script><script src="/canvas.js"></script>`);
const assets = new Map([
  ['/', html], ['/mol.js', read('../../website/vendor/3Dmol-min.js')],
  ['/canvas.js', read('guest/canvas-viewer.js')],
]);

async function check(atoms) {
  const host = document.getElementById('host');
  const viewer = window.humanCanvasViewer(window.$3Dmol, host);
  const canvas = viewer.getCanvas();
  const pixels = () => canvas.toDataURL('image/png');
  const empty = pixels();
  const model = viewer.addModel();
  model.addAtoms(atoms);
  model.setStyle({}, {sphere: {radius: 0.35}, stick: {radius: 0.08}});
  viewer.zoomTo();
  viewer.render();
  const home = viewer.getView(), image = pixels();
  viewer.rotate(20, 'y');
  const turned = pixels();
  viewer.setView(home);
  const restored = pixels();
  viewer.zoom(0.8);
  const zoomed = pixels();
  viewer.removeModel(model);
  viewer.render();
  const cleared = pixels() === empty;
  const xyz = offset => [atoms.length, 'sample', ...atoms.map((p, i) =>
    [p.elem, p.x + (i === 0 ? offset : 0), p.y, p.z].join(' ')), ''].join('\n');
  const frames = viewer.addModelsAsFrames(xyz(0) + xyz(1.5), 'xyz');
  const frameCount = frames.getNumFrames();
  frames.setStyle({}, {sphere: {radius: 0.25}});
  viewer.zoomTo();
  viewer.render();
  const first = pixels();
  await frames.setFrame(1);
  frames.setStyle({}, {sphere: {radius: 0.25}});
  viewer.render();
  const second = pixels();
  host.style.width = '312px';
  viewer.resize();
  return {
    renderer: canvas.dataset.renderer, displayed: image !== empty,
    rotation: image !== turned, zoom: image !== zoomed, reset: image === restored,
    cleared, frameCount, changedFrame: first !== second, resized: canvas.width === 312,
    png: first.startsWith('data:image/png;base64,iVBOR'),
  };
}

await withBrowser(binary, async ({call, send, events, waitFor}) => {
  await call('Page.enable');
  await call('Fetch.enable', {patterns: [{urlPattern: '*'}]});
  const errors = [];
  events.on('Runtime.exceptionThrown', () => errors.push('Script exception'));
  await call('Runtime.enable');
  events.on('Fetch.requestPaused', ({params: {request, requestId}}) => {
    const url = new URL(request.url);
    const bytes = assets.get(url.pathname);
    if (!bytes || request.method !== 'GET' || url.hostname !== '127.0.0.1' || !['4181','4182','4184'].includes(url.port)) {
      if (url.pathname !== '/favicon.ico') errors.push('Unexpected request');
      send('Fetch.fulfillRequest', {requestId, responseCode: 404});
      return;
    }
    const mime = url.pathname === '/' ? 'text/html' : 'application/javascript';
    send('Fetch.fulfillRequest', {requestId, responseCode: 200,
      responseHeaders: [{name: 'Content-Type', value: mime + '; charset=utf-8'}], body: bytes.toString('base64')});
  });
  for (const port of [4182, 4184, 4181]) {
    const load = waitFor('Page.loadEventFired');
    await call('Page.navigate', {url: 'http://127.0.0.1:' + port + '/'});
    await load;
    const expression = port === 4181 ? '(' + check.toString() + ')(' + JSON.stringify(cage) + ')' :
      'typeof window.humanCanvasViewer';
    const {result} = await call('Runtime.evaluate', {expression, awaitPromise: true, returnByValue: true});
    if (port === 4181) {
      assert.deepEqual(result.value, {
        renderer: 'cpu', displayed: true, rotation: true, zoom: true, reset: true,
        cleared: true, frameCount: 2, changedFrame: true, resized: true, png: true,
      });
    } else {
      assert.equal(result.value, 'undefined', 'Guest renderer must stay out of Mirror and Android');
    }
  }
  assert.deepEqual(errors, []);
});
console.log('CPU viewer passed. Mirror and the Android app kept their own renderer.');
