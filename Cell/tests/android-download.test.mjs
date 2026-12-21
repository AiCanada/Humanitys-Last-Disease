import test from 'node:test';
import assert from 'node:assert/strict';
import {request} from 'node:http';
import {downloadPort, downloadPath, installerServer} from '../android/serve-installer.mjs';

test('serve exactly the APK to the selected authorized phone', async t => {
  let allowed = true;
  const host = '127.0.0.1';
  const apk = Buffer.from([0x50, 0x4b, 1, 2, 3]);
  const server = installerServer({host, phone: host, authorized: () => allowed, apk});
  await new Promise(resolve => server.listen(0, host, resolve));
  t.after(() => server.close());

  const send = (path, method = 'GET', hostHeader = `${host}:${downloadPort}`) => new Promise((resolve, reject) => {
    const req = request({host, port: server.address().port, path, method, headers: {Host: hostHeader}}, res => {
      const chunks = [];
      res.on('data', chunk => chunks.push(chunk));
      res.on('end', () => resolve({status: res.statusCode, headers: res.headers, body: Buffer.concat(chunks)}));
    });
    req.on('error', reject);
    req.end();
  });

  const download = await send(downloadPath);
  assert.equal(download.status, 200);
  assert.equal(download.headers['content-type'], 'application/vnd.android.package-archive');
  assert.equal(download.headers['content-disposition'], 'attachment; filename="HUMAN-Cell.apk"');
  assert.deepEqual(download.body, apk);
  const head = await send(downloadPath, 'HEAD');
  assert.equal(head.status, 200);
  assert.equal(head.body.length, 0);
  assert.equal((await send('/anything-else')).status, 404);
  assert.equal((await send(downloadPath, 'POST')).status, 405);
  assert.equal((await send(downloadPath, 'GET', 'other.example')).status, 403);
  allowed = false;
  assert.equal((await send(downloadPath)).status, 403);
});
