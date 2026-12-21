// A read-only APK download on the same selected-phone access policy as Shared Cell.
import {createServer} from 'node:http';
import {readFileSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {identity} from '../shared.mjs';

export const downloadPort = 4179;
export const downloadPath = '/HUMAN-Cell.apk';

export function installerServer({host, phone, authorized, apk}) {
  return createServer((req, res) => {
    res.setHeader('Cache-Control', 'no-store');
    res.setHeader('X-Content-Type-Options', 'nosniff');
    res.setHeader('Referrer-Policy', 'no-referrer');
    if (req.socket.remoteAddress !== phone || req.headers.host !== `${host}:${downloadPort}` || !authorized()) {
      res.writeHead(403).end();
      return;
    }
    if (req.method !== 'GET' && req.method !== 'HEAD') {
      res.writeHead(405, {Allow: 'GET, HEAD'}).end();
      return;
    }
    if (req.url !== downloadPath) {
      res.writeHead(404).end();
      return;
    }
    res.writeHead(200, {
      'Content-Type': 'application/vnd.android.package-archive',
      'Content-Disposition': 'attachment; filename="HUMAN-Cell.apk"',
      'Content-Length': apk.length,
    });
    res.end(req.method === 'HEAD' ? undefined : apk);
  });
}

async function main() {
  const [apkFile, phone, tailscale] = process.argv.slice(2);
  if (!apkFile || !phone || !tailscale) throw Error('Supply the APK, selected phone address and Tailscale executable.');
  const apk = readFileSync(apkFile);
  if (!apk.length) throw Error('The APK is empty.');
  const read = () => identity(JSON.parse(execFileSync(tailscale, ['status', '--json'], {
    timeout: 4000, windowsHide: true, encoding: 'utf8', maxBuffer: 8388608,
  })), phone);
  const {host, id} = read();
  let verified = Date.now();
  const authorized = () => Date.now() - verified < 15000;
  const server = installerServer({host, phone, authorized, apk});
  const check = setInterval(() => {
    try {
      const now = read();
      verified = now.host === host && now.id === id ? Date.now() : 0;
    } catch { verified = 0; }
  }, 10000);
  try {
    await new Promise((resolve, reject) => {
      server.once('error', reject);
      process.once('SIGINT', resolve);
      process.once('SIGTERM', resolve);
      server.listen(downloadPort, host, () => {
        console.log(`Android installer: http://${host}:${downloadPort}${downloadPath}`);
        console.log(`SHA-256: ${createHash('sha256').update(apk).digest('hex')}`);
      });
    });
  } finally {
    clearInterval(check);
    server.close();
    server.closeAllConnections();
  }
}

if (import.meta.main) main().catch(error => { console.error(error.message); process.exitCode = 1; });
