// A read-only APK download on the same selected-phone access policy as Shared Cell.
import {createServer} from 'node:http';
import {readFileSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {basename} from 'node:path';
import {identity,pinPeer} from '../shared.mjs';

export const downloadPort = 4179;
export const downloadPath = '/HUMAN-Cell.apk';
export const humanDownloadPath = '/HUMAN.apk';

export function installerServer({host, phone, authorized, apk, path = downloadPath}) {
  if (path !== downloadPath && path !== humanDownloadPath) throw Error('Unknown installer.');
  const server=createServer({headersTimeout:10000,requestTimeout:30000},(req, res) => {
    res.setHeader('Cache-Control', 'no-store');
    res.setHeader('X-Content-Type-Options', 'nosniff');
    res.setHeader('Referrer-Policy', 'no-referrer');
    res.setHeader('Cross-Origin-Resource-Policy','same-origin');
    res.setHeader('X-Frame-Options','DENY');
    if (req.socket.remoteAddress !== phone || req.headers.host !== `${host}:${downloadPort}` ||
        req.headersDistinct.host?.length!==1 || req.headers['transfer-encoding'] ||
        Number(req.headers['content-length']??0)!==0 ||
        (req.headers.origin!==undefined && req.headers.origin!=='http://'+host+':'+downloadPort) ||
        (req.headers['sec-fetch-site'] && !['same-origin','none'].includes(req.headers['sec-fetch-site'])) ||
        !authorized()) {
      res.writeHead(403).end();
      return;
    }
    if (req.method !== 'GET' && req.method !== 'HEAD') {
      res.writeHead(405, {Allow: 'GET, HEAD'}).end();
      return;
    }
    if (req.url !== path) {
      res.writeHead(404).end();
      return;
    }
    res.writeHead(200, {
      'Content-Type': 'application/vnd.android.package-archive',
      'Content-Disposition': `attachment; filename="${path.slice(1)}"`,
      'Content-Length': apk.length,
    });
    res.end(req.method === 'HEAD' ? undefined : apk);
  });
  server.maxConnections=8;
  return server;
}

async function main() {
  const [apkFile, phone, tailscale] = process.argv.slice(2);
  if (!apkFile || !phone || !tailscale) throw Error('Supply the APK, selected phone address and Tailscale executable.');
  const apk = readFileSync(apkFile);
  if (!apk.length) throw Error('The APK is empty.');
  const filename=basename(apkFile);
  if(!['HUMAN.apk','HUMAN-Cell.apk'].includes(filename)) throw Error('Choose a supported portable APK.');
  const digest=createHash('sha256').update(apk).digest('hex');
  if(readFileSync(apkFile+'.sha256','utf8').trim()!==digest+'  '+filename){
    throw Error('APK checksum mismatch. Rebuild the signed installer.');
  }
  const read = () => identity(JSON.parse(execFileSync(tailscale, ['status', '--json'], {
    timeout: 4000, windowsHide: true, encoding: 'utf8', maxBuffer: 8388608,
  })), phone);
  const {host, id} = read();
  const path = basename(apkFile).toLowerCase() === 'human.apk' ? humanDownloadPath : downloadPath;
  const server = installerServer({host, phone, authorized:()=>peer.authorized(), apk, path});
  const peer=pinPeer(read,{host,id},server);
  const check=setInterval(peer.check,10000);
  try {
    await new Promise((resolve, reject) => {
      server.once('error', reject);
      process.once('SIGINT', resolve);
      process.once('SIGTERM', resolve);
      server.listen(downloadPort, host, () => {
        console.log(`Android installer: http://${host}:${downloadPort}${path}`);
        console.log(`SHA-256: ${digest}`);
      });
    });
  } finally {
    clearInterval(check);
    server.close();
    server.closeAllConnections();
  }
}

if (import.meta.main) main().catch(error => { console.error(error.message); process.exitCode = 1; });
