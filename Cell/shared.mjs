// The selected phone loads the desktop application's own responsive client.
import {createServer,request} from 'node:http';
import {randomBytes,timingSafeEqual} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {execFile} from 'node:child_process';
import {promisify} from 'node:util';
import {isIPv4} from 'node:net';
import {setTimeout as delay} from 'node:timers/promises';
import {sharedDesktopPorts,withBrowser} from '../game-ui/smoke-browser.mjs';

// A busy desktop can keep serving its current session while a second
// shared window runs the current UI. Keep requests and tab sync together.
function backendFor(port, desktopPort) {
  if(![4177,4180,4182].includes(port)) throw Error('Unsupported Cell port.');
  // The inert smoke-pair server has its own port. Never suggest it to users.
  if(!sharedDesktopPorts.includes(desktopPort) && desktopPort!==4212) throw Error('Unsupported Game UI port.');
  return 'http://127.0.0.1:'+(port===4180 ? 4181 : desktopPort)+'/';
}
const client = readFileSync(new URL('./shared/sync.js',import.meta.url));
const mirrorIcon = readFileSync(new URL('./shared/mirror-180.png',import.meta.url));
const shellLimit = 8*1024*1024;

// An older desktop process can read today's index.html from disk while its
// in-memory route table still lacks the corresponding scripts. Check the
// same bundle contract as Start-GameUI before opening a shared window.
function currentShell(page,protocol,editor) {
  return protocol==='7' && editor==='1' && page.includes('id="tab-home"') &&
    page.includes('id="session-label"') && page.includes('src="bundles/workspace.js"');
}

async function readAsset(url,options,read,mime) {
  const response=await read(url,options);
  if(response.status!==200 || !mime.test(response.headers.get('content-type')??'') ||
      Number(response.headers.get('content-length'))>shellLimit || !response.body){
    await response.body?.cancel();
    throw Error('Missing desktop asset.');
  }
  const parts=[];
  let size=0;
  for await(const chunk of response.body){
    size+=chunk.length;
    if(size>shellLimit) throw Error('Unexpected desktop asset size.');
    parts.push(chunk);
  }
  return {text:Buffer.concat(parts).toString(),headers:response.headers};
}

export async function verifyDesktop(port,desktopPort,read=fetch) {
  const backend=backendFor(port,desktopPort);
  const options={redirect:'error',signal:AbortSignal.timeout(5000)};
  let page;
  try {
    page=await readAsset(backend,options,read,/^text\/html\b/i);
  } catch {
    throw Error('Start Game UI on '+backend+' first.');
  }
  if(!page.text.includes('id="tab-home"')) throw Error('Start Game UI on '+backend+' first.');
  if(port===4180) return; // Independent API, served without a shared window.
  if(currentShell(page.text,page.headers.get('x-game-ui-protocol'),page.headers.get('x-game-ui-editor'))){
    try {
      const bundle=await readAsset(backend+'bundles/workspace.js',options,read,/^(?:text|application)\/javascript\b/i);
      if(['window.gameCameraHeader','window.StructureRecovery','window.ReportReader','window.gameJobReceipts =']
        .every(name=>bundle.text.includes(name))) return;
    } catch { /* Give the same recovery steps for a missing or partial bundle. */ }
  }
  const other=sharedDesktopPorts.find(candidate=>candidate!==desktopPort);
  throw Error('The desktop on '+backend+' is outdated or incomplete. Restart it when idle, or start '+
    'the current Game UI on '+other+' and run Start-SharedCell.ps1 with -DesktopPort '+other+'.');
}

export function mirrorPage(html) {
  return html.replace(/<title>[^<]*<\/title>/, '<title>H.U.M.A.N Mirror</title>')
    .replace('<span id="session-label">',
      '<span id="mirror-label" translate="no" lang="en">Desktop Mirror</span><span id="session-label">')
    .replace('aria-labelledby="session-label session-open"', 'aria-labelledby="mirror-label session-label session-open"')
    .replace(/<link rel="icon"[^>]*>/, '<link rel="icon" href="/mirror-180.png" type="image/png">')
    .replace('</head>', '<link rel="apple-touch-icon" sizes="180x180" href="/mirror-180.png">' +
      '<meta name="apple-mobile-web-app-title" content="H.U.M.A.N Mirror"></head>')
    .replace('</body>', '<script defer src="/shared-navigation.js"></script></body>');
}
function tailnetIp(value) {
  return typeof value==='string' && isIPv4(value) && value.startsWith('100.') &&
    Number(value.split('.')[1])>=64 && Number(value.split('.')[1])<=127;
}

// Installer and standalone API callers stay Android-only. Mirror also serves iOS.
export function identity(status, phone, {mirror=false}={}) {
  const peers = Object.values(status.Peer ?? {}).filter(p =>
    Array.isArray(p?.TailscaleIPs) && p.TailscaleIPs.includes(phone));
  const peer = peers.length===1 && peers[0];
  const host = status.Self?.TailscaleIPs?.find(tailnetIp);
  const os = String(peer?.OS ?? '').toLowerCase();
  if (!tailnetIp(phone) || !host || phone===host || status.BackendState !== 'Running' ||
      peer?.Online===false || peer?.Expired || status.Self?.Expired ||
      (peer?.KeyExpiry && !(Date.parse(peer.KeyExpiry)>Date.now())) ||
      !peer?.UserID || peer.UserID !== status.Self.UserID || !peer.ID ||
      !(os === 'android' || (mirror && os === 'ios')))
    throw Error(`Select a same-account ${mirror ? 'Android or iOS' : 'Android'} peer on this Tailscale network.`);
  return {host, id:peer.ID};
}

// A failed check immediately invalidates the lease and any open transfers.
// Monotonic time also bounds stale access during wall-clock adjustments.
export function pinPeer(read, first, server, onRevoked=()=>{}, clock=()=>performance.now()) {
  let verified=clock(), revision=0;
  const revoke=()=>{
    if(verified!==-Infinity){
      verified=-Infinity;
      onRevoked();
      server.closeAllConnections();
    }
  };
  const authorized=()=>{
    if(clock()-verified>=15000) revoke();
    return verified!==-Infinity;
  };
  const check=()=>{
    const request=++revision;
    const apply=peer=>{
      if(request!==revision) return;
      // A successful lookup after sleep still starts a fresh session.
      authorized();
      if(peer?.host===first.host && peer.id===first.id) verified=clock();
      else revoke();
    };
    try {
      const peer=read();
      if(peer?.then) return peer.then(apply,()=>apply(null));
      apply(peer);
    } catch { apply(null); }
  };
  return {authorized,check};
}

// Never forward a browser's credentials to the desktop. A Mirror page gets
// a separate, in-memory grant per relay lifetime and port. Cookies are not
// port-scoped by browsers, so concurrent relays must use different names.
function mirrorGrant(port) {
  const name='HumanMirror'+port+'=';
  let secret=randomBytes(32).toString('hex');
  return {
    renew(){secret=randomBytes(32).toString('hex');},
    issue(res){res.setHeader('Set-Cookie',name+secret+'; HttpOnly; SameSite=Strict; Path=/');},
    accepts(headers){
      const matches=(headers.cookie ?? '').split(';').map(x=>x.trim()).filter(x=>x.startsWith(name));
      if(matches.length!==1) return false;
      const token=matches[0].slice(name.length);
      return /^[a-f0-9]{64}$/.test(token) && timingSafeEqual(Buffer.from(token),Buffer.from(secret));
    }
  };
}

function localRequestPath(value) {
  const path=value.split('?',1)[0];
  if(!/^\/(?!\/)/.test(path) || /[\\#\x00-\x20\x7f]/.test(value) ||
      /%(?:2f|5c|00|0d|0a)/i.test(path)) return false;
  try { return new URL(value,'http://localhost').pathname===path; }
  catch { return false; }
}

const tabIds = new Set(['home','disease','longevity','viewer','dynamics','edits',
  'structures','results','pdf','power','machines']);

async function activeTab(call,desktop) {
  const result=await call('Runtime.evaluate',{expression:
    `location.href.split('#')[0]==='${desktop}' &&
      document.querySelector('[role=tab][id^=tab-][aria-selected=true]')?.id.slice(4)`});
  const tab=result.result.value;
  return tabIds.has(tab) ? tab : null;
}

async function selectTab(call,value,desktop) {
  // Only navigation is mirrored. Never dispatch a form submit or replay input.
  if(!tabIds.has(value)) return false;
  const result=await call('Runtime.evaluate',{expression:
    `(() => {
      if(location.href.split('#')[0]!=='${desktop}') return false;
      const t=document.getElementById('tab-${value}');
      if(!t || t.disabled) return false;
      if(t.ariaSelected!=='true'){
        // A script can click a tab behind a modal even though a person
        // cannot. Acknowledge with the current desktop tab and drop the
        // request instead of navigating under a dialog or replaying it.
        if(document.querySelector('dialog[open]')) return true;
        const pick=t.getAttribute('aria-expanded')==='true' &&
          document.querySelector('.window-pick[aria-controls="${value}"]');
        (pick || t).click();
      }
      return t.ariaSelected==='true';
    })()`});
  return result.result.value;
}

function forward(req,res,send,mirror,backend) {
  const headers={};
  for(const name of ['accept','content-type','content-length','if-none-match','x-game-ui'])
    if(req.headers[name]!==undefined) headers[name]=req.headers[name];
  if(req.method==='POST') headers.origin=new URL(backend).origin;
  const upstream=request(backend,{path:req.url,method:req.method,headers,maxHeaderSize:128*1024},reply=>{
    const out={'Cache-Control':'no-store'};
    for(const name of ['content-type','content-disposition','etag','referrer-policy','x-frame-options',
      'x-handoff-note','x-handoff-inventory','x-handoff-checksum','x-game-ui-protocol'])
      if(reply.headers[name]) out[name]=reply.headers[name];
    const policy=reply.headers['content-security-policy'];
    if(policy) out['Content-Security-Policy']=policy.replace("frame-src http://127.0.0.1:*","frame-src 'self'");
    const location=reply.headers.location;
    if(location){
      let next;
      try {next=new URL(location,backend);} catch {reply.resume();return send(502);}
      if(next.origin!==new URL(backend).origin || next.username || next.password ||
          !localRequestPath(next.pathname+next.search)){
        reply.resume();return send(502);
      }
      out.Location=next.pathname+next.search+next.hash;
    }
    const failed=()=>res.headersSent?res.destroy():send(502);
    reply.on('error',failed);
    if(mirror && req.url.split('?')[0]==='/' && reply.statusCode===200){
      const parts=[];
      let length=0;
      reply.on('data',chunk=>{
        length+=chunk.length;
        if(length>shellLimit){reply.destroy();send(502);return;}
        parts.push(chunk);
      });
      reply.on('end',()=>{
        if(res.destroyed || res.writableEnded) return;
        const html=Buffer.concat(parts).toString();
        if(!reply.complete || !currentShell(html,reply.headers['x-game-ui-protocol'],reply.headers['x-game-ui-editor']))
          return send(503,'The desktop changed. Restart Mirror with the current Game UI.');
        res.writeHead(200,out);res.end(mirrorPage(html));
      });
    }else{
      res.writeHead(reply.statusCode,out);reply.pipe(res);
    }
  });
  // Bound desktop startup separately from long-running requests and downloads.
  const opening=mirror && req.method==='GET' && req.url.split('?')[0]==='/';
  upstream.setTimeout(opening?10000:300000,()=>upstream.destroy(Error('Desktop timed out.')));
  upstream.on('error',()=>res.headersSent?res.destroy():send(502));
  req.on('aborted',()=>upstream.destroy());
  res.on('close',()=>{if(!res.writableFinished) upstream.destroy();});
  req.pipe(upstream);
}

export function relay({host,phone,call,authorized,route=forward,port=4177,desktopPort=sharedDesktopPorts[0]}) {
  const backend=backendFor(port,desktopPort);
  const mirror=port!==4180;
  const authority=host+':'+port;
  const origin='http://'+authority;
  const grant=mirrorGrant(port);
  let serial=Promise.resolve();
  let pending=0;
  const server=createServer({headersTimeout:10000,requestTimeout:120000,keepAliveTimeout:5000},async(req,res)=>{
    res.setHeader('Cache-Control','no-store');
    res.setHeader('Cross-Origin-Resource-Policy','same-origin');
    res.setHeader('X-Content-Type-Options','nosniff');
    res.setHeader('Referrer-Policy','no-referrer');
    res.setHeader('X-Frame-Options','SAMEORIGIN');
    res.setHeader('Permissions-Policy','camera=(), microphone=(), geolocation=(), payment=()');
    const send=(code,body='',type='text/plain')=>{
      if(res.destroyed || res.writableEnded || res.headersSent) return;
      res.writeHead(code,{'Content-Type':type});res.end(body);
    };
    const post=req.method==='POST';
    if(req.socket.remoteAddress!==phone || req.headers.host!==authority || !authorized() ||
      req.headersDistinct.host?.length!==1 || (req.headersDistinct.origin?.length??0)>1 ||
      (req.headers.origin!==undefined && req.headers.origin!==origin) ||
      (req.headers['sec-fetch-site'] && !['same-origin','none'].includes(req.headers['sec-fetch-site'])) ||
      (post && req.headers.origin!==origin)) return send(403);
    if(!post && req.method!=='GET') return send(405);
    if(!localRequestPath(req.url)) return send(400);
    if(req.headers['transfer-encoding'] || (!post && Number(req.headers['content-length']??0)!==0)) return send(400);
    if(!mirror && !req.url.startsWith('/api/') && !req.url.startsWith('/workflow/')) return send(404);
    if(req.url==='/mirror-180.png' && !post) return send(200,mirrorIcon,'image/png');
    if(mirror){
      if(!post && req.url.split('?',1)[0]==='/') grant.issue(res);
      else if(!grant.accepts(req.headers)){
        res.setHeader('X-Cell-Session','expired');
        return send(403);
      }
    }
    if(req.url==='/shared-navigation.js' && !post) return send(200,client,'text/javascript');
    if(req.url==='/shared-navigation'){
      if(req.headers['x-cell']!=='1') return send(403);
      if(Number(req.headers['content-length']??0)!==0) return send(400);
      const next=req.headers['x-cell-tab'];
      if(post && !tabIds.has(next)) return send(400);
      if(pending>=8) return send(429);
      pending++;
      const sync=async()=>{
        if(res.destroyed || !authorized() || !grant.accepts(req.headers)) return send(403);
        if(post && !await selectTab(call,next,backend)) return send(409);
        const tab=await activeTab(call,backend);
        if(!authorized() || !grant.accepts(req.headers)) return send(403);
        return send(200,JSON.stringify({tab}),'application/json');
      };
      serial=serial.then(sync,sync);
      try {await serial;} catch {send(503);} finally {pending--;}
      return;
    }
    if(post){
      if(!req.url.startsWith('/workflow/live/') &&
        !(req.url.startsWith('/api/') && req.headers['x-game-ui']==='1')) return send(403);
      if(!/^\d+$/.test(req.headers['content-length']??'') ||
        Number(req.headers['content-length'])>128*1024*1024) return send(413);
    }
    try {route(req,res,send,mirror,backend);} catch {send(502);}
  });
  server.maxConnections=48;
  server.revoke=()=>grant.renew();
  return server;
}

export function shareTargets(status,phone,port,secondPhone) {
  if(![4177,4180,4182].includes(port)) throw Error('Unsupported Cell port.');
  const targets=[{phone,port,...identity(status,phone,{mirror:port!==4180})}];
  if(secondPhone!==undefined){
    if(port===4180) throw Error('The independent API accepts one phone.');
    const second=identity(status,secondPhone,{mirror:true});
    if(targets[0].id===second.id || phone===secondPhone) throw Error('Select two different phones.');
    targets.push({phone:secondPhone,port:port===4177?4182:4177,...second});
  }
  return targets;
}

async function shareWindow({host,id,phone,port},binary,desktopPort,status) {
  const backend=backendFor(port,desktopPort);
  const mirror=port!==4180;
  const read=async()=>identity(await status(),phone,{mirror});
  const serve=async ({call,stopped,events}={}) => {
    const server=relay({host,phone,call,authorized:()=>peer.authorized(),port,desktopPort});
    const peer=pinPeer(read,{host,id},server,server.revoke);
    let check,finish;
    try {
      if(mirror){
        await call('Page.enable');
        for(let i=0;i<50;i++){
          if ((await call('Runtime.evaluate',{expression:"location.href.split('#')[0]"})).result.value===backend) break;
          if(i===49) throw Error('Shared desktop did not open.');
          await delay(200);
        }
      }
      await peer.check();
      if(!peer.authorized()) throw Error('The selected phone is no longer available.');
      if(stopped?.aborted) return;
      check=setInterval(peer.check,10000);
      await new Promise((resolve,reject)=>{
        finish=resolve;
        server.once('error',reject);
        stopped?.addEventListener('abort',resolve,{once:true});
        events?.once('Inspector.detached',resolve);
        process.once('SIGINT',resolve);
        process.once('SIGTERM',resolve);
        server.listen(port,host,()=>console.log((mirror?'Mirror':'App API')+' ready at http://'+host+':'+port+'/'));
      });
    } finally {
      if(finish){
        process.off('SIGINT',finish);
        process.off('SIGTERM',finish);
        events?.off('Inspector.detached',finish);
        stopped?.removeEventListener('abort',finish);
      }
      clearInterval(check); server.close(); server.closeAllConnections();
    }
  };
  if(mirror) await withBrowser(binary,serve,{sharedWindow:true,sharedPort:desktopPort});
  else await serve();
}
async function main() {
  const [binary,phone,tailscale='tailscale.exe',portText='4177',desktopText=String(sharedDesktopPorts[0]),secondPhone]=process.argv.slice(2);
  const port=Number(portText),desktopPort=Number(desktopText);
  if(!sharedDesktopPorts.includes(desktopPort)) throw Error('Unsupported Game UI port.');
  const run=promisify(execFile);
  // Share only an in-flight daemon lookup. No cached permission or cookies
  // are reused across windows, and a slow lookup does not block the relay.
  let checking;
  const status=()=>checking??=run(tailscale,['status','--json'],
    {timeout:4000,windowsHide:true,encoding:'utf8',maxBuffer:8388608})
    .then(({stdout})=>JSON.parse(stdout)).finally(()=>{checking=null;});
  const targets=shareTargets(await status(),phone,port,secondPhone);
  await verifyDesktop(port,desktopPort);
  await Promise.all(targets.map(async target=>{
    try { await shareWindow(target,binary,desktopPort,status); }
    catch(error){
      console.error('Cell port '+target.port+' stopped. '+error.message);
      process.exitCode=1;
    }
  }));
}
if (import.meta.main) main().catch(e=>{console.error(e.message);process.exitCode=1;});
