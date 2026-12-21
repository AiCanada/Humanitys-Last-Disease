// The selected phone loads the desktop application's own responsive client.
import {createServer,request} from 'node:http';
import {readFileSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {isIPv4} from 'node:net';
import {setTimeout as delay} from 'node:timers/promises';
import {withBrowser} from '../game-ui/smoke-browser.mjs';

const desktop = 'http://127.0.0.1:4175/';
const client = readFileSync(new URL('./shared/sync.js',import.meta.url));
export function identity(status, phone) {
  const peer = Object.values(status.Peer ?? {}).find(p => p.TailscaleIPs?.includes(phone));
  const host = status.Self?.TailscaleIPs?.find(isIPv4);
  if (!isIPv4(phone) || !host || status.BackendState !== 'Running' ||
      !peer?.UserID || peer.UserID !== status.Self.UserID || !peer.ID || peer.OS !== 'android')
    throw Error('Select a same-account Android peer on this Tailscale network.');
  return {host, id:peer.ID};
}


const tabIds = new Set(['home','disease','longevity','viewer','dynamics','edits',
  'structures','results','pdf','power','machines']);

async function activeTab(call) {
  const result=await call('Runtime.evaluate',{expression:
    `location.href.split('#')[0]==='${desktop}' &&
      document.querySelector('[role=tab][id^=tab-][aria-selected=true]')?.id.slice(4)`});
  const tab=result.result.value;
  return tabIds.has(tab) ? tab : null;
}

async function selectTab(call,value) {
  // Only navigation is mirrored. Never dispatch a form submit or replay input.
  if(!tabIds.has(value)) return false;
  const result=await call('Runtime.evaluate',{expression:
    `(() => {
      if(location.href.split('#')[0]!=='${desktop}') return false;
      const t=document.getElementById('tab-${value}');
      if(!t || t.disabled) return false;
      if(t.ariaSelected!=='true'){
        const pick=t.getAttribute('aria-expanded')==='true' &&
          document.querySelector('.window-pick[aria-controls="${value}"]');
        (pick || t).click();
      }
      return t.ariaSelected==='true';
    })()`});
  return result.result.value;
}

function forward(req,res,send) {
  const headers={};
  for(const name of ['accept','content-type','content-length','if-none-match','x-game-ui'])
    if(req.headers[name]!==undefined) headers[name]=req.headers[name];
  if(req.method==='POST') headers.origin=new URL(desktop).origin;
  const upstream=request(desktop,{path:req.url,method:req.method,headers},reply=>{
    const out={'Cache-Control':'no-store'};
    for(const name of ['content-type','content-disposition','etag','referrer-policy','x-frame-options'])
      if(reply.headers[name]) out[name]=reply.headers[name];
    const policy=reply.headers['content-security-policy'];
    if(policy) out['Content-Security-Policy']=policy.replace("frame-src http://127.0.0.1:*","frame-src 'self'");
    const location=reply.headers.location;
    if(location){
      const next=new URL(location,desktop);
      if(next.origin!==new URL(desktop).origin || next.pathname.startsWith('//')){
        reply.resume();return send(502);
      }
      out.Location=next.pathname+next.search+next.hash;
    }
    reply.on('error',()=>res.destroy());
    if(req.url.split('?')[0]==='/' && reply.statusCode===200){
      const parts=[];
      reply.on('data',chunk=>parts.push(chunk));
      reply.on('end',()=>{
        const page=Buffer.concat(parts).toString().replace('</body>','<script defer src="/shared-navigation.js"></script></body>');
        res.writeHead(200,out);res.end(page);
      });
    }else{
      res.writeHead(reply.statusCode,out);reply.pipe(res);
    }
  });
  upstream.on('error',()=>res.headersSent?res.destroy():send(502));
  req.on('aborted',()=>upstream.destroy());
  req.pipe(upstream);
}

export function relay({host,phone,call,authorized,route=forward}) {
  const origin='http://'+host+':4177';
  let serial=Promise.resolve();
  return createServer(async(req,res)=>{
    res.setHeader('Cache-Control','no-store');
    res.setHeader('Cross-Origin-Resource-Policy','same-origin');
    res.setHeader('X-Content-Type-Options','nosniff');
    const send=(code,body='',type='text/plain')=>{
      res.writeHead(code,{'Content-Type':type});res.end(body);
    };
    const post=req.method==='POST';
    if(req.socket.remoteAddress!==phone || req.headers.host!==host+':4177' || !authorized() ||
      (req.headers.origin && req.headers.origin!==origin) ||
      (req.headers['sec-fetch-site'] && !['same-origin','none'].includes(req.headers['sec-fetch-site'])) ||
      (post && req.headers.origin!==origin)) return send(403);
    if(!post && req.method!=='GET') return send(405);
    if(!/^\/(?!\/)/.test(req.url) || req.url.includes('\\')) return send(400);
    if(req.url==='/shared-navigation.js' && !post) return send(200,client,'text/javascript');
    if(req.url==='/shared-navigation'){
      if(req.headers['x-cell']!=='1') return send(403);
      const next=req.headers['x-cell-tab'];
      if(post && !tabIds.has(next)) return send(400);
      const sync=async()=>{
        if(res.destroyed || !authorized()) return send(403);
        if(post && !await selectTab(call,next)) return send(409);
        const tab=await activeTab(call);
        return send(200,JSON.stringify({tab}),'application/json');
      };
      serial=serial.then(sync,sync);
      try {await serial;} catch {send(503);}
      return;
    }
    if(post){
      if(!req.url.startsWith('/workflow/live/') &&
        !(req.url.startsWith('/api/') && req.headers['x-game-ui']==='1')) return send(403);
      if(!(Number(req.headers['content-length'])<=128*1024*1024)) return send(413);
    }
    route(req,res,send);
  });
}

async function main() {
  const [binary,phone,tailscale='tailscale.exe']=process.argv.slice(2);
  const read = () => identity(JSON.parse(execFileSync(tailscale,['status','--json'],
    {timeout:4000,windowsHide:true,encoding:'utf8',maxBuffer:8388608})),phone);
  const {host,id}=read();
  const response=await fetch(desktop,{redirect:'error',signal:AbortSignal.timeout(4000)});
  if (!response.ok || !(await response.text()).includes('id="tab-home"')) throw Error('Start Game UI on 4175 first.');
  await withBrowser(binary, async ({call,stopped,events}) => {
    let verified=Date.now();
    const authorized=()=>Date.now()-verified<15000;
    const server=relay({host,phone,call,authorized});
    const check=setInterval(()=>{
      try { const now=read(); verified=now.host===host && now.id===id ? Date.now() : 0; }
      catch { verified=0; }
    },10000);
    try {
      await call('Page.enable');
      for(let i=0;i<50;i++){
        if ((await call('Runtime.evaluate',{expression:"location.href.split('#')[0]"})).result.value===desktop) break;
        if(i===49) throw Error('Shared desktop did not open.');
        await delay(200);
      }
      await new Promise((resolve,reject)=>{
        server.once('error',reject);
        stopped.addEventListener('abort',resolve,{once:true});
        events.once('Inspector.detached',resolve);
        process.once('SIGINT',resolve);
        process.once('SIGTERM',resolve);
        server.listen(4177,host,()=>console.log('Cell ready at http://'+host+':4177/'));
      });
    } finally {
      clearInterval(check); server.close(); server.closeAllConnections();
    }
  },{sharedWindow:true});
}
if (import.meta.main) main().catch(e=>{console.error(e.message);process.exitCode=1;});
