import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {request as httpRequest} from 'node:http';
import {identity,mirrorPage,pinPeer,relay,shareTargets,verifyDesktop} from '../shared.mjs';
import {sharedDesktopPorts} from '../../game-ui/smoke-browser.mjs';

test('Mirror refuses reserved ports before reading and only recommends a launchable desktop', async()=>{
  const launcher=readFileSync(new URL('../Start-SharedCell.ps1',import.meta.url),'utf8');
  const option=launcher.split('\n').find(line=>line.includes('$DesktopPort ='));
  const allowed=option.match(/\d{4}/g).map(Number);
  assert.equal(allowed.pop(),sharedDesktopPorts[0]);
  assert.deepEqual(allowed.sort(),[...sharedDesktopPorts].sort());
  assert.deepEqual(sharedDesktopPorts,[4183,4176]);
  let reads=0;
  for (const port of [4174,4175]) {
    await assert.rejects(verifyDesktop(4177,port,async()=>{reads++}),/Unsupported Game UI port/);
  }
  assert.equal(reads,0);
});

test('one launcher assigns two explicit same-account phones separate windows and ports',()=>{
  const host='100.64.0.1',one='100.64.0.2',two='100.64.0.3';
  const device=(address,id)=>({ID:id,OS:'android',UserID:1,Online:true,TailscaleIPs:[address]});
  const status={BackendState:'Running',Self:{UserID:1,TailscaleIPs:[host]},
    Peer:{first:device(one,'a'),second:device(two,'b')}};
  assert.deepEqual(shareTargets(status,one,4177,two),[
    {host,id:'a',phone:one,port:4177},{host,id:'b',phone:two,port:4182},
  ]);
  assert.deepEqual(shareTargets(status,two,4182,one),[
    {host,id:'b',phone:two,port:4182},{host,id:'a',phone:one,port:4177},
  ]);
  assert.deepEqual(shareTargets(status,one,4180),[{host,id:'a',phone:one,port:4180}]);
  assert.throws(()=>shareTargets(status,one,4180,two),/one phone/);
  assert.throws(()=>shareTargets(status,one,4177,one),/different phones/);
  assert.throws(()=>shareTargets(status,one,4194,two),/Unsupported/);
  for(const update of [{ID:'a'},{Online:false},{UserID:2},{Expired:true}]){
    status.Peer.second={...device(two,'b'),...update};
    assert.throws(()=>shareTargets(status,one,4177,two));
    assert.equal(shareTargets(status,one,4177).length,1);
  }
});

test('a late peer lookup cannot reinstate a disconnected phone or keep a session across sleep',async()=>{
  const trusted={id:'verified',host:'100.64.0.1'};
  let time=0,closed=0,revoked=0;
  const checks=[];
  const read=()=>new Promise((resolve,reject)=>checks.push({resolve,reject}));
  const peer=pinPeer(read,trusted,{closeAllConnections(){closed++;}},()=>revoked++,()=>time);
  const first=peer.check(),second=peer.check();
  checks[1].reject(Error('VPN unavailable'));
  await second;
  assert.equal(peer.authorized(),false);
  checks[0].resolve(trusted);
  await first;
  assert.equal(peer.authorized(),false);
  const resume=peer.check();
  checks[2].resolve(trusted);
  await resume;
  assert.equal(peer.authorized(),true);
  time+=15000;
  assert.equal(peer.authorized(),false);
  assert.deepEqual([closed,revoked],[2,2]);
  const reconnect=peer.check();
  checks[3].resolve(trusted);
  await reconnect;
  time+=50000;
  const afterSleep=peer.check();
  checks[4].resolve(trusted);
  await afterSleep;
  assert.deepEqual([closed,revoked],[3,3]);
  assert.equal(peer.authorized(),true);
});

test('Mirror only opens a complete desktop with the current camera, drafts and reports',async()=>{
  const shell='<span id="tab-home"></span><span id="session-label"></span><script src="bundles/workspace.js"></script>';
  const bundle=['session-panel','structure-recovery','report-reader','job-receipts'].map(name=>
    readFileSync(new URL('../../game-ui/'+name+'.js',import.meta.url),'utf8'));
  const mock=({html=shell,editor='1',protocol='7',scripts=bundle,status=200,type='application/javascript'}={})=>{
    const calls=[];
    const read=async(url,options)=>{
      assert.equal(options.redirect,'error');
      assert.ok(options.signal instanceof AbortSignal);
      assert.equal(options.method??'GET','GET');
      calls.push(url);
      return url.endsWith('/bundles/workspace.js')?
        new Response(scripts.join('\n'),{status,headers:{'content-type':type}}):
        new Response(html,{headers:{'content-type':'text/html; charset=utf-8',
          'x-game-ui-protocol':protocol,'x-game-ui-editor':editor}});
    };
    return {calls,read};
  };
  for(const [port,desktop] of [[4177,4183],[4182,4176]]){
    const {calls,read}=mock();
    await verifyDesktop(port,desktop,read);
    const base='http://127.0.0.1:'+desktop+'/';
    assert.deepEqual(calls,[base,base+'bundles/workspace.js']);
  }
  for(const bad of [{editor:''},{protocol:'5'},{protocol:'6'},{html:shell.replace('bundles/workspace.js','session-panel.js')},
    {status:404},{type:'text/html'},...bundle.map((_,i)=>({scripts:bundle.filter((_,j)=>i!==j)}))]){
    const {read,calls}=mock(bad);
    await assert.rejects(verifyDesktop(4177,4176,read),/outdated or incomplete.*-DesktopPort 4183/);
    assert.ok(calls.length<=2);
    assert.ok(calls.every(url=>url.startsWith('http://127.0.0.1:4176/')));
  }
  const api=mock({editor:'',html:'<span id="tab-home"></span>'});
  await verifyDesktop(4180,4176,api.read);
  assert.deepEqual(api.calls,['http://127.0.0.1:4181/']);
  const offline=async()=>{throw Error('Disconnected');};
  await assert.rejects(verifyDesktop(4177,4176,offline),/Start Game UI/);
  await assert.rejects(verifyDesktop(4177,4183,async(url,options)=>
    url.endsWith('.js') ? offline() : mock().read(url,options)),/-DesktopPort 4176/);
});

function query(server,port,path='/',headers={},method='GET'){
  const host='127.0.0.1';
  return new Promise((resolve,reject)=>{
    const req=httpRequest({host,port:server.address().port,path,method,headers:{
      Host:host+':'+port,Origin:'http://'+host+':'+port,'Content-Length':0,...headers
    }},res=>{
      res.resume();
      res.on('end',()=>resolve(res));
    });
    req.on('error',reject);
    req.end();
  });
}

async function openMirror(server,port){
  const page=await query(server,port);
  assert.equal(page.statusCode,200);
  const [header]=page.headers['set-cookie'];
  assert.ok(header.startsWith('HumanMirror'+port+'='));
  assert.match(header,/; HttpOnly; SameSite=Strict; Path=\/$/);
  assert.equal(page.headers['cache-control'],'no-store');
  return header.split(';')[0];
}

test('Mirror has its own browser name and home screen icon and exactly one sync client',()=>{
  const html=readFileSync(new URL('../../game-ui/index.html',import.meta.url),'utf8');
  const page=mirrorPage(html);
  assert.match(page,/<title>H\.U\.M\.A\.N Mirror<\/title>/);
  assert.equal(page.match(/>Desktop Mirror<\/span>/g)?.length,1);
  assert.match(page,/aria-labelledby="mirror-label session-label session-open"/);
  assert.doesNotMatch(html,/id="mirror-label"|>Cell CPU</);
  assert.match(page,/rel="apple-touch-icon" sizes="180x180" href="\/mirror-180.png"/);
  assert.equal(page.match(/src="\/shared-navigation.js"/g).length,1);
  assert.doesNotMatch(page,/href="assets\/favicon.svg"/);
  assert.doesNotMatch(html,/shared-navigation|mirror-180/);
  assert.equal(page.match(/role="tab"/g).length,11);
});

test('pin a single same-owner Android peer',()=>{
  const peer={ID:'mobile',OS:'android',UserID:1,TailscaleIPs:['100.64.0.2']};
  const status={BackendState:'Running',Self:{UserID:1,TailscaleIPs:['100.64.0.1']},Peer:{peer}};
  assert.equal(identity(status,'100.64.0.2').id,'mobile');
  assert.throws(()=>identity(status,'100.64.0.3'));
  peer.UserID=2;
  assert.throws(()=>identity(status,'100.64.0.2'));
});

test('only full Mirror accepts a same-owner iOS browser alongside Android',()=>{
  const phone='100.64.0.2';
  const peer={ID:'mobile',OS:'iOS',UserID:1,TailscaleIPs:[phone]};
  const status={BackendState:'Running',Self:{UserID:1,TailscaleIPs:['100.64.0.1']},Peer:{peer}};
  const mirror=()=>identity(status,phone,{mirror:true});
  for(const os of ['iOS','ios','IOS']){
    peer.OS=os;
    assert.deepEqual(mirror(),{host:'100.64.0.1',id:'mobile'});
    assert.throws(()=>identity(status,phone),/Android peer/); // Installer
    assert.throws(()=>identity(status,phone,{mirror:false}),/Android peer/); // App API
  }
  for(const os of ['windows','macOS','linux',undefined]){
    peer.OS=os;
    assert.throws(mirror,/Android or iOS/);
  }
  peer.OS='android';
  assert.equal(mirror().id,'mobile');
  peer.OS='iOS';
  assert.throws(()=>identity(status,'100.64.0.3',{mirror:true}));
  peer.UserID=2;
  assert.throws(mirror);
  peer.UserID=1;
  status.BackendState='Stopped';
  assert.throws(mirror);
  status.BackendState='Running';
  delete peer.ID;
  assert.throws(mirror);
});

test('the phone uses the original UI and forwards each action once',async t=>{
  let count=0,allowed=true,tab='home';
  const call=async (method,{expression})=>{
    assert.equal(method,'Runtime.evaluate');
    if(expression.includes("getElementById('tab-")){
      tab=expression.match(/getElementById\('tab-([a-z]+)/)[1];
      return {result:{value:true}};
    }
    return {result:{value:tab}};
  };
  const host='127.0.0.1';
  const route=(req,res,send)=>{if(req.url!=='/') count++;send(200);};
  const server=relay({host,phone:host,call,authorized:()=>allowed,route});
  await new Promise(resolve=>server.listen(0,host,resolve));
  t.after(()=>server.close());
  const url='http://'+host+':'+server.address().port;
  const origin='http://'+host+':4177';
  const cookie=await openMirror(server,4177);
  const send=async(path,post=false,headers={})=>{
    const {request}=await import('node:http');
    return new Promise((resolve,reject)=>{
      const r=request(url+path,{method:post?'POST':'GET',headers:{Host:host+':4177',
        'X-Cell':'1',Origin:origin,'Content-Length':0,Cookie:cookie,...headers}},res=>{
        let body='';
        res.on('data',chunk=>body+=chunk);
        res.on('end',()=>resolve({status:res.statusCode,body}));
      });
      r.on('error',reject);r.end();
    });
  };
  const nav='/shared-navigation';
  assert.equal((await send('/mirror-180.png')).status,200);
  assert.equal((await send('/mirror-180.png',true)).status,403);
  assert.equal((await send(nav,false,{Host:'example.org'})).status,403);
  assert.equal((await send(nav,true,{Origin:'https://example.org'})).status,403);
  assert.equal((await send(nav,true,{'X-Cell-Tab':'not-a-tab'})).status,400);
  assert.equal((await send('/input',true)).status,403);
  assert.equal((await send('/api/start',true)).status,403);
  assert.equal((await send('/api/start',true,{'X-Game-UI':'1',Origin:'https://example.org'})).status,403);
  assert.equal(count,0);
  assert.equal((await send('/api/start',true,{'X-Game-UI':'1'})).status,200);
  assert.equal(count,1);
  assert.equal(JSON.parse((await send(nav,true,{'X-Cell-Tab':'viewer'})).body).tab,'viewer');
  tab='machines';
  assert.equal(JSON.parse((await send(nav)).body).tab,'machines');
  assert.equal(count,1);
  allowed=false;
  assert.equal((await send('/')).status,403);
  assert.equal((await send('/mirror-180.png')).status,403);
});

test('the installed app can reach its own API and cannot control a shared window',async t=>{
  const host='127.0.0.1', port=4180, origin='http://'+host+':'+port;
  let authorized=true;
  const requests=[];
  const server=relay({host,phone:host,port,authorized:()=>authorized,
    call:()=>assert.fail('independent navigation reached the shared browser'),
    route(req,res,send,mirror){requests.push([req.method,req.url,mirror]);send(200);}});
  await new Promise(resolve=>server.listen(0,host,resolve));
  t.after(()=>server.close());
  const {request}=await import('node:http');
  const send=(path,method='GET',headers={})=>new Promise((resolve,reject)=>{
    const req=request({host,port:server.address().port,path,method,headers:{
      Host:host+':'+port,Origin:origin,'Content-Length':0,'X-Cell':'1','X-Cell-Tab':'viewer',...headers
    }},res=>{res.resume();resolve(res.statusCode);});
    req.on('error',reject);req.end();
  });
  for(const path of ['/','/shared-navigation','/shared-navigation.js','/mirror-180.png']){
    assert.equal(await send(path),404);
    assert.equal(await send(path,'POST'),404);
  }
  assert.equal(await send('/api/settings','GET',{Host:host+':4177'}),403);
  assert.equal(await send('/api/settings','GET',{Origin:origin.replace('4180','4182')}),403);
  assert.equal(await send('/api/start','POST'),403);
  assert.equal(await send('/api/settings'),200);
  assert.equal(await send('/api/start','POST',{'X-Game-UI':'1'}),200);
  assert.equal(await send('/workflow/live/session'),200);
  authorized=false;
  assert.equal(await send('/api/settings'),403);
  assert.deepEqual(requests,[['GET','/api/settings',false],['POST','/api/start',false],
    ['GET','/workflow/live/session',false]]);
});

test('the second Mirror uses the same dedicated desktop for navigation and requests',async t=>{
  const host='127.0.0.1', port=4182, desktopPort=4183;
  const backend='http://127.0.0.1:4183/';
  const calls=[], routes=[];
  const args={host,phone:host,port,desktopPort,authorized:()=>true,
    async call(method,{expression}){
      calls.push([method,expression]);
      return {result:{value:expression.includes('getElementById') ? true : 'pdf'}};
    },
    route(req,res,send,mirror,url){if(req.url!=='/') routes.push([req.url,mirror,url]);send(200);}
  };
  assert.throws(()=>relay({...args,desktopPort:4181}),/Unsupported Game UI port/);
  assert.throws(()=>relay({...args,port:4181}),/Unsupported Cell port/);
  const server=relay(args);
  await new Promise(resolve=>server.listen(0,host,resolve));
  t.after(()=>server.close());
  const cookie=await openMirror(server,port);
  const {request}=await import('node:http');
  const send=path=>new Promise((resolve,reject)=>{
    const req=request({host,port:server.address().port,path,method:'POST',headers:{
      Host:host+':'+port,Origin:'http://'+host+':'+port,'Content-Length':0,'X-Game-UI':'1',
      'X-Cell':'1','X-Cell-Tab':'pdf',Cookie:cookie
    }},res=>{
      let body='';
      res.on('data',chunk=>body+=chunk);
      res.on('end',()=>resolve([res.statusCode,body]));
    });
    req.on('error',reject);req.end();
  });
  assert.deepEqual(await send('/shared-navigation'),[200,'{"tab":"pdf"}']);
  assert.deepEqual(await send('/api/pdf'),[200,'']);
  assert.equal(calls.length,2);
  for(const [method,expression] of calls){
    assert.equal(method,'Runtime.evaluate');
    assert.ok(expression.includes(backend));
  }
  assert.deepEqual(routes,[['/api/pdf',true,backend]]);
});

test('concurrent relays have independent sessions, expiry and destinations',async t=>{
  const host='127.0.0.1';
  const submitted=[];
  const create=async (port,desktopPort)=>{
    const server=relay({host,phone:host,port,desktopPort,authorized:()=>true,
      call:async()=>({result:{value:'machines'}}),
      route(req,res,send,mirror,url){
        if(req.method==='POST') submitted.push([port,url]);
        send(200);
      }});
    await new Promise(resolve=>server.listen(0,host,resolve));
    t.after(()=>server.close());
    return server;
  };
  const [a,b]=await Promise.all([create(4177,4176),create(4182,4183)]);
  const [ca,cb]=await Promise.all([openMirror(a,4177),openMirror(b,4182)]);
  const post=(server,port,cookie,extra={})=>query(server,port,'/api/start',
    {'X-Game-UI':'1',Cookie:cookie,...extra},'POST').then(r=>r.statusCode);
  const both=ca+'; '+cb;
  for(const cookie of ['',cb,cb.replace('4182','4177'),ca+'; '+ca]){
    assert.equal(await post(a,4177,cookie),403);
    assert.equal((await query(a,4177,'/shared-navigation',{'X-Cell':'1',Cookie:cookie})).statusCode,403);
  }
  assert.equal(await post(b,4182,ca),403);
  assert.equal(await post(a,4177,both,{'Sec-Fetch-Site':'cross-site'}),403);
  assert.equal(await post(a,4177,both,{Origin:'null'}),403);
  for(const path of ['/api/../settings','//other.example/','/api/a%2fb','/api/%2e%2e/x']){
    assert.equal((await query(a,4177,path,{Cookie:ca})).statusCode,400);
  }
  assert.deepEqual(submitted,[]);
  assert.deepEqual(await Promise.all([post(a,4177,both),post(b,4182,both)]),[200,200]);
  a.revoke();
  assert.equal(await post(a,4177,both),403);
  assert.equal(await post(b,4182,both),200);
  assert.equal(await post(a,4177,await openMirror(a,4177)),200);
  assert.deepEqual(submitted.map(x=>x[0]),[4177,4182,4182,4177]);
  for(const [port,url] of submitted) assert.equal(url,port===4177?'http://127.0.0.1:4176/':'http://127.0.0.1:4183/');
});

test('peer changes, offline devices and unverifiable leases close access',()=>{
  const host='100.90.10.1',phone='100.90.10.2';
  const peer={ID:'one',OS:'android',UserID:1,Online:true,TailscaleIPs:[phone]};
  const status={BackendState:'Running',Self:{UserID:1,TailscaleIPs:[host]},Peer:{peer}};
  const read=()=>identity(status,phone);
  let closed=0,revoked=0;
  const pinned=pinPeer(read,read(),{closeAllConnections(){closed++;}},()=>revoked++);
  for(const update of [{ID:'two'},{Online:false},{Expired:true},{KeyExpiry:'2001-01-01T00:00:00Z'}]){
    status.Peer.peer={...peer,...update};
    pinned.check();
    assert.equal(pinned.authorized(),false);
    status.Peer.peer=peer;
    pinned.check();
    assert.equal(pinned.authorized(),true);
  }
  assert.equal(closed,4);
  assert.equal(revoked,4);
  status.Peer.copy={...peer};
  assert.throws(read);
  delete status.Peer.copy;
  status.Self.TailscaleIPs=['127.0.0.1'];
  assert.throws(read);
});
