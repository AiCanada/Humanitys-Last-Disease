import test from 'node:test';
import assert from 'node:assert/strict';
import {identity,relay} from '../shared.mjs';

test('pin a single same-owner Android peer',()=>{
  const peer={ID:'mobile',OS:'android',UserID:1,TailscaleIPs:['100.64.0.2']};
  const status={BackendState:'Running',Self:{UserID:1,TailscaleIPs:['100.64.0.1']},Peer:{peer}};
  assert.equal(identity(status,'100.64.0.2').id,'mobile');
  assert.throws(()=>identity(status,'100.64.0.3'));
  peer.UserID=2;
  assert.throws(()=>identity(status,'100.64.0.2'));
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
  const route=(req,res,send)=>{count++;send(200);};
  const server=relay({host,phone:host,call,authorized:()=>allowed,route});
  await new Promise(resolve=>server.listen(0,host,resolve));
  t.after(()=>server.close());
  const url='http://'+host+':'+server.address().port;
  const origin='http://'+host+':4177';
  const send=async(path,post=false,headers={})=>{
    const {request}=await import('node:http');
    return new Promise((resolve,reject)=>{
      const r=request(url+path,{method:post?'POST':'GET',headers:{Host:host+':4177',
        'X-Cell':'1',Origin:origin,'Content-Length':0,...headers}},res=>{
        let body='';
        res.on('data',chunk=>body+=chunk);
        res.on('end',()=>resolve({status:res.statusCode,body}));
      });
      r.on('error',reject);r.end();
    });
  };
  const nav='/shared-navigation';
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
});
