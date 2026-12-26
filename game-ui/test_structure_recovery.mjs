import test from 'node:test';
import assert from 'node:assert/strict';

globalThis.window = globalThis;
for (const name of ['model','io','recovery']) await import('./structure-' + name + '.js');

const {pack,rebuild,sourceKey,downloadDraft,readDraft} = StructureRecovery;
const original = () => {
  const doc = StructureIO.fromAtoms([0,1,2,3].map(i=>({
    elem:'C',atom:'C'+i,x:i,y:i%2,z:0,bonds:i ? [i-1] : [],
  })));
  const graph = StructureIO.workingCopy(doc,0);
  graph.select(0);
  return {doc,graph};
};
const copy = graph => structuredClone(pack(graph));
const verify = (a,b) => {
  assert.deepEqual(a.atoms,b.atoms);
  assert.deepEqual([...a.atoms.keys()],[...b.atoms.keys()]);
  assert.deepEqual(a.bonds,b.bonds);
  assert.deepEqual([...a.selected],[...b.selected]);
  assert.equal(a.next,b.next);
  assert.equal(a.undo.length,b.undo.length);
  assert.equal(a.redo.length,b.redo.length);
  assert.equal(a.dirty,b.dirty);
};

test('Draft keys bind the file contents, format, model, visibility and initial connections', async()=>{
  const {doc,graph} = original();
  const key = await sourceKey(doc,graph);
  assert.equal(key.length,64);
  assert.equal(key,await sourceKey({...doc,name:'other-file'},graph));
  assert.notEqual(key,await sourceKey({...doc,format:'cif'},graph));
  assert.notEqual(key,await sourceKey(doc,{...graph,model:'2'}));
  assert.notEqual(key,await sourceKey(doc,{...graph,initialBonds:new Map()}));
  assert.notEqual(key,await sourceKey(doc,{...graph,original:new Map()}));
  assert.notEqual(key,await sourceKey(doc,graph,['A']));
  assert.equal(await sourceKey(doc,graph,['A','B']),await sourceKey(doc,graph,['B','A']));
  assert.notEqual(await sourceKey({...doc,text:'original'},graph),await sourceKey({...doc,text:'changed'},graph));
  graph.move(()=>[5,6,7]);
  assert.equal(key,await sourceKey(doc,graph));
});

test('Only completed edits survive. Unfinished drags, source metadata and private UI fields do not', ()=>{
  const {graph} = original();
  const base = original().graph;
  graph.move(()=>[2,3,4]);
  graph.atoms.set(0,{...graph.atoms.get(0),p:[100,100,100]});
  graph.file='private fixture name';
  graph.location='fixture origin';
  const record=copy(graph);
  assert.deepEqual(Object.keys(record).sort(),['cursor','next','originalWasClean','selected','steps','version']);
  assert.doesNotMatch(JSON.stringify(record),/private fixture name|fixture origin|C1|C2|C3/);
  const restored=rebuild(base,record);
  assert.deepEqual(restored.atoms.get(0).p,[2,3,4]);
  assert.deepEqual(base.atoms.get(0).p,[0,0,0]);
});

test('Rebuild reconstructs inverse edits, ordered selections, insertions, deletions and redo', ()=>{
  const {graph} = original();
  graph.select(1,'multiple');
  graph.bond(0);
  graph.select(2,'multiple');
  graph.move(([x,y,z])=>[x+0.123456789,y,z]);
  graph.select(3);
  graph.remove();
  graph.select(2);
  graph.duplicate();
  graph.select(0,'multiple');
  graph.bond(2);
  graph.step(false);
  graph.step(false);
  graph.select(1,'multiple');
  const restored = rebuild(original().graph,copy(graph));
  verify(graph,restored);
  for (const forward of [true,true,false,false,false,false,false,true,true,true,true,true]) {
    graph.step(forward);
    restored.step(forward);
    verify(graph,restored);
  }
  restored.duplicate();
  assert.ok(restored.atoms.has(-2));
});

test('Shared references remain shared across a resize and undo', ()=>{
  const {graph} = original();
  const fragment = {kind:'fixture'};
  const extra = [-1,-2].map((id,i)=>({...graph.atoms.get(i),id,fragment,slot:{position:i}}));
  graph.replace(new Set(),extra,[[-1,-2,1]]);
  graph.next=-3;
  graph.move(([x,y,z])=>[x,y+1,z]);
  graph.step(false);
  const restored=rebuild(original().graph,copy(graph));
  assert.equal(restored.members(restored.fragment).length,2);
  const ref=restored.fragment;
  restored.step(true);
  assert.equal(restored.fragment,ref);
  assert.equal(restored.members(ref).length,2);
});

test('Draft files preserve ordered selections, fragment identity, history, view and scope across browsers', async()=>{
  const {doc,graph} = original();
  const source = await sourceKey(doc,graph);
  const fragment = {kind:'fixture'};
  const extra = [-1,-2].map((id,i)=>({...graph.atoms.get(i),id,fragment,slot:{position:i}}));
  graph.replace(new Set(),extra,[[-1,-2,1]]);
  graph.next=-3;
  graph.move(([x,y,z])=>[x,y+1,z]);
  graph.step(false);
  graph.selected = new Set([-2,-1]);
  const view = {camera:{distance:11,pose:[1,2,3,4]},style:{showScale:false}};
  const file = await downloadDraft(graph,source,'multiple',view);
  assert.equal(file.type,'application/json');
  assert.doesNotMatch(await file.text(),/location|fileName|C2|C3/);
  const result = await readDraft(original().graph,source,file);
  assert.deepEqual(result.view,view);
  assert.equal(result.scope,'multiple');
  verify(graph,result.graph);
  const group = result.graph.fragment;
  for (const direction of [true,false,false,true,true]) {
    graph.step(direction);
    result.graph.step(direction);
    verify(graph,result.graph);
  }
  assert.equal(result.graph.fragment,group);
  assert.equal(result.graph.members(group).length,2);
});

test('Wrong originals, truncated, corrupt, unsupported or oversized files leave the current copy untouched', async()=>{
  const {doc,graph} = original();
  const key = await sourceKey(doc,graph);
  graph.move(()=>[4,5,6]);
  const file = await downloadDraft(graph,key,'atom',null);
  const text = await file.text();
  const before = copy(graph);
  await assert.rejects(readDraft(graph,await sourceKey(doc,graph,['other']),file), {name:'NotFoundError'});
  await assert.rejects(readDraft(graph,key,{size:32*1024*1024+1}), {name:'QuotaExceededError'});
  for (const content of ['',text.slice(0,-1),text.replace('"version":1','"version":9'),text.replace('[4,5,6]','[1,1,1]')]) {
    await assert.rejects(readDraft(graph,key,new Blob([content])));
  }
  assert.deepEqual(copy(graph),before);
});

test('Even a matching file checksum cannot bypass selection, field and reference checks', async()=>{
  const {doc,graph} = original();
  const key = await sourceKey(doc,graph);
  graph.move(()=>[4,5,6]);
  const text = await (await downloadDraft(graph,key,'atom',null)).text();
  for (const corrupt of [
    p=>p.history.selected.push(0),
    p=>p.history.steps[0].atoms[0][1].fragment=5,
    p=>p.history.steps[0].atoms[0][1].fileName='unsolicited',
    p=>p.view=JSON.parse('{"__proto__":{"bad":true}}'),
    p=>p.history.steps[0].after=[17],
    p=>p.history.steps[0].atoms.push([7,null]),
    p=>p.history.steps[0].atoms.push([2,null]), // Missing removals for existing connections.
    p=>p.history.steps[0].bonds.push(['1:NaN',null]),
    p=>p.history.steps[0].atoms[0][1].ordinal={valueOf:1},
    p=>p.history.steps[0].atoms[0][1].slot={position:'unexpected'},
  ]) {
    const envelope=JSON.parse(text);
    corrupt(envelope.payload);
    const digest=await crypto.subtle.digest('SHA-256',new TextEncoder().encode(JSON.stringify(envelope.payload)));
    envelope.sha256=Buffer.from(digest).toString('hex');
    await assert.rejects(readDraft(graph,key,new Blob([JSON.stringify(envelope)])));
    assert.deepEqual(graph.atoms.get(0).p,[4,5,6]);
  }
});

test('A deleted item cannot retain a connection even in a later redo step', ()=>{
  const {graph} = original();
  graph.move(()=>[3,4,5]);
  graph.select(2);
  graph.remove();
  graph.step(false);
  const history = copy(graph);
  assert.ok(history.steps[1].bonds.length);
  verify(graph,rebuild(graph,history));
  history.steps[1].bonds.pop();
  assert.throws(()=>rebuild(graph,history), {name:'DataError'});
  assert.equal(graph.redo.length,1);
  assert.ok(graph.atoms.has(2));
});

test('A recovery record cannot impersonate a save at a different destination', ()=>{
  const {graph} = original();
  graph.move(()=>[4,4,4]);
  graph.markSaved();
  graph.step(false);
  assert.equal(graph.dirty,true);
  const restored=rebuild(original().graph,copy(graph));
  assert.equal(restored.dirty,true);
  restored.step(true);
  assert.equal(restored.dirty,true);
  restored.markSaved();
  assert.equal(restored.dirty,false);
});

test('Incomplete, corrupt or future-format drafts leave the open copy and history untouched', ()=>{
  const {graph} = original();
  graph.move(()=>[4,4,4]);
  graph.move(()=>[9,9,9]);
  const before = copy(graph);
  for (const invalid of [
    v=>v.version=9, v=>v.cursor=3, v=>v.next=0, v=>v.selected.add(57), v=>v.steps[1].before.add(-2),
    v=>v.steps[1].after.add(55), v=>v.steps[0].atoms[0][1].p[0]=Infinity,
    v=>v.steps[0].atoms[0][1].id=9, v=>v.steps[1].atoms.push(v.steps[1].atoms[0]),
    v=>v.steps[0].bonds.push(['1:8',1]), v=>v.steps[1].bonds.push(['2:2',1]),
    v=>v.steps[0].atoms[0]=[818,null],
  ]) {
    const broken=copy(graph);
    invalid(broken);
    assert.throws(()=>rebuild(graph,broken));
    assert.deepEqual(copy(graph),before);
    assert.deepEqual(graph.atoms.get(0).p,[9,9,9]);
  }
});

test('A history jump is reversible, restores selection and preserves the saved step',()=>{
  const {graph}=original();
  graph.move(()=>[1,2,3]);
  graph.markSaved();
  graph.select(1,'multiple');
  graph.duplicate();
  const added=[...graph.selected];
  graph.remove();
  assert.equal(graph.checkpoint(0).label,'Original');
  assert.deepEqual(graph.checkpoint(1),{label:'Position',count:1,saved:true,current:false});
  assert.equal(graph.checkpoint(2).label,'Added');
  assert.equal(graph.checkpoint(3).label,'Deleted');
  const full=copy(graph);
  for(const index of [NaN,-1,4,.1,'0',Infinity]) {
    assert.equal(graph.checkpoint(index),null);
    assert.throws(()=>graph.seek(index),RangeError);
  }
  assert.deepEqual(copy(graph),full);
  graph.seek(1);
  assert.equal(graph.dirty,false);
  assert.equal(graph.checkpoint(1).current,true);
  assert.deepEqual([...graph.selected],[0,1]);
  graph.seek(2);
  assert.deepEqual([...graph.selected],added);
  graph.seek(0);
  assert.equal(graph.dirty,true);
  assert.deepEqual([...graph.selected],[0]);
  graph.seek(3);
  assert.deepEqual(copy(graph),full);
  graph.seek(1);
  graph.move(()=>[4,5,6]);
  assert.equal(graph.redo.length,0);
  assert.equal(graph.undo.length,2);
  assert.equal(graph.checkpoint(1).saved,true);
  assert.equal(graph.checkpoint(2).label,'Position');
  assert.equal(graph.checkpoint(3),null);
});

test('Long mixed editing histories round trip at multiple checkpoints', ()=>{
  const {graph}=original();
  let n=13;
  const next=()=>{ n=(Math.imul(n,1664525)+1013904223)>>>0; return n; };
  for (let i=0;i<1300;i++) {
    const ids=[...graph.atoms.keys()];
    graph.select(ids[next()%ids.length]);
    switch (next()%11) {
      case 0: graph.step(false); break;
      case 1: graph.step(true); break;
      case 2: if(ids.length>1)graph.remove(); break;
      case 3: graph.duplicate(); break;
      default: graph.move(([x,y,z])=>[x+(next()%11-5)/7.1,y-.1,z+1]); break;
    }
    if(i%80===43)verify(graph,rebuild(original().graph,copy(graph)));
  }
  const restored=rebuild(original().graph,copy(graph));
  verify(graph,restored);
  const total=graph.undo.length+graph.redo.length;
  assert.ok(total>250);
  for(const i of [0,1,Math.floor(total*.75),total,250,119,total]){
    restored.seek(i);
    while (graph.undo.length!==i) graph.step(graph.undo.length<i);
    verify(graph,restored);
    assert.equal(restored.checkpoint(i).current,true);
  }
  while(restored.undo.length)restored.step(false);
  assert.deepEqual(restored.atoms,original().graph.atoms);
});
