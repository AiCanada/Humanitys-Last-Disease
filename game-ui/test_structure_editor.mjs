import test from 'node:test';
import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {mkdtempSync, readFileSync, rmSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {gunzipSync} from 'node:zlib';

globalThis.window = globalThis;
for (const name of ['model','templates','io']) await import('./structure-' + name + '.js');
const {Graph, edge, measure, vector, inspect} = StructureModel;
const {read, write, workingCopy} = StructureIO;
const {preview} = StructureTemplates;
const near = (x,y,tolerance = 1e-7) => assert.ok(Math.abs(x-y) <= tolerance, x + ' differs from ' + y);
const site = (id,p,props={}) => ({id,p,chain:'A',seq:1,name:'C'+id,comp:'LIG',element:'C',...props});
const basic = () => new Graph([site(0,[0,0,0]),site(1,[1.5,0,0]),site(2,[1.5,1.5,0]),site(3,[1.5,1.5,1.5])],
  new Map([['0:1',1],['1:2',1],['2:3',1]]));

test('Ordered selection, distances, signed angles and invalid geometry', () => {
  const g = basic();
  for (let i=0;i<4;i++) {
    g.select(i,'multiple');
    assert.equal(measure(g.selection),[null,1.5,90,90][i]);
  }
  const reflected = g.selection.map(a => ({p:[a.p[0],a.p[1],-a.p[2]]}));
  assert.equal(measure(reflected),-90);
  assert.equal(measure([g.selection[0],g.selection[0],g.selection[2]]),null);
  assert.equal(measure([g.selection[0],g.selection[1],g.selection[0],g.selection[3]]),null);
  assert.throws(()=>vector.unit([0,0,0]),/nonzero/);
  const pivot = vector.center(g.selection);
  g.move(p=>vector.rotate(p,pivot,[1,3,5],51));
  near(vector.distance(vector.center(g.selection),pivot),0);
  near(measure(g.selection),90);
  g.step(false);
  assert.deepEqual(g.atoms,g.original);
  assert.throws(()=>g.move(()=>[NaN,0,1]),/finite/);
  assert.equal(g.dirty,false);
  assert.throws(()=>g.remove(),/one atom/);
  assert.equal(g.bonds.size,3);
});

test('Residue, chain, segment and additive selection respect gaps and insertion codes', () => {
  const g = new Graph([1,1,1,2,3,5,6,6].map((seq,id)=>site(id,[seq,0,id],{
    seq,ss:seq===3?'s':'h',ins:id===2?'B':'',chain:id===7?'B':'A',
  })));
  g.select(0,'residue');
  assert.deepEqual([...g.selected],[0,1]);
  g.select(0,'segment');
  assert.deepEqual([...g.selected],[0,1,2,3]);
  g.select(4,'segment',true);
  assert.equal(g.selected.size,5);
  g.select(0,'segment',true);
  assert.deepEqual([...g.selected],[4]);
  g.select(5,'segment');
  assert.deepEqual([...g.selected],[5,6]);
  g.select(0,'chain');
  assert.equal(g.selected.size,7);
});

test('Undo, redo, branching and save markers keep graph, links and selections together', () => {
  const g = basic();
  g.select(1);
  g.move(p=>vector.add(p,[5,0,0]));
  assert.ok(inspect(g).warnings.some(w=>w.kind==='Unusual bond length'));
  g.markSaved();
  assert.equal(g.dirty,false);
  g.remove();
  assert.equal(g.bonds.size,1);
  assert.equal(inspect(g).warnings.find(w=>w.kind==='Connection removed').count,2);
  assert.equal(g.selected.size,0);
  g.step(false);
  assert.equal(g.bonds.size,3);
  assert.equal(g.dirty,false);
  assert.deepEqual([...g.atoms.keys()],[0,1,2,3]);
  assert.deepEqual([...g.selected],[1]);
  g.step(true);
  g.step(false);
  g.change({name:'ZN',element:'ZN'});
  assert.equal(g.redo.length,0);
  assert.equal(g.dirty,true);
  assert.ok(inspect(g).warnings.some(w=>w.kind.includes('unavailable')));
  assert.throws(()=>g.change({element:'XX'}),/element/);
  g.reset();
  assert.equal(g.undo.length,0);
  assert.deepEqual(g.bonds,g.initialBonds);
  assert.deepEqual(g.atoms.get(1).p,[1.5,0,0]);
});

test('Geometry feedback distinguishes an overlap, alternate sites and a disconnected atom', () => {
  const g = new Graph([site(0,[0,0,0],{alt:'A'}),site(1,[0,0,0],{alt:'B'}),site(2,[.01,0,0])]);
  g.select(0);
  const info = inspect(g);
  assert.equal(info.warnings.find(w=>w.kind==='Possible overlap').count,1);
  assert.ok(info.warnings.some(w=>w.kind==='No connected atoms'));
  g.select(2,'atom',true);
  g.bond(3);
  assert.ok(inspect(g).warnings.some(w=>w.kind==='Unusual bond length'));
  g.bond(0);
  assert.equal(g.bonds.get('0:2'),0);
  assert.deepEqual(g.atoms.get(2).p,[.01,0,0]);
});

for (const [kind,length,n] of [['helix',12,1],['coil',6,1],['strand',6,1],['sheet',6,3]]) {
  test(kind + ' preview is nonmutating and produces complete, connected and resizable residues', () => {
    const g = basic();
    const shape = preview(g,{kind,offset:[0,0,30]});
    assert.equal(g.undo.length,0);
    assert.equal(g.next,-1);
    assert.equal(shape.atoms.length,length*n*5);
    assert.equal(shape.bonds.length,length*n*5-n);
    assert.deepEqual(shape.atoms.slice(0,5).map(a=>a.name),['N','CA','C','O','CB']);
    assert.equal(new Set(shape.atoms.map(a=>a.chain)).size,n);
    shape.apply();
    assert.equal(g.undo.length,1);
    assert.deepEqual(inspect(g).warnings,[]);
    assert.ok(g.selection.every(a=>a.comp==='ALA' && a.p.every(Number.isFinite)));
    g.move(p=>vector.rotate(p,[0,0,30],[1,2,3],40));
    const original = g.selection;
    const resize = preview(g,{kind,length:17},true);
    resize.apply();
    assert.equal(g.undo.length,3);
    assert.equal(g.selection.length,17*n*5);
    near(vector.distance(g.selection[1].p,original[1].p),0);
    g.step(false);
    assert.deepEqual(g.selection,original);
    g.duplicate();
    assert.notEqual(g.selection[0].chain,original[0].chain);
    g.remove();
    assert.equal(g.atoms.size,length*n*5+4);
  });
}

test('Resize keeps edited sites and bonds and protects links that would lose an endpoint', () => {
  const g = basic();
  const shape = preview(g,{kind:'coil',length:3,offset:[0,0,20]});
  shape.apply();
  const [n,ca,c,o] = g.selection, last = g.selection.at(-1);
  g.select(c.id);
  g.select(o.id,'multiple');
  g.bond(1);
  g.select(ca.id);
  g.select(n.id,'multiple');
  g.bond(0);
  g.select(0);
  g.select(last.id,'multiple');
  g.bond(2);
  g.select(last.id);
  g.move(()=>[4,5,6]);
  g.change({name:'CX'});
  const previous = [...g.atoms.keys()], count = g.undo.length;
  assert.throws(()=>preview(g,{kind:'coil',length:2},true),/external bond/);
  const resize = preview(g,{kind:'coil',length:5},true);
  assert.equal(g.undo.length,count);
  resize.apply();
  assert.equal(g.undo.length,count+1);
  assert.equal(g.fragment.length,5);
  assert.equal(g.atoms.get(last.id).name,'CX');
  assert.deepEqual(g.atoms.get(last.id).p,[4,5,6]);
  assert.equal(g.bonds.get(edge(c.id,o.id)),1);
  assert.equal(g.bonds.get(edge(n.id,ca.id)),0);
  assert.equal(g.bonds.get(edge(last.id,0)),2);
  g.step(false);
  assert.deepEqual([...g.atoms.keys()],previous);
  assert.equal(g.fragment.length,3);
  g.step(true);
  assert.equal(g.fragment.length,5);
  g.select(n.id);
  g.remove();
  g.step(false);
  assert.deepEqual([...g.atoms.keys()].slice(0,previous.length),previous);
});

test('All 20 standard residue templates have the expected heavy atoms and connected side chains', () => {
  const sequence = 'ARNDCQEGHILKMFPSTWYV';
  const sizes = [5,11,8,8,6,9,9,4,10,8,8,9,8,11,7,6,7,14,12,7];
  const g = basic(), shape = preview(g,{kind:'coil',length:20,sequence,offset:[100,0,0]});
  const connected = new Set(shape.bonds.flatMap(([a,b])=>[a,b]));
  for (const [index,code] of [...sequence].entries()) {
    const row = shape.atoms.filter(a=>a.seq===index+1);
    assert.equal(row.length,sizes[index],code);
    assert.ok(row.every(a=>connected.has(a.id) && a.p.every(Number.isFinite)));
  }
  for (const args of [{length:0},{length:2.5},{kind:'sheet',strands:1},{length:1e9},{sequence:'X'},{length:2,sequence:'AAE'}]) {
    assert.throws(()=>preview(g,args));
  }
  const a = preview(g,{kind:'coil',curvature:15}), b = preview(g,{kind:'coil',curvature:65});
  assert.notDeepEqual(a.atoms[1].p,b.atoms[1].p);
  for (const parallel of [true,false]) {
    const sheet = preview(g,{kind:'sheet',parallel,length:7,strands:5});
    const span = chain => {
      const row = sheet.atoms.filter(a=>a.chain===chain && a.name==='CA');
      return vector.sub(row.at(-1).p,row[0].p);
    };
    assert.equal(vector.dot(span('B'),span('C'))>0,parallel);
  }
});

test('Attachment respects each terminus and is restored by one undo', () => {
  for (const end of ['N','C']) {
    const g = basic();
    preview(g,{kind:'strand',length:3,offset:[0,0,30]}).apply();
    const terminal = g.selection.find(a=>a.seq===(end==='C'?3:1) && a.name===end);
    g.select(terminal.id);
    const link = preview(g,{kind:'coil',length:4,end});
    const bond = link.bonds.find(([i])=>i===terminal.id);
    const start = link.atoms.find(a=>a.id===bond[1]);
    assert.equal(start.seq, end==='C'?4:0);
    assert.equal(start.chain,terminal.chain);
    near(vector.distance(terminal.p,start.p),1.329,0.001);
    link.apply();
    assert.equal(g.selected.size,20);
    assert.ok(g.bonds.has(edge(terminal.id,start.id)));
    preview(g,{kind:'coil',length:6,end},true).apply();
    assert.equal(g.selected.size,30);
    assert.ok(g.bonds.has(edge(terminal.id,start.id)));
    assert.deepEqual(g.atoms.get(start.id).p,start.p);
    g.step(false);
    assert.equal(g.selected.size,20);
    g.step(false);
    assert.deepEqual(g.selection,[terminal]);
    assert.throws(()=>preview(g,{end:end==='C'?'N':'C'}),/chain end/);
  }
});

const cif = [
  'data_original','#',"_entry.id 'Keep this # title'",'_struct.title',';Multiline','loop_','_atom_site.id',';','#',
  'loop_',...('group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id '+
    'label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv pdbx_formal_charge '+
    'auth_seq_id auth_asym_id pdbx_PDB_model_num extra').split(' ').map(s=>'_atom_site.'+s),
  'ATOM 11 C CA . ALA A 1 1 ? 0.000 1 2 1 40 ? 13 T 1 keep',
  'ATOM 12 N N . ALA B 2 2 ? 1 2 3 1 42 1 22 U 1 keep',
  'ATOM 13 C CA A ALA B 2 2 ? 1 3 4 .60 43 ? 22 U 1 keep',
  'ATOM 14 C CA B ALA B 2 2 ? 1 3 4 .40 43 ? 22 U 1 keep',
  'ATOM 15 C CA . ALA A 1 1 ? 5.00 1 2 1 40 ? 13 T 2 keep',
  'ATOM 16 N N . ALA B 2 2 ? 6 2 3 1 42 1 22 U 2 keep',
  'ATOM 17 C CA A ALA B 2 2 ? 6 3 4 .60 43 ? 22 U 2 keep',
  'ATOM 18 C CA B ALA B 2 2 ? 6 3 4 .40 43 ? 22 U 2 keep',
  '#','loop_','_atom_site_anisotrop.id','_atom_site_anisotrop.U[1][1]','13 0.25','14 0.31','#',
  'loop_',...('id conn_type_id ptnr1_label_asym_id ptnr1_label_seq_id ptnr1_label_atom_id '+
    'ptnr2_label_asym_id ptnr2_label_seq_id ptnr2_label_atom_id pdbx_ptnr2_label_alt_id pdbx_value_order details')
    .split(' ').map(k=>'_struct_conn.'+k),'link1 covale B 2 N B 2 CA A sing retained','#','_custom.memo "Keep me"','#','',
].join('\n');

test('mmCIF round trip keeps other models, annotations, altloc, charge and unedited bonds', () => {
  const doc = read(cif,'cif'), g = workingCopy(doc,0,[],['B']);
  assert.deepEqual([...g.atoms.keys()],[1,2,3]);
  assert.equal(g.bonds.get('1:2'),1);
  g.select(1);
  g.move(()=>[17.123456789,2,3]);
  g.select(2,'multiple');
  g.bond(0);
  const text = write(doc,g,'cif');
  for (const s of ["'Keep this # title'",';Multiline\nloop_\n_atom_site.id\n;', '_custom.memo "Keep me"',
    '14 0.31', 'link1 covale B 2 N B 2 CA A sing retained']) assert.ok(text.includes(s),s);
  const after = read(text,'cif');
  assert.deepEqual(after.atoms[1].p,[17.123456789,2,3]);
  assert.equal(after.atoms[1].charge,'1');
  assert.deepEqual(after.atoms.slice(2),doc.atoms.slice(2));
  assert.equal(workingCopy(after,0).bonds.get('1:2'),0);
  assert.equal(workingCopy(after,1).bonds.get('5:6'),1);
  assert.equal(doc.text,cif);
  assert.equal(g.dirty,true);
});

test('Splitting a shared connection retains its annotations and skips nonbonded contacts', () => {
  const source = cif.replace('link1 covale B 2 N B 2 CA A sing retained',[
    'link1 disulf B 2 N B 2 CA A sing retained',
    'edit1 hydrog B 2 N B 2 CA A . hydrogen',
  ].join('\n'));
  const doc=read(source,'cif'), g=workingCopy(doc,0,[],['B']);
  g.select(1);
  g.select(2,'multiple');
  g.bond(3);
  const after=read(write(doc,g,'cif'),'cif');
  assert.equal(workingCopy(after,0).bonds.get('1:2'),3);
  assert.equal(workingCopy(after,1).bonds.get('5:6'),1);
  const table=after.source.get('_struct_conn');
  const rows=table.rows.map(row=>['conn_type_id','details','pdbx_value_order','pdbx_ptnr1_PDB_model_num']
    .map(key=>table.get(row,key)));
  assert.deepEqual(rows,[['disulf','retained','trip','1'],['disulf','retained','sing','2'],['hydrog','hydrogen','','']]);
  assert.equal(new Set(table.rows.map(row=>table.get(row,'id'))).size,3);
  g.bond(0);
  const unlinked=write(doc,g,'cif');
  assert.ok(unlinked.includes('hydrog B 2 N B 2 CA A . hydrogen'));
  assert.equal(read(unlinked,'cif').source.get('_struct_conn').rows.length,2);
});

test('Ambiguous partners and symmetry mates stay in metadata without generating spurious bonds', () => {
  const ambiguous=cif.replace('CA B ALA B 2 2 ? 1','CA A ALA B 2 2 ? 1');
  const symmetry=cif.replace('_struct_conn.details','_struct_conn.ptnr2_symmetry\n_struct_conn.details')
    .replace('A sing retained','A sing 2_555 retained');
  for (const text of [ambiguous,symmetry]) {
    const doc=read(text,'cif'),g=workingCopy(doc,0);
    assert.equal(g.bonds.size,0);
    assert.ok(write(doc,g,'cif').includes('retained'));
  }
});

test('Edits and new atoms in the active model survive model-specific serialization', () => {
  const doc=read(cif,'cif'), g=workingCopy(doc,0);
  g.select(2);
  g.remove();
  g.select(1);
  g.change({chain:'Long',name:"N'",seq:86,element:'O',comp:'GLY'});
  g.insert({chain:'Long',seq:86,element:'C',name:'CA',comp:'GLY',p:[3,3,3]});
  g.select(1,'multiple');
  g.bond(2);
  assert.throws(()=>write(doc,g,'pdb'),/mmCIF/);
  const text=write(doc,g,'cif'), after=read(text,'cif');
  assert.ok(!text.includes('13 0.25') && text.includes('14 0.31'));
  assert.equal(after.atoms[1].name,"N'");
  assert.equal(after.atoms[1].element,'O');
  assert.equal(after.atoms[1].seq,86);
  assert.equal(after.atoms.at(-1).model,'1');
  assert.equal(after.atoms.at(-1).site,'19');
  assert.equal(workingCopy(after,0).bonds.get('1:7'),2);
  assert.deepEqual(StructureIO.display(after).coordinate_models,[['1',[0,2,7,7]],['2',[3,6]]]);
});

const pdbFrame = [
  'MODEL        1',
  'ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 22.00           N1+',
  'ANISOU    1  N   ALA A   1      100    200    300      0      0      0       N1+',
  'ATOM      2  CA  ALA A   1       1.450   0.000   0.000  1.00 23.00           C  ',
  'ATOM      3  C   ALA A   1       2.050   1.400   0.000  1.00 24.00           C  ',
  'ENDMDL',
].join('\r\n');
const pdb = ['HEADER    SOURCE', 'TITLE     TEST',pdbFrame,pdbFrame.replace('MODEL        1','MODEL        2'),
  'CONECT    1    2','CONECT    2    3    3','END',''].join('\r\n');

test('PDB repeated serials, global links, ANISOU and explicit removals survive a round trip', () => {
  const doc = read(pdb,'pdb'), g = workingCopy(doc,1);
  g.select(3);
  g.change({name:'NC'});
  g.move(()=>[1.123,9.124,2.79]);
  g.select(4,'multiple');
  g.bond(0);
  g.select(4);
  g.select(5,'multiple');
  g.bond(3);
  const text=write(doc,g,'pdb'), after=read(text,'pdb');
  assert.ok(text.includes('ANISOU    1  NC  ALA A   1'));
  assert.ok(text.startsWith('HEADER    SOURCE\r\nTITLE     TEST'));
  assert.ok(text.includes('HEADER    SOURCE\r\nTITLE     TEST'));
  assert.ok(text.includes('CONECT    2    3    3    3'));
  assert.equal(workingCopy(after,1).bonds.get('3:4'),0);
  assert.equal(workingCopy(after,1).bonds.get('4:5'),3);
  assert.deepEqual(after.atoms.slice(0,3),doc.atoms.slice(0,3));
  assert.deepEqual(after.atoms[3].p,[1.123,9.124,2.79]);
  assert.equal(after.atoms[3].charge,'+1');
  assert.equal(workingCopy(after,0).bonds.get('1:2'),2);
  assert.equal(workingCopy(after,0).bonds.get('0:1'),1);
  g.select(3);
  g.remove();
  assert.equal(write(doc,g,'pdb').match(/ANISOU/g).length,1);
  g.select(5);
  g.move(()=>[1e4,0,0]);
  assert.throws(()=>write(doc,g,'pdb'),/mmCIF/);
});

test('Replacing all source sites of a model retains its frame number and sibling rows', () => {
  const doc=read(cif,'cif'), graph=workingCopy(doc,0);
  for (const name of ['O1','O2'])
    graph.insert({name,element:'O',chain:'X',seq:3,comp:'LIG',p:[1,2,name==='O1'?3:4]});
  graph.remove(new Set(graph.original.keys()));
  graph.select(-1);
  graph.select(-2,'multiple');
  graph.bond(2);
  const after=read(write(doc,graph,'cif'),'cif');
  assert.deepEqual(after.models,doc.models);
  assert.deepEqual(after.atoms.slice(0,2).map(a=>a.name),['O1','O2']);
  assert.equal(workingCopy(after,0).bonds.get('0:1'),2);
  assert.deepEqual(after.atoms.slice(2).map(({id,...a})=>a),doc.atoms.slice(4).map(({id,...a})=>a));
});

test('Mixed histories round-trip both models through all four input/output format pairs', () => {
  // A fixed seed makes each failure reproducible. Compare by unique atom
  // names, since adding and deleting rows can change renderer indices.
  let seed = 21339;
  const pick = n => (seed = (Math.imul(seed,1664525)+1013904223) >>> 0) % n;
  const snapshot = graph => {
    const atoms = [...graph.atoms.values()].map(a=>[a.name,a.element,a.chain,a.seq,a.comp,...a.p]).sort();
    const bonds = [...graph.bonds].filter(([,n])=>n).map(([key,n])=>
      [...StructureModel.ends(key).map(id=>graph.atoms.get(id).name).sort(),n]).sort();
    return {atoms,bonds};
  };
  const original = read(pdb,'pdb');
  const converted = read(write(original,workingCopy(original,0),'cif'),'cif');
  for (const doc of [original,converted]) for (let run=0; run<80; run++) {
    const frame = run%2, graph = workingCopy(doc,frame);
    for (let step=0; step<32; step++) {
      const ids = [...graph.atoms.keys()], a = ids[pick(ids.length)];
      graph.select(a);
      const op = pick(10);
      if (op === 0 || ids.length < 3) {
        graph.insert({name:'N'+step,element:'N',chain:'B',seq:step,comp:'LIG',p:[1+pick(33),1,3]});
      } else if (op === 1) graph.remove();
      else if (op === 2) graph.change({seq:pick(12),chain:pick(2)?'A':'B'});
      else if (op === 3 || op === 4) graph.step(op === 4);
      else if (op === 5) graph.move(()=>[pick(4400)/1000,pick(10000)/500,pick(3300)/1000]);
      else {
        const others = ids.filter(id=>id!==a), b = others[pick(others.length)];
        graph.select(b,'multiple');
        graph.bond(op === 6 && graph.bonds.get(edge(a,b)) ? 0 : 1+pick(3));
      }
    }
    for (const format of ['pdb','cif']) {
      const reopened = read(write(doc,graph,format),format);
      assert.deepEqual(snapshot(workingCopy(reopened,frame)),snapshot(graph),doc.format+' to '+format+' run '+run);
      assert.deepEqual(snapshot(workingCopy(reopened,1-frame)),snapshot(workingCopy(doc,1-frame)));
    }
  }
});

test('A near contact created by moving an atom is not converted to an inferred bond', () => {
  const doc = read(pdb,'pdb'), g = workingCopy(doc,0);
  g.select(0);
  g.move(()=>[2.05,1.4,1.15]);
  assert.ok(!g.bonds.has('0:2'));
  for (const format of ['cif','pdb']) {
    const after = read(write(doc,g,format),format);
    assert.equal(workingCopy(after,0).bonds.get('0:2'),0);
    assert.ok(!workingCopy(after,1).bonds.has('3:5'));
  }
  const converted = write(doc,g,'cif');
  assert.ok(converted.includes('_atom_site_anisotrop.U[1][1]'));
  assert.ok(converted.includes('1 0.01 0.02 0.03 0 0 0'));
});

test('Projection keeps hidden labels, matched alternates, marks and the input document separate', () => {
  const doc = read(cif,'cif');
  const marks = [{index:0,serial:2,atom:'CA',x:1,y:3,z:4,ss:'h',bonds:[]}];
  const g = workingCopy(doc,0,[...marks,{...marks[0],serial:3,index:1,ss:'c'}],['B'],marks);
  assert.deepEqual([...g.highlighted],[2]);
  assert.equal(g.atoms.get(2).ss,'h');
  assert.equal(g.atoms.get(3).ss,'c');
  assert.equal(doc.atoms[2].ss,undefined);
  g.select(1);
  g.duplicate();
  assert.equal(g.selection[0].chain,'C');
  assert.deepEqual(read(write(doc,g,'cif'),'cif').atoms[0],doc.atoms[0]);
});

test('A Results document can supply display assignments for co-located alternate sites', () => {
  const doc = read(cif,'cif');
  const left = {index:0,serial:2,atom:'CA',x:1,y:3,z:4,bonds:[]};
  const right = {...left,serial:3,index:1};
  const first = {code:'H',ss:'h',color:0x663399}, second = {code:'C',ss:'c',color:0x667788};
  const source = new WeakMap([[left,first],[right,second]]);
  const g = workingCopy(doc,0,[right,left],['B'],[],source);
  assert.equal(g.assignments.get(2),first);
  assert.equal(g.assignments.get(3),second);
  assert.equal(g.atoms.get(2).ss,'h');
  assert.equal(g.atoms.get(3).ss,'c');
  assert.equal(workingCopy(doc,0,[left,right]).assignments.size,0);
  assert.equal(doc.atoms[2].ss,undefined);
});

test('The bundled project example retains original rows and supports editable template bonds', () => {
  const source = gunzipSync(readFileSync(new URL('../website/assets/structures/cam_resolved.cif.gz', import.meta.url))).toString();
  const doc = read(source,'cif'), g = workingCopy(doc,0);
  const template = preview(g,{kind:'sheet',sequence:'GASGAS',offset:[100,0,0]});
  template.apply();
  const after = read(write(doc,g,'cif'),'cif');
  assert.deepEqual(after.atoms.slice(0,doc.atoms.length),doc.atoms);
  assert.equal(after.atoms.length,doc.atoms.length+template.atoms.length);
  assert.equal(after.overrides.size,template.bonds.length);
  assert.equal(g.undo.length,1);
});

test('Gemmi reads the editor PDB rounding and the mmCIF connection table', () => {
  const pdbDoc = read(pdb,'pdb'), pdbGraph = workingCopy(pdbDoc,1);
  pdbGraph.select(3);
  pdbGraph.change({name:'NC'});
  pdbGraph.move(()=>[1.123456789,9.1246,2.7904]);
  pdbGraph.select(4,'multiple');
  pdbGraph.bond(0);
  const pdbText = write(pdbDoc,pdbGraph,'pdb');
  assert.match(pdbText,/1\.123/);
  assert.equal(pdbText.includes('1.123456789'),false);
  const cifDoc = read(cif,'cif'), cifGraph = workingCopy(cifDoc,0,[],['B']);
  cifGraph.select(1);
  cifGraph.move(()=>[17.123456789,2,3]);
  const cifText = write(cifDoc,cifGraph,'cif');
  assert.equal(cifText.includes('17.123456789'),true);
  const folder = mkdtempSync(join(tmpdir(),'human-editor-bytes-'));
  const pdbPath = join(folder,'edited.pdb'), cifPath = join(folder,'edited.cif');
  writeFileSync(pdbPath,pdbText);
  writeFileSync(cifPath,cifText);
  const toWsl = path => JSON.stringify(path.replace(/\\/g,'/').replace(/^([A-Za-z]):/,'/mnt/$1').toLowerCase());
  const repoWsl = JSON.stringify(fileURLToPath(new URL('..', import.meta.url))
    .replace(/[\\/]+$/, '')
    .replace(/\\/g, '/')
    .replace(/^([A-Za-z]):/, (_, drive) => '/mnt/' + drive.toLowerCase()));
  try {
    const check = spawnSync('wsl',['-e','bash','-lc',
      'cd ' + repoWsl + ' && .venv/bin/python -B game-ui/check_editor_bytes.py '
      +toWsl(pdbPath)+' '+toWsl(cifPath)],{encoding:'utf8'});
    assert.equal(check.status,0,(check.stdout||'')+(check.stderr||''));
    assert.match(check.stdout,/PDB rounded/);
    assert.match(check.stdout,/mmCIF kept/);
    console.log(check.stdout.trim());
  } finally {
    rmSync(folder,{recursive:true,force:true});
  }
});
