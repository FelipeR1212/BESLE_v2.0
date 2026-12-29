'use strict';
// Test the numeric module against a staged server fixture without a UI or a browser.
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const engine=require('./engine.js');
const [root, reader, output]=process.argv.slice(2);
function list(dir) {
  const files=[];
  for(const name of fs.readdirSync(dir,{withFileTypes:true})) {
    const file=path.join(dir,name.name);
    if (name.isDirectory()) files.push(...list(file));
    else if(name.isFile()) files.push({
      name:name.name,
      webkitRelativePath:path.relative(path.dirname(root),file).split(path.sep).join('/'),
      size:fs.statSync(file).size,
      arrayBuffer:async()=>fs.promises.readFile(file)
    });
    else throw new Error('Unexpected rehearsal entry');
  }
  return files;
}

async function run() {
  const html=fs.readFileSync(reader,'utf8');
  const payload=html.match(/<script type="application\/json" id="reference">([^<]+)<\/script>/);
  assert(payload && html.includes(fs.readFileSync(path.join(__dirname,'engine.js'),'utf8').trim()));
  const api=engine(JSON.parse(payload[1]));
  const files=list(root);
  const {paths}=await api.manifests(files);
  const without=key=>files.filter(f=>!f.webkitRelativePath.endsWith('/'+key));
  const edit=(name,change)=>files.map(f=>f.name===name?{
    ...f, arrayBuffer:async()=>change(Buffer.from(await f.arrayBuffer()))
  }:f);
  assert.throws(()=>api.manifests(without('Evidencias/validation.json')),/carpeta completa/);
  await assert.rejects(api.manifests(edit('despues.csv',b=>Buffer.concat([b,Buffer.from('x')]))),/proyectos/);
  await assert.rejects(api.manifests(edit('estado.json',b=>{
    const data=JSON.parse(b.toString().replace(/^\uFEFF/,''));
    data.desktop_verified=true;
    return Buffer.from(JSON.stringify(data));
  })),/sistema operativo/);
  const last=paths.normal[199].key;
  await assert.rejects(api.manifests(files.filter(f=>!f.webkitRelativePath.toLowerCase().endsWith('/'+last))),/inventario/);
  await assert.rejects(api.review(edit('Results.vtk',b=>{b[0]^=1; return b;}),()=>{}),/cambió/);
  const control=files.find(f=>f.webkitRelativePath.toLowerCase().endsWith('/'+paths.P2A.key));
  const vtk=await control.arrayBuffer();
  assert.throws(()=>api.parseVTK(vtk.subarray(0,1300),'Results.vtk',576),/estructura/);
  assert.throws(()=>api.parseVTK(vtk,'Results_1.vtk',576),/estructura/);
  console.log('Seven negative checks passed');
  let progress=0;
  const actual=await api.review(files,n=>{assert(n>progress);progress=n;});
  assert.equal(progress,604);
  assert.equal(actual.scope,'server');
  assert.equal(actual.desktop,false);
  assert.equal(actual.pairs.archive.status,'failed');
  assert.equal(actual.faces.P2A.guide,'failed');
  assert.equal(actual.faces.P2B.guide,'failed');
  const text=JSON.stringify(actual,null,2)+'\n';
  assert(!/\\Users\\|BESLE\.nml|[a-zA-Z]:\\\\|Proyectos\/|\/tmp\//.test(text));
  fs.writeFileSync(output,text,{flag:'wx'});
}
run().catch(e=>{console.error(e);process.exitCode=1;});
