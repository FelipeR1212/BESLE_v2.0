'use strict';
// The same functions process browser File objects and offline rehearsal fixtures.
function desktopEngine(refs) {
const modes = ['original','mitad','normal'];
const cases = ['Quick','P1A','P2A','P2B'];
const tr = {original:'100 MPa · reproducible', mitad:'50 MPa · reproducible',
  normal:'50 MPa · estándar', profiles:'Estándar frente a reproducible', archive:'P0 histórico',
  Quick:'Prueba rápida', P1A:'P1A', P2A:'P2A', P2B:'P2B', pair:'P2A frente a P2B'};
const decoder = new TextDecoder('utf-8', {fatal:true});
function insist(ok, reason) { if (!ok) throw new Error(reason); }
async function digest(data) {
  const bytes = new Uint8Array(await crypto.subtle.digest('SHA-256', data));
  return Array.from(bytes, v => v.toString(16).padStart(2,'0')).join('');
}
function hash(s) {
  insist(typeof s === 'string' && /^[\da-f]{64}$/i.test(s), 'Huella SHA-256 incorrecta.');
  return s.toLowerCase();
}
function textFile(data) { return decoder.decode(data).replaceAll('\r\n','\n'); }
function readJSON(data) {
  try { return JSON.parse(textFile(data)); }
  catch { throw new Error('Uno de los registros de la prueba no tiene un formato JSON válido.'); }
}
function same(a,b) {
  if (a === b) return true;
  if (!a || !b || typeof a !== 'object' || typeof b !== 'object' || Array.isArray(a)!==Array.isArray(b)) return false;
  return Object.keys(a).length===Object.keys(b).length &&
    Object.keys(a).every(k=>Object.hasOwn(b,k) && same(a[k], b[k]));
}
function csv(data, header) {
  // PowerShell Export-Csv quotes every cell. Inventory paths cannot contain line breaks.
  const rows = textFile(data).trimEnd().split('\n').map(line=>{
    const a = line.match(/^"((?:[^"]|"")*)"(?:,"((?:[^"]|"")*)")?(?:,"((?:[^"]|"")*)")?$/);
    insist(a && a.slice(1).filter(c=>c!==undefined).length===header.length, 'Fila CSV incorrecta.');
    return a.slice(1,header.length+1).map(c=>c.replaceAll('""','"'));
  });
  insist(same(rows.shift(),header),'Encabezado CSV incorrecto.');
  return rows;
}
function safe(path) {
  const p = path.replaceAll('\\','/').toLowerCase();
  insist(!p.includes(':') && p.split('/').every(x=>x && x!=='.' && x!=='..'), 'Ruta de inventario incorrecta.');
  return p;
}
function indexFiles(files) {
  const map = new Map(), roots = new Set();
  for (const file of files) {
    const parts = file.webkitRelativePath.split('/');
    roots.add(parts.shift());
    if (!['evidencias','proyectos'].includes(parts[0]?.toLowerCase())) continue;
    const k = safe(parts.join('/'));
    insist(!map.has(k),'Hay archivos con nombres duplicados.');
    map.set(k, file);
  }
  insist(roots.size===1 && map.has('evidencias/estado.json') && map.has('evidencias/validation.json'),
    'Seleccione la carpeta completa «Prueba BESLE …» que contiene Evidencias y Proyectos. El ZIP solo no incluye los VTK.');
  return map;
}
async function bytes(map,key,limit=8388608) {
  const file = map.get(key);
  insist(file && file.size>0 && file.size<=limit,'Falta un archivo de la prueba o su tamaño es incorrecto.');
  return file.arrayBuffer();
}
function checkHost(s,v) {
  const server = s.hosted_test;
  insist(typeof server==='boolean' && s.desktop_verified===!server &&
    s.windows11_native_x64===!server && v.windows11_native_x64===!server &&
    v.windows11_client===!server && s.architecture===9 && s.ps64===true &&
    v.powershell_64bit===true && v.architecture==='x64' && s.os===v.os && s.build===v.build &&
    s.cpu.trim()===v.cpu_model.trim(), 'Los registros del sistema operativo no coinciden.');
  const checks = [...refs.checks];
  if (server) {
    insist(s.product_type===3 && s.status==='server_test_passed' && !('shortcut_confirmation' in s),
      'Ensayo de servidor incompleto.');
  } else {
    checks.splice(2,0,'interactive_shortcuts');
    insist(s.product_type===1 && Number.isInteger(Number(s.build)) && Number(s.build)>=22000 &&
      s.status==='windows11_desktop_test_passed' && s.shortcut_confirmation==='user_confirmed',
      'Falta la comprobación de Windows 11 x64 o la confirmación de los dos accesos directos.');
  }
  insist(same(s.checks,checks) && same(s.package,refs.package) && s.p0_archive_checked===false &&
    v.commit===refs.package.commit && v.status==='regression_passed' && v.checked_files===383 &&
    v.binary_sha256===refs.package.binary && v.openblas_sha256===refs.package.openblas,
    'La instalación está incompleta o corresponde a otra compilación.');
  return server;
}
function profile(p,fixed,transient) {
  insist(p.profile===(fixed?'Reproducible':'Standard') && p.mpi_processes===2 && p.frontal_lu===false &&
    p.executable_sha256===refs.package.binary && p.openblas_sha256===refs.package.openblas &&
    Array.isArray(p.observed_kernels) && p.observed_kernels.length===1 && !!p.observed_kernels[0] &&
    (!fixed || p.observed_kernels[0]==='Sandybridge') &&
    (!transient || (p.stress_recovery==='balanced' && p.drm_mass_solves===10 && p.drm_ordered_solves===10)),
    'Perfil de cálculo, ejecutable o número de procesos incorrectos.');
}
async function manifests(files) {
  const get = name => bytes(files,'evidencias/'+name);
  const state = await get('estado.json'), validation = await get('validation.json');
  const s = readJSON(state), v = readJSON(validation), server = checkHost(s,v);
  const before = await get('antes.csv'), after = await get('despues.csv');
  insist(await digest(before)===await digest(after) && s.files_before===s.files_after,
    'Se detectaron cambios en los proyectos tras la desinstalación.');
  const inventory = new Map();
  for (const [path,size,sha] of csv(before,['relative','bytes','sha256'])) {
    const name = safe(path);
    insist(!inventory.has(name) && /^\d+$/.test(size),'Inventario no válido o duplicado.');
    inventory.set(name,{size:Number(size),sha:hash(sha)});
  }
  insist(inventory.size===s.files_before && inventory.size>=604,'Inventario incompleto.');
  const results = [...inventory.keys()].filter(n=>n.endsWith('.vtk') && n.includes('/results/'));
  const paths = {}, used = new Set();
  function link(name,sha) {
    const item = inventory.get(name);
    const file = files.get('proyectos/'+name);
    insist(item && item.sha===hash(sha) && file && file.size===item.size && !used.has(name),
      'El archivo de resultados falta, está duplicado o no coincide con el inventario.');
    used.add(name);
    return {key:'proyectos/'+name, sha:item.sha};
  }
  insist(results.length===604,'Se esperaban 600 pasos y cuatro controles.');
  for (const key of modes) {
    const run = s[key], load = key==='original'?1e8:5e7;
    const input = await get(key+'-used.nml'), params = await get(key+'-parameters.txt');
    const p = await get(key+'-profile.json'), text = textFile(params);
    const rawLoad = text.match(/\bBOX_FACE_2\s*=\s*([^,]+)/i);
    insist(run.steps===200 && run.load_pa===load && rawLoad &&
      Number(rawLoad[1].trim().replace(/[dD]/,'E'))===load && /\bTIME_STEPS\s*=\s*200\b/.test(text) &&
      text.includes('Steps scheduled: 200') && await digest(input)===refs.input_hashes[key] &&
      hash(run.nml)===refs.input_hashes[key] && same(readJSON(p),run.profile), 'Configuración incorrecta en '+key+'.');
    profile(run.profile,key!=='normal',true);
    insist(run.dlls.length===2 && run.dlls.every(x=>x.binary===refs.package.binary &&
      x.openblas===refs.package.openblas && hash(x.msmpi)===hash(v.mpi_sha256)), 'Bibliotecas de ejecución inconsistentes.');
    const entries = csv(await get(key+'-vtk.csv'),['step','sha256']);
    insist(entries.length===200 && entries.every(([i],j)=>i===String(j+1)) &&
      new Set(entries.map(row=>hash(row[1]))).size===200 &&
      hash(entries[0][1])===hash(run.first) && hash(entries[199][1])===hash(run.last),
      'Secuencia de 200 pasos incorrecta en '+key+'.');
    const sources = results.filter(n=>n.startsWith('caso con espacios/') && n.endsWith('/results/results_1.vtk') &&
      n.includes('/history/')===(key!=='normal') && inventory.get(n).sha===hash(run.first))
      .map(n=>n.slice(0,-'results/results_1.vtk'.length))
      .filter(root=>inventory.get(root+'besle-used.nml')?.sha===hash(run.nml) &&
        inventory.get(root+'besle.log')?.sha===hash(run.log));
    insist(sources.length===1,'No se pudo identificar el proyecto de '+key+'.');
    const base = sources[0]+'results/';
    insist(inventory.get(base+'numerical-profile.json')?.sha===await digest(p) &&
      inventory.get(base+'run_parameters.txt')?.sha===await digest(params),'El perfil guardado no coincide con el inventario.');
    paths[key] = entries.map(([i,sha])=>link(base+'results_'+i+'.vtk',sha));
  }
  insist(same(Object.keys(v.cases).sort(),[...cases].sort()),'Faltan controles de instalación.');
  for (const key of cases) {
    const c = v.cases[key];
    profile(c.numerical_profile,false,false);
    const found = results.filter(n=>n.startsWith('control/') && n.split('/')[2]===key.toLowerCase() &&
      n.endsWith('/results/'+(key==='Quick'?'results_1.vtk':'results.vtk')));
    insist(found.length===1, 'Control ausente o duplicado en '+key+'.');
    paths[key] = link(found[0],c.sha256);
  }
  insist(used.size===604, 'Faltan archivos de resultados.');
  return {paths,server,controls:v.cases,guide:s.guide_p2_pass,
    binding:{estado:await digest(state), validation:await digest(validation), inventory:await digest(before)}};
}

async function reference(item,count) {
  const bin = atob(item.data), compressed = new Uint8Array(bin.length);
  for (let i=0;i<bin.length;i++) compressed[i] = bin.charCodeAt(i);
  const stream = new Blob([compressed]).stream().pipeThrough(new DecompressionStream('gzip'));
  const raw = await new Response(stream).arrayBuffer();
  insist(raw.byteLength===8*count && await digest(raw)===item.sha,'Referencia numérica dañada. Extraiga de nuevo el paquete.');
  return new Float64Array(raw);
}

function parseVTK(raw,name,n) {
  const parts = textFile(raw).trim().split(/\s+/);
  let p=0, j=0;
  const array = new Float64Array(15+19*n+5*(n/3));
  const fields = [];
  const bad = 'El archivo '+name+' no conserva la estructura de resultados de BESLE.';
  function word(token) { insist(parts[p++]===token,bad); }
  function integer(v) { word(String(v)); array[j++]=v; }
  function values(key,width) {
    fields.push({key,width,start:j,end:j+n*width});
    for (let i=0;i<n*width;i++) {
      const t=parts[p++];
      insist(t && /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$/.test(t),bad);
      const x=Number(t.includes('D')||t.includes('d')?t.replace(/[Dd]/,'E'):t);
      insist(Number.isFinite(x),bad);
      array[j++]=x;
    }
  }
  ['#','vtk','DataFile','Version','2.3',name,'ASCII','DATASET','UNSTRUCTURED_GRID','POINTS'].forEach(word);
  array[j++]=2.3;
  integer(n); word('double'); values('POINTS',3);
  word('CELLS'); integer(n/3); integer(4*n/3);
  for(let k=0;k<n;k+=3) { integer(3); integer(k); integer(k+1); integer(k+2); }
  word('CELL_TYPES'); integer(n/3);
  for(let k=0;k<n;k+=3) integer(5);
  word('POINT_DATA'); integer(n); word('FIELD'); word('Results'); integer(4);
  for(const [key,width] of [['Disp',3],['Sigma_ij',6],['sigma_VM',1],['Epsilon_ij',6]]) {
    word(key); integer(width); integer(n); word('double'); values(key,width);
  }
  insist(p===parts.length && j===array.length,bad);
  const xyz = array.subarray(fields[0].start,fields[0].end);
  const u = array.subarray(fields[1].start,fields[1].end);
  let sum=0;
  for (const x of u) sum+=x*x;
  insist(Number.isFinite(sum) && sum>0,'Campo de desplazamientos nulo o no finito.');
  return {array, fields, xyz, u, norm:Math.sqrt(sum)};
}

async function actual(files, path, name, n, label) {
  const raw=await bytes(files,path.key,2097152);
  insist(await digest(raw)===path.sha,'El contenido de '+label+' cambió después del ensayo.');
  return parseVTK(raw,name,n);
}

function batch() {
  return {files:0,tokens:0,violations:0,failed_steps:[],examples:[],num:0,den:0};
}
function compare(row,left,right,step) {
  const a=left, b=right.array, limits=refs.limits;
  insist(a.length===b.length,'Longitudes VTK incompatibles.');
  let over=0, stepNum=0, stepDen=0;
  for (let i=0;i<a.length;i++) {
    const x=a[i], err=Math.abs(b[i]-x), limit=limits.atol+limits.rtol*Math.abs(x);
    const sq=err*err, ref=x*x;
    row.num+=sq; row.den+=ref; stepNum+=sq; stepDen+=ref;
    if (err>limit) {
      over++;
      if (row.examples.length<100) {
        const f=right.fields.find(v=>v.start<=i && i<v.end);
        insist(f,'Cambió la cabecera o la conectividad.');
        row.examples.push({step,field:f.key,row:1+Math.floor((i-f.start)/f.width),
          component:1+(i-f.start)%f.width,reference:x,measured:b[i],limit});
      }
    }
  }
  insist(stepDen>0 && Number.isFinite(row.num) && Number.isFinite(row.den),'Norma VTK no válida.');
  const l2=Math.sqrt(stepNum/stepDen);
  if (over || l2>limits.max_relative_l2) row.failed_steps.push({step,violations:over,relative_l2_error:l2});
  row.violations+=over; row.tokens+=a.length; row.files++;
}
function finish(row) {
  insist(row.files>0 && row.den>0,'Falta una serie de resultados.');
  row.relative_l2_error=Math.sqrt(row.num/row.den);
  // Match the existing whole-tree gate. Step diagnostics remain separate.
  row.status=!row.violations && row.relative_l2_error<=refs.limits.max_relative_l2?'passed':'failed';
  delete row.num; delete row.den;
}
function loadResponse(full,half) {
  let sum=0;
  for (let i=0;i<full.u.length;i++) sum+=(2*half.u[i]-full.u[i])**2;
  const ratio=Math.sqrt(sum)/full.norm;
  insist(Number.isFinite(ratio),'No se puede evaluar el cambio de carga.');
  return ratio;
}
function mean(values) {
  let sum=0, correction=0;
  for (const x of values) {
    const next=sum+x;
    correction+=Math.abs(sum)>=Math.abs(x)?(sum-next)+x:(x-next)+sum;
    sum=next;
  }
  return (sum+correction)/values.length;
}
function face(result,meta,key) {
  const {xyz,u,norm}=result;
  insist(meta.points===u.length/3 && Math.abs(meta.displacement_l2_m/norm-1)<=1e-10,
    'La norma de '+key+' difiere de la guardada por el instalador.');
  if (key==='Quick') return;
  const pts=[],loaded=new Set(),vertices=new Set(),samples=[];
  let clamped=0;
  for(let i=0;i<576;i++) {
    const v=[0,1,2].map(j=>xyz[3*i+j]-u[3*i+j]);
    pts.push(v);
    if (Math.abs(v[0]-.01)<1e-10) {
      samples.push(u[3*i]); loaded.add(i);
      vertices.add(v.map(x=>Math.round(x*1e12)).join('/'));
    }
    if (Math.abs(v[0])<1e-10 && key!=='P1A') {
      clamped++;
      insist(u[3*i]===0 && u[3*i+1]===0 && u[3*i+2]===0,'Se desplazó la cara fija de '+key+'.');
    }
  }
  const m=mean(samples);
  insist(samples.length===144 && Math.abs(m*1e6-meta.mean_um)<1e-9,'Media o recuento de cara incoherente en '+key+'.');
  if (key==='P1A') {
    insist(Math.abs(m/5e-6-1)<=.02,'P1A fuera del 2 %.');
    return;
  }
  const areas=[],integrals=[];
  for(let i=0;i<576;i+=3) {
    if (!(loaded.has(i) && loaded.has(i+1) && loaded.has(i+2))) continue;
    const [a,b,c]=pts.slice(i,i+3);
    const area=.5*Math.abs((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]));
    areas.push(area);
    integrals.push(area*mean([u[3*i],u[3*i+3],u[3*i+6]]));
  }
  insist(clamped===144 && meta.clamped===144 && areas.length===32 && Math.min(...areas)>0 &&
    vertices.size===25 && Math.abs(mean(areas)*32/1e-4-1)<=1e-10,'Geometría de P2 incorrecta.');
  const avg=mean(integrals)/mean(areas);
  const historical=Math.abs(m/refs.historical.target-1)<=refs.historical.limit;
  insist(meta.guide_mean_pass===historical,'El estado de la guía P2 difiere del registro.');
  return {sample_um:m*1e6, area_um:avg*1e6, maximum_um:Math.max(...samples)*1e6,
    samples:samples.length,vertices:vertices.size,triangles:areas.length,clamped,
    guide:historical?'passed':'failed', area:Math.abs(avg/refs.area.target-1)<=refs.area.limit?'passed':'failed'};
}
async function review(input,update) {
  insist(typeof DecompressionStream!=='undefined' && globalThis.crypto?.subtle &&
    new Uint8Array(Uint16Array.of(1).buffer)[0]===1, 'Abra el archivo local con Microsoft Edge o Google Chrome actualizados.');
  const files=indexFiles(input);
  const {paths,server,controls,guide,binding}=await manifests(files);
  let count=0;
  const pairs={}, faces={}, single={};
  for(const k of [...modes,'profiles','archive',...cases,'pair']) pairs[k]=batch();
  for(const key of cases) {
    const ref=refs.controls[key], quick=key==='Quick';
    const data = await actual(files,paths[key],quick?'Results_1.vtk':'Results.vtk',quick?1440:576,key);
    single[key]=data;
    compare(pairs[key],await reference(ref,data.array.length),data,1);
    const f=face(data,controls[key],key);
    if (f) faces[key]=f;
    update(++count);
  }
  insist(guide===(faces.P2A.guide==='passed' && faces.P2B.guide==='passed'),'Registro P2 contradictorio.');
  compare(pairs.pair,single.P2A.array,single.P2B,1);
  const load={limit:1e-8,mitad:0,normal:0};
  // The official comparator accumulates in lexicographic filename order.
  const steps=Array.from({length:200},(_,i)=>i+1);
  const filename=i=>'Results_'+i+'.vtk';
  steps.sort((a,b)=>filename(a)<filename(b)?-1:filename(b)<filename(a)?1:0);
  for(const step of steps) {
    const i=step-1;
    const [full,half,normal]=await Promise.all(modes.map(k=>
      actual(files,paths[k][i],filename(step),1440,tr[k]+' · paso '+step)));
    const [standard,old,whole]=await Promise.all(['candidate','archive','server1'].map(k=>
      reference(refs.series[k][i],normal.array.length)));
    compare(pairs.original,whole,full,step);
    compare(pairs.mitad,standard,half,step);
    compare(pairs.normal,standard,normal,step);
    compare(pairs.profiles,normal.array,half,step);
    compare(pairs.archive,old,normal,step);
    load.mitad=Math.max(load.mitad,loadResponse(full,half));
    load.normal=Math.max(load.normal,loadResponse(full,normal));
    count+=3; update(count);
  }
  for(const row of Object.values(pairs)) finish(row);
  insist(count===604,'La revisión quedó incompleta.');
  return {schema:1,scope:server?'server':'windows11-x64', desktop:!server,verified_files:count,
    version:refs.package.commit,binding,references:refs.sources,tolerances:refs.limits,
    targets:{sample:refs.historical,area:refs.area},pairs,faces,load};
}
return {review, tr, parseVTK, manifests:files=>manifests(indexFiles(files))};
}
if (typeof module !== 'undefined' && module.exports) module.exports = desktopEngine;
