'use strict';
// Runs from a local file. No network endpoints, packages or uploaded files.
const $ = id => document.getElementById(id);
const refs = JSON.parse($('reference').textContent);
$('reference').remove();
const {review,tr} = desktopEngine(refs);

// Display only values computed locally. Never interpolate paths from the selected folder.
const amount = x=>x.toFixed(6).replace('.',',');
const scientific = x=>x===0?'0':x.toExponential(4).replace('.',',');
let download=null;
function flag(result) {
  const badge=document.createElement('span'), pass=result==='passed';
  badge.className='badge '+(pass?'ok':'warn');
  badge.textContent=pass?'Cumple':'Fuera del límite';
  return badge;
}
function table(id,values) {
  const body=$(id);
  body.replaceChildren();
  for(const row of values) {
    const tr=body.insertRow();
    for(const cell of row) tr.insertCell().append(cell);
  }
}
function show(out) {
  const p=out.pairs, f=out.faces, load=out.load;
  const current=Object.keys(p).filter(k=>k!=='archive').every(k=>p[k].status==='passed') &&
    Math.max(load.mitad,load.normal)<=load.limit && [f.P2A,f.P2B].every(r=>r.area==='passed');
  const pending=[];
  if (p.archive.status!=='passed') pending.push('P0');
  if ([f.P2A,f.P2B].some(v=>v.guide!=='passed')) pending.push('P2');
  $('summary').textContent='604 archivos VTK verificados';
  $('scope').textContent=out.desktop?'Registros de Windows 11 x64 · Prueba de escritorio':
    'Ensayo de servidor · No acredita Windows 11 x64';
  $('verdict').className='note'+(!current||pending.length?' attention':'');
  $('verdict').textContent=(current?'Los controles locales de la versión 2.1.1 cumplen. ':
    'Hay diferencias en los controles locales de la versión 2.1.1. ')+
    (pending.length?'Referencias históricas fuera del límite en '+pending.join(' y ')+'.':
      'Las referencias históricas evaluadas aquí cumplen.')+
    ' Esta comprobación cubre el ensayo de escritorio. La evaluación general de 109 controles es independiente.';
  const order=['original','mitad','normal','profiles','Quick','P1A','P2A','P2B','pair','archive'];
  table('comparisons',order.map(k=>[tr[k],p[k].files,p[k].violations,scientific(p[k].relative_l2_error),flag(p[k].status)]));
  $('charge').textContent='Error relativo máximo al duplicar el desplazamiento de media carga frente a la carga completa. '+
    'Perfil reproducible '+scientific(load.mitad)+' · Perfil estándar '+scientific(load.normal)+' · Límite 1 × 10⁻⁸.';
  table('samples',['P2A','P2B'].map(k=>[k,amount(f[k].sample_um),flag(f[k].guide),
    amount(f[k].area_um),flag(f[k].area),amount(f[k].maximum_um)]));
  const steps=p.archive.failed_steps.map(x=>x.step).sort((a,b)=>a-b);
  $('detail').textContent=(steps.length?'P0 frente al archivo histórico presenta diferencias en los pasos '+steps.join(', ')+'. ':'')+
    'El JSON conserva métricas, huellas y hasta 100 diferencias por comparación. No incluye rutas personales ni archivos VTK.';
  download=out;
  $('results').hidden=false;
  $('summary').focus();
}
function update(count) {
  $('bar').style.width=(count/604*100)+'%';
  $('bar').parentElement.setAttribute('aria-valuenow',count);
  $('current').textContent=count+' / 604';
  $('action').textContent=count?'Comparando resultados':'Revisando el inventario';
}
$('open').onclick=$('again').onclick=()=>$('folder').click();
$('folder').onchange=async event=>{
  const input=event.target;
  if(!input.files.length) return;
  $('start').hidden=$('results').hidden=$('failure').hidden=true;
  $('progress').hidden=false;
  $('folder').disabled=true;
  window.scrollTo(0,0);
  download=null;
  update(0);
  try {
    const out=await review(input.files,update);
    show(out);
  } catch(e) {
    $('start').hidden=$('failure').hidden=false;
    $('results').hidden=true;
    $('failure').textContent='No se completó la comparación. '+
      (e instanceof Error && e.constructor===Error?e.message:'Revise los archivos y seleccione de nuevo la carpeta original.');
  } finally {
    $('progress').hidden=true;
    input.value='';
    input.disabled=false;
  }
};
$('save').onclick=()=>{
  if (!download) return;
  const url=URL.createObjectURL(new Blob([JSON.stringify(download,null,2)+'\n'],{type:'application/json'}));
  const a=document.createElement('a');
  a.href=url; a.download='Comparacion_BESLE.json';
  document.body.append(a); a.click(); a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),10000);
};
