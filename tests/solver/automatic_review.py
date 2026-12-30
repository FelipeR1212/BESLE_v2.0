"""Audit the offline Windows Standard, automatic and reproducible controls.

Keep a failed inherited Quick run in the record. Check native summaries,
the child environment, profile, logs, launch order, input files, and all
200 steps against both same-host and between-host controls.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
from itertools import combinations
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_e945c4c.lectura import exigir, huella, salida, tabla
from check_reference_fields import p0_stiffness
from dispatch_review import INSTALLER, TRACES, files, package, read_spec
from p0_kernel_pairs import opened, threshold
from p0_precision import geometry
from profile_matrix import record
from strict_project import normalize
from strict_review import NAMES, SERIES, check_metrics, measure, read_vtk, series, summarize
from windows_automatic import HELPER, LAUNCHER, ORIGINAL
from windows_dispatch import BUILD, ENGINE, H, INPUTS, LIBS, S, SETUP

COMMIT = '35e2c717006c4831f917f7e3f433ccad4595cf61'
RUN = 52660701103
TARGET_COMMIT = 'c9619c7ee8d178b4ef1087c89da389cc4b8a27fe'
TARGET_RUN = 52661975389
FOLLOWUP_COMMIT = '28d3b5bc427b8070f2f08173b7b14b0fd245ee33'
FOLLOWUP_RUN = 52662287054
STUDIES=((TARGET_RUN,TARGET_COMMIT),(FOLLOWUP_RUN,FOLLOWUP_COMMIT))
FULL = ('clean','automatic','reproducible')
SLOTS = (1,2,3,4)
CONTROLS = {
    'linux':dict(name='18194833828-strict-series-Linux.zip',commit=BUILD,run=SERIES,
                 sha256='e34131b3308df81b5e98c52b68d74c3891332525456bc7f1b4fa62c6d50a5e1a'),
    'windows':dict(name='18195592840-strict-series-Windows.zip',commit=BUILD,run=SERIES,
                   sha256='eb9996d15c01b79eb3487ed6ba20fa364a44ab22e97cc57ac0281ebf889c05c5')
}


def plan(slots=SLOTS):
    pairs=[]
    for slot in slots:
        for other in ('automatic','reproducible'):
            pairs.append(('paired',(slot,'clean'),(slot,other)))
    for a,b in combinations(slots,2):
        for mode in FULL:
            pairs.append(('hosts',(a,mode),(b,mode)))
    return pairs


def eligible(meta,worker,study):
    exigir((int(meta['run']),meta['commit'])==STUDIES[study] and
           meta['worker']==worker and isinstance(meta['avx2_fma'],bool) and meta['cpu'].strip(),
           'Unexpected CPU record')
    selected=bool(meta['avx2_fma'] and re.search(r'AMD EPYC (9V45|9V74)\b',meta['cpu'],re.I))
    exigir(meta['status']==('eligible' if selected else 'not_tested'),'Unexpected eligibility')
    return selected


def check_order(runs,slot):
    order=['inherited','automatic','clean','reproducible']
    if slot%2==0:
        order[1],order[2]=order[2],order[1]
    exigir(list(runs)==order,'Wrong configured order')
    prior=[]
    for i,r in enumerate(runs.values()):
        groups=r['history']
        exigir(len(groups)==len(set(groups))==i and all(re.fullmatch(r'\d{8}-\d{6}(?:-\d+)?',g)
               for g in groups) and groups[:len(prior)]==prior,'History progression')
        prior=groups


def check_config(mode,r,text,log):
    clean=mode=='clean'
    fixed=mode=='reproducible'
    initial=mode=='inherited'
    wanted=H if initial else S if fixed else 'automatic'
    count=1 if initial else 200
    load=re.search(r'\bBOX_FACE_2\s*=\s*([^,]+)',text)
    exigir(load and float(load[1].replace('D','E'))==1.e8 and
           re.findall(r'\bTIME_STEPS\s*=\s*(\d+)',text)==['200'] and
           re.findall(r'Active MPI processes:\s*(\d+)',text)==['2'] and
           re.findall(r'Steps scheduled:\s*(\d+)',text)==[str(count)], 'Effective P0 values')
    exigir(r['inherited']==(None if clean else H) and r['request']==wanted and
           re.findall(r'OPENBLAS_CORETYPE:\s*(\S+)',text)==[wanted] and
           re.findall(r'\bCore:\s*([\w-]+)',log)==[r['observed']]*2 and
           (wanted=='automatic' or r['observed']==wanted), 'OpenBLAS configuration')
    if r['exit']!=0:
        exigir(initial and r['status']=='failed' and r['files']==0 and
               r['signal'] in ('SIGSEGV','0xc0000005','0xc0000409') and r['signal'].lower() in log.lower() and
               re.findall(r'\[(\d+)\] process exited without calling finalize',log)==['1'] and
               'job aborted' in log.lower() and
               'Call package for solution.' in log and 'TOTAL PROCESSING TIME' not in log,
               'Inconsistent inherited failure')
        return 0
    exigir(r['status']=='complete' and r['files']==count and
           list(map(int,re.findall(r'STEP :\s*(\d+)',log)))==list(range(1,count+1)) and
           'TOTAL PROCESSING TIME' in log and 'Stress recovery: balanced DGESV' in log and
           log.count('DRM mass ordered solve, n=432 region=')==10 and
           not re.search(r'MUMPS ERROR|BESLE ABORTED|job aborted|SIGSEGV|0xc0000005|0xc0000409',log,re.I),
           'Incomplete run')
    return count


def interrupted(z,host,slot,tables):
    # The original collector stopped before writing a launcher exit or
    # invoking the helper. Retain the MPI diagnostic without inventing an exit.
    prefix='inherited/'
    console=z.read(prefix+'console.log')
    log=z.read(prefix+'BESLE.log').decode('utf-16')
    params=z.read(prefix+'Results/run_parameters.txt').decode()
    exigir(slot==7 and int(host['run'])==TARGET_RUN and
           all(not k.startswith(tuple(mode+'/' for mode in FULL)) and not k.endswith('.vtk')
               for k in z.namelist()) and 'record.json' not in z.namelist() and
           'inherited/Results/numerical-profile.json' not in z.namelist() and
           huella(z.read(prefix+'BESLE-used.nml'))==INPUTS['BESLE.nml'] and
           b'MPI exited with code -3.' in console and b'exit code 0xc0000409' in console,
           'Unexpected interruption')
    reason='0xc0000409'
    initial=dict(inherited=H,request=H,observed=H,exit=None,status='failed',files=0,signal=reason)
    check_config('inherited',initial,params,log)
    detail=files(z,prefix,reason,tables['workfiles'],'slot-'+str(slot),'inherited')
    exigir({k:v['sha256'] for k,v in detail.items()}==TRACES,'Different interrupted trace')
    tables['runs'].append(dict(slot=slot,cpu=host['cpu'],mode='inherited',parent=H,setting=H,kernel=H,
                               status='failed',signal=reason,code=None,files=0,history=None,
                               helper=None,binary=ENGINE))


def inspect(z,slot,tables,target=None):
    host=record(z,'host.json')
    order,commit,run=slot,COMMIT,RUN
    if target is not None:
        study,index=divmod(slot-len(SLOTS)-1,8)
        exigir(eligible(target,index+1,study) and host['cpu'].strip()==target['cpu'],'CPU mismatch')
        order=1
        run,commit=STUDIES[study]
    exigir(host['slot']==order and host['installed']==BUILD and host['setup']==SETUP and
           host['launcher']==LAUNCHER and host['binary']['sha256']==ENGINE and host['commit']==commit and
           int(host['run'])==run and host['system'].startswith('Windows'), 'Trial ID')
    libs={item['name'].lower():item['sha256'] for item in host['packaged_dlls']}
    exigir(all(libs[k]==v for k,v in LIBS.items()) and
           all(huella(z.read(k))==v for k,v in INPUTS.items()),'Application files or libraries')
    if run==TARGET_RUN and slot==7:
        exigir('results.json' not in z.namelist(),'Unexpected completion')
        interrupted(z,host,slot,tables)
        return None
    report=record(z,'results.json')
    raw=record(z,'record.json')
    exigir(raw['runs']==report['runs'] and raw['probes']==report['probes']==dict(missing=2,forwarded=17)
           and set(report['comparisons'])=={'automatic','reproducible'},'Launch checks')
    check_order(report['runs'],order)
    helper=z.read('automatic/'+HELPER.name)
    exigir(huella(helper)==report['helper'] and normalize(helper)==normalize(HELPER.read_bytes()),
           'Different optional helper')
    exigir(b'Ignoring the inherited OpenBLAS kernel for this run only.' in z.read('automatic/console.log')
           and b'-Mode Configured' in z.read('clean/'+ORIGINAL)
           and b'-NumericalMode Reproducible' in z.read('reproducible/run-reproducible.cmd'),
           'Launcher record')
    exigir(report['runs']['clean']['observed']==report['runs']['automatic']['observed'], 'Automatic selection')
    for mode,r in report['runs'].items():
        path=mode+'/'
        exigir(isinstance(r['exit'],int),'Undocumented launcher exit')
        if run==FOLLOWUP_RUN:
            exigir(record(z,path+'launcher.json')==dict(mode=mode,exit=r['exit']),'Launcher exit')
        log=z.read(path+'BESLE.log').decode('utf-16',errors='replace')
        params=z.read(path+'Results/run_parameters.txt').decode()
        n=check_config(mode,r,params,log)
        inventory=r['sha256']
        actual={p[len(path):] for p in z.namelist() if p.startswith(path) and not p.endswith('/') and
                (p.startswith((path+'Results/',path+'OOC/')) or p in (path+'BESLE.log',path+'BESLE-used.nml'))}
        exigir(set(inventory)==actual and inventory['BESLE-used.nml']==INPUTS['BESLE.nml'] and
               {v for v in inventory if v.endswith('.vtk')}=={'Results/'+name for name in NAMES[:n]},
               'Missing or extra archived output')
        exigir(all(huella(z.read(path+k))==v for k,v in inventory.items() if not k.endswith('.vtk')),
               'Recorded file digest')
        if n:
            profile=record(z,path+'Results/numerical-profile.json')
            exigir(profile['profile']==r['profile']==('Reproducible' if mode=='reproducible' else 'Standard')
                   and profile['executable_sha256'].lower()==ENGINE and profile['mpi_processes']==2
                   and profile['openblas_sha256'].lower()==LIBS['libopenblas.dll']
                   and profile['observed_kernels']==[r['observed']] and profile['stress_recovery']=='balanced'
                   and profile['drm_ordered_solves']==profile['drm_mass_solves']==10,
                   'Difference in method')
        else:
            exigir('Results/numerical-profile.json' not in inventory, 'Profile on a failed run')
            if any(k.startswith('OOC/') for k in inventory):
                files(z,path,r['signal'],tables['workfiles'],'slot-'+str(slot),mode)
        tables['runs'].append(dict(slot=slot,cpu=host['cpu'],mode=mode,parent=r['inherited'],
                                  setting=r['request'],kernel=r['observed'],status=r['status'],
                                  signal=r.get('signal'),code=r['exit'],files=n,history=len(r['history']),
                                  helper=report['helper'],binary=ENGINE))
    return report


def read_step(z,r,mode,name):
    path='Results/'+name
    data=z.read(mode+'/'+path)
    h=huella(data)
    exigir(h==r['runs'][mode]['sha256'][path], 'Unexpected VTK digest')
    return data,h


def configuration(raw):
    text=normalize(raw)
    exigir(text.count(b'&BESLE_CONFIG')==1,'Missing effective parameters')
    return text.split(b'&BESLE_CONFIG')[1].strip()


def controls(stack,data,sources,tables):
    """Keep both native 100 MPa controls separate from the 50 MPa gate."""
    result={}
    root='legacy/migration/current/'
    for system,pin in CONTROLS.items():
        z=opened(stack,data,pin)
        with TemporaryDirectory() as tmp:
            rows=dict(runs=[])
            trials,_=series(z,system,rows,Path(tmp))
        result[system,'current']=trials[system,'legacy','current']
        tables['controls'].extend(r for r in rows['runs'] if r['case']=='legacy' and r['mode']=='current')
        target=configuration(z.read(root+'Results/run_parameters.txt'))
        for package in sources.values():
            for mode in FULL:
                raw=package.read(mode+'/Results/run_parameters.txt')
                exigir(configuration(raw)==target,'Different effective namelist')
            for name in set(INPUTS)-{'BESLE.nml'}:
                exigir(normalize(package.read(name))==normalize(z.read(root+name)),'Material or mesh')
    return result


def compare(sources,reports,quick,tables,native):
    xyz,ids,_=geometry()
    ref=read_vtk(quick,NAMES[0],xyz)
    slots=tuple(sources)
    pairs=plan(slots)
    for key in native:
        for slot in slots:
            for mode in ('automatic','reproducible'):
                pairs.append(('native',key,(slot,mode)))
    buckets={p:[] for p in pairs}
    c=p0_stiffness()
    checks={(n,k):dict(total=0,excess=0,peak=0.) for n in slots for k in FULL}
    for i,name in enumerate(NAMES,1):
        if i%50==0:
            print('Checking configured step',i,flush=True)
        fields,hashes,cache={},{},{}
        for key,(z,root,manifest) in native.items():
            raw=z.read(root+name)
            h=huella(raw)
            exigir(manifest[name]==h,'Different native file')
            if h not in cache:
                cache[h]=read_vtk(raw,name,xyz)
            fields[key],hashes[key]=cache[h],h
        for n in slots:
            trial=reports[n]
            modes=list(FULL)
            if i==1 and trial['runs']['inherited']['status']=='complete':
                modes.append('inherited')
            for k in modes:
                raw,h=read_step(sources[n],trial,k,name)
                if h not in cache:
                    cache[h]=read_vtk(raw,name,xyz)
                f=fields[n,k]=cache[h]
                hashes[n,k]=h
                if i==1:
                    key='installer vs '+str(n)+'/'+k
                    brief=measure(ref,f,xyz,ids,tables['locations'],key,i)
                    tables['first'].append(dict(slot=n,mode=k,identical=quick==raw,**brief))
                if k in FULL:
                    residual=abs(f['Sigma_ij']-f['Epsilon_ij']@c.T)
                    a=checks[n,k]
                    a['total']+=residual.size
                    a['excess']+=int((residual>threshold(f['Sigma_ij'])).sum())
                    a['peak']=max(a['peak'],float(residual.max()))
        for kind,a,b in pairs:
            key=f'{a[0]}/{a[1]} vs {b[0]}/{b[1]}'
            row=measure(fields[a],fields[b],xyz,ids,tables['locations'],key,i)
            row['identical']=hashes[a]==hashes[b]
            buckets[kind,a,b].append(row)
            tables['steps'].append(row)
    for (kind,a,b),rows in buckets.items():
        summary=summarize(rows)
        if kind=='paired':
            record0=reports[a[0]]['comparisons'][b[1]]
            check_metrics(record0,summary,200)
            exigir(summary['identical']==record0['identical'],'Different exact match count')
        tables['pairs'].append(dict(kind=kind,left_slot=a[0],left=a[1],right_slot=b[0],right=b[1],**summary))
    for (n,k),values in checks.items():
        exigir(values['total']==1728000, 'Incomplete fields')
        tables['material'].append(dict(slot=n,mode=k,**values))


def run(data,manifest,out,epyc=None,followup=None):
    spec=read_spec(manifest,'windows-automatic',RUN,COMMIT)
    tables=dict(runs=[],first=[],steps=[],pairs=[],material=[],locations=[],availability=[],workfiles=[],controls=[])
    sources,reports={},{}
    with ExitStack() as stack:
        quick=package(opened(stack,data,INSTALLER))
        for n in SLOTS:
            sources[n]=opened(stack,data,spec['windows-automatic-'+str(n)])
            reports[n]=inspect(sources[n],n,tables)
        exigir(followup is None or epyc is not None,'Missing initial survey')
        for study,path in enumerate((epyc,followup)):
            if path is None:
                continue
            series=read_spec(path,'windows-epyc',*STUDIES[study],count=8)
            spec.update({str(STUDIES[study][0])+'/'+k:v for k,v in series.items()})
            for worker in range(1,9):
                z=opened(stack,data,series['windows-epyc-'+str(worker)])
                meta=record(z,'availability.json')
                selected=eligible(meta,worker,study)
                slot=len(SLOTS)+worker+study*8
                outcome='not_tested'
                if selected:
                    report=inspect(z,slot,tables,meta)
                    outcome='interrupted' if report is None else 'complete'
                    if report is not None:
                        sources[slot]=z
                        reports[slot]=report
                else:
                    exigir(z.namelist()==['availability.json'],'Unexpected unselected results')
                tables['availability'].append(dict(slot=slot if selected else None,outcome=outcome,**meta))
        native=controls(stack,data,sources,tables)
        compare(sources,reports,quick,tables,native)
    out.mkdir(parents=True,exist_ok=False)
    for name,rows in tables.items():
        if rows:
            tabla(out/(name+'.csv'),rows)
    summary={k:dict(Counter(r['status'] for r in tables['pairs'] if r['kind']==k))
             for k in ('paired','hosts','native')}
    summary['inherited']=dict(Counter(r['status'] for r in tables['runs'] if r['mode']=='inherited'))
    if epyc is not None:
        summary['availability']=dict(Counter(r['outcome'] for r in tables['availability']))
    salida(out/'summary.json',dict(summary=summary,sources=spec,installer=INSTALLER,controls=CONTROLS))
    print(summary)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    for key in ('data','manifest','out'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--epyc',type=Path)
    parser.add_argument('--followup',type=Path)
    run(**vars(parser.parse_args()))
