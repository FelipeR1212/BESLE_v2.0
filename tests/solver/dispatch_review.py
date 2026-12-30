"""Verify paired Windows kernel trials independently of the job exit status.

A failed launch has no numerical verdict. Rank zero records its environment
in run_parameters.txt. The OpenBLAS log is interleaved, so infer rank one
only by removing the confirmed root from the multiset of two kernel lines.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
import json
from pathlib import Path, PureWindowsPath
import re

from audit_e945c4c.lectura import comparar, exigir, huella, salida, tabla
from p0_kernel_pairs import opened
from p0_precision import geometry
from profile_matrix import record
from strict_review import check_metrics, read_vtk
from windows_dispatch import BUILD, ENGINE, INPUTS, LIBS, SETUP, command, inspect, plan

COMMIT = '3d35373e65e02f3cd0cdcc6c964dc34a3e9c282e'
RUN = 52660034514
INSTALLER = dict(name='18196710792-besle-2.1.1-windows-x64.zip',
                 sha256='bbc32250c2780b9476c0cb9719b1716c91c18914dd5e345e424139f5f54a03de',
                 run=52640910703,commit=BUILD)
QUICK = 'packaging-tests/installed-results/'
FILE = 'Results_1.vtk'
MODULES = {*LIBS,'libgfortran-5.dll','libgomp-1.dll','libmsmpifec.dll','libptesmumps.dll','msmpi.dll'}
TRACES = {
    'mumps_1_1_0':'c33f816f082a1524aef16215afb30e6e08ddac509c40efdd7700a35b0ea1991d',
    'mumps_1_1_1':'0f5640e440222b4c99570bed00ccf9d2be2ab9bfeb789e7033a9eb7c1b4fc6f9'
}
LENGTH = 800768


def read_spec(path, family, run, commit, count=4):
    spec=json.loads(path.read_bytes())
    exigir(set(spec)=={family+'-'+str(n) for n in range(1,count+1)}, 'Worker inventory')
    for key,p in spec.items():
        exigir(p['run']==run and p['commit']==commit and re.fullmatch('[0-9a-f]{64}',p['sha256']) and
               re.fullmatch(r'[0-9]+-'+re.escape(key)+r'\.zip',p['name']), 'Unexpected job identity')
    return spec


def package(z):
    setup=z.read('dist/BESLE-2.1.1-Windows-x64-Setup.exe')
    bundle=z.read('packaging/windows/stage/BUNDLED-FILES.sha256').decode('utf-8-sig')
    exigir(huella(setup)==SETUP and
           all(sha+' *./'+name in bundle for name,sha in {**LIBS,**INPUTS,'BESLE.exe':ENGINE}.items()),
           'Installer identity')
    profile=record(z,QUICK+'numerical-profile.json')
    exigir(profile['profile']=='Standard' and profile['executable_sha256'].lower()==ENGINE and
           profile['openblas_sha256'].lower()==LIBS['libopenblas.dll'] and profile['mpi_processes']==2,
           'Different installed reference')
    params=z.read(QUICK+'run_parameters.txt').decode()
    check_parameters(params)
    exigir('OPENBLAS_CORETYPE: automatic' in params,'Not an automatic quick run')
    return z.read(QUICK+FILE)


def check_parameters(params):
    load=re.search(r'\bBOX_FACE_2\s*=\s*([^,]+)',params)
    exigir(load and float(load[1].replace('D','E'))==1.e8 and
           re.findall(r'Active MPI processes:\s*(\d+)',params)==['2'] and
           re.findall(r'Steps scheduled:\s*(\d+)',params)==['1'] and
           re.findall(r'\bTIME_STEPS\s*=\s*(\d+)',params)==['200'], 'Wrong P0 run')


def assignments(cores,root):
    exigir(len(cores)==2 and all(cores), 'Expected two kernel lines')
    if root=='automatic':
        exigir(cores[0]==cores[1],'Mixed automatic kernels')
        return tuple(cores)
    exigir(root in cores,'Root kernel missing')
    remaining=cores.copy()
    remaining.remove(root)
    return root,remaining.pop()


def classification(row,log):
    if row['state']=='complete':
        exigir(row['exit']==0 and row['vtk']==[FILE] and '0xc0000005' not in log.lower()
               and 'SIGSEGV' not in log,'Invalid success')
        return 'complete'
    exigir(row['state'] in ('incomplete','access-violation') and row['exit']!=0 and not row['vtk']
           and row['paired'] and row['reached_solve'] and row['exited_ranks']==['1'] and
           'job aborted' in log.lower() and 'TOTAL PROCESSING TIME' not in log and
           'MUMPS INFOG(18,19,21,22)' not in log,'Unclassified incomplete run')
    if '0xc0000005' in log.lower():
        return '0xc0000005'
    exigir('SIGSEGV' in log and 'Segmentation fault' in log, 'No recorded crash signature')
    return 'SIGSEGV'


def files(z,prefix,signal,rows,batch,key):
    names=[p for p in z.namelist() if p.startswith(prefix+'OOC/') and not p.endswith('/')]
    details={}
    if signal=='complete':
        exigir(not names,'Unexpected work files')
        return details
    exigir(set(names)=={prefix+'OOC/'+n for n in TRACES}, 'Unexpected MUMPS file set')
    for name in sorted(names):
        data=z.read(name)
        label=name.split('/')[-1]
        h=huella(data)
        details[label]=dict(size=len(data),sha256=h)
        rows.append(dict(batch=batch,trial=key,signal=signal,file=label,bytes=len(data),sha256=h,
                         exact=(h==TRACES[label]),common_prefix=(huella(data[:LENGTH])==TRACES[label])))
    return details


def fields(left,right,xyz):
    a,b=[read_vtk(raw,FILE,xyz) for raw in (left,right)]
    m=comparar(a,b)
    exigir(m['total']==29775, 'Wrong VTK size')
    return dict(status='passed' if m['pasa'] else 'failed',violations=m['excesos'],relative_l2=m['L2'],
                ratio=max(v['max_fraccion'] for v in m['campos'].values()),identical=left==right)


def runtime(host,rt,cmd,trial):
    exigir(len(cmd)>=4 and PureWindowsPath(cmd[0]).name.lower()=='mpiexec.exe' and
           PureWindowsPath(cmd[-1]).name.lower()=='besle.exe','Unexpected executable')
    command_line,env=command(cmd[0],cmd[-1],trial,{})
    settings={k:v for k,v in env.items() if k not in ('BESLE_MAX_STEPS','OPENBLAS_VERBOSE')}
    exigir(cmd==command_line and rt['binary']==host['binary'] and rt['settings']==settings and
           'timeout' not in rt and len(rt['rank_modules'])==2 and rt['seconds']>0,'MPI launch')
    expected={x['name'].lower():x['sha256'] for x in host['packaged_dlls']+[host['msmpi']]}
    exigir(all(expected[k]==v for k,v in LIBS.items()),'Unexpected DLLs')
    for paths in rt['rank_modules'].values():
        modules=[rt['modules'][p] for p in paths]
        actual={m['name'].lower():m['sha256'] for m in modules}
        exigir(set(actual)==MODULES and len(modules)==len(actual)
               and all(actual[k]==expected[k] for k in MODULES), 'Rank DLL identity')
    return {k:expected[k] for k in sorted(MODULES)}


def sample(z,prefix,trial,code):
    for name,h in INPUTS.items():
        exigir(huella(z.read(prefix+name))==h, 'Changed input '+name)
    log=z.read(prefix+'BESLE.log').decode(errors='replace')
    params=z.read(prefix+'Results/run_parameters.txt').decode()
    check_parameters(params)
    vtk=sorted(n[len(prefix+'Results/'):] for n in z.namelist()
               if n.startswith(prefix+'Results/') and n.endswith('.vtk'))
    row=inspect(log,params,trial,code,vtk)
    exigir(row['paired'] and row['reached_solve'] and
           log.count('DRM mass ordered solve, n=432 region=')==10, 'Unconfirmed solver configuration')
    a,b=assignments(row['cores'],row['root_setting'][0])
    if trial[1]:
        exigir((a,b)==trial[1:3], 'Wrong per-rank settings')
    signal=classification(row,log)
    raw=z.read(prefix+'Results/'+FILE) if signal=='complete' else None
    details=dict(root=a,worker=b,exit=code,signal=signal,log=huella(z.read(prefix+'BESLE.log')),
                 vtk=huella(raw) if raw is not None else None)
    return row,details,raw


def worker(z,slot,reference,xyz,tables):
    host=record(z,'host.json')
    exigir(host['commit']==COMMIT and host['trial']==slot and int(host['run'])==RUN and
           host['installed']==BUILD and host['setup']==SETUP and host['binary']['sha256']==ENGINE and
           host['isa']=='AVX2+FMA' and host['inputs']==INPUTS, 'Wrong installation or trial')
    events=json.loads(z.read('events.json'))
    saved=record(z,'results.json')
    observed=record(z,'observed.json')
    exigir(list(saved)==list(observed)==[t[0] for t in plan(slot)],'Trial inventory')
    fixed=z.read('fixed1/Results/'+FILE)
    libs=None
    for trial in plan(slot):
        label=trial[0]
        prefix=label+'/'
        rt=record(z,prefix+'runtime.json')
        loaded=runtime(host,rt,record(z,prefix+'command.json'),trial)
        exigir(libs is None or libs==loaded,'Library change')
        libs=loaded
        row,details,raw=sample(z,prefix,trial,rt['exit'])
        info=saved[label]
        work=files(z,prefix,details['signal'],tables['workfiles'],'slot-'+str(slot),label)
        exigir(info['ranks']==2 and info['workfiles']==work and all(info[k]==v for k,v in row.items())
               and observed[label]=={k:v for k,v in info.items() if k!='comparison'},'Job record')
        values=dict(slot=slot,cpu=host['cpu'],trial=label,split=trial[3],disable_shm_requested=trial[4],
                    recorded=info['state'],**details)
        if raw is not None:
            comparison=fields(fixed,raw,xyz)
            check_metrics(info['comparison'],comparison,1)
            vs=fields(reference,raw,xyz)
            values.update(vs_fixed=comparison['status'],vs_quick=vs['status'],excess=vs['violations'],
                          relative_l2=vs['relative_l2'],peak_ratio=vs['ratio'],equal_fixed=comparison['identical'])
        else:
            exigir('comparison' not in info,'Comparison without output')
            values.update(vs_fixed='missing',vs_quick='missing',excess=None,
                          relative_l2=None,peak_ratio=None,equal_fixed=None)
        tables['trials'].append(values)
    tables['hosts'].append(dict(slot=slot,cpu=host['cpu'],image=host['image'],mpi=host['msmpi_version'],
                              launcher=host['mpi']['sha256'],event_count=None if events is None else len(events),
                              engine=host['binary']['sha256'],**libs))


def previous(z,version,xyz,reference,tables):
    host=z.read('dispatch/host.txt').decode('utf-8-sig')
    cpu=json.JSONDecoder().raw_decode(host)[0]['Name'].strip()
    binary=z.read('dispatch/binaries.sha256').decode().split()[0]
    inputs={'auto1':'strict/','fixed1':'dispatch/strict-fixed/','forced1':'dispatch/haswell/'}
    for trial in plan(1)[:3]:
        key=trial[0]
        prefix=inputs[key]
        # The solver artifact contains no separate exit code for the automatic run.
        direct=key=='auto1'
        code=0 if direct else int(z.read(prefix+'exit-code.txt'))
        row,details,raw=sample(z,prefix,trial,code)
        if direct:
            exigir(row['state']=='complete' and record(z,prefix+'comparison.json')['status']=='passed',
                   'No evidence for completed automatic launch')
            details['exit']=None
        files(z,prefix,details['signal'],tables['workfiles'],version,key)
        vs=fields(reference,raw,xyz) if raw is not None else None
        tables['history'].append(dict(version=version,cpu=cpu,binary=binary,trial=key,**details,
                                       vs_quick=vs['status'] if vs else 'missing'))


def run(data,manifest,out,history=None):
    spec=read_spec(manifest,'windows-dispatch',RUN,COMMIT)
    past=json.loads(history.read_bytes()) if history else {}
    tables=dict(trials=[],hosts=[],workfiles=[],history=[])
    xyz=geometry()[0]
    with ExitStack() as stack:
        ref=package(opened(stack,data,INSTALLER))
        for slot in range(1,5):
            worker(opened(stack,data,spec['windows-dispatch-'+str(slot)]),slot,ref,xyz,tables)
        for version,pin in past.items():
            previous(opened(stack,data,pin),version,xyz,ref,tables)
    signatures={tuple(r[k] for k in sorted(MODULES|{'engine','launcher'})) for r in tables['hosts']}
    exigir(len(signatures)==1 and len(tables['trials'])==48,'Unpaired environments')
    out.mkdir(parents=True,exist_ok=False)
    for k,rows in tables.items():
        if rows:
            tabla(out/(k+'.csv'),rows)
    summary={k:dict(Counter(v[k] for v in tables['trials'])) for k in ('signal','vs_fixed','vs_quick')}
    salida(out/'summary.json',dict(series=spec,installer=INSTALLER,earlier=past,summary=summary,
           matched_library_sets=len(signatures),traced_ranks=2*len(tables['trials'])))
    print(summary)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    for key in ('data','manifest','out'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--history',type=Path)
    run(**vars(parser.parse_args()))
