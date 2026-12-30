"""Run paired kernel controls with a pinned installed Windows solver.

Use only disposable hosted x64 workers. Never replace a missing result.
Each launch has a new directory and independent child settings.
"""
from collections import Counter
import json
import os
from pathlib import Path
import re
import subprocess
import time

from acceptance import compare
from runtime_inventory import inventory
from strict_project import ROOT, digest, prepare, require, write

BUILD = '10f88fb30e8eb0eca347c280d9906b367ebf695e'
SETUP = 'ea32f3dd3226bc60ee3a4c029be1b3abf76352ab78a47106420b0edaf997da01'
ENGINE = 'b6d214499e199ed43dc116ab56712767f47050efdd9870b97b4ee44ebc84fa9f'
INPUTS = {
    'BESLE.nml':'e953b76c9ee4598e14ba81e96545cc3129051d2a6a1ba0e04acbd3dd6b4bf6cd',
    'Mesh/Box/Transient.dat':'c300e2e20c144ce14eb0310f7a04ac84d036b131a3499ae03de859521a8bae7c',
    'Material/Data/Isotropic/Material_9.dat':'6aded2af3a8da16987a5ca3b5a1cadf4ff3566f5549523034b4f19b6e6e2df71',
}
LIBS = {
    'libopenblas.dll':'4b5cbee2aba54a599a031023dcc0d99ebd24988954fe094cf59ed76c004781f6',
    'libmumps-dmo.dll':'c41e37c2d5453d3180f2744ed4b43cce3f7818ff3f9a582e5f14b349e9c5569e',
    'libscalapack.dll':'ed373cec36a2f6747807de3bb36c923fa78d172f89234ce6df9a103d3675c105',
}
S, H = 'Sandybridge', 'Haswell'
THREADS = ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','GOTO_NUM_THREADS','OMP_NUM_THREADS')
OUT = ROOT/'validation/windows-dispatch'


def plan(slot):
    require(slot in (1,2,3,4), 'Unexpected job')
    block = [('auto',None),('fixed',S),('forced',H)]
    if slot%2==0:
        block.reverse()
    singles = [(k+str(n),v,v,False,False) for n,group in [(1,block),(2,block[::-1])] for k,v in group]
    tcp = [('no-shm-fixed',S,S,False,True),('no-shm-forced',H,H,False,True)]
    split = [('rank-'+key,a,b,True,False) for key,a,b in
             [('SS',S,S),('SH',S,H),('HH',H,H),('HS',H,S)]]
    return singles+(tcp+split if slot<3 else split[::-1]+tcp[::-1])


def command(mpi, binary, trial, inherited):
    _,root,worker,split,tcp = trial
    env={k:v for k,v in inherited.items() if not k.upper().startswith(
         ('BESLE_', 'OPENBLAS_', 'MSMPI_', 'GFORTRAN_'))}
    env.update({k:'1' for k in THREADS})
    env.update(BESLE_MAX_STEPS='1',MSMPI_PROGRESS_SPIN_LIMIT='16',OPENBLAS_VERBOSE='2')
    if tcp:
        env['MSMPI_DISABLE_SHM']='1'
    cmd=[str(mpi)]
    if split:
        for i,core in enumerate((root,worker)):
            if i:
                cmd.append(':')
            cmd.extend(['-n','1','-env','OPENBLAS_CORETYPE',core,str(binary)])
    else:
        require(root==worker, 'Mixed kernel in single launch')
        if root:
            env['OPENBLAS_CORETYPE']=root
        cmd.extend(['-n','2',str(binary)])
    return cmd,env


def inspect(log,params,trial,code,vtk):
    _,root,worker,_,_=trial
    cores=re.findall(r'\bCore:\s*([\w-]+)',log)
    observed=re.findall(r'OPENBLAS_CORETYPE:\s*(\S+)',params)
    need = (len(cores)==2 and len(set(cores))==1 if not root else
            Counter(cores)==Counter([root,worker]))
    paired = need and observed==[root or 'automatic']
    entered = ('-- Call package for solution.' in log and
               'MUMPS out-of-core (ICNTL(22)): 1' in log and
               re.search(r'Size:\s*N\s*=\s*4320\s+NZ\s*=\s*2382336\b',log) is not None)
    ready = (paired and entered and 'Steps scheduled: 1' in params and
             'Active MPI processes: 2' in params and 'Active MPI processes: 2' in log and
             log.count('DRM mass ordered solve, n=432 region=')==10)
    complete = (code==0 and ready and vtk==['Results_1.vtk'] and 'TOTAL PROCESSING TIME' in log and
                re.findall(r'STEP :\s*(\d+)',log)==['1'] and 'Stress recovery: balanced DGESV' in log and
                not re.search(r'MUMPS ERROR|BESLE ABORTED|Message truncated|job aborted',log))
    crash = (code!=0 and ready and not vtk and 'job aborted' in log.lower() and
             '0xc0000005' in log.lower() and 'TOTAL PROCESSING TIME' not in log and
             'MUMPS INFOG(18,19,21,22)' not in log)
    ranks = re.findall(r'\[(\d+)\] process exited without calling finalize',log)
    state = 'complete' if complete else ('access-violation' if crash else 'incomplete')
    return dict(state=state,exit=code,cores=cores,root_setting=observed,paired=paired,
                reached_solve=entered,exited_ranks=ranks,vtk=vtk)


def events(start,ids):
    # Retain only module and exception metadata from the monitored BESLE ranks.
    if not ids:
        return []
    script = r"""
    $since=[DateTimeOffset]::FromUnixTimeSeconds(START_TIME).LocalDateTime
    $items=Get-WinEvent -FilterHashtable @{LogName='Application';Id=1000;StartTime=$since} -ErrorAction SilentlyContinue
    $rows=@()
    foreach ($item in $items) {
        $data=@{}
        foreach ($node in ([xml]$item.ToXml()).Event.EventData.Data) { $data[$node.Name]=$node.'#text' }
        if ($data.AppName -ne 'BESLE.exe') { continue }
        $number=[int]$data.ProcessId
        if ($number -notin @(RANK_IDS)) { continue }
        $rows+=@([pscustomobject]@{pid=$number;module=$data.ModuleName;code=$data.ExceptionCode;
                                   version=$data.ModuleVersion;utc=$item.TimeCreated.ToUniversalTime().ToString('o')})
    }
    ConvertTo-Json -InputObject $rows -Compress
    """.replace('START_TIME',str(int(start))).replace('RANK_IDS',','.join(str(int(k)) for k in ids))
    try:
        p=subprocess.run(['powershell.exe','-NoProfile','-NonInteractive','-Command',script],
                         capture_output=True,timeout=30)
        return json.loads(p.stdout) if not p.returncode else None
    except (OSError,ValueError,subprocess.TimeoutExpired):
        return None


def verify_install(app):
    require(BUILD in (app/'VERSION').read_text(),'Wrong build')
    for name,sha in {**INPUTS,**LIBS,'BESLE.exe':ENGINE}.items():
        require(digest(app/name)==sha, 'File integrity '+name)


def main():
    from phase4 import WIN, monitor, mpi
    require(WIN and os.getenv('HOST_KIND')=='github-hosted' and os.getenv('GITHUB_ACTIONS')=='true'
            and os.getenv('GITHUB_REPOSITORY')=='FelipeR1212/BESLE_v2.0'
            and os.getenv('GITHUB_REF')=='refs/heads/feature/windows-2.1.1'
            and os.getenv('CHECKED_ISA')=='AVX2+FMA', 'Restricted to compatible disposable workers')
    slot=int(os.environ['SLOT'])
    trials=plan(slot)
    app=Path(os.environ['ProgramFiles'])/'BESLE/2.1.1'
    setup=ROOT/'package/dist/BESLE-2.1.1-Windows-x64-Setup.exe'
    require(not app.exists() and digest(setup)==SETUP,'Installer or host mismatch')
    subprocess.run([setup,'/VERYSILENT','/SUPPRESSMSGBOXES','/NORESTART'],timeout=240,check=True)
    verify_install(app)
    binary=app/'BESLE.exe'
    OUT.mkdir(parents=True,exist_ok=False)
    host=inventory(binary,True)
    host.update(trial=slot,installed=BUILD,setup=SETUP,isa=os.environ['CHECKED_ISA'],
                run=os.environ['GITHUB_RUN_ID'],image=os.getenv('ImageVersion'),inputs=INPUTS)
    write(OUT/'host.json',host)
    files={name:(app/name).read_bytes() for name in INPUTS}
    records={}
    started=time.time()
    pids=set()
    for trial in trials:
        name=trial[0]
        folder=OUT/name
        prepare(folder,files)
        cmd,env=command(mpi,binary,trial,os.environ)
        env['PATH']=str(mpi.parent)+os.pathsep+env['PATH']
        write(folder/'command.json',cmd)
        t=time.time()
        runtime=monitor(cmd,folder,env,folder,binary,90)
        pids.update(runtime['rank_modules'])
        log=(folder/'BESLE.log').read_text(errors='replace')
        f=folder/'Results/run_parameters.txt'
        vtk=sorted(p.name for p in f.parent.glob('*.vtk'))
        result=inspect(log,f.read_text() if f.is_file() else '',trial,runtime['exit'],vtk)
        result.update(start=t,end=time.time(),ranks=len(runtime['rank_modules']),
                      workfiles={p.name:dict(size=p.stat().st_size,sha256=digest(p))
                                 for p in (folder/'OOC').iterdir() if p.is_file()})
        records[name]=result
        write(OUT/'observed.json',records)
        print(name,result['cores'],result['state'],runtime['exit'],result['ranks'],flush=True)
    verify_install(app)
    write(OUT/'events.json',events(started,pids))
    for name,r in records.items():
        if r['state']=='complete' and records['fixed1']['state']=='complete':
            r['comparison']=compare(OUT/'fixed1/Results',OUT/name/'Results',1)
    write(OUT/'results.json',records)
    with Path(os.environ['GITHUB_STEP_SUMMARY']).open('a',encoding='utf8') as f:
        print('|Control|Observed kernels|State|VTK vs fixed|',file=f)
        print('|---|---|---|---|',file=f)
        for k,r in records.items():
            print('|',k,'|',', '.join(r['cores']),'|',r['state'],'|',
                  r.get('comparison',{}).get('status','missing'),'|',file=f)
    require(all(v['state']=='complete' and v['ranks']==2 and v.get('comparison',{}).get('status')=='passed'
                for v in records.values()),'Diagnostic failed. See results.json for every separate decision.')


if __name__=='__main__':
    main()
