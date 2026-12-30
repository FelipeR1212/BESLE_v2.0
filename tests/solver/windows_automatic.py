"""Exercise the optional automatic launcher with the installed Standard profile.

Only run in a fresh disposable hosted job. The Quick diagnostic deliberately
inherits a kernel. Each subsequent configured run must preserve the preceding
output in history, including any incomplete Quick run.
"""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from acceptance import compare
from runtime_inventory import inventory
from strict_project import ROOT, digest, require, write
from windows_dispatch import BUILD, ENGINE, H, INPUTS, LIBS, S, SETUP, verify_install

OUT = ROOT/'validation/windows-automatic'
HELPER = ROOT/'tools/run-automatic.cmd'
ORIGINAL = 'run-this-simulation.cmd'
LAUNCHER = '38923f75a69fe84b3a4b443ae91e1edb365c48f4eefa84b34adcde0eeb7bfa38'
MODES = ('inherited','automatic','clean','reproducible')


def invoke(cmd, folder, env, log, timeout):
    with log.open('wb') as stream:
        p=subprocess.run(cmd,cwd=folder,env=env,stdin=subprocess.DEVNULL,stdout=stream,
                         stderr=subprocess.STDOUT,timeout=timeout)
    return p.returncode


def snapshot(folder):
    files=[folder/name for name in ('BESLE-used.nml','BESLE.log')]
    for d in ('Results','OOC'):
        files.extend(p for p in (folder/d).rglob('*') if p.is_file())
    return {p.relative_to(folder).as_posix():digest(p) for p in files}


def verify_history(folder,saved):
    history=folder/'history'
    groups=sorted(p for p in history.iterdir() if p.is_dir()) if history.exists() else []
    require(len(groups)==len(saved),'Missing or extra history folder')
    for path,old in zip(groups,saved):
        require(snapshot(path)==old, 'History mismatch '+path.name)
    return [p.name for p in groups]


def quick_failure(log):
    require('Call package for solution.' in log and 'TOTAL PROCESSING TIME' not in log and
            'job aborted' in log.lower() and '[1] process exited without calling finalize' in log,
            'Unexpected diagnostic termination')
    signal=re.search(r'\bexit code (0xc0000005|0xc0000409)\b',log,re.I)
    if signal:
        return signal[1].lower()
    require('SIGSEGV' in log and 'Segmentation fault' in log,'Unclassified diagnostic failure')
    return 'SIGSEGV'


def validate(folder,mode,code):
    quick=mode=='inherited'
    fixed=mode=='reproducible'
    requested=H if quick else S if fixed else 'automatic'
    expected_steps=1 if quick else 200
    results=folder/'Results'
    meta=results/'numerical-profile.json'
    params=(results/'run_parameters.txt').read_text()
    log=(folder/'BESLE.log').read_text(encoding='utf-16',errors='replace')
    cores=re.findall(r'\bCore:\s*([\w-]+)',log)
    values=re.search(r'\bBOX_FACE_2\s*=\s*([^,]+)',params)
    require(values and float(values[1].replace('D','E'))==1.e8 and
            re.findall(r'OPENBLAS_CORETYPE:\s*(\S+)',params)==[requested] and
            re.findall(r'Active MPI processes:\s*(\d+)',params)==['2'] and
            re.findall(r'Steps scheduled:\s*(\d+)',params)==[str(expected_steps)] and
            digest(folder/'BESLE-used.nml')==INPUTS['BESLE.nml'], 'Effective settings')
    require(len(cores)==2 and len(set(cores))==1 and
            (requested=='automatic' or cores[0]==requested),'Observed kernels')
    vtk={p.name for p in results.glob('*.vtk')}
    account=dict(request=requested,observed=cores[0],exit=code,files=len(vtk))
    if code:
        require(quick and not vtk and not meta.exists(), 'Unexpected launcher failure')
        return dict(account,status='failed',signal=quick_failure(log))
    require(vtk=={f'Results_{i}.vtk' for i in range(1,expected_steps+1)} and
            list(map(int,re.findall(r'STEP :\s*(\d+)',log)))==list(range(1,expected_steps+1)) and
            'TOTAL PROCESSING TIME' in log and not re.search(r'MUMPS ERROR|BESLE ABORTED|job aborted',log),
            'Incomplete sequence')
    profile=json.loads(meta.read_bytes())
    require(profile['profile']==('Reproducible' if fixed else 'Standard') and
            profile['observed_kernels']==[cores[0]] and profile['mpi_processes']==2 and
            profile['drm_ordered_solves']==profile['drm_mass_solves']==10 and
            profile['stress_recovery']=='balanced' and profile['executable_sha256'].lower()==ENGINE and
            profile['openblas_sha256'].lower()==LIBS['libopenblas.dll'], 'Profile mismatch')
    return dict(account,status='complete',profile=profile['profile'])


def controls(folder,cmd,env):
    folder.mkdir()
    shutil.copyfile(HELPER,folder/HELPER.name)
    path=folder/'check.cmd'
    path.write_text('@echo off\ncall run-automatic.cmd\nset "code=%errorlevel%"\n'
                    'if not "%OPENBLAS_CORETYPE%"=="Haswell" exit /b 91\nexit /b %code%\n',encoding='ascii')
    missing=invoke([cmd,'/d','/c',path.name],folder,env,OUT/'missing.log',40)
    (folder/'BESLE.nml').write_text('test',encoding='ascii')
    (folder/ORIGINAL).write_text('@echo off\nif defined OPENBLAS_CORETYPE exit /b 92\nexit /b 17\n',
                                 encoding='ascii')
    error=invoke([cmd,'/d','/c',path.name],folder,env,OUT/'error.log',40)
    require((missing,error)==(2,17),'Missing project or exit propagation check failed')
    return dict(missing=missing,forwarded=error)


def exercise(temp,app,slot):
    sys=Path(os.environ['SystemRoot'])/'System32'
    cmd=sys/'cmd.exe'
    ps=sys/'WindowsPowerShell/v1.0/powershell.exe'
    launcher=[ps,'-NoLogo','-NoProfile','-ExecutionPolicy','Bypass','-File',app/'run-besle.ps1','-NoPause']
    env={k:v for k,v in os.environ.items() if not k.upper().startswith(('BESLE_','OPENBLAS_','MSMPI_'))}
    env.update(MSMPI_PROGRESS_SPIN_LIMIT='16',OPENBLAS_CORETYPE=H)
    report=dict(probes=controls(temp/'exit checks',cmd,env),runs={},comparisons={})
    parent=temp/'P0 project with spaces'
    require(invoke(launcher+['-Mode','Create','-OutputRoot',parent],temp,env,OUT/'create.log',90)==0,
            'Project creation failed')
    project,=parent.iterdir()
    shutil.copyfile(HELPER,project/HELPER.name)
    report['helper']=digest(HELPER)
    for name in INPUTS:
        require(digest(project/name)==INPUTS[name], 'Wrong installed input')
        (OUT/name).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(project/name,OUT/name)
    saved=[]
    order=MODES if slot%2 else ('inherited','clean','automatic','reproducible')
    for mode in order:
        dest=OUT/mode
        dest.mkdir()
        child=env.copy()
        if mode=='clean':
            child.pop('OPENBLAS_CORETYPE')
        if mode=='inherited':
            args=launcher+['-Mode','Quick','-ProjectPath',project]
        else:
            file={'automatic':HELPER.name,'clean':ORIGINAL,'reproducible':'run-reproducible.cmd'}[mode]
            args=[cmd,'/d','/c',file]
            shutil.copyfile(project/file,dest/file)
        print('Starting',mode,flush=True)
        code=invoke(args,project,child,dest/'console.log',600)
        write(dest/'launcher.json',dict(mode=mode,exit=code))
        state=snapshot(project)
        for name in state:
            (dest/name).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(project/name,dest/name)
        require(state==snapshot(dest) and digest(project/HELPER.name)==report['helper'] and
                all(digest(project/k)==v for k,v in INPUTS.items()), 'Project changed')
        result=validate(dest,mode,code)
        result.update(inherited=child.get('OPENBLAS_CORETYPE'),history=verify_history(project,saved),sha256=state)
        saved.append(state)
        report['runs'][mode]=result
        write(OUT/'record.json',report)
        print(mode,result['observed'],result['status'],result['files'],flush=True)
    for mode in ('automatic','reproducible'):
        a,b=[OUT/x/'Results' for x in ('clean',mode)]
        result=compare(a,b,200)
        result['identical']=sum(digest(p)==digest(b/p.name) for p in a.glob('*.vtk'))
        report['comparisons'][mode]=result
        print(mode,result,flush=True)
    clean,automatic=[report['runs'][k] for k in ('clean','automatic')]
    require(clean['observed']==automatic['observed'],'Unexpected automatic dispatch')
    return report


def main():
    require(os.name=='nt' and os.getenv('HOST_KIND')=='github-hosted' and os.getenv('GITHUB_ACTIONS')=='true'
            and os.getenv('GITHUB_REPOSITORY')=='FelipeR1212/BESLE_v2.0'
            and os.getenv('GITHUB_REF')=='refs/heads/feature/windows-2.1.1'
            and os.getenv('CHECKED_ISA')=='AVX2+FMA','Compatible disposable hosted worker only')
    slot=int(os.environ['SLOT'])
    app=Path(os.environ['ProgramFiles'])/'BESLE/2.1.1'
    setup=ROOT/'package/dist/BESLE-2.1.1-Windows-x64-Setup.exe'
    require(slot in (1,2,3,4) and not app.exists() and digest(setup)==SETUP,'Installer or host mismatch')
    subprocess.run([setup,'/VERYSILENT','/SUPPRESSMSGBOXES','/NORESTART'],timeout=240,check=True)
    verify_install(app)
    require(digest(app/'run-besle.ps1')==LAUNCHER,'Wrong installed launcher')
    OUT.mkdir(parents=True,exist_ok=False)
    host=inventory(app/'BESLE.exe',True)
    host.update(slot=slot,installed=BUILD,setup=SETUP,run=os.environ['GITHUB_RUN_ID'],launcher=LAUNCHER)
    write(OUT/'host.json',host)
    with TemporaryDirectory() as d:
        report=exercise(Path(d),app,slot)
    verify_install(app)
    require(digest(app/'run-besle.ps1')==LAUNCHER,'Changed launcher')
    write(OUT/'results.json',report)
    with Path(os.environ['GITHUB_STEP_SUMMARY']).open('a',encoding='utf8') as f:
        print('|Launch|Status|Kernel|VTK count|',file=f)
        print('|---|---|---|---|',file=f)
        for name,r in report['runs'].items():
            print('|',name,'|',r['status'],'|',r['observed'],'|',r['files'],'|',file=f)
    # The inherited Quick result is a separate diagnostic. The three full series
    # must all succeed, even when the initial Quick run was incomplete.
    require(all(r['status']=='passed' and r['tokens']==5955000 and r['files']==200
                for r in report['comparisons'].values()),'Full series differ')


if __name__=='__main__':
    main()
