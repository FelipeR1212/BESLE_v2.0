"""Run the supplied P1/P2 cube on native Linux 2.0.1 and on Windows 2.1.1.

Linux uses the original solver in a disposable checkout. Only its documented
configuration module is replaced. Windows reads the unmodified test files.
"""
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess as sp
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
CFG = HERE/'config'
OUT = ROOT/'native-evidence'
UPSTREAM = 'de44859070a0bfdbf1e94997a6f443cb6f9e4320'
SOURCES = ('Global_variables Set_parameters Global_functions Input Failure_Analysis '
           'Discretization BC_Module Int_points Fourier_Coefficients DRM Comp_H_G '
           'Vectors_b General_Matrices General_Sparce_Vectors Module_Solver '
           'Response_D_T Response_S_S Homogenization Output BESLE').split()
LINK = '-ldmumps -lmumps_common -lscalapack-openmpi -llapack -lblas -lpthread'.split()
FLAGS = ('-g -O0 -fbounds-check -fopenmp -fimplicit-none -fallow-argument-mismatch '
         '-Waliasing -Wsurprising -fPIC -fno-range-check -O3 -Dintel_ -DALLOW_NON_INIT '
         '-ffree-line-length-none -I/usr/include').split()
CASES = ('P1A','P1B','P2A','P2B')
TARGETS = [(c,2,0) for c in CASES[:2]] + [(c,n,0) for n in (2,4,8) for c in CASES[2:]] + [
    ('P2A',2,k) for k in range(1,4)]
MODULE = 'Set_parameters.f90'
MESH = 'Mesh/Custom/Model.dat'
MATERIAL = 'Material/Data/Isotropic/Iso_nu03.dat'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(p,v):
    p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf8')


def mesh(turns):
    lines = (CFG/'Model.dat').read_text().splitlines()
    if turns not in range(4) or len(lines)!=489 or lines[293].split()!=['192','3']:
        raise ValueError('unexpected mesh or angle')
    if not turns:
        return (CFG/'Model.dat').read_bytes()
    for start,end,offset in ((2,100,10.),(294,486,0.)):
        for j in range(start,end):
            x,y,z = map(float, lines[j].split())
            for _ in range(turns):
                y,z = offset-z,y
            lines[j] = ''.join(f'{v if v else 0.:30.15f}' for v in (x,y,z))
    return ('\n'.join(lines)+'\n').encode('ascii')


def setup(case):
    """Translate just the supplied scalar and six-entry fields into Setup."""
    config = (CFG/(case+'.nml')).read_text().splitlines()
    body = ['MODULE Set_parameters','USE Global_variables','CONTAINS','SUBROUTINE Setup']
    if config[0] != '&BESLE_CONFIG' or config[-1]!='/' or case not in CASES:
        raise ValueError(case)
    for line in config[1:-1]:
        name,v = [s.strip() for s in line.split('=',1)]
        if name == 'mpi_processes':
            continue
        if name.startswith('box_face_'):
            if len(v.split(',')) != 6:
                raise ValueError(line)
            v = '(/'+v+'/)'
        body.append('    '+name+' = '+v)
    return '\n'.join(body+['END SUBROUTINE Setup','END MODULE Set_parameters',''])


def info(cmd, cwd=ROOT):
    return sp.check_output(cmd,cwd=cwd,text=True,stderr=sp.STDOUT).strip()


def original():
    base = ROOT/'upstream'
    if info(['git','rev-parse','HEAD'],base)!=UPSTREAM:
        raise ValueError('base commit')
    sp.run(['git','apply','--whitespace=nowarn',str(HERE/'p2_upstream.patch')],cwd=base,check=True)
    src = base/'BESLE_ROOT/src'
    actual = {p.name:digest(p) for p in sorted(src.glob('*.f90'))}
    if actual != json.loads((HERE/'p2_upstream.json').read_text()):
        raise ValueError('source mismatch')
    write(OUT/'sources.json',actual)
    return src


def compile_reference(src,mode):
    dest = OUT/mode
    flags = FLAGS + (['-ffast-math'] if mode=='original' else ['-fno-fast-math','-ffp-contract=off'])
    dest.mkdir()
    build = ROOT/('compile-'+mode)
    build.mkdir()
    programs = {}
    commands = []
    def command(argv):
        commands.append([str(t) for t in argv])
        write(dest/'commands.json',commands)
        with (dest/'build.log').open('ab') as log:
            r = sp.run(argv,cwd=build,stdout=log,stderr=sp.STDOUT)
        if r.returncode:
            print((dest/'build.log').read_text(errors='replace')[-2500:])
            r.check_returncode()
    for case in CASES:
        module = build/MODULE
        module.write_text(setup(case),encoding='ascii')
        shutil.copyfile(module,dest/(case+'.f90'))
        if case==CASES[0]:
            files = [module if name=='Set_parameters' else src/(name+'.f90') for name in SOURCES]
        else:
            files = [module]
        command(['mpifort',*flags,'-c',*files])
        prog = build/case
        command(['mpifort',*flags,'-o',prog,*[n+'.o' for n in SOURCES],*LINK])
        programs[case] = prog
    (dest/'ldd.txt').write_text(info(['ldd',programs['P2A']])+'\n')
    return programs


def execute(mode, programs, windows, env, records):
    for case,n,turns in TARGETS:
        label = f'{mode}/{case}-n{n}-r{90*turns}'
        print(label,flush=True)
        work = OUT/label
        for folder in ('Mesh/Custom','Material/Data/Isotropic','OOC','Results'):
            (work/folder).mkdir(parents=True)
        (work/MESH).write_bytes(mesh(turns))
        shutil.copyfile(CFG/'Iso_nu03.dat',work/MATERIAL)
        raw = (CFG/(case+'.nml')).read_text().replace('mpi_processes = 2',f'mpi_processes = {n}')
        if windows:
            (work/'BESLE.nml').write_text(raw,encoding='ascii')
            start = [str(Path(os.environ['ProgramFiles'])/'Microsoft MPI/Bin/mpiexec.exe'),'-n',str(n)]
        else:
            start = ['mpirun','--oversubscribe','--bind-to','none','-np',str(n)]
        cmd = [*start,str(programs[case])]
        log = work/'BESLE.log'
        with log.open('wb') as s:
            r = sp.run(cmd,cwd=work,env=env,stdout=s,stderr=sp.STDOUT,timeout=160)
        text = log.read_text(errors='replace')
        files = sorted((work/'Results').glob('*.vtk'))
        ok = r.returncode==0 and 'TOTAL PROCESSING TIME' in text and 'MUMPS ERROR' not in text
        ok = ok and [p.name for p in files]==['Results.vtk']
        records[label] = dict(case=case,ranks=n,turns=turns,command=cmd,binary=digest(programs[case]),
                              exit=r.returncode,complete=ok,mesh=digest(work/MESH),material=digest(work/MATERIAL),
                              vtk=[digest(p) for p in files])
        write(OUT/'report.json',records)
        if not ok:
            print(text[-950:],flush=True)


def main():
    if os.environ.get('GITHUB_ACTIONS')!='true' or Path.cwd()!=ROOT:
        raise SystemExit('Use a disposable CI checkout')
    OUT.mkdir()
    w = sys.platform=='win32'
    env = os.environ.copy()
    settings = {k:'1' for k in ('OPENBLAS_NUM_THREADS','GOTO_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')}
    env.update(settings)
    for key in ['BESLE_STRESS_RECOVERY','BESLE_DRM_MASS','BESLE_MAX_STEPS','OPENBLAS_CORETYPE']:
        env.pop(key,None)
    host = dict(system=platform.platform(),commit=info(['git','rev-parse','HEAD']),threads=settings,
                source=UPSTREAM if not w else None,fixtures={f:digest(CFG/f) for f in
                [c+'.nml' for c in CASES]+['Model.dat','Iso_nu03.dat']})
    records = {}
    if w:
        env['PATH'] = os.environ['LAB_UCRT']+os.pathsep+env['PATH']
        env['MSMPI_PROGRESS_SPIN_LIMIT'] = '16'
        prog = ROOT/'build/bin/BESLE.exe'
        host['openblas'] = digest(Path(os.environ['LAB_UCRT'])/'libopenblas.dll')
        shutil.copyfile(ROOT/'build/compile_commands.json',OUT/'compile_commands.json')
        write(OUT/'host.json',host)
        execute('windows',{c:prog for c in CASES},True,env,records)
    else:
        host.update(compiler=info(['mpifort','--version']),mpi=info(['mpirun','--version']),
                    packages=info(['dpkg-query','-W','libmumps-dev','libscalapack-openmpi-dev','libopenblas-dev']))
        write(OUT/'host.json',host)
        src = original()
        for mode in ('original','strict'):
            execute(mode,compile_reference(src,mode),False,env,records)
    if not all(r['complete'] for r in records.values()):
        raise SystemExit('Incomplete runs, inspect the logs')


if __name__=='__main__':
    main()
