"""Four isolated Linux builds for the single-region P1/P2 postprocessing checks."""
import os
import platform
from pathlib import Path
import shutil

from p2_native import (OUT, ROOT, UPSTREAM, CASES, CFG, info, digest, write, original,
                       compile_reference, execute)

MODES = ('baseline','clamp','normals','both')


def once(text, a, b):
    if text.count(a)!=1 or text.count(b)!=1:
        raise ValueError('Missing or ambiguous subroutine')
    return text.index(a), text.index(b)+len(b)


def variant(src, new, dest, mode):
    if mode not in MODES:
        raise ValueError('Unknown isolation build')
    shutil.copytree(src,dest)
    if mode in ('clamp','both'):
        # 2.0.1 keeps an extra element index in column 3. Its first neighbour
        # is stored at k+3, whereas the Windows source uses k+2.
        filename = 'Global_functions.f90'
        a = '\nSUBROUTINE connectivity_plot_disp(Field)'
        b = '\nEND SUBROUTINE connectivity_plot_disp'
        old = (src/filename).read_text()
        now = (new/filename).read_text()
        i,j = once(old,a,b)
        l,r = once(now,a,b)
        routine = now[l:r]
        if routine.count('nodes_conectivity(i,k+2)')!=3:
            raise ValueError('Unexpected connectivity format')
        routine = routine.replace('nodes_conectivity(i,k+2)','nodes_conectivity(i,k+3)')
        (dest/filename).write_text(old[:i]+routine+old[j:])
    if mode in ('normals','both'):
        # All cases here are single-region static. Preserve the original
        # calculation of n and change only the final orientation rule.
        filename = 'Response_D_T.f90'
        old = (src/filename).read_text()
        i,j = once(old,'    ! Projection of d over Normal_face','\nEND SUBROUTINE Normal_vector')
        rule = '    IF (DOT_PRODUCT(n,Nf)<0.d0) n=-n'
        if rule not in (new/filename).read_text().splitlines():
            raise ValueError('Unexpected orientation rule')
        (dest/filename).write_text(old[:i]+rule+'\n\nEND SUBROUTINE Normal_vector'+old[j:])
    return {p.name:digest(p) for p in sorted(dest.glob('*.f90'))}


def main():
    if os.environ.get('GITHUB_ACTIONS')!='true' or Path.cwd()!=ROOT:
        raise SystemExit('Disposable checkout required')
    OUT.mkdir()
    settings = {k:'1' for k in ('OPENBLAS_NUM_THREADS','GOTO_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')}
    env = os.environ.copy()
    env.update(settings)
    for k in ('BESLE_STRESS_RECOVERY','BESLE_DRM_MASS','BESLE_MAX_STEPS','OPENBLAS_CORETYPE'):
        env.pop(k,None)
    write(OUT/'host.json',dict(system=platform.platform(),commit=info(['git','rev-parse','HEAD']),
        threads=settings,source=UPSTREAM,mpi=info(['mpirun','--version']),compiler=info(['mpifort','--version']),
        packages=info(['dpkg-query','-W','libmumps-dev','libscalapack-openmpi-dev','libopenblas-dev']),
        fixtures={f:digest(CFG/f) for f in [c+'.nml' for c in CASES]+['Model.dat','Iso_nu03.dat']}))
    src = original()
    records,versions = {},{}
    for mode in MODES:
        folder = ROOT/('source-'+mode)
        versions[mode] = variant(src,ROOT/'BESLE_ROOT/src',folder,mode)
        write(OUT/'variants.json',versions)
        execute(mode,compile_reference(folder,mode),False,env,records)
    if not all(v['complete'] for v in records.values()):
        raise SystemExit('Incomplete runs')

if __name__=='__main__':
    main()
