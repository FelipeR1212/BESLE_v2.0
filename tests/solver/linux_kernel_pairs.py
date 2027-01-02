"""Hold the host, binaries and input fixed while varying Linux OpenBLAS dispatch.

Collect the two 200-step migration comparisons separately. Preserve every
default decision even when replay is exact. The third, one-step trial checks
the fixed Sandybridge control used in the regular solver workflow.
"""
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess

from check_profiles import check
from phase4 import monitor, mpi
from runtime_inventory import inventory
from strict_project import OLD, ROOT, digest, execute, migrate, require, write

OUT = ROOT / 'validation/linux-pairs'
CASE = 'auto-blas'


def selection(slot, native, flags):
    require(slot in (1, 2, 3) and {'avx', 'avx2', 'fma'} <= set(flags), 'Ineligible CPU')
    require(re.fullmatch(r'[a-zA-Z0-9_-]+', native), 'Invalid automatic kernel')
    # Never request an AVX-512 kernel. Observe automatic selection in BESLE.
    other = 'Sandybridge' if native == 'Zen' else 'Zen'
    paths = [('auto', None, 200), ('alternate', other, 200)]
    if slot == 2:
        paths.reverse()
    return paths + [('fixed', 'Sandybridge', 1)]


def settings(env, request):
    require('OPENBLAS_CORETYPE' not in env and request in (None, 'Zen', 'Sandybridge'),
            'Unexpected environment or dispatch request')
    return dict(env) if request is None else dict(env, OPENBLAS_CORETYPE=request)


def observation(request):
    def capture(cmd, folder, env, executable):
        child = settings(env, request)
        r = monitor(cmd, folder, child, folder, executable, 900)
        require(r['exit'] == 0 and 'timeout' not in r and len(r['rank_modules']) == 2,
                'Incomplete MPI run')
    return capture


def run():
    require(platform.system() == 'Linux' and platform.machine() == 'x86_64' and
            os.getenv('HOST_KIND') == 'github-hosted' and os.getenv('GITHUB_ACTIONS') == 'true' and
            os.getenv('GITHUB_REPOSITORY') == 'FelipeR1212/BESLE_v2.0' and
            os.getenv('GITHUB_REF') == 'refs/heads/feature/windows-2.1.1', 'Hosted Linux test only')
    slot = int(os.environ['SLOT'])
    old = subprocess.check_output(['git','-C','reference-phase2','rev-parse','HEAD'],text=True).strip()
    require(old == OLD, 'Incorrect strict reference')
    OUT.mkdir(parents=True,exist_ok=False)
    current = ROOT/'build/bin/BESLE'
    previous = ROOT/'build-phase2-strict/bin/BESLE'
    for folder, mode, n, label in [('build','strict',22,'after'),('build-phase2-strict','baseline-strict',20,'before')]:
        check(ROOT/folder,mode,n)
        shutil.copyfile(ROOT/folder/'compile_commands.json',OUT/(label+'.json'))
    flags = set.intersection(*(set(line.split(':',1)[1].split()) for line in
                               Path('/proc/cpuinfo').read_text().splitlines() if line.startswith('flags')))
    host = inventory(current,False)
    host.update(slot=slot,source=OLD,previous=digest(previous),flags=sorted(flags),run=os.environ['GITHUB_RUN_ID'])
    write(OUT/'host.json',host)
    # This first step is an independent observation in the new executable.
    probe = execute(OUT/'probe',current,mpi,CASE,'current',1,observation(None))
    native = probe['kernel']
    order = selection(slot,native,flags)
    write(OUT/'plan.json',dict(probe=probe,order=order))
    print('CPU',host['cpu'],'automatic',native,'order',order,flush=True)
    results = {}
    for name, request, length in order:
        dest = OUT/name
        capture = observation(request)
        expected = request or native
        before = execute(dest/'reference',previous,mpi,CASE,'reference',length,capture)
        require(before['kernel'] == expected, 'Requested kernel was not selected')
        report = migrate(dest/'reference',dest/'migration',current,mpi,CASE,length,capture)
        require(report['runs']['reference']==before and report['solver']==host['binary']['sha256']
                and digest(previous)==host['previous'], 'Changed inputs or binaries')
        results[name] = dict(kernel=expected,steps=length,checks=report['checks'])
        write(OUT/'checks.json',results)
        print(name,results[name],flush=True)
    require(probe['vtk']['Results_1.vtk'] ==
            json.loads((OUT/'auto/migration/migration.json').read_bytes())
            ['runs']['current']['vtk']['Results_1.vtk'],'Automatic first step changed')
    with Path(os.environ['GITHUB_STEP_SUMMARY']).open('a',encoding='utf8') as stream:
        print('|Kernel|Steps|Replay|Default migration|Default excesses|',file=stream)
        print('|---|---|---|---|---|',file=stream)
        for item in results.values():
            a,b = item['checks']['replay'],item['checks']['current']
            print('|',item['kernel'],'|',item['steps'],'|',a['status'],'|',b['status'],'|',b['violations'],'|',file=stream)
    # Report a red job if either decision failed. The artifact survives.
    require(all(result['status']=='passed' for row in results.values()
                for result in row['checks'].values()), 'Migration or replay outside the existing limits')


if __name__ == '__main__':
    run()
