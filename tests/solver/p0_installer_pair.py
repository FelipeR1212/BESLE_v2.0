"""Run two authenticated package versions in sequence on a disposable runner.

Keep the two installed products separate. Do not replace any existing install.
Each temporary run uses the same archived P0 inputs and two MPI ranks.
"""
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

from phase4 import ENV, mpi, monitor, write
from runtime_inventory import identity, inventory

REPO = 'FelipeR1212/BESLE_v2.0'
OLD = 'f338c966fc9357b2915934f80e24dcbf901d646a'
NEW = 'f4357227fb406e251fdd1fa44f313f062b96928c'
SETUPS = {
    'past': (OLD, '95f660517860ca9f92dcda9cc404902fabea0e0f6cf0aa4516fe66b3ce67f8f8',
             '27d3890ac69b0a849f9e52612e99d49fa4294fcf8f27333bf62f8d01f4fb6fac'),
    'now': (NEW, 'ccaac8f6db370adf8df9ef914d32f0166922878d708c22504acb02d4e41d562c',
            'b9f2c66a115379c9e4e17ea732e41ef7420633bfac7b4677cba16cd1bb5bfb54'),
}
FILES = {
    'BESLE.nml': 'd48ca3a24702bdf5378b56ffb375f1cebe861d0c69dfb36954c9020168c33221',
    'Mesh/Box/Transient.dat': 'c300e2e20c144ce14eb0310f7a04ac84d036b131a3499ae03de859521a8bae7c',
    'Material/Data/Isotropic/Material_9.dat': '6aded2af3a8da16987a5ca3b5a1cadf4ff3566f5549523034b4f19b6e6e2df71',
}
BLAS = '4b5cbee2aba54a599a031023dcc0d99ebd24988954fe094cf59ed76c004781f6'
ROOT = Path(__file__).resolve().parents[2]
QUIET = ['/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART']
CASES = {
    'native': {}, 'repeat': {}, 'fixed': {'OPENBLAS_CORETYPE': 'Sandybridge'},
    'legacy': {'BESLE_STRESS_RECOVERY': 'legacy', 'BESLE_DRM_MASS': 'inverse'},
    'stress': {'BESLE_DRM_MASS': 'inverse'}, 'mass': {'BESLE_STRESS_RECOVERY': 'legacy'},
}


def sha(path):
    return identity(path)['sha256']


def require(cond, why):
    if not cond:
        raise ValueError(why)


def series(product, mode, exe, dest, system):
    dest.mkdir()
    for folder in ('OOC', 'Results', 'Mesh/Box', 'Material/Data/Isotropic'):
        (dest/folder).mkdir(parents=True)
    for name, digest in FILES.items():
        source = (ROOT/product/'packaging-tests/runtime-edit' if name == 'BESLE.nml' else exe.parent)/name
        require(sha(source) == digest, 'Input mismatch ' + name)
        shutil.copyfile(source, dest/name)
    env = ENV.copy()
    env['PATH'] = os.pathsep.join(map(str, (system, system.parent, system/'Wbem', mpi.parent)))
    for flag in ('BESLE_LOCAL_SHARED_CPU', 'BESLE_FRONT_AUDIT'):
        env.pop(flag, None)
    env.update(CASES[mode])
    print('Installed run', product, mode, flush=True)
    r = monitor([mpi, '-n', '2', exe], dest, env, dest, exe, 690)
    log = (dest/'BESLE.log').read_text(errors='replace')
    cores = re.findall(r'\bCore:\s*([\w-]+)', log)
    require(r['exit'] == 0 and len(r['rank_modules']) == 2 and len(cores) == 2 and
            cores[0] == cores[1] and ('OPENBLAS_CORETYPE' not in env or cores[0] == env['OPENBLAS_CORETYPE']),
            'Rank or kernel check')
    for modules in r['rank_modules'].values():
        seen = {Path(s).name.lower(): Path(s).resolve() for s in modules}
        require(seen['libopenblas.dll'] == (exe.parent/'libopenblas.dll').resolve() and
                seen['msmpi.dll'] == (system/'msmpi.dll').resolve(), 'DLL mismatch')
    require('TOTAL PROCESSING TIME' in log and 'MUMPS ERROR' not in log and 'BESLE ABORTED' not in log and
            [int(n) for n in re.findall(r'STEP :\s*(\d+)', log)] == list(range(1, 201)), 'Steps')
    if product == 'now':
        stress = 'legacy inverse' if mode in ('legacy', 'mass') else 'balanced DGESV'
        count = 0 if mode in ('legacy', 'stress') else 10
        require('Stress recovery: ' + stress in log and log.count('DRM mass ordered solve, n=') == count,
                'Unexpected numerical method')
    files = {p.name: sha(p) for p in (dest/'Results').glob('*.vtk')}
    require(set(files) == {f'Results_{n}.vtk' for n in range(1, 201)}, 'VTK list')
    return dict(kernel=cores[0], hashes=files, seconds=r['seconds'])


def experiment(product, app, system, order):
    exe = app/'BESLE.exe'
    uninstaller = app/'unins000.exe'
    commit, setup_hash, engine_hash = SETUPS[product]
    setup = ROOT/product/'dist/BESLE-2.1.1-Windows-x64-Setup.exe'
    require(not app.exists() and sha(setup) == setup_hash, 'Not a clean runner or wrong setup')
    out = ROOT/'pairs'/product
    out.mkdir(parents=True)
    subprocess.run([setup, *QUIET], check=True, timeout=300)
    require(sha(exe) == engine_hash and commit in (app/'VERSION').read_text() and
            sha(app/'libopenblas.dll') == BLAS, 'Installed package mismatch')
    remove_hash = sha(uninstaller)
    report = dict(version=commit, setup=setup_hash, host=inventory(exe, True), order=order,
                  cases={}, removed=False)
    write(out/'report.json', report)
    try:
        for mode in CASES:
            if product == 'past' and mode in ('legacy', 'stress', 'mass'):
                continue
            report['cases'][mode] = series(product, mode, exe, out/mode, system)
            write(out/'report.json', report)
    finally:
        require(sha(uninstaller) == remove_hash and sha(exe) == engine_hash, 'Changed installation')
        subprocess.run([uninstaller, *QUIET], check=True, timeout=180)
        for _ in range(30):
            if not app.exists():
                break
            time.sleep(1)
        require(not app.exists(), 'Uninstall incomplete')
        report['removed'] = True
        write(out/'report.json', report)


def main():
    require(os.name == 'nt' and os.getenv('GITHUB_ACTIONS') == 'true' and
            os.getenv('HOST_KIND') == 'github-hosted' and os.getenv('GITHUB_REPOSITORY') == REPO
            and Path.cwd() == ROOT, 'Disposable Windows runner required')
    app = Path(os.environ['ProgramFiles'])/'BESLE/2.1.1'
    system = Path(os.environ['SystemRoot'])/'System32'
    order = os.environ['FIRST']
    require(order in SETUPS, 'Unexpected order')
    for product in (order, 'now' if order == 'past' else 'past'):
        experiment(product, app, system, order)


if __name__ == '__main__':
    main()
