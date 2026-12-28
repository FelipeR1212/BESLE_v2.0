"""P0 runtime controls for temporary package copies on disposable Windows CI."""
import json
import os
from pathlib import Path
import re
import platform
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
ROOT = Path(__file__).resolve().parents[2]
QUIET = ['/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART']
PINS = json.loads(Path(__file__).with_name('p0_runtime_files.json').read_text())
DIFFERENCES = sorted(k for k in PINS['past']['files'] if k.endswith('.dll')
                     and PINS['past']['files'][k] != PINS['now']['files'][k])
OUT = ROOT/'rt-report'
TEMP = ROOT/'rt-scratch'


def sha(path):
    return identity(path)['sha256']


def require(cond, why):
    if not cond:
        raise ValueError(why)


def collect(product, app):
    src = ROOT/product
    setup = src/'dist/BESLE-2.1.1-Windows-x64-Setup.exe'
    config = src/'packaging-tests/runtime-edit/BESLE.nml'
    commit, setup_hash, exe_hash = SETUPS[product]
    spec = PINS[product]
    require(not app.exists() and sha(setup) == setup_hash and sha(config) == FILES['BESLE.nml'],
            'Expected an empty test target and the original package')
    require(sha(src/'packaging/windows/stage/BUNDLED-FILES.sha256') == spec['manifest'], 'Manifest')
    subprocess.run([setup, *QUIET], check=True, timeout=300)
    exe = app/'BESLE.exe'
    uninstaller = app/'unins000.exe'
    require(sha(exe) == exe_hash and commit in (app/'VERSION').read_text()
            and sha(app/'BUNDLED-FILES.sha256') == spec['manifest'], 'Wrong installation')
    remove_hash = sha(uninstaller)
    dest = TEMP/product
    dest.mkdir()
    for name, digest in spec['files'].items():
        require(sha(app/name) == digest, 'Installed file mismatch ' + name)
        shutil.copyfile(app/name, dest/name)
    for name, digest in FILES.items():
        original = config if name == 'BESLE.nml' else app/name
        require(sha(original) == digest, 'Unexpected input ' + name)
        (dest/name).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(original, dest/name)
    user = inventory(exe, True)
    require(sha(exe) == exe_hash and sha(uninstaller) == remove_hash, 'Installation changed')
    subprocess.run([uninstaller, *QUIET], check=True, timeout=180)
    for _ in range(30):
        if not app.exists():
            break
        time.sleep(1)
    require(not app.exists(), 'Incomplete cleanup')
    return dict(version=commit, installer=setup_hash, host=user, removed=True)


def plans(group):
    if group == 'paired':
        # Match the whole dependency set for each binary, then repeat with
        # both historical numerical choices in the current binary.
        for program, old_method in [('past', False), ('now', False), ('now', True)]:
            for package in ('past', 'now'):
                label = ('legacy' if old_method else program)+'-'+package
                yield label, program, package, [], old_method
    else:
        other = 'now' if group == 'past' else 'past'
        yield 'base', group, group, [], False
        for i, lib in enumerate(DIFFERENCES):
            yield f'one-{i}', group, group, [lib], False
        yield 'all', group, other, [], False


def run(label, product, package, flips, legacy, group, prior, system):
    dest, folder = OUT/label, TEMP/label
    folder.mkdir()
    dest.mkdir()
    exe = folder/'BESLE.exe'
    env = ENV.copy()
    env['PATH'] = os.pathsep.join(map(str, (system, system.parent, system/'Wbem', mpi.parent)))
    for k in ('BESLE_LOCAL_SHARED_CPU','BESLE_FRONT_AUDIT'):
        env.pop(k, None)
    if group != 'paired':
        env['OPENBLAS_CORETYPE'] = 'Sandybridge'
    if legacy:
        env.update(BESLE_STRESS_RECOVERY='legacy', BESLE_DRM_MASS='inverse')
    sources = {}
    for name in PINS[product]['files']:
        source = package if name not in flips else ('past' if package == 'now' else 'now')
        if name == 'besle.exe':
            source = product
        shutil.copyfile(TEMP/source/name, folder/name)
        digest = sha(folder/name)
        require(digest == PINS[source]['files'][name], 'Copy verification ' + name)
        sources[name] = digest
    for d in ('OOC', 'Results', 'Mesh/Box', 'Material/Data/Isotropic'):
        (dest/d).mkdir(parents=True)
    for name, expected in FILES.items():
        shutil.copyfile(TEMP/product/name, dest/name)
        require(sha(dest/name) == expected, name)
    print('Starting', label, flush=True)
    track = {k for k in sources if k.endswith('.dll')} | {'msmpi.dll'}
    r = monitor([mpi,'-n','2',exe], dest, env, dest, exe, 690, tracked=track)
    text = (dest/'BESLE.log').read_text(errors='replace')
    cores = re.findall(r'\bCore:\s*([\w-]+)', text)
    require(r['exit'] == 0 and len(r['rank_modules']) == 2 and len(cores) == 2 and cores[0] == cores[1]
            and (group == 'paired' or cores[0] == 'Sandybridge'), 'Execution or kernel ' + label)
    loaded = []
    for paths in r['rank_modules'].values():
        names = []
        for path in paths:
            name = Path(path).name.lower()
            names.append(name)
            location = (system if name == 'msmpi.dll' else folder)/name
            require(Path(path).resolve() == location.resolve() and
                    r['modules'][path]['sha256'] == sha(location), 'Loaded DLL ' + name)
        require({'libgfortran-5.dll','msmpi.dll','libopenblas.dll'}.issubset(names), 'Missing trace')
        loaded.append(sorted(names))
    require(loaded[0] == loaded[1], 'Different rank libraries')
    require('TOTAL PROCESSING TIME' in text and 'MUMPS ERROR' not in text and 'BESLE ABORTED' not in text and
            [int(n) for n in re.findall(r'STEP :\s*(\d+)', text)] == list(range(1,201)), 'Steps')
    if product == 'now':
        method = 'legacy inverse' if legacy else 'balanced DGESV'
        require('Stress recovery: ' + method in text and
                text.count('DRM mass ordered solve, n=') == (0 if legacy else 10), 'Method')
    results = dest/'Results'
    hashes = {p.name:sha(p) for p in results.glob('*.vtk')}
    require(set(hashes) == {f'Results_{k}.vtk' for k in range(1,201)}, 'VTK coverage')
    for name, expected in sources.items():
        require(sha(folder/name) == expected, 'Changed dependency ' + name)
    # Remove redundant CI copies only after checking the complete output set.
    duplicate = next((k for k,v in prior.items() if v['hashes'] == hashes), None)
    if duplicate:
        for name in hashes:
            (results/name).unlink()
    print('Completed', label, cores[0], 'duplicate of', duplicate, flush=True)
    return dict(engine=product, package=package, flipped=flips, legacy=legacy, files=sources,
                loaded=loaded[0], kernel=cores[0], hashes=hashes, duplicate=duplicate)


def main():
    group = os.environ.get('TRIAL')
    require(group in ('paired','past','now') and os.name == 'nt' and os.getenv('GITHUB_ACTIONS') == 'true'
            and os.getenv('HOST_KIND') == 'github-hosted' and os.getenv('GITHUB_REPOSITORY') == REPO and
            ROOT == Path.cwd(), 'Only the disposable runner')
    require(len(DIFFERENCES) == 5, 'Expected five runtime changes')
    OUT.mkdir()
    TEMP.mkdir()
    app = Path(os.environ['ProgramFiles'])/'BESLE/2.1.1'
    system = Path(os.environ['SystemRoot'])/'System32'
    packages = {k:collect(k,app) for k in ('past','now')}
    require(packages['past']['host']['msmpi'] == packages['now']['host']['msmpi'], 'MPI changed')
    report = dict(group=group, packages=packages, differences=DIFFERENCES, cases={})
    write(OUT/'report.json', report)
    for entry in plans(group):
        report['cases'][entry[0]] = run(*entry, group, report['cases'], system)
        write(OUT/'report.json', report)


if __name__ == '__main__':
    main()
