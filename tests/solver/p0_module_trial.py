"""Disposable P0 postprocessor cross-over. Never invoked by the release workflow."""
import json
import os
from pathlib import Path
import re
import shutil

from phase4 import ENV, mpi, monitor, write
from p0_runtime_trial import (ROOT, REPO, OUT, TEMP, PINS, FILES, SETUPS, collect, require, sha)


def execute(label, source, local, host, method, system):
    dest, folder = OUT/label, TEMP/label
    folder.mkdir()
    dest.mkdir()
    exe = folder/'BESLE.exe'
    env = ENV.copy()
    for k in ('BESLE_LOCAL_SHARED_CPU', 'BESLE_FRONT_AUDIT'):
        env.pop(k, None)
    env['PATH'] = os.pathsep.join(map(str, (system, system.parent, system/'Wbem', mpi.parent)))
    if method == 'legacy':
        env['BESLE_STRESS_RECOVERY'] = 'legacy'
    # Retain one identical set of packaged DLLs even for the older executable.
    deps = {n:h for n,h in PINS['now']['files'].items() if n.endswith('.dll')}
    for name, digest in deps.items():
        shutil.copyfile(TEMP/'now'/name, folder/name)
        require(sha(folder/name) == digest, name)
    shutil.copyfile(source, exe)
    digest = sha(exe)
    require(sha(source) == digest, label)
    for name in ('OOC', 'Results', 'Mesh/Box', 'Material/Data/Isotropic'):
        (dest/name).mkdir(parents=True)
    for name, expected in FILES.items():
        shutil.copyfile(TEMP/'now'/name, dest/name)
        require(sha(dest/name) == expected, name)
    print('Starting', label, digest, flush=True)
    r = monitor([mpi,'-n','2',exe], dest, env, dest, exe, 720, tracked=set(deps) | {'msmpi.dll'})
    log = (dest/'BESLE.log').read_text(errors='replace')
    cores = re.findall(r'\bCore:\s*([\w-]+)', log)
    require(r['exit'] == 0 and len(r['rank_modules']) == 2 and len(cores) == 2 and cores[0] == cores[1],
            'Execution or kernel ' + label)
    loaded = []
    for paths in r['rank_modules'].values():
        names = []
        for path in paths:
            name = Path(path).name.lower()
            names.append(name)
            expected = (system if name == 'msmpi.dll' else folder)/name
            require(Path(path).resolve() == expected.resolve() and
                    r['modules'][path]['sha256'] == sha(expected), 'Loaded DLL ' + name)
        require({'libgfortran-5.dll','msmpi.dll','libopenblas.dll'}.issubset(names), 'Missing trace')
        loaded.append(sorted(names))
    require(loaded[0] == loaded[1], 'Rank disagreement')
    require('TOTAL PROCESSING TIME' in log and 'MUMPS ERROR' not in log and 'BESLE ABORTED' not in log
            and [int(n) for n in re.findall(r'STEP :\s*(\d+)', log)] == list(range(1,201)), 'Steps')
    if local == 'now':
        title = 'legacy inverse' if method == 'legacy' else 'balanced DGESV'
        require('Stress recovery: ' + title in log, 'Recovery')
    require(log.count('DRM mass ordered solve, n=432 region=') == (10 if host == 'now' else 0), 'Mass')
    hashes = {p.name:sha(p) for p in (dest/'Results').glob('*.vtk')}
    require(set(hashes) == {f'Results_{k}.vtk' for k in range(1,201)}, 'VTK coverage')
    require(all(sha(folder/n) == h for n,h in deps.items()) and sha(exe) == digest, 'Binary changed')
    print('Finished', label, cores[0], r['seconds'], flush=True)
    return dict(binary=digest, local=local, host=host, method=method, loaded=loaded[0],
                kernel=cores[0], hashes=hashes)


def main():
    group = os.environ.get('TRIAL')
    require(group in ('past','now') and os.name == 'nt' and os.getenv('GITHUB_ACTIONS') == 'true'
            and os.getenv('HOST_KIND') == 'github-hosted' and os.getenv('GITHUB_REPOSITORY') == REPO and
            ROOT == Path.cwd(), 'Only the disposable runner')
    TEMP.mkdir()
    app = Path(os.environ['ProgramFiles'])/'BESLE/2.1.1'
    system = Path(os.environ['SystemRoot'])/'System32'
    packages = {k:collect(k,app) for k in ('past','now')}
    require(packages['past']['host']['msmpi'] == packages['now']['host']['msmpi'], 'MPI changed')
    report = dict(group=group, packages=packages, cases={})
    write(OUT/'report.json', report)
    for label, source, local, host, method in [
            ('shipped-past', TEMP/'past/besle.exe','past','past','inverse'),
            ('shipped-now', TEMP/'now/besle.exe','now','now','balanced'),
            ('original-fast', ROOT/'modules-trial/original-fast.exe','past',group,'inverse'),
            ('original-strict', ROOT/'modules-trial/original-strict.exe','past',group,'inverse'),
            ('current-inverse', ROOT/'modules-trial/current.exe','now',group,'legacy'),
            ('current-balanced', ROOT/'modules-trial/current.exe','now',group,'balanced')]:
        report['cases'][label] = execute(label, source, local, host, method, system)
        write(OUT/'report.json', report)
    require(len({c['kernel'] for c in report['cases'].values()}) == 1, 'BLAS changed')
    require(len({tuple(c['loaded']) for c in report['cases'].values()}) == 1, 'DLL list changed')


if __name__ == '__main__':
    main()
