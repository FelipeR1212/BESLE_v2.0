"""Measure the published Windows 2.1.0-rc1 and the installed 7d413db test build.

Disposable hosted Windows runners only. Both products get the original
18-key P0 namelist. Use the old near-zero-density approximation as a P2
control only. Save every failed attempt. This job collects evidence and
never changes the numerical gate or promotes a release.
"""
from argparse import ArgumentParser
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from acceptance import compare, TOLERANCE
from installed_p0 import DATA, ROOT, SOURCE, RANKS, config, invoke, require, write
from p2_sampling import sample
from runtime_inventory import identity, inventory

FIX = Path(__file__).resolve().parent / 'config'
OUTPUT = ROOT / 'validation/guide'
BUILDS = {
    'published': ('2.1.0', 'published', 'a6623dea9f543cd10ec8342e24b40e0e0fe5bba829d86601a1481d870b84f7cf',
                  'a960a1b7d3021c1f6bd8897bfd91cd7bc6492484ba79afc9235e8683bedf4525',
                  '521d642859ab3263111df8286e093d8b82b35f162aa7d2a5fa18fb5376b3c509'),
    'candidate': ('2.1.1', 'candidate/dist', '79b41f50e7e5bdeef829ca225a857be69e630b78c915eb8948fa63bfd2aebe36',
                  '601c0ddac146112e7872448f00ba17f27ca1a7664f8c86e4d3f947fe97835a0d',
                  '38923f75a69fe84b3a4b443ae91e1edb365c48f4eefa84b34adcde0eeb7bfa38')
}
CONTROL = 'transient = 1, time_steps = 1, dt = 1.d-6, density = 1.d-12'
P2_FILES = ('Mesh/Custom/Model.dat', 'Material/Data/Isotropic/Iso_nu03.dat')


def settings(case, n):
    require(n in RANKS, 'Requested rank count')
    if case in ('quick', 'edited'):
        return config((FIX/'legacy.nml').read_text(), n, case == 'quick')
    require(case in ('control', 'P2A', 'P2B'), 'Unknown P2 case')
    raw = (FIX/('P2A.nml' if case == 'P2A' else 'P2B.nml')).read_text()
    if case == 'control':
        raw = raw.replace('transient = 0', CONTROL)
    return raw.replace('mpi_processes = 2', f'mpi_processes = {n}')


def setup():
    require(os.name == 'nt' and os.getenv('GITHUB_ACTIONS') == 'true' and
            os.getenv('HOST_KIND') == 'github-hosted' and
            os.getenv('GITHUB_REPOSITORY') == 'FelipeR1212/BESLE_v2.0' and
            os.getenv('GITHUB_REF') == 'refs/heads/feature/windows-2.1.1', 'Hosted development job only')
    installers, apps = {}, {}
    for key, (version, source, digest, _, _) in BUILDS.items():
        exe = ROOT/source/f'BESLE-{version}-Windows-x64-Setup.exe'
        apps[key] = Path(os.environ['ProgramFiles'])/'BESLE'/version
        require(not apps[key].exists() and identity(exe)['sha256'] == digest, 'Package or host mismatch')
        installers[key] = exe
    for exe in installers.values():
        subprocess.run([exe, '/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART'], check=True, timeout=240)
    hosts = {}
    for key, app in apps.items():
        h = inventory(app/'BESLE.exe', True)
        h.update(launcher=identity(app/'run-besle.ps1'), setup=identity(installers[key]))
        require((h['binary']['sha256'], h['launcher']['sha256']) == BUILDS[key][3:], 'Installed files')
        hosts[key] = h
    require(all(hosts['published'][k] == hosts['candidate'][k] for k in
                ('system', 'cpu', 'mpi', 'msmpi', 'msmpi_version')), 'Different Windows or MPI environment')
    write(OUTPUT/'hosts.json', hosts)
    return apps


def inspect_log(text, n, steps):
    observed = list(map(int, re.findall(r'STEP :\s*(\d+)', text)))
    ranks = re.findall(r'Active MPI processes:\s*(\d+)', text)
    errors = re.findall(r'INFOG\(1\)\s*=\s*(-\d+)', text)
    complete = (observed == list(range(1, steps+1)) and ranks == [str(n)] and
                'TOTAL PROCESSING TIME' in text and not errors and
                not any(s in text for s in ('MUMPS ERROR', 'BESLE ABORTED', 'Message truncated')))
    return dict(steps=len(observed), ranks=ranks, infog1=errors, complete=complete,
                kernels=sorted(set(re.findall(r'\bCore:\s*([\w-]+)', text))))


def trial(key, case, n, project, launcher, shell, env):
    print(key, case, n, flush=True)
    dest = OUTPUT/key/case
    dest.mkdir(parents=True)
    steps = 200 if case == 'edited' else 1
    p0 = case in ('quick', 'edited')
    if not p0:
        for name in P2_FILES:
            (project/name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(FIX/Path(name).name, project/name)
    for name in DATA if p0 else P2_FILES:
        original = SOURCE/name if p0 else FIX/Path(name).name
        require((project/name).read_text() == original.read_text(), 'Mesh or material changed')
        shutil.copyfile(project/name, dest/Path(name).name)
    text = settings(case, n)
    (project/'BESLE.nml').write_text(text, encoding='ascii')
    args = (launcher + ['-Mode', 'Quick', '-ProjectPath', project] if case == 'quick'
            else [shell, '/d', '/c', 'run-this-simulation.cmd'])
    status = 0
    try:
        invoke(args, project, env, dest/'console.log', 3600 if steps == 200 else 300)
    except subprocess.CalledProcessError as e:
        status = e.returncode
    except subprocess.TimeoutExpired:
        status = 'timeout'
    for name in ('BESLE.nml', 'BESLE-used.nml', 'BESLE.log'):
        if (project/name).is_file():
            shutil.copyfile(project/name, dest/name)
    if (project/'Results').is_dir():
        shutil.copytree(project/'Results', dest/'Results')
    log = dest/'BESLE.log'
    run = inspect_log(log.read_text(encoding='utf-16', errors='replace') if log.exists() else '', n, steps)
    vtk = {f.name: identity(f)['sha256'] for f in sorted((dest/'Results').glob('*.vtk'))}
    expected = {f'Results_{s}.vtk' for s in range(1, steps+1)} if p0 else {'Results.vtk'}
    used = dest/'BESLE-used.nml'
    valid = (status == 0 and run['complete'] and set(vtk) == expected and used.is_file()
             and used.read_bytes() == (dest/'BESLE.nml').read_bytes() and used.read_text() == text)
    run.update(exit=status, valid=valid, vtk=vtk, nml=identity(dest/'BESLE.nml')['sha256'])
    if valid and not p0:
        run['face'] = sample((dest/'Results/Results.vtk').read_bytes())
    if valid and case == 'edited':
        history = list((project/'history').glob('*/Results/Results_1.vtk'))
        first = OUTPUT/key/'quick/Results/Results_1.vtk'
        run['history_ok'] = (len(history) == 1 and history[0].read_bytes() == first.read_bytes()
                             and (history[0].parents[1]/'BESLE-used.nml').read_bytes() ==
                             (first.parents[1]/'BESLE-used.nml').read_bytes())
        run['valid'] = run['valid'] and run['history_ok']
    write(dest/'metrics.json', run)
    return run


def run(n):
    OUTPUT.mkdir(parents=True)
    apps = setup()
    sysdir = Path(os.environ['SystemRoot'])/'System32'
    ps = sysdir/'WindowsPowerShell/v1.0'
    env = {k: v for k, v in os.environ.items() if not k.startswith('BESLE_') and
           k not in ('OPENBLAS_CORETYPE', 'OPENBLAS_VERBOSE')}
    env['PATH'] = os.pathsep.join(map(str, (sysdir, sysdir.parent, sysdir/'Wbem', ps)))
    runs, comparisons = {}, {}
    with TemporaryDirectory(prefix='BESLE guide ', dir=os.environ['RUNNER_TEMP']) as tmp:
        projects, launchers = {}, {}
        for key, app in apps.items():
            launchers[key] = [ps/'powershell.exe', '-NoProfile', '-ExecutionPolicy', 'Bypass',
                              '-File', app/'run-besle.ps1', '-NoPause']
            for case in (('control', 'quick') if key == 'published' else ('control', 'P2A', 'P2B', 'quick')):
                base = Path(tmp)/key/case
                invoke(launchers[key]+['-Mode', 'Create', '-OutputRoot', base], app, env,
                       OUTPUT/f'create-{key}-{case}.log', 90)
                folder, = base.iterdir()
                projects[key, case] = folder
        for case in ('control', 'P2A', 'P2B', 'quick', 'edited'):
            for key in apps:
                proj = projects.get((key, 'quick' if case == 'edited' else case))
                if proj is None or (case == 'edited' and not runs[key, 'quick']['valid']):
                    continue
                runs[key, case] = trial(key, case, n, proj, launchers[key], sysdir/'cmd.exe', env)
            if case in ('quick', 'edited', 'control') and all(runs.get((k, case), {}).get('valid') for k in apps):
                a, b = [OUTPUT/k/case for k in apps]
                require((a/'BESLE-used.nml').read_bytes() == (b/'BESLE-used.nml').read_bytes(), 'Input drift')
                comparisons[case] = compare(a/'Results', b/'Results', 200 if case == 'edited' else 1)
        for key, app in apps.items():
            require(identity(app/'BESLE.exe')['sha256'] == BUILDS[key][3], 'Executable changed')
    valid = {k+'/'+c: r['valid'] for (k, c), r in runs.items()}
    write(OUTPUT/'summary.json', dict(ranks=n, valid=valid, comparisons=comparisons, tolerances=TOLERANCE,
                                      run=os.environ['GITHUB_RUN_ID'], numerical_acceptance=False))
    require(len(valid) == 8 and all(valid.values()), 'Missing or incomplete run. See per-case evidence.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('n', choices=RANKS, type=int)
    run(parser.parse_args().n)
