"""Replay a strict 3342582 P0 project and migrate it in two separate directories.

Use an existing unedited first-step or 200-step P0 reference, its original
18-key input, two MPI ranks, and the same OpenBLAS dispatch. Only the
historical replay uses the earlier inverse algorithms. The direct migration
always uses current defaults. A successful replay cannot mask a failed
migration. The archive and the caller's environment are read-only.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT/'BESLE_ROOT'
DATA = ('Mesh/Box/Transient.dat', 'Material/Data/Isotropic/Material_9.dat')
CASES = ('legacy', 'half', 'auto-blas')
PROFILES = ('reference', 'replay', 'current')
LIMITS = dict(atol=1.e-9, rtol=1.e-6, max_relative_l2=1.e-10)
OLD = '3342582616c78ac9d42b4309bcf4118552a743bf'


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf8')


def digest(path):
    h = sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def inputs(case, historical):
    require(case in CASES, 'Unknown P0 case')
    src = HERE/'config/legacy.nml' if historical or case == 'legacy' else SOURCE/'BESLE.nml'
    raw = src.read_bytes()
    require(raw.count(b'1.0000000000000000d8') == 1, 'Unexpected load')
    if case != 'legacy':
        raw = raw.replace(b'1.0000000000000000d8', b'5.0000000000000000d7')
    return {'BESLE.nml': raw, **{name: (SOURCE/name).read_bytes() for name in DATA}}


def normalize(raw):
    return raw.replace(b'\r\n', b'\n')


def prepare(path, files):
    path.mkdir(parents=True, exist_ok=False)
    for folder in ('Results', 'OOC'):
        (path/folder).mkdir()
    for name, raw in files.items():
        target = path/name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(raw)


def environment(case, profile, steps):
    require(case in CASES and profile in PROFILES and steps in (1, 200), 'Unknown run')
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith(('BESLE_', 'OPENBLAS_'))}
    env.update(OPENBLAS_NUM_THREADS='1', GOTO_NUM_THREADS='1', MKL_NUM_THREADS='1',
               OMP_NUM_THREADS='1', OPENBLAS_VERBOSE='2', GFORTRAN_UNBUFFERED_ALL='y')
    if case != 'auto-blas':
        env['OPENBLAS_CORETYPE'] = 'Sandybridge'
    if profile == 'replay':
        env.update(BESLE_DRM_MASS='inverse', BESLE_STRESS_RECOVERY='legacy')
    if steps == 1:
        env['BESLE_MAX_STEPS'] = '1'
    return env


def inspect_log(text, case, profile, steps):
    seq = [int(i) for i in re.findall(r'STEP :\s*(\d+)', text)]
    cores = re.findall(r'\bCore:\s*([\w-]+)', text)
    require(seq == list(range(1, steps+1)) and re.findall(r'Active MPI processes:\s*(\d+)', text) == ['2']
            and 'TOTAL PROCESSING TIME' in text and not re.search(
                r'MUMPS ERROR|BESLE ABORTED|Message truncated|INFOG\(1\)\s*=\s*-', text), 'Incomplete log')
    require(len(cores) == 2 and cores[0] == cores[1] and
            (case == 'auto-blas' or cores[0] == 'Sandybridge'), 'OpenBLAS dispatch mismatch')
    if profile != 'reference':
        method = 'legacy inverse' if profile == 'replay' else 'balanced DGESV'
        mass = 0 if profile == 'replay' else 10
        require(text.count('Stress recovery: ') == text.count('Stress recovery: '+method) == 1
                and text.count('DRM mass ') == text.count('DRM mass ordered solve, n=432 region=') == mass,
                'Unexpected transient method')
    return cores[0]


def check_project(path, case, profile, steps):
    expected = inputs(case, profile == 'reference')
    require(all(normalize((path/name).read_bytes()) == normalize(raw) for name,raw in expected.items()),
            'Unexpected P0 input or mesh')
    log = path/'BESLE.log'
    kernel = inspect_log(log.read_text(encoding='utf8', errors='replace'), case, profile, steps)
    result = path/'Results'
    names = {f'Results_{i}.vtk' for i in range(1, steps+1)}
    require({f.relative_to(result).as_posix() for f in result.rglob('*.vtk')} == names,
            'Missing or extra VTK files')
    if profile != 'reference':
        params = (result/'run_parameters.txt').read_text()
        load = re.search(r'\bBOX_FACE_2\s*=\s*([^,]+)', params)
        require(load and float(load[1].replace('D','E')) == (1.e8 if case == 'legacy' else 5.e7)
                and re.search(r'\bTIME_STEPS\s*=\s*200\b', params)
                and 'Active MPI processes: 2\n' in params and f'Steps scheduled: {steps}\n' in params,
                'Effective parameters changed')
    return dict(profile=profile, kernel=kernel, steps=steps, log=digest(log),
                files={name:digest(path/name) for name in expected},
                vtk={name:digest(result/name) for name in sorted(names)})


def compare(left, right, steps):
    cmd = [sys.executable, str(ROOT/'tools/compare_vtk.py'), str(left), str(right)]
    for k, v in LIMITS.items():
        cmd.extend(['--'+k.replace('_','-'), str(v)])
    p = subprocess.run(cmd, capture_output=True, text=True, check=False)
    require(p.returncode in (0,1) and p.stdout.strip(), 'Comparator unavailable')
    report = json.loads(p.stdout)
    require(not report['structural_errors'] and report['files'] == steps
            and report['tokens'] == 29775*steps and report['status'] == ('passed' if not p.returncode else 'failed')
            and all(report['tolerance'][k] == v for k,v in LIMITS.items()), 'Incomplete comparison')
    return {k:report[k] for k in ('files','tokens','violations','relative_l2_error','status')}


def execute(folder, solver, mpi, case, profile, steps, observer=None):
    prepare(folder, inputs(case, profile == 'reference'))
    env = environment(case, profile, steps)
    cmd = [str(mpi), '-n', '2', str(solver)]
    print(case, profile, steps, flush=True)
    if observer is None:
        with (folder/'BESLE.log').open('wb') as stream:
            subprocess.run(cmd, cwd=folder, env=env, check=True, stdin=subprocess.DEVNULL,
                           stdout=stream, stderr=subprocess.STDOUT)
    else:
        observer(cmd, folder, env, solver)
    return check_project(folder, case, profile, steps)


def verdict(checks):
    require(set(checks) == {'replay', 'current'}, 'Incomplete result')
    return 0 if all(checks[k]['status'] == 'passed' for k in checks) else 1


def migrate(archive, output, solver, mpi, case, steps, observer=None):
    archive = archive.resolve(strict=True)
    output = output.resolve()
    executable, launcher = solver.resolve(strict=True), mpi.resolve(strict=True)
    require(not output.is_relative_to(archive) and not output.exists(), 'Use a new folder outside the archive')
    require(executable.is_file() and launcher.is_file(), 'Missing MPI launcher or solver')
    before = check_project(archive, case, 'reference', steps)
    meta = dict(case=case, steps=steps, expected_source=OLD, solver=digest(executable),
                mpi=digest(launcher), tolerance=LIMITS, runs={'reference':before}, checks={})
    output.mkdir(parents=True, exist_ok=False)
    for profile in ('current', 'replay'):
        dest = output/profile
        observed = execute(dest, executable, launcher, case, profile, steps, observer)
        require(observed['kernel'] == before['kernel'], 'Kernel changed between runs')
        meta['runs'][profile] = observed
        result = compare(archive/'Results', dest/'Results', steps)
        result['identical'] = sum(v == observed['vtk'][k] for k,v in before['vtk'].items())
        meta['checks'][profile] = result
        print(profile, result, flush=True)
    require(before == check_project(archive, case, 'reference', steps)
            and meta['solver'] == digest(executable) and meta['mpi'] == digest(launcher),
            'Reference or executable changed')
    require(meta['runs']['current']['files'] == meta['runs']['replay']['files'], 'Inputs differ')
    meta['migration_status'] = meta['checks']['current']['status']
    write(output/'migration.json', meta)
    return meta


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    for name in ('archive','output','solver','mpi'):
        p.add_argument(name, type=Path)
    p.add_argument('--case', required=True, choices=CASES)
    p.add_argument('--steps', type=int, choices=(1, 200), required=True)
    raise SystemExit(verdict(migrate(**vars(p.parse_args()))['checks']))
