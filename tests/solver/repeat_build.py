"""Compare two pinned builds with the same P0 reference and the same General outputs.

Checks on individual files, the 109 decisions, and migrations remain separate.
No binary is executed. A missing diagnostic is never a numerical pass.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
import json
from pathlib import Path, PurePosixPath
import re
from zipfile import ZipFile

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, salida, tabla, vtk
from desktop_review import SERIES
from p2_sampling import sample
from replay_109 import execute, pins, replay
from repeat_kernels import analyze

BUILD = '22dfd464978b5e5049ae0ac095dd4608f87ea6be'
COUNTS = {'solver-linux':134, 'solver-windows':67, 'candidate':323}
MESH = 'packaging-tests/auxiliary-runtime/Mesh.vtk'
FORCED = 'dispatch/haswell/Results/Results_1.vtk'
HISTORY = re.compile(r'launcher/project with spaces/history/\d{8}-\d{6}/Results/Results\.vtk')
FACES = [f'packaging-tests/reference/n{n}/P2{k}/' for n in (2,4,8) for k in ('A','B')]
RECORD = json.loads(Path(__file__).with_name('rebuild-22dfd46.json').read_bytes())


def index(names):
    out = {}
    for name in names:
        if not name.endswith('.vtk'):
            continue
        key = ('launcher/project with spaces/history/TIMESTAMP/Results/Results.vtk'
               if HISTORY.fullmatch(name) else name)
        exigir(key not in out, 'Ambiguous VTK identity '+key)
        out[key] = name
    return out


def compare_results(a, b, name):
    if b is None:
        exigir(name == FORCED, 'Missing non-diagnostic result')
        return dict(status='missing', tokens=None, violations=None, relative_l2=None)
    if name == MESH:
        exigir(a == b, 'Auxiliary mesh changed')
        return dict(status='mesh-identical', tokens=None, violations=None, relative_l2=None)
    header = re.search(rb'(?m)^POINTS\s+(\d+)\s+double\s*$', a)
    exigir(header is not None, name)
    n = int(header[1])
    fields = vtk(a, n, PurePosixPath(name).name)
    if a == b:
        return dict(status='passed', tokens=sum(x.size for x in fields.values()),
                    violations=0, relative_l2=0.)
    metrics = comparar(fields, vtk(b, n, PurePosixPath(name).name))
    return dict(status='passed' if metrics['pasa'] else 'failed', tokens=metrics['total'],
                violations=metrics['excesos'], relative_l2=metrics['L2'])


def installed(z, commit):
    env = z.read('dist/environment-windows-installer.txt').decode('utf-8-sig').splitlines()
    exigir(env[0] == 'Git commit: '+commit, 'Wrong installer revision')
    setup = 'dist/BESLE-2.1.1-Windows-x64-Setup.exe'
    digest = huella(z.read(setup))
    exigir(digest == z.read(setup+'.sha256').decode('utf-8-sig').split()[0].lower(), 'Setup digest')
    return dict(revision=commit, installer=digest,
                binary=json.loads(z.read('packaging-tests/reference/summary.json'))['binary_sha256'])


def dispatch(z):
    """The forced run shares the strict executable and inputs with strict-fixed."""
    def get(kernel, name):
        return z.read('dispatch/'+kernel+'/'+name)
    for f in ('BESLE.nml', 'Material/Data/Isotropic/Material_9.dat', 'Mesh/Box/Transient.dat'):
        exigir(get('haswell', f) == get('strict-fixed', f), 'Different dispatch inputs')
    forced, fixed = (get(k, 'BESLE.log') for k in ('haswell', 'strict-fixed'))
    code = int(get('haswell', 'exit-code.txt'))
    ok = 'dispatch/forced-haswell.json' in z.namelist()
    exigir(b'Core: Sandybridge' in fixed and b'TOTAL PROCESSING TIME' in fixed and
           int(get('strict-fixed','exit-code.txt')) == 0 and b'Core: Haswell' in forced, 'Wrong kernel log')
    if ok:
        exigir(code == 0 and b'TOTAL PROCESSING TIME' in forced and FORCED in z.namelist(), 'Incomplete run')
    else:
        exigir(code == 127 and b'0xc0000005' in forced and b'job aborted' in forced and
               b'TOTAL PROCESSING TIME' not in forced and FORCED not in z.namelist(), 'Unexplained missing file')
    host = z.read('dispatch/host.txt').decode('utf-8-sig')
    return dict(cpu=json.JSONDecoder().raw_decode(host)[0]['Name'].strip(),
                binary=z.read('dispatch/binaries.sha256').decode().split()[0],
                input_sha256=huella(get('haswell','BESLE.nml')), forced_exit=code,
                forced_complete=ok, failure=None if ok else '0xc0000005', fixed_complete=True)


def validated(data, item):
    p = data/item['name']
    exigir(fichero(p) == item['sha256'], 'Wrong archive '+p.name)
    return p


def crosscheck(data, output):
    old = pins()
    rows, faces, builds, cpu = [], [], {}, {}
    for key, count in COUNTS.items():
        exigir(RECORD[key]['commit'] == BUILD, 'Wrong revision')
        with ZipFile(validated(data, old[key])) as a, ZipFile(validated(data, RECORD[key])) as b:
            left, right = index(a.namelist()), index(b.namelist())
            missing = {FORCED} if key == 'solver-windows' else set()
            exigir(len(left) == count and left.keys()-missing == right.keys(), 'Unexpected file set '+key)
            if key == 'solver-windows':
                cpu = {'original':dispatch(a), 'repeat':dispatch(b)}
            if key == 'candidate':
                builds = {'original':installed(a, old[key]['commit']), 'repeat':installed(b, BUILD)}
                for base in ['packaging-tests/runtime-edit/'] + FACES:
                    f = base+'BESLE-used.nml'
                    exigir(a.read(f) == b.read(f), 'Changed input '+f)
                for base in FACES:
                    for label, z in [('original', a), ('repeat', b)]:
                        v = sample(z.read(base+'Results/Results.vtk'))
                        faces.append(dict(build=label, case='/'.join(base.split('/')[-3:-1]),
                                          mean_um=v['sample_um'], area_um=v['area_um'], max_um=v['maximum_um'],
                                          sample=v['historical_mean']['status'], area=v['area']['status']))
            for name in sorted(left):
                ref = a.read(left[name])
                current = b.read(right[name]) if name in right else None
                rows.append(dict(group=key, old=left[name], new=right.get(name), old_sha256=huella(ref),
                                 new_sha256=huella(current) if current is not None else None,
                                 identical=ref == current, **compare_results(ref, current, name)))
    with ZipFile(validated(data, RECORD['windows11-arm64'])) as z:
        env = json.loads(z.read('environment.json'))
        arm = json.loads(z.read('prerequisite.json'))
        exigir(env['commit'] == BUILD and env['cpu_architecture'] == 12 and
               env['installer_sha256'].lower() == builds['repeat']['installer'] and
               arm['status']=='unsupported_missing_mpi' and arm['simulation_ran'] is False and
               arm['application_installed'] is False, 'Unexpected ARM64 probe')
    tabla(output/'files.csv', rows)
    tabla(output/'faces.csv', faces)
    face_paths = {p+'Results/Results.vtk' for p in FACES}
    groups = {key:[r for r in rows if r['group'] == key] for key in COUNTS}
    groups['P0'] = [r for r in groups['candidate'] if r['old'].startswith(SERIES)]
    groups['P2'] = [r for r in groups['candidate'] if r['old'] in face_paths]
    exigir(len(groups['P0']) == 200 and len(groups['P2']) == 6, 'Incorrect subset')
    counts = {k:dict(expected=len(sub), identical=sum(r['identical'] for r in sub),
                     status=dict(Counter(r['status'] for r in sub)),
                     violations=sum(r['violations'] or 0 for r in sub)) for k,sub in groups.items()}
    with ExitStack() as stack:
        archives = {(build, system):stack.enter_context(ZipFile(data/spec['solver-'+system]['name']))
                    for build,spec in [('original',old),('repeat',RECORD)] for system in ('linux','windows')}
        kernels = analyze(archives, output)
    return dict(builds=builds, files=counts, dispatch=cpu, arm64=arm, kernels=kernels,
                file_exceptions=[(r['group'],r['old'],r['status']) for r in rows
                                 if r['status'] in ('failed','missing')])


def positions(sites):
    out = {}
    for site in sites:
        if site['comparison'] != 'P0':
            continue
        for row in site['rows']:
            key = (site['step'], row, site['component'])
            exigir(key not in out and site['field'] == 'Sigma_ij', 'Duplicate or non-stress site')
            out[key] = (site['reference'], site['candidate'])
    return out


def decisions(first, second):
    exigir(first.keys() == second.keys(), 'Different control names')
    return dict(original=dict(Counter(row['status'] for row in first.values())),
                repeat=dict(Counter(row['status'] for row in second.values())),
                status_changes=sorted(k for k in first if first[k]['status'] != second[k]['status']),
                value_changes=sorted(k for k in first if first[k] != second[k]))


def combine(output, report):
    def pair(name):
        return [json.loads((output/key/(name+'.json')).read_bytes()) for key in ('original', 'repeat')]
    gates, migrations = pair('acceptance'), pair('migrations')
    exigir(gates[0]['tolerances'] == gates[1]['tolerances'], 'Changed thresholds')
    for label, gate in zip(('original', 'repeat'), gates):
        exigir(gate['binary_sha256'] == report['builds'][label]['binary'], 'Binary identity')
    report['controls'] = decisions(*(item['checks'] for item in gates))
    report['migrations'] = decisions(*migrations)
    report['strict'] = decisions(*({k:v for k,v in group.items() if '/baseline-strict/' in k}
                                   for group in migrations))
    a,b = [positions(records) for records in pair('sites')]
    common = a.keys() & b.keys()
    report['history'] = dict(shared=len(common), old_only=sorted(a.keys()-common), new_only=sorted(b.keys()-common),
                             same_values=sum(a[k] == b[k] for k in common),
                             steps=dict(sorted(Counter(k[0] for k in b).items())))
    report['reused'] = ['archive', 'general-linux', 'general-windows']
    report['recomputed'] = list(COUNTS)
    return report


def run(data, output):
    output.mkdir(parents=True, exist_ok=False)
    report = crosscheck(data, output)
    old = execute(data, output/'original')
    new = replay(data, output/'repeat', {**pins(), **{k:RECORD[k] for k in COUNTS}})
    summary = combine(output, report)
    salida(output/'summary.json', summary)
    print(json.dumps(summary, indent=2))
    return int(bool(old or new or report['file_exceptions']))


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data', type=Path)
    p.add_argument('output', type=Path)
    raise SystemExit(run(**vars(p.parse_args())))
