"""Recompute the numerical gate from pinned artifacts, without running a solver."""
from argparse import ArgumentParser, Namespace
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

from acceptance import evaluate, compare
from check_reference_fields import p0_stiffness
from p0_dispatch_check import vertex_rows
from p0_precision import geometry
from audit_e945c4c.lectura import exigir, fichero, salida, vtk

HERE = Path(__file__).resolve().parent
PLATFORMS = ('linux', 'windows')


def pins():
    packages = json.loads((HERE/'desktop-artifacts.json').read_text())
    data = json.loads((HERE/'replay-109.json').read_text())
    return dict(data, archive=packages['archive'], candidate=packages['candidate'])


def unpack(path, sha, target, prefix=''):
    exigir(fichero(path) == sha, 'Wrong archive: ' + path.name)
    with ZipFile(path) as z:
        names = [n for n in z.namelist() if n.startswith(prefix)]
        exigir(names and len(names) == len(set(names)), path.name)
        for n in names:
            exigir('\\' not in n and ':' not in n and not n.startswith('/') and
                   '..' not in n.split('/'), n)
        z.extractall(target, names)


def migrations(root):
    # These are additional comparisons, outside the 109 checks. Preserve
    # failures even when the operating systems agree with one another.
    results = {}
    for system in PLATFORMS:
        for history in ('baseline', 'baseline-strict'):
            for case in ('auto-blas', 'legacy', 'half'):
                old = root/system/history/case
                saved = json.loads((old/'migration.json').read_text())
                row = compare(old/'Results', root/system/case/'Results', 1)
                key = '/'.join((system, history, case))
                exigir(all(saved[k] == v for k, v in row.items()), 'Replay mismatch: ' + key)
                results[key] = row
    return results


def locations(root, migrations, gate):
    """Match by region, undistorted vertex and stress component, preserving VTK row numbers."""
    xyz, ids, _ = geometry()
    stiffness = p0_stiffness()
    sites = []

    def add(label, step, left, right):
        name = f'Results_{step}.vtk'
        a, b = [vtk((folder/name).read_bytes(), 1440, name) for folder in (left, right)]
        for fields in (a, b):
            exigir(np.max(abs(fields['POINTS']-fields['Disp']-xyz)) < 1.e-15, 'Wrong geometry')
        groups = vertex_rows(a, b, ids, xyz)
        for v in groups:
            exigir(v['field'] == 'Sigma_ij', 'Unexpected non-stress discrepancy')
            j = v['component']-1
            r = np.array(v['rows'])-1
            values = []
            for f in (a, b):
                stress = f['Epsilon_ij'][r] @ stiffness[j]
                exigir(np.all(stress == stress[0]), 'Nonuniform strain')
                values.append(float(stress[0]))
            sites.append(dict(comparison=label, step=step, **v, from_strain_old=values[0],
                              from_strain_new=values[1], residual_old=v['reference']-values[0],
                              residual_new=v['candidate']-values[1]))
        return sum(len(v['rows']) for v in groups)

    for label, result in migrations.items():
        system, old, case = label.split('/')
        n = add(label, 1, root/system/old/case/'Results', root/system/case/'Results')
        exigir(n == result['violations'], 'Unmatched migration count ' + label)
    left, right = [root/p/'packaging-tests/runtime-edit/modified-results' for p in ('archive', 'candidate')]
    count = sum(add('P0', i, left, right) for i in range(1, 201))
    exigir(count == gate['P0/runtime-edit/modified-results']['violations'], 'Unmatched P0 count')
    return sites


def execute(data, output):
    return replay(data, output, pins())


def replay(data, output, spec):
    """Apply the unchanged numerical gate to one complete set of six pinned ZIPs."""
    exigir(spec.keys() == pins().keys(), 'Incomplete replay inputs')
    with TemporaryDirectory(prefix='besle-gate-') as tmp:
        root = Path(tmp)
        for label, item in spec.items():
            print('Checking', label, flush=True)
            if label in ('archive', 'candidate'):
                dest, prefix = root/label, 'packaging-tests/'
            elif label.startswith('general-'):
                dest, prefix = root/label, ''
            else:
                dest, prefix = root/label.removeprefix('solver-'), ''
            unpack(data/item['name'], item['sha256'], dest, prefix)
        inputs = Namespace(package=root/'candidate/packaging-tests', baseline=root/'archive/packaging-tests',
                           linux=root/'linux', windows=root/'windows', general=root)
        other = migrations(root)
        print('Recomputing the full numerical gate', flush=True)
        report = evaluate(inputs)
        sites = locations(root, other, report['checks'])
    checks = report['checks']
    exigir(len(checks) == 109 and report['binary_sha256'] is not None, 'Unexpected gate inputs')
    output.mkdir(parents=True, exist_ok=False)
    salida(output/'acceptance.json', report)
    salida(output/'migrations.json', other)
    salida(output/'artifacts.json', spec)
    salida(output/'sites.json', sites)
    for name, group in [('gate', checks), ('separate migrations', other)]:
        print(name, dict(Counter(r['status'] for r in group.values())))
        for key, r in group.items():
            if r['status'] != 'passed':
                print(key, r)
    return int(report['status'] != 'passed' or any(r['status'] != 'passed' for r in other.values()))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output', type=Path)
    raise SystemExit(execute(**vars(parser.parse_args())))
