"""Replay real *server* observations through the local HTML verifier (Node.js).

Stage only the evidence and result files read by the browser. Four short
controls are available in the installer artifact. Use them only when their
SHA-256 digests and byte counts match the rehearsal's own recorded inventory.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import json
import subprocess
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from acceptance import compare
from audit_e945c4c.lectura import exigir, fichero, huella, salida
from desktop_evidence import MODES, csv_rows, run as desktop
from desktop_pair import run as bind_pair
from desktop_review import ARTIFACTS, CASES, HERE, SERIES, control_path
from p2_sampling import sample


def stage(data, target, which):
    exigir(which in ('server1','server2'), 'Expected a server rehearsal')
    target.mkdir(parents=True, exist_ok=False)
    evidence = target/'Evidencias'
    evidence.mkdir()
    outputs = {}
    with ExitStack() as stack:
        def checked(key):
            item = ARTIFACTS[key]
            p = data/item['name']
            exigir(fichero(p) == item['sha256'], key)
            return stack.enter_context(ZipFile(p))

        server, installer = checked(which), checked('candidate')
        info = desktop(Path(server.filename), hosted=True)
        exigir(not info['desktop'], 'Unexpected desktop status')
        for name in server.namelist():
            if name.startswith('desktop-evidence/') and name.split('/')[-1]:
                out = evidence/name.split('/')[-1]
                exigir(not out.exists(), 'Duplicate evidence')
                out.write_bytes(server.read(name))
        rows = csv_rows((evidence/'antes.csv').read_bytes())
        by_digest = {}
        for key in MODES:
            records = csv_rows((evidence/(key+'-vtk.csv')).read_bytes())
            by_digest[records[0]['sha256']] = key
        exigir(len(by_digest) == 3, 'Ambiguous first files')
        files = {}
        for row in rows:
            relative = PurePosixPath(row['relative'].replace('\\', '/'))
            exigir(not relative.is_absolute() and '..' not in relative.parts and ':' not in str(relative),
                   'Nonrelative path in rehearsal')
            if relative.parent.name == 'Results' and relative.suffix == '.vtk':
                files[relative] = row
                if relative.name == 'Results_1.vtk' and relative.parts[0] == 'Caso con espacios':
                    outputs[by_digest[row['sha256']]] = target/'Proyectos'/relative.parent
        exigir(len(files) == 604 and len(outputs) == 3, 'Rehearsal file count')
        for relative, row in files.items():
            dest = target/'Proyectos'/relative
            if relative.parts[0] == 'Control':
                key = relative.parts[2]
                exigir(key in CASES and key not in outputs, 'Unexpected cube check')
                raw = installer.read(control_path(key))
                outputs[key] = dest.parent
            else:
                key, = (k for k in MODES if outputs[k] == dest.parent)
                raw = server.read('desktop-series/'+key+'/Results/'+relative.name)
            exigir(huella(raw) == row['sha256'].lower() and len(raw) == int(row['bytes']), relative.name)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(raw)
    return outputs


def expected(data, outputs, temp):
    """Run the repository comparator separately from the JavaScript implementation."""
    pairs = {}
    faces = {}
    for key, prefix in [('server1', 'desktop-series/original/Results/'),
                        ('archive', SERIES), ('candidate', SERIES)]:
        p = data/ARTIFACTS[key]['name']
        exigir(fichero(p) == ARTIFACTS[key]['sha256'], key)
        dest = temp/key
        dest.mkdir()
        with ZipFile(p) as z:
            for k in range(1, 201):
                n = f'Results_{k}.vtk'
                (dest/n).write_bytes(z.read(prefix+n))
            if key == 'candidate':
                for control in CASES:
                    d = temp/control
                    d.mkdir()
                    n = control_path(control)
                    (d/Path(n).name).write_bytes(z.read(n))
                    pairs[control] = compare(d, outputs[control], 1)
                    if control.startswith('P2'):
                        faces[control] = sample((outputs[control]/'Results.vtk').read_bytes())
    for key, ref, current in [('original', temp/'server1', 'original'),
                              ('mitad', temp/'candidate', 'mitad'), ('normal', temp/'candidate', 'normal'),
                              ('profiles', outputs['normal'], 'mitad'), ('archive', temp/'archive', 'normal')]:
        pairs[key] = compare(ref, outputs[current], 200)
    pairs['pair'] = compare(outputs['P2A'], outputs['P2B'], 1)
    return dict(pairs=pairs, faces=faces)


def verify(observed, reference):
    exigir(observed['scope'] == 'server' and observed['desktop'] is False and
           observed['verified_files'] == 604, 'Server evidence status')
    exigir(set(observed['pairs']) == set(reference['pairs']), 'Comparison set')
    for name, row in reference['pairs'].items():
        actual = observed['pairs'][name]
        for key in ('status', 'files', 'tokens', 'violations', 'relative_l2_error'):
            exigir(actual[key] == row[key], (name, key, actual[key], row[key]))
    for name, ref in reference['faces'].items():
        actual = observed['faces'][name]
        for key in ('sample_um', 'area_um', 'maximum_um'):
            exigir(abs(actual[key]-ref[key]) < 1.e-12, (name, key))
        exigir(actual['guide'] == ref['historical_mean']['status'] and
               actual['area'] == ref['area']['status'], name)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('host', choices=['server1','server2'])
    parser.add_argument('output', type=Path)
    parser.add_argument('--html', type=Path, required=True, help='HTML produced by desktop_review.py')
    parser.add_argument('--node', default='node', help='Node.js 22 or newer')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as folder:
        temp = Path(folder)
        root = temp/'Prueba BESLE servidor'
        paths = stage(args.data, root, args.host)
        baseline = expected(args.data, paths, temp)
        salida(args.output/'comparator.json', baseline)
        record = args.output/'comparison.json'
        subprocess.run([args.node, HERE/'desktop/rehearsal.cjs', root, args.html, record], check=True)
        verify(json.loads(record.read_bytes()), baseline)
        bound = bind_pair(args.data/ARTIFACTS[args.host]['name'], record, hosted=True)
        exigir(not bound['desktop'] and bound['consistent'], 'Unexpected server status')
        salida(args.output/'paired.json', bound)
        print('Reader and independent comparator agree. Server data only.')
