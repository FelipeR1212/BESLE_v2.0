"""Build the local HTML reader from pinned outputs. No installer execution or network."""
from argparse import ArgumentParser
from base64 import b64encode
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE, guide
from audit_e945c4c.lectura import NUM, exigir, fichero, huella, vtk
from desktop_evidence import CHECKS, FULL, HALF, PIN, csv_rows, run as desktop
from p2_face import AREA_REFERENCE_M, P2_LIMIT

HERE = Path(__file__).resolve().parent
ARTIFACTS = json.loads((HERE / 'desktop-artifacts.json').read_text())
CASES = ('Quick', 'P1A', 'P2A', 'P2B')
SERIES = 'packaging-tests/runtime-edit/modified-results/'


def numbers(raw, count, name):
    """Match compare_vtk.py's order, including header values and integer indices."""
    fields = vtk(raw, count, name)
    seq = np.fromiter((float(t.replace('D', 'E').replace('d', 'e'))
                       for t in NUM.findall(raw.decode('ascii'))), dtype='<f8')
    h = fields['cabeceras'].ravel()
    expected = np.concatenate([h[:2], fields['POINTS'].ravel(), h[2:4], fields['CELLS'].ravel(),
                               h[4:5], fields['CELL_TYPES'].ravel(), h[5:9], fields['Disp'].ravel(),
                               h[9:11], fields['Sigma_ij'].ravel(), h[11:13], fields['sigma_VM'].ravel(),
                               h[13:15], fields['Epsilon_ij'].ravel()])
    exigir(len(seq) == 15+19*count+5*(count//3) and np.array_equal(seq, expected),
           'VTK token order ' + name)
    return seq


def pack(raw, count, name):
    b = numbers(raw, count, name).tobytes()
    return dict(raw=huella(raw), sha=huella(b), data=b64encode(gzip.compress(b, 6, mtime=0)).decode())


def control_path(key):
    if key == 'Quick':
        return 'packaging-tests/installed-results/Results_1.vtk'
    return f'packaging-tests/reference/n2/{key}/Results/Results.vtk'


def references(data):
    """Use a full-load run for the 100 MPa profile. Never scale recovered stresses."""
    sources = {k:ARTIFACTS[k] for k in ('candidate', 'archive', 'server1')}
    g = guide(0.)
    result = dict(sources=sources, package=PIN, input_hashes=dict(original=FULL, mitad=HALF, normal=HALF),
                  checks=CHECKS, limits=TOLERANCE, historical=dict(target=g['target_m'], limit=g['limit']),
                  area=dict(target=AREA_REFERENCE_M, limit=P2_LIMIT), series={}, controls={})
    with ExitStack() as stack:
        archives = {}
        for key, item in sources.items():
            path = data / item['name']
            exigir(fichero(path) == item['sha256'], 'Wrong reference ' + key)
            z = stack.enter_context(ZipFile(path))
            exigir(len(set(z.namelist())) == len(z.namelist()), 'Duplicate ZIP member')
            archives[key] = z
        desktop(Path(archives['server1'].filename), hosted=True)
        full = csv_rows(archives['server1'].read('desktop-evidence/original-vtk.csv'))
        for key, z in archives.items():
            prefix = 'desktop-series/original/Results/' if key == 'server1' else SERIES
            out = []
            for step in range(1, 201):
                name = f'Results_{step}.vtk'
                item = pack(z.read(prefix+name), 1440, name)
                if key == 'server1':
                    exigir(item['raw'] == full[step-1]['sha256'].lower(), name + ' full-load reference')
                out.append(item)
            result['series'][key] = out
            print('Packed', key, len(out), flush=True)
        for key in CASES:
            path = control_path(key)
            result['controls'][key] = pack(archives['candidate'].read(path),
                                           1440 if key == 'Quick' else 576, path.split('/')[-1])
    return result


def render(refs, output):
    folder = HERE / 'desktop'
    html = (folder/'review.html').read_text(encoding='utf8')
    js = '\n'.join((folder/name).read_text(encoding='utf8') for name in ('engine.js','review.js'))
    payload = json.dumps(refs, ensure_ascii=True, allow_nan=False, separators=(',', ':')).replace('<', '\\u003c')
    for key, value in [('__BESLE_JS__', js), ('__BESLE_DATA__', payload)]:
        exigir(html.count(key) == 1, key)
        html = html.replace(key, value)
    with output.open('x', encoding='utf8', newline='\n') as stream:
        stream.write(html)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    render(references(args.data), args.output)
