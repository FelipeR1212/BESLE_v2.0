"""Aplica el verificador del proyecto a los archivos guardados. No ejecuta BESLE."""

import sys
import subprocess
import tempfile
import shutil
import zipfile
import json
import csv
import hashlib
import collections
from pathlib import Path
from rutas import DATA as b
d = b / 'datos'
dest = b / 'tablas'
p3 = Path(sys.argv[1]) if len(sys.argv) > 1 else b.parent / 'BESLE_Fase5_P3_e945c4c.zip'
with tempfile.TemporaryDirectory() as t:
    t = Path(t)
    for pattern, name, keep in [
        ('*-besle-2.1.1-windows-x64.zip', 'package', ('packaging-tests/',)),
        ('*-solver-linux.zip', 'linux', ('',)),
        ('*-solver-windows.zip', 'windows', ('',)),
        ('historico.zip', 'baseline', ('',))
    ]:
        with zipfile.ZipFile(next(d.glob(pattern))) as z:
            for f in z.namelist():
                if f.startswith(keep) and (not f.endswith('/')):
                    dst = t / name / f
                    if not dst.resolve().is_relative_to((t / name).resolve()):
                        raise ValueError(f)
                    dst.parent.mkdir(exist_ok=True, parents=True)
                    with z.open(f) as src, dst.open('wb') as dstfile:
                        shutil.copyfileobj(src, dstfile)
    with zipfile.ZipFile(p3) as z:
        series = json.loads(z.read('series.json'))
        for k, lab in [('L8', 'linux'), ('W8', 'windows')]:
            folder = t / 'general' / ('general-' + lab)
            (folder / 'Results').mkdir(parents=True)
            for f in ['steps.json', 'BESLE.log']:
                shutil.copy(b / 'General' / k / f, folder / f)
            for i in range(1, 51):
                f = f'Results_{i}.vtk'
                with z.open(series[k]['carpeta'] + '/' + f) as src, (folder / 'Results' / f).open('wb') as dst:
                    shutil.copyfileobj(src, dst)
    report = t / 'review.json'
    result = subprocess.run([
        sys.executable,
        str(Path(__file__).resolve().parents[1] / 'acceptance.py'),
        '--package',
        str(t / 'package/packaging-tests'),
        '--baseline',
        str(t / 'baseline'),
        '--windows',
        str(t / 'windows'),
        '--linux',
        str(t / 'linux'),
        '--general',
        str(t / 'general'),
        '--output',
        str(report)
    ])
    if result.returncode not in (0, 1) or not report.exists():
        raise RuntimeError('Error en el verificador')
    j = json.loads(report.read_bytes())
    old = json.loads((b / 'registro/aceptacion_441dc26.json').read_bytes())
    if not (
        j['checks'].keys() == old['checks'].keys()
        and j['tolerances'] == old['tolerances']
        and (j['binary_sha256'] == json.loads((b / 'registro/paquete.json').read_bytes())['binary'].lower())
    ):
        raise ValueError('Incompatibilidad entre los controles del candidato y la referencia')
    if (j['status'] == 'passed') != (result.returncode == 0):
        raise ValueError('Estado de salida incoherente')
    shutil.copyfile(report, dest / 'aceptacion_e945c4c.json')
    with (dest / 'comparacion_109.csv').open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.writer(f, delimiter=';')
        w.writerow([
            'criterio',
            '441dc26',
            'e945c4c',
            'excesos_441dc26',
            'excesos_e945c4c',
            'L2_e945c4c',
            'resultado_e945c4c'
        ])
        for k, r in j['checks'].items():
            y = old['checks'][k]
            w.writerow([
                k,
                y['status'],
                r['status'],
                y.get('violations'),
                r.get('violations'),
                r.get('relative_l2_error'),
                json.dumps(r)
            ])
    print(collections.Counter((r['status'] for r in j['checks'].values())))
    print([
        (k, r.get('violations', r.get('reason'))) for k, r in j['checks'].items() if r['status'] != 'passed'
    ])
    sys.exit(result.returncode)
