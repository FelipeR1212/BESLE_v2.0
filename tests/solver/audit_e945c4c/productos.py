"""Contraste de los productos regionales en las seis máquinas del diagnóstico."""

from verificar import *
from itertools import combinations
import collections
rank = 4
rows = []
matrix = []
details = []
modes = ('intrinsic', 'ordered', 'dgemm')
data = {}
cpu = {}
names = []
for os in ['linux', 'windows']:
    for i in range(1, 4):
        name = f'product-{os}-{i}'
        names.append(name)
        with zipfile.ZipFile(proven(50698565937, pack['commit'], name)) as z:
            h = read(z, 'host.json')
            report = read(z, 'report.json')
            cpu[name] = h['cpu']
            for mode in modes:
                m = report[mode]
                prefix = mode + '/'
                exigir(
                    m['inputs'] == report['intrinsic']['inputs'] and m['metrics']['DOF'] == 17280 and (m['metrics']['ranks'] == rank) and (m['metrics']['steps'] == 1),
                    name
                )
                for key, digest in m['matrices'].items():
                    if key[0] in 'FGTHU':
                        exigir(report['intrinsic']['matrices'][key] == digest, name)
                    if key[1:] in ('01', '09'):
                        raw = z.read(prefix + key + '.bin')
                        exigir(
                            len(raw) == 1728 * 8 * 8 and np.isfinite(np.frombuffer(raw, dtype='<f8')).all(),
                            (name, key)
                        )
                exigir(len(m['matrices']) == 90, name)
                data[name, mode] = (
                    m['matrices'],
                    vtk(z.read(prefix + 'Results/Results.vtk'), 5760, 'Results.vtk')
                )
                details.append(dict(
                    equipo=name,
                    procesador=cpu[name],
                    metodo=mode,
                    tiempo_s=m['seconds'],
                    huella_motor_instrumentado=h['binary']['sha256']
                ))
for mode in modes:
    for a, b in combinations(names, 2):
        m1, x = data[a, mode]
        m2, y = data[b, mode]
        c = comparar(x, y)
        diff = {k: sum((m1[t] != m2[t] for t in m1 if t.startswith(k))) for k in 'FGTHUPQRM'}
        flag = ('AMD' in cpu[a]) != ('AMD' in cpu[b])
        row = dict(
            metodo=mode,
            serie_A=a,
            serie_B=b,
            entre_fabricantes=flag,
            excesos=c['excesos'],
            L2=c['L2'],
            pasa=c['pasa'],
            **diff
        )
        rows.append(row)
        for k in CAMPOS:
            if sum(c['campos'][k]['excesos']):
                for p, q in np.argwhere(abs(y[k] - x[k]) > 1e-09 + 1e-06 * abs(x[k])):
                    matrix.append(dict(
                        metodo=mode,
                        serie_A=a,
                        serie_B=b,
                        campo=k,
                        fila=int(p) + 1,
                        columna=int(q) + 1,
                        referencia=x[k][p, q],
                        valor=y[k][p, q]
                    ))
    vals = [r for r in rows if r['metodo'] == mode]
    print(
        mode,
        'aprobados',
        sum((r['pasa'] for r in vals)),
        'excesos',
        sum((r['excesos'] for r in vals)),
        'L2',
        max((r['L2'] for r in vals)),
        'huellas diferentes por matriz',
        {k: sum((r[k] for r in vals)) for k in 'FGTHUPQRM'}
    )
tabla(dest / 'productos.csv', rows)
tabla(dest / 'productos_series.csv', details)
salida(dest / 'productos_excesos.json', matrix)
