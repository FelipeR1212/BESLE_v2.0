"""Localización de los incumplimientos y comparación adicional entre procesos. No modifica el solver."""

from verificar import *
from collections import Counter
from itertools import combinations
d = base / 'datos'
z = lambda pat: zipfile.ZipFile(next(d.glob(pat)))
pkg = z('*-besle-2.1.1-windows-x64.zip')
pl = z('*-solver-linux.zip')
pw = z('*-solver-windows.zip')
ph = z('historico.zip')
prefix = 'packaging-tests/'
s = read(pkg, prefix + 'reference/summary.json')
a = j(dest / 'aceptacion_e945c4c.json')['checks']
res = []
per = []
shear = []
p2 = []
changes = []
stats = []
for name, m in s['cases'].items():
    path = prefix + 'reference/' + name + '/'
    prof = read(pkg, path + 'Results/numerical-profile.json')
    h = huella(pkg.read(path + 'BESLE.nml'))
    log = huella(pkg.read(path + 'BESLE.log'))
    exigir(
        prof['executable_sha256'].lower() == pack['binary'].lower() and prof['mpi_processes'] == m['ranks'],
        name
    )
    res.append(dict(
        caso=name.split('/')[1],
        procesos=m['ranks'],
        perfil=prof['profile'],
        nucleo=prof['observed_kernels'][0],
        pasos=m['steps'],
        estado=a['installed/' + name]['status'],
        motor=pack['binary'].lower(),
        nml=h,
        registro=log,
        ruta=path
    ))
    if '/static_shear' in name:
        shear.append(dict(
            caso=name,
            media_Z_m=m['mean_uz_m'],
            umbral_Z_m=1e-05,
            cumple_Z=abs(m['mean_uz_m']) <= 1e-05,
            sigma12_MPa=m['sigma12_MPa'],
            eps12=m['epsilon12'],
            error_sigma12_pct=100 * abs(m['sigma12_MPa'] / (210 / 2.6) - 1),
            error_eps12_pct=100 * abs(m['epsilon12'] * 2000 - 1)
        ))
    if '/P2' in name:
        c = m['area_reference']
        p2.append(dict(
            caso=name,
            muestras=m['loaded_samples'],
            fijas=m['fixed_samples'],
            media_um=m['ux'] * 1000000.0,
            max_um=m['ux_max'] * 1000000.0,
            referencia_um=4.926,
            error_guia_pct=100 * abs(m['ux'] / 4.926e-06 - 1),
            media_area_um=c['measured_m'] * 1000000.0,
            objetivo_area_um=c['target_m'] * 1000000.0,
            error_area_pct=100 * c['relative_error']
        ))
tabla(dest / 'instalado_44.csv', res)
tabla(dest / 'cortante.csv', shear)
tabla(dest / 'P2.csv', p2)
for item in [p for p in s['cases'] if p.startswith('n2/')]:
    name = item.split('/')[1]
    m = s['cases'][item]
    N = m['DOF'] // 3
    for step in range(1, m['steps'] + 1):
        fn = 'Results.vtk' if m['steps'] == 1 else f'Results_{step}.vtk'
        vals = {n: vtk(
            pkg.read(prefix + f'reference/n{n}/' + name + '/Results/' + fn),
            N,
            fn
        ) for n in (2, 4, 8)}
        for left, right in combinations(vals, 2):
            v = comparar(vals[left], vals[right])
            per.append(dict(
                caso=name,
                origen=left,
                candidato=right,
                paso=step,
                valores=v['total'],
                excesos=v['excesos'],
                L2=v['L2'],
                pasa=v['pasa']
            ))
tabla(dest / 'comparacion_entre_procesos.csv', per)
print(
    'Pares estándar',
    Counter(((r['caso'], r['origen'], r['candidato']) for r in per if not r['pasa']))
)


def diff(label, za, pa, zb, pb, N, steps, numbered):
    bad = []
    counts = Counter()
    mx = 0.0
    difmax = 0.0
    for i in range(1, steps + 1):
        fn = f'Results_{i}.vtk' if numbered else 'Results.vtk'
        x = vtk(za.read(pa + fn), N, fn)
        y = vtk(zb.read(pb + fn), N, fn)
        q = comparar(x, y)
        mx = max(mx, q['L2'])
        if not q['pasa']:
            bad.append(i)
        for k in CAMPOS:
            if not sum(q['campos'][k]['excesos']):
                continue
            dif = abs(x[k] - y[k])
            lim = 1e-09 + 1e-06 * abs(x[k])
            difmax = max(difmax, float((dif / lim).max()))
            for u, v in np.argwhere(dif > lim):
                counts[k] += 1
                changes.append(dict(
                    criterio=label,
                    paso=i,
                    campo=k,
                    muestra=int(u) + 1,
                    componente=int(v) + 1,
                    origen=x[k][u, v],
                    candidato=y[k][u, v],
                    diferencia=dif[u, v],
                    limite=lim[u, v]
                ))
    exigir(sum(counts.values()) == a[label]['violations'], label)
    stats.append(dict(
        criterio=label,
        pasos=steps,
        excesos=sum(counts.values()),
        pasos_fuera=','.join(map(str, bad)),
        L2_max_paso=mx,
        razon_maxima=difmax,
        **{k: counts[k] for k in CAMPOS}
    ))
    print(label, dict(counts), bad, mx)

for name, n in [('installed-results', 1), ('runtime-edit/modified-results', 200)]:
    diff('P0/' + name, ph, name + '/', pkg, prefix + name + '/', 1440, n, True)
for sub, n, count in [
    ('n4/static_shear', 576, 1),
    ('n8/groups_50', 1152, 50),
    ('n8/transient_17280', 5760, 1)
]:
    p = 'reference/' + sub + '/Results/'
    diff('cross/' + sub, pl, p, pkg, prefix + p, n, count, count > 1)
for name, zb, path in [
    ('installed-kernel/linux-vs-auto', pkg, prefix + 'corrected/half-load/auto-2/Results/'),
    ('automatic/auto-blas', pw, 'auto-blas/Results/')
]:
    diff(name, pl, 'auto-blas/Results/', zb, path, 1440, 1, True)
tabla(dest / 'detalle_fuera.csv', changes)
tabla(dest / 'resumen_fuera.csv', stats)
old = j(reg / 'aceptacion_441dc26.json')['checks']
exigir(
    len(a) == 109 and sum((r['status'] == 'failed' for r in a.values())) == 16 and all((r['status'] != 'missing' for r in a.values())),
    '109'
)
exigir(
    set((k for k, v in a.items() if v['status'] == 'failed')) == set((x['criterio'] for x in stats)) | {'P2-mean/' + x['caso'] for x in p2} | {'shear-Z/' + x['caso'] for x in shear if not x['cumple_Z']},
    'faltan controles'
)
salida(
    dest / 'cambios_109.json',
    {k: dict(estado_anterior=old[k]['status'], estado_actual=v['status']) for k, v in a.items() if v['status'] != old[k]['status']}
)
