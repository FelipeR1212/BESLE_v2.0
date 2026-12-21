"""Cotejo de las seis ejecuciones ya guardadas. No invoca el solver."""

from lectura import *
import itertools
import zipfile
import sys
from rutas import DATA as base
out = base / 'tablas'
path = Path(sys.argv[1]) if len(sys.argv) > 1 else base.parent / 'BESLE_Fase5_P3_e945c4c.zip'
z = zipfile.ZipFile(path)
manifest = {i.split('  ', 1)[1]: i.split(
    '  ',
    1
)[0] for i in z.read('SHA256SUMS.txt').decode('utf-8-sig').splitlines() if i}
exigir(
    len(manifest) == 150 and len(z.namelist()) == 153 and (set(z.namelist()) == set(manifest) | {'SHA256SUMS.txt', 'LEAME.txt', 'series.json'}),
    'inventario'
)
series = json.loads(z.read('series.json'))
exigir(set(series) == {'L2', 'L4', 'L8', 'W2', 'W4', 'W8'}, 'series')
exigir(
    fichero(path) == '95b7222139019b0ee674464ab7ee8e753ddec3d8bd4c6844d4fdabbb64dcaee3',
    'huella del ZIP completo'
)
meta, rows, ctrl, entradas = ([], [], {}, {})
for k in sorted(series):
    win = k[0] == 'W'
    n = int(k[1:])
    folder = base / 'General' / k
    get = lambda f: (folder / f).read_bytes()
    read = lambda f: json.loads(get(f))
    nml = normalizar(get('BESLE.nml'))
    log = normalizar(get('BESLE.log')).decode(errors='replace')
    exigir(re.search(b'mpi_processes\\s*=\\s*(\\d+)', nml)[1] == str(n).encode(), k)
    hashes = {f.relative_to(folder).as_posix(): huella(normalizar(f.read_bytes())) for f in folder.rglob('*.dat')}
    hashes['BESLE.nml'] = huella(re.sub(b'mpi_processes\\s*=\\s*\\d+', b'mpi_processes = N', nml))
    exigir(len(hashes) == 7 and entradas.setdefault('referencia', hashes) == hashes, k + ' entradas')
    exigir(
        'TOTAL PROCESSING TIME' in log and 'BESLE ABORTED' not in log and ('Static solver: frontal LU' in log) and (f'Active MPI processes: {n}' in log),
        k
    )
    exigir(
        list(map(int, re.findall('Frontal verified load\\s+(\\d+)', log))) == list(range(1, 51)),
        k + ' cargas'
    )
    exigir(list(map(int, re.findall('\\*+ STEP :\\s*(\\d+)', log))) == list(range(1, 51)), k + ' pasos')
    steps = read('steps.json')
    exigir(len(steps) == 50 and [s['step'] for s in steps] == list(range(1, 51)), k + ' steps')
    ctrl[k] = steps
    if win:
        host = read('summary.json')
        pin = read('phase3.json')
        profile = read('Results/numerical-profile.json')
        exigir(
            host['cases']['P3']['status'] == 'passed' and (not host['errors']) and (host['ranks'] == n),
            k
        )
        exigir(
            host['host']['commit'] == pin['commit'] and pin['commit'].startswith('e945c4c') and (profile['profile'] == 'StaticFront') and profile['frontal_lu'] and (profile['mpi_processes'] == n) and (profile['observed_kernels'] == ['Sandybridge']),
            k
        )
        sha = pin['binary'].lower()
        cpu = host['host']['cpu']
        exigir(sha == host['host']['binary']['sha256'] == profile['executable_sha256'].lower(), k)
    else:
        env = get('environment.txt').decode()
        sha = get('binaries.sha256').decode().split()[0]
        cpu = re.search('Model name:\\s*([^\\n]+)', env)[1]
        exigir(
            'commit=e945c4c1062c01dccfafc5e0026174921086b386' in env and 'solver=frontal' in env and ('OPENBLAS_CORETYPE=Sandybridge' in env) and ('MPI processes=' + str(n) in env),
            k
        )
    meta.append(dict(
        serie=k,
        mpi=n,
        cpu=cpu,
        motor=sha,
        tiempo_log_s=float(re.search('TOTAL PROCESSING TIME:\\s*([.0-9]+)', log)[1]),
        nml=huella(get('BESLE.nml')),
        pasos=50,
        error_atras_max=max((s['backward_error'] for s in steps))
    ))
tabla(out / 'P3_series.csv', meta)
salida(out / 'P3_entradas.json', entradas)
pairs = {pair: [] for pair in itertools.combinations(sorted(series), 2)}
evid = []
for i in range(1, 51):
    cache = {}
    data = {}
    pairs_cache = {}
    for k in sorted(series):
        name = f'Results_{i}.vtk'
        fn = series[k]['carpeta'] + '/' + name
        s = ctrl[k][i - 1]
        exigir(
            s['solver'] == 'frontal' and math.isfinite(s['backward_error']) and (0 <= s['backward_error']) and (s['sha256'] == series[k]['sha256'][str(i)] == manifest[fn]),
            (k, i, 'registro')
        )
        if fn not in cache:
            cache[fn] = vtk(z.read(fn), 25920, name, s)
        else:
            for f in ('POINTS', *SOL):
                exigir(math.isclose(math.sqrt(norm2(cache[fn][f])), s[f], rel_tol=2e-12), (k, i, f))
        data[k] = cache[fn]
        evid.append(dict(
            serie=k,
            paso=i,
            archivo=fn,
            sha256=s['sha256'],
            error_atras=s['backward_error'],
            **{f: s[f] for f in SOL}
        ))
    for (a, b), ls in pairs.items():
        key = (id(data[a]), id(data[b]))
        if key not in pairs_cache:
            pairs_cache[key] = comparar(data[a], data[b])
        d = pairs_cache[key]
        ls.append(d)
        rows.append(dict(
            ref=a,
            candidato=b,
            paso=i,
            valores=d['total'],
            excesos=d['excesos'],
            L2=d['L2'],
            fraccion_max=max((v['max_fraccion'] for v in d['campos'].values())),
            pasa=d['pasa'],
            **{k + '_L2': d['campos'][k]['L2_rel'] for k in SOL},
            **{k + '_max_abs': d['campos'][k]['max_abs'] for k in SOL}
        ))
summary = []
for (a, b), ls in pairs.items():
    summary.append(dict(
        ref=a,
        candidato=b,
        pasos=len(ls),
        valores=sum((r['total'] for r in ls)),
        excesos=sum((r['excesos'] for r in ls)),
        L2_max=max((r['L2'] for r in ls)),
        L2_serie=math.sqrt(sum((r['suma_error2'] for r in ls)) / sum((r['suma_ref2'] for r in ls))),
        pasa=all((r['pasa'] for r in ls))
    ))
tabla(out / 'P3_pasos.csv', rows)
tabla(out / 'P3_pares.csv', summary)
tabla(out / 'P3_registros.csv', evid)
print(
    'P3',
    len(evid),
    len(rows),
    sum((d['pasa'] for d in summary)),
    'pares conformes',
    sum((d['excesos'] for d in rows)),
    'excesos',
    max((d['L2'] for d in rows)),
    'L2 max',
    max((d['fraccion_max'] for d in rows)),
    'fracción máxima'
)
