"""Cobertura complementaria del instalado. Solo procesa archivos. No cambia el dictamen de los 109 controles."""

from verificar import *
from collections import defaultdict
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from regression import metrics
from tempfile import TemporaryDirectory
from itertools import combinations
from contextlib import ExitStack, redirect_stdout
from io import StringIO


def nml(z, prefix, n):
    raw = normalizar(z.read(prefix + 'BESLE.nml'))
    exigir(int(re.search(b'mpi_processes\\s*=\\s*(\\d+)', raw)[1]) == n, prefix)
    return huella(re.sub(b'mpi_processes\\s*=\\s*\\d+', b'mpi_processes = N', raw))


def comparaciones(nombre, series, N, pasos, fnames, grupo, det, pares=None):
    pares = list(combinations(series, 2)) if pares is None else pares
    ag = defaultdict(list)
    for i in range(1, pasos + 1):
        fn = 'Results.vtk' if pasos == 1 else f'Results_{i}.vtk'
        byhash = {}
        datos = {}
        for k, (z, pre) in series.items():
            raw = z.read(pre + fn)
            sig = huella(raw)
            if sig not in byhash:
                byhash[sig] = vtk(raw, N, fn)
            datos[k] = byhash[sig]
            fnames.append(dict(caso=nombre, serie=k, paso=i, archivo=pre + fn, sha256=sig))
        for a, b in pares:
            d = comparar(datos[a], datos[b])
            ag[a, b].append(d)
            det.append(dict(
                caso=nombre,
                origen=a,
                candidato=b,
                paso=i,
                excesos=d['excesos'],
                L2=d['L2'],
                pasa=d['pasa'],
                **{k + '_L2': d['campos'][k]['L2_rel'] for k in SOL},
                **{k + '_excesos': sum(d['campos'][k]['excesos']) for k in SOL}
            ))
    for (a, b), ls in ag.items():
        grupo.append(dict(
            caso=nombre,
            origen=a,
            candidato=b,
            pasos=pasos,
            valores=sum((r['total'] for r in ls)),
            excesos=sum((r['excesos'] for r in ls)),
            pasos_fuera=','.join((str(i) for i, v in enumerate(ls, 1) if not v['pasa'])),
            L2_max=max((r['L2'] for r in ls)),
            pasa=all((r['pasa'] for r in ls))
        ))
    print(
        nombre,
        len(ag),
        sum((all((r['pasa'] for r in ls)) for ls in ag.values())),
        max((r['L2'] for ls in ag.values() for r in ls)),
        flush=True
    )


def main():
    fnames = []
    grupo = []
    det = []
    ej = []
    caras = []
    env = {}
    with ExitStack() as stack:
        op = lambda f: stack.enter_context(zipfile.ZipFile(f))
        zips = {o[0].upper() + str(n): op(origen(o, n)) for o in ['linux', 'windows'] for n in (2, 4, 8)}
        for case, N, pasos in [('P0', 1440, 200), ('T3', 2700, 1)]:
            series = {}
            inputs = set()
            isP0 = case == 'P0'
            for k, z in zips.items():
                win = k[0] == 'W'
                n = int(k[1])
                folders = (['p0-fixed'] if win else ['balanced-fixed']) if isP0 else ['three-fixed']
                if k == 'L8' and isP0:
                    folders += ['balanced-shared']
                if k == 'W2' and isP0:
                    folders += ['p0-standard']
                for f in folders:
                    pre = f + '/'
                    prefix = pre if win else pre + 'Results/'
                    auto = f == 'p0-standard'
                    label = k + (
                        '_estandar' if auto else '_sin_reuso' if k == 'L8'
                        and f == 'balanced-fixed' else ''
                    )
                    series[label] = (z, prefix)
                    host = read(z, 'host.json')
                    rt = read(z, pre + 'runtime.json')
                    exigir(
                        rt['exit'] == 0 and rt['binary']['sha256'] == host['binary']['sha256'] and (len(rt['rank_modules']) == n) and (host['commit'] == pack['commit']),
                        label
                    )
                    libraries = set()
                    for mods in rt['rank_modules'].values():
                        names = [rt['modules'][m] for m in mods]
                        blas, = set((o['sha256'] for o in names if 'openblas' in o['name'].lower()))
                        mpi, = set((o['sha256'] for o in names if re.search(
                            '^(msmpi.dll|libmpi\\.so.*)$',
                            o['name'],
                            re.I
                        )))
                        libraries.add((blas, mpi))
                    (blas, mpi), = libraries
                    key = (rt['binary']['sha256'], blas, mpi)
                    exigir(env.setdefault(k[0], key) == key, label)
                    pin = nml(z, pre, n)
                    dats = {
                        Path(a).name: huella(normalizar(z.read(a))) for a in z.namelist() if a.startswith(pre)
                        and a.endswith('.dat')
                    }
                    exigir(len(dats) == 2, label)
                    inputs.add((pin, tuple(sorted(dats.items()))))
                    if isP0:
                        exigir(b'5.0000000000000000d7' in z.read(pre + 'BESLE.nml'), label)
                    log = z.read(pre + 'BESLE.log').decode(
                        'utf-16' if win else 'utf-8',
                        errors='replace'
                    )
                    exigir(
                        'TOTAL PROCESSING TIME' in log and 'BESLE ABORTED' not in log and ('MUMPS ERROR' not in log) and ('Message truncated' not in log),
                        label
                    )
                    exigir(
                        list(map(int, re.findall('\\*+ STEP :\\s*(\\d+)', log))) == list(range(1, pasos + 1)),
                        label
                    )
                    kernel, = set(re.findall('Core: (\\w+)', log))
                    exigir(auto or kernel == 'Sandybridge', label)
                    reuses = log.count('Reuse transient LU factors')
                    exigir(reuses == 199 * int(isP0 and label in ['L8', 'W8']), label)
                    exigir(
                        log.count('DRM mass transpose solve, n=432 region=') == 10 * int(isP0 and (not auto)),
                        label
                    )
                    if isP0:
                        exigir(log.count('Initialize an instance of the package') + reuses == 200, label)
                    else:
                        exigir(
                            not (n == 8 and ('Ordering based on SCOTCH' not in log or not re.search('Number of split nodes\\s*=\\s*0\\b', log))),
                            label
                        )
                    if win:
                        prof = read(z, pre + 'numerical-profile.json')
                        exigir(
                            read(z, 'phase3.json') == pack and prof['executable_sha256'].lower() == pack['binary'].lower() == key[0] and (prof['openblas_sha256'].lower() == blas) and (mpi == host['msmpi']['sha256']),
                            label
                        )
                        exigir(
                            prof['mpi_processes'] == n and prof['profile'] == ('Standard' if auto else 'Reproducible') and (prof['observed_kernels'] == [kernel]) and (z.read(pre + 'BESLE.nml') == z.read(pre + 'BESLE-used.nml')),
                            label
                        )
                    mean = float(vtk(
                        z.read(prefix + 'Results.vtk'),
                        2700,
                        'Results.vtk'
                    )['Sigma_ij'][:, 0].mean()) if not isP0 else None
                    if mean is not None:
                        exigir(abs(mean - 100) < 1, label)
                    ej.append(dict(
                        caso=case,
                        serie=label,
                        mpi=n,
                        carpeta=f,
                        procesador=host['cpu'],
                        motor=key[0],
                        mpi_sha256=mpi,
                        openblas=blas,
                        kernel=kernel,
                        registros_procesos=len(rt['rank_modules']),
                        pasos=pasos,
                        reusos=reuses,
                        segundos=rt['seconds'],
                        nml_normalizado=pin,
                        sigma11_MPa=mean
                    ))
            exigir(len(inputs) == 1, case + ' entradas')
            if isP0:
                pares = list(combinations(['L2', 'L4', 'L8', 'W2', 'W4', 'W8'], 2)) + [
                    ('L8_sin_reuso', 'L8'),
                    ('L8_sin_reuso', 'W8'),
                    ('W2', 'W2_estandar')
                ]
            else:
                pares = None
            comparaciones(case, series, N, pasos, fnames, grupo, det, pares)
        tabla(dest / 'P0_T3_ejecuciones.csv', ej)
        tabla(dest / 'cobertura_pasos.csv', det)
        tabla(dest / 'cobertura_pares.csv', grupo)
        tabla(dest / 'cobertura_huellas.csv', fnames)
        zl = op(next((base / 'datos').glob('*-solver-linux.zip')))
        zw = {n: op(base / 'datos' / f'caras-{n}.zip') for n in (2, 4, 8)}
        for name in ['P1A', 'P1B', 'P2A', 'P2B', 'half-fixed', 'half-auto']:
            pref = name + '/'
            series = {}
            hashes = set()
            half = name.startswith('half')
            if not half:
                for n, pre in [(2, pref), (4, 'reference/n4/' + pref)]:
                    hashes.add(nml(zl, pre, n))
                    series['L' + str(n)] = (zl, pre + 'Results/')
            for n, z in zw.items():
                summary = read(z, 'summary.json')
                r = summary['cases'][name]
                prof = read(z, pref + 'Results/numerical-profile.json')
                exigir(
                    read(z, 'phase3.json') == pack and summary['host']['binary']['sha256'] == pack['binary'].lower() == prof['executable_sha256'].lower() and (not summary['errors']) and (r['status'] == 'passed') and (r['nml']['sha256'] == huella(z.read(pref + 'BESLE.nml'))),
                    name
                )
                exigir(
                    prof['mpi_processes'] == n and (name == 'half-auto' or prof['observed_kernels'] == ['Sandybridge']),
                    name
                )
                hashes.add(nml(z, pref, n))
                series['W' + str(n)] = (z, pref + 'Results/')
                met = {}
                if not half:
                    with TemporaryDirectory() as temp:
                        folder = Path(temp) / name
                        folder.mkdir()
                        for f in (
                            'BESLE.log',
                            'BESLE.nml',
                            'BESLE-used.nml',
                            'Results/Results.vtk',
                            'Results/run_parameters.txt'
                        ):
                            a = folder / f
                            a.parent.mkdir(exist_ok=True)
                            a.write_bytes(z.read(pref + f))
                        with redirect_stdout(StringIO()):
                            met = metrics(name, folder, n, True)
                        exigir(math.isclose(met['ux'], r['metrics']['ux'], rel_tol=1e-12), name)
                caras.append(dict(
                    caso=name,
                    mpi=n,
                    procesador=summary['host']['cpu'],
                    perfil=prof['profile'],
                    nucleo=prof['observed_kernels'][0],
                    motor=prof['executable_sha256'].lower(),
                    estado_ejecucion=r['status'],
                    ux_m=met.get('ux'),
                    promedio_area_m=met.get('initial_face', {}).get('area_mean_m'),
                    control_area=met.get('area_reference', {}).get('status'),
                    guia=met.get('guide_mean_pass'),
                    tiempo_s=r['seconds']
                ))
            exigir(len(hashes) == 1, name)
            comparaciones(name, series, 1440 if half else 576, 1, fnames, grupo, det)
        tabla(dest / 'caras_y_media_carga.csv', caras)
    tabla(dest / 'cobertura_pasos.csv', det)
    tabla(dest / 'cobertura_pares.csv', grupo)
    tabla(dest / 'cobertura_huellas.csv', fnames)

if __name__ == '__main__':
    main()
