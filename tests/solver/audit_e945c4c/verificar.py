"""Auditoría sin ejecutar instaladores. Usar Python 3.12 y NumPy, junto a lectura.py."""

from lectura import *
import itertools
import zipfile
from rutas import DATA as base
dest = base / 'tablas'
reg = base / 'registro'


def j(p):
    return json.loads(p.read_bytes())


def read(z, n):
    return json.loads(z.read(n))

indice = j(reg / 'origen.json')


def proven(run, rev, name):
    info, = [x for x in indice['artifacts'] if x['workflow_run']['id'] == run and x['name'] == name]
    path = base / 'datos' / (str(info['id']) + '-' + name + '.zip')
    jobs = [x for x in indice['jobs'] if x['run_id'] == run]
    exigir(jobs and all((x['conclusion'] == 'success' for x in jobs)), run)
    exigir(
        info['workflow_run']['head_sha'] == rev and info['size_in_bytes'] == path.stat().st_size and ('sha256:' + fichero(path) == info['digest']),
        name
    )
    return path


def origen(os, n):
    return proven(50698566121, pack['commit'], f'controlled-linux-{n}') if os == 'linux' else proven(
        50698566024,
        pack['commit'],
        f'phase4-installed-{n}'
    )

old = 'a6623dea9f543cd10ec8342e24b40e0e0fe5bba829d86601a1481d870b84f7cf'
pack = j(reg / 'paquete.json')
rev = 'a0a0cbdb4879a6e675890f50884f586ec0cea391'


def coex():
    rows = []
    for install, remove in itertools.product(('old', 'new'), repeat=2):
        name = 'coexist-' + install + '-' + remove
        with zipfile.ZipFile(proven(50699369131, rev, name)) as z:
            r = read(z, 'report.json')
            exigir(
                r['run'] == '50699369131' and r['build'] == rev and r['passed'] and (r['cpu'] == 'AMD64'),
                name
            )
            e = r['events']
            exigir(
                r['install'][0] == install and r['uninstall'][0] == remove and (len(set(r['uninstall'])) == 2),
                name
            )
            exigir(
                e[0]['installers'] == dict(old=old, new=pack['installer'].lower()) and e[-1]['mpi'] == r['mpi'],
                name
            )
            exigir(
                e[5]['payload']['new']['BESLE.exe'] == pack['binary'].lower() and e[5]['payload']['new']['run-besle.ps1'] == pack['launcher'].lower(),
                name
            )
            exigir(
                all((not i['present'] and (not i['shortcuts']) and (i['display'] is None) for n in [0, -1] for i in e[n]['states'])),
                name
            )
            for state, v in zip(e[5]['states'], ['2.1.0', '2.1.1']):
                exigir(
                    state['present'] and state['display'] == v and (len(state['shortcuts']) == 2) and (set(state['shortcuts'].values()) == {state['folder'] + '\\run-besle.cmd'}),
                    state
                )
            sim = [q for q in e if q['event'].startswith('simulated ')]
            exigir(
                [q['steps'] for q in sim] == [2, 2, 3, 3, 3, 4] and e[12]['event'] == 'migration preserved source',
                name
            )
            last = {}
            for q in sim:
                k = q['event'].split(' ', 1)[1]
                exigir(
                    sum((f.endswith('.vtk') for f in q['outputs']['vtk'])) == q['steps'] and list(q['archives'].values()) == last.get(k, []),
                    k
                )
                last.setdefault(k, []).append(q['outputs'])
            exigir(sim[-1]['event'] == 'simulated ' + r['uninstall'][1], name)
            counts = []
            for k in r['uninstall']:
                a, b = [read(z, action + '-' + k + '.json') for action in ('before', 'after')]
                exigir(
                    len(a) > 0 and a == b and ({x.split('/')[0] for x in a} == {'old', 'new', 'migrated inputs'}),
                    name
                )
                exigir(all((re.fullmatch('[0-9a-f]{64}', v) for v in a.values())), name)
                counts.append(len(a))
            for project, seq in last.items():
                for idx, run in enumerate(seq):
                    archived = idx < len(seq) - 1
                    items = {
                        u: v for u, v in a.items() if u.startswith(project + '/') and ('/history/' in u) == archived
                    }
                    for k, h in [
                        ('BESLE.log', run['log']),
                        ('BESLE-used.nml', run['nml'])
                    ] + [('Results/' + f, v) for f, v in run['vtk'].items()]:
                        exigir(
                            any((u.endswith('/' + k) and v == h for u, v in items.items())),
                            (project, idx, k)
                        )
            rows.append(dict(
                primera_instalada=install,
                primera_retirada=remove,
                restante=r['uninstall'][1],
                simulaciones=len(sim),
                vtk=sum((x['steps'] for x in sim)),
                archivos_primer_retiro=counts[0],
                archivos_segundo_retiro=counts[1],
                cambios=0,
                entorno=r['os'],
                resultado='Cumple'
            ))
    tabla(dest / 'convivencia.csv', rows)
    print(
        'Convivencia',
        len(rows),
        sum((r['simulaciones'] for r in rows)),
        sum((r['vtk'] for r in rows))
    )


def paired():
    rows = []
    rankdata = []
    bad = []
    neg = []
    byfile = []
    sig = {}
    zips = {}
    for ranks in (2, 4, 8):
        for os in ('linux', 'windows'):
            label = f'{os}-{ranks}'
            p = origen(os, ranks)
            z = zips[label] = zipfile.ZipFile(p)
            host = read(z, 'host.json')
            sig.setdefault(os, host['binary']['sha256'])
            exigir(host['binary']['sha256'] == sig[os], label)
            if os == 'windows':
                exigir(host['binary']['sha256'] == pack['binary'].lower(), label)
                if read(z, 'phase3.json') == pack:
                    exigir(
                        host['commit'] == pack['commit'] and read(z, 'phase3.json')['installer'] == pack['installer'],
                        label
                    )
                    n = read(z, 'error-path/negative.json')
                    log = z.read('error-path/BESLE.log').decode('utf-16')
                    cons = z.read('error-path/console.log').decode(errors='replace')
                    exigir(
                        n['ranks'] == ranks and n['exit'] == 1 and (n['infog1'] == -90) and (n['binary'] == sig[os]) and n['check_passed'] and (not n['false_success']) and (not n['vtk']) and (n['solver_success'] is False),
                        label
                    )
                    exigir(
                        'MUMPS ERROR' in log and 'BESLE ABORTED' in log and ('COMPLETED!' not in log.split('MUMPS ERROR')[-1]) and ('Run completed successfully.' not in cons) and ('The simulation failed' in cons),
                        label
                    )
                    neg.append(n)
                else:
                    raise ValueError('Instalador no identificado')
    for case, N, steps in [
        ('static_shear_supported', 576, 1),
        ('groups_50', 1152, 50),
        ('transient_17280', 5760, 1)
    ]:
        prefix = f'controlled/{case}/'
        data = {}
        templates = {}
        for label, z in zips.items():
            os, n = label.split('-')
            n = int(n)
            host = read(z, 'host.json')
            metrics = read(z, prefix + 'metrics.json')
            runtime = read(z, prefix + 'runtime.json')
            log = z.read(prefix + 'BESLE.log').decode(
                'utf-16' if os == 'windows' else 'utf-8',
                errors='replace'
            )
            exigir(
                'TOTAL PROCESSING TIME' in log and 'MUMPS ERROR' not in log and ('Core: Sandybridge' in log),
                label
            )
            exigir(
                log.count('DRM mass transpose solve, n=1728 region=') == (10 if case == 'transient_17280' else 0),
                label
            )
            if case == 'groups_50':
                exigir(
                    log.count('Reuse static LU factors') == 49 and metrics['linearity_error'] <= 1e-08,
                    label
                )
            exigir(
                runtime['exit'] == 0 and len(runtime['rank_modules']) == n and (runtime['binary']['sha256'] == sig[os]),
                label
            )
            exigir(metrics['ranks'] == n and metrics['steps'] == steps, label)
            raw = z.read(prefix + 'BESLE.nml')
            exigir(re.search(b'mpi_processes\\s*=\\s*(\\d+)', raw)[1] == str(n).encode(), label)
            normalized = re.sub(b'mpi_processes\\s*=\\s*\\d+', b'mpi_processes = N', normalizar(raw))
            fs = {
                q[len(prefix):]: huella(normalizar(z.read(q))) for q in z.namelist() if q.startswith(prefix)
                and q.endswith('.dat')
            }
            fs['BESLE.nml'] = huella(normalized)
            exigir(templates.setdefault(case, fs) == fs, (label, case, 'entradas'))
            if os == 'windows':
                profile = read(z, prefix + 'Results/numerical-profile.json')
                exigir(
                    raw == z.read(prefix + 'BESLE-used.nml') and profile['profile'] == 'Reproducible' and (profile['observed_kernels'] == ['Sandybridge']) and (profile['mpi_processes'] == n) and (profile['executable_sha256'].lower() == sig[os]),
                    label
                )
                for liblist in runtime['rank_modules'].values():
                    loaded = {runtime['modules'][i]['name'].lower(): runtime['modules'][i]['sha256'] for i in liblist}
                    exigir(
                        loaded['msmpi.dll'] == host['msmpi']['sha256'] and loaded['libopenblas.dll'] == profile['openblas_sha256'].lower(),
                        label
                    )
            rankdata.append(dict(
                caso=case,
                serie=label,
                pasos=steps,
                procesos_observados=len(runtime['rank_modules']),
                motor=sig[os],
                cpu=host['cpu'],
                segundos=runtime['seconds'],
                mpi=host.get('msmpi_version', host.get('mpi_version', '')).splitlines()[0],
                kernel='Sandybridge',
                nml=huella(raw),
                entrada=fs['BESLE.nml']
            ))
        pairs = {p: [] for p in itertools.combinations(zips, 2)}
        for i in range(1, steps + 1):
            fn = 'Results.vtk' if steps == 1 else f'Results_{i}.vtk'
            vals = {k: vtk(z.read(prefix + 'Results/' + fn), N, fn) for k, z in zips.items()}
            for (a, b), ls in pairs.items():
                d = comparar(vals[a], vals[b])
                ls.append(d)
                byfile.append(dict(
                    caso=case,
                    origen=a,
                    candidato=b,
                    paso=i,
                    excesos=d['excesos'],
                    L2=d['L2'],
                    **{k: d['campos'][k]['max_abs'] for k in SOL}
                ))
                if not d['pasa']:
                    bad.append(dict(caso=case, origen=a, candidato=b, paso=i, detalle=d))
        for (a, b), ls in pairs.items():
            rows.append(dict(
                caso=case,
                origen=a,
                candidato=b,
                pasos=len(ls),
                valores=sum((r['total'] for r in ls)),
                excesos=sum((r['excesos'] for r in ls)),
                L2_max=max((r['L2'] for r in ls)),
                cumple=all((r['pasa'] for r in ls))
            ))
        print(
            case,
            len(pairs),
            sum((all((r['pasa'] for r in ls)) for ls in pairs.values())),
            max((r['L2'] for ls in pairs.values() for r in ls))
        )
    for z in zips.values():
        z.close()
    tabla(dest / 'cruces.csv', rows)
    tabla(dest / 'por_paso.csv', byfile)
    tabla(dest / 'ejecuciones.csv', rankdata)
    tabla(dest / 'prueba_de_error.csv', neg)
    salida(dest / 'fuera_de_limite.json', bad)
    print('Suma en pares', sum((r['valores'] for r in rows)), sum((r['excesos'] for r in rows)))

if __name__ == '__main__':
    coex()
    paired()
