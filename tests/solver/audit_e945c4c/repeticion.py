"""Revisión del transitorio grande con configuraciones repetidas en cada equipo."""

from verificar import *
run = 50699369189


def main():
    labels = []
    rows = []
    excess = []
    sims = []
    errors = []
    lib = {}
    data = {}
    meta = {}
    inputs = set()
    for stage in ['paired', 'sweep']:
        for n in (2, 4, 8):
            for os in ('linux', 'windows'):
                a = f'{os}-{n}'
                if stage == 'paired':
                    p = origen(os, n)
                else:
                    p = proven(run, rev, 'sweep-' + a)
                with zipfile.ZipFile(p) as z:
                    host = read(z, 'host.json')
                    machine = p.stem
                    cpu = host['cpu'].strip()
                    vendor = 'AMD' if 'AMD' in cpu else 'Intel' if 'INTEL' in cpu.upper() else 'Otro'
                    enforce = 'windows' == os
                    order = [n] if stage == 'paired' else read(z, 'sequence.json')
                    exigir(
                        host['commit'] == (rev if stage == 'sweep' and (not enforce) else pack['commit']),
                        machine
                    )
                    if stage == 'sweep':
                        exigir(
                            len(order) == 4 and order[0] == order[-1] == n and (set(order) == {2, 4, 8}),
                            (machine, order)
                        )
                        if enforce:
                            exigir(host['installer_sha256'] == pack['installer'].lower(), machine)
                            fault = read(z, 'error-path/negative.json')
                            cons = z.read('error-path/console.log').decode(errors='replace')
                            log = z.read('error-path/BESLE.log').decode('utf-16', errors='replace')
                            exigir(
                                fault['exit'] == 1 and fault['infog1'] == -90 and (fault['vtk'] == 0) and (not fault['false_success']) and fault['check_passed'] and (fault['binary'] == pack['binary'].lower()) and ('BESLE ABORTED' in log) and ('The simulation failed' in cons) and ('Run completed successfully.' not in cons),
                                machine
                            )
                            errors.append(dict(equipo=machine, **fault))
                    for i, ranks in enumerate(order, 1):
                        prefix = ('' if stage == 'paired' else f'sample-{i}/') + 'controlled/transient_17280/'

                        def sub(name):
                            return z.read(prefix + name)
                        metrics = read(z, prefix + 'metrics.json')
                        runtime = read(z, prefix + 'runtime.json')
                        log = sub('BESLE.log').decode('utf-16' if enforce else 'utf-8', errors='replace')
                        exigir(
                            'TOTAL PROCESSING TIME' in log and (not re.search('MUMPS ERROR|BESLE ABORTED|Message truncated', log)),
                            p
                        )
                        exigir(
                            'Core: Sandybridge' in log and log.count('DRM mass transpose solve, n=1728 region=') == 10,
                            p
                        )
                        exigir(
                            runtime['exit'] == 0 and len(runtime['rank_modules']) == ranks and (runtime['binary']['sha256'] == host['binary']['sha256']),
                            p
                        )
                        exigir(
                            metrics['ranks'] == ranks and metrics['steps'] == 1 and (metrics['DOF'] == 17280),
                            p
                        )
                        hashes = set()
                        for liblist in runtime['rank_modules'].values():
                            mods = [runtime['modules'][m] for m in liblist]
                            blas, = [m['sha256'] for m in mods if 'openblas' in m['name'].lower()]
                            mpi, = set((m['sha256'] for m in mods if re.search(
                                '^(msmpi.dll|libmpi\\.so.*)$',
                                m['name'],
                                re.I
                            )))
                            hashes.add((blas, mpi))
                        (blas, mpi), = hashes
                        exigir(
                            lib.setdefault(os, (host['binary']['sha256'], blas, mpi)) == (host['binary']['sha256'], blas, mpi),
                            p
                        )
                        inp = normalizar(sub('BESLE.nml'))
                        exigir(int(re.search(b'mpi_processes\\s*=\\s*(\\d+)', inp)[1]) == ranks, p)
                        inputs.add((
                            huella(re.sub(b'mpi_processes\\s*=\\s*\\d+', b'mpi_processes = N', inp)),
                            huella(normalizar(sub('Mesh/Box/Bar.dat'))),
                            huella(normalizar(sub('Material/Data/Isotropic/Material_9.dat')))
                        ))
                        if enforce:
                            profile = read(z, prefix + 'Results/numerical-profile.json')
                            exigir(
                                sub('BESLE.nml') == sub('BESLE-used.nml') and profile['observed_kernels'] == ['Sandybridge'] and (profile['profile'] == 'Reproducible') and (profile['mpi_processes'] == ranks) and (profile['drm_mass_solves'] == 10) and (profile['executable_sha256'].lower() == host['binary']['sha256'] == pack['binary'].lower()) and (profile['openblas_sha256'].lower() == blas) and (mpi == host['msmpi']['sha256']),
                                p
                            )
                        k = machine + '-' + str(i)
                        labels.append(k)
                        raw = sub('Results/Results.vtk')
                        val = data[k] = vtk(raw, 5760, 'Results.vtk')
                        s = meta[k] = dict(
                            serie=k,
                            equipo=machine,
                            lote=stage,
                            sistema=os,
                            proveedor=vendor,
                            procesador=cpu,
                            mpi=ranks,
                            segundos=runtime['seconds'],
                            motor=host['binary']['sha256'],
                            openblas=blas,
                            mpi_cargado=mpi,
                            vtk=huella(raw),
                            sigma12_4683_MPa=val['Sigma_ij'][4682, 5]
                        )
                        sims.append(s)
    exigir(len(inputs) == 1 and len(labels) == 30, 'configuración o número de salidas')
    for a, b in itertools.combinations(labels, 2):
        x, y = (data[a], data[b])
        u, v = (meta[a], meta[b])
        d = comparar(x, y)
        rows.append(dict(
            origen=a,
            candidato=b,
            grupo='inicial' if u['lote'] == v['lote'] == 'paired' else 'repeticion' if u['lote'] == v['lote'] == 'sweep' else 'cruzado',
            mismo_equipo=u['equipo'] == v['equipo'],
            mismo_sistema=u['sistema'] == v['sistema'],
            mismo_proveedor=u['proveedor'] == v['proveedor'],
            mismo_modelo=u['procesador'] == v['procesador'],
            mismo_mpi=u['mpi'] == v['mpi'],
            mpi_a=u['mpi'],
            mpi_b=v['mpi'],
            excesos=d['excesos'],
            L2=d['L2'],
            pasa=d['pasa'],
            **{k + '_L2': d['campos'][k]['L2_rel'] for k in SOL}
        ))
        for campo in CAMPOS:
            if sum(d['campos'][campo]['excesos']) == 0:
                continue
            dif = abs(x[campo] - y[campo])
            tol = 1e-09 + 1e-06 * abs(x[campo])
            for m, c in np.argwhere(dif > tol):
                point = 1000 * (x['POINTS'][m] - x['Disp'][m])
                excess.append(dict(
                    origen=a,
                    candidato=b,
                    campo=campo,
                    muestra=m + 1,
                    componente=c + 1,
                    x_mm=point[0],
                    y_mm=point[1],
                    z_mm=point[2],
                    referencia=x[campo][m, c],
                    calculado=y[campo][m, c],
                    delta=dif[m, c],
                    limite=tol[m, c],
                    cociente=dif[m, c] / tol[m, c]
                ))
    exigir(sum((r['excesos'] for r in rows)) == len(excess), 'total')
    tabla(dest / 'transitorio_series.csv', sims)
    tabla(dest / 'transitorio_pares.csv', rows)
    if excess:
        tabla(dest / 'transitorio_excesos.csv', excess)
    salida(dest / 'transitorio_excesos.json', excess)
    tabla(dest / 'error_repeticion.csv', errors)
    groups = dict(
        total=rows,
        original=[r for r in rows if r['grupo'] == 'inicial'],
        barrido=[r for r in rows if r['grupo'] == 'repeticion'],
        mismo_equipo=[r for r in rows if r['mismo_equipo']],
        repetido=[r for r in rows if r['mismo_equipo'] and r['mismo_mpi']],
        misma_marca=[r for r in rows if r['mismo_proveedor']],
        distinta_marca=[r for r in rows if not r['mismo_proveedor']],
        mismo_modelo=[r for r in rows if r['mismo_modelo']]
    )
    for rank in [2, 4, 8]:
        groups['entre_sistemas_' + str(rank)] = [
            r for r in rows if not r['mismo_sistema']
            and r['mismo_mpi']
            and (r['mpi_a'] == rank)
        ]
    summary = {}
    for name, group in groups.items():
        summary[name] = dict(
            pares=len(group),
            cumple=sum((r['pasa'] for r in group)),
            excesos=sum((r['excesos'] for r in group)),
            L2=max((r['L2'] for r in group), default=None)
        )
    salida(dest / 'resumen_transitorio.json', summary)
    print(summary)
    print(
        'Muestras',
        sorted({(r['campo'], int(r['componente']), int(r['muestra'])) for r in excess})[:25]
    )

if __name__ == '__main__':
    main()
