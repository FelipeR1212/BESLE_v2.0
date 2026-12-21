"""Revisa el informe de escritorio sin extraer archivos ni ejecutar el instalador.
Uso: python escritorio.py Resultado_BESLE.zip
Solo con --servidor se admite el ensayo de Server 2022 y se registra como ensayo.
Este control comprueba consistencia, no autentica el origen independiente del ZIP.
"""

from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import math
import re
import zipfile
import sys
from rutas import PACKAGE


def check(value, msg):
    if not value:
        raise ValueError(msg)


def goodhash(x):
    return isinstance(x, str) and bool(re.fullmatch('[0-9a-fA-F]{64}', x))


def digest(file):
    with Path(file).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def validate(file, server=False):
    pin = PACKAGE
    with zipfile.ZipFile(file) as z:
        check(
            len(z.namelist()) == len(set(z.namelist())) and sum((x.file_size for x in z.infolist())) < 64 * 1024 * 1024,
            'Inventario ZIP no válido'
        )
        js = lambda f: json.loads(z.read(f))

        def rows(f):
            return list(csv.DictReader(io.StringIO(z.read(f).decode('utf-8-sig'))))
        s = js('estado.json')
        check(
            s.get('status') == ('server_test_passed' if server else 'windows11_desktop_test_passed'),
            'Falta la finalización esperada. Estado recibido ' + str(s.get('status')) + ' en ' + str(s.get('step'))
        )
        v = js('validation.json')
        check(
            s['package'] == pin and v['binary_sha256'] == pin['binary'] and (v['commit'] == pin['commit']),
            'Revisión o motor diferente'
        )
        check(
            v['architecture'] == 'x64' and v['powershell_64bit'] is True and (v['os'] == s['os']) and (str(s['build']) == str(v['build'])) and (v['cpu_model'].strip() == s['cpu'].strip()),
            'Identidad del equipo'
        )
        check(
            s['hosted_test'] is server and all((x is (not server) for x in [s['desktop_verified'], s['windows11_native_x64'], v['windows11_native_x64'], v['windows11_client']])),
            'Indicadores de escritorio incoherentes'
        )
        if server:
            check('Server 2022' in s['os'] and int(s['build']) == 20348, 'Servidor distinto')
        else:
            check(
                int(s['build']) >= 22000 and 'Windows 11' in s['os'] and ('Server' not in s['os']) and (s['shortcut_confirmation'] == 'user_confirmed'),
                'Falta la prueba interactiva en Windows 11 x64'
            )
        tests = ['pinned_package', 'installed_and_shortcuts'] + ([] if server else ['interactive_shortcuts']) + [
            'quick_and_reference_cases',
            'original',
            'mitad',
            'normal',
            'history_400_vtk',
            'reconfigured_generators',
            'removed_only_test_install',
            'projects_preserved'
        ]
        check(
            s['checks'] == tests and v['status'] == 'regression_passed' and (v['checked_files'] == 383),
            'Controles incompletos'
        )
        check(
            all((goodhash(v[k]) for k in ['mpi_sha256', 'mpiexec_sha256', 'openblas_sha256'])) and v['mpi_version'],
            'Inventario de MPI y OpenBLAS'
        )
        check(
            v['openblas_sha256'].upper() == '4B5CBEE2ABA54A599A031023DCC0D99EBD24988954FE094CF59ED76C004781F6',
            'Biblioteca OpenBLAS distinta de la incluida'
        )
        check(z.read('antes.csv') == z.read('despues.csv'), 'El retiro modificó el inventario')
        items = rows('antes.csv')
        inv = {x['relative'].replace(chr(92), '/'): x['sha256'] for x in items}
        check(
            len(inv) == len(items) == s['files_before'] == s['files_after'] and all((goodhash(x) for x in inv.values())),
            'Inventario incompleto'
        )
        for case in ['Quick', 'P1A', 'P2A', 'P2B']:
            c = v['cases'][case]
            check(
                c['points'] == (1440 if case == 'Quick' else 576) and 0 < c['displacement_l2_m'] < math.inf and (c['numerical_profile']['executable_sha256'] == pin['binary']),
                'Regresión ' + case
            )
            files = [
                x for x in inv if x.startswith('Control/')
                and f'/{case}/' in x
                and ('/Results/Results' in x)
                and x.endswith('.vtk')
            ]
            check(len(files) == 1 and inv[files[0]] == c['sha256'], 'Inventario ' + case)
            profile = c['numerical_profile']
            check(
                profile['openblas_sha256'] == v['openblas_sha256'] and profile['mpi_processes'] == 2 and (profile['profile'] == 'Standard') and (profile['frontal_lu'] is False) and (len(profile['observed_kernels']) == 1) and bool(profile['observed_kernels'][0]),
                'Perfil inicial ' + case
            )
            if case == 'P1A':
                check(abs(c['mean_um'] / 5.0 - 1) <= 0.02, 'Media P1A')
            if case.startswith('P2'):
                check(abs(c['mean_um'] / 4.854815 - 1) <= 0.005, 'Regresión ' + case)
                check(
                    c['clamped'] == 144 and math.isfinite(c['mean_um']) and (c['guide_mean_pass'] == (abs(c['mean_um'] / 4.926 - 1) <= 0.005)),
                    'Criterio P2 ' + case
                )
        check(
            abs(v['cases']['P2A']['mean_um'] - v['cases']['P2B']['mean_um']) <= 1e-08,
            'Diferencia entre P2A y P2B'
        )
        check(s['guide_p2_pass'] == v['cases']['P2A']['guide_mean_pass'], 'Resumen P2')
        check(
            s['original']['nml'] != s['mitad']['nml'] == s['normal']['nml'] and s['original']['first'] != s['mitad']['first'],
            'Cambio de carga'
        )
        for name in ('original', 'mitad', 'normal'):
            run = s[name]
            fixed = name != 'normal'
            p = js(name + '-profile.json')
            check(
                p == run['profile'] and p['mpi_processes'] == 2 and (not p['frontal_lu']) and (p['profile'] == ('Reproducible' if fixed else 'Standard')),
                'Perfil ' + name
            )
            check(
                len(p['observed_kernels']) == 1 and p['drm_mass_solves'] == (10 if fixed else 0) and (p['stress_recovery'] == ('balanced' if fixed else 'legacy')),
                'Configuración ' + name
            )
            check(not fixed or p['observed_kernels'] == ['Sandybridge'], 'Variante ' + name)
            check(
                p['executable_sha256'] == pin['binary'] and p['openblas_sha256'] == v['openblas_sha256'],
                'Huellas de cálculo'
            )
            check(
                len(run['dlls']) == 2 and all((e['binary'] == pin['binary'] and e['msmpi'] == v['mpi_sha256'] and (e['openblas'] == v['openblas_sha256']) for e in run['dlls'])),
                'Módulos MPI de ' + name
            )
            steps = rows(name + '-vtk.csv')
            check(
                run['steps'] == len(steps) == 200 and [int(d['step']) for d in steps] == list(range(1, 201)),
                'Secuencia de ' + name
            )
            check(
                steps[0]['sha256'] == run['first'] and steps[-1]['sha256'] == run['last'],
                'Extremos de ' + name
            )
            dirs = [
                a[:-len('BESLE.log')] for a, h in inv.items() if a.startswith('Caso con espacios/') and a.endswith('/BESLE.log') and (h == run['log']) and (('/history/' in a) == fixed)
            ]
            check(
                len(dirs) == 1 and inv[dirs[0] + 'BESLE-used.nml'] == run['nml'],
                'Historial de ' + name
            )
            profile_hash = hashlib.sha256(z.read(name + '-profile.json')).hexdigest()
            check(
                inv[dirs[0] + 'Results/numerical-profile.json'].lower() == profile_hash,
                'Inventario del perfil ' + name
            )
            for row in steps:
                check(
                    inv[dirs[0] + 'Results/Results_' + row['step'] + '.vtk'] == row['sha256'],
                    'Huella VTK de ' + name + ' en ' + row['step']
                )
        return dict(
            equipo=s['os'],
            compilacion=s['build'],
            cpu=s['cpu'],
            estado=s['status'],
            prueba_interactiva_windows11=not server,
            mpi=v['mpi_version'],
            archivos_instalacion=v['checked_files'],
            archivos_proyecto=len(items),
            huellas_vtk_P0=600,
            huellas_P0_archivadas=400,
            huellas_regresion=4,
            guia_P2=s['guide_p2_pass'],
            aceptacion_cientifica='Se evalúa por separado',
            sha256_zip=digest(file)
        )

if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('file', type=Path)
    cli.add_argument('--servidor', action='store_true')
    args = cli.parse_args()
    try:
        print(json.dumps(validate(args.file, args.servidor), ensure_ascii=False, indent=2))
    except (
        ValueError,
        KeyError,
        TypeError,
        IndexError,
        OSError,
        zipfile.BadZipFile,
        RuntimeError,
        AttributeError,
        csv.Error
    ) as e:
        print('Comprobación pendiente. ' + str(e), file=sys.stderr)
        sys.exit(1)
