"""Tabla por caso y por número de procesos. Cada fila conserva su perfil y su fuente."""

from lectura import *
from zipfile import ZipFile
from rutas import DATA as b
t = b / 'tablas'
d = b / 'datos'
binary = json.loads((b / 'registro/paquete.json').read_bytes())['binary'].lower()


def read(f):
    return list(csv.DictReader((t / f).open(encoding='utf-8-sig'), delimiter=';'))


def file(pat):
    return next(d.glob(pat))

rows = []


def add(case, n, prof, log, sha, steps, engine, decision):
    exigir(engine == binary, (case, n))
    rows.append(dict(
        caso=case,
        mpi=n,
        perfil=prof,
        pasos=steps,
        ejecucion='completa',
        justificacion=decision,
        sha256_motor=engine,
        sha256_registro=sha,
        ruta_registro=log
    ))

for r in read('instalado_44.csv'):
    c = r['caso']
    n = int(r['procesos'])
    note = {
        'static_shear': 'Fuera en Z para los tres recuentos. Cruce con Linux fuera con 4 MPI.',
        'P2A': 'Área conforme. Media histórica fuera.',
        'P2B': 'Área conforme. Media histórica fuera.',
        'groups_50': '54 excesos frente a Linux.',
        'transient_17280': '4950 excesos frente a Linux.'
    }.get(c, 'Criterio de ejecución cumplido. Consultar comparacion_109.csv para el alcance del cruce.')
    add(
        c,
        n,
        r['perfil'],
        file('*-besle-*.zip').name + ' / ' + r['ruta'] + 'BESLE.log',
        r['registro'],
        r['pasos'],
        r['motor'],
        note
    )
for n in [2, 4, 8]:
    p = file(f'*-phase4-installed-{n}.zip')
    with ZipFile(p) as z:
        for c, f, steps in [
            ('P0_50MPa', 'p0-fixed/', 200),
            ('multireg_tension', 'three-fixed/', 1),
            ('groups_50', 'controlled/groups_50/', 50),
            ('transient_17280', 'controlled/transient_17280/', 1),
            ('static_shear_supported', 'controlled/static_shear_supported/', 1)
        ]:
            k = 'Results/' if f.startswith('controlled/') else ''
            profile = json.loads(z.read(f + k + 'numerical-profile.json'))
            exigir(profile['mpi_processes'] == n and profile['profile'] == 'Reproducible', (c, n))
            add(
                c,
                n,
                profile['profile'],
                p.name + ' / ' + f + 'BESLE.log',
                huella(z.read(f + 'BESLE.log')),
                steps,
                profile['executable_sha256'].lower(),
                'Pares conformes en el perfil reproducible.'
            )
    p = file('caras-' + str(n) + '.zip')
    with ZipFile(p) as z:
        for c in ['P1A', 'P1B', 'P2A', 'P2B']:
            profile = json.loads(z.read(c + '/Results/numerical-profile.json'))
            add(
                c,
                n,
                profile['profile'],
                p.name + ' / ' + c + '/BESLE.log',
                huella(z.read(c + '/BESLE.log')),
                1,
                profile['executable_sha256'].lower(),
                'Pares conformes. Área conforme. Media histórica fuera.' if c.startswith('P2') else 'Pares y criterio físico conformes.'
            )
    p = b / 'General' / f'W{n}'
    profile = json.loads((p / 'Results/numerical-profile.json').read_bytes())
    add(
        'P3_General',
        n,
        profile['profile'],
        f'General/W{n}/BESLE.log',
        fichero(p / 'BESLE.log'),
        50,
        profile['executable_sha256'].lower(),
        'Método frontal experimental. 15 pares conformes en 50 pasos.'
    )
exigir(len(rows) == 74 and len({r['caso'] for r in rows}) == 18, 'cobertura')
for name in {r['caso'] for r in rows}:
    exigir({r['mpi'] for r in rows if r['caso'] == name} == {2, 4, 8}, name)
tabla(t / 'matriz_instalador.csv', sorted(rows, key=lambda r: (r['caso'], r['mpi'], r['perfil'])))
print(len(rows), 'filas con registro y motor. 18 casos por 3 recuentos MPI, con perfiles adicionales.')
