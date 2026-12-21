"""Control de continuidad. Lee los registros existentes, sin ejecutar simulaciones."""

from lectura import *
from escritorio import validate
from collections import Counter
from zipfile import ZipFile
from rutas import DATA as b
t = b / 'tablas'
d = b / 'datos'
reg = b / 'registro'


def J(f):
    return json.loads(f.read_bytes())


def rows(name):
    return list(csv.DictReader((t / name).open(encoding='utf-8-sig'), delimiter=';'))

pin = J(reg / 'paquete.json')
for file, blob in J(reg / 'fuentes.json').items():
    source_root = Path(__file__).resolve().parents[3]
    source_file = (source_root / file).resolve()
    exigir(source_file.is_relative_to(source_root), file)
    raw = source_file.read_bytes().replace(b'\r\n', b'\n')
    exigir(hashlib.sha1(('blob ' + str(len(raw)) + chr(0)).encode() + raw).hexdigest() == blob, file)
source = J(reg / 'origen.json')
sig = J(reg / 'huellas_github.json')
for i, name, rid, rev, h, size in sig:
    meta, = [a for a in source['artifacts'] if a['id'] == i]
    exigir(
        meta['name'] == name and meta['digest'] == 'sha256:' + h and (size == meta['size_in_bytes']) and (meta['workflow_run']['id'] == rid) and (meta['workflow_run']['head_sha'] == rev),
        name
    )
    if not name.startswith(('phase3-windows', 'general-linux')):
        path = d / f'{i}-{name}.zip'
        exigir(fichero(path) == h and path.stat().st_size == size, name)
for k in ('L2', 'L4', 'L8', 'W2', 'W4', 'W8'):
    p = b / 'General' / k
    raw = (p / 'BESLE.log').read_text()
    rs = re.findall('FRONT residual (\\d+)\\s+(\\S+)\\s+(\\S+)', raw)
    steps = J(p / 'steps.json')
    exigir(
        len(rs) == len(steps) == 50 and raw.count('FRONT factorized order and peak front bytes 77760 ') == 1 and ('FRONT verified right-hand sides: 50' in raw),
        k
    )
    for i, (r, x) in enumerate(zip(rs, steps), 1):
        exigir(
            int(r[0]) == i == x['step'] and float(r[1]) == x['backward_error'] and (0 <= float(r[1]) <= 1e-10) and math.isfinite(float(r[2])),
            (k, i)
        )
    if k.startswith('W'):
        with ZipFile(d / ('caras-' + k[-1] + '.zip')) as z:
            exigir(
                z.read('summary.json') == (p / 'summary.json').read_bytes() and z.read('phase3.json') == (p / 'phase3.json').read_bytes(),
                k
            )
with ZipFile(next(d.glob('*-besle-*.zip'))) as z:
    file = 'BESLE-2.1.1-Windows-x64-Setup.exe'
    exigir(
        huella(z.read('dist/' + file)) == pin['installer'].lower() == z.read('dist/' + file + '.sha256').decode().split()[0] == J(reg / 'paquete_escritorio.json')['inventario'][file],
        file
    )
    manifest = {r.split(
        ' *./',
        1
    )[1]: r[:64] for r in z.read('packaging/windows/stage/BUNDLED-FILES.sha256').decode().splitlines()}
    exigir(
        len(manifest) == 383 and manifest['BESLE.exe'] == pin['binary'].lower() and (manifest['run-besle.ps1'] == pin['launcher'].lower()),
        'inventario'
    )
    rechazo = json.loads(z.read(next((
        q for q in z.namelist() if '/desktop-rejection/' in q
        and q.endswith('validation.json')
    ))))
    exigir(
        rechazo['status'] == 'unsupported_target' and (not rechazo['windows11_native_x64']),
        'rechazo de servidor'
    )
with ZipFile(next(d.glob('*-windows11-arm64.zip'))) as z:
    arm = json.loads(z.read('prerequisite.json'))
    exigir(not arm['simulation_ran'] and (not arm['application_installed']), 'ARM64')
path = next(d.glob('*-server-rehearsal.zip'))
desk = validate(path, True)
exigir(desk == J(t / 'ensayo_servidor.json'), 'auditoría servidor')
try:
    validate(path)
except ValueError:
    pass
else:
    raise ValueError('El ensayo de servidor no puede sustituir una prueba de escritorio')


def count(f, q=None, req='pasa'):
    data = rows(f)
    if q is not None:
        data = [r for r in data if q(r)]
    return [sum((r[req] == 'True' for r in data)), len(data)]

main = lambda r: r['caso'] == 'P0' and '_' not in r['origen'] + r['candidato']
z = J(t / 'aceptacion_e945c4c.json')
results = dict(
    P0=count('cobertura_pares.csv', main),
    T3=count('cobertura_pares.csv', lambda r: r['caso'] == 'T3'),
    P1=count('cobertura_pares.csv', lambda r: r['caso'].startswith('P1')),
    P2=count('cobertura_pares.csv', lambda r: r['caso'].startswith('P2')),
    P3=count('P3_pares.csv'),
    P3_pasos=count('P3_pasos.csv'),
    transitorio=count('transitorio_pares.csv'),
    cortante_apoyado=count('cruces.csv', lambda r: r['caso'] == 'static_shear_supported', 'cumple'),
    rampa=count('cruces.csv', lambda r: r['caso'] == 'groups_50', 'cumple')
)
exigir(
    results == dict(P0=[15] * 2, T3=[15] * 2, P1=[20] * 2, P2=[20] * 2, P3=[15] * 2, P3_pasos=[750] * 2, transitorio=[435] * 2, cortante_apoyado=[15] * 2, rampa=[15] * 2),
    'resultados por perfil'
)
checks = Counter((x['status'] for x in z['checks'].values()))
faults = rows('prueba_de_error.csv') + rows('error_repeticion.csv')
exigir(
    len(faults) == 6 and all((f['infog1'] == '-90' and f['exit'] == '1' and (f['false_success'] == 'False') and (f['vtk'] == '0') for f in faults)),
    'MUMPS'
)
exigir(
    len(rows('convivencia.csv')) == 4 and all((r['cambios'] == '0' for r in rows('convivencia.csv'))),
    'convivencia'
)
exigir(
    checks == {'passed': 93, 'failed': 16} and len(rows('instalado_44.csv')) == 44 and (len(rows('P3_registros.csv')) == 300) and (len(J(t / 'cambios_109.json')) == 6) and (z['status'] == 'blocked'),
    'dictamen'
)
exigir(all((r['motor'] == pin['binary'].lower() for r in rows('instalado_44.csv'))), 'procedencia')
result = dict(
    fecha_colombia='2026-12-21',
    paquete=pin,
    verificador_escritorio='bae5f526e36559d66b62deffc820ff09e59d5ae9',
    artefactos_cotejados=len(sig),
    criterios=checks,
    parejas_o_pasos_conformes_y_totales=results,
    controles_negativos_MUMPS=len(faults),
    convivencia=4,
    escritorio_servidor=desk,
    arm64=arm,
    instalacion_interactiva_Windows11_x64='pendiente de evidencia del equipo de destino',
    aceptacion_numerica=z['status'],
    fase5='abierta',
    publicacion='bloqueada'
)
salida(t / 'estado_actual.json', result)
print(
    'Control documental correcto. Fase 5 abierta. Aceptación del candidato:',
    z['status'],
    dict(checks)
)
