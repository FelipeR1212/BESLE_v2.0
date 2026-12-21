"""Lector estricto del formato ASCII de los resultados de BESLE. Requiere NumPy."""

from pathlib import Path
import csv
import hashlib
import json
import math
import re
import warnings
import numpy as np
CAMPOS = ('POINTS', 'CELLS', 'CELL_TYPES', 'Disp', 'Sigma_ij', 'sigma_VM', 'Epsilon_ij')
SOL = ('Disp', 'Sigma_ij', 'sigma_VM', 'Epsilon_ij')
NUM = re.compile(
    '(?<![A-Za-z0-9_.])[+-]?(?:(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[EeDd][+-]?\\d+)?|nan|inf(?:inity)?)(?![A-Za-z0-9_.])',
    re.I
)


def exigir(cond, msg):
    if not cond:
        raise ValueError(str(msg))


def huella(b):
    return hashlib.sha256(b).hexdigest()


def fichero(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def normalizar(b):
    return b.replace(b'\r\n', b'\n')


def salida(p, x):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(x, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf8')


def tabla(p, rows):
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter=';')
        w.writeheader()
        w.writerows(rows)


def norm2(x):
    return float(np.sum(x * x, dtype=np.float64))


def vtk(raw, n, nombre, info=None):
    if info is not None:
        exigir(huella(raw) == info['sha256'], (nombre, 'SHA-256 VTK'))
    texto = normalizar(raw).decode('ascii')
    nc = n // 3
    limites = [texto.index('\n' + k + ' ') + 1 for k in CAMPOS]
    limites.insert(3, texto.index('\nPOINT_DATA ') + 1)
    limites.append(len(texto))
    cab = [texto[:limites[0]]]
    exigir(
        cab[0].split() == ['#', 'vtk', 'DataFile', 'Version', '2.3', nombre, 'ASCII', 'DATASET', 'UNSTRUCTURED_GRID'],
        (nombre, 'cabecera')
    )
    estructura = [
        ('POINTS', n, 'double'),
        ('CELLS', nc, nc * 4),
        ('CELL_TYPES', nc),
        ('POINT_DATA', n),
        ('Disp', 3, n, 'double'),
        ('Sigma_ij', 6, n, 'double'),
        ('sigma_VM', 1, n, 'double'),
        ('Epsilon_ij', 6, n, 'double')
    ]
    anchos = dict(zip(CAMPOS, (3, 4, 1, 3, 6, 1, 6)))
    out = {}
    for i, j, h in zip(limites, limites[1:], estructura):
        titulo, datos = texto[i:j].split('\n', 1)
        exigir(titulo.split() == list(map(str, h)), (nombre, 'estructura', h))
        cab.append(titulo)
        k = h[0]
        if k == 'POINT_DATA':
            exigir(datos.split() == ['FIELD', 'Results', '4'], (nombre, h))
            cab.append(datos)
            continue
        filas = nc if k in ('CELLS', 'CELL_TYPES') else n
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            v = np.fromstring(datos.replace('D', 'E').replace('d', 'e'), dtype='float64', sep=' ')
        exigir(v.size == filas * anchos[k] and np.isfinite(v).all(), (nombre, k))
        out[k] = v.reshape(filas, anchos[k])
        if info and k in info:
            exigir(math.isclose(math.sqrt(norm2(v)), info[k], rel_tol=2e-12), (nombre, k, 'norma'))
    exigir(
        np.all(out['CELLS'][:, 0] == 3) and np.array_equal(out['CELLS'][:, 1:].ravel(), np.arange(n)) and np.all(out['CELL_TYPES'] == 5),
        (nombre, 'conectividad')
    )
    out['cabeceras'] = np.array([float(v) for v in NUM.findall('\n'.join(cab))]).reshape(-1, 1)
    exigir(norm2(out['Disp']) > 0 and norm2(out['Sigma_ij']) > 0, (nombre, 'respuesta nula'))
    if n == 25920:
        exigir(sum((v.size for v in out.values())) == 535695, (nombre, 'cantidad de valores'))
    return out


def comparar(a, b):
    exigir(a.keys() == b.keys(), 'campos')
    num = den = 0.0
    total = excesos = 0
    campos = {}
    for k, x in a.items():
        y = b[k]
        exigir(x.shape == y.shape, (k, 'dimensiones'))
        if k in ('cabeceras', 'CELLS', 'CELL_TYPES'):
            exigir(np.array_equal(x, y), (k, 'estructura'))
        d = np.abs(y - x)
        limite = 1e-09 + 1e-06 * np.abs(x)
        error, ref = (norm2(d), norm2(x))
        num += error
        den += ref
        malas = np.sum(d > limite, axis=0).tolist()
        i, j = np.unravel_index(d.argmax(), d.shape)
        campos[k] = dict(
            excesos=malas,
            max_abs=float(d[i, j]),
            max_fraccion=float(np.max(d / limite)),
            L2_rel=math.sqrt(error / ref) if ref else None,
            fila=int(i) + 1,
            componente=int(j) + 1,
            referencia=float(x[i, j]),
            candidato=float(y[i, j])
        )
        total += x.size
        excesos += sum(malas)
    l2 = math.sqrt(num / den)
    return dict(
        pasa=excesos == 0 and l2 <= 1e-10,
        total=total,
        excesos=excesos,
        L2=l2,
        suma_error2=num,
        suma_ref2=den,
        campos=campos
    )
