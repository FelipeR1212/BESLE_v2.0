"""Pair the archived first steps by observed OpenBLAS kernel, preserving both directions."""
from collections import Counter
from itertools import combinations
import re
import numpy as np

from audit_e945c4c.lectura import comparar, exigir, huella, normalizar, tabla, vtk
from p0_dispatch_check import vertex_rows
from p0_precision import geometry

METHODS = ('current','baseline','baseline-strict','fast-match','matched-strict')


def observe(z, method, mode):
    path = ('' if method == 'current' else method+'/')+mode+'/'
    def read(name):
        return normalizar(z.read(path+name))
    cfg, log = read('BESLE.nml'), read('BESLE.log')
    kernels = re.findall(rb'Core:\s*(\w+)', log)
    exigir(len(kernels) == 2 and kernels[0] == kernels[1] and b'Active MPI processes: 2' in log
           and log.count(b'STEP :') == 1 and b'TOTAL PROCESSING TIME' in log, path)
    kernel = kernels[0].decode()
    exigir(kernel in (('Sandybridge',) if mode == 'half' else ('Zen','Cooperlake')), kernel)
    load = re.search(rb'box_face_2\s*=\s*([^,]+)', cfg.lower())
    exigir(load and float(load[1].replace(b'd',b'e')) == 5e7, 'Expected 50 MPa')
    if method == 'current':
        exigir(b'Stress recovery: balanced DGESV' in log and
               log.count(b'DRM mass ordered solve') == 10, 'Unknown current method')
    elif method in ('fast-match','matched-strict'):
        exigir(b'Stress recovery: legacy inverse' in log, 'Unknown matching method')
    fields = vtk(read('Results/Results_1.vtk'),1440,'Results_1.vtk')
    return dict(kernel=kernel, cfg=huella(cfg), material=huella(read('Material/Data/Isotropic/Material_9.dat')),
                mesh=huella(read('Mesh/Box/Transient.dat')), fields=fields)


def analyze(archives, output):
    """Each key is a (build, system) tuple. No single factor is assumed causal."""
    xyz, ids, _ = geometry()
    rows, locations, counts = [], [], {}
    exigir(len(archives) == 4, 'Four recorded hosts required')
    for method in METHODS:
        cfg = set()
        for mode in ('auto-blas','half'):
            series = {k:observe(v, method, mode) for k,v in archives.items()}
            cfg.update((r['cfg'],r['material'],r['mesh']) for r in series.values())
            exigir(len(cfg) == 1, 'Inputs differ within '+method)
            for f in series.values():
                field = f['fields']
                exigir(np.max(abs(field['POINTS']-field['Disp']-xyz)) < 1.e-15, 'Wrong bar geometry')
            for (left,a),(right,b) in combinations(series.items(), 2):
                ab,ba = comparar(a['fields'],b['fields']),comparar(b['fields'],a['fields'])
                info = dict(method=method, mode=mode, left='/'.join(left), right='/'.join(right),
                            kernel_left=a['kernel'], kernel_right=b['kernel'])
                groups = vertex_rows(a['fields'],b['fields'],ids,xyz)
                exigir(sum(len(g['rows']) for g in groups) == ab['excesos'], 'Unmapped violation')
                locations.extend(dict(**info, **g) for g in groups)
                match = bool(ab['pasa'] and ba['pasa'])
                key = 'fixed' if mode=='half' else 'same' if a['kernel']==b['kernel'] else 'different'
                tag = ('current' if method=='current' else 'historical_algorithm')+'/'+key
                counts.setdefault(tag,Counter())['passed' if match else 'failed'] += 1
                rows.append(dict(**info, passed_both=match, forward=ab['excesos'], reverse=ba['excesos'],
                                 l2_forward=ab['L2'], l2_reverse=ba['L2']))
    exigir(len(rows)==60, 'Incomplete pairs')
    tabla(output/'kernels.csv',rows)
    if locations:
        tabla(output/'kernel_sites.csv',locations)
    return {key:dict(value) for key,value in counts.items()}
