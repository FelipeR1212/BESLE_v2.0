"""Offline diagnosis of P2 against the original Linux v2.0.1 solver.

Inputs are immutable Actions ZIPs. Keep the six installed mean checks separate
from the other comparisons. Neither a peak nor a smaller subset is a substitute.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from group_cases import cube
from candidate_matrix import decode
from p2_envelope import inspect
from p2_face import area_check, measure_face
from p2_sampling import FIXTURE
from profile_matrix import record
from published_p2 import analyse, installation, past_failure, OLD_ENGINE

FIRST = 'e35d90fe65992a8203e6db27cb3f4a16799bda19'
SECOND = 'd17fbfb70b6a1a9e1d47391931702c6959956150'
UPSTREAM = 'de44859070a0bfdbf1e94997a6f443cb6f9e4320'
SOURCES = '4c0ec86468892e4dbad2cb25f56ce8e6d5d281b551453e9157e796e244b064b6'
VARIANTS = '1aaec8e1c1e1171045894f1737c061b734fb7afd4921e2b98ed2d5905bca8782'
ARCHIVES = {
    '17995546656-p2-isolation-linux.zip': '4fbc5c84c52c7dc68c840837e169aa13c41c68f534604c6a5e72f56219bc35b8',
    '17920797049-p2-published.zip': '55d974c087ef21838e7fda527d9d207f0e784efcf09e2aa22b7be95a60d55140',
    '17961284940-besle-2.1.1-windows-x64.zip': '1f72af401d2fc279988c963ae314cc4b7f71870d02f9cdff6f8c7b2addcc6ddf',
    '17994833481-p2-native-linux.zip': '3c085f7268984223e41ca17d4805708544e0de954403f69345e4d5772cb6c078',
    '17994919731-p2-native-windows.zip': '0cd35e5065a5fc04ef5cf1944583c6194ec742dc008e34adf231c2850d10015a',
}
INSTALLED = 'b9f2c66a115379c9e4e17ea732e41ef7420633bfac7b4677cba16cd1bb5bfb54'
CASES = ('P1A', 'P1B', 'P2A', 'P2B')
MODES = ('original', 'strict', 'windows', 'baseline', 'clamp', 'normals', 'both')
MAIN = [(c, n, 0) for c in CASES[2:] for n in (2, 4, 8)]
TARGETS = [(c, 2, 0) for c in CASES[:2]] + MAIN + [('P2A', 2, k) for k in (1, 2, 3)]
NAME = 'Results.vtk'
FIELD = 'Results/'+NAME
CENTER = np.array([0, .005, .005])
VOIGT = ([0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1])


def rotation(k):
    """Right-handed quarter turns about the load axis through the face centre."""
    exigir(k in range(4), 'quarter turns')
    return np.linalg.matrix_power(np.array([[1,0,0],[0,0,-1],[0,1,0]]), k)


def undo(fields, turns):
    """Express the fields in the original frame. Never permute VTK rows."""
    if turns == 0:
        return fields
    q = rotation(turns)
    transformed = dict(fields)
    transformed['POINTS'] = (fields['POINTS']-CENTER) @ q + CENTER
    transformed['Disp'] = fields['Disp'] @ q
    for key in ('Sigma_ij', 'Epsilon_ij'):
        t = fields[key][:, [[0,5,4],[5,1,3],[4,3,2]]]
        t = q.T @ t @ q
        transformed[key] = t[:, VOIGT[0], VOIGT[1]]
    return transformed


def verify_mesh(raw, turns):
    """Verify the points, triangle IDs and normals, independent of the generator."""
    p, cells, normals = cube(FIXTURE)
    lines = normalizar(raw).decode('ascii').splitlines()
    source = FIXTURE.read_text().splitlines()
    exigir(len(lines)==489 and lines[:2]==source[:2] and lines[100:294]==source[100:294]
           and lines[486:]==source[486:], 'mesh structure')
    def vectors(seq):
        return np.array([list(map(float, s.split())) for s in seq])
    center = CENTER*1000
    q = rotation(turns)
    exigir(np.array_equal(vectors(lines[2:100]), (np.asarray(p)-center) @ q.T+center)
           and np.array_equal(vectors(lines[294:486]), np.asarray(normals) @ q.T), 'mesh geometry')
    if not turns:
        exigir(normalizar(raw)==normalizar(FIXTURE.read_bytes()), 'base mesh')


def verify_setup(raw, case):
    expected = (FIXTURE.parent/(case+'.nml')).read_text().splitlines()[1:-1]
    expected = [s.strip() for s in expected if 'mpi_processes' not in s]
    lines = [s.strip() for s in raw.decode('ascii').splitlines()]
    exigir(lines[:4] == ['MODULE Set_parameters','USE Global_variables','CONTAINS','SUBROUTINE Setup']
           and lines[-2:] == ['END SUBROUTINE Setup','END MODULE Set_parameters'], 'setup wrapper')
    for j,line in enumerate(expected):
        if line.startswith('box_face_'):
            key,values = line.split(' = ')
            expected[j] = key+' = (/'+values+'/)'
    exigir(lines[4:-2] == expected, 'Fortran input mismatch for '+case)


def verify_nml(raw, case, n):
    expected = (FIXTURE.parent/(case+'.nml')).read_text().replace('mpi_processes = 2', f'mpi_processes = {n}')
    exigir(normalizar(raw).decode('ascii') == expected, 'NML mismatch for '+case)


def verify_log(raw, case, n, windows):
    text = decode(raw)
    exigir('TOTAL PROCESSING TIME' in text and 'MUMPS ERROR' not in text and 'BESLE ABORTED' not in text
           and text.count('Solver MUMPS')==1 and re.findall(r'STEP :\s*(\d+)', text)==['1'], 'run log')
    for warning in ('NOTE: Transient=0 and Quasi_static=0','NOTE: Static_steps < 1'):
        exigir((warning in text)==(case=='P2B'), 'static fallback')
    if windows:
        exigir(re.findall(r'Active MPI processes:\s*(\d+)', text)==[str(n)] and
               'Static recovery: full normal orientation' in text, 'Windows runtime')


def tag(mode, case, n, turns):
    return f'{mode}/{case}-n{n}-r{turns*90}'


def capture(all_fields, tables, z, prefix, label, c, n, k):
    name = tag(label,c,n,k)
    raw = z.read(prefix+FIELD)
    fields = vtk(raw,576,NAME)
    base = undo(fields,k)
    points, cells, _ = cube(FIXTURE)
    mesh = np.asarray(points)[np.asarray(cells).ravel()-1]*.001
    exigir(abs(base['POINTS']-base['Disp']-mesh).max()<1.e-15, name+' VTK mesh')
    exigir(name not in all_fields, 'duplicate label')
    all_fields[name] = base
    ident = dict(profile=label, case=c, ranks=n, angle=k*90, sha256=huella(raw))
    if c.startswith('P2'):
        s = inspect(raw)
        info = measure_face(raw.decode('ascii').split(),fields['POINTS'].tolist(),fields['Disp'].tolist())
        tables['samples'].append(dict(**ident, **s, area_check=area_check(info)['status']))
    else:
        u, stress = fields['Disp'], fields['Sigma_ij']
        displacement = np.array([u[abs(mesh[:,i]-.01)<1.e-10,i].mean()*1.e6 for i in range(3)])
        ref = np.array([5.,-1.5,-1.5] if c=='P1A' else [4.55,-1.95,0.])
        sigma = stress.mean(axis=0)
        target = np.array([100.,0.,0. if c=='P1A' else 30.,0.,0.,0.])
        passed = (abs(displacement-ref)<=.02*np.where(ref==0,ref[0],abs(ref))).all()
        passed &= (abs(sigma-target)<=.02*np.where(target==0,100,abs(target))).all()
        tables['p1'].append(dict(**ident, displacements_um=displacement.tolist(),
                                 stress_MPa=sigma.tolist(), passed=bool(passed)))


def native(z, modes, fields, tables):
    host = record(z, 'host.json')
    report = record(z, 'report.json')
    windows = 'windows' in modes
    isolated = 'both' in modes
    exigir(host['commit'] == (SECOND if isolated else FIRST) and
           host['system'].startswith('Windows' if windows else 'Linux'), 'wrong job')
    exigir(len(host['threads'])==4 and set(host['threads'].values())=={'1'}, 'thread settings')
    exigir(set(report)=={tag(m,*t) for m in modes for t in TARGETS}, 'unexpected run matrix')
    if not windows:
        exigir(host['source']==UPSTREAM and huella(z.read('sources.json'))==SOURCES, 'Linux origin')
        if isolated:
            exigir(huella(z.read('variants.json'))==VARIANTS, 'isolation build inputs')
            sources = record(z,'sources.json')
            variants = record(z,'variants.json')
            for m in modes:
                exigir(variants[m].keys() == sources.keys(), m + ' source inventory')
                diff = {k for k, v in sources.items() if variants[m][k]!=v}
                expected = set()
                if m in ('clamp','both'):
                    expected.add('Global_functions.f90')
                if m in ('normals','both'):
                    expected.add('Response_D_T.f90')
                exigir(diff==expected,m+' changed files')
    binaries = {}
    for m in modes:
        if not windows:
            commands = record(z,m+'/commands.json')
            exigir(commands, 'missing compiler commands')
            for cmd in commands:
                flag = '-ffast-math' if m=='original' else '-fno-fast-math'
                exigir(cmd[0]=='mpifort' and '-O3' in cmd and flag in cmd and
                       (m=='original' or '-ffp-contract=off' in cmd), 'compiler options')
            for case in CASES:
                verify_setup(z.read(m+'/'+case+'.f90'),case)
        for c,n,k in TARGETS:
            name = tag(m,c,n,k)
            r = report[name]
            prefix = name+'/'
            exigir((r['case'],r['ranks'],r['turns'])==(c,n,k) and r['complete'] and
                   r['exit']==0 and r['command'][-3:-1]==['-n' if windows else '-np',str(n)], name)
            key = m if windows else (m,c)
            exigir(binaries.setdefault(key,r['binary'])==r['binary'], 'changed executable')
            verify_log(z.read(prefix+'BESLE.log'),c,n,windows)
            material = z.read(prefix+'Material/Data/Isotropic/Iso_nu03.dat')
            mesh = z.read(prefix+'Mesh/Custom/Model.dat')
            exigir(huella(mesh)==r['mesh'] and huella(material)==r['material'] and
                   normalizar(material)==normalizar((FIXTURE.parent/'Iso_nu03.dat').read_bytes()), name)
            verify_mesh(mesh,k)
            if windows:
                verify_nml(z.read(prefix+'BESLE.nml'),c,n)
            else:
                exigir(prefix+'BESLE.nml' not in z.namelist(), 'unexpected namelist')
            exigir(r['vtk']==[huella(z.read(prefix+FIELD))], name+' digest')
            capture(fields,tables,z,prefix,m,c,n,k)
    return host


def installed(z, fields, tables):
    for c,n,k in MAIN:
        prefix = f'packaging-tests/reference/n{n}/{c}/'
        s = record(z,prefix+'Results/numerical-profile.json')
        exigir(s['profile']=='Standard' and s['mpi_processes']==n and
               s['executable_sha256'].lower()==INSTALLED, 'installed P2 provenance')
        verify_log(z.read(prefix+'BESLE.log'),c,n,True)
        for name in ('BESLE.nml','BESLE-used.nml'):
            verify_nml(z.read(prefix+name),c,n)
        capture(fields,tables,z,prefix,'installed',c,n,k)


def published(z, fields, tables):
    meta = installation(z)
    for n in (2,4,8):
        label = f'p2-old-control-{n}'
        item = record(z,'faces.json')[label]
        prefix = label+'/'
        exigir(item['executable']['sha256']==OLD_ENGINE, 'published binary')
        if n==8:
            files = [s for s in z.namelist() if s.startswith(prefix) and s.endswith('.vtk')]
            log = decode(z.read(prefix+'BESLE.log'))
            meta['no_result_n8'] = past_failure(item,log,files)
            continue
        for via in ('cmd','mpi'):
            p = prefix+('direct/' if via=='mpi' else '')
            analyse(z,p,'control',n,'published-'+via.upper(),tables['published'],
                    summary=item if via=='cmd' else None)
            capture(fields,tables,z,p,'rc1-'+via,'P2control',n,0)
    return meta


def compare(fields, records, kind, left, right):
    x,y = fields[left], fields[right]
    d = comparar(x,y)
    initial = x['POINTS']-x['Disp']
    exigir(abs(initial-(y['POINTS']-y['Disp'])).max()<1.e-15, 'point correspondence')
    fixed = abs(initial[:,0])<1.e-10
    loaded = abs(initial[:,0]-.01)<1.e-10
    exigir(int(fixed.sum())==int(loaded.sum())==144, 'geometry')
    delta = abs(y['Disp']-x['Disp'])
    bad = delta > 1.e-9+1.e-6*abs(x['Disp'])
    detail = {f+'_over':sum(d['campos'][f]['excesos']) for f in
              ('POINTS','Disp','Sigma_ij','Epsilon_ij','sigma_VM')}
    exigir(sum(detail.values()) == d['excesos'] and int(bad.sum()) == detail['Disp_over'],
           'component accounting')
    fixed_rows = fixed & bad.any(axis=1)
    locations = np.unique(initial[fixed_rows].round(12), axis=0)
    records.append(dict(kind=kind, left=left, right=right, passed=d['pasa'], over=d['excesos'],
                        L2=d['L2'], **detail, fixed_over=int(bad[fixed].sum()),
                        fixed_rows_over=int(fixed_rows.sum()), fixed_vertices_over=len(locations),
                        away_from_fixed_over=int(bad[~fixed].sum()), loaded_over=int(bad[loaded].sum()),
                        max_abs_disp_m=float(delta.max()), max_abs_loaded_ux_m=float(delta[loaded,0].max()),
                        max_abs_stress_MPa=d['campos']['Sigma_ij']['max_abs']))


def pairs(fields, rows):
    def pair(kind, a, b, selections=TARGETS):
        for t in selections:
            compare(fields,rows,kind,tag(a,*t),tag(b,*t))
    pair('native vs windows','original','windows')
    pair('fast vs strict','original','strict')
    pair('repeat strict','strict','baseline')
    pair('clamp alone','baseline','clamp')
    pair('orientation alone','baseline','normals')
    pair('add orientation','clamp','both')
    pair('add clamp','normals','both')
    for profile in ('baseline', 'clamp', 'normals', 'both'):
        pair(profile + ' vs windows', profile, 'windows')
    pair('windows vs installed','windows','installed',MAIN)
    pair('native vs installed','original','installed',MAIN)
    pair('both vs installed','both','installed',MAIN)
    for m in MODES:
        for k in (1,2,3):
            compare(fields,rows,'quarter turns',tag(m,'P2A',2,0),tag(m,'P2A',2,k))
        for c in CASES[2:]:
            for n in (4,8):
                compare(fields,rows,'rank count',tag(m,c,2,0),tag(m,c,n,0))
    for m in (*MODES,'installed'):
        for n in (2,4,8):
            compare(fields,rows,'explicit vs fallback',tag(m,'P2A',n,0),tag(m,'P2B',n,0))
    for n in (2,4):
        for m in ('original','installed'):
            for via in ('cmd','mpi'):
                compare(fields,rows,'rc1 vs '+m,tag('rc1-'+via,'P2control',n,0),tag(m,'P2A',n,0))


def run(data,output):
    fields, hosts = {}, {}
    tables = {k:[] for k in ('samples','p1','published','pairs')}
    for name,expected in ARCHIVES.items():
        path = data/name
        exigir(fichero(path)==expected, name+' archive digest')
        with ZipFile(path) as z:
            exigir(len(set(z.namelist()))==len(z.namelist()), 'duplicate path in '+name)
            if name.endswith('-p2-published.zip'):
                hosts['rc1'] = published(z,fields,tables)
            elif name.endswith('-besle-2.1.1-windows-x64.zip'):
                installed(z,fields,tables)
            else:
                modes = {'linux': MODES[:2], 'windows': MODES[2:3], 'isolation': MODES[3:]}
                key = 'isolation' if 'isolation' in name else 'windows' if 'windows' in name else 'linux'
                hosts[key] = native(z,modes[key],fields,tables)
    exigir(len(fields)==87 and len(tables['samples'])==73 and len(tables['p1'])==14, 'coverage')
    pairs(fields,tables['pairs'])
    totals = {}
    for name in sorted({p['kind'] for p in tables['pairs']}):
        items = [p for p in tables['pairs'] if p['kind']==name]
        totals[name] = dict(pairs=len(items),passed=sum(p['passed'] for p in items),
                            over=sum(p['over'] for p in items),max_relative_L2=max(p['L2'] for p in items),
                            max_loaded_ux_m=max(p['max_abs_loaded_ux_m'] for p in items))
    samples = tables['samples']
    profiles = {}
    for label in sorted({r['profile'] for r in samples}):
        group = [r for r in samples if r['profile']==label]
        profiles[label] = dict(files=len(group),sample_pass=sum(r['mean_pass'] for r in group),
                               area_pass=sum(r['area_check']=='passed' for r in group),
                               max_clamp_m=max(r['clamp_max_m'] for r in group),
                               min_mean_um=min(r['mean_um'] for r in group),max_mean_um=max(r['mean_um'] for r in group))
    summary = dict(archives=ARCHIVES, profiles=profiles, comparisons=totals,
                   p1_pass=sum(r['passed'] for r in tables['p1']), p1_total=len(tables['p1']),
                   p2_vtks=len(samples),installed_gate=profiles['installed'],
                   all_peaks_only=all(r['only_peaks_can_round'] for r in samples),
                   min_peak_weight=min(r['min_peak_weight_for_rounding'] for r in samples),
                   max_sample_sizes=dict(Counter(r['max_rows_within_tolerance'] for r in samples)),
                   all_broad_faces=all(r['broad_full_face'] for r in samples),
                   narrow_vertices=dict(Counter(r['narrow_vertices'] for r in samples)))
    output.mkdir(parents=True,exist_ok=False)
    for name,values in tables.items():
        tabla(output/(name+'.csv'),values)
    salida(output/'origin.json',hosts)
    salida(output/'summary.json',summary)
    print('Installed P2 mean checks:',profiles['installed']['sample_pass'],'of',profiles['installed']['files'])
    for k,v in totals.items():
        print(k,v['passed'],'of',v['pairs'])
    return int(any(not r['mean_pass'] for r in samples) or any(not p['passed'] for p in tables['pairs'])
               or not all(r['passed'] for r in tables['p1']))


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('output',type=Path)
    raise SystemExit(run(**vars(parser.parse_args())))
