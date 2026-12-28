"""Verify the isolated native migration cross-over on pinned Linux and Windows ZIPs.

The CI jobs produce observations, never an acceptance decision. The original
archived comparisons are replayed with their unchanged criteria in this reader.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path, PureWindowsPath
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from migration_factors import CASES, FILES, HERE, PLATFORMS, ROOT, VTK, archive_checks, error, geometry, record
from p0_module_check import MODULE, check_flags, checksum_list
from p0_precision import project
from reference_intervals import location_gaps
from p0_series_check import direct

GROUPS = ('fast','strict','current-inverse','current-ordered')
TRACED = ('inverse','direct','scaled-inverse','balanced')
MODES = ('stock','legacy',*TRACED)
OLD = {'fast':'baseline','strict':'baseline-strict'}
BEFORE = '3342582616c78ac9d42b4309bcf4118552a743bf'


def changes(left,right):
    exigir(set(left)==set(right),'Different inventory')
    return sorted(k for k in left if left[k]!=right[k])


def builds(z, system):
    ext = '.obj' if system=='windows' else '.o'
    binaries = checksum_list(z.read('binaries.sha256'))
    trial = z.read('trial.f90')
    exigir(len(binaries)==len(set(binaries.values()))==6,'Binary inventory')
    result = {}
    for base in (*OLD,'current'):
        count = 22 if base=='current' else 20
        versions,commands,objects = [],[],[]
        for kind in ('stock','probe'):
            key = base+'-'+kind
            versions.append(checksum_list(z.read(key+'.sources')))
            if kind=='probe':
                exigir(versions[-1][MODULE]==huella(trial),key+' instrumented source')
            obj = checksum_list(z.read(key+'.objects'))
            files = {k[:-len(ext)]:v for k,v in obj.items() if k.endswith(ext)}
            cmd = {}
            for entry in record(z,key+'.json'):
                if 'CMakeFiles/BESLE.dir/' not in entry['command'].replace('\\','/'):
                    continue
                f = PureWindowsPath(entry['file']).name
                exigir(f not in cmd, 'Duplicate compilation command')
                strict = base!='fast' or (kind=='probe' and f==MODULE)
                check_flags(entry['command'], not strict, strict)
                cmd[f] = entry['command']
            exigir(len(files)==count and set(cmd)==set(files),key+' translation units')
            objects.append(files)
            commands.append(cmd)
        exigir(changes(*versions)==[MODULE] and changes(*objects)==[MODULE] and
               changes(*commands)==([MODULE] if base=='fast' else []),base+' isolation')
        result[base] = dict(unchanged_objects=count-1,changed=MODULE,
                           strict_module_override=base=='fast')
    return binaries, result


def read_run(z, system, name, item, binaries, xyz):
    case, group, mode = name.split('/')
    tag = name+'/'
    cfg = (HERE/'config/legacy.nml' if group in OLD or case=='legacy' else ROOT/'BESLE.nml').read_bytes()
    if case!='legacy':
        cfg = cfg.replace(b'1.0000000000000000d8',b'5.0000000000000000d7')
    nml = z.read(tag+'BESLE.nml')
    exigir(normalizar(nml)==normalizar(cfg) and huella(nml)==item['nml']['sha256'],name+' input')
    for f in FILES:
        exigir(normalizar(z.read(tag+f))==normalizar((ROOT/f).read_bytes()),name+' '+f)
    runtime = record(z,tag+'runtime.json')
    env = runtime['settings']
    binary = (group if group in OLD else 'current')+('-stock' if mode=='stock' else '-probe')
    binary += '.exe' if system=='windows' else ''
    exigir(runtime['exit']==0 and runtime['binary']==item['binary'] and
           item['binary']['sha256']==binaries['stage/'+binary] and item['binary']['name']==binary and
           len(runtime['rank_modules'])==item['ranks']==2, name+' binary or MPI ranks')
    libraries = set()
    for listed in runtime['rank_modules'].values():
        selected = [(runtime['modules'][p]['name'].lower(),runtime['modules'][p]['sha256']) for p in listed]
        blas = [x for f,x in selected if 'openblas' in f]
        exigir(len(blas)==1 and any('mpi' in f for f,_ in selected), name+' libraries')
        libraries.add(blas[0])
    exigir(len(libraries)==1,name+' OpenBLAS on both ranks')
    legacy = mode=='legacy' or (mode=='stock' and group=='current-inverse')
    kernel = item['kernel']
    log = z.read(tag+'BESLE.log').decode(errors='replace')
    exigir('TOTAL PROCESSING TIME' in log and 'MUMPS ERROR' not in log and
           re.findall(r'Active MPI processes:\s*(\d+)',log)==['2'] and
           re.findall(r'STEP :\s*(\d+)',log)==['1'] and
           re.findall(r'\bCore:\s*([\w-]+)',log)==[kernel,kernel] and
           (case=='auto-blas' or kernel=='Sandybridge') and
           log.count('DRM mass ordered solve')==(10 if group=='current-ordered' else 0)
           and env.get('BESLE_DRM_MASS')==('inverse' if group=='current-inverse' else None)
           and env.get('BESLE_STRESS_RECOVERY')==('legacy' if legacy else None)
           and env.get('OPENBLAS_CORETYPE')==(None if case=='auto-blas' else 'Sandybridge')
           and all(env[t]=='1' for t in ('GOTO_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS',
                                          'OPENBLAS_NUM_THREADS')),name+' runtime')
    path = tag+'Results/'+VTK
    exigir([n for n in z.namelist() if n.startswith(tag) and n.endswith('.vtk')]==[path],name+' VTK set')
    raw = z.read(path)
    fields = vtk(raw,1440,VTK,item['vtk'])
    exigir(abs(fields['POINTS']-fields['Disp']-xyz).max()<1.e-15,name+' mesh')
    traced = mode in TRACED
    exigir((tag+'local.bin' in z.namelist())==traced==(item['trace'] is not None),name+' trace presence')
    trace = None
    if traced:
        trace = z.read(tag+'local.bin')
        exigir(huella(trace)==item['trace']['sha256'] and 'Local laboratory form '+mode in log,
               name+' trace')
    return (fields,huella(raw)), trace, kernel, libraries.pop()


def split(raw):
    """The first 270 values per triangle hold A and B. Compare IEEE bytes, including signed zero."""
    data = np.frombuffer(raw,'<f8')
    exigir(len(data)==9+480*315 and np.isfinite(data).all(),'Expected one complete finite step')
    blocks = data[9:].reshape(480,315)
    return data[:9].tobytes()+blocks[:,:270].tobytes(), data[:9].reshape(3,3), blocks[:,270:]


def locations(left,right):
    return {(v['field'],v['row'],v['component']) for v in location_gaps(left[0],right[0])}


def compare_runs(label, pair, left, right):
    (a,h1),(b,h2) = left,right
    c = comparar(a,b)
    return dict(**label,pair=pair,identical=h1==h2,passed=c['pasa'],over=c['excesos'],l2=c['L2'],
                max_disp_m=c['campos']['Disp']['max_abs'],max_stress_MPa=c['campos']['Sigma_ij']['max_abs'])


def group_checks(label, fields, traces, groups, reference, rows, pairs):
    exigir(set(traces)==set(TRACED) and set(fields)==set(MODES),'Missing local control')
    data = {key:split(traces[key]) for key in TRACED}
    original = data['balanced'][0]
    exigir(all(t[0]==original for t in data.values()),'Different recorded equations')
    key = huella(original)
    if key not in reference:
        reference[key] = direct(traces['balanced'],groups)[0].astype(float)
    target = reference[key]
    for mode in MODES:
        measured = fields[mode][0]['Sigma_ij']
        delta = None
        if mode in TRACED:
            _,w,x = data[mode]
            delta = float(abs(project(x,w,groups)-measured).max())
            exigir(delta<1.e-11,mode+' inconsistent trace projection')
            exigir(np.array_equal(fields[mode][0]['Disp'],fields['balanced'][0]['Disp']),
                   mode+' changed displacements')
        rows.append(dict(**label,mode=mode,equations=key if mode in TRACED else '',
                         projection_MPa=delta,**error(target,measured)))
    for left,right in (('stock','legacy'),('legacy','inverse'),('inverse','direct'),
                       ('inverse','scaled-inverse'),('direct','balanced'),
                       ('scaled-inverse','balanced'),('stock','balanced')):
        pairs.append(compare_runs(label,left+' vs '+right,fields[left],fields[right]))


def contributions(path):
    # Each transition is measured with its sign, even if the endpoints differ.
    v = [Fraction(float(x)) for x in path]
    names = ('historical_rebuild','module_and_flags','instrumentation','scale_at_inverse',
             'solution_at_scale','remaining_changes','current_rebuild')
    exigir(len(v)==len(names)+1,'Incomplete path')
    terms = {k:r-l for k,l,r in zip(names,v[:-1],v[1:],strict=True)}
    exigir(sum(terms.values())==v[-1]-v[0],'Nonclosing path')
    return dict(total=float(v[-1]-v[0]),**{k:float(y) for k,y in terms.items()})


def analyze(z,system,commit,archive,output):
    host,reported = record(z,'host.json'),record(z,'report.json')
    exigir(host['commit']==commit and host['old_commit']==BEFORE and
           host['system'].lower().startswith(system),'Operating system or version')
    expected = {'/'.join((c,g,m)) for c in CASES for g in GROUPS for m in MODES}
    exigir(set(reported)==expected,'Incomplete CI run')
    binaries,build = builds(z,system)
    xyz,_,groups = geometry()
    rows,pairs,decisions,reference = [],[],[],{}
    sites = []
    libraries = set()
    for case in CASES:
        print(system,case,flush=True)
        kernels = set()
        case_data = {}
        for group in GROUPS:
            data,traces = {},{}
            for mode in MODES:
                name = '/'.join((case,group,mode))
                data[mode],raw,kernel,blas = read_run(z,system,name,reported[name],binaries,xyz)
                kernels.add(kernel)
                libraries.add(blas)
                if raw is not None:
                    traces[mode]=raw
            exigir(len(kernels)==1 and len(libraries)==1,'Kernel or library changed within host')
            label = dict(system=system,case=case,kernel=kernel,group=group)
            group_checks(label,data,traces,groups,reference,rows,pairs)
            case_data[group] = data
        current = case_data['current-ordered']['stock']
        for group,profile in OLD.items():
            label = dict(system=system,case=case,kernel=kernel,group=group)
            old = case_data[group]
            observed = compare_runs(label,'stock vs current',old['stock'],current)
            equivalent = compare_runs(label,'balanced vs current',old['balanced'],current)
            a,b = archive[profile,case],archive['standard',case]
            before = compare_runs(label,'old archived vs new host',a,old['stock'])
            after = compare_runs(label,'current archived vs new host',b,current)
            original = compare_runs(label,'archived migration',a,b)
            for row in (observed,equivalent,before,after,original):
                pairs.append(row)
            past = locations(a,b)
            now = locations(old['stock'],current)
            exigir(len(past)==original['over'] and len(now)==observed['over'],'Unlocated differences')
            path = (a,old['stock'],old['legacy'],old['inverse'],old['scaled-inverse'],
                    old['balanced'],current,b)
            for field,i,j in sorted(past | now):
                values = [entry[0][field][i-1,j-1] for entry in path]
                sites.append(dict(**label,field=field,row=i,component=j,
                                  archival=(field,i,j) in past, replicated=(field,i,j) in now,
                                  **contributions(values)))
            decisions.append(dict(**label,archived=original['passed'],observed=observed['passed'],
                                  shared=len(past & now),missing=len(past-now),extra=len(now-past),
                                  same_positions=past==now,
                                  balanced=equivalent['passed'],old_identical=before['identical'],
                                  current_identical=after['identical'],old_over=before['over'],
                                  current_over=after['over'],observed_over=observed['over'],
                                  balanced_over=equivalent['over'],balanced_l2=equivalent['l2']))
    tabla(output/(system+'-accuracy.csv'),rows)
    tabla(output/(system+'-pairs.csv'),pairs)
    tabla(output/(system+'-migration.csv'),decisions)
    if sites:
        tabla(output/(system+'-contributions.csv'),sites)
    totals = {}
    for mode in TRACED:
        items = [v for v in rows if v['mode']==mode]
        totals[mode] = dict(sets=len(items),values=sum(t['values'] for t in items),
                            over=sum(t['over'] for t in items),max_abs_MPa=max(t['max_abs_MPa'] for t in items))
    return dict(system=host['system'],cpu=host['cpu'],build=build,blas=libraries.pop(),
                runs=len(reported),distinct_equations=len(reference),accuracy=totals,decisions=decisions)


def run(data,output):
    pins = json.loads((HERE/'migration-native.json').read_text())
    output.mkdir(parents=True,exist_ok=False)
    archive,old,sites = archive_checks(data,output)
    results = dict(pins=pins,archived=dict(Counter(v['status'] for v in old)),sites=sites,hosts={})
    for system in PLATFORMS:
        spec = pins['artifacts'][system]
        path = data/spec['name']
        exigir(fichero(path)==spec['sha256'],system+' artifact')
        with ZipFile(path) as z:
            exigir(len(z.namelist())==len(set(z.namelist())),system+' duplicate entry')
            results['hosts'][system]=analyze(z,system,spec['commit'],archive[system],output)
    # The initial Linux job finished before the checkout restoration fix on Windows.
    # Its numerical observations stay separate from both jobs in the corrected run.
    if 'previous_linux' in pins:
        spec = pins['previous_linux']
        path = data/spec['name']
        exigir(fichero(path)==spec['sha256'],'Initial Linux artifact')
        with ZipFile(path) as z:
            exigir(len(z.namelist())==len(set(z.namelist())),'Duplicate entry')
            results['previous_linux']=analyze(z,'linux',spec['commit'],archive['linux'],output/'initial')
    salida(output/'summary.json',results)
    print('Archived decisions',results['archived'])
    hosts = list(results['hosts'].values())
    if 'previous_linux' in results:
        hosts.append(results['previous_linux'])
    return int(any(r['status']!='passed' or r['matched']!='passed' for r in old) or
               any(not r['observed'] or not r['balanced'] for h in hosts for r in h['decisions']))


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    raise SystemExit(run(args.data,args.output))
