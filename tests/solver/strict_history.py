"""Cross-check fixed and automatic dispatch on repeated strict one-step data.

Rows here are observations, not independent trials of a processor model.
Two of the older builds did not log the kernel for the full-load current
run. Keep that fact explicit and never infer it from a different binary.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
import json
from pathlib import Path
import re

import numpy as np

from audit_e945c4c.lectura import exigir, huella, salida, tabla
from guide_compatibility import interval
from migration_stages import SOLVER
from p0_kernel_pairs import opened, threshold
from p0_precision import geometry
from profile_matrix import record
from repeat_build import dispatch
from strict_project import CASES, HERE, LIMITS, inputs, inspect_log, normalize
from strict_review import (FOLDERS, NAMES, PREVIOUS, SYSTEMS, check_metrics, measure,
                           read_vtk, validate_manifest)


def sources(current):
    versions = {}
    for label, name in [('f435722','replay-109.json'),('22dfd46','rebuild-22dfd46.json')]:
        pins = json.loads((HERE/name).read_bytes())
        versions[label] = {k:pins['solver-'+k] for k in SYSTEMS}
    versions['7d413db'] = SOLVER
    versions['4d44395'] = {k:PREVIOUS[k] for k in SYSTEMS}
    if current is not None:
        validate_manifest(current)
        versions['10f88fb'] = {k:current['solver-'+k] for k in SYSTEMS}
    return versions


def spread(values):
    """Enclose the common component intervals without choosing a substitute reference."""
    exigir(len(values)>=2 and all(a.shape==values[0].shape for a in values), 'Incomplete series')
    stacked = np.stack(values)
    low, high = interval(stacked)
    empty = np.max(low,axis=0)>np.min(high,axis=0)
    return dict(max_range_mpa=float(np.ptp(stacked,axis=0).max()), empty_intersections=int(empty.sum()))


def detect(text, optional=False):
    kernels = re.findall(r'\bCore:\s*([\w-]+)',text)
    if not kernels and optional:
        return 'unrecorded'
    exigir(len(kernels)==2 and len(set(kernels))==1,'Missing or mixed kernels')
    return kernels[0]


def gather(z,system,version,tables,stress):
    xyz, ids, groups = geometry()
    exigir(list(groups[158]+1)==[867,939,987], 'Vertex 159 changed')
    cpu = re.findall(r'(?:"Name":\s*"|Model name:\s*)([^"\r\n]+)',
                     z.read('dispatch/host.txt').decode('utf-8-sig'))[0].strip()
    if system=='windows':
        probe = dispatch(z)
        exigir(probe['cpu']==cpu, 'Inconsistent Windows CPU record')
        tables['haswell'].append(dict(version=version,**probe))
    for case in CASES:
        params = dict(system=system,version=version,case=case)
        fields, kernels, hashes = {}, {}, {}
        for mode, prefix in FOLDERS.items():
            path = prefix+case+'/'
            for name, content in inputs(case,mode=='reference').items():
                exigir(normalize(z.read(path+name))==normalize(content),'Changed input')
            log = z.read(path+'BESLE.log').decode(errors='replace')
            optional = version in ('22dfd46','f435722') and case=='legacy' and mode=='current'
            exigir('TOTAL PROCESSING TIME' in log and 'MUMPS ERROR' not in log and
                   re.findall(r'Active MPI processes:\s*(\d+)',log)==['2'] and
                   re.findall(r'STEP :\s*(\d+)',log)==['1'],'Incomplete one-step log')
            kernels[mode] = detect(log,optional)
            if kernels[mode]=='unrecorded':
                exigir(log.count('Stress recovery: balanced DGESV')==1 and
                       log.count('DRM mass ordered solve, n=432 region=')==10 and
                       not re.search(r'BESLE ABORTED|Message truncated|INFOG\(1\)\s*=\s*-',log),
                       'Unexpected older full-load method')
            else:
                exigir(inspect_log(log,case,mode,1)==kernels[mode],'Unexpected solver profile')
            raw = z.read(path+'Results/'+NAMES[0])
            fields[mode] = read_vtk(raw,NAMES[0],xyz)
            stress.setdefault((system,case,mode),[]).append(fields[mode]['Sigma_ij'])
            hashes[mode] = huella(raw)
        exigir(kernels['reference']==kernels['replay'] and
               kernels['current'] in (kernels['reference'],'unrecorded'), 'Unpaired kernel')
        saved = record(z,'baseline-strict/'+case+'/migration.json')
        exigir(all(saved['tolerance'][k]==v for k,v in LIMITS.items()),'Different thresholds')
        key = '/'.join((version,system,case))
        direct = measure(fields['reference'],fields['current'],xyz,ids,tables['sites'],key,1)
        check_metrics(saved,direct,1)
        replay = measure(fields['reference'],fields['replay'],xyz,ids,tables['sites'],key+'/replay',1)
        a,b = [fields[k]['Sigma_ij'][866] for k in ('reference','current')]
        ratio = (b-a)/threshold(a)
        tables['history'].append(dict(**params,cpu=cpu,archive_kernel=kernels['reference'],
            current_kernel=kernels['current'],direct=direct['status'],violations=direct['violations'],
            replay=replay['status'],byte_equal=hashes['replay']==hashes['reference'],
            ratio_22_at_159=float(ratio[1]),ratio_33_at_159=float(ratio[2]),
            archive_hash=hashes['reference'],current_hash=hashes['current'],replay_hash=hashes['replay']))


def run(data,out,manifest=None):
    out.mkdir(parents=True,exist_ok=False)
    spec = sources(json.loads(manifest.read_bytes()) if manifest is not None else None)
    tables = dict(history=[],sites=[],spread=[],haswell=[])
    stress = {}
    for version,build in spec.items():
        for system,pin in build.items():
            with ExitStack() as stack:
                gather(opened(stack,data,pin),system,version,tables,stress)
    for (system,case,profile),values in stress.items():
        tables['spread'].append(dict(system=system,case=case,profile=profile,builds=len(values),**spread(values)))
    for key,rows in tables.items():
        if rows:
            tabla(out/(key+'.csv'),rows)
    totals = {label:dict(Counter(r[label] for r in tables['history'])) for label in ('direct','replay')}
    totals['automatic'] = dict(Counter(r['current_kernel']+' '+r['direct'] for r in tables['history']
                                     if r['case']=='auto-blas'))
    salida(out/'summary.json',dict(sources=spec,limits=LIMITS,summary=totals))
    print(totals)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--manifest',type=Path)
    run(**vars(parser.parse_args()))
