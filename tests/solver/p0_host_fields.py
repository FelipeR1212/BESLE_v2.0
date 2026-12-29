"""Fixed-executable and fixed-method Windows contrasts from the archived P0 jobs.

Run from the repository root with NumPy and Python 3.12:
  python3 tests/solver/p0_host_fields.py data hosts

Use both ZIPs in p0-module-data.json, archive and candidate in
desktop-artifacts.json, and traces/b in p0-kernel-trials.json.
Keep numeric file prefixes. Use a fresh output directory. The program
reads stored data only. Success means the comparison finished.

Each comparison uses its own left operand to calculate the tolerance.
In sites.csv alone, all signed pair differences use the historical
archive radius to make effects at the same location comparable. No
counter in this file replaces a solver or installer acceptance result.
"""
import argparse
from contextlib import ExitStack
import math
from pathlib import Path

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import comparar, exigir, salida, tabla
from p0_dispatch_check import NAMES, vertex_rows
from p0_kernel_pairs import PINS, opened, threshold
from p0_module_check import collect
from p0_precision import geometry
from p0_runtime_check import read_step
from p0_series_check import read_series

FIELDS = ('Disp', 'Sigma_ij', 'Epsilon_ij', 'sigma_VM', 'POINTS')
PAIRS = {
    'past-hosts': ('past/shipped-past','now/shipped-past'),
    'current-hosts': ('past/shipped-now','now/shipped-now'),
    'change-on-first': ('past/shipped-past','past/shipped-now'),
    'change-on-second': ('now/shipped-past','now/shipped-now'),
    'method-on-first': ('past/current-inverse','past/current-balanced'),
    'method-on-second': ('now/current-inverse','now/current-balanced'),
    'history-repeat': ('now/shipped-past','b/history'),
    'standard-repeat': ('now/shipped-now','b/standard'),
    'recorder-old': ('b/history','b/history-trace'),
    'recorder-now': ('b/standard','b/standard-trace'),
    'fixed-reference': ('archive','candidate'),
}


def compare_hosts(jobs):
    left,right = (jobs[k] for k in ('past','now'))
    info = {k:{f:v['host'][f] for f in ['cpu','system','msmpi_version']} for k,v in jobs.items()}
    exigir(left['host']['cpu']!=right['host']['cpu'], 'Expected different processors')
    exigir(left['host']['system']==right['host']['system'] and
           left['host']['msmpi']['sha256']==right['host']['msmpi']['sha256'] and
           left['kernel']==right['kernel'] and left['observed_modules']==right['observed_modules'],
           'Runtime controls')
    for key in ['shipped-past','shipped-now']:
        exigir(left['runs'][key]['sha256']==right['runs'][key]['sha256'],'Different shipped binary')
    for job in jobs.values():
        exigir(job['runs']['current-inverse']['sha256']==job['runs']['current-balanced']['sha256'],
               'Different recovery binaries')
    return dict(machines=info, kernel=left['kernel'], libraries=left['observed_modules'],
                msmpi=left['host']['msmpi']['sha256'],
                programs={k:v['sha256'] for k,v in left['runs'].items() if k.startswith('shipped-')})


def measure(a,b):
    result={}
    for key in FIELDS:
        u,v = a[key],b[key]
        d = np.abs(u-v)
        result[key+'_changed'] = int(np.count_nonzero(d))
        result[key+'_max'] = float(d.max())
        result[key+'_radii'] = float((d/threshold(u)).max())
    return result


def site_rows(fields,step,sites):
    rows=[]
    for s in sites:
        r = np.array(s['rows'])-1
        j = s['component']-1
        variant = {}
        for name,f in fields.items():
            stress = f['Sigma_ij'][r,j]
            exigir(np.all(stress==stress[0]), 'Nonuniform regional value')
            variant[name] = float(stress[0])
        x = variant['archive']
        features = {k:(variant[right]-variant[left])/threshold(x) for k,(left,right) in PAIRS.items()}
        rows.append(dict(step=step, vertex=s['vertex_id'], region=s['region'], tensor=s['tensor'],
                         rows=s['rows'], count=len(r), reference_MPa=x, radius_MPa=threshold(x),
                         **features))
    return rows


def scan(data,out):
    out.mkdir(parents=True,exist_ok=False)
    xyz,ids,_ = geometry()
    rows,sites,details = [],[],[]
    with ExitStack() as stack:
        series,meta = collect(stack,data)
        controls = compare_hosts(meta['jobs'])
        cfg = series['archive'][0].read('packaging-tests/runtime-edit/BESLE-used.nml')
        src = {}
        spec = PINS['traces']['b']
        trace,_ = read_series(opened(stack,data,spec),cfg,src)
        series.update({'b/'+k:v for k,v in src.items()})
        selected = {k:series[k] for k in sorted({x for pair in PAIRS.values() for x in pair})}
        for step in range(1,len(NAMES)+1):
            fields, hashes = read_step(selected,step)
            exigir(hashes['archive']==hashes['past/shipped-past'],'Archive mismatch')
            for f in fields.values():
                exigir(np.max(abs(f['POINTS']-f['Disp']-xyz))<1.e-15, 'Mesh')
            for label,(left,right) in PAIRS.items():
                a,b = fields[left],fields[right]
                comparison = comparar(a,b)
                bad = vertex_rows(a,b,ids,xyz)
                exigir(comparison['total']==29775 and sum(len(v['rows']) for v in bad)==comparison['excesos']
                       and all(v['field']=='Sigma_ij' for v in bad),'Unexpected field')
                rows.append(dict(pair=label,step=step,identical=hashes[left]==hashes[right],
                    passed=comparison['pasa'],out=comparison['excesos'],relative_l2=comparison['L2'],
                    numerator=comparison['suma_error2'],denominator=comparison['suma_ref2'],
                    **measure(a,b)))
                details.extend(dict(pair=label,step=step,**v) for v in bad)
                if label=='fixed-reference':
                    sites.extend(site_rows(fields,step,bad))
            if step%50==0:
                print('Compared',step,'steps',flush=True)
    summary = {}
    positions = {label:{(v['step'],i,v['tensor']) for v in details if v['pair']==label
                        for i in v['rows']} for label in PAIRS}
    gate = positions['fixed-reference']
    exigir(len(gate)==68 and len(sites)==13,'Historical controls')
    for label, (left,right) in PAIRS.items():
        items = [x for x in rows if x['pair']==label]
        changes = positions[label]
        l2 = math.sqrt(math.fsum(r['numerator'] for r in items)/math.fsum(r['denominator'] for r in items))
        exigir(len(items)==200 and len(changes)==sum(r['out'] for r in items),'Series')
        stats = {}
        for key in FIELDS:
            peak=max(items,key=lambda r:r[key+'_max'])
            stats[key]=dict(first_change=next((r['step'] for r in items if r[key+'_changed']),None),
                changed=sum(r[key+'_changed'] for r in items), absolute_peak=peak[key+'_max'],
                peak_step=peak['step'] if peak[key+'_max'] else None,
                max_radii=max(r[key+'_radii'] for r in items))
        summary[label] = dict(left=left,right=right,in_limit=sum(r['passed'] for r in items),
            identical=sum(r['identical'] for r in items),out=len(changes),overlap=len(changes&gate),
            disjoint=sum(len(v['rows']) for v in details if v['pair']==label and v['disjoint']),
            relative_l2=l2,passing=not changes and l2<=TOLERANCE['max_relative_l2'],fields=stats)
    for k in ('method-on-first','method-on-second'):
        exigir(summary[k]['fields']['Disp']['changed']==0, 'Unexpected displacement effect')
    tabla(out/'steps.csv',rows)
    tabla(out/'sites.csv',sites)
    salida(out/'exceptions.json',details)
    salida(out/'summary.json',dict(limits=TOLERANCE,controls=controls,archives=meta['inputs'],
        repeat=dict(archive=spec,processor=trace['cpu'],kernel=trace['kernel']),pairs=summary))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    scan(**vars(p.parse_args()))
