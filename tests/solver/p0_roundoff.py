"""One representable step in one repeated P0 geometry coefficient at a time.

Read the original archives only. No edited matrix, inverse or VTK leaves memory.
The observer is a stress difference at a regional vertex, in MPa, before export.

Run from the repository root with Python 3.12, NumPy, SciPy and threadpoolctl:
  python3 tests/solver/p0_roundoff.py data sensitivity

Use the archive and candidate of desktop-artifacts.json and both trace
ZIPs in p0-kernel-trials.json, with numeric prefixes and a fresh output
directory. The local OpenBLAS workers require an AVX512_SKX host. They
must reproduce the recorded Windows inverses before evidence is accepted.

The radius uses the archived stress. Each bit in pattern_order records if
any projected increment exceeded that radius for a single perturbation.
events.csv lists affected vertices for the union of methods. The LU and
inversion terms describe only the unscaled inverse with exact products.
The experiment changes one coefficient of a linear system in memory. Its
range check does not imply that an entire mesh realizes that variation.
It does not infer the missing matrices of the historical installer run.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import exigir, fichero, salida, tabla
from migration_factors import solve_one
from p0_input_box import read_block
from p0_inverse_check import TENSOR, as_q, tangential_solution, unpack
from p0_kernel_pairs import PINS, endpoints, opened, read_step, threshold
from p0_kernel_stages import check_cpu, integers
from p0_precision import geometry, solve
from p0_series_check import STEPS, read_series

# Coordinate, then three occurrences in the Fortran 15 by 15 system (zero based).
SLOTS = {
    'nx': ((6,0),(7,5),(8,4)),
    'ny': ((6,5),(7,1),(8,3)),
    'nz': ((6,4),(7,3),(8,2)),
}
for prefix, row in [('xi',9),('eta',12)]:
    for axis, cols in zip('xyz',((6,14,12),(13,7,10),(11,9,8)),strict=True):
        SLOTS[prefix+'_'+axis] = tuple((row+i,col) for i,col in enumerate(cols))
LOCAL = {'a':'Haswell','b':'SkylakeX'}
# Ordered products for the two explicit inverses. The reference path for
# stage attribution uses an exact product and is counted separately.
METHODS = ('inverse','direct','scaled-inverse','scaled-direct')


def coefficient(mat, key):
    loc = SLOTS[key]
    first = mat[loc[0]]
    exigir(np.isfinite(first) and all(mat[p]==first for p in loc), 'Repeated coefficient '+key)
    return first


def changes(mat, bounds):
    """Stay in the observed componentwise range. This is not a new physical mesh."""
    low, high = bounds
    for key in SLOTS:
        x = coefficient(mat,key)
        lo,hi = coefficient(low,key),coefficient(high,key)
        exigir(lo <= x <= hi, 'Matrix outside observations')
        for sign in (-1,1):
            if (sign<0 and x==lo) or (sign>0 and x==hi):
                continue
            new = np.nextafter(x,sign*np.inf)
            if min(abs(x),abs(new)) < np.finfo(float).tiny:
                continue
            exigir(lo<=new<=hi and new!=x, 'Wrong perturbation')
            adj = mat.copy()
            for p in SLOTS[key]:
                adj[p] = new
            yield key,sign,x,new,adj


def dyadic(weights, x, loads=None):
    """Integer numerators for interpolation of a solution or inverse times load."""
    w, sw = weights
    a, sa = integers(x[:6])
    if loads is not None:
        b, sb = loads
        a = a @ b
        sa += sb
    return w @ a.T, sw+sa


def increment(left, right, multiplicity):
    """Exact subtraction and division by the node count, then one binary64 rounding."""
    a,sa = left
    b,sb = right
    t = max(sa,sb)
    diff = b * (1 << (t-sb)) - a * (1 << (t-sa))
    exigir(a.shape==b.shape==(3,6) and all(int(n)>0 for n in multiplicity),'Local increments')
    return np.array([[int(x)/((int(n)*1000000)<<t) for x in r]
                     for n,r in zip(multiplicity,diff,strict=True)])


def exact_solution(a,b):
    x = np.array(solve(a,b),dtype=object)[:6]
    exigir(np.array_equal(x,tangential_solution(a,b)), 'Independent exact solution')
    return x


def triangular(lu, pivots, loads):
    """Solve L U x = P b exactly for the recorded floating-point factors."""
    n = len(lu)
    exigir(lu.shape==(n,n) and loads.ndim==2 and loads.shape[0]==len(pivots)==n
           and np.isfinite(lu).all() and np.isfinite(loads).all(),'Factor input')
    order = np.arange(n)
    for i,j in enumerate(pivots):
        exigir(i<=j<n,'Pivot sequence')
        order[i],order[j] = order[j],order[i]
    lb = np.eye(n,dtype=object)
    lb[np.tril_indices(n,-1)] = as_q(lu)[np.tril_indices(n,-1)]
    u = np.triu(as_q(lu))
    pb = as_q(loads)[order]
    x = pb.copy()
    for i in range(n):
        for j in range(i):
            x[i] -= lb[i,j]*x[j]
    for i in range(n-1,-1,-1):
        for j in range(i+1,n):
            x[i] -= u[i,j]*x[j]
        exigir(u[i,i]!=0,'Singular factor')
        x[i] = x[i]/u[i,i]
    exigir(np.array_equal(lb @ (u @ x),pb),'Factor equation closure')
    return x


def factor_solution(a,b,inv):
    from scipy.linalg.lapack import dgetrf, dgetri
    f,p,status = dgetrf(a.copy(order='F'))
    exigir(status==0 and np.isfinite(f).all(),'DGETRF')
    v,status = dgetri(f.copy(order='F'),p.copy(),lwork=15)
    exigir(status==0 and v.tobytes()==inv.tobytes(),'DGETRI replay')
    return triangular(f,p,b)[:6],p


def verify(w,a,adj,b,base,changed,counts,diff):
    """Split each large response between the equations, LU and explicit inversion."""
    original,piv = factor_solution(a,b,base)
    variant,new_piv = factor_solution(adj,b,changed)
    total = (as_q(changed[:6])-as_q(base[:6])) @ as_q(b)
    exact = exact_solution(adj,b)-exact_solution(a,b)
    factors = variant-original
    pieces = (total, exact, factors-exact, total-factors)
    projected = np.stack([as_q(w) @ x.T for x in pieces])
    for i,n in enumerate(counts):
        projected[:,i,:] /= int(n)*1_000_000
    exigir(np.array_equal(projected[0],sum(projected[1:])), 'Stage decomposition')
    exigir(np.array_equal(projected[0].astype(float),diff), 'Exact inverse increment cross-check')
    return (*projected[1:].astype(float), bool(np.array_equal(piv,new_piv)))


def environment(tag):
    import scipy.linalg
    from threadpoolctl import threadpool_info
    libs = []
    for r in threadpool_info():
        if r['user_api'] != 'blas':
            continue
        exigir(r['internal_api']=='openblas' and r['architecture']==LOCAL[tag] and
               r['num_threads']==1,'Local BLAS profile')
        libs.append(dict(kernel=r['architecture'], version=r['version'],
                         threads=r['num_threads'], sha256=fichero(Path(r['filepath']))))
    exigir(bool(libs),'No local library')
    return dict(system=platform.system(),machine=platform.machine(),python=platform.python_version(),
                scipy=scipy.__version__,numpy=np.__version__,libraries=libs)


def records(stack,data):
    ends,cfg = endpoints(stack,data)
    traces,meta,series = {},{},{}
    for tag,spec in PINS['traces'].items():
        src = {}
        host,t = read_series(opened(stack,data,spec),cfg,src)
        meta[tag] = dict(cpu=host['cpu'],kernel=host['kernel'],source=spec)
        traces[tag] = t
        series[tag] = src
    return ends,traces,meta,series


def count_rows(mask, sizes):
    return int((sizes[:,None]*mask).sum())


def batch(tag,step,traces,ref,logged,gate,ids,groups,tables):
    raw = traces[tag]['history'][step]
    w,matrices,stored,loads,_ = unpack(raw)
    wi = integers(w)
    all_blocks = [read_block(traces[t][mode][step],mode)
                  for t in LOCAL for mode in ['history','standard']]
    # Keep the interpolation of the historical run on both sides of each contrast.
    # The two standard frames only set coefficient ranges and can have other weights.
    exigir(np.array_equal(w,all_blocks[0][0]) and np.array_equal(w,all_blocks[2][0])
           and np.array_equal(all_blocks[1][0],all_blocks[3][0]),'Interpolation within profile')
    weight_delta = float(abs(w-all_blocks[1][0]).max())
    matrices_all = np.array([u[1] for u in all_blocks])
    low,high = matrices_all.min(axis=0),matrices_all.max(axis=0)
    counts = Counter(exact_checks=0,exact_events=0,pivots_changed=0,
                     factor_events=0,inversion_events=0)
    peaks = dict(inverse=0.,balanced=0.,exact_on_flagged=0.,lu_on_flagged=0.,inversion_on_flagged=0.)
    peak_at = {}
    patterns = Counter()
    audit = {label:dict(events=0,peak=0.,occurrences=0) for label in METHODS}
    for e,(a,b) in enumerate(zip(matrices,loads,strict=True)):
        vertices = ids[e*3:e*3+3]
        rows = [groups[v] for v in vertices]
        sizes = np.array(list(map(len,rows)))
        anchors = [int(r[0]) for r in rows]
        exigir(len(set(vertices))==3,'Degenerate triangle')
        for f in (ref,logged,gate):
            exigir(all(np.all(f[r]==f[r[0]]) for r in rows),'Unequal regional samples')
        radius = threshold(ref[anchors])
        original = logged[anchors]-ref[anchors]
        target = abs(gate[anchors]-ref[anchors])>radius
        bi = integers(b)
        unscaled,inv = solve_one(a,b,'inverse')
        exigir(inv.tobytes()==stored[e].tobytes(),'Mismatch with Windows inverse')
        counts['inverse_checks'] += 1
        base = dyadic(wi,inv,bi)
        original_methods = {k:dyadic(wi,unscaled if k=='inverse' else solve_one(a,b,k)[0])
                            for k in METHODS}
        for key,sign,old,new,adj in changes(a,(low[e],high[e])):
            counts['trials'] += 1
            exigir(np.count_nonzero(adj!=a)==3,'One coefficient must change at three entries')
            perturbed,other = solve_one(adj,b,'inverse')
            di = increment(base,dyadic(wi,other,bi),sizes)
            deltas = {}
            pattern = []
            for label in METHODS:
                values = perturbed if label=='inverse' else solve_one(adj,b,label)[0]
                shift = increment(original_methods[label],dyadic(wi,values),sizes)
                deltas[label] = shift
                mask = abs(shift)>radius
                audit[label]['events'] += int(mask.any())
                audit[label]['occurrences'] += count_rows(mask,sizes)
                audit[label]['peak'] = max(audit[label]['peak'],float((abs(shift)/radius).max()))
                pattern.append('1' if mask.any() else '0')
            patterns[''.join(pattern)] += 1
            db = deltas['scaled-direct']
            im, bm = abs(di)>radius, abs(db)>radius
            exigir(np.array_equal(im,abs(deltas['inverse'])>radius),
                   'Ordered and exact products have distinct crossing sets')
            counts['inverse_events'] += int(im.any())
            counts['balanced_events'] += int(bm.any())
            counts['inverse_occurrences'] += count_rows(im,sizes)
            counts['balanced_occurrences'] += count_rows(bm,sizes)
            counts['tests_with_multiplicity'] += int(sizes.sum())*6
            for label,values in [('inverse',di),('balanced',db)]:
                magnitude = float((abs(values)/radius).max())
                if magnitude > peaks[label]:
                    peaks[label] = magnitude
                    peak_at[label] = [e+1,key,sign]
            if not (im.any() or '1' in pattern):
                continue
            dx,df,dv,same = verify(w,a,adj,b,inv,other,sizes,di)
            peaks['lu_on_flagged'] = max(peaks['lu_on_flagged'],float((abs(df)/radius).max()))
            peaks['inversion_on_flagged'] = max(peaks['inversion_on_flagged'],float((abs(dv)/radius).max()))
            counts['pivots_changed'] += int(not same)
            counts['factor_events'] += int((abs(df)>radius).any())
            counts['inversion_events'] += int((abs(dv)>radius).any())
            peaks['exact_on_flagged'] = max(peaks['exact_on_flagged'],float((abs(dx)/radius).max()))
            counts['exact_checks'] += 1
            counts['exact_events'] += int((abs(dx)>radius).any())
            active = np.logical_or.reduce([im, *(abs(v)>radius for v in deltas.values())])
            for i,j in np.argwhere(active):
                r = radius[i,j]
                tables.append(dict(trace=tag,step=step,element=e+1,quantity=key,direction=sign,
                    before=float(old).hex(),after=float(new).hex(),vertex=int(vertices[i])+1,
                    inverse_over=bool(im[i,j]),pattern=''.join(pattern),
                    region=(3*e)//144+1,tensor=TENSOR[j],rows=[int(y)+1 for y in rows[i]],
                    count=int(sizes[i]),in_gate=bool(target[i,j]),limit_MPa=float(r),
                    inverse_MPa=float(di[i,j]),balanced_MPa=float(db[i,j]),exact_MPa=float(dx[i,j]),
                    inverse_radii=float(di[i,j]/r),balanced_radii=float(db[i,j]/r),
                    exact_radii=float(dx[i,j]/r),lu_radii=float(df[i,j]/r),
                    inversion_radii=float(dv[i,j]/r),same_pivots=same,
                    ordered_inverse_radii=float(deltas['inverse'][i,j]/r),
                    unscaled_direct_radii=float(deltas['direct'][i,j]/r),
                    scaled_inverse_radii=float(deltas['scaled-inverse'][i,j]/r),
                    recorded_minus_archive_radii=float(original[i,j]/r),
                    installed_minus_archive_radii=float((gate[anchors[i],j]-ref[anchors[i],j])/r)))
    exigir(counts['inverse_checks']==480 and counts['trials']>0,'Coverage')
    exigir(sum(patterns.values())==counts['trials'],'Method coverage')
    return dict(step=step,other_profile_weight_delta=weight_delta,**dict(counts),peaks=peaks,
                peak_at=peak_at,methods=audit,patterns=dict(patterns))


def worker(data,out,tag):
    env = environment(tag)
    _,ids,groups = geometry()
    results,events = [],[]
    with ExitStack() as stack:
        ends,traces,meta,sources = records(stack,data)
        for step in STEPS:
            cache = {}
            def stress(src):
                return read_step(src,f'Results_{step}.vtk',cache)[0]['Sigma_ij']
            r = batch(tag,step,traces,stress(ends['archive']),stress(sources[tag]['history-trace']),
                      stress(ends['candidate']),ids,groups,events)
            results.append(r)
            print(tag,step,r['trials'],r['inverse_events'],r['balanced_events'],flush=True)
    salida(out/(tag+'.json'),dict(environment=env,windows=meta[tag],batches=results,events=events))


def run(data,out):
    check_cpu()
    out.mkdir(parents=True,exist_ok=False)
    parts,rows = [],[]
    for tag,kernel in LOCAL.items():
        env = dict(os.environ,OPENBLAS_CORETYPE=kernel,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
                   MKL_NUM_THREADS='1',GOTO_NUM_THREADS='1')
        subprocess.run([sys.executable,__file__,str(data),str(out),'--worker',tag],check=True,env=env)
        x = json.loads((out/(tag+'.json')).read_bytes())
        exigir([r['step'] for r in x['batches']]==list(STEPS),'Steps')
        parts.extend(x['batches'])
        rows.extend(x['events'])
    keys = ('inverse_checks','trials','inverse_events','balanced_events','exact_checks','exact_events',
            'inverse_occurrences','balanced_occurrences','tests_with_multiplicity',
            'pivots_changed','factor_events','inversion_events')
    totals = {key:sum(r[key] for r in parts) for key in keys}
    exigir(totals['inverse_checks']==480*len(STEPS)*len(LOCAL),'Inverse coverage')
    exigir(totals['exact_checks']==len({(r['trace'],r['step'],r['element'],r['quantity'],
                                        r['direction']) for r in rows}), 'Witness count')
    peaks = {key:max(r['peaks'][key] for r in parts) for key in parts[0]['peaks']}
    unique = sorted({(r['step'],i,r['tensor']) for r in rows
                     if r['in_gate'] and r['inverse_over'] for i in r['rows']})
    methods = {k:dict(events=sum(r['methods'][k]['events'] for r in parts),
                      occurrences=sum(r['methods'][k]['occurrences'] for r in parts),
                      peak=max(r['methods'][k]['peak'] for r in parts)) for k in METHODS}
    patterns = sum((Counter(r['patterns']) for r in parts), Counter())
    exigir(sum(patterns.values())==totals['trials'],'Methods')
    for j,k in enumerate(METHODS):
        exigir(sum(n for pattern,n in patterns.items() if pattern[j]=='1')==methods[k]['events'],
               'Inconsistent method summary')
    exigir(totals['exact_checks']==totals['trials']-patterns['0000'],'Flagged trial total')
    if rows:
        tabla(out/'events.csv',rows)
    salida(out/'summary.json',dict(totals=totals,peak_radii=peaks,limits=TOLERANCE,
          methods=methods,pattern_order=METHODS,patterns=dict(patterns),
          gate_occurrences=len(unique),affected_gate_rows=unique,traces=PINS['traces']))


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--worker',choices=LOCAL)
    args=p.parse_args()
    if args.worker:
        worker(args.data,args.out,args.worker)
    else:
        run(args.data,args.out)
