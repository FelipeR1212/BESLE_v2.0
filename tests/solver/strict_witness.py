"""Can a single 50 MPa output be within the limits of all five older targets?

Re-read the raw stress lines for the two steps selected by the full survey.
An exclusion at even one component suffices. This does not rank the targets
or say that different environments must return identical numbers.
"""
import argparse
from contextlib import ExitStack
import csv
from fractions import Fraction
from functools import lru_cache
import itertools
import json
import math
from pathlib import Path
from zipfile import ZipFile

from strict_project import LIMITS, digest, require

ARCHIVE = dict(name='17153032615-besle-2.1.1-windows-x64.zip',
               sha256='09d528ac78dd52a4a51d3615c60c51a0cfb21ae05b8e711a6e89378de015fd80')
TARGETS = {
    'package/half/archive':('archive','packaging-tests/runtime-edit/modified-results/'),
    **{system+'/'+case+'/reference':('series-'+system,case+'/reference/Results/')
       for system in ('linux','windows') for case in ('half','auto-blas')},
}


def bound(x):
    """Cover the rounded binary64 subtraction by one additional outward ULP."""
    require(math.isfinite(x),'Non-finite reference')
    limit = LIMITS['atol'] + LIMITS['rtol']*abs(x)
    return math.nextafter(limit, math.inf)


def gap(a,b):
    return abs(Fraction(a)-Fraction(b))-Fraction(bound(a))-Fraction(bound(b))


def stresses(data):
    lines = data.splitlines()
    start, = (i+1 for i,line in enumerate(lines) if line.split() == [b'Sigma_ij',b'6',b'1440',b'double'])
    require(len(lines)>start+1440 and lines[start+1440].split()==[b'sigma_VM',b'1',b'1440',b'double'],
            'Stress length')
    result = [tuple(map(float,line.split())) for line in lines[start:start+1440]]
    require(all(len(row)==6 and all(map(math.isfinite,row)) for row in result), 'Stress rows')
    return result


def widest(a,b,read):
    best = None
    for step in (13,79):
        for i,(x,y) in enumerate(zip(read(a,step),read(b,step),strict=True),1):
            for j,(u,v) in enumerate(zip(x,y,strict=True),1):
                # Screening only. Every assertion below uses exact rational distances.
                if abs(u-v)<=LIMITS['atol']:
                    continue
                g=gap(u,v)
                if g>0 and (best is None or g>best[0]):
                    best = (g,step,i,j,u,v)
    require(best is not None,'No conflicting entry found for '+a+' vs '+b)
    g,step,i,j,u,v = best
    lower = math.nextafter(float(g),0.)
    require(0 < Fraction(lower) <= g, 'Inconsistent lower bound')
    return dict(left=a,right=b,step=step,row=i,component=j,tensor=('11','22','33','23','13','12')[j-1],
                left_mpa=u,right_mpa=v,upper_radius_left=bound(u),upper_radius_right=bound(v),
                gap_lower_mpa=lower,exact_numerator=g.numerator,exact_denominator=g.denominator)


def run(data,manifest,out):
    spec = json.loads(manifest.read_bytes())
    spec['archive'] = ARCHIVE
    handles = {}
    with ExitStack() as stack:
        for key,_ in TARGETS.values():
            if key in handles:
                continue
            name=spec[key]['name']
            require(name==Path(name).name and '/' not in name and '\\' not in name, 'Invalid archive name')
            path=data/name
            require(digest(path)==spec[key]['sha256'], 'Archive digest')
            z=stack.enter_context(ZipFile(path))
            require(len(z.namelist())==len(set(z.namelist())), 'Duplicate entry')
            handles[key]=z

        @lru_cache(maxsize=10)
        def read(target,step):
            key,prefix=TARGETS[target]
            return stresses(handles[key].read(prefix+f'Results_{step}.vtk'))

        rows = [widest(a,b,read) for a,b in itertools.combinations(TARGETS,2)]
    require(len(rows)==10, 'Incomplete set')
    with out.open('x',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],delimiter=';')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), 'historical pairs with verified disjoint component intervals')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('data','manifest','out'):
        parser.add_argument(key,type=Path)
    run(**vars(parser.parse_args()))
