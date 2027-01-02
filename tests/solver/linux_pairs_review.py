"""Audit strict 50 MPa migrations without conflating changes to the reference and candidate.

Hold each original output fixed and compare both current runs with it.
Also swap the original while keeping each current output fixed. Only the
matched, same-kernel pairs describe the native migration. The crossed
pairs locate sensitivity to the selected comparison endpoints.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
from fractions import Fraction
from itertools import combinations, product
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np

from audit_e945c4c.lectura import exigir, huella, salida, tabla
from check_profiles import check
from check_reference_fields import p0_stiffness
from linux_kernel_pairs import CASE, selection
from p0_kernel_pairs import opened, threshold
from p0_precision import geometry
from profile_matrix import record
from strict_history import gather
from strict_project import LIMITS, OLD, PROFILES, inputs, inspect_log, normalize
from strict_review import FIELDS, FOLDERS, NAMES, check_metrics, measure, read_vtk, summarize
from strict_witness import bound, gap, stresses

COMMIT = 'cbdfec987238a164d440564e528c29f752d29480'
RUN = 53254152743
GROUPS = ('auto','alternate')
MATRIX = list(product(GROUPS,repeat=2))
THREADS = ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','GOTO_NUM_THREADS')
PREVIOUS = '36ce64805d94c20068e7d8f721be0fcde9ae7243662791d90e0df13ee0f64997'
CURRENT = 'f97a48ea0626a2088952446eb166d9d4d4b0d686f8d2e7b0ccc4a7e5a6859ef1'


def classify(bits):
    """Row = reference. Column = candidate. A one means a component exceeded its limit."""
    exigir(len(bits)==4 and all(v in (0,1) for v in bits),'Invalid outcome matrix')
    aa,ab,ba,bb=bits
    reference=aa!=ba or ab!=bb
    candidate=aa!=ab or ba!=bb
    if reference and candidate:
        return 'both'
    if reference:
        return 'reference_only'
    if candidate:
        return 'candidate_only'
    return 'always_exceeds' if aa else 'always_within'


def changes(slot,step,refs,targets,ids,rows):
    """Classify all entries that exceed a limit in at least one of the four pairings."""
    totals=np.zeros(4,dtype=np.int64)
    for field in FIELDS:
        a,b=(refs[k][field] for k in GROUPS)
        x,y=(targets[k][field] for k in GROUPS)
        exigir(a.shape==b.shape==x.shape==y.shape and a.shape[0]==len(ids),'Endpoint dimensions')
        masks=np.stack([abs(target-source)>threshold(source)
                        for source in (a,b) for target in (x,y)])
        totals+=masks.sum(axis=(1,2))
        for i,j in np.argwhere(masks.any(axis=0)):
            bits=tuple(map(int,masks[:,i,j]))
            u,v,p,q=(float(f[i,j]) for f in (a,b,x,y))
            rows.append(dict(slot=slot,step=step,field=field,row=int(i+1),component=int(j+1),
                        vertex=int(ids[i]+1),aa=bits[0],ab=bits[1],ba=bits[2],bb=bits[3],
                        category=classify(bits),reference_auto=u,reference_alternate=v,
                        current_auto=p,current_alternate=q,reference_shift=v-u,current_shift=q-p,
                        limit_auto=float(threshold(u)),limit_alternate=float(threshold(v)),
                        disjoint_references=gap(u,v)>0))
    return totals.tolist()


def transitions(rows):
    states=Counter(r['category'] for r in rows)
    return {k:states[k] for k in ('always_exceeds','reference_only','candidate_only','both')}


def pinned(path):
    pins=json.loads(path.read_bytes())
    exigir(set(pins)=={'linux-pairs-'+str(i) for i in (1,2,3)},'Missing jobs')
    for label,pin in pins.items():
        exigir(pin['run']==RUN and pin['commit']==COMMIT and
               re.fullmatch(r'[0-9]+-'+re.escape(label)+r'\.zip',pin['name']) and
               re.fullmatch('[0-9a-f]{64}',pin['sha256']),'Unexpected job identity')
    return pins


def runtime(data,mode,request,exe):
    settings={name:'1' for name in THREADS}
    if request:
        settings['OPENBLAS_CORETYPE']=request
    if mode=='replay':
        settings.update(BESLE_DRM_MASS='inverse',BESLE_STRESS_RECOVERY='legacy')
    exigir(data['exit']==0 and data['seconds']>0 and 'timeout' not in data and
           data['settings']==settings and data['binary']['sha256']==exe and
           len(data['rank_modules'])==2,'MPI settings, binary or exit')
    traces=[]
    for paths in data['rank_modules'].values():
        loaded=[data['modules'][p] for p in paths]
        libs={m['name']:m['sha256'] for m in loaded}
        exigir(len(libs)==len(loaded) and all(re.fullmatch('[0-9a-f]{64}',v) for v in libs.values())
               and all(any(k.startswith(prefix) for k in libs) for prefix in
                       ('libopenblas','libmpi.','libdmumps','libscalapack')),'Missing library evidence')
        traces.append(libs)
    exigir(traces[0]==traces[1],'Different rank libraries')
    return traces[0]


def check_trial(z,root,mode,expected,n,request,binary,receipt):
    exigir(receipt['profile']==mode and receipt['steps']==n and receipt['kernel']==expected,
           'Wrong run receipt')
    files=inputs(CASE,mode=='reference')
    exigir(set(receipt['files'])==set(files),'Input inventory')
    for name,contents in files.items():
        raw=z.read(root+name)
        exigir(huella(raw)==receipt['files'][name] and normalize(raw)==normalize(contents),'Input '+name)
    log=z.read(root+'BESLE.log')
    exigir(huella(log)==receipt['log'] and
           inspect_log(log.decode(errors='replace'),CASE,mode,n)==expected,'Effective kernel')
    lib=runtime(record(z,root+'runtime.json'),mode,request,binary)
    path=root+'Results/'
    names={p[len(path):] for p in z.namelist() if p.startswith(path) and p.endswith('.vtk')}
    exigir(names==set(NAMES[:n])==set(receipt['vtk']),'VTK inventory')
    cfg=None
    if mode!='reference':
        raw=normalize(z.read(path+'run_parameters.txt')).decode()
        load=re.findall(r'\bBOX_FACE_2\s*=\s*([^,]+)',raw)
        exigir(len(load)==1 and float(load[0].replace('D','E'))==5.e7 and
               re.findall(r'\bTIME_STEPS\s*=\s*(\d+)',raw)==['200'] and
               re.findall(r'Active MPI processes:\s*(\d+)',raw)==['2'] and
               re.findall(r'Steps scheduled:\s*(\d+)',raw)==[str(n)] and
               re.findall(r'OPENBLAS_CORETYPE:\s*(\S+)',raw)==[request or 'automatic'] and
               raw.count('&BESLE_CONFIG')==1,'Unexpected effective parameters')
        cfg=huella(raw.split('&BESLE_CONFIG')[1].strip().encode())
    return (z,path,receipt['vtk']),lib,cfg


def inspect(z,slot,tables):
    host=record(z,'host.json')
    exigir(int(host['run'])==RUN and host['commit']==COMMIT and host['source']==OLD and
           host['slot']==slot and host['system'].startswith('Linux'),'Unexpected host')
    with TemporaryDirectory() as tmp:
        for label,mode,n in [('before','baseline-strict',20),('after','strict',22)]:
            (Path(tmp)/'compile_commands.json').write_bytes(z.read(label+'.json'))
            check(Path(tmp),mode,n)
    plan=record(z,'plan.json')
    probe=plan['probe']
    kernel=probe['kernel']
    order=selection(slot,kernel,host['flags'])
    checks=record(z,'checks.json')
    exigir(plan['order']==[list(t) for t in order] and list(checks)==[t[0] for t in order],'Trial order')
    binary=host['binary']['sha256']
    exigir(binary==CURRENT and host['previous']==PREVIOUS,'Different strict Linux binary')
    source,libs,config=check_trial(z,'probe/','current',kernel,1,None,binary,probe)
    exigir(huella(z.read(source[1]+NAMES[0]))==source[2][NAMES[0]],'Probe digest')
    reports={}
    sources={}
    # The reference executable predates the OpenMP linkage in the current
    # build. Compare full library sets within each binary and also verify
    # all common libraries between binaries.
    by_binary={binary:libs}
    for label,request,n in order:
        core=request or kernel
        report=record(z,label+'/migration/migration.json')
        exigir(report['case']==CASE and report['solver']==binary and report['mpi']==host['mpi']['sha256']
               and report['steps']==n and report['expected_source']==OLD and
               set(report['runs'])==set(PROFILES) and report['tolerance']==LIMITS and
               report['migration_status']==report['checks']['current']['status'] and
               checks[label]==dict(kernel=core,steps=n,checks=report['checks']),'Native comparison identity')
        reports[label]=report['checks']
        for mode in PROFILES:
            prefix=label+'/'+('reference/' if mode=='reference' else 'migration/'+mode+'/')
            exe=host['previous'] if mode=='reference' else binary
            source,other,params=check_trial(z,prefix,mode,core,n,request,exe,report['runs'][mode])
            exigir(other==by_binary.setdefault(exe,other),'Libraries changed for one executable')
            exigir(other==libs or (mode=='reference' and
                   other=={k:v for k,v in libs.items() if not k.startswith('libgomp.')}),
                   'Different shared libraries between solver revisions')
            exigir(mode=='reference' or params==config,'Changed effective parameters')
            sources[label,mode]=source
            tables['runs'].append(dict(slot=slot,cpu=host['cpu'],label=label,mode=mode,request=request,
                kernel=core,steps=n,binary=exe,mpi=host['mpi']['sha256'],config=params,
                log=report['runs'][mode]['log'],**{k:other.get(k) for k in sorted(libs)}))
    exigir(probe['vtk'][NAMES[0]]==sources['auto','current'][2][NAMES[0]],'Probe and full run differ')
    return sources,reports,{key:row['kernel'] for key,row in checks.items()}


def load_step(source,name,xyz,cache):
    z,prefix,sums=source
    raw=z.read(prefix+name)
    h=huella(raw)
    exigir(sums[name]==h,'VTK digest '+prefix+name)
    if h not in cache:
        cache[h]=read_vtk(raw,name,xyz)
    return cache[h],h


def single_history(data,pins,out):
    """Read previously saved native runs without using the new jobs."""
    xyz,ids,_=geometry()
    tables=dict(history=[],sites=[],haswell=[],previous_pairs=[],same_kernel=[])
    stress={}
    samples={}
    for version,pin in pins.items():
        exigir(re.fullmatch('[0-9a-f]{7}',version) and
               re.fullmatch(r'\d+-solver-linux\.zip',pin['name']) and
               pin.get('commit',version).startswith(version),'Unexpected historical input')
        with ExitStack() as stack:
            z=opened(stack,data,pin)
            exigir(z.read('dispatch/binaries.sha256').decode().split()[0]==CURRENT and
                   re.findall(r'([a-f0-9]{64})\s+build-phase2-strict/bin/BESLE',
                              z.read('baseline-strict/binaries.sha256').decode())==[PREVIOUS],
                   'Different Linux binary')
            gather(z,'linux',version,tables,stress)
            for mode,sub in FOLDERS.items():
                raw=z.read(sub+CASE+'/Results/'+NAMES[0])
                samples[version,mode]=read_vtk(raw,NAMES[0],xyz)
    autos={r['version']:r for r in tables['history'] if r['case']==CASE}
    for left,right in product(autos,repeat=2):
        r,c=autos[left],autos[right]
        key=left+' vs '+right
        values=measure(samples[left,'reference'],samples[right,'current'],xyz,ids,[],key,1)
        tables['previous_pairs'].append(dict(reference=left,candidate=right,old_kernel=r['archive_kernel'],
            current_kernel=c['current_kernel'],same_build=left==right,**values))
    for left,right in combinations(autos,2):
        a,b=autos[left],autos[right]
        if a['archive_kernel']!=b['archive_kernel']:
            continue
        for mode,column in [('reference','archive_hash'),('current','current_hash'),('replay','replay_hash')]:
            x,y=samples[left,mode],samples[right,mode]
            values=measure(x,y,xyz,ids,[],left+' vs '+right,1)
            tables['same_kernel'].append(dict(mode=mode,kernel=a['archive_kernel'],
                identical=a[column]==b[column],changed_values=sum(int((x[f]!=y[f]).sum()) for f in FIELDS),
                **values))
    for key,rows in tables.items():
        if rows:
            tabla(out/(key+'.csv'),rows)
    return autos


def comparisons():
    """Both directions for kernel changes, plus matched replay and crossed migrations."""
    for a,b in MATRIX:
        yield ('direct' if a==b else 'crossed'),(a,'reference'),(b,'current')
        if a==b:
            yield 'replay',(a,'reference'),(a,'replay')
        else:
            for mode in ('reference','current','replay'):
                yield 'kernel',(a,mode),(b,mode)


def check_fixed(slot,sources,reports,xyz,ids,tables,history):
    fields={}
    for mode in PROFILES:
        f,h=load_step(sources['fixed',mode],NAMES[0],xyz,{})
        fields[mode]=f
        history['Sandybridge',mode].add(h)
    for mode in ('current','replay'):
        key=f'{slot}/fixed/{mode}'
        row=measure(fields['reference'],fields[mode],xyz,ids,tables['locations'],key,1)
        check_metrics(reports['fixed'][mode],row,1)
        same=sources['fixed','reference'][2]==sources['fixed',mode][2]
        exigir(int(same)==reports['fixed'][mode]['identical'],'Fixed byte count')
        tables['fixed'].append(dict(slot=slot,mode=mode,identical=same,**row))


def certificate(sources,kernels,decisions):
    """Re-read the two raw historical stress rows for the largest proven gap.

    Candidate values only locate entries to inspect. The actual exclusion
    uses just the two historical values and rounded-out component radii.
    """
    cases=[r for r in decisions if r['field']=='Sigma_ij' and r['disjoint_references']]
    if not cases:
        return None
    item=max(cases,key=lambda r:gap(r['reference_auto'],r['reference_alternate']))
    step,row,component=(item[k] for k in ('step','row','component'))
    values=[]
    digests=[]
    for key in GROUPS:
        z,base,hashes=sources[key,'reference']
        name=NAMES[step-1]
        raw=z.read(base+name)
        digest=huella(raw)
        value=stresses(raw)[row-1][component-1]
        exigir(digest==hashes[name] and value==item['reference_'+key],'Unverified stress row')
        values.append(value)
        digests.append(digest)
    a,b=values
    distance=gap(a,b)
    lower=math.nextafter(float(distance),0.)
    exigir(0 < Fraction(lower) <= distance,'Unverified interval separation')
    return dict(slot=item['slot'],step=step,row=row,vertex=item['vertex'],component=component,
                tensor=('11','22','33','23','13','12')[component-1],auto=kernels['auto'],
                alternate=kernels['alternate'],auto_mpa=a,alternate_mpa=b,
                radius_auto=bound(a),radius_alternate=bound(b),gap_lower_mpa=lower,
                numerator=distance.numerator,denominator=distance.denominator,
                auto_sha256=digests[0],alternate_sha256=digests[1])


def analyze_slot(slot,sources,reports,kernels,tables,history):
    xyz,ids,_=geometry()
    check_fixed(slot,sources,reports,xyz,ids,tables,history)
    c=p0_stiffness()
    jobs=list(comparisons())
    buckets={p:[] for p in jobs}
    materials={key:dict(total=0,excess=0,peak=0.) for key in sources if key[0]!='fixed'}
    first=len(tables['sensitivity'])
    for i,name in enumerate(NAMES,1):
        if i%50==0:
            print('Slot',slot,'step',i,flush=True)
        cache,fields,hashes={},{},{}
        for key,check in materials.items():
            f,h=load_step(sources[key],name,xyz,cache)
            fields[key],hashes[key]=f,h
            if i==1:
                history[kernels[key[0]],key[1]].add(h)
            residual=abs(f['Sigma_ij']-f['Epsilon_ij']@c.T)
            check['total']+=residual.size
            check['excess']+=int((residual>threshold(f['Sigma_ij'])).sum())
            check['peak']=max(check['peak'],float(residual.max()))
        counts=changes(slot,i,{k:fields[k,'reference'] for k in GROUPS},
                       {k:fields[k,'current'] for k in GROUPS},ids,tables['sensitivity'])
        for kind,a,b in jobs:
            key=f'{slot}/'+('/'.join(a))+' vs '+('/'.join(b))
            m=measure(fields[a],fields[b],xyz,ids,tables['locations'],key,i)
            if kind in ('direct','crossed'):
                exigir(counts[MATRIX.index((a[0],b[0]))]==m['violations'],'Unclassified component')
            m['identical']=hashes[a]==hashes[b]
            buckets[kind,a,b].append(m)
            tables['steps'].append(m)
    for (kind,a,b),rows in buckets.items():
        summary=summarize(rows)
        if kind in ('direct','replay'):
            original=reports[a[0]][b[1]]
            check_metrics(original,summary,200)
            exigir(summary['identical']==original['identical'],'Native byte count')
        tables['pairs'].append(dict(slot=slot,kind=kind,left=a[1],left_kernel=kernels[a[0]],
            right=b[1],right_kernel=kernels[b[0]],**summary))
    for (label,mode),row in materials.items():
        exigir(row['total']==1728000,'Incomplete stress field')
        tables['material'].append(dict(slot=slot,kernel=kernels[label],mode=mode,**row))
    decisions=tables['sensitivity'][first:]
    proof=certificate(sources,kernels,decisions)
    if proof:
        tables['witnesses'].append(proof)
    tables['effects'].append(dict(slot=slot,a=kernels['auto'],b=kernels['alternate'],
            affected=len(decisions),disjoint=sum(r['disjoint_references'] for r in decisions),
            unique_sites=len({(r['step'],r['field'],r['vertex'],r['component'])
                for r in decisions}),**transitions(decisions)))


def run(data,manifest,out,history=None):
    from collections import defaultdict
    spec=pinned(manifest)
    past=json.loads(history.read_bytes()) if history else {}
    tables={k:[] for k in ('runs','pairs','steps','locations','sensitivity','effects','material','fixed','overlap','witnesses')}
    observations=defaultdict(set)
    out.mkdir(parents=True,exist_ok=False)
    old=single_history(data,past,out/'history') if past else {}
    series={}
    for slot in range(1,4):
        with ExitStack() as stack:
            z=opened(stack,data,spec['linux-pairs-'+str(slot)])
            sources,results,kernels=inspect(z,slot,tables)
            analyze_slot(slot,sources,results,kernels,tables,observations)
            for (label,mode),(_,_,hashes) in sources.items():
                if label!='fixed':
                    series[slot,kernels[label],mode]=hashes
    for (a,ka,ma),(b,kb,mb) in combinations(series,2):
        if a!=b and ka==kb and ma==mb:
            first,second=series[a,ka,ma],series[b,kb,mb]
            tables['overlap'].append(dict(left=a,right=b,kernel=ka,mode=ma,
                identical=sum(first[name]==second[name] for name in NAMES)))
    if old:
        tables['history_links']=[]
        for version,row in old.items():
            kernel=row['archive_kernel']
            for mode,key in [('reference','archive_hash'),('current','current_hash'),('replay','replay_hash')]:
                known=observations[kernel,mode]
                tables['history_links'].append(dict(version=version,mode=mode,kernel=kernel,
                    distinct=len(known),matched=row[key] in known if known else None))
    for key,rows in tables.items():
        if rows:
            tabla(out/(key+'.csv'),rows)
    overview={k:dict(Counter(r['status'] for r in tables['pairs'] if r['kind']==k))
              for k in ('direct','crossed','replay','kernel')}
    first=[dict(kernel=k,mode=m,sha256=sorted(values)) for (k,m),values in sorted(observations.items())]
    salida(out/'summary.json',dict(inputs=spec,history=past,limits=LIMITS,results=overview,
           first=first,effects=tables['effects']))
    print(overview)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    for key in ('data','manifest','out'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--history',type=Path)
    run(**vars(parser.parse_args()))
