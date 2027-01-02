"""Record both P0 recovery methods on the very same local systems.

Only the temporary f338c96 checkout on a hosted test machine is edited.
The pristine executable is run first. The other two runs use ONE binary,
selecting which of the two computed solutions reaches the old exporter.
No archive or reference values enter the local linear systems.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HISTORY = 'f338c966fc9357b2915934f80e24dcbf901d646a'
ENGINE = '0278f5b181ee031cf4c67a2566d63d882834ed03'
ARCHIVE_SERIES = '21f0a74415e3cfff1b2033d8c0d2b1b1ecad619ee4620e339171585cf11be478'
MODULE = Path('BESLE_ROOT/src/Response_S_S.f90')
EXTRA = 'paired_recovery.f90'
PAST_HASH = 'bbe7362f7b87e13d2a8ff16d9bd8e0f75088beb89b0cbddcc2abae6f02baffc5'
PRESENT_HASH = 'd6a49843af64a0c13366535b55549ed0579f8f49aa1ec5cbc1acff52add3e84b'
FOCUS = (1, 13, 78, 79, 172)
WIDTH = 585
CASES = ('pristine','recorded','balanced')
ROOT = Path(__file__).resolve().parents[2]
PAST = ROOT/'source-history'
BUILD = ROOT/'build-history'
OUT = ROOT/'validation/lab'

DRIVER = """SUBROUTINE paired_p0(el,weights,a,inv,b,legacy,stress,grad)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: el
    REAL(8), INTENT(IN) :: weights(9,1),a(15,15),inv(15,15),b(15,3),legacy(15,3)
    REAL(8), INTENT(INOUT) :: stress(3,6),grad(3,9)
    INTEGER, SAVE :: cursor=0,unit
    CHARACTER(32), SAVE :: mode
    REAL(8) :: work(15,15),direct(15,3)
    IF (cursor==0) THEN
        CALL GET_ENVIRONMENT_VARIABLE('BESLE_LAB_OPTION',mode)
        IF (mode/='recorded'.AND.mode/='balanced') ERROR STOP 'Unknown P0 probe mode'
        OPEN(NEWUNIT=unit,file='paired.bin',form='unformatted',access='stream',status='new',action='write')
    END IF
    IF (el/=MOD(cursor,480)+1) ERROR STOP 'Unexpected P0 order'
    work=a
    direct=b
    CALL recover_balanced(work,direct,el)
    IF (el==1) WRITE(unit) weights
    WRITE(unit) a,inv,b,legacy,direct
    IF (mode=='balanced') THEN
        stress=TRANSPOSE(direct(1:6,:))
        grad=TRANSPOSE(direct(7:15,:))
    END IF
    cursor=cursor+1
    IF (cursor==96000) CLOSE(unit)
END SUBROUTINE paired_p0
"""
EXTRA_CMAKE = """
target_sources(BESLE PRIVATE paired_recovery.f90)
set_property(SOURCE paired_recovery.f90 APPEND PROPERTY COMPILE_OPTIONS -fno-fast-math -ffp-contract=off)
"""


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(data):
    return sha256(data).hexdigest()


def series_hash(items):
    files = {r['name']:r['sha256'] for r in items}
    check(len(files)==len(items)==200,'VTK inventory')
    return digest(b''.join(bytes.fromhex(files[f'Results_{s}.vtk']) for s in range(1,201)))


def instrument(past, present):
    """Keep the original inverse and product intact. Record B and X at each node."""
    check(digest(past.encode())==PAST_HASH and digest(present.encode())==PRESENT_HASH,'Changed source')
    for anchor,extra,before in (
        ('    REAL(8) :: trac(3), sigma_el(3,6)',
         '    REAL(8) :: local_a(15,15), local_b(15,3), local_x(15,3)',False),
        ('    CALL DGETRF(M, N1, Mat, LDA, IPIV, INFO)','    local_a=Mat',True),
        ('        x_el_aux = MATMUL(Mat,vec)',
         '        local_b(:,i)=vec(:,1)\n        local_x(:,i)=x_el_aux(:,1)',False),
        ('END SUBROUTINE gradient_u',
         '    CALL paired_p0(el,N_Geo_nodes2,local_a,Mat,local_b,local_x,sigma_el,grad_u_el)',True)):
        check(past.count(anchor)==1,'Probe anchor '+anchor)
        past=past.replace(anchor,extra+'\n'+anchor if before else anchor+'\n'+extra)
    begin=present.index('SUBROUTINE recover_balanced(')
    end=present.index('END SUBROUTINE recovery_error',begin)+len('END SUBROUTINE recovery_error')
    return past, DRIVER+present[begin:end]+'\n'


def revision(folder, name='HEAD'):
    return subprocess.check_output(['git','-C',str(folder),'rev-parse',name],text=True).strip()


def guard():
    check(os.name=='nt' and os.getenv('HOST_KIND')=='github-hosted' and
          os.getenv('GITHUB_ACTIONS')=='true' and os.getenv('GITHUB_REPOSITORY')=='FelipeR1212/BESLE_v2.0'
          and os.getenv('GITHUB_REF')=='refs/heads/feature/windows-2.1.1','Disposable Windows runner required')
    check(revision(PAST)==HISTORY and revision(ROOT,'HEAD:BESLE_ROOT')==ENGINE and
          revision(ROOT)==os.environ['GITHUB_SHA'],'Unexpected revision')


def save_build(label):
    binary=BUILD/'bin/BESLE.exe'
    entries=json.loads((BUILD/'compile_commands.json').read_bytes())
    expected=21 if label=='pristine' else 22
    check(len(entries)==expected,'Translation unit count')
    items={}
    for row in entries:
        path=Path(row['file'])
        obj=Path(row['directory'])/row['output']
        check(path.name not in items and obj.is_file(),'Build inventory')
        items[path.name]=dict(source=digest(path.read_bytes()),object=digest(obj.read_bytes()))
    shutil.copyfile(BUILD/'compile_commands.json',OUT/(label+'.json'))
    (OUT/(label+'.inventory.json')).write_text(json.dumps(items,indent=2))
    return binary


def prepare():
    guard()
    OUT.mkdir(parents=True,exist_ok=False)
    pristine=save_build('pristine')
    (ROOT/'pristine').mkdir()
    shutil.copyfile(pristine,ROOT/'pristine/BESLE.exe')
    past=PAST/MODULE
    mod,aux=instrument(past.read_text(encoding='utf-8'),(ROOT/MODULE).read_text(encoding='utf-8'))
    past.write_text(mod,encoding='utf-8')
    with (PAST/EXTRA).open('x',encoding='utf-8') as f:
        f.write(aux)
    with (PAST/'CMakeLists.txt').open('a',encoding='utf-8') as f:
        f.write(EXTRA_CMAKE)
    for name in (MODULE,Path(EXTRA),Path('CMakeLists.txt')):
        shutil.copyfile(PAST/name,OUT/name.name)


def inputs(block):
    """Store only A and B for the 195 steps outside the detailed investigation."""
    check(len(block)==8*(9+480*WIDTH),'Partial trace')
    raw=memoryview(block)
    data=bytearray(raw[:72])
    for start in range(72,len(block),WIDTH*8):
        data.extend(raw[start:start+225*8])
        data.extend(raw[start+450*8:start+495*8])
    return bytes(data)


def capture(file,keep):
    rows=[]
    with file.open('rb') as stream:
        for step in range(1,201):
            raw=stream.read(8*(9+480*WIDTH))
            small=inputs(raw)
            block=raw if step in FOCUS else small
            if keep:
                (file.parent/f'system-{step}.bin').write_bytes(block)
            rows.append(dict(step=step,full=digest(raw),inputs=digest(small),stored=digest(block)))
        check(not stream.read(1),'Trailing trace data')
    file.unlink()
    return rows


def run():
    from phase4 import launch, inventory, write
    from runtime_inventory import identity
    guard()
    binary=save_build('trial')
    before=ROOT/'pristine/BESLE.exe'
    meta=inventory(binary,True)
    meta.update(original=identity(before),revision=HISTORY,engine=ENGINE,
                worker=int(os.environ['WORKER']),run=int(os.environ['GITHUB_RUN_ID']))
    write(OUT/'host.json',meta)
    for name in ('Mesh/Box/Transient.dat','Material/Data/Isotropic/Material_9.dat'):
        check((PAST/'BESLE_ROOT'/name).read_bytes()==(ROOT/'BESLE_ROOT'/name).read_bytes(),name)
    report={}
    for label in CASES:
        program=before if label=='pristine' else binary
        row=launch(label,program,2,None,'' if label=='pristine' else label,540,True)
        check(row['completed'] and row['rank_traces']==2,'Incomplete '+label)
        row['series']=series_hash(row['vtk'])
        row['matches_archive']=row['series']==ARCHIVE_SERIES
        print(label,row['series'],'archive match',row['matches_archive'],flush=True)
        folder=OUT/label
        if label!='pristine':
            row['trace']=capture(folder/'paired.bin',label=='recorded')
        report[label]=row
        write(OUT/'report.json',report)
        # Keep every output unless the pre-existing, fixed archive holds all these exact bytes.
        if row['matches_archive']:
            for item in row['vtk']:
                (folder/'Results'/item['name']).unlink()
    check(report['recorded']['trace']==report['balanced']['trace'],'The local systems or solutions changed')
    check(len({tuple(r['kernels']) for r in report.values()})==1,'OpenBLAS changed')
    print('Same A, inverse, B and both solutions on all 200 steps.',flush=True)


if __name__=='__main__':
    if sys.argv[1:]==['prepare']:
        prepare()
    elif sys.argv[1:]==['run']:
        run()
    else:
        raise SystemExit('Expected prepare or run')
