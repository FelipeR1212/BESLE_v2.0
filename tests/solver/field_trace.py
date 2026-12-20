"""Trace A, b, x and stress recovery in a throwaway CI checkout only.

Run prepare before building the diagnostic executable. Never apply this
transformation to an application to be packaged. Only generated fixtures
with known dimensions are collected. No external project input is used.
"""
import json
import os
from pathlib import Path
import re
import shutil
import sys


def apply_once(s, before, after):
    if s.count(before) != 1:
        raise ValueError("Unexpected source structure: "+before)
    return s.replace(before, after)


def prepare():
    source = Path("BESLE_ROOT/src")
    pristine = Path("trial")
    main, response = source/"BESLE.f90", source/"Response_S_S.f90"
    for file in (main, response):
        if file.read_bytes() != (pristine/file.name).read_bytes():
            raise ValueError("Source differs from the pristine CI backup")
    program = main.read_text()
    program = apply_once(program, "    LOGICAL :: fixed_matrix, use_front", """    LOGICAL :: fixed_matrix, use_front
    CHARACTER(20) :: trace_choice
    INTEGER :: trace_unit, trace_rank, trace_vec
    INTEGER(8) :: trace_n""")
    program = apply_once(program, "    DO step=1,Steps", """    CALL GET_ENVIRONMENT_VARIABLE('BESLE_TEST_VARIANT',trace_choice)
    IF (trace_choice=='refactor') fixed_matrix=.FALSE.
    IF (me==0) THEN
        OPEN(NEWUNIT=trace_vec,FILE='vectors.bin',ACCESS='stream',FORM='unformatted',STATUS='replace')
    END IF
    DO step=1,Steps""")
    program = apply_once(program, "            CALL b_update(ts7,step)", """            CALL b_update(ts7,step)
            IF (step==1 .AND. trace_choice=='baseline') THEN
                OPEN(NEWUNIT=trace_unit,FILE='matrix.bin',ACCESS='stream',FORM='unformatted',STATUS='replace')
                WRITE(trace_unit) INT(N_total,8), nzA, INT(nt-1,8), scounts_A(1:nt-1)
                DO trace_rank=1,nt-1
                    trace_n=scounts_A(trace_rank)
                    WRITE(trace_unit) S_E(trace_rank)%row_A(1:trace_n),S_E(trace_rank)%col_A(1:trace_n), &
                                      S_E(trace_rank)%At(1:trace_n)
                END DO
                CLOSE(trace_unit)
            END IF
            WRITE(trace_vec) b(:,1)""")
    program = apply_once(program, "            CALL Displacement_traction(ts9,step)", """            WRITE(trace_vec) x_BEM(:,1)
            CALL Displacement_traction(ts9,step)
            WRITE(trace_vec) Displacement(:,2:4), Traction(:,2:4)""")
    program = apply_once(program, "            CALL Strain_Stress(ts10,step)", """            CALL Strain_Stress(ts10,step)
            WRITE(trace_vec) Stress, Strain
            FLUSH(trace_vec)
            IF (step==Steps) CLOSE(trace_vec)""")
    response_text = apply_once(response.read_text(),
        "    use_balanced = recovery_mode=='balanced' .AND. Transient==1 .AND. Failure==0",
        "    use_balanced = recovery_mode=='balanced' .AND. Failure==0")
    main.write_text(program)
    response.write_text(response_text)


def run(case):
    from phase4 import ENV, exe, mpi, monitor, out, inventory, write, ROOT
    from regression import inputs, BIG, RAMP
    from runtime_inventory import identity
    if case not in (BIG, RAMP):
        raise ValueError(case)
    n, steps = (17280, 1) if case == BIG else (3456, 50)
    out.mkdir(parents=True)
    write(out/"host.json", inventory(exe, os.name=="nt"))
    shutil.copyfile("build/compile_commands.json", out/"build.json")
    variants = ["baseline", "balanced", "refactor"] if case == RAMP else ["baseline", "balanced", "auto"]
    report = {}
    for variant in variants:
        # Keep the A/B comparisons independent from installed-package tests.
        folder = out/variant
        for name in ("Results", "OOC", "Mesh/Box", "Material/Data/Isotropic"):
            (folder/name).mkdir(parents=True)
        for num in (7,9):
            f = f"Material/Data/Isotropic/Material_{num}.dat"
            shutil.copyfile(ROOT/"BESLE_ROOT"/f,folder/f)
        # inputs() creates a sibling ramp_source. Use a fresh private parent
        # for each run, then keep the assembled mesh and group data.
        if case==RAMP:
            source = out/"ramp_source"
            if source.exists():
                source.rename(out/("source-"+variant))
        inputs(folder,case,8)
        env=ENV.copy()
        env.pop("BESLE_LOCAL_SHARED_CPU",None)
        env["BESLE_TEST_VARIANT"]=variant
        env["BESLE_STRESS_RECOVERY"]="balanced" if variant=="balanced" else "legacy"
        if variant=="auto":
            env.pop("OPENBLAS_CORETYPE",None)
        else:
            env["OPENBLAS_CORETYPE"]="Sandybridge"
        print("Starting",case,variant,flush=True)
        info=monitor([mpi,"-n","8",exe],folder,env,folder,exe,1500 if variant=="refactor" else 600)
        text=(folder/"BESLE.log").read_text(errors="replace")
        kernels=sorted(set(re.findall(r"\bCore:\s*([A-Za-z0-9_-]+)",text)))
        init=text.count("Initialize an instance of the package")
        reuse=text.count("Reuse static LU factors")
        need=steps if variant=="refactor" else 1
        result=folder/"vectors.bin"
        files=list((folder/"Results").glob("*.vtk"))
        report[variant]=dict(kernels=kernels,initializations=init,reuse=reuse,seconds=info["seconds"],
                             exit=info["exit"],vtk=len(files),rank_modules=len(info["rank_modules"]))
        write(out/"report.json",report)
        if (info["exit"] or "timeout" in info or len(kernels)!=1 or
                (variant!="auto" and kernels!=["Sandybridge"]) or
                "TOTAL PROCESSING TIME" not in text or "MUMPS ERROR" in text or
                "Active MPI processes: 8" not in text or len(files)!=steps or
                ("Stress recovery: balanced DGESV" in text)!=(variant=="balanced") or
                init!=need or reuse!=steps-need or result.stat().st_size!=n*8*8*steps):
            raise ValueError(f"Incomplete {case} {variant} data")
        report[variant].update(vectors=identity(result),config=identity(folder/"BESLE.nml"))
        if variant=="baseline":
            matrix=folder/"matrix.bin"
            report[variant]["matrix"]=identity(matrix)
            Path("validation/matrix").mkdir(exist_ok=True)
            matrix.rename("validation/matrix/matrix.bin")
        write(out/"report.json",report)
    if len({v["config"]["sha256"] for v in report.values()})!=1:
        raise ValueError("Inputs changed between variants")


def compare(case):
    import numpy as np
    import hashlib
    def open_data(system):
        raw=Path("evidence")/system/"matrix.bin"
        with raw.open("rb") as f:
            digest=hashlib.file_digest(f,"sha256").hexdigest()
        buf=np.memmap(raw,mode="r",dtype="<i8")
        n,nz,workers=map(int,buf[:3])
        sizes=list(map(int,buf[3:3+workers]))
        if workers!=7 or sum(sizes)!=nz or len(buf)!=3+workers+nz*2 or n!=(3456 if case=="groups_50" else 17280):
            raise ValueError("Unexpected sparse layout")
        blocks=[]
        pos=3+workers
        for size in sizes:
            rc=buf[pos:pos+size].view("<i4")
            values=buf[pos+size:pos+2*size].view("<f8")
            blocks.append((rc[:size],rc[size:],values))
            pos+=size*2
        return {"n":n,"nnz":nz,"counts":sizes,"sha256":digest},blocks
    x,first=open_data("linux")
    y,second=open_data("windows")
    report={"case":case,"linux":x,"windows":y,"same_layout":x["counts"]==y["counts"],"blocks":[]}
    if report["same_layout"]:
        for (i,j,a),(r,c,b) in zip(first,second):
            if not np.isfinite(a).all() or not np.isfinite(b).all():
                raise ValueError("Nonfinite matrix entry")
            same=(i==r)&(j==c)
            d=np.abs(b-a)
            d[~same]=0
            k=int(d.argmax()) if len(d) else 0
            data=dict(entries=len(d),mismatched_indices=int((~same).sum()),
                      changed=int((d>0).sum()),sum_sq=float(d@d),reference_sq=float(a@a))
            if len(d):
                data.update(max_abs=float(d[k]),row=int(i[k]),column=int(j[k]),
                            left=float(a[k]),right=float(b[k]))
            report["blocks"].append(data)
    Path("matrix-summary.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")
    print(report)


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare()
    elif sys.argv[1]=="compare":
        compare(sys.argv[2])
    elif sys.argv[1]=="run":
        run(sys.argv[2])
