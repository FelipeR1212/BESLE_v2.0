"""A/B/C experiment, only in a disposable CI checkout, never an installer.

Compare the original MATMUL, a fixed accumulation order and DGEMM on identical
inputs in one executable. Capture pre-product and post-product array digests.
"""
import hashlib
import os
from pathlib import Path
import re
import shutil
import sys

from field_trace import apply_once


def prepare():
    from drm_trial import prepare as trace_mass
    trace_mass()
    root = Path("BESLE_ROOT/src")
    hg = root / "Comp_H_G.f90"
    src = hg.read_text()
    for prefix, a, b, c, x, y, z in [
            ("G", "G_reg", "That_reg", "GT_reg", "G", "T", "P"),
            ("H", "H_reg", "Uhat_reg", "HU_reg", "H", "U", "Q")]:
        call = f"            CALL Matmul_parallel2(nt,me,{a},{b},{c},.TRUE.)"
        src = apply_once(src, call, f"""            IF (me==0) THEN
                CALL trial_capture({a},'{x}',i)
                CALL trial_capture({b},'{y}',i)
            END IF
{call}
            IF (me==0) CALL trial_capture({c},'{z}',i)""")
    hg.write_text(src)
    gf = root / "Global_functions.f90"
    before, body = gf.read_text().split("SUBROUTINE Matmul_parallel2(", 1)
    decl = "    REAL(8) :: factor1, factor3, nelem_real"
    body = body.replace(decl, decl + """
    CHARACTER(16) :: trial_mode
    INTEGER :: ii_tr, jj_tr, kk_tr, lda_tr, ldb_tr, nc_tr""", 1)
    start = body.index("            IF (ordered_product) THEN")
    stop = body.index("            END IF\n", start) + len("            END IF")
    line = body[start:stop]
    if "sub_mat_C = MATMUL(mat_A,sub_mat_B)" not in line:
        raise ValueError("Unexpected product code")
    body = apply_once(body, line, """            CALL GET_ENVIRONMENT_VARIABLE('BESLE_PRODUCT_TRIAL',trial_mode)
            lda_tr = SIZE(mat_A,1)
            ldb_tr = SIZE(mat_A,2)
            nc_tr = SIZE(sub_mat_B,2)
            SELECT CASE(TRIM(trial_mode))
            CASE('ordered')
                sub_mat_C = 0.0d0
                DO jj_tr=1,nc_tr
                    DO kk_tr=1,ldb_tr
                        DO ii_tr=1,lda_tr
                            sub_mat_C(ii_tr,jj_tr) = sub_mat_C(ii_tr,jj_tr) + &
                                mat_A(ii_tr,kk_tr)*sub_mat_B(kk_tr,jj_tr)
                        END DO
                    END DO
                END DO
            CASE('dgemm')
                CALL DGEMM('N','N',lda_tr,nc_tr,ldb_tr,1.d0,mat_A,lda_tr,sub_mat_B,ldb_tr,0.d0,sub_mat_C,lda_tr)
            CASE('intrinsic')
                sub_mat_C = MATMUL(mat_A,sub_mat_B)
            CASE DEFAULT
                ERROR STOP 'Unknown product test'
            END SELECT""")
    gf.write_text(before + "SUBROUTINE Matmul_parallel2(" + body)


def run():
    from phase4 import ENV, mpi, exe, monitor, inventory, write, ROOT, out
    from regression import BIG, inputs, metrics
    from runtime_inventory import identity
    out.mkdir(parents=True)
    write(out / "host.json", inventory(exe, os.name == "nt"))
    shutil.copyfile("build/compile_commands.json", out / "build.json")
    reports = {}
    env = ENV.copy()
    env.pop("BESLE_LOCAL_SHARED_CPU", None)
    env.update(BESLE_STRESS_RECOVERY="balanced", OPENBLAS_CORETYPE="Sandybridge", BESLE_DRM_MASS="solve")
    for mode in ("intrinsic", "ordered", "dgemm"):
        print("Regional products", mode, flush=True)
        d = out / mode
        for name in ("Mesh/Box", "Material/Data/Isotropic", "Results", "OOC"):
            (d / name).mkdir(parents=True)
        mat = "Material/Data/Isotropic/Material_9.dat"
        shutil.copyfile(ROOT / "BESLE_ROOT" / mat, d / mat)
        inputs(d, BIG, 4)
        env["BESLE_PRODUCT_TRIAL"] = mode
        info = monitor([mpi, "-n", "4", exe], d, env, d, exe, 430)
        log = (d / "BESLE.log").read_text(errors="replace")
        if (info["exit"] or "timeout" in info or len(info["rank_modules"]) != 4 or
                set(re.findall(r"\bCore:\s*([A-Za-z0-9_-]+)", log)) != {"Sandybridge"} or
                log.count("DRM mass transpose solve, n=1728") != 10 or
                "Stress recovery: balanced DGESV" not in log):
            raise ValueError("Incomplete run or inconsistent settings")
        row = reports[mode] = dict(seconds=info["seconds"], metrics=metrics(BIG,d,4,False), matrices={},
                                   inputs={s:identity(d/s)["sha256"] for s in ("BESLE.nml", mat, "Mesh/Box/Bar.dat")})
        for region in range(1, 11):
            for tag in "FGTHUPQRM":
                key = f"{tag}{region:02d}"
                path = d / ("trial-" + key + ".raw")
                raw = path.read_bytes()
                if len(raw) != 1728*1728*8:
                    raise ValueError(key)
                row["matrices"][key] = hashlib.sha256(raw).hexdigest()
                if region in (1, 9):
                    # Eight entire columns per matrix, also for local cross checks.
                    step = 1728*8
                    (d / (key + ".bin")).write_bytes(b"".join(raw[x*step:(x+1)*step] for x in range(0,1728,216)))
                path.unlink()
        if row["inputs"] != reports["intrinsic"]["inputs"]:
            raise ValueError("Input changed")
        for key, value in row["matrices"].items():
            if key[0] in "FGTHU" and reports["intrinsic"]["matrices"][key] != value:
                raise ValueError("Unexpected upstream change " + key)
        write(out / "report.json", reports)


if __name__ == "__main__":
    {"prepare":prepare,"run":run}[sys.argv[1]]()
