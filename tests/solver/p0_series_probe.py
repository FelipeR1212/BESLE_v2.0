"""On temporary builds only, keep the local systems of the five P0 migration steps."""
from pathlib import Path
import os
import shutil
import subprocess
import sys

from p0_inverse_probe import F90, FILES

HISTORY = "f338c966fc9357b2915934f80e24dcbf901d646a"
STEPS = (1, 13, 78, 79, 172)
WIDTH = {"history": 540, "standard": 315}


def instrument(source, mode):
    def change(anchor, text):
        nonlocal source
        if source.count(anchor) != 1:
            raise ValueError(anchor)
        source = source.replace(anchor, text)

    decl = "    REAL(8) :: trac(3), sigma_el(3,6)"
    change(decl, decl + """
    REAL(8) :: aa_trace(15,15), bb_trace(15,3), xx_trace(15,3)
    INTEGER, SAVE :: cursor_trace=0, unit_trace""")
    if mode == "history":
        call = "    CALL DGETRF(M, N1, Mat, LDA, IPIV, INFO)"
        change(call, "    aa_trace=Mat\n"+call)
        product = "        x_el_aux = MATMUL(Mat,vec)"
        change(product, product + """
        bb_trace(:,i)=vec(:,1)
        xx_trace(:,i)=x_el_aux(:,1)""")
        payload = "aa_trace, Mat, bb_trace, xx_trace"
        end = "END SUBROUTINE gradient_u"
    elif mode == "standard":
        call = "        CALL recover_balanced(Mat,node_rhs,el)"
        change(call, "        aa_trace=Mat\n        bb_trace=node_rhs\n"+call)
        payload = "aa_trace, bb_trace, node_rhs"
        end = "        sigma_el = TRANSPOSE(node_rhs(1:6,:))"
    else:
        raise ValueError(mode)
    change(end, """    IF (cursor_trace==0) THEN
        OPEN(NEWUNIT=unit_trace,file="series.bin",form="unformatted",access="stream",status="new",action="write")
    END IF
    IF (el/=MOD(cursor_trace,480)+1 .OR. nnos_el/=3) ERROR STOP "Trace order"
    SELECT CASE(1+cursor_trace/480)
    CASE (""" + ",".join(map(str, STEPS)) + """)
        IF (el==1) WRITE(unit_trace) N_Geo_nodes2
        WRITE(unit_trace) """ + payload + """
        IF (el==480) FLUSH(unit_trace)
    END SELECT
    cursor_trace=cursor_trace+1
    IF (cursor_trace==96000) CLOSE(unit_trace)
""" + end)
    return source


def trial():
    from phase4 import ENV, ROOT, WIN, exe, out, inventory, launch, write
    from runtime_inventory import identity

    out.mkdir(parents=True)
    host = inventory(exe, WIN)
    host["history_commit"] = subprocess.check_output(
        ["git", "-C", "source-history", "rev-parse", "HEAD"], text=True).strip()
    if host["history_commit"] != HISTORY:
        raise ValueError("Historical revision")
    report = {}
    for mode, folder, build in (("history", ROOT/"source-history", ROOT/"build-history"),
                                ("standard", ROOT, ROOT/"build")):
        pristine = build/"bin"/exe.name
        stage = ROOT/"trial"/mode
        if (folder/F90).read_bytes() != (stage/"pristine").read_bytes() or (
                identity(pristine)["sha256"] != identity(stage/("release"+exe.suffix))["sha256"]):
            raise ValueError("Restore pristine builds before launching")
        for name in FILES:
            if (folder/"BESLE_ROOT"/name).read_bytes() != (ROOT/"BESLE_ROOT"/name).read_bytes():
                raise ValueError(name)
        host[mode] = dict(binary=identity(pristine), trace=identity(stage/exe.name), source=identity(folder/F90))
        write(out/"host.json", host)
        shutil.copyfile(build/"compile_commands.json", out/(mode+"-build.json"))
        for key in ("BESLE_STRESS_RECOVERY", "BESLE_DRM_MASS"):
            ENV.pop(key, None)
        if mode == "history":
            ENV.update(BESLE_STRESS_RECOVERY="legacy", BESLE_DRM_MASS="inverse")
        for suffix, program in (("", pristine), ("-trace", stage/exe.name)):
            label = mode+suffix
            item = launch(label, program, 2, None, "", 490, True)
            path = out/label/"series.bin"
            if not item["completed"] or item["rank_traces"] != 2 or path.exists() != bool(suffix):
                raise ValueError(label)
            if suffix:
                if path.stat().st_size != len(STEPS)*8*(9+WIDTH[mode]*480):
                    raise ValueError("Incomplete series trace")
                item["trace"] = identity(path)
            report[label] = item
            write(out/"report.json", report)


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"] and os.getenv("GITHUB_ACTIONS") == "true":
        for mode, folder in (("history", Path("source-history")), ("standard", Path("."))):
            f = folder/F90
            if f.read_bytes() != Path("trial",mode,"pristine").read_bytes():
                raise ValueError("Back up sources before tracing")
            f.write_text(instrument(f.read_text(), mode))
    elif sys.argv[1:] == ["run"]:
        trial()
    else:
        raise SystemExit("Disposable build required")
