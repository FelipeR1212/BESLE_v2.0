"""Offline P2 control for the published rc1 and the installed a2e9bb2 build.

Use the complete p2-published archive and the two a2e9bb2 solver archives.
Any historical -13 is an explicit failure with no comparison, even when
the rest of the measurements and both uninstall checks are available.
Keep the two rc1 source rebuilds distinct from the published Windows binary.
The control density and dt reproduce run-config.sh, not a claim about the
unknown original installation or how the author's result was sampled.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from candidate_matrix import decode
from installed_p0 import ENGINE, LAUNCHER, RANKS, SETUP
from p2_face import area_check, measure_face
from profile_matrix import record

FIX = Path(__file__).resolve().parent / "config"
OLD_SETUP = "a6623dea9f543cd10ec8342e24b40e0e0fe5bba829d86601a1481d870b84f7cf"
OLD_ENGINE = "a960a1b7d3021c1f6bd8897bfd91cd7bc6492484ba79afc9235e8683bedf4525"
VERSIONS = {"new": ENGINE, "old": OLD_ENGINE}
REBUILDS = {"solver-windows":"be55e2529b62dc81b5a64900c3a7712dea4529ccd950234e64fd972c720f5b3d",
            "solver-linux":"b1875b8fa7b92b3a7e9db675991ae6571fbb1bdb6a6d9fe7316be927ad1b773a"}
GRID = (("old","control"), ("new","control"), ("new","P2A"), ("new","P2B"))
CONFIG = "transient = 1, time_steps = 1, dt = 1.d-6, density = 1.d-12"
NAME = "Results.vtk"


def installation(z):
    report = record(z, "report.json")
    exigir(report["coexistence_passed"] and report["events"][0]["installers"] == {"new":SETUP, "old":OLD_SETUP}
           and report["events"][-1]["event"] == "finished", "installation check")
    both, = [e["payload"] for e in report["events"] if e["event"] == "both installed"]
    hosts = {k:record(z, k+"-host.json") for k in VERSIONS}
    for key, exe in VERSIONS.items():
        exigir(both[key]["BESLE.exe"] == hosts[key]["binary"]["sha256"] == exe and
               both[key]["run-besle.ps1"] == hosts[key]["launcher"]["sha256"], "payload identity")
        exigir(record(z, "before-"+key+".json") == record(z, "after-"+key+".json"),
               "uninstall changed a project")
    exigir(both["new"]["run-besle.ps1"] == LAUNCHER and
           all(hosts["new"][k] == hosts["old"][k] for k in ("system","cpu","msmpi","msmpi_version","mpi")),
           "hosts differ")
    return dict(run=report["run"], commit=report["build"], installation=report["events"][0]["installers"],
                binaries=VERSIONS, cpu=hosts["new"]["cpu"], msmpi=hosts["new"]["msmpi_version"],
                system=hosts["new"]["system"], install=report["install"], uninstall=report["uninstall"],
                job_passed=report["passed"], failed_runs=report["p2_failures"])


def past_failure(item, text, files):
    """This control has no VTK. Do not let the legacy COMPLETED marker imply success."""
    hit = re.search(r"INFOG\(1\)\s*=\s*-13\b", text)
    exigir(item["exit"] != 0 and item["infog1"] == ["-13"] and not item["vtk"] and not files
           and hit and "TOTAL PROCESSING TIME" not in text, "unexpected rc1 failure")
    return dict(exit=item["exit"], infog1=-13, vtk=0,
                completed_marker_after_error="COMPLETED!" in text[hit.end():])


def inputs(z, base, case, n, flat):
    config = (FIX / ("P2A.nml" if case == "P2A" else "P2B.nml")).read_text()
    if case == "control":
        config = config.replace("transient = 0", CONFIG)
    config = config.replace("mpi_processes = 2", f"mpi_processes = {n}")
    exigir(normalizar(z.read(base+"BESLE.nml")).decode() == config, "configuration changed")
    for rel in ("Mesh/Custom/Model.dat","Material/Data/Isotropic/Iso_nu03.dat"):
        name = Path(rel).name
        exigir(normalizar(z.read(base+(name if flat else rel))) == normalizar((FIX/name).read_bytes()),
               (base, name, "changed P2 input"))


def face(raw):
    fields = vtk(raw, 576, NAME)
    x, u = fields["POINTS"], fields["Disp"]
    result = measure_face(raw.decode("ascii").split(), x.tolist(), u.tolist())
    mask = abs(x[:,0]-u[:,0]-0.01) < 1.e-10
    values = u[mask,0]
    peak = values == values.max()
    coords = np.round((x-u)[mask][peak], decimals=12)
    exigir(len(values) == result["samples"] == 144 and
           abs(values.mean() - result["sampled_mean_m"]) < 1.e-18, "invalid P2 section")
    return fields, result, dict(points_at_peak=int(peak.sum()), vertices_at_peak=len(np.unique(coords,axis=0)))


def analyse(z, base, case, n, label, rows, *, summary=None):
    via_cmd = summary is not None
    inputs(z, base, case, n, via_cmd)
    raw = z.read(base+"Results/"+NAME)
    log = z.read(base+"BESLE.log")
    text = decode(log)
    exigir(re.findall(r"Active MPI processes:\s*(\d+)", text) == [str(n)]
           and re.findall(r"STEP :\s*(\d+)", text) == ["1"] and "TOTAL PROCESSING TIME" in text
           and "BESLE ABORTED" not in text and "MUMPS ERROR" not in text, "log")
    fields, measured, peak = face(raw)
    if via_cmd:
        exigir(summary["exit"] == 0 and summary["result"]["sha256"] == huella(raw) and
               z.read(base+"BESLE.nml") == z.read(base+"BESLE-used.nml") and
               summary["nml"]["sha256"] == huella(z.read(base+"BESLE.nml")) and
               summary["face"]["sampled_mean_m"] == measured["sampled_mean_m"], "saved metrics")
    cores = re.findall(r"\bCore:\s*([\w-]+)", text)
    exigir((not cores and label == "published-CMD") or (len(cores) == n and len(set(cores)) == 1),
           "unexpected kernel log")
    a = area_check(measured)
    rows.append(dict(series=label, case=case, ranks=n, archive=Path(z.filename).name, path=base,
                     nml_sha256=huella(z.read(base+"BESLE.nml")), log_sha256=huella(log),
                     vtk_sha256=huella(raw), observed_kernel=cores[0] if cores else "not logged",
                     samples=measured["samples"], sample_mean_m=measured["sampled_mean_m"],
                     guide_error=abs(measured["sampled_mean_m"]/4.926e-6-1),
                     guide_mean_pass=measured["guide_sampled_mean_pass"], peak_m=measured["max_m"],
                     **peak, clamp_max_m=measured["fixed_max_abs_m"], area_mean_m=measured["area_mean_m"],
                     area_H8_relative_error=a["relative_error"], area_and_clamp=a["status"]))
    return fields


def compare(a, b, left, right, n, zones):
    result = comparar(a,b)
    u, v = a["Disp"], b["Disp"]
    xyz = a["POINTS"]-u
    exigir(np.allclose(xyz, b["POINTS"]-v, atol=1.e-15, rtol=0), "initial vertices differ")
    bad = np.abs(v-u) > 1.e-9 + 1.e-6*np.abs(u)
    clamp = abs(xyz[:,0]) < 1.e-10
    loaded = abs(xyz[:,0]-0.01) < 1.e-10
    exigir(int(clamp.sum()) == int(loaded.sum()) == 144, "face size")
    for field in ("POINTS", "Disp", "Sigma_ij", "sigma_VM", "Epsilon_ij"):
        x, y = a[field], b[field]
        delta = abs(x-y)
        excluded = delta > 1.e-9 + 1.e-6*abs(x)
        exigir(int(excluded.sum()) == sum(result["campos"][field]["excesos"]), "field mismatch")
        for zone, mask in (("clamped",clamp), ("between",~(clamp | loaded)), ("loaded",loaded)):
            for j in range(x.shape[1]):
                zones.append(dict(ranks=n, reference=left, candidate=right, field=field,
                                  component=j+1, zone=zone, samples=int(mask.sum()),
                                  violations=int(excluded[mask,j].sum()), max_abs=float(delta[mask,j].max())))
    return dict(ranks=n, reference=left, candidate=right, passed=result["pasa"], l2=result["L2"],
                violations=result["excesos"], disp_at_clamp=int(bad[clamp].sum()),
                disp_off_clamp=int(bad[~clamp].sum()),
                **{k:sum(x["excesos"]) for k,x in result["campos"].items()})


def run(data, out):
    exigir(not out.exists(), "supply a new output directory")
    rows, pairs, failures, zones = [], [], {}, []
    with ExitStack() as stack:
        hashes = {}
        def load(name):
            path, = data.glob("*-"+name+".zip")
            hashes[path.name] = fichero(path)
            if name in REBUILDS:
                exigir(hashes[path.name] == REBUILDS[name], "unknown rc1 rebuild")
            z = stack.enter_context(ZipFile(path))
            exigir(len(z.namelist()) == len(set(z.namelist())), "duplicate paths")
            return z

        z = load("p2-published")
        meta = installation(z)
        results = record(z, "faces.json")
        exigir(set(results) == {f"p2-{os}-{c}-{n}" for os,c in GRID for n in RANKS}, "control coverage")
        for n in RANKS:
            values = {}
            for version, case in GRID:
                label = f"p2-{version}-{case}-{n}"
                base = label+"/"
                item = results[label]
                exigir(item["executable"]["sha256"] == VERSIONS[version], "unexpected engine")
                if item.get("status") == "failed":
                    exigir(version == "old" and n == 8, ("unexpected P2 failure", label))
                    inputs(z, base, case, n, True)
                    log = z.read(base+"BESLE.log")
                    files = [k for k in z.namelist() if k.startswith(base) and k.endswith(".vtk")]
                    failures[label] = dict(log_sha256=huella(log), **past_failure(item, decode(log), files))
                    continue
                key = "published-CMD" if version == "old" else "candidate-"+case
                values[key] = analyse(z, base, case, n, key, rows, summary=item)
                if version == "old":
                    sub = base+"direct/"
                    exigir(huella(z.read(sub+"Results/"+NAME)) == item["direct"]["sha256"], "direct result")
                    values["published-MPI"] = analyse(z, sub, case, n, "published-MPI", rows)
            tests = [("candidate-control","candidate-P2A"), ("candidate-control","candidate-P2B"),
                     ("candidate-P2A","candidate-P2B")]
            if "published-CMD" in values:
                tests.extend([("published-CMD","published-MPI"), ("published-CMD","candidate-control")])
            if n == 2:
                for os in ("windows","linux"):
                    archive = load("solver-"+os)
                    key = "rc1-rebuild-"+os
                    values[key] = analyse(archive, "P2control/", "control", n, key, rows)
                    tests.append(("published-CMD",key))
            pairs.extend(compare(values[a],values[b],a,b,n,zones) for a,b in tests)
    exigir(sorted(failures) == sorted(meta["failed_runs"]) and meta["job_passed"] == (not failures),
           "job conclusion disagrees with measurements")
    salida(out/"identity.json", dict(**meta, archives=hashes, control=CONFIG, failures=failures,
           scope="Published rc1 and separate rebuilds. Original author run and mask unavailable."))
    tabla(out/"faces.csv", rows)
    tabla(out/"delta.csv", pairs)
    tabla(out/"components.csv", zones)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.data, args.out)
