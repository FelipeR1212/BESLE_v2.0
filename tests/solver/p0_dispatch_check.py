"""Offline two-rank P0 experiment. See the solver README for the ZIP layouts.

Keep the archived comparison separate from repeatability on one host,
agreement across hosts and source parity under a matched numerical profile.
No numerical decisions in acceptance.py depend on this script.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
import math
import re

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, salida, tabla, vtk
from candidate_matrix import HISTORY, PKG, decode
from check_reference_fields import p0_stiffness
from normal_series import P0_INPUT, pair, save
from p0_crosscheck import FACTORS, HISTORY as HISTORICAL_SOURCE, controls
from p0_dispatch import BUILDS, INPUTS, kernels, validate
from p0_precision import geometry
from profile_matrix import record
from reference_intervals import location_gaps

STEPS = 200
NAMES = tuple(f"Results_{i}.vtk" for i in range(1, STEPS+1))
PATH = PKG+"runtime-edit/"
COMPONENTS = ("11", "22", "33", "23", "13", "12")
THREADS = ("GOTO_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")
# Compare algorithms in the same build, then arithmetic and matched source pairs.
SINGLE = (
    ("current-strict", "balanced-inverse", "stress at inverse mass"),
    ("legacy-ordered", "standard", "stress at ordered mass"),
    ("current-strict", "legacy-ordered", "mass at legacy stress"),
    ("balanced-inverse", "standard", "mass at balanced stress"),
    ("balanced-transpose", "standard", "transpose vs ordered mass"),
    ("current-fast", "current-strict", "arithmetic"),
    ("past-fast", "current-fast", "source fast"),
    ("past-strict", "current-strict", "source strict"),
)


def sequence(z, prefix, hashes=None):
    paths = [n[len(prefix):] for n in z.namelist() if n.startswith(prefix) and n.endswith(".vtk")]
    exigir(len(paths) == STEPS and set(paths) == set(NAMES), prefix)
    if hashes is not None:
        exigir(len(hashes) == STEPS and hashes.keys() == set(NAMES), "VTK checksums")
    return z, prefix, hashes


def log_check(log, name):
    exigir("TOTAL PROCESSING TIME" in log and "MUMPS ERROR" not in log and
           "BESLE ABORTED" not in log and re.findall(r"Active MPI processes:\s*(\d+)", log) == ["2"] and
           list(map(int, re.findall(r"STEP :\s*(\d+)", log))) == list(range(1, STEPS+1)), name)


def package(z, historical):
    name = Path(z.filename).name
    if historical:
        exigir(fichero(Path(z.filename)) == HISTORY, "Wrong f338c96 archive")
    details = decode(z.read("dist/environment-windows-installer.txt"))
    commit, = re.findall("Git commit: ([0-9a-f]{40})", details)
    stage = "packaging/windows/stage/"
    hashes = {key.lower(): value for value, key in re.findall(
        r"([a-f0-9]{64}) [*][.]/([^/\r\n]+)", decode(z.read(stage+"BUNDLED-FILES.sha256")))}
    packages = [l for l in decode(z.read(stage+"BUILD-PACKAGES.txt")).splitlines()
                if re.match(r"mingw-w64-ucrt-x86_64-(gcc-fortran|mumps|openblas|scalapack) ", l)]
    log = decode(z.read(PATH+"BESLE.log"))
    log_check(log, name)
    nml = z.read(PATH+"BESLE-used.nml")
    exigir(nml == z.read(PATH+"BESLE.nml") and huella(normalizar(nml)) == P0_INPUT, name+" input")
    prefix = PATH+"modified-results/"
    profile = None
    if historical:
        exigir(commit == HISTORICAL_SOURCE, name)
    else:
        profile = record(z, prefix+"numerical-profile.json")
        exigir(profile["mpi_processes"] == 2 and profile["profile"] == "Standard" and
               profile["drm_ordered_solves"] == profile["drm_mass_solves"] == 10 and
               profile["stress_recovery"] == "balanced" and
               profile["executable_sha256"].lower() == hashes["besle.exe"] and
               profile["openblas_sha256"].lower() == hashes["libopenblas.dll"] and
               re.findall(r"\bCore:\s*([\w-]+)", log) == 2*profile["observed_kernels"] and
               len(profile["observed_kernels"]) == 1, name+" launcher")
    origin = dict(commit=commit, zip_sha256=fichero(Path(z.filename)), profile=profile,
                  packages=packages, modules={k:v for k,v in hashes.items() if k.endswith((".exe",".dll"))})
    return origin, sequence(z, prefix), nml


def trials(z, tag, cfg, commit, sources, native_only=False):
    metadata = controls(z, normalizar(cfg), commit, {})
    native = metadata["kernel"]
    data = record(z, "report.json")
    runs = {}

    def register(root, name, result, requested):
        key = tag+"/"+name
        trace = record(z, root+"runtime.json")
        log = decode(z.read(root+"BESLE.log"))
        log_check(log, key)
        expect = requested or native
        exigir(result["completed"] and result["exit"] == 0 and result["kernels"] == [expect] and
               result["rank_traces"] == result["ranks"] == 2 and len(result["vtk"]) == STEPS and
               re.findall(r"\bCore:\s*([\w-]+)", log) == [expect]*2 and
               all(trace["settings"][k] == "1" for k in THREADS), key)
        sums = {v["name"]: v["sha256"] for v in result["vtk"]}
        sources[key] = sequence(z, root+"Results/", sums)
        runs[name] = dict(binary=trace["binary"]["sha256"], seconds=result["seconds"],
                          requested=requested, observed=expect, ranks=2)

    for label, result in data.items():
        register(label+"/", label, result, None)
    if not native_only:
        fixed = record(z, "dispatch/report.json")
        modes = kernels(native)
        if commit == "e9359661b3b7e724a4b1da412c78470542a808f6" and native not in ("SkylakeX", "Cooperlake"):
            # This first run deliberately omitted fixed profiles on narrower hosts.
            modes = ()
        expected = {kernel+"/"+label for kernel in modes for label in BUILDS}
        exigir(fixed["native"] == native and fixed["requested"] == list(modes) and
               fixed["runs"].keys() == expected, tag+" fixed core coverage")
        for key, result in fixed["runs"].items():
            req, label = key.split("/")
            root = "dispatch/"+key+"/"
            for item in INPUTS:
                exigir(z.read(root+item) == z.read(label+"/"+item), key+" "+item)
            log = decode(z.read(root+"BESLE.log"))
            validate(record(z, label+"/runtime.json"), record(z, root+"runtime.json"), req, log)
            if label != "past-fast":
                standard = label == "standard"
                method = "balanced DGESV" if standard else "legacy inverse"
                exigir("Stress recovery: "+method in log and
                       log.count("DRM mass ordered solve, n=432 region=") == (10 if standard else 0)
                       and log.count("DRM mass ") == (10 if standard else 0), key+" methods")
            register(root, key, result, req)
    metadata["runs"] = runs
    return metadata


def plan(keys):
    pairs = []
    for host in ("a", "b"):
        root = host+"/"
        for x, y, kind in SINGLE:
            pairs.append((kind, root+x, root+y))
        for x in FACTORS:
            pairs.append(("archived", "archive", root+x))
        pairs.append(("installed", "installed", root+"standard"))
        modes = sorted(k[len(root):].split("/")[0] for k in keys
                       if k.startswith(root) and k.endswith("/standard") and k.count("/") == 2)
        for mode in modes:
            path = root+mode+"/"
            pairs.append(("source fast", path+"past-fast", path+"current-fast"))
            pairs.append(("installed", "installed", path+"standard"))
            for x in BUILDS:
                pairs.append(("dispatch", root+x, path+x))
                pairs.append(("archived", "archive", path+x))
        for first, second in combinations(modes, 2):
            for x in BUILDS:
                pairs.append(("fixed vs fixed", root+first+"/"+x, root+second+"/"+x))
    for x in sorted(k[2:] for k in keys if k.startswith("a/") and "b/"+k[2:] in keys):
        pairs.append(("between hosts", "a/"+x, "b/"+x))
    pairs.append(("gate", "archive", "installed"))
    if "previous" in keys:
        pairs.append(("version", "previous", "installed"))
    exigir(len({(x,y) for _,x,y in pairs}) == len(pairs) and all(a in keys and b in keys for _,a,b in pairs),
           "Unmatched or repeated comparison")
    return pairs


def decompose(a, b, factor):
    """Use the reference stress scale for every diagnostic term.

    Material_9 has zero Poisson ratio. In MPa, tensor shear and normal
    stresses share the same coefficient. Keep each run's own strain.
    """
    x, y = a["Sigma_ij"], b["Sigma_ij"]
    ex, ey = a["Epsilon_ij"], b["Epsilon_ij"]
    limit = TOLERANCE["atol"] + TOLERANCE["rtol"]*abs(x)
    physical = factor*(ey-ex)
    residual = (y-factor*ey)-(x-factor*ex)
    direct = abs(y-x) > limit
    strain = abs(physical) > limit
    change = abs(residual) > limit
    return dict(strain_term=int(np.count_nonzero(strain)), residual_term=int(np.count_nonzero(change)),
                strain_only=int(np.count_nonzero(direct & strain & ~change)),
                residual_only=int(np.count_nonzero(direct & ~strain & change)),
                both=int(np.count_nonzero(direct & strain & change)),
                neither=int(np.count_nonzero(direct & ~strain & ~change)))


def vertex_rows(a, b, ids, xyz):
    """One location per region vertex and tensor component. Preserve raw multiplicity."""
    groups = {}
    for r in location_gaps(a, b):
        i, j = r["row"]-1, r["component"]-1
        key = (int(ids[i]), r["field"], j)
        if key not in groups:
            groups[key] = dict(vertex_id=int(ids[i])+1, region=i//144+1, field=r["field"],
                component=j+1, tensor=COMPONENTS[j] if r["field"] in ("Sigma_ij","Epsilon_ij") else "",
                x_mm=xyz[i,0]*1000, y_mm=xyz[i,1]*1000, z_mm=xyz[i,2]*1000,
                reference=r["left"], candidate=r["right"], gap=r["gap"], disjoint=r["disjoint"], rows=[])
        g = groups[key]
        exigir((g["reference"],g["candidate"]) == (r["left"],r["right"]), "Nonuniform duplicate")
        g["rows"].append(i+1)
    return list(groups.values())


def compare(sources, out):
    xyz, ids, _ = geometry()
    stiffness = p0_stiffness()
    checks = plan(sources)
    rows, locations, inventories = [], [], []
    behavior = {k: dict(max_residual_MPa=0., above_limit=0, count=0) for k in sources}
    for i, name in enumerate(NAMES, 1):
        fields, digests, cache = {}, {}, {}
        for key, (z, prefix, hashes) in sources.items():
            raw = z.read(prefix+name)
            sha = huella(raw)
            exigir(hashes is None or sha == hashes[name], key+" "+name)
            if sha not in cache:
                values = vtk(raw, 1440, name)
                exigir(np.max(abs(values["POINTS"]-values["Disp"]-xyz)) < 1.e-15, key+" geometry")
                stress = values["Sigma_ij"]
                residual = abs(stress-values["Epsilon_ij"] @ stiffness.T)
                limit = TOLERANCE["atol"]+TOLERANCE["rtol"]*abs(stress)
                cache[sha] = values, float(residual.max()), int(np.count_nonzero(residual > limit))
            v, peak, count = cache[sha]
            fields[key], digests[key] = v, sha
            measurements = behavior[key]
            measurements["max_residual_MPa"] = max(measurements["max_residual_MPa"], peak)
            measurements["above_limit"] += count
            measurements["count"] += v["Sigma_ij"].size
            inventories.append(dict(series=key, step=i, sha256=sha))
        for kind, a, b in checks:
            label = a+" vs "+b
            pair(rows, label, i, fields[a], fields[b])
            row = rows[-1]
            spots = vertex_rows(fields[a], fields[b], ids, xyz) if row["excess"] else []
            exigir(sum(len(r["rows"]) for r in spots) == row["excess"], label)
            terms = decompose(fields[a], fields[b], float(stiffness[0,0]))
            exigir(sum(terms[k] for k in ("strain_only", "residual_only", "both", "neither")) ==
                   row["Sigma_ij_excess"], "Stress accounting")
            row.update(**terms, kind=kind, identical=digests[a] == digests[b], locations=len(spots),
                       disjoint=sum(len(r["rows"]) for r in spots if r["disjoint"]))
            locations.extend(dict(pair=label, step=i, **s) for s in spots)
    result = save(out, "fields", rows, STEPS)
    summary = []
    for kind, a, b in checks:
        label = a+" vs "+b
        records = [r for r in rows if r["pair"] == label]
        totals = result[label]
        l2 = math.sqrt(math.fsum(r["err2"] for r in records)/math.fsum(r["ref2"] for r in records))
        terms = {k:sum(r[k] for r in records) for k in
                 ("strain_term","residual_term","strain_only","residual_only","both","neither")}
        summary.append(dict(kind=kind, left=a, right=b, passed=totals["passed"], steps=STEPS, **terms,
                            byte_identical=sum(r["identical"] for r in records), excess=totals["excess"],
                            locations=sum(r["locations"] for r in records), disjoint=sum(r["disjoint"] for r in records),
                            aggregate_L2=l2, max_step_L2=totals["max_L2"], stress_excess=totals["Sigma_ij_excess"],
                            max_stress_MPa=totals["Sigma_ij_max_abs"], max_displacement_m=totals["Disp_max_abs"],
                            failed_steps=[r["step"] for r in records if not r["passed"]]))
    salida(out/"summary.json", summary)
    tabla(out/"summary.csv", summary)
    salida(out/"locations.json", locations)
    tabla(out/"fingerprints.csv", inventories)
    salida(out/"constitutive.json", behavior)
    return summary


def run(data, out, *, native_only=False):
    """The optional native-only switch is for older evidence without the new controls."""
    out.mkdir(parents=True)
    meta, sources = {}, {}
    with ExitStack() as stack:
        def open_zip(pattern):
            path, = data.glob(pattern)
            z = stack.enter_context(ZipFile(path))
            exigir(len(z.namelist()) == len(set(z.namelist())), "Duplicate member in "+path.name)
            return z

        meta["archive"], sources["archive"], cfg = package(open_zip("baseline.zip"), True)
        meta["installed"], sources["installed"], current = package(open_zip("*-besle-2.1.1-windows-x64.zip"), False)
        exigir(cfg == current, "Changed namelist")
        if (data/"previous.zip").exists():
            meta["previous"], sources["previous"], prior = package(open_zip("previous.zip"), False)
            exigir(cfg == prior, "Previous namelist differs")
        for tag in ("a", "b"):
            z = open_zip("*-p0-history-"+tag+".zip")
            meta[tag] = trials(z, tag, cfg, meta["installed"]["commit"], sources, native_only)
        meta["common_modules"] = meta["a"]["modules"] == meta["b"]["modules"]
        meta["same_cpu_model"] = meta["a"]["host"]["cpu"].strip() == meta["b"]["host"]["cpu"].strip()
        meta["tolerances"] = TOLERANCE
        meta["comparison_scope"] = "directional, original limits, no acceptance overrides"
        meta["native_only"] = native_only
        meta["paired_hosts"] = [tag for tag in ("a","b") if tag+"/Sandybridge/standard" in sources]
        salida(out/"origins.json", meta)
        summary = compare(sources, out)
    for r in summary:
        if r["kind"] in ("gate", "dispatch", "installed", "version"):
            print(r["left"], r["right"], r["passed"], "steps passed,", r["excess"], "violations")
    print("Host pairs with fixed dispatch:", meta["paired_hosts"])
    return int(any(r["passed"] != STEPS for r in summary) or
               (not native_only and len(meta["paired_hosts"]) < 2))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--native-only", action="store_true", help="Replay pre-dispatch evidence")
    args = parser.parse_args()
    raise SystemExit(run(args.data, args.output, native_only=args.native_only))
