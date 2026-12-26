"""Recheck the 11 failed gates of a2e9bb2 from unedited archived files.

Usage: python tests/solver/candidate_exceptions.py <Punto20.zip> <Punto20_P0.zip>
        <Puntos18_20.zip> <original-2.0.1.zip> <new-folder>

Inputs are pinned by digest, independent of their names. This diagnostic
preserves the recorded gate and never upgrades it on the basis of a new test.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import csv
import io
import json
import math
from pathlib import Path
import re
from statistics import fmean
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import comparar, exigir, fichero, huella, salida, tabla, vtk
from candidate_matrix import GRID, HISTORY, PKG, PRIOR, decode, names
from installed_p0 import BUILD, ENGINE, LAUNCHER, RANKS, SETUP
from p2_face import area_check, measure_face
from regression import CASES
from replay_accuracy import SITES, TRACE, aggregate, expected_mask
from shear_probe import FREE

VOLUMES = {
    "candidate": "69781c7c5fa98d9e7b0b2819591f5c5d1b123f3cbca327707f7b9f87afe7f62e",
    "p0": "c143ecd5f672af126880566c6c7bec944c817bf7a47df520b1351cc44e2124b4",
    "grid": "8227615f2d8417f2c9027bba82b9cec7c3d854d38a8ee91a306bcc668ec1ca51",
    "original": "645f28f303356090a505c29416ce42a0ef96afe19416b8b6f8dd69ad907bc56f"}
WIN = "17882756142-besle-2.1.1-windows-x64.zip"
LIN = "17881663505-solver-linux.zip"
OLD = "17153032615-besle-2.1.1-windows-x64.zip"
P0 = "P0/runtime-edit/modified-results"


def records(z, name):
    return list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8-sig")), delimiter=";"))


def obj(z, name):
    return json.loads(z.read(name))


def margins(x, low, high):
    """Min and max signed excess as the reference ranges between two runs.

    This segment is a sensitivity check, not an uncertainty interval.
    |x-r|-atol-rtol*|r| is piecewise affine, with knots at r=x and r=0.
    """
    exigir(x.shape == low.shape == high.shape and np.isfinite([x, low, high]).all()
           and (low <= high).all(), "invalid stress segment")
    def difference(r):
        return abs(x-r) - (1e-9 + 1e-6*abs(r))
    values = [difference(r) for r in (low, high, np.clip(x, low, high), np.clip(0., low, high))]
    return np.minimum.reduce(values), np.maximum.reduce(values)


def close(a, b):
    exigir(math.isclose(a, b, rel_tol=2e-12, abs_tol=1e-27), (a, b))


def compare_gate(gate, result):
    exigir((result["steps"], result["values"], result["violations"]) ==
           (gate["files"], gate["tokens"], gate["violations"]) and
           gate["structural_errors"] == [], "archived comparison mismatch")
    close(gate["relative_l2_error"], result["global_l2"])


def p0_data(source, grid):
    sites = source.read("record/history/sites.json")
    exigir(huella(sites) == SITES and sites == grid.read("inputs/sites.json"), "P0 sites")
    refs = []
    for os, digest in TRACE.items():
        path = "record/precision/"+os+"/"
        meta = source.read(path+"trace.json")
        raw = source.read(path+"exact_MPa.npy")
        exigir(huella(meta) == digest and huella(raw) == json.loads(meta)["output_sha256"],
               "independent recovery input")
        a = np.load(io.BytesIO(raw), allow_pickle=False)
        exigir(a.shape == (200, 1440, 6) and np.isfinite(a).all(), "recovery shape")
        refs.append(a)
    return expected_mask(json.loads(sites)), np.minimum(*refs), np.maximum(*refs)


def historical(old, baseline, package, p0, grid, gate, out):
    config = "runtime-edit/BESLE-used.nml"
    exigir(baseline.read(config) == package.read(PKG+config) == old.read(PKG+config),
           "edited project inputs")
    mask, lo, hi = p0_data(p0, grid)
    prefix = "runtime-edit/modified-results/"
    files = names("P0-edited")
    for z, base in ((old, PKG), (baseline, ""), (package, PKG)):
        exigir(sorted(n for n in z.namelist() if n.startswith(base+prefix) and n.endswith(".vtk")) ==
               sorted(base+prefix+f for f in files), "unexpected P0 file list")
    steps, pairs, local = [], [], []
    for i, name in enumerate(files):
        before, now = old.read(PKG+prefix+name), package.read(PKG+prefix+name)
        exigir(before == baseline.read(prefix+name), "historical package mismatch")
        v, w = [vtk(raw, 1440, name) for raw in (before, now)]
        c = comparar(v, w)
        pairs.append(c)
        a, b = v["Sigma_ij"], w["Sigma_ij"]
        exceed = abs(b-a) > 1.e-9 + 1.e-6*abs(a)
        exigir(np.array_equal(exceed, mask[i]) and c["excesos"] == exceed.sum(),
               ("unexpected field or site", i+1))
        lower, upper = margins(a, lo[i], hi[i])
        _, candidate = margins(b, lo[i], hi[i])
        steps.append(dict(step=i+1, history_sha256=huella(before), candidate_sha256=huella(now),
                          values=c["total"], violations=c["excesos"], l2=c["L2"],
                          stress_count=a.size, archive_always_over=int((lower > 0).sum()),
                          archive_sometimes_over=int(((lower <= 0) & (upper > 0)).sum()),
                          candidate_any_over=int((candidate > 0).sum()),
                          candidate_max_margin_MPa=candidate.max()))
        for j, k in np.argwhere(exceed):
            local.append(dict(step=i+1, row=j+1, region=j//144+1, component=k+1,
                              history_MPa=a[j, k], installed_MPa=b[j, k],
                              segment_low_MPa=lo[i, j, k], segment_high_MPa=hi[i, j, k],
                              history_min_margin_MPa=lower[j, k], installed_max_margin_MPa=candidate[j, k]))
    result = aggregate(pairs)
    compare_gate(gate, result)
    tabla(out/"p0_steps.csv", steps)
    tabla(out/"p0_sites.csv", local)
    totals = {k: sum(r[k] for r in steps) for k in ("stress_count", "archive_always_over",
              "archive_sometimes_over", "candidate_any_over")}
    totals.update(affected_steps=[r["step"] for r in steps if r["violations"]],
                  same_sites=all(r["history_min_margin_MPa"] > 0 for r in local)
                  and totals["archive_always_over"] == len(local),
                  reference=PRIOR, installed=BUILD, **result)
    salida(out/"p0.json", totals)
    return result


def printed_checks(expected, stdout):
    # The two cavity s_xx lines use different locations (equator vs face).
    lines = stdout.splitlines()
    selected = []
    for label in expected:
        marker = tuple(label.split()[:2])
        matches = [line for line in lines if tuple(line.split()[:2]) == marker]
        exigir(len(matches) == 1 and matches[0] not in selected, ("non-unique check", marker))
        selected.append(matches[0])
    return selected


def nine_cases(original, grid, package, out):
    """Relate 2.0.1 printed checks to the actual 2.1.1 outputs at 2/4/8 ranks."""
    data = obj(grid, "original_checks/original-inputs.json")
    script = obj(grid, "original_checks/script-results.json")
    exigir(data["sha256"] == VOLUMES["original"] and set(data["cases"]) == set(CASES[:9]),
           "original fixtures")
    for name, digest in data["files"].items():
        exigir(huella(original.read(name)) == digest, "changed fixture "+name)
    text = original.read(next(n for n in original.namelist()
                              if n.endswith("/resultados_referencia_v2.0.1.txt"))).decode("utf8")
    exigir(script["version"] in text and "mpirun -np 4" in text and
           "avisos =\n0" in text and "-1.0000E+00" in text and "pasos =\n3" in text,
           "supplied reference")
    runs = {(r["case"], int(r["ranks"])): r for r in records(grid, "standard/matrix.csv")}
    rows = []
    for n in RANKS:
        archive = runs[(FREE, n)]["linux_archive"]
        with ZipFile(io.BytesIO(grid.read("data/"+archive))) as lin:
            for case in CASES[:9]:
                row = runs[case, n]
                exigir(row["execution"] == "True" and row["windows_exe"] == ENGINE and
                       row["linux_archive"] == archive and row["windows_archive"] == WIN, "source identity")
                for platform, z in (("Linux", lin), ("Windows", package)):
                    os = platform.lower()
                    folder = row[os+"_folder"]
                    log = z.read(folder+"BESLE.log")
                    exigir(huella(log) == row[os+"_log"], "log digest")
                    output = decode(log)
                    expected = script["reference"].get(case, [])
                    if expected:
                        detail = script["rerun"][f"{platform}/n{n}/{case}"]
                        sha = detail["sha256"]
                        exigir(huella(z.read(folder+"Results/Results.vtk")) == sha and
                               not detail["stderr"] and all(s in text for s in expected), case)
                        observed = printed_checks(expected, detail["stdout"])
                        source = detail["script"]
                    else:
                        sha = huella(log)
                        source = "BESLE.log"
                        warnings = output.count("WARNING: the volume")
                        if case == "inverted":
                            expected = ["one warning -1.0000E+00"]
                            observed = expected if warnings == 1 and "-1.0000E+00" in output else ["other"]
                        elif case == "multireg_tension":
                            expected, observed = ["0"], [str(warnings)]
                        else:
                            exigir(case == "transient3", "unknown check")
                            expected = ["1,2,3"]
                            observed = [",".join(re.findall(r"STEP :\s*(\d+)", output))]
                    rows.append(dict(case=case, platform=platform, ranks=n, sha256=sha, source=source,
                                     reported_201=" | ".join(expected), observed_211=" | ".join(observed),
                                     same_printed_checks=observed == expected,
                                     cross_211_same_rank=row["all_fields"]))
    exigir(len(rows) == 54, "missing original cases")
    tabla(out/"reference_201.csv", rows)
    return sorted({row["case"] for row in rows if not row["same_printed_checks"]})


def shear_targets(original, grid, out):
    path = next(n for n in original.namelist() if
                n.endswith("/Recomendaciones_version_compilada_Windows_ES.md"))
    guide = original.read(path)
    lines = guide.decode("utf8").splitlines()
    entry, = [(i, s) for i, s in enumerate(lines, 1) if "(`static_shear`)" in s]
    exigir("σ12 = 80,77 MPa, ε12 = 5e-4" in entry[1], "unexpected shear reference")
    rows = records(grid, "original_checks/shear.csv")
    expected = {(os, n, case) for n in RANKS for os in ("Linux", "Windows")
                for case in (FREE, FREE+"_supported")}
    exigir(len(rows) == len(expected) and
           {(r["platform"], int(r["ranks"]), r["case"]) for r in rows} == expected,
           "shear matrix")
    report = []
    for r in rows:
        s, e, z = (float(r[k]) for k in ("s12_mean_MPa", "eps12_mean", "uz_mean_m"))
        exigir(int(r["samples"]) == 576 and all(math.isfinite(v) for v in (s, e, z)), "shear sample")
        report.append(dict(platform=r["platform"], ranks=r["ranks"], case=r["case"],
                           vtk_sha256=r["sha256"], s12_MPa=s, e12=e,
                           error_printed_s12_pct=100*abs(s/80.77-1),
                           error_analytic_s12_pct=100*abs(s/(210/2.6)-1),
                           error_e12_pct=100*abs(e/.0005-1),
                           internal_1pct=abs(s/(210/2.6)-1)<.01 and abs(e/.0005-1)<.01,
                           mean_z_m=z, absolute_z_check=abs(z)<=1e-5))
    tabla(out/"shear_targets.csv", report)
    salida(out/"targets.json", dict(file=path, sha256=huella(guide), line=entry[0],
           printed_s12_MPa=80.77, printed_e12=.0005, internal_relative_limit=.01,
           original=FREE, separate_control=FREE+"_supported", waiver=False))


def grid_checks(grid):
    rows = records(grid, "standard/matrix.csv")
    tests = records(grid, "all-standard/pairs.csv")
    negative = records(grid, "standard/negative.csv")
    exigir(len(rows) == 57 and {(r["case"], int(r["ranks"])) for r in rows} ==
           {(c, n) for n in RANKS for c in GRID} and
           all(r["execution"] == "True" and r["windows_exe"] == ENGINE for r in rows), "installed grid")
    labels = [os+"-"+str(n) for os in ("linux", "windows") for n in RANKS]
    exigir(len(tests) == 285 and {(r["case"], r["reference"], r["candidate"]) for r in tests} ==
           {(c, a, b) for c in GRID for i, a in enumerate(labels) for b in labels[i+1:]},
           "complete pair grid")
    for values, key in ((rows, "all_fields"), (tests, "passed")):
        exigir(all(r[key] == str(r["case"] != FREE) for r in values), "paired status")
    exigir(len(negative) == 3 and {int(r["ranks"]) for r in negative} == set(RANKS) and
           all(r["check_passed"] == "True" and r["solver_success"] == "False" and
               r["false_success"] == "False" and int(r["exit"]) != 0 and
               int(r["infog1"]) < 0 and int(r["vtk"]) == 0 for r in negative), "error path")
    return dict(executions=len(rows), paired=sum(r["all_fields"] == "True" for r in rows),
                all_pairs=len(tests), paired_all=sum(r["passed"] == "True" for r in tests),
                controlled_failures=len(negative))


def gate_check(gate, pin):
    checks = gate["checks"]
    exigir(pin == dict(commit=BUILD, binary=ENGINE.upper(), installer=SETUP.upper(),
                       launcher=LAUNCHER.upper()) and gate["binary_sha256"] == ENGINE
           and gate["tolerances"] == TOLERANCE and gate["status"] == "blocked"
           and len(checks) == 109 and all(r["status"] in ("passed", "failed") for r in checks.values()),
           "not the complete a2e9bb2 gate")
    failed = {k for k, v in checks.items() if v["status"] == "failed"}
    expected = {f"P2-mean/n{n}/{c}" for n in RANKS for c in ("P2A", "P2B")}
    expected.update(f"shear-Z/n{n}/{FREE}" for n in RANKS)
    exigir(failed == expected | {"cross/n4/"+FREE, P0}, "unexpected exception set")
    return failed


def run(candidate, p0, grid, original, out):
    with ExitStack() as stack:
        def archive(path):
            z = stack.enter_context(ZipFile(path))
            exigir(len(set(z.namelist())) == len(z.namelist()), "duplicate entries")
            return z

        def volume(path, key):
            exigir(fichero(path) == VOLUMES[key], "unrecognized "+key+" source")
            return archive(path)

        raw = volume(candidate, "candidate")
        source = volume(p0, "p0")
        prior = volume(grid, "grid")
        ref = volume(original, "original")
        gate = obj(raw, "record/aceptacion.json")
        exigir(raw.read("record/aceptacion.json") == prior.read("acceptance/aceptacion.json"),
               "archived gate changed")
        failed = gate_check(gate, obj(prior, "acceptance/package.json")["pin"])
        summary = grid_checks(prior)
        old = source.read("probe/"+OLD)
        exigir(huella(old) == HISTORY, "historical identity")
        old = archive(io.BytesIO(old))
        baseline = archive(io.BytesIO(raw.read("data/historico.zip")))
        package = archive(io.BytesIO(raw.read("data/"+WIN)))
        linux = archive(io.BytesIO(raw.read("data/"+LIN)))
        checks = gate["checks"]
        out.mkdir(parents=True)
        differences = nine_cases(ref, prior, package, out)
        shear_targets(ref, prior, out)
        ledger = {}

        def add(key, origin, evidence, observed, limit, units):
            exigir(key in failed and key not in ledger and observed > limit, key)
            ledger[key] = dict(key=key, status=checks[key]["status"], criterion=units,
                               measured=observed, limit=limit, source=origin, supporting_data=evidence)

        for n in RANKS:
            for case in (FREE, "P2A", "P2B"):
                path = f"reference/n{n}/{case}/Results/Results.vtk"
                data = package.read(PKG+path)
                f = vtk(data, 576, "Results.vtk")
                if case == FREE:
                    key = f"shear-Z/n{n}/{case}"
                    z = fmean(f["Disp"][:, 2])
                    close(z, checks[key]["mean_uz_m"])
                    add(key, WIN, huella(data), abs(z), 1.e-5, "abs(mean uz), m")
                    if n == 4:
                        key = "cross/n4/"+case
                        original_linux = linux.read(path)
                        c = comparar(vtk(original_linux, 576, "Results.vtk"), f)
                        compare_gate(checks[key], aggregate([c]))
                        exigir(not c["pasa"] and c["excesos"] and c["L2"] > 1.e-10, key)
                        salida(out/"shear_cross.json", dict(linux=huella(original_linux),
                               windows=huella(data), **c))
                        add(key, LIN+" + "+WIN, "shear_cross.json", c["excesos"], 0, "VTK violations")
                else:
                    key = f"P2-mean/n{n}/{case}"
                    face = measure_face(data.decode("ascii").split(), f["POINTS"], f["Disp"])
                    area = area_check(face)
                    close(face["sampled_mean_m"], checks[key]["measured_m"])
                    close(area["measured_m"], checks[key.replace("mean", "area")]["measured_m"])
                    exigir(area["status"] == "passed" and checks[key]["target_m"] == 4.926e-6
                           and checks[key]["limit"] == .005, key)
                    error = abs(face["sampled_mean_m"]/4.926e-6-1)
                    close(error, checks[key]["relative_error"])
                    add(key, WIN, huella(data), error, .005, "sample mean relative error")
        result = historical(old, baseline, package, source, prior, checks[P0], out)
        add(P0, OLD+" + "+WIN, "p0_steps.csv", result["violations"], 0, "VTK violations")
        exigir(set(ledger) == failed, "unverified failure")
        tabla(out/"exceptions.csv", list(ledger.values()))
        tabla(out/"ledger.csv", [dict(key=k, recorded=v["status"], recomputed=k in ledger,
              archive="acceptance/aceptacion.json") for k, v in checks.items()])
        published = obj(prior, "published/identity.json")
        salida(out/"reconciliation.json", dict(product=BUILD, binary=ENGINE, volumes=VOLUMES,
               gate=gate["status"], passed=len(checks)-len(failed), failed=len(failed),
               independently_rechecked=len(ledger), gate_sha256=huella(raw.read("record/aceptacion.json")),
               recorded_grid=summary, reported_201_differences=differences, history=PRIOR,
               old_rc1_p2_failures=published["failures"], thresholds=TOLERANCE,
               reading="Printed 2.0.1 checks only. The 2.1.1 grid uses native Linux and installed Windows. "
                       "The 200-step historical comparison uses an earlier Windows build. "
                       "One-time diagnostic comparisons do not change acceptance."))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("candidate", "p0", "grid", "original", "out"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
