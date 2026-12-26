"""Diagnostic supplement to candidate_matrix.py for a2e9bb2 P0.

Supply the directory of complete replay archives, f338c96 installer archive,
record/precision/ and record/history/sites.json from the previous P0 audit,
and an unused output directory. Use --partials DIR for the excluded timeouts.
The two rational results are from separate fixed-kernel probes. They are
cross-run references, not a substitute for the historical acceptance test.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from candidate_matrix import (EDIT, HISTORY, QUICK, decode, inspect, manifest, names,
                              verify_replay)
from installed_p0 import BUILD, ENGINE, RANKS, SETUP, SOURCE, config
from migration_exact import error
from p0_crosscheck import PKG, STOCK
from p0_precision import geometry
from profile_matrix import record

LINUX = "035b62395e8d258a6dd7501d99e4f5c242dedf4a77a0f761549b03a7baa82af8"
TRACE = {"linux": "38c99dda831e66dc301a839ade63df8b82b2f88ecac28d0805a29600cdc8f550",
         "windows": "eb5f7513bdba85b3490bd811720308ff29dfe4b67cafda316281faafe96b5bf4"}
SITES = "88ff6b483c643add89fa5361b62a87fa415f804da91398f8955e668250258929"


def references(precision):
    result = {}
    for os, expected in TRACE.items():
        meta = precision / os / "trace.json"
        ref = meta.parent / "exact_MPa.npy"
        exigir(fichero(meta) == expected and fichero(ref) == json.loads(meta.read_bytes())["output_sha256"],
               (os, "unrecognized precision trace"))
        arr = np.load(ref, allow_pickle=False)
        exigir(arr.shape == (200, 1440, 6) and np.isfinite(arr).all(), "precision trace")
        result[os] = arr
    return result


def expected_mask(records):
    mask = np.zeros((200, 1440, 6), dtype=bool)
    for s in records:
        i, c = s["step"]-1, s["component"]-1
        rows = [int(x)-1 for x in s["rows"].split(",")]
        exigir(0 <= i < 200 and 0 <= c < 6 and len(set(rows)) == len(rows) == s["multiplicity"]
               and all(0 <= r < 1440 and r//144+1 == s["region"] for r in rows)
               and not mask[i, rows, c].any(), "invalid or duplicated historical site")
        mask[i, rows, c] = True
    return mask


def partial_prefix(files):
    observed = [f for f in files if f.startswith("edited/Results/") and f.endswith(".vtk")]
    count = len(observed)
    exigir(0 < count < 200 and sorted(observed) ==
           sorted("edited/Results/"+f for f in names(EDIT)[:count]), "invalid partial prefix")
    return count


def aggregate(rows):
    """Norm on the concatenation of all VTK values, without averaging step norms."""
    err = math.fsum(r["suma_error2"] for r in rows)
    norm = math.fsum(r["suma_ref2"] for r in rows)
    exigir(norm > 0 and math.isfinite(norm) and math.isfinite(err), "invalid series norm")
    return dict(steps=len(rows), values=sum(r["total"] for r in rows),
                violations=sum(r["excesos"] for r in rows),
                global_l2=math.sqrt(err/norm), max_step_l2=max(r["L2"] for r in rows))


def partial(z):
    host = record(z, "host.json")
    exigir(host["product"] == BUILD and host["binary"]["sha256"] == ENGINE and
           host["installer_sha256"] == SETUP and host["ranks"] == 8, "partial identity")
    inspect(z, "quick/", QUICK, 8, True)
    nml = z.read("edited/BESLE.nml")
    text = decode(z.read("edited/BESLE.log"))
    count = partial_prefix(z.namelist())
    exigir(normalizar(nml).decode() == config((SOURCE / "BESLE.nml").read_text(), 8, False)
           and z.read("edited/BESLE-used.nml") == nml and
           "TOTAL PROCESSING TIME" not in text and "MUMPS ERROR" not in text and
           [int(x) for x in re.findall(r"STEP :\s*(\d+)", text)] == list(range(1, count+1)),
           "not an interrupted P0 replay")
    return count


def load_archives(stack, directory, partials, fixed_only):
    series, identity = {}, {}

    def attach(path, label, complete=True, windows=True, rank=8, fixed=False):
        z = stack.enter_context(ZipFile(path))
        exigir(len(z.namelist()) == len(set(z.namelist())), "duplicate archive entries")
        if complete:
            verify_replay(z, rank, windows, ENGINE if windows else LINUX, fixed)
            for case, base in ((QUICK, "quick/"), (EDIT, "edited/")):
                inspect(z, base, case, rank, windows, fixed)
            count = 200
            items = manifest(z, "edited/", EDIT)
        else:
            count = partial(z)
            items = [None]*count
        series[label] = (z, [*manifest(z, "quick/", QUICK), *items])
        identity[label] = dict(archive=path.name, sha256=fichero(path), complete=complete, steps=count,
                               revision=record(z, "host.json")["commit"])

    for os in ("Linux", "Windows"):
        for n in RANKS:
            if fixed_only and os == "Windows" and n == 8:
                continue
            name = f"{os}-{n}"
            path, = directory.glob("*-replay-"+name+".zip")
            attach(path, name, windows=os == "Windows", rank=n)
    path, = directory.glob("*-replay-fixed-Windows-8.zip")
    attach(path, "fixed-Windows-8", fixed=True)
    if partials:
        subset = sorted(partials.glob("*-replay-Windows-8.zip"))
        exigir(len(subset) > 0, "no interrupted runs supplied")
        for path in subset:
            attach(path, "incomplete-"+path.stem.split("-")[0], complete=False)
    return series, identity


def run(directory, past, precision, sites, out, *, partials=None, fixed_only=False):
    exigir(fichero(past) == HISTORY and fichero(sites) == SITES, "historical inputs")
    exigir(not out.exists(), "use a new directory")
    refs = references(precision)
    expected = expected_mask(json.loads(sites.read_bytes()))
    xyz, _, _ = geometry()
    stats, parity = [], []
    with ExitStack() as stack:
        old = stack.enter_context(ZipFile(past))
        series, ids = load_archives(stack, directory, partials, fixed_only)
        history = {key: [] for key in series}
        for i, name in enumerate(names(QUICK) + names(EDIT)):
            prefix = ("edited" if i else "quick") + "/Results/"
            baseline = PKG + (STOCK if i else "installed-results/")
            fields = {"history": vtk(old.read(baseline+name), 1440, name)}
            for key, (z, items) in series.items():
                if i >= len(items):
                    continue
                raw = z.read(prefix+name)
                fields[key] = vtk(raw, 1440, name, items[i])
                history[key].append(comparar(fields["history"], fields[key]))
                target = "Windows-8" if "Windows-8" in fields else "Linux-8"
                if key.startswith("incomplete-") or key == "fixed-Windows-8":
                    check = comparar(fields[target], fields[key])
                    parity.append(dict(reference=target, series=key, case=EDIT if i else QUICK, step=i or 1,
                                       complete=ids[key]["complete"], sha256=huella(raw), passed=check["pasa"],
                                       violations=check["excesos"], relative_l2=check["L2"]))
            if not i:
                continue
            for key, data in fields.items():
                exigir(np.allclose(data["POINTS"]-data["Disp"], xyz, rtol=0, atol=1.e-15), "P0 geometry")
                stress, prior = data["Sigma_ij"], fields["history"]["Sigma_ij"]
                diff = np.abs(stress-prior) > 1.e-9 + 1.e-6*np.abs(prior)
                for platform, ref in refs.items():
                    target = ref[i-1]
                    trace_diff = np.abs(stress-target) > 1.e-9 + 1.e-6*np.abs(target)
                    stats.append(dict(series=key, complete=key == "history" or ids[key]["complete"], step=i,
                                      trace=platform, **error(target, stress),
                                      historical_over=int(diff.sum()),
                                      additional_rows=int((diff & ~expected[i-1]).sum()),
                                      absent_rows=int((~diff & expected[i-1]).sum()) if key != "history" else "",
                                      trace_over_at_sites=int((trace_diff & expected[i-1]).sum())))
    totals = []
    for key in ["history", *series]:
        for os in refs:
            rows = [r for r in stats if r["series"] == key and r["trace"] == os]
            exigir(len(rows) == (200 if key == "history" else ids[key]["steps"]), "missing steps")
            totals.append(dict(series=key, complete=rows[0]["complete"], trace=os, steps=len(rows),
                               **{k: sum(r[k] for r in rows) for k in ("values", "over", "historical_over",
                                  "additional_rows", "trace_over_at_sites")},
                               absent_rows=sum(r["absent_rows"] for r in rows) if key != "history" else "",
                               max_ratio=max(r["max_ratio"] for r in rows),
                               max_abs_MPa=max(r["max_abs_MPa"] for r in rows)))
    tabla(out/"traces.csv", stats)
    tabla(out/"totals.csv", totals)
    tabla(out/"eight.csv", parity)
    tabla(out/"historical_l2.csv", [
        dict(series=key, complete=ids[key]["complete"], case=case, **aggregate(values))
        for key, rows in history.items() for case, values in ((QUICK, rows[:1]), (EDIT, rows[1:]))
    ])
    salida(out/"inputs.json", dict(series=ids, history=HISTORY, trace=TRACE, sites=SITES,
                                  note="Incomplete prefixes excluded from the regression matrix."))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for arg in ("directory", "past", "precision", "sites", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("--partials", type=Path)
    p.add_argument("--fixed-only", action="store_true")
    run(**vars(p.parse_args()))
