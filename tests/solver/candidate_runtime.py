"""Attach observed kernels and runtime evidence to each candidate_matrix row.

Use the same artifact directory and an existing candidate_matrix output.
A host inventory is not a live process sample. Only the instrumented subset
carries the additional per-rank library check. Thread settings below refer
to configured limits, not observed concurrent CPU utilization.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import json
from pathlib import Path
import re
from zipfile import ZipFile

from audit_e945c4c.lectura import exigir, fichero, huella, salida, tabla
from candidate_matrix import GRID, PKG, decode, negative
from installed_p0 import BUILD, ENGINE, RANKS
from profile_matrix import record
from regression import BIG, RAMP

THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")


def kernel(text, n):
    cores = re.findall(r"\bCore:\s*([\w-]+)", text)
    exigir(len(cores) == n and len(set(cores)) == 1, ("missing or mixed OpenBLAS records", n, cores))
    return cores[0]


def sample(info, exe, n, dlls):
    exigir(info["exit"] == 0 and "timeout" not in info and info["binary"]["sha256"] == exe,
           "invalid process sample")
    mods, ranks = info["modules"], info["rank_modules"]
    exigir(len(ranks) == n and mods and all(set(paths) == set(mods) for paths in ranks.values()),
           "incomplete module observations")
    seen = {m["name"].lower(): m["sha256"] for m in mods.values()}
    if dlls:
        exigir({"msmpi.dll", "libopenblas.dll", "libmumps-dmo.dll", "libscalapack.dll"} <= seen.keys()
               and all(dlls.get(k) == v for k, v in seen.items()), "module differs from inventory")
    else:
        exigir(all(any(name.startswith(prefix) for name in seen)
                   for prefix in ("libmpi.", "libopenblas", "libdmumps", "libscalapack"))
               and all(info["settings"][k] == "1" for k in THREADS), "incomplete Linux runtime")
    return seen


def host_data(z):
    if "host.json" in z.namelist():
        source = "host.json"
        host = record(z, source)
    elif "environment.txt" in z.namelist():
        source = "environment.txt"
        text = z.read(source).decode()
        exigir(all(k+"=1\n" in text for k in THREADS) and "front_threads=3\n" in text, "front limits")
        host = dict(system="Linux", cpu=re.search(r"(?m)^Model name:\s*(.*)$", text)[1],
                    commit=re.search(r"(?m)^commit=(\w+)$", text)[1],
                    mpi={"sha256": re.search(r"(?m)^([a-f0-9]{64})  /usr/bin/mpiexec$", text)[1]},
                    packages=[s for s in text.splitlines() if re.match(r"^\w.*\t\S+$", s)],
                    binary={"sha256": z.read("binaries.sha256").decode().split()[0]})
    else:
        source = "summary.json" if "summary.json" in z.namelist() else PKG+"reference/runtime.json"
        host = record(z, source)["host"]
    exigir(host.get("product", host["commit"]) == BUILD, "build mismatch")
    windows = "msmpi" in host
    packages = dict(row.split(maxsplit=1) for row in host["build_packages" if windows else "packages"])
    dlls = {}
    if windows:
        dlls = {d["name"].lower():d["sha256"] for d in host["packaged_dlls"]}
        dlls["msmpi.dll"] = host["msmpi"]["sha256"]
        exigir(host["binary"]["sha256"] == ENGINE and host["msmpi_version"], "Windows inventory")
        blas, mumps, scalapack = [packages["mingw-w64-ucrt-x86_64-"+key]
                                  for key in ("openblas", "mumps", "scalapack")]
    else:
        blas, mumps, scalapack = [packages[key+":amd64"] for key in
                                  ("libopenblas0-pthread", "libmumps-ptscotch-5.6t64", "libscalapack-openmpi2.2")]
    return dict(inventory=source, inventory_sha256=huella(z.read(source)), revision=host["commit"],
                os=host["system"], cpu=host["cpu"], executable=host["binary"]["sha256"],
                mpi_exe_sha256=host["mpi"]["sha256"], msmpi_dll_sha256=dlls.get("msmpi.dll", ""),
                msmpi_file_version=host.get("msmpi_version",""), openmpi_bin=packages.get("openmpi-bin",""),
                msmpi_build_package=packages.get("mingw-w64-ucrt-x86_64-msmpi",""),
                openblas_package=blas, mumps_package=mumps, scalapack_package=scalapack,
                openblas_dll_sha256=dlls.get("libopenblas.dll","")), dlls


def collect(z, label, platform, item, host, dlls, observations, *, failure=False):
    case = label.split("/")[1]
    n = int(label[1:].split("/")[0])
    base = item["folder"]
    log = z.read(base+"BESLE.log")
    settings = base+("" if failure else "Results/")+"run_parameters.txt"
    exigir(bool(dlls) == (platform == "windows") and huella(log) == item["log_sha256"] and
           huella(z.read(base+"BESLE.nml")) == item["nml_sha256"] and
           huella(z.read(settings)) == item["effective_sha256"], "mixed environment sources")
    text = decode(log)
    actual = kernel(text, n)
    evidence = "launcher" if dlls else "installed_p0.py"
    if not failure:
        exigir(item["kernels"] == [actual], "kernel mismatch")
        if dlls:
            profile = record(z, base+"Results/numerical-profile.json")
            exigir(profile["mpi_processes"] == n and profile["observed_kernels"] == [actual]
                   and profile["profile"] == item["mode"] and
                   profile["openblas_sha256"].lower() == dlls["libopenblas.dll"] and
                   profile["executable_sha256"].lower() == ENGINE, "profile differs from host")
        if host["inventory"] == PKG+"reference/runtime.json":
            saved = record(z, host["inventory"])["cases"][label]
            exigir(saved["core_log_count"] == n and saved["observed_kernels"] == [actual]
                   and all(saved["threads"][k] == "1" for k in THREADS), "recorded runtime")
            evidence = host["inventory"]
        if case == "P3":
            exigir("FRONT order loads threads 77760 50 3" in text, "frontal runtime")
            if not dlls:
                evidence = host["inventory"]
    monitored = not failure and case in (BIG, RAMP)
    if monitored:
        info = record(z, base+"runtime.json")
        modules = sample(info, host["executable"], n, dlls)
        observations[platform+"/"+label] = dict(archive=item["archive"], file=base+"runtime.json",
            sha256=huella(z.read(base+"runtime.json")), rank_count=n, modules=modules)
        if not dlls:
            evidence = base+"runtime.json"
    return dict(label=label, platform=platform, ranks=n, profile=item.get("mode",""),
                kernel=actual, core_records=n, omp_limit=1, openblas_limit=1, mkl_limit=1,
                thread_settings_source=evidence, front_threads=3 if case == "P3" else "",
                live_module_samples=monitored, **host, archive=item["archive"], folder=base,
                log_sha256=item["log_sha256"], nml_sha256=item["nml_sha256"],
                effective_sha256=item["effective_sha256"])


def run(data, matrix, out):
    exigir(not out.exists(), "use a new output directory")
    summary = json.loads((matrix/"summary.json").read_bytes())
    detail = json.loads((matrix/"identity.json").read_bytes())
    exigir(summary["product"] == BUILD and
           set(detail) == {f"n{n}/{c}" for n in RANKS for c in GRID}, "matrix coverage")
    samples, rows, errors = {}, [], []
    with ExitStack() as stack:
        hosts = {}
        for name, digest in summary["archives"].items():
            exigir(re.fullmatch(r"\d+-[\w.-]+\.zip", name) and fichero(data/name) == digest, "archive")
            z = stack.enter_context(ZipFile(data/name))
            hosts[name] = (z, *host_data(z))
        for label, case in detail.items():
            for platform in ("linux","windows"):
                item = case[platform]
                z, host, dlls = hosts[item["archive"]]
                rows.append(collect(z, label, platform, item, host, dlls, samples))
        for n in RANKS:
            name = detail[f"n{n}/{BIG}"]["windows"]["archive"]
            z, host, dlls = hosts[name]
            item = dict(folder="error-path/", **negative(z, n))
            errors.append(collect(z, f"n{n}/negative", "windows", item, host, dlls, samples, failure=True))
    for platform in ("linux","windows"):
        exigir(len({r["executable"] for r in rows if r["platform"] == platform}) == 1, "mixed builds")
    tabla(out/"environment.csv", rows)
    tabla(out/"errors.csv", errors)
    salida(out/"samples.json", samples)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for arg in ("data", "matrix", "out"):
        parser.add_argument(arg, type=Path)
    run(**vars(parser.parse_args()))
