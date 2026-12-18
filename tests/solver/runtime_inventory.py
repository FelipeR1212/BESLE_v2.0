"""Record the validation host and binaries separately from numerical results."""
import hashlib
import os
from pathlib import Path
import platform
import re
import subprocess
import shutil


def run(args):
    return subprocess.run(args, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, errors="replace", timeout=45).stdout.strip()


def identity(f):
    return dict(name=f.name, size=f.stat().st_size, sha256=hashlib.sha256(f.read_bytes()).hexdigest())


def inventory(exe, installed):
    data = dict(commit=os.environ.get("GITHUB_SHA"), system=platform.platform(), binary=identity(exe))
    if installed:
        system = Path(os.environ["SYSTEMROOT"]) / "System32"
        ps = system / "WindowsPowerShell/v1.0/powershell.exe"
        mpi = Path(os.environ["ProgramFiles"]) / "Microsoft MPI/Bin/mpiexec.exe"
        dll = system / "msmpi.dll"
        data.update(cpu=run([ps, "-NoProfile", "-Command",
                             "(Get-CimInstance Win32_Processor).Name"]),
                    mpi=identity(mpi), msmpi=identity(dll),
                    msmpi_version=run([ps, "-NoProfile", "-Command",
                                       r'(Get-Item "$env:SystemRoot\System32\msmpi.dll").VersionInfo.FileVersion']),
                    packaged_dlls=[identity(d) for d in sorted(exe.parent.glob("*.dll"))])
        packages = exe.parent/"BUILD-PACKAGES.txt"
        if packages.is_file():
            data["build_packages"] = packages.read_text(errors="replace").splitlines()
    else:
        data.update(cpu=next((i.split(":",1)[1].strip() for i in Path("/proc/cpuinfo").read_text().splitlines()
                              if i.startswith("model name")),platform.machine()),
                    mpi=identity(Path(shutil.which("mpiexec")).resolve()),
                    mpi_version=run(["mpiexec","--version"]),
                    linked=run(["ldd",exe]).splitlines())
        if shutil.which("dpkg-query"):
            data["packages"] = [p for p in run(["dpkg-query","-W"]).splitlines()
                                if re.search(r"openmpi|mumps|openblas|scalapack|scotch|gfortran|metis",p,re.I)]
    return data


def case_record(folder, ranks, installed, env):
    logfile=folder/"BESLE.log"
    text=logfile.read_text(encoding="utf-16" if installed else "utf-8", errors="replace") if logfile.is_file() else ""
    settings=folder/"Results/run_parameters.txt"
    cores=re.findall(r"\bCore:\s*([A-Za-z][A-Za-z0-9_-]+)",text,re.I)
    return dict(mpi_processes=ranks, requested_kernel=env.get("OPENBLAS_CORETYPE","automatic"),
                observed_kernels=sorted(set(cores)), core_log_count=len(cores),
                threads={name:env[name] for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS")},
                nml=identity(folder/"BESLE.nml"), effective=identity(settings) if settings.is_file() else None)
