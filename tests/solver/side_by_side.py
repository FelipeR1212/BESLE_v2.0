"""Exercise two specific BESLE packages on a disposable hosted Windows runner."""
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

if (os.name != "nt" or os.getenv("GITHUB_ACTIONS") != "true" or
        os.getenv("HOST_KIND") != "github-hosted" or
        os.getenv("GITHUB_REPOSITORY") != "FelipeR1212/BESLE_v2.0"):
    raise SystemExit("Only for isolated, GitHub-hosted Windows jobs.")
import winreg
from p2_install_check import collect

version = {"old": "2.1.0", "new": "2.1.1"}
ids = {"old": "7D2A7DC5-1CD5-4A25-8C1B-87D31E2F7B10", "new": "4DBF269E-6E68-44B6-9374-EBD28FCA4485"}
expected = {"old": "a6623dea9f543cd10ec8342e24b40e0e0fe5bba829d86601a1481d870b84f7cf",
            "new": "441358d862bacef8846d1efc587b47b02b79818767e8435d9d0cbe2efcdb2630"}
first, remove = sys.argv[1:]
second, keep = ({"old": "new", "new": "old"}[k] for k in (first, remove))
evidence = Path("evidence").resolve()
evidence.mkdir()
projects = Path(tempfile.mkdtemp(prefix="BESLE projects ", dir=os.environ["RUNNER_TEMP"]))
programs = Path(os.environ["ProgramFiles"])
mpi = programs / "Microsoft MPI/Bin/mpiexec.exe"
app = {k: programs / "BESLE" / v for k, v in version.items()}
setup = {k: Path("installers", f"BESLE-{v}-Windows-x64-Setup.exe").resolve() for k, v in version.items()}
report = dict(os=platform.platform(), cpu=platform.machine(), build=os.environ["GITHUB_SHA"],
              run=os.environ["GITHUB_RUN_ID"], install=[first, second], uninstall=[remove, keep],
              source_run=51870149460, events=[], passed=False)


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def save(name, value):
    (evidence / (name + ".json")).write_text(json.dumps(value, indent=2, sort_keys=True), encoding="utf8")


def record(event, **data):
    print(event, flush=True)
    report["events"].append(dict(event=event, **data))
    save("report", report)


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def files(path):
    return {p.relative_to(path).as_posix(): sha(p) for p in path.rglob("*") if p.is_file()}


def run(args, cwd=None, **extra):
    result = subprocess.run(args, cwd=cwd, timeout=300, env={**os.environ, **extra},
                            input=b"\r\n", stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = result.stdout.decode(errors="replace").strip()
    check(result.returncode == 0, f"{args[0]} exit {result.returncode}\n{out[-2000:]}")
    return out


def ps(code, **extra):
    return run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command",
                "$ErrorActionPreference='Stop'; " + code], **extra)


menu = Path(ps("[Environment]::GetFolderPath('CommonPrograms')"))
desktop = Path(ps("[Environment]::GetFolderPath('CommonDesktopDirectory')"))
payload = {}


def inspect(k, installed):
    label = "BESLE" if k == "old" else "BESLE 2.1.1"
    reg = r"SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\{%s}_is1" % ids[k]
    try:
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, reg, 0, winreg.KEY_READ | winreg.KEY_WOW64_64KEY) as key:
            display = winreg.QueryValueEx(key, "DisplayVersion")[0]
    except FileNotFoundError:
        display = None
    check(display == (version[k] if installed else None), f"{reg}: {display}")
    links = {}
    for shortcut in [desktop / (label + ".lnk"), menu / label / (label + ".lnk")]:
        check(shortcut.exists() == installed, str(shortcut))
        if installed:
            target = ps("(New-Object -ComObject WScript.Shell).CreateShortcut($env:LINK_FILE).TargetPath",
                        LINK_FILE=str(shortcut))
            check(Path(target) == app[k] / "run-besle.cmd", target)
            links[str(shortcut)] = target
    check(app[k].exists() == installed, str(app[k]))
    if installed:
        hashes = {name: sha(app[k] / name) for name in ("BESLE.exe", "run-besle.ps1", "run-besle.cmd", "unins000.exe")}
        check(payload.setdefault(k, hashes) == hashes, "Installed files changed")
        if k == "new":
            check(hashes["BESLE.exe"] == "c434576abb180cb40d294715e4b775732ef543c26cca2f3cee05eb3851940e04", "Engine")
            check(hashes["run-besle.ps1"] == "38923f75a69fe84b3a4b443ae91e1edb365c48f4eefa84b34adcde0eeb7bfa38", "Launcher")
    return dict(display=display, folder=str(app[k]), shortcuts=links, present=installed)


def change(k, installing):
    exe = setup[k] if installing else app[k] / "unins000.exe"
    check(sha(exe) == (expected[k] if installing else payload[k]["unins000.exe"]), "Unexpected executable")
    args = "/VERYSILENT /SUPPRESSMSGBOXES /NORESTART" + (" /TASKS=desktopicon" if installing else "")
    ps("$p=Start-Process -FilePath $env:EXE_PATH -ArgumentList $env:EXE_ARGS -PassThru -Wait; exit $p.ExitCode",
       EXE_PATH=str(exe), EXE_ARGS=args)
    if not installing:
        for _ in range(40):
            if not app[k].exists():
                break
            time.sleep(0.5)
    check(report.setdefault("mpi", sha(mpi)) == sha(mpi), "Microsoft MPI changed")
    record(("installed " if installing else "removed ") + k, state=inspect(k, installing))


def create(k, name):
    root = projects / name
    run(["cmd.exe", "/d", "/c", "run-besle.cmd", "-Mode", "Create", "-OutputRoot", str(root), "-NoPause"], app[k])
    folder, = list(root.iterdir())
    check(str(app[k] / "run-besle.ps1") in (folder / "run-this-simulation.cmd").read_text(), "Wrong project target")
    record("created " + name, target=str(app[k]))
    return folder


def results(folder):
    return {"vtk": files(folder / "Results"), "nml": sha(folder / "BESLE-used.nml"), "log": sha(folder / "BESLE.log")}


def simulate(folder, steps):
    history = folder / "history"
    old = {p.name: results(p) for p in history.glob("*")}
    previous = results(folder) if (folder / "BESLE-used.nml").exists() else None
    nml = folder / "BESLE.nml"
    data, count = re.subn(rb"(?im)^([ \t]*time_steps[ \t]*=[ \t]*)\d+", lambda m: m[1] + str(steps).encode(), nml.read_bytes())
    check(count == 1, "Unexpected time_steps setting")
    nml.write_bytes(data)
    out = run(["cmd.exe", "/d", "/c", "run-this-simulation.cmd"], folder)
    check("Run completed successfully." in out, out[-1200:])
    current = results(folder)
    vtk = list((folder / "Results").glob("*.vtk"))
    check(len(vtk) == steps and all(p.stat().st_size for p in vtk), "VTK count or size")
    check(current["nml"] == sha(nml) and (folder / "BESLE.log").stat().st_size, "Inputs or log")
    after = {p.name: results(p) for p in history.glob("*")}
    check(all(after.get(k) == v for k, v in old.items()), "Earlier history modified")
    check([v for k, v in after.items() if k not in old] == ([previous] if previous else []), "Missing archive")
    record("simulated " + folder.parent.name, steps=steps, outputs=current, archives=after)


def uninstall(k):
    before = files(projects)
    save("before-" + k, before)
    change(k, False)
    after = files(projects)
    save("after-" + k, after)
    check(before == after, "Project files were modified by uninstall")
    record("projects intact after removing " + k, file_count=len(after))


installers = {k: sha(p) for k, p in setup.items()}
check(installers == expected, "Wrong installers")
record("clean host", states=[inspect(k, False) for k in version], installers=installers)
change(first, True)
work = {first: create(first, first)}
simulate(work[first], 2)
initial = files(projects)
change(second, True)
check(files(projects) == initial, "Second installation altered first project")
record("both installed", states=[inspect(k, True) for k in version], payload=payload)
work[second] = create(second, second)
simulate(work[second], 2)
for k in version:
    simulate(work[k], 3)
original = files(work["old"])
copy = create("new", "migrated inputs")
for name in ("BESLE.nml", "Mesh/Box/Transient.dat", "Material/Data/Isotropic/Material_9.dat"):
    shutil.copyfile(work["old"] / name, copy / name)
    check(sha(work["old"] / name) == sha(copy / name), "Input copy")
simulate(copy, 3)
check(files(work["old"]) == original, "Original project modified during migration")
record("migration preserved source")
failed = collect(app, create, evidence)
uninstall(remove)
record("survivor " + keep, state=inspect(keep, True))
simulate(work[keep], 4)
uninstall(keep)
report["p2_failures"] = failed
report["coexistence_passed"] = True
report["passed"] = not failed
record("finished", states=[inspect(k, False) for k in version], mpi=sha(mpi))
check(not failed, f"P2 failures: {failed}")
