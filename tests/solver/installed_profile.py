"""Link the Release compile commands to the program tested after installation."""
from hashlib import sha256
import json
import re
from pathlib import Path
from shutil import copyfile

from check_profiles import check


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def verify(build, stage, installed, evidence, manifest_digest, cmake=Path("CMakeLists.txt")):
    commands = build / "compile_commands.json"
    copyfile(commands, evidence / commands.name)
    modes = check(evidence, "strict", 22)
    sources = cmake.read_text(encoding="utf-8").split("set(BESLE_SOURCES", 1)[1].split(")", 1)[0]
    expected = set(re.findall(r"BESLE_ROOT/src/([A-Za-z0-9_]+[.]f90)", sources))
    if set(modes) != expected or "BESLE.f90" not in modes:
        raise ValueError("Unexpected source in the installer build")
    hashes = {label: digest(folder / "BESLE.exe") for label, folder in
              (("build", build / "bin"), ("stage", stage), ("installed", installed))}
    hashes["manifest"] = manifest_digest
    if len(set(hashes.values())) != 1:
        raise ValueError(f"Solver changed between build and installation: {hashes}")
    record = dict(profile="strict", command_sha256=digest(commands),
                  units=sorted(modes), sha256=hashes)
    (evidence / "release-profile.json").write_text(json.dumps(record, indent=2) + "\n")
    print("Verified strict Release from build to installation:", hashes["installed"], flush=True)
