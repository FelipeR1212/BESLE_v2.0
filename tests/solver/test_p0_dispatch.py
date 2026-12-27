"""Unit checks for the additional Windows history controls, without MPI."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch
import json
import sys
import types

from p0_dispatch import BUILDS, INPUTS, kernels, run, validate


def trace(settings):
    return dict(exit=0, binary={"sha256": "binary"}, settings=dict(settings),
                modules={k: dict(name=k+".dll", sha256=k) for k in ["msmpi", "libopenblas"]},
                rank_modules={i: ["msmpi", "libopenblas"] for i in ("1", "2")})


class DispatchTests(TestCase):
    def test_only_supported_hosts(self):
        self.assertFalse(kernels("unknown"))
        self.assertFalse(kernels("Sandybridge"))
        self.assertEqual(kernels("Cooperlake"), kernels("SkylakeX"))
        self.assertNotIn("Cooperlake", kernels("SkylakeX"))

    def test_zen_never_requests_a_wide_kernel(self):
        for native in ("Zen", "Haswell"):
            self.assertEqual(kernels(native), (native, "Sandybridge"))

    def test_reject_hidden_changes(self):
        old = trace({"OMP_NUM_THREADS":"1"})
        new = trace(dict(old["settings"], OPENBLAS_CORETYPE="SkylakeX"))
        log = "Core: SkylakeX\n"*2
        validate(old, new, "SkylakeX", log)
        for path, key, value in [("binary","sha256","changed"), ("settings","OMP_NUM_THREADS","2"),
                                 ("rank_modules","1",["msmpi"]), ("modules","libopenblas",
                                 {"name":"libopenblas.dll", "sha256":"other"})]:
            modified = deepcopy(new)
            modified[path][key] = value
            with self.assertRaises(ValueError):
                validate(old, modified, "SkylakeX", log)
        for text in ["", "Core: SkylakeX", log+"Core: SkylakeX", log.replace("SkylakeX", "Cooperlake", 1)]:
            with self.assertRaises(ValueError):
                validate(old, new, "SkylakeX", text)

    def test_complete_matrix_and_restored_environment(self):
        for native_core in ("Cooperlake", "SkylakeX", "Zen", "Haswell"):
            with self.subTest(native_core=native_core):
                self.check_matrix(native_core)

    def check_matrix(self, native_core):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            settings = {"OMP_NUM_THREADS": "1"}
            env = dict(settings)

            def write(path, obj):
                path.write_text(json.dumps(obj))

            def files(key, runtime):
                for file in INPUTS:
                    target = out/key/file
                    target.parent.mkdir(exist_ok=True, parents=True)
                    target.write_text(file)
                write(out/key/"runtime.json", runtime)

            def launch(key, exe, n, name, option, timeout, transient):
                self.assertTrue(transient and n == 2 and name in kernels(native_core))
                self.assertEqual(exe.parent.parent.name, BUILDS[key.split("/")[-1]])
                files(key, trace(dict(env, OPENBLAS_CORETYPE=name)))
                (out/key/"BESLE.log").write_text(("Core: "+name+"\n")*2)
                return dict(completed=True, rank_traces=2)

            for case in BUILDS:
                native = dict(settings)
                if case != "standard":
                    native.update(BESLE_STRESS_RECOVERY="legacy", BESLE_DRM_MASS="inverse")
                files(case, trace(native))
            fake = types.SimpleNamespace(ENV=env, launch=launch, out=out, write=write)
            with patch.dict(sys.modules, phase4=fake):
                run({"past-fast": {"kernels": [native_core]}})
            saved = json.loads((out/"dispatch/report.json").read_text())
            self.assertEqual(len(saved["runs"]), 6)
            self.assertEqual(tuple(saved["requested"]), kernels(native_core))
            self.assertEqual(env, settings)
