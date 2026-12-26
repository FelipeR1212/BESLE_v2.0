"""Cross-check all process counts in an existing candidate_matrix run.

Six series per case yield 15 pairs: 3 within each OS and 9 across platforms.
Each Linux series comes before every Windows series. Compare the same-rank
diagonal to the original matrix as an integrity check. Do not pool counts.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import csv
import json
from pathlib import Path
import re
from zipfile import ZipFile

from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, tabla
from candidate_matrix import GRID, POINTS, QUICK, names
from installed_p0 import BUILD, RANKS
from profile_matrix import check_series, record


def canonical(raw, n):
    fmt = rb"(?im)^([ \t]*mpi_processes[ \t]*=[ \t]*)" + str(n).encode() + rb"(?=[\s,])"
    text, count = re.subn(fmt, rb"\1N", normalizar(raw))
    exigir(count == 1, "missing or repeated process count")
    return text


def run(data, matrix, out):
    summary = json.loads((matrix/"summary.json").read_bytes())
    detail = json.loads((matrix/"identity.json").read_bytes())
    with (matrix/"matrix.csv").open(encoding="utf-8-sig") as f:
        diagonal = list(csv.DictReader(f, delimiter=";"))
    expected = {(c, n) for c in GRID for n in RANKS}
    lookup = {(r["case"], int(r["ranks"])): r for r in diagonal}
    exigir(summary["product"] == BUILD and len(diagonal) == len(expected)
           and set(lookup) == expected, "incomplete candidate grid")
    out.mkdir(parents=True, exist_ok=False)
    pairs = []
    with ExitStack() as stack:
        archives = {}
        for name, digest in summary["archives"].items():
            exigir(re.fullmatch(r"\d+-[\w.-]+\.zip", name) and fichero(data/name) == digest, "archive")
            archives[name] = stack.enter_context(ZipFile(data/name))
        for case in GRID:
            sources, inputs = {}, set()
            for platform in ("linux", "windows"):
                for n in RANKS:
                    row = lookup[case,n]
                    item = detail[f"n{n}/{case}"][platform]
                    base, z = item["folder"], archives[item["archive"]]
                    config = z.read(base+"BESLE.nml")
                    exigir((row[platform+"_archive"], row[platform+"_folder"], row[platform+"_log"])
                           == (item["archive"], base, huella(z.read(base+"BESLE.log"))) and
                           huella(config) == item["nml_sha256"], "series changed")
                    inputs.add(canonical(config, n))
                    steps = record(z, base+"steps.json") if case == "P3" else None
                    sources[f"{platform}-{n}"] = z, base+"Results/", steps
            exigir(len(inputs) == 1, (case, "configuration differs beyond process count"))
            checks = check_series(case, sources, POINTS.get(case, 576), len(names(case)), out,
                                  numbered=case == QUICK)
            exigir(len(checks) == 15, "pair coverage")
            for n in RANKS:
                match, = [r for r in checks if r["reference"] == f"linux-{n}" and
                          r["candidate"] == f"windows-{n}"]
                row = lookup[case,n]
                exigir(match["violations"] == int(row["violations"]) and
                       match["numbers"] == int(row["values"]) and
                       match["max_l2"] == float(row["max_relative_l2"]) and
                       str(match["passed"]) == row["all_fields"], (case, n, "diagonal"))
            pairs.extend(checks)
    tabla(out/"pairs.csv", pairs)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for arg in ("data", "matrix", "out"):
        p.add_argument(arg, type=Path)
    run(**vars(p.parse_args()))
