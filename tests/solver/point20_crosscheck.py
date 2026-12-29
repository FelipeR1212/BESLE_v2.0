"""Tie the local bounds to a complete replay and check separate native controls."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
from zipfile import ZipFile

from acceptance import TOLERANCE
from audit_e945c4c.lectura import comparar, exigir, fichero, salida, tabla
from migration_native import (BEFORE, CASES, GROUPS, HERE, OLD, PLATFORMS, archive_checks,
                              builds, geometry, read_run, record)
from p0_dispatch_check import vertex_rows
from p0_input_box import assess, projected, read_block, run as local_run
from p2_joint_check import check_linux, run as face_run
from p2_native_check import ARCHIVES, FIELD, MAIN, MODES, installed, native, tag
from replay_109 import execute, pins


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def checked(path, digest):
    exigir(fichero(path) == digest, path.name)
    z = ZipFile(path)
    if len(z.namelist()) != len(set(z.namelist())):
        z.close()
        raise ValueError("duplicate ZIP entries")
    return z


def extra_faces(data, output):
    """The native Linux 2.0.1 builds are other references, outside the gate."""
    fields, rows, sources = {}, [], {}
    tables = {"p1":[], "samples":[]}
    candidate = pins()["candidate"]
    with checked(data/candidate["name"], candidate["sha256"]) as z:
        installed(z, fields, tables)
    for name, digest in ARCHIVES.items():
        if not name.endswith("-linux.zip"):
            continue
        sources[name] = digest
        modes = MODES[3:] if "isolation" in name else MODES[:2]
        with checked(data/name, digest) as z:
            native(z, modes, fields, tables)
            for mode in modes:
                for case, n, k in MAIN:
                    key = tag(mode, case, n, k)
                    d = comparar(fields[key], fields[tag("installed", case, n, k)])
                    rows.append(dict(profile=mode, case=case, ranks=n, current_pass=d["pasa"],
                                     violations=d["excesos"], current_l2=d["L2"],
                                     **check_linux(z.read(key+"/"+FIELD))))
    exigir(len(rows) == 36, "expected six Linux profiles per installed case")
    tabla(output/"extra_faces.csv", rows)
    passed = Counter(r["profile"] for r in rows if r["current_pass"])
    return dict(sources=sources, comparisons=len(rows), current_pass=sum(passed.values()),
                current_pass_by_profile={r["profile"]:passed[r["profile"]] for r in rows},
                excluded_by_l2_and_means=sum(r["excluded_by_l2_and_means"] for r in rows))


def extra_stress(data, gate, output):
    """Compare stock migration endpoints to the box from balanced probes only."""
    manifest = load(HERE/"migration-native.json")
    saved, _, _ = archive_checks(data, output/"archive")
    exigir(load(output/"archive/official.json") == load(gate/"migrations.json"), "migration replay")
    xyz, ids, groups = geometry()
    stock, blocks, probes = {}, {case:[] for case in CASES}, {case:[] for case in CASES}
    for system in PLATFORMS:
        item = manifest["artifacts"][system]
        with checked(data/item["name"], item["sha256"]) as z:
            host, report = record(z, "host.json"), record(z, "report.json")
            exigir(host["commit"] == item["commit"] and host["old_commit"] == BEFORE and
                   host["system"].lower().startswith(system), "native build")
            binaries, _ = builds(z, system)
            for case in CASES:
                for group in GROUPS:
                    for mode in ("balanced", "stock"):
                        key = "/".join((case, group, mode))
                        (f, _), raw, _, _ = read_run(z, system, key, report[key], binaries, xyz)
                        if mode == "stock":
                            stock[system, case, group] = f
                        else:
                            blocks[case].append(read_block(raw, "standard"))
                            probes[case].append(f["Sigma_ij"])
    cells, summary = [], {}
    for case in CASES:
        exigir(len(blocks[case]) == 8, "incomplete native probe set")
        for system in PLATFORMS:
            for group, profile in OLD.items():
                for source, left, right in (
                        ("archive", saved[system][profile, case][0], saved[system]["standard", case][0]),
                        ("native", stock[system, case, group], stock[system, case, "current-ordered"])):
                    locs = vertex_rows(left, right, ids, xyz)
                    exigir(sum(len(v["rows"]) for v in locs) == comparar(left, right)["excesos"],
                           "unmatched migration sites")
                    for site in locs:
                        i, j = site["rows"][0]-1, site["component"]-1
                        rows = groups[int(ids[i])]
                        exigir(site["field"] == "Sigma_ij" and site["rows"] == (rows+1).tolist(),
                               "migration field or multiplicity")
                        c, r, q, _, logged = projected(blocks[case], rows, j)
                        err = max(abs(x-Q(float(s[i, j]))) for x, s in zip(logged, probes[case]))
                        exigir(err < Q(1, 10**10), "native trace projection")
                        a, b = Q(site["reference"]), Q(site["candidate"])
                        cells.append(dict(source=source, system=system, case=case, profile=profile,
                                          region=site["region"], tensor=site["tensor"], rows=site["rows"],
                                          count=len(rows), max_contraction=float(q),
                                          max_export_delta_MPa=float(err), **assess(a, b, c, r)))
    tabla(output/"extra_stress.csv", cells)
    for source in ("archive", "native"):
        subset = [v for v in cells if v["source"] == source]
        summary[source] = dict(entries=sum(r["count"] for r in subset),
                               disjoint=sum(r["count"] for r in subset if r["disjoint"]),
                               covered=sum(r["count"] for r in subset if r["candidate_covers_box"]))
    return dict(run=manifest["run"], sources=manifest["artifacts"], results=summary)


def reconcile(gate, output):
    report = load(gate/"acceptance.json")
    checks = report["checks"]
    exigir(load(gate/"artifacts.json") == pins() and len(checks) == 109 and
           report["tolerances"] == TOLERANCE and report["binary_sha256"], "gate provenance")
    raw = [s for s in load(gate/"sites.json") if s["comparison"] == "P0"]
    local = load(output/"p0/sites.json")
    def keys(rows, suffix):
        return sorted((v["step"], i, v["component"], v["reference"+suffix], v["candidate"+suffix])
                      for v in rows for i in v["rows"])

    a, b = keys(raw, ""), keys(local, "_MPa")
    exigir(a == b and len(a) == len({r[:3] for r in a}) == checks["P0/runtime-edit/modified-results"]["violations"],
           "P0 positions or values changed")
    faces = load(output/"p2/summary.json")
    for row in faces["installed"]:
        case = row["case"]
        for label, source, result in (("P2-mean", "sample_um", "guide_status"),
                                      ("P2-area", "area_um", "area_status")):
            control = checks[label+"/"+case]
            exigir(row[source] == control["measured_m"]*1.e6 and row[result] == control["status"],
                   "mismatched face control")
    for row in faces["linux"]:
        exigir(row["tokens"] == checks["cross/"+row["case"]]["tokens"], "cross VTK structure")
    return dict(status=report["status"], counts=dict(Counter(v["status"] for v in checks.values())),
                failed=[k for k,v in checks.items() if v["status"] == "failed"],
                p0_entries=len(a), p0_sites=len(local),
                p0_disjoint=sum(v["count"] for v in local if v["disjoint"]),
                p0_covered=sum(v["count"] for v in local if v["candidate_covers_box"]),
                installed_faces=len(faces["installed"]),
                cross_exclusions=[r["case"] for r in faces["linux"] if r["excluded_by_l2_and_means"]])


def run(data, output):
    output.mkdir(parents=True, exist_ok=False)
    gate = output/"gate"
    code = execute(data, gate)
    local_run(data, output/"p0")
    face_run(data, output/"p2")
    main = reconcile(gate, output)
    print("Gate", main, flush=True)
    stress = extra_stress(data, gate, output)
    print("Separate migration entries", stress["results"], flush=True)
    faces = extra_faces(data, output)
    print("Separate Linux checks", faces["excluded_by_l2_and_means"], "of", faces["comparisons"])
    salida(output/"summary.json", dict(gate=main, extra_migrations=stress, extra_faces=faces))
    return code


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    raise SystemExit(run(**vars(parser.parse_args())))
