"""Pin a 200-step strict P0 reference at 50 MPa and compare current runs against it.

This reads archived projects only. It neither invokes BESLE nor selects a
kernel. A numerical comparison is distinct from verification of the pin.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

from p0_precision import geometry
from strict_project import LIMITS, check_project, compare, digest, require
from strict_review import NAMES, check_metrics, measure, read_vtk, summarize

FORMAT = 'BESLE P0 strict 50 MPa / 200 steps / 1'


def outside(path, *projects):
    output = path.resolve()
    require(not path.exists() and not path.is_symlink(), 'Output already exists')
    require(all(not output.is_relative_to(p.resolve()) for p in projects),
            'Write metadata outside the project directories')
    return output


def emit(path, data):
    raw = (json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+'\n').encode()
    with path.open('xb') as stream:
        stream.write(raw)
    return sha256(raw).hexdigest()


def snapshot(folder, mode):
    require(mode in ('reference','current'), 'Unsupported comparison mode')
    item = check_project(folder, 'auto-blas', mode, 200)
    if mode == 'current':
        settings = folder/'Results/run_parameters.txt'
        item['parameters'] = digest(settings)
    return item


def read_checked(folder, info, name, xyz):
    raw = (folder/'Results'/name).read_bytes()
    require(sha256(raw).hexdigest() == info['vtk'][name], 'Changed VTK '+name)
    return raw, read_vtk(raw, name, xyz)


def pin(reference, output):
    path = outside(output, reference)
    before = snapshot(reference, 'reference')
    xyz = geometry()[0]
    for name in NAMES:
        read_checked(reference, before, name, xyz)
    require(before == snapshot(reference,'reference'), 'Archive modified while pinning')
    return emit(path, dict(format=FORMAT, limits=LIMITS, reference=before))


def read_pin(path, expected):
    require(re.fullmatch('[0-9a-f]{64}',expected), 'Expected a lower-case SHA-256 digest')
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == expected, 'Pin digest differs')
    document = json.loads(raw)
    require(document['format'] == FORMAT and document['limits'] == LIMITS and
            document['reference']['profile'] == 'reference' and
            document['reference']['steps'] == 200 and
            set(document['reference']['vtk']) == set(NAMES), 'Wrong reference or limits')
    return document['reference']


def evaluate(path, expected, reference, current, output):
    dest = outside(output, reference, current)
    old = read_pin(path, expected)
    require(old == snapshot(reference,'reference'), 'Reference differs from the pinned archive')
    new = snapshot(current,'current')
    xyz, ids, _ = geometry()
    rows, details = [], []
    for i,name in enumerate(NAMES,1):
        previous, a = read_checked(reference, old, name, xyz)
        candidate, b = read_checked(current, new, name, xyz)
        row = measure(a,b,xyz,ids,details,'fixed P0',i)
        rows.append(dict(identical=previous==candidate,**row))
    total = summarize(rows)
    official = compare(reference/'Results',current/'Results',200)
    check_metrics(official,total,200)
    require(old == read_pin(path,expected) == snapshot(reference,'reference')
            and new == snapshot(current,'current'), 'Inputs changed during the comparison')
    report = dict(format=FORMAT, pin_sha256=expected, limits=LIMITS,
                  reference_kernel=old['kernel'], current_kernel=new['kernel'],
                  same_kernel=old['kernel']==new['kernel'], current=new,
                  numerical_status=total['status'], comparator=official, fields=total,
                  failing_steps=[r['step'] for r in rows if r['status']!='passed'],
                  locations=details)
    emit(dest,report)
    return report


def main():
    p = ArgumentParser(description=__doc__)
    tasks = p.add_subparsers(dest='command',required=True)
    freeze = tasks.add_parser('pin',help='Validate and pin a historical 200-step archive')
    freeze.add_argument('reference',type=Path)
    freeze.add_argument('output',type=Path)
    audit = tasks.add_parser('compare',help='Check the pin before comparing any new results')
    audit.add_argument('pin',type=Path)
    audit.add_argument('expected_sha256')
    for key in ('reference','current','output'):
        audit.add_argument(key,type=Path)
    args = p.parse_args()
    try:
        if args.command=='pin':
            print(pin(args.reference,args.output))
            return 0
        result = evaluate(args.pin,args.expected_sha256,args.reference,args.current,args.output)
        print(result['numerical_status'],result['reference_kernel'],result['current_kernel'],
              result['fields']['violations'],'component excesses')
        return 0 if result['numerical_status']=='passed' else 1
    except (OSError,ValueError,KeyError,TypeError,IndexError,subprocess.SubprocessError) as exc:
        print('Invalid or incomplete comparison',str(exc),file=sys.stderr)
        return 2


if __name__=='__main__':
    raise SystemExit(main())
