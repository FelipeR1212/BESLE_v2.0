"""Check the desktop ZIP and its separate comparison JSON for consistency.

SHA-256 links the comparison to three records. This is not an attestation
of the machine or an independent measurement of files kept on the desktop.
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
from zipfile import ZipFile

from acceptance import TOLERANCE, guide
from desktop_evidence import PIN, check, digest, run as desktop
from desktop_review import ARTIFACTS
from p2_face import AREA_REFERENCE_M, P2_LIMIT

SERIES = ('original', 'mitad', 'normal', 'profiles', 'archive')
SINGLES = ('Quick', 'P1A', 'P2A', 'P2B', 'pair')


def measure(x):
    check(type(x) in (int, float) and math.isfinite(x) and x >= 0, 'Expected a finite nonnegative measure')
    return x


def status(ok):
    return 'passed' if ok else 'failed'


def check_pair(key, r):
    count = 200 if key in SERIES else 1
    points = 1440 if key in (*SERIES, 'Quick') else 576
    tokens = count*(15+19*points+5*(points//3))
    check(r['files'] == count and r['tokens'] == tokens and type(r['violations']) is int and
          0 <= r['violations'] <= tokens, 'Invalid comparison counts')
    limit = TOLERANCE['max_relative_l2']
    check(r['status'] == status(not r['violations'] and measure(r['relative_l2_error']) <= limit),
          'Inconsistent comparison status')
    failed = {}
    for step in r['failed_steps']:
        i, n = step['step'], step['violations']
        check(type(i) is int and 1 <= i <= count and i not in failed and
              type(n) is int and 0 <= n <= tokens//count and
              (measure(step['relative_l2_error']) > limit or n), 'Invalid failing step')
        failed[i] = n
    check(sum(failed.values()) == r['violations'] and (failed or r['status'] == 'passed'),
          'Missing failing steps')
    widths = {'POINTS':3,'Disp':3,'Sigma_ij':6,'Epsilon_ij':6,'sigma_VM':1}
    examples = set()
    for item in r['examples']:
        step, field, row, col = [item[k] for k in ('step','field','row','component')]
        identifier = (step, field, row, col)
        check(all(type(k) is int for k in (row, col, step)) and 1 <= row <= points and
              1 <= col <= widths[field] and failed.get(step, 0) > 0 and identifier not in examples,
              'Invalid field location')
        failed[step] -= 1
        examples.add(identifier)
        a, b = item['reference'], item['measured']
        radius = TOLERANCE['atol'] + TOLERANCE['rtol']*abs(a)
        check(math.isfinite(a) and math.isfinite(b) and item['limit'] == radius and abs(b-a) > radius,
              'Invalid violation')
    check(len(examples) == min(100, r['violations']), 'Missing violation examples')


def bind(report, host, binding):
    target = guide(0.)
    check(report['schema'] == 1 and report['version'] == PIN['commit'] and
          report['binding'] == binding and report['desktop'] is host['desktop'] and
          report['scope'] == ('windows11-x64' if host['desktop'] else 'server') and
          report['verified_files'] == 604, 'Wrong host or comparison belongs to a different run')
    check(report['references'] == {k:ARTIFACTS[k] for k in ('server1','candidate','archive')} and
          report['tolerances'] == TOLERANCE and report['targets'] == {
              'sample':dict(target=target['target_m'], limit=target['limit']),
              'area':dict(target=AREA_REFERENCE_M, limit=P2_LIMIT)}, 'Changed references or limits')
    pairs = report['pairs']
    check(set(pairs) == set(SERIES+SINGLES), 'Incomplete comparison set')
    for key, row in pairs.items():
        check_pair(key, row)
    p2 = report['faces']
    check(set(p2) == {'P2A','P2B'}, 'Missing P2 case')
    for name, logged in zip(('P2A','P2B'), host['p2_um']):
        f = p2[name]
        check([f[k] for k in ('samples','vertices','triangles','clamped')] == [144,25,32,144] and
              abs(measure(f['sample_um'])-logged)<1.e-9 and measure(f['maximum_um'])>=f['sample_um'] and
              guide(f['sample_um']*1.e-6)['status'] == f['guide'] and
              status(abs(measure(f['area_um'])*1.e-6/AREA_REFERENCE_M-1)<=P2_LIMIT) == f['area'],
              'Inconsistent P2 measurements')
    check(all(v['guide']=='passed' for v in p2.values()) == host['p2_guide_pass'], 'Historical P2 flag')
    load = report['load']
    check(load['limit'] == 1.e-8, 'Displacement limit changed')
    current = (all(v['status']=='passed' for k,v in pairs.items() if k!='archive') and
               all(v['area']=='passed' for v in p2.values()) and
               max(measure(load[k]) for k in ('mitad','normal')) <= load['limit'])
    return dict(scope=host['scope'], desktop=host['desktop'], files=604, consistent=True,
                local_reference=status(current), historical_p0=pairs['archive']['status'],
                historical_p2=status(host['p2_guide_pass']), full_gate_evaluated=False)


def run(path, comparison, hosted=False):
    host = desktop(path, hosted)
    check(comparison.stat().st_size < 2*1024**2, 'Unexpected comparison size')
    prefix = 'desktop-evidence/' if hosted else ''
    with ZipFile(path) as z:
        binding = {k:digest(z.read(prefix+name)) for k,name in (
            ('estado','estado.json'),('validation','validation.json'),('inventory','antes.csv'))}
    return bind(json.loads(comparison.read_bytes()), host, binding)


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('path', type=Path)
    p.add_argument('comparison', type=Path)
    p.add_argument('--hosted', action='store_true')
    result = run(**vars(p.parse_args()))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(int(any(result[k] != 'passed' for k in ('local_reference','historical_p0','historical_p2'))))
