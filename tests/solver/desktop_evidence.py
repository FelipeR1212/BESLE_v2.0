"""Check a local Resultado_BESLE.zip or the evidence in a server rehearsal.

Checks internal consistency only. No execution, uploads or extraction.
The historical P0/P2 acceptance checks remain separate.
"""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

PIN = json.loads(Path(__file__).with_name('desktop-package.json').read_text())
CHECKS = ['pinned_package', 'installed_and_shortcuts', 'quick_and_reference_cases',
          'original', 'mitad', 'normal', 'history_400_vtk', 'reconfigured_generators',
          'removed_only_test_install', 'projects_preserved']
HALF = 'd48ca3a24702bdf5378b56ffb375f1cebe861d0c69dfb36954c9020168c33221'
FULL = 'e953b76c9ee4598e14ba81e96545cc3129051d2a6a1ba0e04acbd3dd6b4bf6cd'
MODES = ('original', 'mitad', 'normal')


def check(ok, name):
    if not ok:
        raise ValueError(name)


def digest(raw):
    return sha256(raw).hexdigest()


def hash_field(value):
    check(isinstance(value, str) and re.fullmatch('[0-9A-Fa-f]{64}', value), 'Invalid digest')
    return value.lower()


def csv_rows(raw):
    return list(csv.DictReader(StringIO(raw.decode('utf-8-sig'), newline='')))


def inventory(before, after, n):
    check(before == after, 'Inventory changed')
    items = {}
    for r in csv_rows(before):
        path = r['relative'].replace('\\', '/').lower()
        check(not path.startswith('/') and '..' not in path.split('/') and ':' not in path and
              path not in items and int(r['bytes']) >= 0, 'Unsafe or duplicate inventory entry')
        items[path] = hash_field(r['sha256'])
    check(len(items) == n and n >= 600, 'Incomplete inventory')
    return items


def target(s, v, hosted):
    check(s['hosted_test'] is hosted and s['desktop_verified'] is (not hosted) and
          s['windows11_native_x64'] is (not hosted) and v['windows11_native_x64'] is (not hosted)
          and v['windows11_client'] is (not hosted), 'Inconsistent desktop and server evidence')
    check(s['architecture'] == 9 and s['ps64'] is True and v['architecture'] == 'x64' and
          v['powershell_64bit'] is True and s['os'] == v['os'] and s['build'] == v['build'] and
          s['cpu'].strip() == v['cpu_model'].strip(), 'Platform mismatch')
    if hosted:
        check(s['product_type'] == 3 and s['status'] == 'server_test_passed' and
              'shortcut_confirmation' not in s and s['checks'] == CHECKS, 'Incomplete hosted evidence')
    else:
        check(s['product_type'] == 1 and int(s['build']) >= 22000 and
              s['status'] == 'windows11_desktop_test_passed' and
              s.get('shortcut_confirmation') == 'user_confirmed' and
              s['checks'] == CHECKS[:2] + ['interactive_shortcuts'] + CHECKS[2:], 'Incomplete desktop evidence')


def profile(r, mode, transient=False):
    check(r['profile'] == mode and r['mpi_processes'] == 2 and r['frontal_lu'] is False and
          r['executable_sha256'] == PIN['binary'] and r['openblas_sha256'] == PIN['openblas'] and
          len(r['observed_kernels']) == 1 and r['observed_kernels'][0], 'Bad numerical profile')
    if transient:
        check(r['stress_recovery'] == 'balanced' and r['drm_ordered_solves'] == r['drm_mass_solves'] == 10,
              'Unexpected P0 method')
    if mode == 'Reproducible':
        check(r['observed_kernels'] == ['Sandybridge'], 'Incorrect fixed kernel')


def regression(s, v, items):
    check(s['package'] == PIN and v['commit'] == PIN['commit'] and v['status'] == 'regression_passed'
          and v['checked_files'] == 383 and v['binary_sha256'] == PIN['binary'] and
          v['openblas_sha256'] == PIN['openblas'] and s['p0_archive_checked'] is False, 'Wrong installed build')
    check(set(v['cases']) == {'Quick', 'P1A', 'P2A', 'P2B'}, 'Missing cube control')
    for name, c in v['cases'].items():
        profile(c['numerical_profile'], 'Standard')
        check(math.isfinite(c['displacement_l2_m']) and c['displacement_l2_m'] > 0 and
              hash_field(c['sha256']) in items.values(), name + ' result missing')
        if name == 'Quick':
            continue
        check(c['points'] == 576, name + ' point count')
        if name == 'P1A':
            check(abs(c['mean_um']/5 - 1) <= .02, name)
        else:
            check(c['clamped'] == 144 and abs(c['mean_um']/4.854815 - 1) <= .005 and
                  c['guide_mean_pass'] is (abs(c['mean_um']/4.926 - 1) <= .005), name + ' guide check')
    a, b = (v['cases'][n] for n in ('P2A', 'P2B'))
    check(abs(a['mean_um'] - b['mean_um']) <= 1.e-8 and
          s['guide_p2_pass'] is (a['guide_mean_pass'] and b['guide_mean_pass']), 'P2 inconsistency')


def verify_manifest(rows, state):
    check([int(r['step']) for r in rows] == list(range(1, 201)), 'Unexpected step sequence')
    hashes = [hash_field(r['sha256']) for r in rows]
    check(len(set(hashes)) == 200 and hashes[0] == hash_field(state['first']) and
          hashes[-1] == hash_field(state['last']), 'Invalid VTK manifest')
    return hashes


def run(path, hosted=False):
    with ZipFile(path) as z:
        prefix = 'desktop-evidence/' if hosted else ''
        check(len(z.namelist()) == len(set(z.namelist())), 'Duplicate ZIP member')

        def read(name):
            entry = z.getinfo(prefix + name)
            check(entry.file_size <= 8*1024**2, 'Unexpected evidence size')
            return z.read(entry)

        s = json.loads(read('estado.json'))
        v = json.loads(read('validation.json'))
        target(s, v, hosted)
        check(s['files_before'] == s['files_after'], 'File counts differ')
        items = inventory(read('antes.csv'), read('despues.csv'), s['files_before'])
        regression(s, v, items)
        series = {}
        used = set()
        for key in MODES:
            d = s[key]
            config = read(key + '-used.nml')
            expected = FULL if key == 'original' else HALF
            check(digest(config) == hash_field(d['nml']) == expected, key + ' input')
            params = read(key + '-parameters.txt').decode('utf8', errors='replace')
            load = re.search(r'\bBOX_FACE_2\s*=\s*([^,]+)', params, re.I)
            check(load and float(load[1].upper().replace('D', 'E')) == d['load_pa'] ==
                  (1.e8 if key == 'original' else 5.e7) and
                  re.search(r'\bTIME_STEPS\s*=\s*200\b', params) and 'Steps scheduled: 200' in params,
                  key + ' wrong load or duration')
            pr = read(key + '-profile.json')
            check(d['steps'] == 200 and json.loads(pr) == d['profile'], key + ' profile')
            profile(d['profile'], 'Standard' if key == 'normal' else 'Reproducible', True)
            check(len(d['dlls']) == 2 and all(x['binary'] == PIN['binary'] and
                  x['openblas'] == PIN['openblas'] and x['msmpi'] == v['mpi_sha256'] for x in d['dlls']),
                  key + ' runtime')
            hashes = verify_manifest(csv_rows(read(key + '-vtk.csv')), d)
            candidates = [p.rsplit('/',2)[0] for p, value in items.items()
                          if p.endswith('/results/results_1.vtk') and value == hashes[0]
                          and ('/history/' in p) == (key != 'normal')]
            matches = []
            for root in candidates:
                checks = {'besle.log': hash_field(d['log']), 'besle-used.nml': expected,
                          'results/numerical-profile.json': digest(pr),
                          'results/run_parameters.txt': digest(read(key + '-parameters.txt'))}
                checks.update({f'results/results_{i}.vtk': h for i, h in enumerate(hashes, 1)})
                if all(items.get(root + '/' + name) == value for name, value in checks.items()):
                    matches.append(root)
            check(len(matches) == 1 and matches[0] not in used, key + ' history or inventory mismatch')
            used.add(matches[0])
            series[key] = dict(steps=len(hashes), load_pa=d['load_pa'], kernel=d['profile']['observed_kernels'][0])
        return dict(scope='server rehearsal' if hosted else 'desktop evidence', desktop=not hosted,
                    build=s['build'], os=s['os'], cpu=s['cpu'].strip(), preserved=len(items),
                    installed_files=v['checked_files'], p0=series, p0_archive_checked=False,
                    p2_guide_pass=s['guide_p2_pass'],
                    p2_um=[v['cases'][k]['mean_um'] for k in ('P2A', 'P2B')])


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path)
    parser.add_argument('--hosted', action='store_true', help='Expect server rehearsal data only')
    print(json.dumps(run(**vars(parser.parse_args())), indent=2, allow_nan=False))
