from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from zipfile import ZipFile

from audit_e945c4c.lectura import fichero
from p0_runtime_check import (DLLS, NAMES, PRODUCTS, REQUIRED, check_ranks, comparisons, cpu_pairs, designs,
                              get_series, libraries, read_step, stress_intervals)
from replay_109 import pins, unpack


class TrialTests(TestCase):
    def test_each_dependency_varies_alone_in_both_directions(self):
        inventory = {p: {k:p for k in [*DLLS, 'libopenblas.dll', 'besle.exe']} for p in PRODUCTS}
        for product in PRODUCTS:
            plan = list(designs(product))
            self.assertEqual(len(plan), 7)
            for i, name in enumerate(DLLS):
                label, exe, bundle, changed, legacy = plan[i+1]
                target = libraries(inventory, exe, bundle, changed)
                self.assertEqual([k for k in target if target[k] != product], [name])
                self.assertFalse(legacy)
        for name, exe, bundle, changed, legacy in designs('paired'):
            mixed = libraries(inventory, exe, bundle, changed)
            self.assertEqual(mixed.pop('besle.exe'), 'now' if legacy else name.split('-')[0])
            self.assertEqual(set(mixed.values()), {bundle})

    def test_comparison_design(self):
        plan = list(comparisons())
        pairs = {(a, b) for _, a, b in plan}
        self.assertEqual(len(pairs), len(plan))
        self.assertEqual(plan[0], ('gate', 'archive', 'candidate'))
        self.assertEqual(len({k for p in pairs for k in p}), 22)
        self.assertEqual(sum(kind == 'single DLL' for kind, _, _ in plan), 10)
        self.assertEqual(sum(kind == 'whole bundle' for kind, _, _ in plan), 5)

    def test_cpu_pairs_keep_executable_and_dispatch_matched(self):
        contrasts = list(cpu_pairs())
        self.assertEqual(len(contrasts), 12)
        for group, left, right in contrasts:
            _, host, engine, mode = left.split('/')
            self.assertTrue(group.endswith(mode))
            if right.startswith('previous/'):
                self.assertNotEqual(host, right.split('/')[1])
                self.assertTrue(right.endswith('/'+engine+'/'+mode))
            elif mode == 'native':
                self.assertEqual(right, 'paired/'+engine+'-'+engine)
            else:
                self.assertEqual(right, engine+'/base')

    def test_separated_intervals_do_not_multiply_rows_across_hosts(self):
        plan = list(cpu_pairs())
        rows = [dict(pair=a+' vs '+b, step=1, row=867, component='22', reference=0.,
                     measured=(3.e-9 if i < 2 else 1.2e-9)) for i, (_,a,b) in enumerate(plan)]
        result = stress_intervals(rows, plan)
        self.assertEqual(sum(r['disjoint'] for r in rows), 2)
        self.assertEqual(result['host_groups']['past/native']['positions'], [(1,867,'22')])
        self.assertEqual(result['host_groups']['now/native']['count'], 0)
        with self.assertRaisesRegex(ValueError, 'Incomplete three-host'):
            stress_intervals([], plan[:-1])

    def test_detect_wrong_dll_rank_and_path(self):
        loaded = sorted(REQUIRED)
        paths = [('C:/Windows/System32/' if n == 'msmpi.dll' else 'D:/work/rt-scratch/base/') + n
                 for n in loaded]
        trace = dict(rank_modules={'77': paths, '82': paths.copy()}, exit=0,
                     modules={p:dict(name=n, sha256='original') for p,n in zip(paths, loaded)})
        target = dict.fromkeys(loaded, 'original')
        check_ranks(trace, target, loaded, 'base')
        with self.assertRaisesRegex(ValueError, 'Wrong loaded'):
            check_ranks(trace, target, loaded, 'other')
        with self.assertRaisesRegex(ValueError, 'Wrong loaded'):
            check_ranks(trace, {**target, 'msmpi.dll':'other'}, loaded, 'base')
        trace['rank_modules']['82'].pop()
        with self.assertRaisesRegex(ValueError, 'Incomplete rank'):
            check_ranks(trace, target, loaded, 'base')
        del trace['rank_modules']['82']
        with self.assertRaisesRegex(ValueError, 'MPI'):
            check_ranks(trace, target, loaded, 'base')

    def test_reused_series_requires_every_hash(self):
        with TemporaryDirectory() as tmp, ZipFile(Path(tmp)/'fixture.zip','w') as z:
            hashes = dict.fromkeys(NAMES, 'a')
            for name in NAMES:
                z.writestr('base/Results/'+name, 'bytes')
            original = get_series(z, 'base', dict(duplicate=None, hashes=hashes), {})
            seen = {'base':original}
            row = dict(duplicate='base', hashes=hashes.copy())
            self.assertIs(get_series(z, 'other', row, seen), original)
            row['hashes'][NAMES[-1]] = 'different'
            with self.assertRaisesRegex(ValueError, 'Unverified'):
                get_series(z, 'other', row, seen)
            del row['hashes'][NAMES[-1]]
            with self.assertRaisesRegex(ValueError, 'Incomplete'):
                get_series(z, 'other', row, seen)
            z.writestr('other/Results/'+NAMES[0], 'bytes')
            with self.assertRaisesRegex(ValueError, 'Extra VTKs'):
                get_series(z, 'other', dict(duplicate='base', hashes=hashes), seen)

    def test_invalid_source_hash_is_rejected_before_reading_fields(self):
        with TemporaryDirectory() as tmp, ZipFile(Path(tmp)/'fixture.zip','w') as z:
            z.writestr(NAMES[0], 'not a VTK')
            with self.assertRaisesRegex(ValueError, 'Output checksum'):
                read_step({'wrong':(z, '', {NAMES[0]:'wrong'})}, 1)

    def test_replay_pins_and_archive_check(self):
        self.assertEqual(set(pins()), {'archive', 'candidate', 'solver-linux', 'solver-windows',
                                       'general-linux', 'general-windows'})
        with TemporaryDirectory() as tmp:
            zpath = Path(tmp)/'bad.zip'
            with ZipFile(zpath,'w') as z:
                z.writestr('../outside','wrong')
            with self.assertRaisesRegex(ValueError, 'Wrong archive'):
                unpack(zpath, '123', Path(tmp)/'data')
            with self.assertRaisesRegex(ValueError, 'outside'):
                unpack(zpath, fichero(zpath), Path(tmp)/'data')
            self.assertFalse((Path(tmp)/'outside').exists())
