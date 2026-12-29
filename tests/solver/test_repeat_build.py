"""Build, evidence and browser regression controls. No original archives needed."""
import gzip
import unittest

from desktop_portability import nt_header, windows_hash
from repeat_build import FORCED, MESH, compare_results, decisions, index, positions
from repeat_kernels import analyze
from replay_109 import replay
from test_p2_sampling import vtk


class RepeatTests(unittest.TestCase):
    def test_header_is_the_only_change(self):
        raw = bytearray(gzip.compress(b'sample', compresslevel=6, mtime=0))
        raw[9] = 3
        other = nt_header(bytes(raw))
        self.assertEqual([i for i in range(len(raw)) if raw[i] != other[i]], [9])
        self.assertEqual(other[9], 10)
        self.assertEqual(gzip.decompress(other), b'sample')
        with self.assertRaises(ValueError):
            nt_header(other)
        with self.assertRaises(ValueError):
            windows_hash(b'not the original')

    def test_timestamp_only_in_launcher(self):
        name = 'launcher/project with spaces/history/20261227-072625/Results/Results.vtk'
        later = name.replace('20261227', '20261229')
        self.assertEqual(index([name]).keys(), index([later]).keys())
        with self.assertRaises(ValueError):
            index([name, later])
        self.assertEqual(len(index(['other/'+name, 'other/'+later])), 2)

    def test_compare_structural_and_numerical_controls(self):
        a = vtk()
        check = compare_results(a, a, 'Results.vtk')
        self.assertEqual(check['tokens'], 11919)
        self.assertEqual(check['status'], 'passed')
        altered = compare_results(a, vtk(change=True), 'Results.vtk')
        self.assertEqual(altered['status'], 'failed')
        self.assertEqual(altered['violations'], 1)
        with self.assertRaises(ValueError):
            compare_results(a, vtk(corrupt=True), 'Results.vtk')
        with self.assertRaises(ValueError):
            compare_results(a, b'different', MESH)

    def test_missing_is_never_a_pass(self):
        row = compare_results(b'x', None, FORCED)
        self.assertEqual(row['status'], 'missing')
        self.assertIsNone(row['violations'])
        with self.assertRaises(ValueError):
            compare_results(b'x', None, 'Results.vtk')

    def test_repeated_rows_are_separate_sites(self):
        example = dict(comparison='P0', rows=[2,3], field='Sigma_ij', step=13,
                       reference=0., candidate=.02, component=2)
        self.assertEqual(len(positions([example])), 2)
        with self.assertRaises(ValueError):
            positions([example, example])

    def test_same_verdict_can_change_value(self):
        baseline = {'a':dict(status='failed',violations=3), 'b':dict(status='passed')}
        changed = {'a':dict(status='failed',violations=4), 'b':dict(status='passed')}
        result = decisions(baseline, changed)
        self.assertEqual(result['value_changes'], ['a'])
        self.assertEqual(result['status_changes'], [])
        with self.assertRaises(ValueError):
            decisions(baseline, {'a':baseline['a']})

    def test_incomplete_replay(self):
        with self.assertRaises(ValueError):
            replay(None, None, {})

    def test_incomplete_host_matrix(self):
        with self.assertRaises(ValueError):
            analyze({}, None)


if __name__ == '__main__':
    unittest.main()
