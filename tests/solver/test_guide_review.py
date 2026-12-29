"""Controls on synthetic data for the offline review of the two installers."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from guide_pair import BUILDS
from guide_review import PAIRS, TRIAL, check_saved, material, pair_hosts, planes, read_manifest
from guide_shear import FIELDS, bridge, collect, constitutive, localize, nodal, overall, solve_local


class Recovery(TestCase):
    def setUp(self):
        self.a = np.eye(15)[None, :, :]
        self.a[:, :6] = constitutive(1.)
        self.b = np.zeros((1, 15, 3))
        self.b[:, 9] = .001

    def test_tensor_shear_and_von_mises(self):
        for scale, expected in ((.5, 50.), (1., 100.)):
            x, err = solve_local(self.a, self.b, scale)
            self.assertLessEqual(err, 1.e-13)
            fields = nodal(x, np.eye(3), np.arange(3))
            np.testing.assert_allclose(fields['Sigma_ij'][:, 3], expected)
            np.testing.assert_allclose(fields['Epsilon_ij'][:, 3], .0005)
            np.testing.assert_allclose(fields['sigma_VM'], np.sqrt(3.)*expected)
            np.testing.assert_allclose(material(fields, scale), 0., atol=1.e-13)
            np.testing.assert_allclose(abs(material(fields, 1.5-scale)[:, 3]), 50.)
        np.testing.assert_array_equal(self.a[0, :6], constitutive(1.))

    def test_reject_other_material_or_forcing(self):
        self.a[0, 0, 6] *= .5
        with self.assertRaises(ValueError):
            solve_local(self.a, self.b, 1.)
        self.a[0, :6] = constitutive(1.)
        self.b[0, 1, 1] = .1
        with self.assertRaises(ValueError):
            solve_local(self.a, self.b, .5)
        with self.assertRaises(ValueError):
            constitutive(2.)

    def test_residual_mask_is_not_a_subset(self):
        a = np.array([0., 0., 0., 1.])
        b = np.array([1., -2., 0., 1.])
        c = bridge(a, b, a, np.array([1., 2., 3., 1.]))
        self.assertEqual([c[k] for k in ('original','remaining','common','additional')], [2, 2, 1, 1])
        self.assertEqual(c['residual_sq'], 25)
        with self.assertRaises(ValueError):
            bridge(a, b, a, b[:1])
        with self.assertRaises(ValueError):
            bridge(a, b, a, b*np.nan)

    def test_location_preserves_delta_sign_and_row(self):
        a, b = [nodal(solve_local(self.a, self.b, k)[0], np.eye(3), np.arange(3)) for k in (.5, 1.)]
        old = deepcopy(a)
        old['Sigma_ij'][1, 3] += 1.
        tables = {'locations': []}
        localize(old, b, a, b, np.arange(3), {}, tables)
        row, = tables['locations']
        self.assertEqual((row['row'], row['component']), (2, 4))
        self.assertAlmostEqual(row['residual_mpa'], -1.)
        self.assertAlmostEqual(row['published_half_error_mpa'], 1.)

    def test_structure_and_unmodeled_fields_stay_in_whole_norm(self):
        a = {k: np.array([1.]) for k in (*FIELDS, 'Disp', 'CELLS', 'CELL_TYPES', 'cabeceras')}
        b = dict(a, Disp=np.array([3.]), Sigma_ij=np.array([4.]))
        change = {k: bridge(a[k], b[k], a[k], b[k]) for k in FIELDS}
        row = overall(a, b, change)
        self.assertEqual((row['reference_sq'], row['observed_sq'], row['residual_sq']), (7., 13., 4.))
        self.assertEqual((row['original'], row['remaining']), (2, 1))
        with self.assertRaises(ValueError):
            overall(a, dict(b, CELLS=np.array([2.])), change)
        series = [dict(system='s', ranks=2, field='all', step=i, **row) for i in range(1, 201)]
        self.assertAlmostEqual(collect(series)[0]['residual_l2'], np.sqrt(4./7.))
        with self.assertRaises(ValueError):
            collect(series[1:]+[series[-1]])


class Pair(TestCase):
    def test_planes_use_the_undeformed_mesh(self):
        xyz = np.zeros((576, 3))
        xyz[:, 0] = np.repeat(np.arange(5)/400, [144, 96, 96, 96, 144])
        d = np.zeros_like(xyz)
        d[105] = 2.e-7
        left = dict(POINTS=xyz+d, Disp=d)
        right = dict(POINTS=xyz, Disp=np.zeros_like(xyz))
        rows = planes(left, right)
        self.assertEqual([r['violations'] for r in rows], [3, 0, 0, 0, 0])
        self.assertEqual(rows[0]['rows_with_excess'], 1)
        with self.assertRaises(ValueError):
            planes(left, dict(right, POINTS=xyz[::-1]))

    def test_host_pair_and_package_identity(self):
        h = {}
        for k, data in BUILDS.items():
            h[k] = dict(commit=TRIAL, system='Windows', mpi=1, msmpi=2, msmpi_version=3, cpu='c',
                        **{label: dict(sha256=d) for label, d in zip(('setup','binary','launcher'), data[2:])})
        self.assertEqual(pair_hosts(h), 'c')
        for k, v in [('cpu', 'other'), ('binary', dict(sha256='00')), ('commit', 'unknown')]:
            with self.assertRaises(ValueError):
                pair_hosts(dict(h, published={**h['published'], k:v}))

    def test_manifest_rejects_aliases_and_different_hashes(self):
        good = {n: dict(name=f'{i}-guide-pair-{n}.zip', sha256=h) for n, (i, h) in PAIRS.items()}
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'manifest.json'
            path.write_text(json.dumps(good))
            self.assertEqual(read_manifest(path), good)
            for value in [good['2'], dict(good['8'], name='../'+good['8']['name']),
                          dict(good['8'], sha256='a'*64), dict(good['8'], run=42)]:
                path.write_text(json.dumps({**good, '8':value}))
                with self.assertRaises(ValueError):
                    read_manifest(path)

    def test_comparator_disagreement(self):
        saved = dict(status='failed', tokens=123, files=1, violations=1)
        row = dict(saved, relative_l2=1.e-12)
        saved.update(relative_l2_error=1.e-12, structural_errors=[])
        check_saved(row, saved)
        for key, val in [('status','passed'), ('tokens',124), ('violations',0), ('relative_l2',1.1e-12)]:
            with self.assertRaises(ValueError):
                check_saved({**row, key:val}, saved)
