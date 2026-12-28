"""Synthetic checks for module isolation, signed changes and matching locations."""
from fractions import Fraction
from unittest import TestCase

import numpy as np

from p0_module_check import (BUILDS, LABELS, MODULE, check_flags, check_objects, checksum_list,
                             constitutive, contrasts, material_change, overlap, path_names, signed_terms)


class ModuleTests(TestCase):
    def test_unique_paths_do_not_mix_hosts(self):
        pairs = list(contrasts())
        self.assertEqual(len(pairs), 61)
        self.assertEqual(len(set(pairs)), 61)
        for group in ('past', 'now'):
            seq = path_names(group)
            self.assertEqual(seq[1:-1], [group+'/'+name for name in LABELS])
            self.assertTrue(set(zip(seq,seq[1:])).issubset(set(pairs)))
        self.assertEqual(pairs[0], ('archive','candidate'))

    def test_last_arithmetic_flag_wins(self):
        flags = '-O3 -ffast-math -fno-fast-math -ffp-contract=off'
        self.assertEqual(check_flags(flags, False, True), 'strict')
        self.assertEqual(check_flags(flags+' -ffast-math', True, True), 'fast')
        for tail in (' -ffast-math',' -O0',' -ffp-contract=fast'):
            with self.assertRaises(ValueError):
                check_flags(flags+tail,False,True)

    def test_wrong_object_or_duplicate_inventory(self):
        obj = {k:{MODULE:k, 'DRM.f90':'same'} for k in BUILDS}
        check_objects(obj)
        obj['current']['DRM.f90'] = 'changed'
        with self.assertRaisesRegex(ValueError,'Changed objects'):
            check_objects(obj)
        a = b'0'*64 + b' *Response_S_S.f90.obj\r\n'
        self.assertEqual(checksum_list(a), {MODULE+'.obj':'0'*64})
        with self.assertRaisesRegex(ValueError,'duplicate'):
            checksum_list(a+a)

    def test_exact_difference_with_cancellation(self):
        seq = [1., 1.e19, 0., 21., 2., -2., .03, .001]
        terms = signed_terms(seq)
        self.assertEqual(sum(terms.values()),Fraction(.001)-1)
        self.assertEqual(terms['local_method'],-4)
        with self.assertRaises(ValueError):
            signed_terms(seq[:-1])

    def test_distinct_constitutive_contributions(self):
        for label, change, step in [('combined', 1.5, .75), ('strain', 2., 1.75),
                                    ('residual', 2., .25), ('both', 3., 1.5)]:
            term = material_change(0., change, 0., step, 1., 1.)
            self.assertEqual(term['category'],label)
            self.assertEqual(term['strain_term_MPa']+term['residual_term_MPa'],change)
        self.assertFalse(material_change(0.,2.,0.,4.,1.,1.)['same_sign'])
        self.assertEqual(material_change(0.,2.,0.,1.,1.,1.)['category'],'combined')
        with self.assertRaises(ValueError):
            material_change(0.,1.,0.,.75,1.,1.)

    def test_equal_counts_at_different_positions(self):
        x = {(1,867,'22'),(1,939,'22'),(1,987,'22')}
        y = {(1,867,'22'),(1,939,'33'),(2,987,'22')}
        self.assertEqual(overlap(x,y),dict(shared=1,missing=2,extra=2))

    def test_shear_tensor_scale_and_residual(self):
        eps = np.ones((2,6))*1.e-6
        sig = 200000.*eps
        sig[1,3] += 5.e-7
        result = constitutive(dict(Sigma_ij=sig,Epsilon_ij=eps), 200000.*np.eye(6))
        self.assertEqual((result['row'],result['component'],result['over'],result['count']),(2,'23',1,12))
