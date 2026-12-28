"""Synthetic counterexamples for desktop evidence and the P0 diagnostic."""
import unittest
from fractions import Fraction

import desktop_evidence as desk
from p0_installer_check import decomposition, plan, TERMS


def records(hosted):
    os_info = dict(os='Test', build='26200', windows11_native_x64=not hosted)
    s = dict(os_info, ps64=True, architecture=9, product_type=3 if hosted else 1, cpu='x',
             hosted_test=hosted, desktop_verified=not hosted, checks=desk.CHECKS.copy(),
             status='server_test_passed' if hosted else 'windows11_desktop_test_passed')
    v = dict(os_info, cpu_model='x', powershell_64bit=True, architecture='x64', windows11_client=not hosted)
    if not hosted:
        s['checks'].insert(2, 'interactive_shortcuts')
        s['shortcut_confirmation'] = 'user_confirmed'
    return s, v


class DesktopTests(unittest.TestCase):
    def test_rehearsal_never_grants_desktop(self):
        for server in (False, True):
            s, v = records(server)
            desk.target(s, v, server)
            with self.assertRaises(ValueError):
                desk.target(s, v, not server)

    def test_platform_fields_required(self):
        for field, value in [('build', '19045'), ('architecture', 12), ('ps64', False),
                             ('desktop_verified', False), ('product_type', 3), ('shortcut_confirmation', '')]:
            s, v = records(False)
            s[field] = value
            if field == 'build':
                v['build'] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                desk.target(s, v, False)

    def test_interactive_step_required(self):
        s, v = records(False)
        s['checks'].remove('interactive_shortcuts')
        with self.assertRaises(ValueError):
            desk.target(s, v, False)

    def test_manifest_checks_every_step(self):
        rows = [dict(step=k, sha256=f'{k:064x}') for k in range(1,201)]
        state = dict(first=rows[0]['sha256'], last=rows[-1]['sha256'])
        self.assertEqual(len(desk.verify_manifest(rows, state)), 200)
        for change in (rows[1:], rows[::-1], [*rows[:199], rows[0]],
                       [rows[0], dict(rows[1], sha256=state['first']), *rows[2:]]):
            with self.assertRaises(ValueError):
                desk.verify_manifest(change, state)

    def test_inventory_regressions(self):
        raw = ('relative,bytes,sha256\n' + ''.join(f'a/{k},23,{k:064x}\n' for k in range(600))).encode()
        self.assertEqual(len(desk.inventory(raw, raw, 600)), 600)
        bad = raw.replace(b'a/5,', b'a/4,')
        outside = raw.replace(b'a/3,', b'../3,')
        for a, b in ((raw, raw[:-1]), (bad,bad), (outside,outside)):
            with self.assertRaises(ValueError):
                desk.inventory(a, b, 600)

    def test_product_numerical_settings(self):
        p = dict(profile='Standard', mpi_processes=2, frontal_lu=False, stress_recovery='balanced',
                 executable_sha256=desk.PIN['binary'], openblas_sha256=desk.PIN['openblas'],
                 drm_ordered_solves=10, drm_mass_solves=10, observed_kernels=['Zen'])
        desk.profile(p, 'Standard', True)
        for k, x in [('stress_recovery','legacy'), ('drm_ordered_solves',0), ('mpi_processes',4),
                     ('executable_sha256','0'*64), ('openblas_sha256','0'*64)]:
            with self.assertRaises(ValueError):
                desk.profile(dict(p, **{k:x}), 'Standard', True)
        with self.assertRaises(ValueError):
            desk.profile(dict(p, profile='Reproducible'), 'Reproducible', True)


class P0Tests(unittest.TestCase):
    def test_two_exact_paths(self):
        values = {'archive': .25, 'past/native': .4, 'now/legacy': .45, 'now/stress': .13,
                  'now/mass': .12, 'now/native': .75, 'candidate': .625}
        terms = decomposition(values)
        self.assertEqual(terms['total'], Fraction(3,8))
        self.assertNotEqual(terms['stress_at_inverse'], terms['stress_at_ordered'])
        self.assertEqual(terms['stress_at_inverse'] + terms['mass_at_balanced'],
                         terms['mass_at_legacy'] + terms['stress_at_ordered'])

    def test_zero_changes(self):
        values = {k:.125 for pair in TERMS.values() for k in pair}
        self.assertTrue(all(t == 0 for t in decomposition(values).values()))

    def test_comparison_directions(self):
        pairs = plan()
        self.assertEqual(pairs[0], ('archive', 'candidate'))
        self.assertEqual(len(pairs), 67)
        self.assertNotIn(('candidate', 'archive'), pairs)
        for left, right in pairs:
            self.assertNotEqual(left, right)
            self.assertEqual(left.endswith('/original'), right.endswith('/original'))


if __name__ == '__main__':
    unittest.main()
