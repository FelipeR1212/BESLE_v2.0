"""Independent checks on the archive reader and the 200-step totals."""
from copy import deepcopy
from unittest import TestCase

import numpy as np

from strict_history import detect, spread
from strict_witness import ARCHIVE, gap, stresses, widest
from strict_review import (CASES, COMMIT, FIELDS, SERIES, STOCK, SYSTEMS, check_metrics, measure,
                           plan, PREVIOUS, reference_pairs, stress_terms, summarize, validate_manifest)


class SeriesTests(TestCase):
    def test_witness_uses_both_radii(self):
        self.assertEqual(ARCHIVE['sha256'],PREVIOUS['archive']['sha256'])
        self.assertLess(gap(0.,1.5e-9),0.)
        self.assertGreater(gap(0.,3.e-9),0.)
        with self.assertRaises(ValueError):
            gap(float('nan'),0.)
        read = lambda k,i: [[0.,0. if k=='a' else i*1.e-10]]
        r = widest('a','b',read)
        self.assertEqual((r['step'],r['row'],r['tensor']),(79,1,'22'))
        with self.assertRaises(ValueError):
            widest('a','a',read)

    def test_witness_requires_a_complete_raw_stress_field(self):
        header=b'Sigma_ij 6 1440 double\n'
        row=b'0.0 0.0 0.0 1.0 2.0 3.0\n'
        end=b'sigma_VM 1 1440 double\n'
        raw=header+row*1440+end
        self.assertEqual(stresses(raw)[-1][-1],3.)
        for changed in (raw.replace(row,b'',1),raw.replace(b'1.0',b'nan',1),
                        raw.replace(row,b'1 2 3\n',1),header+raw):
            with self.assertRaises(ValueError):
                stresses(changed)

    def test_complete_pair_sets(self):
        comparisons = plan()
        self.assertEqual(len(comparisons), len(set(comparisons)))
        for kind, profile in [('replay','replay'), ('direct','current')]:
            self.assertEqual({(a,b) for k,a,b in comparisons if k==kind},
                {((s,c,'reference'),(s,c,profile)) for s in SYSTEMS for c in CASES})
        self.assertEqual(sum(k=='platform' for k,a,b in comparisons), 9)
        self.assertEqual(sum(k=='dispatch' for k,a,b in comparisons), 6)
        self.assertEqual(sum(k=='installed' for k,a,b in comparisons), 4)
        self.assertEqual(sum(k=='earlier-installer' for k,a,b in comparisons), 12)
        self.assertEqual(sum(k=='package-control' for k,a,b in comparisons), 1)
        self.assertFalse(any(a[1]=='legacy' or b[1]=='legacy' for k,a,b in comparisons if a[0]=='package'))

    def test_historical_pairs_cover_every_combination_once(self):
        selected=reference_pairs([dict(left='/'.join(a),right='/'.join(b)) for _,a,b in plan()])
        self.assertEqual(len(selected),10)
        for incomplete in (selected[:-1],selected+[selected[-1]],selected[:-1]+[selected[0]]):
            with self.assertRaises(ValueError):
                reference_pairs(incomplete)

    def test_threshold_and_constitutive_terms_are_separate(self):
        def fields(s,e):
            return dict(Sigma_ij=np.array([[s]]), Epsilon_ij=np.array([[e]]))
        for s,e,term in [(2.e-9,0.,'residual'),(2.e-9,1.e-14,'strain'),
                         (1.5e-9,4.e-15,'neither'),(5.e-9,1.e-14,'strain+residual')]:
            r=stress_terms(fields(0.,0.),fields(s,e),0,0)
            self.assertEqual(r['exceeds_alone'],term)
            self.assertAlmostEqual((r['strain_term_mpa']+r['residual_change_mpa'])/s,1.)

    def test_history_honors_missing_or_contradictory_kernel_evidence(self):
        self.assertEqual(detect('Core: Zen\nCore: Zen'), 'Zen')
        self.assertEqual(detect('',True),'unrecorded')
        for log,optional in [('',False),('Core: Zen',True),('Core: Zen\nCore: Cooperlake',True)]:
            with self.assertRaises(ValueError):
                detect(log,optional)

    def test_intersection_requires_all_references(self):
        a,b,c = [np.array([x,2.]) for x in (0.,1.5e-9,3.e-9)]
        self.assertEqual(spread([a,b])['empty_intersections'],0)
        self.assertEqual(spread([b,c])['empty_intersections'],0)
        self.assertEqual(spread([a,b,c]),dict(max_range_mpa=3.e-9,empty_intersections=1))
        with self.assertRaises(ValueError):
            spread([a,b[0:1]])

    def test_input_identity(self):
        spec = {}
        for s in SYSTEMS:
            for batch, name, run in [('solver','solver-'+s,STOCK), ('series','strict-series-'+s.capitalize(),SERIES)]:
                spec[batch+'-'+s] = dict(name='100-'+name+'.zip', sha256='a'*64, commit=COMMIT, run=run)
        validate_manifest(spec)
        for key, value in [('name','../100-solver-linux.zip'), ('sha256','b'*63), ('commit','x'),('run',0)]:
            changed = deepcopy(spec)
            changed['solver-linux'][key] = value
            with self.assertRaises(ValueError):
                validate_manifest(changed)
        del spec['series-windows']
        with self.assertRaises(ValueError):
            validate_manifest(spec)

    def test_series_l2_uses_sums_before_division(self):
        rows = [dict(step=i, reference_sq=1., difference_sq=0., status='passed', disjoint=0, sites=0,
                     violations=0, identical=True, **{k:0 for k in FIELDS}) for i in range(1,201)]
        rows[1].update(difference_sq=4.e-20, identical=False, status='failed')
        row = summarize(rows)
        self.assertAlmostEqual(row['relative_l2']/1.e-10, 2/np.sqrt(200))
        self.assertEqual((row['status'],row['passed_steps']),('passed',199))
        rows[1].update(violations=1,sites=1,Sigma_ij=1)
        row = summarize(rows)
        self.assertEqual((row['status'],row['violations'],row['first_violations']),('failed',1,0))
        with self.assertRaises(ValueError):
            summarize(rows[1:]+[rows[-1]])
        rows[1]['Sigma_ij']=0
        with self.assertRaises(ValueError):
            summarize(rows)

    def test_error_at_a_repeated_vertex_is_not_counted_once(self):
        v = {name:np.zeros((1440, cols)) for name,cols in
             [('POINTS',3), ('Disp',3), ('Sigma_ij',6), ('Epsilon_ij',6), ('sigma_VM',1)]}
        v['cabeceras'] = np.ones((15,1))
        v['CELLS'],v['CELL_TYPES'] = np.ones((480,4)),np.ones((480,1))
        other = deepcopy(v)
        other['Sigma_ij'][0:3,1] = 4.e-9
        records = []
        r = measure(v,other,v['POINTS'],np.arange(1440)//3,records,'test',1)
        self.assertEqual((r['sites'],r['disjoint'],r['violations']), (1,3,3))
        self.assertEqual(records[0]['rows'],'1 2 3')
        self.assertGreater(records[0]['gap_lower_bound'],0.)
        other['Sigma_ij'][1,1] = 5.e-9
        with self.assertRaises(ValueError):
            measure(v,other,v['POINTS'],np.arange(1440)//3,[],'bad',1)

    def test_report_must_include_all_steps_and_all_values(self):
        row = dict(status='failed', relative_l2=1.e-12, violations=3)
        good = dict(files=200, tokens=5955000, status='failed', relative_l2_error=1.e-12, violations=3)
        check_metrics(good,row,200)
        for k,v in [('tokens',29775), ('files',199), ('violations',0), ('relative_l2_error',0.),
                    ('structural_errors',['different mesh']), ('status','passed')]:
            with self.assertRaises(ValueError):
                check_metrics({**good,k:v},row,200)
