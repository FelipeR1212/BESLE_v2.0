"""Check endpoint sensitivity, project integrity and forced-kernel evidence."""
from copy import deepcopy
from hashlib import sha256
from unittest.mock import Mock
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from frozen_p0 import FORMAT, emit, outside, read_pin
from linux_pairs_review import (FIELDS, LIMITS, NAMES, THREADS, certificate, changes, classify,
                                comparisons, pinned, runtime)


class EndpointTests(TestCase):
    def test_all_sixteen_decision_patterns(self):
        for bits in product((0,1),repeat=4):
            b=np.array(bits).reshape(2,2)
            switch_old=bool(np.any(b[0,:]!=b[1,:]))
            switch_current=bool(np.any(b[:,0]!=b[:,1]))
            category=classify(bits)
            self.assertEqual(category in ('reference_only','both'),switch_old)
            self.assertEqual(category in ('candidate_only','both'),switch_current)
            if not (switch_old or switch_current):
                self.assertEqual(category,'always_exceeds' if bits[0] else 'always_within')
        with self.assertRaises(ValueError):
            classify([1,0,2,1])
        self.assertEqual(len(set(comparisons())),12)

    def test_threshold_uses_the_left_endpoint(self):
        refs={k:{f:np.zeros((2,1)) for f in FIELDS} for k in ('auto','alternate')}
        targets=deepcopy(refs)
        refs['alternate']['Disp'][0,0]=3.e-9
        targets['auto']['Disp'][1,0]=1.e-9
        targets['alternate']['Disp'][1,0]=np.nextafter(1.e-9,np.inf)
        details=[]
        totals=changes(1,5,refs,targets,np.array([12,13]),details)
        self.assertEqual(totals,[0,1,1,2])
        self.assertEqual([r['category'] for r in details],['reference_only','candidate_only'])
        self.assertEqual([r['vertex'] for r in details],[13,14])
        self.assertTrue(details[0]['disjoint_references'])

    def test_loaded_module_or_environment_change_fails(self):
        files=['libopenblasp.so','libmpi.so','libdmumps.so','libscalapack-openmpi.so']
        details=dict(exit=0,seconds=3.,binary={'sha256':'x'},
                     settings=dict.fromkeys(THREADS,'1'),rank_modules={'23':files,'44':files},
                     modules={k:dict(name=k,sha256='0'*64) for k in files})
        self.assertEqual(len(runtime(details,'current',None,'x')),4)
        for name,args in [('kernel',('current','Zen','x')),('profile',('replay',None,'x')),
                          ('binary',('current',None,'y'))]:
            with self.subTest(name=name),self.assertRaises(ValueError):
                runtime(details,*args)
        partial=deepcopy(details)
        partial['rank_modules']['23']=files[1:]
        with self.assertRaises(ValueError):
            runtime(partial,'current',None,'x')

    def test_incomplete_and_changed_pin_or_limits(self):
        with TemporaryDirectory() as d:
            base=Path(d)
            manifest=base/'ref.json'
            meta=dict(format=FORMAT,limits=LIMITS,
                      reference=dict(profile='reference',steps=200,vtk=dict.fromkeys(NAMES,'0'*64)))
            digest=emit(manifest,meta)
            self.assertEqual(read_pin(manifest,digest),meta['reference'])
            with self.assertRaises(FileExistsError):
                emit(manifest,meta)
            with self.assertRaises(ValueError):
                outside(manifest,base/'other')
            with self.assertRaises(ValueError):
                outside(base/'a.json',base)
            with self.assertRaises(ValueError):
                read_pin(manifest,'0'*64)
            with self.assertRaises(ValueError):
                pinned(manifest)
            for i,changed in enumerate((dict(limits={**LIMITS,'atol':1.}),
                                        dict(reference={**meta['reference'],'steps':1}),
                                        dict(reference={**meta['reference'],'vtk':{}}))):
                p=base/str(i)
                altered=emit(p,{**meta,**changed})
                with self.assertRaises(ValueError):
                    read_pin(p,altered)

    def test_witness_uses_original_stress_rows_and_hashes(self):
        def source(value):
            raw=(b'Sigma_ij 6 1440 double\n'+
                 (value+b' 0 0 0 0 0\n')*1440+b'sigma_VM 1 1440 double\n')
            z=Mock()
            z.read.return_value=raw
            return z,'Results/',{NAMES[0]:sha256(raw).hexdigest()}
        sources={('auto','reference'):source(b'0'),('alternate','reference'):source(b'4e-9')}
        kernels={'auto':'Zen','alternate':'Sandybridge'}
        record=dict(slot=2,step=1,row=3,component=1,vertex=1,field='Sigma_ij',
                    disjoint_references=True,reference_auto=0.,reference_alternate=4.e-9)
        self.assertIsNone(certificate(sources,kernels,[]))
        witness=certificate(sources,kernels,[record])
        self.assertGreater(witness['gap_lower_mpa'],0.)
        self.assertEqual(witness['tensor'],'11')
        for item in [dict(record,reference_alternate=5.e-9),dict(record,component=2)]:
            with self.assertRaises(ValueError):
                certificate(sources,kernels,[item])
        sources['auto','reference'][2][NAMES[0]]='0'*64
        with self.assertRaises(ValueError):
            certificate(sources,kernels,[record])

    def test_distributed_manifest_must_name_all_three_slots(self):
        good=Path(__file__).with_name('linux-pairs')/'manifest.json'
        pins=pinned(good)
        self.assertEqual(len(pins),3)
        with TemporaryDirectory() as directory:
            for i,changeset in enumerate(({'sha256':'0'}, {'commit':'a'*40},
                                         {'name':'../replacement.zip'}, {'run':0})):
                key='linux-pairs-1'
                path=Path(directory)/str(i)
                emit(path,{**pins,key:{**pins[key],**changeset}})
                with self.assertRaises(ValueError):
                    pinned(path)
