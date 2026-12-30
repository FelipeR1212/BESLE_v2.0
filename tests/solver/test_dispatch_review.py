"""The Windows dispatch analysis never counts crashes or missing data as passes."""
from copy import deepcopy
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from automatic_review import FULL, SLOTS, STUDIES, check_config, check_order, eligible, plan
from dispatch_review import (COMMIT, LIBS, MODULES, RUN, assignments, classification,
                             read_spec, runtime)
from windows_dispatch import H,S,THREADS,command


class DispatchReviewTests(TestCase):
    def test_rank_zero_record_resolves_out_of_order_logs(self):
        for lines in ([S,H],[H,S]):
            self.assertEqual(assignments(lines,S),(S,H))
            self.assertEqual(assignments(lines,H),(H,S))
            self.assertEqual(len(lines),2)
        self.assertEqual(assignments(['Zen','Zen'],'automatic'),('Zen','Zen'))
        for lines,key in [([S],S),([S,H],'automatic'),([H,H],S),([S,H,'Zen'],S)]:
            with self.assertRaises(ValueError):
                assignments(lines,key)

    def test_crash_signatures_are_distinct(self):
        row=dict(state='incomplete',exit=1,vtk=[],paired=True,reached_solve=True,exited_ranks=['1'])
        prefix='job aborted: '
        self.assertEqual(classification(row,prefix+'0xc0000005'),'0xc0000005')
        self.assertEqual(classification(row,prefix+'SIGSEGV: Segmentation fault'),'SIGSEGV')
        for key,value in [('paired',False),('vtk',['Results_1.vtk']),('exit',0),('exited_ranks',['0'])]:
            with self.assertRaises(ValueError):
                classification({**row,key:value},prefix+'0xc0000005')
        with self.assertRaises(ValueError):
            classification(row,prefix+'unspecified problem')

    def test_command_and_module_mismatch_rejected(self):
        mods=[dict(name=k,sha256=LIBS.get(k,'a'*64)) for k in sorted(MODULES)]
        host=dict(binary='bin',packaged_dlls=[r for r in mods if r['name']!='msmpi.dll'],
                  msmpi=next(r for r in mods if r['name']=='msmpi.dll'))
        trial=('rank-SH',S,H,True,False)
        cmd,_=command('mpiexec.exe','BESLE.exe',trial,{})
        settings={k:'1' for k in THREADS}
        settings['MSMPI_PROGRESS_SPIN_LIMIT']='16'
        rt=dict(settings=settings,binary='bin',seconds=4.,modules={x['name']:x for x in mods},
                rank_modules={'4':sorted(MODULES),'8':sorted(MODULES)})
        self.assertEqual(set(runtime(host,rt,cmd,trial)),MODULES)
        changed=deepcopy(rt)
        changed['modules']['msmpi.dll']['sha256']='b'*64
        for c,r in [(cmd,changed),(cmd[:5]+[H]+cmd[6:],rt),(cmd,{**rt,'timeout':90}),
                    (cmd,{**rt,'rank_modules':{'4':sorted(MODULES)}})]:
            with self.assertRaises(ValueError):
                runtime(host,r,c,trial)

    def test_manifest_rejects_other_runs_or_paths(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'manifest.json'
            keys=['windows-dispatch-'+str(n) for n in SLOTS]
            records={k:dict(run=RUN,commit=COMMIT,name='3-'+k+'.zip',sha256='a'*64) for k in keys}
            p.write_text(json.dumps(records))
            self.assertEqual(read_spec(p,'windows-dispatch',RUN,COMMIT),records)
            for field,value in [('name','../3-windows-dispatch-1.zip'),('commit','x'),('run',0),('sha256','')]:
                bad=deepcopy(records)
                bad[keys[0]][field]=value
                p.write_text(json.dumps(bad))
                with self.assertRaises(ValueError):
                    read_spec(p,'windows-dispatch',RUN,COMMIT)

    def test_all_configured_series_are_compared(self):
        jobs=plan()
        self.assertEqual(len(set(jobs)),26)
        self.assertEqual({(a,b) for label,a,b in jobs if label=='hosts'},
                         {((n,k),(m,k)) for n,m in combinations(SLOTS,2) for k in FULL})
        self.assertEqual({(a,b) for label,a,b in jobs if label=='paired'},
                         {((n,'clean'),(n,k)) for n in SLOTS for k in ('automatic','reproducible')})

    def test_history_is_cumulative(self):
        groups=['20261229-090000','20261229-090500','20261229-090800']
        labels=['inherited','automatic','clean','reproducible']
        runs={k:dict(history=groups[:i]) for i,k in enumerate(labels)}
        check_order(runs,1)
        with self.assertRaises(ValueError):
            check_order(runs,2)
        with self.assertRaises(ValueError):
            check_order({**runs,'clean':dict(history=groups[-2:])},1)

    def test_only_matching_processors_enter_the_followup(self):
        for i,(run,commit) in enumerate(STUDIES):
            meta=dict(worker=4,run=str(run),commit=commit,avx2_fma=True,
                      cpu='AMD EPYC 9V74 80-Core Processor',status='eligible')
            self.assertTrue(eligible(meta,4,i))
            self.assertTrue(eligible({**meta,'cpu':'AMD EPYC 9V45 96-Core Processor'},4,i))
            for alternate in [dict(cpu='AMD EPYC 7763'),dict(cpu='AMD EPYC 9V450'),dict(avx2_fma=False)]:
                with self.assertRaises(ValueError):
                    eligible({**meta,**alternate},4,i)
                self.assertFalse(eligible({**meta,**alternate,'status':'not_tested'},4,i))
            for worker,study in [(4,1-i),(5,i)]:
                with self.assertRaises(ValueError):
                    eligible(meta,worker,study)
        # Slots 5 through 7 have no completed configured triplets here.
        jobs=plan((*SLOTS,8,13))
        self.assertEqual(len(set(jobs)),57)
        self.assertFalse(any(a[0] in (5,6,7) or b[0] in (5,6,7) for _,a,b in jobs))

    def test_quick_failure_has_no_numerical_verdict(self):
        params=('TIME_STEPS = 200, BOX_FACE_2=1D8,\nActive MPI processes: 2\n'
                'Steps scheduled: 1\nOPENBLAS_CORETYPE: Haswell')
        prefix=('Core: Haswell\nCore: Haswell\nCall package for solution.\njob aborted:\n'
                '[1] process exited without calling finalize\n')
        for signal in ('SIGSEGV','0xc0000005','0xc0000409'):
            r=dict(inherited=H,request=H,observed=H,exit=1,status='failed',files=0,signal=signal)
            self.assertEqual(check_config('inherited',r,params,prefix+signal),0)
            for change in [dict(files=1),dict(status='complete'),dict(exit=0),dict(signal='unknown')]:
                with self.assertRaises(ValueError):
                    check_config('inherited',{**r,**change},params,prefix+signal)
            for bad in [prefix+'other',prefix.replace('[1]','[0]')+signal,
                        prefix+signal+'\nTOTAL PROCESSING TIME']:
                with self.assertRaises(ValueError):
                    check_config('inherited',r,params,bad)
