"""Dispatch evidence must not turn an incomplete MPI launch into a result."""
from unittest import TestCase
from windows_dispatch import H,S,THREADS,command,inspect,plan


class WindowsDispatchTests(TestCase):
    def test_balanced_plan(self):
        common = None
        for slot in range(1,5):
            items=plan(slot)
            self.assertEqual(len(items),12)
            self.assertEqual(len({r[0] for r in items}),12)
            self.assertEqual({(a,b) for _,a,b,split,_ in items if split},{(S,S),(S,H),(H,S),(H,H)})
            self.assertEqual([r[1] for r in items[:3]],[r[1] for r in items[3:6]][::-1])
            if common is not None:
                self.assertEqual(common,set(items))
            common=set(items)
        with self.assertRaises(ValueError):
            plan(0)

    def test_isolate_settings(self):
        original=dict(BESLE_DRM_MASS='inverse',OPENBLAS_CORETYPE=H,MSMPI_DISABLE_SHM='1',PATH='local')
        for item in plan(2):
            _,a,b,split,tcp=item
            cmd,env=command('mpi','app',item,original)
            self.assertNotIn('BESLE_DRM_MASS',env)
            self.assertEqual(env.get('MSMPI_DISABLE_SHM'),'1' if tcp else None)
            self.assertTrue(all(env[k]=='1' for k in THREADS))
            self.assertEqual(env.get('OPENBLAS_CORETYPE'),None if split else a)
            if split:
                self.assertEqual(cmd[5],a)
                self.assertEqual(cmd[-2],b)
                self.assertEqual(cmd.count(':'),1)
            else:
                self.assertEqual(cmd,['mpi','-n','2','app'])
        self.assertEqual(original['OPENBLAS_CORETYPE'],H)

    def test_partial_output_and_log_failures(self):
        trial=next(x for x in plan(1) if x[0]=='rank-SH')
        params='OPENBLAS_CORETYPE: Sandybridge\nSteps scheduled: 1\nActive MPI processes: 2'
        pre=('Core: Haswell\nCore: Sandybridge\nActive MPI processes: 2\n'+
             'DRM mass ordered solve, n=432 region=1\n'*10+
             'Size: N = 4320 NZ = 2382336\nMUMPS out-of-core (ICNTL(22)): 1\n-- Call package for solution.')
        crash=pre+'\njob aborted\n[1] process exited without calling finalize\nexit code 0xc0000005'
        ok=pre+'\nStress recovery: balanced DGESV\nSTEP : 1\nTOTAL PROCESSING TIME'
        files=['Results_1.vtk']
        self.assertEqual(inspect(ok,params,trial,0,files)['state'],'complete')
        r=inspect(crash,params,trial,127,[])
        self.assertEqual((r['state'],r['exited_ranks']),('access-violation',['1']))
        for log,p,code,outputs in [(crash,params,0,[]),(pre,params,127,[]),(crash,params,127,files),
                                    (ok,params,0,[]),(ok,params.replace(S,H),0,files),
                                    (ok.replace(H,S),params,0,files),(ok+' MUMPS ERROR',params,0,files)]:
            self.assertEqual(inspect(log,p,trial,code,outputs)['state'],'incomplete')
