"""One shared T003 batch; remaining tests consume saved evidence only."""
import hashlib
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T003' and os.environ.get('QGEOM_ACCOUNTED_RUN'), 'Use accounted runner'
import numpy as np
from qgeom.q1_transfer import Evaluation, ROOT, WORK, read, sha, error, metadata, write


class TransferTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR']);calls=[];eigh=np.linalg.eigh
        def counted(a,*args,**kw):
            calls.append(dict(shape=list(a.shape),samples=int(np.prod(a.shape[:-2]))))
            return eigh(a,*args,**kw)
        def forbidden(*args,**kwargs):raise AssertionError('Fitting, SVD or additional solvers forbidden')
        try:
            with patch.object(np.linalg,'eigh',counted),patch.object(np.linalg,'lstsq',forbidden),patch.object(np.linalg,'svd',forbidden),patch.object(np.linalg,'pinv',forbidden),patch.object(np.linalg,'solve',forbidden),patch.object(np.linalg,'inv',forbidden),patch.object(np.linalg,'eig',forbidden),patch.object(np.linalg,'eigvalsh',forbidden):
                cls.m=Evaluation(cls.output).run()
        finally:
            write(cls.output/'call_audit.json',dict(eigh_calls=calls,eigh_count=len(calls),matrix_samples=sum(c['samples'] for c in calls),
                forbidden_functions=['lstsq','svd','pinv','solve','inv','eig','eigvalsh'],
                imported_qgeom_modules=sorted(k for k in sys.modules if k.startswith('qgeom.'))))

    def test_01_completion_and_quality(self):
        self.assertTrue(self.m['complete']);self.assertTrue(self.m['numerical_quality'])
        self.assertFalse(self.m['required_failures']);self.assertEqual(len(self.m['blocks']),6)
        self.assertTrue(all(c['status']=='PASS' for c in self.m['checks']))

    def test_02_call_limits(self):
        a=read(self.output/'call_audit.json');self.assertEqual(a['eigh_count'],18);self.assertEqual(a['matrix_samples'],110592)
        self.assertEqual(self.m['gauge_tests'],3)

    def test_03_no_fit_import_or_coefficient_change(self):
        self.assertFalse(any(k in sys.modules for k in ('qgeom.q1_fit','qgeom.q1_fit_evaluate','qgeom.q1_evaluate')))
        plan=read(WORK/'evaluation_plan.json');cfg=plan['config']
        self.assertEqual(sha(ROOT/cfg['freeze_path']),cfg['freeze_sha256'])
        self.assertEqual(self.m['primary_beta'],plan['primary_beta'])

    def test_04_preservation(self):
        plan=read(WORK/'evaluation_plan.json');old=read(WORK/'old_file_manifest.json')
        for rel,v in old['files'].items():
            if rel not in plan['mutable_old_paths']:self.assertEqual(sha(ROOT/rel),v['sha256'],rel)
        for rel,h in plan['code_sha256'].items():self.assertEqual(sha(ROOT/rel),h,rel)

    def test_05_array_integrity_and_metrics(self):
        for rec in self.m['arrays']:
            self.assertEqual(sha(ROOT/rec['path']),rec['sha256'])
            with np.load(ROOT/rec['path'],allow_pickle=False) as z:arr={k:z[k] for k in z.files}
            self.assertEqual(metadata(arr),rec['fields'])
            n=rec['N'];self.assertEqual(arr['Y_K'].dtype,np.dtype('complex128'))
            for k in ('Phi_FD','Phi_diag'):self.assertEqual(arr[k].shape,(n,n,3));self.assertEqual(arr[k].dtype,np.dtype('float64'))
            block=next(b for b in self.m['blocks'] if (b['case_id'],b['N'])==(rec['case_id'],n))
            for role,spec in self.m['prediction_mapping'].items():
                beta=self.m['primary_beta'] if isinstance(spec['coefficients'],str) else spec['coefficients']
                self.assertEqual(error(np.sum(arr[spec['feature']]*beta,axis=-1),arr['Y_K']),block['predictions'][role])
            for q in block['q_differences']:
                self.assertEqual(error(arr['Y_dq_'+str(q['dq'])],arr['Y_K']),{k:v for k,v in q.items() if k!='dq'})

    def test_06_witnesses_and_mixed_derivative(self):
        self.assertEqual(len(self.m['witnesses']),3)
        for rec in self.m['witnesses']:
            self.assertEqual(sha(ROOT/rec['path']),rec['sha256'])
            with np.load(ROOT/rec['path'],allow_pickle=False) as z:arr={k:z[k] for k in z.files}
            self.assertEqual(metadata(arr),rec['fields']);self.assertEqual(arr['H'].shape,(4,2,2))
            if rec['case_id']=='Tcoupled':
                self.assertAlmostEqual(arr['Hxy'][1,0,0].real,-0.1,places=14)
                self.assertAlmostEqual(arr['Hxy'][2,1,1].real,-0.1,places=14)

    def test_07_exposure_and_order(self):
        events=[json.loads(s) for s in (WORK/'exposure_events.jsonl').read_text().splitlines()]
        self.assertEqual(events[0]['event'],'PLAN_FROZEN_BEFORE_OUTCOME_ACCESS')
        blocks=[dict(case_id=e['case_id'],N=e['N']) for e in events if e['event']=='FIRST_BLOCK_OUTCOME_EVALUATION']
        self.assertEqual(blocks,read(WORK/'evaluation_plan.json')['order'])
        self.assertEqual(self.m['exposed_cases'],['Tmix','Tani','Tcoupled'])
        self.assertEqual(sum(e['event']=='EIGHSOLVE_START' for e in events),18)

    def test_08_scientific_flag_is_descriptive(self):
        primary=[b for b in self.m['blocks'] if b['N']==128]
        self.assertEqual(self.m['frozen_prediction_success'],all(b['predictions']['primary_FD']['relative_l2']<0.02 for b in primary))
        self.assertTrue(all(b['numerical_quality'] for b in self.m['blocks']))


if __name__=='__main__':unittest.main()
