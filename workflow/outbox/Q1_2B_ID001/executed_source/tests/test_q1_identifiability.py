"""Execute one accounted pilot, then verify saved evidence without refitting."""
import ast
import inspect
import json
import os
from pathlib import Path
import textwrap
import unittest
from unittest.mock import patch
import numpy as np
from qgeom import q1_identifiability as run


class IsospectralIdentification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        with patch.object(np.linalg,'eigh',wraps=np.linalg.eigh) as solve:
            cls.m=run.evaluate(cls.output)
            cls.eigensolves=solve.call_count

    def test_01_complete_and_numerical_quality(self):
        self.assertTrue(self.m['complete'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures'])
        self.assertEqual(self.m['main_eigensolves'],29)
        self.assertEqual(self.m['implementation_eigensolves'],5)
        self.assertEqual(self.eigensolves,34)
        self.assertEqual(self.m['kubo_case_evaluations'],72)
        self.assertEqual(self.m['diagnostic_kubo_evaluations'],5)

    def test_02_full_grid_rank_and_condition(self):
        for name,n in [('diverse',65536),('diverse_N128',16384)]:
            c=self.m['conditioning'][name]
            self.assertEqual(c['rank_counts'],{'4':n})
            self.assertLessEqual(c['condition']['max'],1000.)
        self.assertEqual(self.m['conditioning']['narrow']['points'],65536)

    def test_03_no_source_coefficients_in_reconstruction(self):
        self.assertFalse(self.m['formula_used_for_recovery'])
        self.assertFalse(self.m['analytic_geometry_used_for_recovery'])
        tree=ast.parse(textwrap.dedent(inspect.getsource(run.Evaluation.identify)))
        names=[n.func.id if isinstance(n.func,ast.Name) else n.func.attr if isinstance(n.func,ast.Attribute) else ''
               for n in ast.walk(tree) if isinstance(n,ast.Call)]
        self.assertNotIn('source_coefficients',names)
        self.assertNotIn('analytic_geometry',names)
        self.assertNotIn('q1_identifiability_post',inspect.getsource(run.Evaluation.identify))

    def test_04_freeze_and_exposure_chronology(self):
        events=[json.loads(line) for line in (run.WORK/'events.jsonl').read_text().splitlines()]
        self.assertEqual(events[0]['event'],'PLAN_FROZEN_BEFORE_DATA')
        design=next(i for i,v in enumerate(events) if v['event']=='DESIGN_FROZEN_BEFORE_LABELS')
        labels=next(i for i,v in enumerate(events) if v['event']=='IDENTIFICATION_LABELS_BEGIN')
        freeze=next(i for i,v in enumerate(events) if v['event']=='ALL_COEFFICIENTS_FROZEN')
        source=next(i for i,v in enumerate(events) if v['event']=='SOURCE_DIAGNOSTICS_ENABLED_AFTER_FREEZE')
        self.assertLess(design,labels);self.assertLess(labels,freeze)
        exposed=[(i,v['geometry_id']) for i,v in enumerate(events) if v['event']=='FRESH_TEST_EXPOSURE_START']
        self.assertEqual([gid for _,gid in exposed],['I09','I10','I11','I12'])
        for i,_ in exposed:self.assertGreater(i,freeze);self.assertLess(i,source)
        frozen=run.read(self.output/'COEFFICIENT_FREEZE.json')
        self.assertEqual(run.sha(run.WORK/'cache/recovery.npz'),frozen['recovery_sha256'])
        self.assertEqual(run.sha(run.WORK/'cache/design.npz'),frozen['design_sha256'])
        self.assertTrue(frozen['all_points_retained'])

    def test_05_saved_prediction_reproduction(self):
        with np.load(self.output/'sample_data.npz',allow_pickle=False) as data:
            pred=np.einsum('hpa,spa->hsp',data['test_geometry'],data['coefficients'])
            np.testing.assert_allclose(pred,data['test_predictions'],rtol=1e-12,atol=1e-13)
            self.assertEqual(data['raw'].shape,(6,1024,3))
            self.assertEqual(data['identification_labels'].shape,(6,1024,8))
        with np.load(run.WORK/'cache/transfer.npz',allow_pickle=False) as data:
            self.assertEqual(data['labels'].shape,(4,6,65536))
            for h,gid in enumerate(['I09','I10','I11','I12']):
                for s in range(6):
                    err=run.error(data['predictions'][h,s],data['labels'][h,s])
                    self.assertAlmostEqual(err['relative_l2'],self.m['fresh_cases'][gid+'_S'+str(s)]['response']['relative_l2'],places=12)

    def test_06_goals_not_confused_with_software_success(self):
        cases=self.m['fresh_cases'];self.assertEqual(len(cases),24)
        for v in cases.values():
            self.assertEqual(v['rows'],65536)
            self.assertEqual(v['response_goal_met'],v['response']['relative_l2']<.01)
        for c in self.m['coefficient_summary']['channels']:
            expected=c['fine']['relative_l2']<.05 if c['fine']['relative_l2'] is not None else c['fine']['absolute_rms']<.01
            self.assertEqual(c['goal_met'],expected)

    def test_07_preserved_prior_evidence_and_versions(self):
        plan=run.read(run.WORK/'prepared_plan.json')
        for rel,h in plan['protected_sha256'].items():self.assertEqual(run.sha(run.ROOT/rel),h,rel)
        before=(run.WORK/'before/workflow/budget_ledger.csv').read_bytes()
        self.assertTrue((run.ROOT/'workflow/budget_ledger.csv').read_bytes().startswith(before))
        self.assertEqual(self.m['limits']['project_seconds'],600)
        self.assertEqual(self.m['limits']['task_seconds'],180)
        for n in ('conditioning.png','recovery_transfer.png','coefficient_metrics.csv','case_metrics.csv','source_manifest.json'):
            self.assertTrue((self.output/n).is_file(),n)

    def test_08_local_data_integrity_and_budget(self):
        for rec in self.m['cache_manifest'].values():self.assertEqual(run.sha(run.ROOT/rec['path']),rec['sha256'])
        total=sum(p.stat().st_size for p in run.WORK.rglob('*') if p.is_file())
        self.assertLess(total,180*1024**2)
        self.assertLess(self.m['evaluation_seconds'],155)


if __name__=='__main__':unittest.main()
