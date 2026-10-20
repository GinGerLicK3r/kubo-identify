"""Focused T001R saved-data controls and mocked prospective-stage refusal."""
import csv
import json
from pathlib import Path
import os
import unittest
from unittest.mock import patch
import numpy as np
from qgeom.observables.liouville import solve_liouville
from qgeom.validation.freeze import freeze_record
from qgeom.benchmarks.nonlinear_orbital_magnetization.symmetry_revision import authorized_prediction_freeze

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/QGEOM_NLOM_T001R'
PRIOR=ROOT/'workflow/outbox/QGEOM_BASELINE_NLOM_T001'

class RevisionControls(unittest.TestCase):
    def fixture_directory(self,name):
        # Keep mock records beside the accounted test log; do not use OS temp.
        p=Path(os.environ['QGEOM_OUTPUT_DIR'])/'mock_freezes'/name
        p.mkdir(parents=True,exist_ok=False)
        return p

    def test_saved_null_audit_without_new_solves(self):
        with patch('numpy.linalg.eigh',side_effect=AssertionError('No old solves')):
            result=json.loads((WORK/'NULL_COMPLETE.json').read_text())
            with (WORK/'null_symmetry_checks.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
        self.assertEqual(result['densities'],24)
        self.assertEqual(result['old_response_solves'],0)
        self.assertEqual(len(rows),34)
        self.assertTrue(all(r['passed']=='True' for r in rows))

    def test_saved_signed_operators_and_full_moment(self):
        with (WORK/'signed_model_checks.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),20)
        self.assertTrue(all(r['passed']=='True' for r in rows))
        changes=json.loads((WORK/'full_moment_recomputation.json').read_text())
        self.assertEqual(len(changes),4)
        self.assertTrue(all(r['moment_change_norm']>0 for r in changes))

    def test_old_false_authorization_is_rejected_even_if_copied(self):
        old=(PRIOR/'PERTURBATIVE_PREDICTION_FREEZE.json').read_bytes()
        p=self.fixture_directory('old')/'PERTURBATIVE_PREDICTION_FREEZE.json';p.write_bytes(old)
        with self.assertRaises(PermissionError):authorized_prediction_freeze(p)

    def test_explicit_flags_and_task_identity_required(self):
        good=dict(task_id='QGEOM_NLOM_T001R',cases=48,nonvacuity_passed=True,authorizes_floquet=True,
                  construction_freeze_sha256='source',case_freeze_sha256='model')
        base=self.fixture_directory('flags')
        for i,change in enumerate([{'nonvacuity_passed':False},{'authorizes_floquet':False},
                   {'task_id':'QGEOM_BASELINE_NLOM_T001'},{'cases':24}]):
            p=base/f'bad{i}.json';freeze_record(p,dict(good,**change))
            with self.assertRaises(PermissionError):authorized_prediction_freeze(p)
        for key in ['nonvacuity_passed','authorizes_floquet']:
            value=good.copy();value.pop(key);p=base/(key+'.json');freeze_record(p,value)
            with self.assertRaises(PermissionError):authorized_prediction_freeze(p)
        p=base/'good.json';freeze_record(p,good)
        self.assertEqual(authorized_prediction_freeze(p,'source','model'),good)
        with self.assertRaises(PermissionError):authorized_prediction_freeze(p,'wrong','model')
        with self.assertRaises(PermissionError):authorized_prediction_freeze(p,'source','wrong')
        with self.assertRaises(PermissionError):authorized_prediction_freeze(base/'absent.json')

    def test_old_zero_frequency_guard_remains(self):
        with self.assertRaisesRegex(ValueError,'nonzero'):
            solve_liouville(np.diag([-2.,2.]),np.zeros((2,2)),0.)

if __name__=='__main__':unittest.main()
