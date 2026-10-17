"""Portable audits of the already executed experiment; no scientific reruns."""
from pathlib import Path
import json
import unittest
from unittest.mock import patch
import numpy as np
from qgeom.evidence import repository_root, summary, verify, relative_residual

ROOT = Path(__file__).resolve().parents[1]


class FrozenEvidence(unittest.TestCase):
    def test_frozen_evidence_without_solves_or_training(self):
        with (patch('numpy.linalg.eigh',side_effect=AssertionError('No new solves')),
              patch('numpy.linalg.lstsq',side_effect=AssertionError('No new fits'))):
            result = verify(ROOT)
        self.assertEqual(result['status'],'PASS')
        self.assertEqual(set(result['recomputed_relative_l2']),{f'H{i}' for i in range(1,9)})

    def test_saved_training_and_test_split(self):
        data = summary(ROOT)
        self.assertFalse(data['neural_network'])
        self.assertEqual([k for k,v in data['models'].items() if v['split']=='frozen final test'],['H7','H8'])
        self.assertEqual(data['support'],[0,3,7])

    def test_residual_accounts_for_imaginary_reference(self):
        x=np.array([[1.,2.],[3.,4.],[5.,6.]])
        y=np.array([2+1j,4-2j,6+.5j]);b=np.array([.4,.7])
        stats=dict(G=(x.T@x).tolist(),v=(x.T@y.real).tolist(),t=float(y.real@y.real),
                   imaginary_label_energy=float(y.imag@y.imag))
        self.assertAlmostEqual(relative_residual(stats,b),np.linalg.norm(x@b-y)/np.linalg.norm(y),places=13)

    def test_missing_evidence_root_fails(self):
        with self.assertRaisesRegex(ValueError,'Cannot locate'):
            repository_root(ROOT/'src')


if __name__=='__main__':
    unittest.main()
