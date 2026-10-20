"""Analytic model checks on frozen calibration points; no historical replay."""
import json
from pathlib import Path
import unittest
import numpy as np
from qgeom.benchmarks.ulrich_nlhe.models import controls, momentum_grid

ROOT=Path(__file__).resolve().parents[1]


class PeriodicControlTests(unittest.TestCase):
    def test_periodicity_and_analytic_hessian_symmetry(self):
        cfg=json.loads((ROOT/'configs/ULRICH_NLHE_KUBO_T001.json').read_text())
        points=np.array([[.17,-.29],[.83,.42]])
        for name,model in controls(cfg).items():
            with self.subTest(model=name):
                np.testing.assert_allclose(model.hamiltonian(points,{}),model.hamiltonian(points+2*np.pi,{}),atol=1e-14)
                np.testing.assert_allclose(model.second_derivative(points,0,1,{}),model.second_derivative(points,1,0,{}),atol=1e-14)
        self.assertFalse(np.array_equal(momentum_grid(12)[0,0],momentum_grid(12)[-1,-1]))


if __name__=='__main__': unittest.main(verbosity=2)
