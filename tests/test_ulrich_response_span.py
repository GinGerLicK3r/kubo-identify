"""Focused T005 wrapper/control tests; exactly two extra scalar raw checks."""
import ast
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom.benchmarks.ulrich_nlhe.response_span_run import (
    PRIMARY, SpanAudit, feature_backends, calibration_scaling, restore_coefficients,
    predict, error_metrics, prediction_gate)
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction
from qgeom.validation.freeze import freeze_record, require_frozen_record


class ResponseSpanTests(unittest.TestCase):
    def test_fixed_richardson_cancels_even_error_and_preserves_tensor_axes(self):
        base=np.arange(192*19*8,dtype=float).reshape(192,19,2,2,2)/1000
        coarse=base+4e-6;fine=base+1e-6
        selected=[0,2,3,4,7,8,9,11,12,15,16]
        result=feature_backends(coarse,fine,selected)
        np.testing.assert_allclose(result[PRIMARY],base[:,selected],atol=2e-13,rtol=0)
        np.testing.assert_array_equal(result['fine_h0.0005'],fine[:,selected])
        with self.assertRaises(ValueError):feature_backends(coarse[:96],fine[:96],selected)

    def test_calibration_only_scaling_and_physical_restoration(self):
        full=np.arange(3*64*11,dtype=float).reshape(3,64,11)/100+1
        truth=np.linspace(.4,3,96).reshape(3,32)
        d,b=calibration_scaling(full[:,:32],truth)
        full[:,32:]=1e12
        d2,b2=calibration_scaling(full[:,:32],truth)
        np.testing.assert_array_equal(d,d2);np.testing.assert_array_equal(b,b2)
        theta=np.linspace(-1,1,33).reshape(3,11)
        beta=restore_coefficients(theta,d,b)
        np.testing.assert_allclose(predict(full[:,:32],beta),
            b[:,None]*predict(full[:,:32]/d[:,None,:],theta),atol=1e-14)
        np.testing.assert_allclose(beta*d/b[:,None],theta,atol=1e-15)
        with self.assertRaises(ValueError):calibration_scaling(full,truth)
        with self.assertRaises(ValueError):calibration_scaling(np.zeros((3,32,11)),truth)

    def test_absolute_near_zero_branch_is_explicit(self):
        zero=error_metrics(np.zeros(32),np.full(32,5e-13))
        self.assertEqual(prediction_gate(zero)['branch'],'absolute_near_zero')
        self.assertTrue(prediction_gate(zero)['passed'])
        self.assertFalse(prediction_gate(error_metrics(np.zeros(32),np.full(32,2e-12)))['passed'])
        nonzero=error_metrics(np.ones(32),np.full(32,1+2e-8))
        self.assertEqual(prediction_gate(nonzero)['branch'],'relative_nonzero')
        self.assertFalse(prediction_gate(nonzero)['passed'])

    def test_freeze_absence_mutation_and_no_replacement(self):
        root=Path(__file__).resolve().parents[1]
        directory=(Path(os.environ['QGEOM_OUTPUT_DIR'])/'freeze_test_fixture').resolve()
        self.assertTrue(directory.is_relative_to(root/'workflow/work/ULRICH_NLHE_T005'))
        directory.mkdir(exist_ok=False)
        path=directory/'freeze.json'
        with self.assertRaises(PermissionError):require_frozen_record(path)
        freeze_record(path,dict(beta=[1.,-2.],indices=list(range(32))))
        value=require_frozen_record(path)
        self.assertEqual(value['beta'],[1.,-2.])
        with self.assertRaises(ValueError):freeze_record(path,dict(beta=[3.]))
        path.write_text(path.read_text(encoding='utf-8').replace('-2.0','-3.0'),encoding='utf-8')
        with self.assertRaises(PermissionError):require_frozen_record(path)

    def test_two_scalar_raw_exchange_checks(self):
        h=np.diag([-1.7,2.2]).astype(complex)
        ha=np.array([[.2,.3+.4j],[.3-.4j,-.1]])
        hb=np.array([[.1,.2-.1j],[.2+.1j,.4]])
        hc=np.array([[-.3,.4+.2j],[.4-.2j,.2]])
        contact=np.array([[.4,.1+.3j],[.1-.3j,-.2]])
        backend=NonlinearDCGreenFunction(temperature=0,chemical_potential=0,gamma=.18)
        first=backend.evaluate(h,ha,hb,hc,contact)
        second=backend.evaluate(h,ha,hc,hb,contact)
        self.assertTrue(np.isfinite(first))
        self.assertAlmostEqual(float(first),float(second),places=14)

    def test_validation_requires_transfer_before_any_raw_call(self):
        audit=SpanAudit.__new__(SpanAudit)
        audit.m={'transfer_passed':False}
        audit.frozen_coefficients=lambda:np.ones((3,11))
        audit.raw_tensor=lambda stage:self.fail('Validation labels opened before transfer')
        with self.assertRaises(PermissionError):audit.validate()

    def test_import_boundary_and_no_duplicate_solver_or_geometry(self):
        path=Path(__file__).resolve().parents[1]/'src/qgeom/benchmarks/ulrich_nlhe/response_span_run.py'
        tree=ast.parse(path.read_text(encoding='utf-8'))
        imports=[n.module or '' for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
        imports += [a.name for n in ast.walk(tree) if isinstance(n,ast.Import) for a in n.names]
        self.assertIn('qgeom.discovery.tomography',imports)
        self.assertFalse(any('geometry' in name or 'symbolic' in name or 'neural' in name or name.endswith('models') for name in imports))
        calls=[ast.unparse(n.func) for n in ast.walk(tree) if isinstance(n,ast.Call)]
        self.assertFalse(any('lstsq' in n or 'eigval' in n or 'eigh' in n or 'diagonalize_state' in n for n in calls))
        raw=next(n for n in ast.walk(tree) if isinstance(n,ast.FunctionDef) and n.name=='raw_tensor')
        raw_calls=[ast.unparse(n.func) for n in ast.walk(raw) if isinstance(n,ast.Call)]
        self.assertIn('backend.evaluate',raw_calls)
        self.assertNotIn('feature_backends',raw_calls)
        validation=next(n for n in ast.walk(tree) if isinstance(n,ast.FunctionDef) and n.name=='validate')
        self.assertFalse(any('tomograph' in ast.unparse(n.func) for n in ast.walk(validation) if isinstance(n,ast.Call)))


if __name__=='__main__':
    unittest.main(verbosity=2)
