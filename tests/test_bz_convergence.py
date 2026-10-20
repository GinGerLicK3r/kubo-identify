"""Small analytic periodic examples; no Hamiltonian or response calculation."""
import ast
import inspect
import json
import unittest
import numpy as np
from qgeom.validation.bz_convergence import SquareMesh, summarize_scalar, classify_sequence, checkpoint_status, ConvergenceRule


class PeriodicQuadratureTests(unittest.TestCase):
    def test_known_periodic_integral_and_half_cell_shifts(self):
        for n in (16,32):
            for shift in ((0.,0.),(.5,.5)):
                mesh=SquareMesh(n,shift);k=mesh.points()
                a=2+np.cos(3*k[...,0])+np.sin(2*k[...,1])
                result=summarize_scalar(a,mesh)
                self.assertAlmostEqual(result['mean'],2.,places=14)
                self.assertAlmostEqual(result['rms'],np.sqrt(5),places=14)
                self.assertEqual(result['finite_fraction'],1)
                self.assertLess(k.max(),np.pi)

    def test_shift_exposes_aliasing(self):
        means=[]
        for shift in ((0.,0.),(.5,.5)):
            mesh=SquareMesh(8,shift);means.append(summarize_scalar(np.cos(8*mesh.points()[...,0]),mesh)['mean'])
        self.assertAlmostEqual(means[0],1);self.assertAlmostEqual(means[1],-1)

    def test_signed_contributions_and_zero_mean_cancellation(self):
        result=summarize_scalar(np.array([[1.,-1.],[2.,-2.]]),SquareMesh(2))
        self.assertEqual(result['mean'],0)
        self.assertEqual(result['positive_contribution'],.75)
        self.assertEqual(result['negative_contribution'],-.75)
        self.assertAlmostEqual(result['cancellation_index']/1.5e15,1)

    def test_shape_finite_mesh_and_rule_guards(self):
        for a in (np.zeros(4),np.zeros((3,3)),np.full((2,2),np.inf),np.full((2,2),np.nan),np.ones((2,2),complex)):
            with self.assertRaises(ValueError):summarize_scalar(a,SquareMesh(2))
        for n,s in ((1,(0,0)),(3.5,(0,0)),(True,(0,0)),(4,(0,1)),(4,(0,np.nan))):
            with self.assertRaises(ValueError):SquareMesh(n,s)
        with self.assertRaises(ValueError):ConvergenceRule(relative_mean=-1)

    def test_resolved_cancellation_failed_incomplete_and_sign_cases(self):
        base={n:dict(mean=1.,rms=2.) for n in (32,48,64,96,128)}
        c=classify_sequence(base,dict(mean=1.,rms=2.));self.assertEqual(c['classification'],'CONVERGED_RESOLVED_SIGNAL')
        self.assertEqual(checkpoint_status([c]*4),'READY_FOR_REVIEW')
        for sign in (-1,1):
            small={n:dict(mean=sign*1e-4,rms=1.) for n in base}
            c=classify_sequence(small,dict(mean=sign*1e-4,rms=1.))
            self.assertEqual(c['classification'],'CONVERGED_CANCELLATION_DOMINATED')
            self.assertEqual(checkpoint_status([c]*4),'INCONCLUSIVE_INTEGRATED_SIGNAL')
        self.assertEqual(classify_sequence(base,dict(mean=1.02,rms=2.))['classification'],'INCONCLUSIVE_GRID')
        self.assertEqual(classify_sequence({32:base[32]},None)['classification'],'INCONCLUSIVE_GRID')
        changed={n:dict(row) for n,row in base.items()};changed[64]['mean']=-1.
        self.assertEqual(classify_sequence(changed,dict(mean=1.,rms=2.))['classification'],'INCONCLUSIVE_GRID')
        changed[64]['mean']=1.;changed[32]['mean']=-1.
        c=classify_sequence(changed,dict(mean=1.,rms=2.));self.assertEqual(c['classification'],'CONVERGED_RESOLVED_SIGNAL')
        self.assertTrue(c['earlier_sign_disagreement'])
        self.assertEqual(json.loads(json.dumps(c,allow_nan=False)),c)

    def test_generic_import_boundary(self):
        import qgeom.validation.bz_convergence as module
        tree=ast.parse(inspect.getsource(module))
        names={n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)}
        names.update(alias.name for n in ast.walk(tree) if isinstance(n,ast.Import) for alias in n.names)
        self.assertEqual(names,{'numpy','dataclasses'})


if __name__=='__main__':unittest.main(verbosity=2)
