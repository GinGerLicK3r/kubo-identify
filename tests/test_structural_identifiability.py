"""Focused mathematical checks, independent of microscopic response labels."""
import ast
import json
from pathlib import Path
import unittest
import numpy as np
from qgeom.core.bands import BandState
from qgeom.geometry.band_jets import band_jet_geometry
from qgeom.validation.structural_identifiability import structural_rank
from qgeom.validation.ibp_equivalence import periodic_difference, periodic_divergence
from qgeom.benchmarks.ulrich_nlhe.identifiability_grammar import candidates, NAMES, ALGEBRAIC_RELATIONS


class StructuralTests(unittest.TestCase):
    def test_hessian_virtual_term_and_geometry_normalization(self):
        sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1.])
        bands=BandState(np.array([-2.,3.]),np.eye(2,dtype=complex),(sx,sy))
        dd=np.zeros((2,2,2,2),complex);dd[0,0]=sz
        result=band_jet_geometry(bands,dd)
        np.testing.assert_allclose(result['hessians'][:,0,0],[.6,-.6],atol=1e-14)
        np.testing.assert_allclose(result['hessians'][:,1,1],[-.4,.4],atol=1e-14)
        np.testing.assert_allclose(result['metric'][0],np.eye(2)/25,atol=1e-14)
        self.assertAlmostEqual(result['curvature'][0,0,1],-.08)
        # Independent eigenvalue second difference detects omission of the virtual term.
        h=1e-4;center=np.diag([-2.,3.])
        fd=(np.linalg.eigvalsh(center+h*sx+.5*h*h*sz)-2*bands.energies+np.linalg.eigvalsh(center-h*sx+.5*h*h*sz))/h**2
        np.testing.assert_allclose(fd,result['hessians'][:,0,0],atol=1e-6)

    def test_rank_no_centering_nullspace_and_coordinate_mapping(self):
        k=np.linspace(0,2*np.pi,32,endpoint=False)
        x=np.column_stack([np.ones(32),np.sin(k),np.cos(k),-.5*np.sin(k),np.zeros(32)])
        result=structural_rank(x,['constant','sin','cos','minus_half_sin','zero'])
        self.assertEqual(result['rank'],3);self.assertEqual(result['zero_columns'],['zero'])
        np.testing.assert_allclose(x@np.asarray(result['nullspace_original_columns']),0,atol=1e-12)
        np.testing.assert_allclose(x[:,result['qr_basis_indices']]@np.asarray(result['original_from_basis']),x,atol=1e-12)
        json.dumps(result,allow_nan=False)
        with self.assertRaises(ValueError):structural_rank(np.full((10,2),np.nan),['a','b'])

    def test_eight_tensor_algebra_relations_on_synthetic_primitives(self):
        rng=np.random.default_rng(4242)
        g=rng.normal(size=(7,2,2,2));g=(g+g.swapaxes(-1,-2))/2
        o=rng.normal(size=g.shape);o=o-o.swapaxes(-1,-2)
        dg=rng.normal(size=(7,2,2,2));dg=(dg+dg.swapaxes(-1,-2))/2
        do=rng.normal(size=dg.shape);do=do-do.swapaxes(-1,-2)
        h=rng.normal(size=g.shape);h=(h+h.swapaxes(-1,-2))/2
        raw,hall,x=candidates(dict(metric=g,curvature=o,velocities=rng.normal(size=(7,2,2)),hessians=h),dg,do)
        self.assertEqual(raw.shape,(7,19,2,2,2));self.assertEqual(x.shape,(7,19))
        for dependent,base,factor in ALGEBRAIC_RELATIONS:
            np.testing.assert_allclose(hall[...,NAMES.index(dependent),:,:,:],factor*hall[...,NAMES.index(base),:,:,:],atol=1e-12)

    def test_periodic_divergence_and_product_rule_truncation(self):
        errors=[]
        for n in (16,32):
            x=np.linspace(-np.pi,np.pi,n,endpoint=False);xx,yy=np.meshgrid(x,x,indexing='ij');h=2*np.pi/n
            f=np.sin(xx);g=np.cos(2*xx)
            field=np.stack([f*g,np.zeros_like(g)],axis=-1)
            direct=periodic_divergence(field,(h,h));expanded=np.cos(xx)*g+f*periodic_difference(g,0,h)
            self.assertLess(abs(direct.mean()),1e-13);self.assertGreater(np.max(np.abs(direct)),.1)
            errors.append(float(np.sqrt(np.mean((direct-expanded)**2))))
        self.assertLess(errors[1],errors[0])
        with self.assertRaises(ValueError):periodic_difference(np.full((8,8),np.inf),0,1.)

    def test_new_scientific_modules_do_not_import_labels_or_learners(self):
        root=Path(__file__).resolve().parents[1]
        for path in ['src/qgeom/geometry/band_jets.py','src/qgeom/validation/structural_identifiability.py',
                     'src/qgeom/validation/ibp_equivalence.py','src/qgeom/benchmarks/ulrich_nlhe/identifiability_grammar.py',
                     'src/qgeom/benchmarks/ulrich_nlhe/identifiability_run.py']:
            tree=ast.parse((root/path).read_text())
            imports=[n.module or '' for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
            imports += [a.name for n in ast.walk(tree) if isinstance(n,ast.Import) for a in n.names]
            for name in imports:
                self.assertFalse(any(term in name for term in ('nonlinear_dc','discovery','observable','tomography')) and name!='qgeom.observables.tensor_projection', (path,name))


if __name__=='__main__':unittest.main(verbosity=2)
