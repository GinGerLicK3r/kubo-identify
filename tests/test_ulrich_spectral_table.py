"""Focused affine/scaling/access tests: no raw responses or physical eigensolves."""
import ast
import json
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom.core.affine import affine_jets, rescale_homogeneous
from qgeom.observables.tensor_projection import project_quadratic_tensor
from qgeom.validation.freeze import freeze_record
from qgeom.benchmarks.ulrich_nlhe.identifiability_grammar import candidates, NAMES
from qgeom.benchmarks.ulrich_nlhe.spectral_table_run import permitted_row, calibration_scales, authorize_validation, sha


class SpectralTableTests(unittest.TestCase):
    def test_affine_polynomial_jet_transformation(self):
        h=np.diag([-2.,1.5]);j=np.arange(8,dtype=float).reshape(2,2,2)
        j=(j+j.swapaxes(-1,-2))/2
        second=np.arange(16,dtype=float).reshape(2,2,2,2)
        second=(second+second.swapaxes(-1,-2))/2
        second=(second+second.swapaxes(0,1))/2
        transformed=affine_jets(h,j,second,center=1.2,base_center=-.25,scale=.7)
        q=np.array([.17,-.28])
        polynomial=lambda a,b,c:a+np.einsum('i,ijk->jk',q,b)+.5*np.einsum('i,j,ijkl->kl',q,q,c)
        np.testing.assert_allclose(polynomial(transformed['H0'],transformed['J'],transformed['Hessian']),
            1.2*np.eye(2)+.7*(polynomial(h,j,second)+.25*np.eye(2)),atol=1e-14)
        with self.assertRaises(ValueError):affine_jets(h,j,second,center=0,base_center=0,scale=-1)

    def test_structural_degrees_against_independent_primitive_rescaling(self):
        root=Path(__file__).resolve().parents[1]
        config=json.loads((root/'configs/ULRICH_NLHE_T006.json').read_text(encoding='utf-8'))
        rng=np.random.default_rng(602)
        g=rng.normal(size=(2,2,2,2));g=(g+g.swapaxes(-1,-2))/2
        o=rng.normal(size=g.shape);o=o-o.swapaxes(-1,-2)
        dg=rng.normal(size=(2,2,2,2));dg=(dg+dg.swapaxes(-1,-2))/2
        do=rng.normal(size=dg.shape);do=do-do.swapaxes(-1,-2)
        v=rng.normal(size=(2,2,2));h=rng.normal(size=g.shape);h=(h+h.swapaxes(-1,-2))/2
        _,base,_=candidates(dict(metric=g,curvature=o,velocities=v,hessians=h),dg,do)
        _,scaled,_=candidates(dict(metric=g,curvature=o,velocities=1.7*v,hessians=1.7*h),dg,do)
        ix=[NAMES.index(n) for n in config['canonical_order']]
        degree=[config['homogeneity_degrees'][n] for n in config['canonical_order']]
        np.testing.assert_allclose(rescale_homogeneous(base[:,ix],1.7,degree),scaled[:,ix],atol=2e-14)
        tensor=rng.normal(size=(2,11,2,2,2));tensor=(tensor+tensor.swapaxes(-1,-2))/2
        np.testing.assert_allclose(project_quadratic_tensor(rescale_homogeneous(tensor,.8,degree)).hall,
            rescale_homogeneous(project_quadratic_tensor(tensor).hall,.8,degree),atol=1e-14)

    def test_reserved_spectral_rows_blocked(self):
        rows=[dict(point_id=i,role='future_function_training' if i<96 else
            ('future_function_development' if i<128 else 'reserved_spectral_final_UNEVALUATED')) for i in range(160)]
        self.assertEqual(permitted_row(rows,0)['point_id'],0)
        self.assertEqual(permitted_row(rows,127)['point_id'],127)
        for i in range(128,160):
            with self.assertRaises(PermissionError):permitted_row(rows,i)
        with self.assertRaises(PermissionError):permitted_row(rows,-1)

    def test_calibration_only_normalization_and_restoration(self):
        full=np.arange(64*11,dtype=float).reshape(64,11)/40+1
        labels=np.linspace(.2,1.4,32);d,b=calibration_scales(full[:32],labels)
        full[32:]=1e20
        otherd,otherb=calibration_scales(full[:32],labels)
        np.testing.assert_array_equal(d,otherd);self.assertEqual(b,otherb)
        theta=np.linspace(-1,1,11);beta=b*theta/d
        np.testing.assert_allclose(full[:32]@beta,b*((full[:32]/d)@theta),atol=1e-14)
        with self.assertRaises(ValueError):calibration_scales(full,labels)
        with self.assertRaises(ValueError):calibration_scales(np.zeros((32,11)),labels)

    def test_validation_requires_immutable_freeze_and_transfer(self):
        root=Path(__file__).resolve().parents[1]
        directory=(Path(os.environ['QGEOM_OUTPUT_DIR'])/'validation_gate_fixture').resolve()
        self.assertTrue(directory.is_relative_to(root/'workflow/work/ULRICH_NLHE_T006'))
        directory.mkdir(exist_ok=False)
        with self.assertRaises(PermissionError):authorize_validation(directory,'design',0)
        freeze_record(directory/'COEFFICIENT_FREEZE.json',dict(design_sha256='design',point_id=0))
        transfer=dict(passed=False,coefficient_freeze_sha256=sha(directory/'COEFFICIENT_FREEZE.json'))
        (directory/'transfer_gate.json').write_text(json.dumps(transfer),encoding='utf-8')
        with self.assertRaises(PermissionError):authorize_validation(directory,'design',0)
        transfer['passed']=True
        (directory/'transfer_gate.json').write_text(json.dumps(transfer),encoding='utf-8')
        self.assertEqual(authorize_validation(directory,'design',0)['point_id'],0)
        with self.assertRaises(PermissionError):authorize_validation(directory,'changed_design',0)

    def test_generic_helper_and_tomography_import_boundaries(self):
        root=Path(__file__).resolve().parents[1]
        generic=ast.parse((root/'src/qgeom/core/affine.py').read_text(encoding='utf-8'))
        imports=[a.name for n in ast.walk(generic) if isinstance(n,ast.Import) for a in n.names]
        self.assertEqual(imports,['numpy'])
        self.assertFalse(any(isinstance(n,ast.ImportFrom) for n in ast.walk(generic)))
        adapter=ast.parse((root/'src/qgeom/benchmarks/ulrich_nlhe/spectral_table_run.py').read_text(encoding='utf-8'))
        modules=[n.module or '' for n in ast.walk(adapter) if isinstance(n,ast.ImportFrom)]
        self.assertIn('qgeom.discovery.tomography',modules)
        self.assertFalse(any('symbolic' in m or 'neural' in m or 'spline' in m for m in modules))
        calls=[ast.unparse(n.func) for n in ast.walk(adapter) if isinstance(n,ast.Call)]
        self.assertFalse(any('lstsq' in call for call in calls))
        self.assertNotIn('SpanAudit',calls)
        self.assertNotIn('calibration_scaling',calls)  # T005's three-group wrapper is not reused.


if __name__=='__main__':unittest.main(verbosity=2)
