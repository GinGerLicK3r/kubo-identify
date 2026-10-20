"""Frozen abstract-projector and mixed-source tests; use the accounted runner."""
import ast
import csv
import inspect
import itertools
import json
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom.observables.tensor_projection import project_quadratic_tensor, quadratic_current, cubic_power
from qgeom.observables.nonlinear_dc import quadratic_dc_at_energy, retarded_green, spectral_density
from test_nonlinear_dc_raw import fixture, explicit_eigenbasis_trace
from qgeom.validation.freeze import require_frozen_record

ROOT=Path(__file__).resolve().parents[1]


def freeze():
    return require_frozen_record(ROOT/'workflow/work/ULRICH_NLHE_T002/T002_DESIGN_FREEZE.json')


def record(name,row):
    if not os.environ.get('QGEOM_OUTPUT_DIR'): return
    path=Path(os.environ['QGEOM_OUTPUT_DIR'])/(name+'.csv');exists=path.exists()
    with path.open('a',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(row))
        if not exists:writer.writeheader()
        writer.writerow(row)


def full_symmetrization(raw):
    prefix=tuple(range(raw.ndim-3));axes=tuple(range(raw.ndim-3,raw.ndim))
    return sum(raw.transpose(prefix+tuple(axes[i] for i in p)) for p in itertools.permutations(range(3)))/6


class AlgebraTests(unittest.TestCase):
    def cases(self):
        rng=np.random.default_rng(freeze()['random_tensor_seed'])
        for d in (2,3,4):
            raw=rng.normal(size=(3,d,d,d));raw=(raw+raw.swapaxes(-1,-2))/2
            yield d,raw

    def assertResidual(self,name,d,actual,expected,scale):
        absolute=float(np.max(np.abs(actual-expected)))
        relative=absolute/max(1.,float(np.max(np.abs(scale))))
        passed=relative<=1e-12
        record('algebra_projection_checks',dict(dimension=d,check=name,normalized_error=relative,absolute_error=absolute,passed=passed))
        self.assertTrue(passed,(name,d,relative))

    def test_complementary_projectors_in_dimensions_two_three_four(self):
        for d,raw in self.cases():
            p=project_quadratic_tensor(raw)
            po=project_quadratic_tensor(p.ohmic);ph=project_quadratic_tensor(p.hall)
            for name,actual,expected in [
                ('six_permutation_reference',p.ohmic,full_symmetrization(raw)),
                ('PO_squared',po.ohmic,p.ohmic),('PH_squared',ph.hall,p.hall),
                ('PO_PH',ph.ohmic,np.zeros_like(raw)),('PH_PO',po.hall,np.zeros_like(raw)),
                ('PO_plus_PH',p.ohmic+p.hall,raw),
                ('hall_input_exchange',p.hall,p.hall.swapaxes(-1,-2)),
                ('fully_symmetric_has_no_hall',project_quadratic_tensor(full_symmetrization(raw)).hall,np.zeros_like(raw)),
                ('zero_symmetric_part_has_no_ohmic',project_quadratic_tensor(raw-full_symmetrization(raw)).ohmic,np.zeros_like(raw)),
            ]:
                self.assertResidual(name,d,actual,expected,raw)
            prefix=tuple(range(p.ohmic.ndim-3));axes=tuple(range(p.ohmic.ndim-3,p.ohmic.ndim))
            for permutation in itertools.permutations(range(3)):
                reordered=p.ohmic.transpose(prefix+tuple(axes[i] for i in permutation))
                self.assertResidual('ohmic_symmetry_'+''.join(map(str,permutation)),d,p.ohmic,reordered,raw)

    def test_power_current_and_two_dimensional_identities(self):
        design=freeze()
        for d,raw in self.cases():
            p=project_quadratic_tensor(raw)
            for i,e in enumerate(design['fields_by_dimension'][str(d)]):
                e=np.asarray(e)
                power=cubic_power(p.hall,e)
                reference=np.einsum('...abc,a,b,c->...',raw,e,e,e)
                projected=np.einsum('...abc,a,b,c->...',p.ohmic,e,e,e)
                self.assertResidual('zero_hall_power_'+str(i),d,power,np.zeros_like(power),np.abs(raw).max()*max(1.,np.linalg.norm(e)**3))
                self.assertResidual('ohmic_preserves_power_'+str(i),d,reference,projected,np.abs(raw).max()*max(1.,np.linalg.norm(e)**3))
                self.assertEqual(quadratic_current(raw,e).shape,(3,d))
            if d==2:
                self.assertResidual('Hall_yxx_component_identity',d,p.hall[...,1,0,0],(2/3)*(raw[...,1,0,0]-raw[...,0,0,1]),raw)
                self.assertResidual('Hall_xxy_component_identity',d,p.hall[...,0,0,1],-.5*p.hall[...,1,0,0],raw)

    def test_invalid_inputs_are_rejected(self):
        bad=np.zeros((2,2,2));bad[0,0,1]=1
        for value in [np.zeros((2,2)),np.zeros((2,3,2)),np.zeros((0,2,2,2)),bad,
                      np.full((2,2,2),np.nan),np.full((2,2,2),np.inf),np.ones((2,2,2),dtype=complex)]:
            with self.subTest(shape=value.shape),self.assertRaises(ValueError): project_quadratic_tensor(value)
        with self.assertRaises(ValueError):project_quadratic_tensor(np.zeros((2,2,2)),input_symmetric=False)
        with self.assertRaises(ValueError):project_quadratic_tensor(np.zeros((2,2,2)),rtol=-1)
        for field in [[1], [1,np.inf], np.array([1,1j])]:
            with self.assertRaises(ValueError):quadratic_current(np.zeros((2,2,2)),field)

    def test_input_shape_and_values_are_preserved(self):
        for _,raw in self.cases():
            old=raw.copy();p=project_quadratic_tensor(raw)
            np.testing.assert_array_equal(raw,old)
            self.assertEqual(p.hall.shape,raw.shape);self.assertEqual(p.ohmic.shape,raw.shape)
            self.assertFalse(np.shares_memory(p.hall,raw));self.assertFalse(np.shares_memory(p.ohmic,raw))

    def test_projector_source_dependency_boundary(self):
        import qgeom.observables.tensor_projection as module
        tree=ast.parse(inspect.getsource(module))
        imports=[]
        for node in ast.walk(tree):
            if isinstance(node,ast.ImportFrom):imports.append(node.module or '')
            elif isinstance(node,ast.Import):imports.extend(n.name for n in node.names)
        self.assertEqual(set(imports),{'dataclasses','numpy'})


class MixedSourceTests(unittest.TestCase):
    def test_frozen_xxy_fixture_and_all_three_vertex_mutations(self):
        # Reuse the T001 seed-913 fixture, without inventing a favorable matrix.
        h,hx,hy,_,hxy=fixture()
        self.assertTrue(np.min(np.diff(np.linalg.eigvalsh(h)))>0)
        kw=dict(energy=.21,chemical_potential=.43,gamma=.29)
        reference=explicit_eigenbasis_trace(h,hx,hx,hy,hxy,.21,.43,.29)
        actual=quadratic_dc_at_energy(h,hx,hx,hy,hxy,**kw)
        self.assertAlmostEqual(float(actual),float(reference),places=11)
        gr=retarded_green(h,.21,.43,.29)
        mutants={
            'missing_Hxy':quadratic_dc_at_energy(h,hx,hx,hy,np.zeros_like(hxy),**kw),
            'doubled_Hxy':quadratic_dc_at_energy(h,hx,hx,hy,2*hxy,**kw),
            # Remove only the second source ordering; keep the full contact.
            'missing_exchange':np.trace(spectral_density(gr)@hx@(-gr@gr)@(hx@gr@hy+hxy)).real,
        }
        threshold=freeze()['mutation_detection_relative']*max(abs(float(reference)),1e-10)
        for name,value in mutants.items():
            delta=abs(float(value-reference));passed=delta>threshold
            record('mixed_vertex_mutation_checks',dict(fixture='T001_seed913',mutation=name,reference=float(reference),mutated=float(value),absolute_difference=delta,threshold=threshold,detected=passed))
            self.assertTrue(passed,(name,delta,threshold))


if __name__=='__main__':unittest.main(verbosity=2,failfast=True)
