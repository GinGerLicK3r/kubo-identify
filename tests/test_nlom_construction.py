"""Small algebraic controls; no benchmark reruns or extra Floquet eigensolves."""
import ast
from pathlib import Path
import unittest
import numpy as np
from qgeom.core.embedded_lattice import open_rectangular_lattice
from qgeom.observables.liouville import solve_liouville
from qgeom.observables.magnetic_source import magnetic_moment,bond_current_moment,peierls_hamiltonian
from qgeom.observables.perturbative_density import second_order_density,lehmann_density
from qgeom.validation.floquet_reference import sambe_matrix


class ConstructionControls(unittest.TestCase):
    def test_old_zero_frequency_guard_retained(self):
        with self.assertRaisesRegex(ValueError,'nonzero'):
            solve_liouville(np.diag([-2.,2.]),np.zeros((2,2)),0.)

    def test_source_sign_and_all_embedded_bonds(self):
        h=np.array([[2.,.4+.2j],[.4-.2j,-2.]])
        positions=np.array([[.3,.2],[-.1,.5]])
        x,y=[np.diag(positions[:,i]) for i in range(2)]
        moment=magnetic_moment(h,positions)
        self.assertAlmostEqual(moment[0,1],-.5j*(.3*.5-.2*(-.1))*h[0,1])
        np.testing.assert_allclose(moment,bond_current_moment(h,x,y),atol=1e-14)
        b=1e-5
        np.testing.assert_allclose(-(peierls_hamiltonian(h,positions,b)-peierls_hamiltonian(h,positions,-b))/(2*b),moment,atol=1e-10)

    def test_zero_output_has_population_correction(self):
        h=np.diag([-2.,2.]);v=np.array([[0.,.5],[.5,0.]])
        out=second_order_density(h,v,.6);r=out['rho20']
        expected=.25*((4-.6)**-2+(4+.6)**-2)
        np.testing.assert_allclose(np.diag(r),[-expected,expected],rtol=1e-12,atol=1e-14)
        np.testing.assert_allclose(r,lehmann_density(h,v,.6)['rho20'],atol=1e-14)

    def test_irrelevant_same_occupation_resonance(self):
        h=np.diag([-3.,-2.,2.,3.]);v=np.zeros((4,4));v[0,2]=v[2,0]=.2
        out=second_order_density(h,v,1.)
        self.assertEqual(out['first_order_routes'],['projected_same_occupation_resonance']*2)
        np.testing.assert_allclose(out['rho20'],lehmann_density(h,v,1.)['rho20'],atol=1e-14)

    def test_commuting_drive_and_resonant_input_rejection(self):
        h=np.diag([-2.,2.])
        np.testing.assert_allclose(second_order_density(h,np.diag([.2,.3]),.6)['rho20'],0.,atol=1e-14)
        with self.assertRaises(ValueError):second_order_density(h,np.eye(2),2.)

    def test_sambe_convention_without_eigensolve(self):
        h=np.diag([-2.,2.]);v=np.array([[0.,.2j],[.3,0.]])
        f=sambe_matrix(h,v,.7,.01,1)
        np.testing.assert_array_equal(f[:2,:2],h+.7*np.eye(2))
        np.testing.assert_array_equal(f[2:4,:2],.01*v)
        np.testing.assert_array_equal(f[:2,2:4],.01*v.conj().T)
        np.testing.assert_array_equal(f,f.conj().T)

    def test_open_assembly_order_and_reverse_bond_guard(self):
        out=open_rectangular_lattice((2,1),[[.1,0]],[[2.]], [((1,0),[[.3j]])])
        self.assertEqual(out.hamiltonian[1,0],.3j)
        self.assertEqual(out.hamiltonian[0,1],-.3j)
        np.testing.assert_allclose(out.positions,[[-.4,0],[.6,0]])
        with self.assertRaises(ValueError):
            open_rectangular_lattice((2,1),[[0,0]],[[2.]], [((1,0),[[.3]]),((-1,0),[[.3]])])

    def test_raw_import_boundaries(self):
        root=Path(__file__).resolve().parents[1]/'src/qgeom'
        for rel in ['observables/magnetic_source.py','observables/perturbative_density.py','validation/floquet_reference.py']:
            tree=ast.parse((root/rel).read_text(encoding='utf-8'))
            modules=[n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
            self.assertFalse(any(s and any(x in s for x in ['geometry','discovery','benchmarks']) for s in modules))

if __name__=='__main__':unittest.main()
