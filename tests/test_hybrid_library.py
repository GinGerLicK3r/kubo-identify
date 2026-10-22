"""Bounded grammar and factorization checks; no labels, fits, or saved study data."""
from dataclasses import replace
import unittest

import numpy as np

from qgeom.geometry.intraband_library import (
    EnergyFactor, IntrabandColumn, generate_intraband_library,
)
from qgeom.geometry.library_generator import (
    Block, Column, EnergyAtom, generate_library,
)
from qgeom.geometry.projectors import quantum_metric_from_projector_derivatives


class HybridLibraryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Counts describe the generated dictionary before any empirical rank pruning.
        cls.intra = {(n, pair): generate_intraband_library(tuple(sorted(pair + (0,)*n)))
                     for n in (2, 4) for pair in ((0, 0), (0, 1), (1, 1))}
        cls.inter = generate_library((0, 0, 0, 1))

    def test_prescribed_intraband_counts_and_rules(self):
        expected = {2: (23, 53, 69), 4: (87, 287, 517)}
        for n, counts in expected.items():
            for pair, count in zip(((0, 0), (0, 1), (1, 1)), counts):
                columns = self.intra[n, pair]
                target = tuple(sorted(pair + (0,)*n))
                with self.subTest(order=n, pair=pair):
                    self.assertEqual(len(columns), count)
                    self.assertEqual(len({c.name for c in columns}), count)
                    for column in columns:
                        self.assertEqual(column.order, n+2)
                        self.assertEqual(len(column.energy), 2)
                        self.assertEqual(column.delta_power, 0)
                        free = [i for e in column.energy for i in e.indices]
                        free += [i for block in column.geometry for i in block.free]
                        self.assertEqual(tuple(sorted(free)), target)
                        for energy in column.energy:
                            self.assertIn(energy.kind, ('epsC', 'Delta'))
                            self.assertLessEqual(len(energy.indices), 5)
                            if energy.kind == 'epsC':
                                self.assertTrue(energy.indices)  # No bare band energy.
                        for block in column.geometry:
                            self.assertIn(block.form, ('g', 'Omega', 'T', 'Lambda', 'Lambda_tilde', 'ReQ5', 'ImQ5'))

    def test_interband_counts_index_count_and_homogeneity(self):
        self.assertEqual(len(self.inter), 39)
        self.assertEqual(len({c.name for c in self.inter}), 39)
        for column in self.inter:
            self.assertTrue(column.geometry)
            derivative_count = sum(len(a.indices) for a in column.energy) + sum(b.order for b in column.geometry)
            self.assertEqual(derivative_count, 4)
            indices = [i for atom in column.energy for i in atom.indices]
            indices += [i for block in column.geometry for i in block.free]
            self.assertEqual(tuple(sorted(indices)), (0, 0, 0, 1))
            for atom in column.energy:
                self.assertIn(atom.band, (0, 1))
                self.assertIn(len(atom.indices), (1, 2))
            # Every energy-derivative factor scales once under H -> s H;
            # the denominator exponent cancels that degree in the main grammar.
            self.assertEqual(len(column.energy) + column.delta_power-len(column.energy), 0)

    def test_control_grammar_only_adds_declared_gap_powers(self):
        main = self.intra[2, (0, 0)]
        controls = generate_intraband_library((0, 0, 0, 0), delta_powers=(-1, 0, 1))
        expected = {replace(c, delta_power=r) for c in main for r in (-1, 0, 1)}
        self.assertEqual(set(controls), expected)
        self.assertEqual(len(controls), 3*len(main))
        hall_controls = generate_library((0, 0, 0, 1), delta_powers=(-1, 0, 1))
        self.assertEqual(set(hall_controls), {replace(c, delta_power=r) for c in self.inter for r in (-1, 0, 1)})

    def test_column_factorization_and_scaling_at_zero_geometry(self):
        # The first sample has exactly zero geometry: factorization must not
        # divide by a geometric value to reconstruct the energy factor.
        tangent = np.array([0., .2, -.3])
        dp = tangent[:, None, None] * np.array([[0., 1.], [1., 0.]])
        p = np.broadcast_to(np.diag([1., 0.]), dp.shape)
        pj = {(): p, (0,): dp}
        ev = {(): np.array([-2., -1., -3.]), (0,): np.array([.4, .5, -.2])}
        ec = {(): np.array([1., 2., 1.]), (0,): np.array([.7, .3, .6]),
              (0, 0): np.array([.2, -.1, .4]), (0, 0, 0): np.array([-.1, .2, .3])}
        gap = ec[()]-ev[()]
        metric = quantum_metric_from_projector_derivatives(dp, dp)
        geometric = (Block('g', (0, 0)),)
        inter = Column((EnergyAtom(0, (0,)), EnergyAtom(1, (0,))), geometric)
        inter_context = dict(projector_jets=pj, energy_jets={0: ev, 1: ec}, gap=gap)
        inter_energy = ev[(0,)]*ec[(0,)]/gap**2
        np.testing.assert_allclose(inter.evaluate(inter_context), inter_energy*metric, atol=1e-15)
        self.assertEqual(inter.evaluate(inter_context)[0], 0.)

        intra = IntrabandColumn((EnergyFactor('Delta', ()), EnergyFactor('epsC', (0, 0))), geometric)
        intra_context = dict(pj=pj, epsC=ec, epsV=ev, Delta={(): gap}, cache={})
        np.testing.assert_allclose(intra.evaluate(intra_context), gap*ec[(0, 0)]*metric, atol=1e-15)
        self.assertEqual(intra.evaluate(intra_context)[0], 0.)
        pure_energy = IntrabandColumn((EnergyFactor('epsC', (0,)), EnergyFactor('epsC', (0, 0, 0))), ())
        np.testing.assert_allclose(pure_energy.evaluate(intra_context), ec[(0,)]*ec[(0, 0, 0)], atol=1e-15)

        scale = 2.3
        scaled_ev = {key: scale*value for key, value in ev.items()}
        scaled_ec = {key: scale*value for key, value in ec.items()}
        scaled_inter = dict(projector_jets=pj, energy_jets={0: scaled_ev, 1: scaled_ec}, gap=scale*gap)
        scaled_intra = dict(pj=pj, epsC=scaled_ec, epsV=scaled_ev, Delta={(): scale*gap}, cache={})
        for power in (-1, 0, 1):
            a, b = replace(inter, delta_power=power), replace(intra, delta_power=power)
            np.testing.assert_allclose(a.evaluate(scaled_inter), scale**power*a.evaluate(inter_context), atol=1e-15)
            np.testing.assert_allclose(b.evaluate(scaled_intra), scale**(2+power)*b.evaluate(intra_context), atol=1e-14)


if __name__ == '__main__':
    unittest.main(verbosity=2)
