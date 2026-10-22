"""Pure algebra checks for the prescribed-library/functional-learning bridge."""
import unittest

import numpy as np

from qgeom.discovery.hybrid import separate_candidate_library
from qgeom.geometry.intraband_library import EnergyFactor, IntrabandColumn
from qgeom.geometry.library_generator import Block, Column, EnergyAtom


def fixture():
    tangent = np.array([0., .2, -.3])
    dp = tangent[:, None, None]*np.array([[0., 1.], [1., 0.]])
    pj = {(): np.broadcast_to(np.diag([1., 0.]), dp.shape), (0,): dp}
    ev = {(): np.array([-2., -1., -3.]), (0,): np.array([.4, .5, -.2])}
    ec = {(): np.array([1., 2., 1.]), (0,): np.array([.7, .3, .6]),
          (0, 0): np.array([.2, -.1, .4]), (0, 0, 0): np.array([-.1, .2, .3])}
    gap = ec[()]-ev[()]
    context = dict(projector_jets=pj, pj=pj, energy_jets={0: ev, 1: ec},
                   gap=gap, epsV=ev, epsC=ec, Delta={(): gap}, cache={})
    geometry = (Block('g', (0, 0)),)
    columns = [
        Column((EnergyAtom(0, (0,)), EnergyAtom(1, (0,))), geometry),
        IntrabandColumn((EnergyFactor('Delta', ()), EnergyFactor('epsC', (0, 0))), geometry),
        IntrabandColumn((EnergyFactor('epsC', (0,)), EnergyFactor('epsC', (0, 0, 0))), ()),
    ]
    return columns, context


class HybridBridgeTests(unittest.TestCase):
    def test_exact_factorization_deduplication_and_zero_geometry(self):
        columns, context = fixture()
        result = separate_candidate_library(columns, context)
        self.assertEqual(result.geometry_names, ('g_xx', '1'))
        self.assertEqual(result.candidate_names, tuple(c.name for c in columns))
        np.testing.assert_array_equal(result.geometry_indices, [0, 0, 1])
        self.assertEqual(result.geometry_matrix.shape, (3, 2))
        self.assertEqual(result.energy_matrix.shape, (3, 3))
        expected = np.stack([c.evaluate(context) for c in columns], axis=-1)
        np.testing.assert_allclose(result.reconstruct_features(), expected, atol=2e-15)
        np.testing.assert_array_equal(result.geometry_matrix[:, 1], np.ones(3))
        self.assertEqual(result.geometry_matrix[0, 0], 0.)
        self.assertNotEqual(result.energy_matrix[0, 0], 0.)
        self.assertTrue(np.isfinite(result.energy_matrix).all())

    def test_coefficients_regroup_the_same_response_without_fitting(self):
        columns, context = fixture()
        result = separate_candidate_library(columns, context)
        constants = np.array([.7, -.2, .3])
        coefficients = result.coefficient_table(constants)
        expected = result.reconstruct_features() @ constants
        np.testing.assert_allclose(np.sum(result.geometry_matrix*coefficients, axis=-1), expected, atol=2e-15)
        np.testing.assert_allclose(coefficients[:, 0],
                                   .7*result.energy_matrix[:, 0]-.2*result.energy_matrix[:, 1], atol=2e-15)
        self.assertNotEqual(coefficients[0, 0], 0.)  # Zero G must not erase C.

    def test_single_point_and_extra_sample_axes_are_preserved(self):
        columns, context = fixture()
        # Pure energy factors can be scalar but geometry controls sample axes.
        context['epsC'] = {key: float(value[1]) for key, value in context['epsC'].items()}
        context['Delta'] = {(): 3.}
        result = separate_candidate_library(columns[1:], context)
        self.assertEqual(result.energy_matrix.shape, (3, 2))
        np.testing.assert_allclose(result.energy_matrix[:, 0], -.3, atol=2e-15)
        point = dict(context, pj={key: value[1] for key, value in context['pj'].items()})
        one = separate_candidate_library(columns[1:], point)
        self.assertEqual(one.geometry_matrix.shape, (2,))
        self.assertEqual(one.coefficient_table([1., 2.]).shape, (2,))
        batched = dict(context, pj={key: np.stack([value, value], axis=0)
                                   for key, value in context['pj'].items()})
        many = separate_candidate_library(columns[1:], batched)
        self.assertEqual(many.geometry_matrix.shape, (2, 3, 2))
        self.assertEqual(many.energy_matrix.shape, (2, 3, 2))
        self.assertEqual(many.coefficient_table([1., 2.]).shape, (2, 3, 2))

    def test_bad_shapes_nonfinite_values_and_ambiguous_contexts_fail(self):
        columns, context = fixture()
        with self.assertRaises(ValueError):
            separate_candidate_library([], context)
        with self.assertRaises(TypeError):
            separate_candidate_library([object()], context)
        with self.assertRaises(ValueError):
            separate_candidate_library([columns[0], columns[0]], context)
        bad = dict(context, gap=np.ones((3, 1)))
        with self.assertRaisesRegex(ValueError, 'shape'):
            separate_candidate_library(columns[:1], bad)
        with self.assertRaisesRegex(ValueError, 'finite'):
            separate_candidate_library(columns[:1], dict(context, gap=np.array([3., np.nan, 4.])))
        with self.assertRaisesRegex(ValueError, 'Singular'):
            separate_candidate_library(columns[:1], dict(context, gap=np.array([3., 0., 4.])))
        bad_pj = dict(context['pj'])
        bad_pj[(0,)] = context['pj'][(0,)] * 2
        with self.assertRaisesRegex(ValueError, 'identical projector jets'):
            separate_candidate_library(columns, dict(context, pj=bad_pj))
        result = separate_candidate_library(columns, context)
        for constants in ([1., 2.], [1., np.nan, 3.], [1., 2j, 3.]):
            with self.subTest(constants=constants), self.assertRaises(ValueError):
                result.coefficient_table(constants)


if __name__ == '__main__':
    unittest.main(verbosity=2)
