"""Supported user entry points and input contracts, without research reruns."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from qgeom.__main__ import main
from qgeom.discovery.pipeline import DiscoveryDataset, fit_smooth_coefficients


class PublicExamples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            result = main(['demo', 'all'])
        if result != 0:
            raise AssertionError('Demo command failed')
        cls.results = json.loads(output.getvalue())

    def test_all_documented_examples_pass(self):
        self.assertEqual(set(self.results), {'q1', 'dc', 'sparse', 'function', 'rational'})
        self.assertTrue(all(row['status'] == 'PASS' for row in self.results.values()))

    def test_dataset_and_local_tomography(self):
        self.assertEqual(self.results['q1']['rows'], 64)
        self.assertEqual(self.results['q1']['channels'], 4)
        self.assertLess(self.results['dc']['maximum_reconstruction_error'], 1e-10)

    def test_sparse_support_and_coefficient_recovery(self):
        self.assertEqual(self.results['sparse']['support'], [0, 1, 2])
        np.testing.assert_allclose(self.results['sparse']['coefficients'], [2, .5, -.75, 0, 0], atol=1e-10)

    def test_smooth_selection_prediction_and_serialization(self):
        self.assertEqual(self.results['function']['dependency'], {'amplitude': ['x']})
        self.assertLess(self.results['function']['relative_l2'], 1e-10)
        self.assertEqual(self.results['function']['serialization'], 'PASS')

    def test_rational_prediction_without_experimental_backend(self):
        self.assertEqual(self.results['rational']['backend'], 'monomial')
        self.assertLess(self.results['rational']['development_relative_l2'], 1e-10)
        self.assertTrue(self.results['rational']['numerical_pole_screen'])
        self.assertEqual(self.results['rational']['serialization'], 'PASS')

    def test_bad_cli_input_exits_nonzero(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as failure:
            main(['demo', 'unknown'])
        self.assertEqual(failure.exception.code, 2)


class InputContracts(unittest.TestCase):
    @staticmethod
    def inputs():
        return dict(raw_labels=[1., 2.], structure_matrix=[[1.], [2.]],
                    spectral_coordinates={'x': [0., 1.]}, group_ids=['a', 'b'],
                    split_ids=['train', 'validation'], provenance={})

    def test_aligned_arrays_are_normalized(self):
        dataset = DiscoveryDataset(**self.inputs())
        self.assertEqual(dataset.raw_labels.shape, (2,))
        self.assertEqual(dataset.structure_matrix.shape, (2, 1))

    def test_invalid_data_rejected_before_fitting(self):
        for change in ({'raw_labels': []}, {'raw_labels': [[1., 2.]]},
                       {'structure_matrix': [[1.]]}, {'structure_matrix': [[np.nan], [2.]]},
                       {'raw_labels': [np.inf, 2.]}, {'group_ids': ['a']}, {'split_ids': []},
                       {'spectral_coordinates': {}}, {'spectral_coordinates': {'x': [1.]}},
                       {'spectral_coordinates': {'x': [0., np.nan]}}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                DiscoveryDataset(**dict(self.inputs(), **change))

    def test_invalid_coefficient_tables_raise_clear_errors(self):
        with self.assertRaisesRegex(ValueError, 'At least one'):
            fit_smooth_coefficients({}, {}, {}, {}, {})
        with self.assertRaisesRegex(ValueError, 'learner configuration'):
            fit_smooth_coefficients({'x': [0, 1]}, {'c': [1, 2]}, {}, {}, {})
        with self.assertRaisesRegex(ValueError, 'same one-dimensional shape'):
            fit_smooth_coefficients({'x': [0]}, {'c': [1, 2]}, {'c': ['x']}, {}, {'c': {}})


if __name__ == '__main__':
    unittest.main()
