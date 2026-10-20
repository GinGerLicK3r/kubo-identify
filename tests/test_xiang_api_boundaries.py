"""Evidence that the Xiang adapter uses existing common APIs and boundaries."""
import unittest
from qgeom.benchmarks.xiang_2024_ff.calibration import get_calibration


class ApiBoundaryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.metrics=get_calibration()

    def test_actual_function_identity_and_old_tiny_smoke(self):
        checks={r['name']:r for r in self.metrics['checks']}
        for name in ('same_actual_dataset_function','same_actual_tomography_function','existing_dc_tiny_smoke'):
            self.assertTrue(checks[name]['passed'])
        self.assertIn('common_api',self.metrics['completed_stages'])

    def test_transitive_audit_and_injected_failures(self):
        checks={r['name']:r for r in self.metrics['checks']}
        for name in ('transitive_import_boundaries','audit_detects_injected_leak','audit_detects_reverse_import'):
            self.assertTrue(checks[name]['passed'])

    def test_source_hashes_and_no_extra_experiment(self):
        hashes=[r for r in self.metrics['checks'] if r['name'].startswith('source_hash:')]
        self.assertGreater(len(hashes),10)
        self.assertTrue(all(r['passed'] for r in hashes))
        self.assertFalse(self.metrics['source_answer_compared'])
        self.assertFalse(self.metrics['prior_experiments_rerun'])
        self.assertEqual(self.metrics['smooth_models_fitted'],0)
        self.assertEqual(self.metrics['final_test_exposures'],0)


if __name__=='__main__': unittest.main()
