"""Run the frozen calibration once; inspect its saved raw-response checks."""
import unittest
from qgeom.benchmarks.xiang_2024_ff.calibration import get_calibration


class RawFrequencyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.metrics=get_calibration()

    def test_completed_integrity_gates(self):
        self.assertEqual(self.metrics['status'],'READY_FOR_REVIEW',self.metrics.get('traceback'))
        self.assertIn('raw_integrity',self.metrics['completed_stages'])
        self.assertTrue(all(c['passed'] for c in self.metrics['checks']))

    def test_signed_complex_responses_and_gauge(self):
        rows=self.metrics['raw_backend_crosschecks']
        names={r['name'] for r in rows}
        self.assertTrue({'full_tensor_L1_L2','signed_frequency_conjugation','gauge_phase_response',
                         'commuting_current_zero','regulated_L1_L2'}<=names)
        self.assertTrue(all(r['passed'] for r in rows))

    def test_harmonic_phase_and_factor_of_two(self):
        rows=self.metrics['harmonic_checks']
        self.assertEqual(len(rows),24)
        self.assertEqual(len({r['phase'] for r in rows}),4)
        self.assertTrue(all(r['passed'] for r in rows))

    def test_independent_geometry(self):
        rows=self.metrics['spectral_geometry_checks']
        self.assertEqual(len(rows),6)
        self.assertTrue(all(r['passed'] for r in rows))

    def test_regulator_limit(self):
        rows=self.metrics['regulator_checks']
        self.assertEqual([r['eta_over_gap'] for r in rows],[1e-3,1e-4,1e-5])
        errors=[r['tested_value'] for r in rows]
        self.assertTrue(all(a>b>0 for a,b in zip(errors,errors[1:])))

    def test_exact_periodic_scope(self):
        rows=self.metrics['periodic_calibration']
        self.assertEqual(len(rows),18)
        self.assertEqual({r['N'] for r in rows},{24})
        self.assertEqual({r['rows'] for r in rows},{576})
        self.assertEqual({r['model'] for r in rows},{'XCal1','XCal2','XCal3'})


if __name__=='__main__': unittest.main()
