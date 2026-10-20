"""Inspect one shared, accounted optical calibration; do not repeat its work."""
import unittest
from qgeom.benchmarks.optical_tensor.calibration import get_calibration


class OpticalCalibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.m=get_calibration()

    def test_all_required_stages(self):
        self.assertEqual(self.m['status'],'READY_FOR_REVIEW',self.m.get('traceback'))
        self.assertEqual(self.m['completed_stages'],['design_freeze','raw_integrity','periodic','tomography','existing_smokes'])
        self.assertTrue(all(r['passed'] for r in self.m['checks']))

    def test_frozen_design_precedes_all_labels(self):
        events=self.m['events'];i=next(i for i,e in enumerate(events) if e['event']=='RAW_LABEL_START')
        files={e['file'] for e in events[:i] if e['event']=='FROZEN'}
        self.assertEqual(files,{'CONVENTIONS_FREEZE.json','LOCAL_DESIGN_FREEZE.json','PERIODIC_CONTROL_FREEZE.json'})

    def test_six_columns_full_and_half_rank(self):
        rows=self.m['design_rank_condition'];self.assertEqual(len(rows),12)
        for row in rows:
            self.assertEqual(row['rank'],6)
            self.assertLessEqual(row['condition'],100)
            self.assertEqual(len(row['column_scales']),6)

    def test_ordered_pairs_and_independent_current_trace(self):
        names={r['name'] for r in self.m['raw_optical_tensor_checks']}
        self.assertTrue({'brute_force_current_trace','ordered_pair_lower_upper','ordered_pair_upper_lower','ordered_pair_sum'}<=names)
        self.assertTrue(all(r['passed'] for r in self.m['raw_optical_tensor_checks']))

    def test_eigensystems_occupations_and_real_labels(self):
        checks=self.m['checks']
        for name in ('H_hermiticity','J_hermiticity','eigensystem_residual','orthogonality','fixed_occupations','global_gap_and_filling','real_label'):
            rows=[r for r in checks if r['name']==name]
            self.assertTrue(rows,name);self.assertTrue(all(r['passed'] for r in rows),name)

    def test_absorptive_hermiticity(self):
        rows=[r for r in self.m['raw_optical_tensor_checks'] if r['name']=='absorptive_hermiticity']
        self.assertEqual(len(rows),11)
        self.assertTrue(all(r['absolute_norm']<=1e-11 for r in rows))

    def test_gauge_invariance(self):
        rows=self.m['gauge_diagnostics'];self.assertEqual(len(rows),12)
        self.assertTrue(all(r['passed'] for r in rows))

    def test_periodic_orientation_only(self):
        rows=self.m['periodic_diagnostics'];self.assertEqual(len(rows),2)
        self.assertEqual({r['N'] for r in rows},{12})
        self.assertEqual({r['omega'] for r in rows},{.8})
        self.assertEqual({r['eta'] for r in rows},{.12})
        self.assertTrue(all(r['minimum_gap']>0 for r in rows))

    def test_tomography_both_targets_every_setting(self):
        rows=self.m['tomography_calibration'];self.assertEqual(len(rows),8)
        self.assertEqual({r['target'] for r in rows},{'real_absorptive_xx','imag_absorptive_xy'})
        self.assertEqual({r['spectrum'] for r in rows},{0,1,2,3})
        for row in rows:
            self.assertEqual(row['columns'],['g_xx','g_yy','g_xy','Omega_xy','v_lower_x_sq','v_upper_x_sq'])
            self.assertEqual(len(row['coefficients']),6)
            self.assertTrue(row['accepted'])
            self.assertLessEqual(row['physical_reconstruction']['tested_value'],1e-10)
            self.assertLessEqual(row['physical_subset_disagreement']['tested_value'],1e-8)

    def test_common_apis_and_existing_smokes(self):
        rows={r['name']:r for r in self.m['checks']}
        for name in ('same_common_builder','same_common_tomography','existing_q1_smoke','existing_dc_smoke','existing_xiang_band_smoke','existing_xiang_orbital_smoke'):
            self.assertTrue(rows[name]['passed'])

    def test_import_audit_and_negative_controls(self):
        rows={r['name']:r for r in self.m['checks']}
        for name in ('transitive_import_audit','audit_detects_indirect_geometry_leak','audit_detects_benchmark_leak','invalid_input_guards','immutable_freeze_guard'):
            self.assertTrue(rows[name]['passed'])

    def test_no_subsequent_experiment(self):
        self.assertFalse(self.m['source_answer_compared'])
        self.assertFalse(self.m['final_test_exposure'])
        self.assertEqual(self.m['learned_coefficient_functions'],0)


if __name__=='__main__': unittest.main()
