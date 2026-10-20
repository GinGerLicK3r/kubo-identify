"""Inspect the single frozen, common-solver tomography run; never refit here."""
import unittest
from qgeom.benchmarks.xiang_2024_ff.calibration import get_calibration


class TomographyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.metrics=get_calibration()

    def test_designs_frozen_before_any_labels(self):
        events=self.metrics['events']
        label_index=next(i for i,e in enumerate(events) if e['event']=='RAW_LABEL_EVALUATION_START')
        frozen={e['file'] for e in events[:label_index] if e['event']=='FROZEN'}
        self.assertEqual(frozen,{'PERIODIC_CALIBRATION_FREEZE.json','LOCAL_JET_BANK_FREEZE.json'})

    def test_all_fixed_spectra_and_physical_coefficients(self):
        rows=self.metrics['tomography_coefficients']
        self.assertEqual(len(rows),8*(4+3))
        self.assertEqual({r['spectrum'] for r in rows},set(range(8)))
        self.assertTrue(all(r['column_scale']>0 and not r['source_answer_compared'] for r in rows))

    def test_full_and_half_designs_and_reconstruction(self):
        rows=self.metrics['tomography_rank_condition']
        self.assertEqual(len(rows),16)
        for row in rows:
            with self.subTest(component=row['component'],spectrum=row['spectrum']):
                count=4 if row['component']=='xx' else 3
                self.assertTrue(row['accepted'])
                self.assertEqual(row['rank'],count)
                self.assertEqual(row['subset_ranks'],[count,count])
                self.assertLessEqual(max(row['condition'],*row['subset_conditions']),25.)
                self.assertLessEqual(row['physical_reconstruction_relative'],1e-10)
                self.assertLessEqual(row['physical_subset_relative'],1e-8)


if __name__=='__main__': unittest.main()
