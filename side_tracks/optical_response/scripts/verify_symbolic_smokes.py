"""Four existing tiny preservation checks, only after the symbolic freeze.

This verification-only script neither selects nor modifies any symbolic model.
It is run separately so no microscopic smoke labels exist before the freeze.
"""
import json
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom.benchmarks.optical_tensor.symbolic_distillation import ROOT,WORK,stage_access,read,write,sha

if os.environ.get('QGEOM_TASK_ID')!='OPTICAL_SYMBOLIC_T001' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
    raise PermissionError('Use the accounted symbolic runner')
stage_access('periodic_final')
if read(WORK/'metrics.json')['status']!='READY_FOR_REVIEW':raise PermissionError('Complete prospective gates first')


class ExistingSmokeChecks(unittest.TestCase):
    def test_q1_tiny_grid(self):
        from qgeom.benchmarks.q1_two_band.run import smoke
        result=smoke();gold=read(ROOT/'tests/fixtures/framework_golden.json')
        expected=np.asarray(gold['q1_label_real']).ravel()+1j*np.asarray(gold['q1_label_imag']).ravel()
        np.testing.assert_allclose(result.raw_labels,expected,atol=1e-12,rtol=1e-10)
        self.assertEqual(result.structure_matrix.shape,(64,4))

    def test_dc_two_spectra_eight_jets(self):
        from qgeom.benchmarks.mitscherling_dc.run import smoke
        data,result=smoke();self.assertTrue(result.accepted);self.assertEqual(data.raw_labels.shape,(16,))

    def test_xiang_saved_three_matrix_control(self):
        from qgeom.benchmarks.xiang_2024_ff import observable as xiang
        with np.load(ROOT/'workflow/outbox/XIANG_FF_T001/control_complex_responses.npz',allow_pickle=False) as s:
            raw=xiang.bare_band_data(s['H'],s['J'])
            np.testing.assert_allclose(xiang.band_harmonic_response(raw,.37)['chi'],s['chi_L1_0_1'],atol=1e-12,rtol=1e-10)
            np.testing.assert_allclose(xiang.orbital_liouville_response(raw,.37)['chi'],s['chi_L2_0_1'],atol=1e-12,rtol=1e-10)

    def test_optical_saved_single_jet_control(self):
        from qgeom.observables.optical import optical_tensor
        cfg=read(ROOT/'configs/OPTICAL_T001.json')['spectral_exposed'][0]
        with np.load(ROOT/'workflow/outbox/OPTICAL_T001/raw_control.npz',allow_pickle=False) as s:
            result=optical_tensor(s['H'],s['J'],cfg['omega'],cfg['eta'],[1,0])
            np.testing.assert_allclose(result['sigma'],s['sigma'],atol=1e-12,rtol=1e-10)
            np.testing.assert_allclose(result['ordered_terms'],s['ordered_terms'],atol=1e-12,rtol=1e-10)


if __name__=='__main__':
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(ExistingSmokeChecks)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    write(Path(os.environ['QGEOM_OUTPUT_DIR'])/'smoke_summary.json',{
        'tests':result.testsRun,'failures':len(result.failures),'errors':len(result.errors),
        'status':'PASSED' if result.wasSuccessful() else 'FAILED','verification_only':True,
        'new_spectra':False,'full_calibrations_rerun':False,'post_freeze':True,
        'script_sha256':sha(Path(__file__)),'discovery_sha256':sha(WORK/'OPTICAL_SYMBOLIC_T001_DISCOVERY_FREEZE.json')})
    raise SystemExit(0 if result.wasSuccessful() else 1)
