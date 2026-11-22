"""Phase 5 (user's lane): the conserved-current correction to the order-q² interband summand.

Checks of studies/phu/phase5/correction.py on small development models with exact jets:
- the midpoint copy of the series equals studies/phu/interband/labels.py exactly;
- the conserved and midpoint labels agree at the orders q^0 and q^1;
- the correction (weight-difference series) equals the difference of the two labels and both closed forms of
  Appendix B3 of the Phase 5 specification, and is real and antisymmetric in i, j;
- the frozen trace formula (block form) reproduces the correction.
"""
import itertools
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
# Other study tests load modules with the same names (labels, common) from other study folders; drop them so that the
# Phase 3b-4b ones are loaded here (common = fourth_order, labels = interband, as Phase 4b and 5 use them).
for _m in ('labels', 'common', 'common4b', 'common5', 'census_tools', 'blocks', 'named_columns', 'translate',
           'named_result', 'g_fit', 'label_library', 'fit_tools', 'library_eval', 'correction', 'd_trace', 'frozen5'):
    sys.modules.pop(_m, None)
for _p in ('interband', 'fourth_order', 'q2_named', 'phase5'):
    sys.path.insert(0, str(ROOT/'studies'/'phu'/_p))

import common5  # noqa: E402,F401  (paths to the Phase 3b-4b study code)
import correction as cr  # noqa: E402
import labels as lb  # noqa: E402
from common5 import models, build  # noqa: E402


def rel(a, b):
    return float(np.abs(a-b).max()/max(np.abs(a).max(), np.abs(b).max(), 1e-300))


class TestCorrection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ctx = {}
        rng = np.random.default_rng(5)
        for case in ('PHU_M1', 'PHU_M12'):
            p = models()[case]
            k = rng.uniform(-np.pi, np.pi, (6, p['dimension']))
            cls.ctx[case] = lb.jet_context(build(p), k)

    def test_midpoint_copy(self):
        for ctx in self.ctx.values():
            a, b = lb.all_pairs(ctx), cr.all_pairs(ctx, 'midpoint')
            for o in (0, 1, 2):
                self.assertEqual(float(np.abs(a[o]-b[o]).max()), 0.)

    def test_lower_orders_equal(self):
        for ctx in self.ctx.values():
            a, b = lb.all_pairs(ctx), cr.all_pairs(ctx, 'conserved')
            for o in (0, 1):
                self.assertLess(rel(a[o], b[o]), 1e-14)

    def test_correction_routes(self):
        for ctx in self.ctx.values():
            C = cr.correction_label(ctx)
            D = cr.all_pairs(ctx, 'conserved')[2]-lb.all_pairs(ctx)[2]
            self.assertLess(rel(C, D), 1e-12)
            self.assertLess(float(np.abs(C.imag).max()/np.abs(C.real).max()), 1e-13)
            self.assertLess(rel(C.real, cr.closed_form_im(ctx)), 1e-13)
            self.assertLess(rel(C.real, cr.closed_form_trace(ctx)), 1e-13)
            self.assertEqual(float(np.abs(C.real+np.swapaxes(C.real, -2, -3)).max()), 0.)

    def test_frozen_block_form(self):
        import d_trace as dt
        from qgeom.geometry.multiband_jets import model_band_jets
        bterms = dt.frozen_blocks()
        p = models()['PHU_M12']
        d, n = p['dimension'], p['bands']
        k = np.random.default_rng(6).uniform(-np.pi, np.pi, (4, d))
        ctx = model_band_jets(build(p), k, 4, h_order=4)
        C = cr.correction_label(lb.jet_context(build(p), k)).real
        err = scale = 0.
        for t, (nu, ga) in enumerate(lb.pairs(n)):
            for ax in itertools.product(range(d), repeat=4):
                f = dt.block_formula_value(ctx, bterms, nu, ga, ax, n)
                y = C[:, t, ax[0], ax[1], list(lb.multisets(d, 2)).index(tuple(sorted(ax[2:])))]
                err, scale = max(err, float(np.abs(f-y).max())), max(scale, float(np.abs(y).max()))
        self.assertLess(err/scale, 1e-12)


if __name__ == '__main__':
    unittest.main()
