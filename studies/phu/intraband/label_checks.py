"""Phase 2 Task C: checks of the intraband correlator labels on H1-H6 and PHU_X1-X6 (q || x).

python label_checks.py   (from this folder; about 2 minutes; writes results/label_checks.json)

Route (b): exact series (observable). Route (a): literal F at t = j h, j = -6..6, degree-12
interpolation, with the gap-scaled step h = 0.04 min(1, min gap/2); convergence with h/2, h/4.
Checks:
  (i)   F^(0)_ij = v^V_i v^V_j (v^V from the exact energy jets, geometry module)
  (ii)  Hermiticity: F^(n)_ij* = F^(n)_ji for n <= 4, and F_ij[k, q]* = F_ji[k, q] at finite q
  (iii) random eigenvector phases leave F^(n) unchanged
  (iv)  route (a) vs (b) per n, and its convergence in h
Task C.4 (q || x): Laurent coefficients of K^VV_ij, powers -2 .. 2, exact (route b) on points
with |v^V_x| > 5% of its median; the q^-1 coefficients; and a finite-q Laurent fit
(per-point step h_k = 0.01 min(1, gap/2) |v^V_x|/median|v^V_x|) compared with the exact values.
"Relative to scale" for a Laurent power p divides by the largest |coefficient of power p|
over the four components xx, xy, yx, yy at the same k (maximum over k reported).
"""
from unittest.mock import patch
import numpy as np
from common import HERE, ROOT, S2Model, grid, read, write, relative
import qgeom.observables.intraband_kernel as ik
import qgeom.observables.q_kernel as qk
from qgeom.geometry.projector_jets import model_jets, energy_jets, multi_indices

N = 64
KEYS = ('xx', 'xy', 'yx', 'yy')


def check(p, rng):
    model, k = S2Model(p), grid(N)
    b = ik.taylor_coefficients(model, k, (1, 0), order=4)
    jets = model_jets(model, k, {}, multi_indices(2, 1))
    e, u = np.linalg.eigh(jets[()])
    v = energy_jets(e, u, jets, 0, multi_indices(2, 1))
    min_gap = float((e[..., 1]-e[..., 0]).min())
    out = dict(min_gap=min_gap)
    vv = {'xx': v[(0,)]**2, 'xy': v[(0,)]*v[(1,)], 'yx': v[(0,)]*v[(1,)], 'yy': v[(1,)]**2}
    out['i_F0_minus_vv'] = max(relative(b[key][0], vv[key]) for key in KEYS)
    out['ii_hermiticity_coefficients'] = [float(max(np.max(np.abs(b[a][n].conj()-b[a[::-1]][n])) for a in KEYS)
                                                /max(np.max(np.abs(b[a][n])) for a in KEYS)) for n in range(5)]
    lit = ik.correlator(model, k, (0.3, 0))
    out['ii_hermiticity_finite_q'] = float(max(np.max(np.abs(lit[a].conj()-lit[a[::-1]])) for a in KEYS)/np.max(np.abs(lit['xx'])))
    original = np.linalg.eigh

    def gauged(h):
        ev, uv = original(h)
        return ev, uv*np.exp(2j*np.pi*rng.uniform(size=ev.shape))[..., None, :]
    with patch.object(qk, '_eigensystem', gauged), patch.object(ik, '_eigensystem', gauged):
        bg = ik.taylor_coefficients(model, k, (1, 0), order=4)
    out['iii_gauge'] = [max(relative(bg[a][n], b[a][n]) for a in KEYS) for n in range(5)]
    h0 = 0.04*min(1., min_gap/2)
    levels = []
    for h in (h0, h0/2, h0/4):
        a = ik.finite_q_coefficients(model, k, (1, 0), h=h, m=6)
        levels.append([max(relative(a[key][n], b[key][n]) for key in KEYS) for n in range(5)])
    out['iv_step'] = h0
    out['iv_a_vs_b_by_order'] = levels[0]
    out['iv_convergence_h_h2_h4'] = levels
    # Task C.4: Laurent coefficients of K^VV along x
    vx = np.abs(v[(0,)])
    mask = vx > 0.05*np.median(vx)
    lau = ik.kernel_laurent_series(model, k, (1, 0), max_power=2)
    out['masked_fraction'] = float(1-mask.mean())
    scale = {pw: np.max(np.stack([np.abs(lau[key][pw]) for key in KEYS]), axis=0) for pw in range(-2, 3)}
    nonzero = {pw: scale[pw] > 0 for pw in scale}
    out['laurent_relative_to_scale'] = {key: {str(pw): float(np.max(np.where(nonzero[pw] & mask, np.abs(lau[key][pw])/np.where(nonzero[pw], scale[pw], 1), 0)))
                                              for pw in range(-2, 3)} for key in KEYS+('S', 'A')}
    natural = np.abs(b['xx'][0])/vx**2                    # |v_x^2|/v_x^2 = 1: size of K^VV q^-2 terms
    out['q_minus2_max_abs_over_natural'] = float(max(np.max(np.abs(lau[key][-2][mask])) for key in KEYS)/np.max(natural[mask]))
    out['q_minus1'] = {key: dict(max_abs=float(np.max(np.abs(lau[key][-1][mask]))),
                                 median_abs=float(np.median(np.abs(lau[key][-1][mask]))))
                       for key in KEYS+('S', 'A')}
    hk = 0.01*min(1., min_gap/2)
    fit = ik.finite_q_laurent(model, k, (1, 0), h=hk)
    out['laurent_fit_vs_exact'] = {key: {str(pw): relative(fit[key][pw][mask], lau[key][pw][mask])
                                         for pw in range(-1, 3) if np.max(np.abs(lau[key][pw][mask])) > 0} for key in ('S', 'A')}
    out['laurent_fit_step'] = hk
    return out


def main():
    rng = np.random.default_rng(20261022)
    models = read(ROOT/'configs/Q1_2B_T005.json')['models']+read(HERE.parent/'q1_exact_geometry'/'heldout.json')['models']
    out = {}
    for p in models:
        out[p['case_id']] = r = check(p, rng)
        print(p['case_id'], f"gap {r['min_gap']:.3f}", f"F0 {r['i_F0_minus_vv']:.1e}",
              'herm', f"{max(r['ii_hermiticity_coefficients']):.1e}", 'gauge', f"{max(r['iii_gauge']):.1e}",
              'a-b', ['%.1e' % x for x in r['iv_a_vs_b_by_order']], 'mask', f"{r['masked_fraction']:.3f}",
              'q-2', f"{r['q_minus2_max_abs_over_natural']:.1e}",
              'q-1 rel', {key: f"{r['laurent_relative_to_scale'][key]['-1']:.1e}" for key in ('xx', 'xy', 'yy')},
              'fit', {key: {pw: f'{x:.0e}' for pw, x in d.items()} for key, d in r['laurent_fit_vs_exact'].items()})
    write(HERE/'results'/'label_checks.json', dict(N=N, cases=out))


if __name__ == '__main__':
    main()
