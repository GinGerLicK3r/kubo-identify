"""Task B label checks for the q-dependent kernel on H1-H6 and PHU_X1-X6.

python label_checks.py   (from this folder; writes results/label_checks.json)

(i)   K_A^(0) = -Omega_xy (Omega from the Phase 0 exact geometry module)
(ii)  parity of the literal kernel: K_A(q) = K_A(-q), K_S(q) = -K_S(-q), q = 0.05 x
(iii) q-linear K_S coefficient = i Y_K from the collaborator's q1_kernel.direct_derivative
(iv)  random eigenvector phases leave K_A^(2) (route b) and K(q) (literal) unchanged
(v)   route (a) Richardson levels converge to route (b); final agreement (a) vs (b)
All errors are relative L2 over the N x N grid unless named max_*.
"""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'common'))
from s2_family import S2Model, grid, jet  # noqa: E402
import qgeom.observables.q_kernel as qk  # noqa: E402
from qgeom.benchmarks.q1_two_band.q1_kernel import direct_derivative  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, projector_jets  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form  # noqa: E402
sys.path.insert(0, str(HERE.parent/'q1_exact_geometry'))
from study import read, write  # noqa: E402

N = 128
STEP_RULE = 't0 = 0.08*min(1, min_gap/2); steps t0, t0/2, t0/4, t0/8'


def steps_for(min_gap):
    t0 = 0.08*min(1., min_gap/2)
    return (t0, t0/2, t0/4, t0/8)


def rel(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/np.linalg.norm(np.ravel(b)))


def check(p, rng):
    m, k = S2Model(p), grid(N)
    b = qk.taylor_coefficients(m, k, (1, 0), order=2)
    jets = model_jets(m, k, {}, [(0,), (1,)])
    e, u = np.linalg.eigh(jets[()])
    omega = hermitian_form('Omega', projector_jets(e, u, jets, 0, [(0,), (1,)]), 'xy')
    base = dict(H=jets[()], Jx=jets[(0,)], Jy=jets[(1,)], Hxx=jet(k, (0, 0), p), Hxy=jet(k, (0, 1), p),
                energies=e, vectors=u)
    y = direct_derivative(base)['Y_K']
    plus, minus = qk.kernel(m, k, (0.05, 0)), qk.kernel(m, k, (-0.05, 0))
    original = np.linalg.eigh

    def gauged(h):
        ev, uv = original(h)
        return ev, uv*np.exp(2j*np.pi*rng.uniform(size=ev.shape))[..., None, :]
    with patch.object(qk, '_eigensystem', gauged):
        bg = qk.taylor_coefficients(m, k, (1, 0), order=2)
        pg = qk.kernel(m, k, (0.05, 0))
    min_gap = float((e[..., 1]-e[..., 0]).min())
    steps = steps_for(min_gap)
    a = qk.finite_q_coefficients(m, k, (1, 0), steps=steps)
    ka2 = b['A'][2]
    return dict(min_gap=min_gap, steps=list(steps),
                i_KA0_plus_Omega=rel(b['A'][0], -omega),
                ii_KA_even=float(np.max(np.abs(plus['A']-minus['A']))/np.max(np.abs(plus['A']))),
                ii_KS_odd=float(np.max(np.abs(plus['S']+minus['S']))/np.max(np.abs(plus['S']))),
                iii_KS1_vs_iY=rel(b['S'][1], 1j*y),
                iv_gauge_KA2=rel(bg['A'][2], ka2), iv_gauge_literal=rel(pg['A'], plus['A']),
                v_levels_vs_b=[rel(level, ka2) for level in a['KA2_levels']],
                a_vs_b_KA2=rel(a['KA2'], ka2), a_vs_b_KS1=rel(a['KS1'], b['S'][1]),
                max_imag_over_real_KA2=float(np.max(np.abs(ka2.imag))/np.max(np.abs(ka2.real))))


def main():
    rng = np.random.default_rng(20261021)
    models = read(ROOT/'configs/Q1_2B_T005.json')['models']+read(HERE.parent/'q1_exact_geometry'/'heldout.json')['models']
    out = {}
    for p in models:
        out[p['case_id']] = r = check(p, rng)
        print(p['case_id'], {k: (f'{v:.1e}' if isinstance(v, float) else v) for k, v in r.items() if k not in ('steps', 'v_levels_vs_b')},
              'levels', [f'{v:.1e}' for v in r['v_levels_vs_b']])
    write(HERE/'results'/'label_checks.json', dict(N=N, step_rule=STEP_RULE, cases=out))


if __name__ == '__main__':
    main()
