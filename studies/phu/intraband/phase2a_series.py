"""Phase 2a, Tasks A1 and C: exact relations between q-orders and closed forms of the intraband Hall integrand.

python phase2a_series.py   (from this folder; writes results/phase2a_series.json)

Exact two-variable series along the x line. With sigma-series of P[k + sigma x_hat], d_iH[k + sigma x_hat]
and eps^V[k + sigma x_hat] (Rayleigh-Schroedinger, from the observable's series code), the correlator
    F^VV_ij[k + s x_hat, t x_hat] = Tr[P[s] d_iH[s + t/2] P[s + t] d_jH[s + t/2]]
is expanded as sum_{a+b <= 4} c_ab s^a t^b, so the q^b coefficient of F at k + s x_hat has the exact
x-derivatives d_x^a = a! c_ab, with no numerical differentiation.
Task A1 (relations; A_n = q^n coefficient of Im[F_xy], R_n = q^n coefficient of Re[F_ij]):
    A_0 = 0, A_2 = 1/2 d_xA_1, A_4 = 1/2 d_xA_3 - 1/24 d_x^3 A_1, R_1 = 1/2 d_xR_0, R_3 = 1/2 d_xR_2 - 1/24 d_x^3 R_0.
Task C (closed forms, v = v^V_x, eps = eps^V), compared with the exact Laurent coefficients of K^VV_A:
    q^0: d_x(A_1/v^2);   q^2: d_x[(A_3 - 1/8 d_x^2 A_1)/v^2 - A_1 d_x^3 eps/(12 v^3) + 1/24 d_x^2 (A_1/v^2)].
Models: the 34 development models (N = 32). Task C uses the points with |v^V_x| > 5% of its median.
"""
from math import comb, factorial
import numpy as np
from common import HERE, grid, write, development_models, make_model
from qgeom.observables.q_kernel import _directional_series, _band_series
import qgeom.observables.intraband_kernel as ik

DEG = 4


def compose(series, alpha):
    """Bivariate {(a, b): coeff} of f[s + alpha t] from the sigma-series of f, total degree <= DEG."""
    out = {}
    for m, fm in enumerate(series[:DEG+1]):
        for a in range(m+1):
            b = m-a
            out[(a, b)] = out.get((a, b), 0)+comb(m, a)*alpha**b*fm
    return out


def mul(x, y):
    out = {}
    for (a1, b1), u in x.items():
        for (a2, b2), w in y.items():
            if a1+a2+b1+b2 <= DEG:
                out[(a1+a2, b1+b2)] = out.get((a1+a2, b1+b2), 0)+u@w
    return out


def line_series(model, k):
    h = _directional_series(model, k, (1., 0.), None, DEG+1)
    eps_v, p_v, _ = _band_series(h, 0, DEG+1)
    currents = [_directional_series(model, k, (1., 0.), None, DEG, axis) for axis in range(2)]
    return eps_v, p_v, currents


def correlator_coefficients(p_v, currents):
    """{ij: {(a, b): c_ab}} for F_ij[k + s x, t x]."""
    ps, pst = compose(p_v, 0.), compose(p_v, 1.)
    js = [compose(c, 0.5) for c in currents]
    out = {}
    for i, j in ((0, 0), (0, 1), (1, 1)):
        chain = mul(mul(mul(ps, js[i]), pst), js[j])
        out['xy'[i]+'xy'[j]] = {key: np.trace(val, axis1=-2, axis2=-1) for key, val in chain.items()}
    return out


def rel(lhs, rhs):
    return float(np.linalg.norm(lhs-rhs)/max(np.linalg.norm(lhs), np.linalg.norm(rhs), 1e-300))


def s_series_inverse_square(v):
    """Series of v^-2 from the series of v (v[0] != 0), length len(v)."""
    inv = [1/v[0]]
    for m in range(1, len(v)):
        inv.append(-sum(v[i]*inv[m-i] for i in range(1, m+1))/v[0])
    return [sum(inv[i]*inv[m-i] for i in range(m+1)) for m in range(len(v))]


def smul(x, y):
    return [sum(x[i]*y[m-i] for i in range(m+1)) for m in range(min(len(x), len(y)))]


def sderiv(x):
    return [(m+1)*x[m+1] for m in range(len(x)-1)]


def main():
    out = {}
    for cid, p in development_models().items():
        model = make_model(p)
        k = grid(32).reshape(-1, 2)
        eps_v, p_v, currents = line_series(model, k)
        c = correlator_coefficients(p_v, currents)
        A = lambda a, n: c['xy'][(a, n)].imag*factorial(a)          # d_x^a of A_n
        rows = dict(A0=float(np.max(np.abs(c['xy'][(0, 0)].imag))/np.max(np.abs(c['xy'][(0, 0)].real))),
                    A2=rel(A(0, 2), 0.5*A(1, 1)), A4=rel(A(0, 4), 0.5*A(1, 3)-A(3, 1)/24))
        for ij in ('xx', 'xy', 'yy'):
            R = lambda a, n: c[ij][(a, n)].real*factorial(a)
            rows[f'R1_{ij}'] = rel(R(0, 1), 0.5*R(1, 0))
            rows[f'R3_{ij}'] = rel(R(0, 3), 0.5*R(1, 2)-R(3, 0)/24)
        # Task C: s-series (Taylor coefficients) of A_1, A_3, eps^V along x
        a1 = [c['xy'][(a, 1)].imag for a in range(4)]
        a3 = [c['xy'][(a, 3)].imag for a in range(2)]
        eps = [e.real for e in eps_v[:5]]
        v = sderiv(eps)                                                # v = d_x eps, Taylor coefficients
        inv2 = s_series_inverse_square(v)
        q0 = smul(a1, inv2)[1]                                         # d_x(A_1/v^2) at s = 0
        inv1 = [1/v[0]]
        for m in range(1, 4):
            inv1.append(-sum(v[i]*inv1[m-i] for i in range(1, m+1))/v[0])
        inv3 = smul(inv2, inv1)
        d2a1 = sderiv(sderiv(a1))                                      # Taylor coefficients of d_x^2 A_1
        d3eps = sderiv(sderiv(sderiv(eps)))
        a1v2 = smul(a1, inv2)
        d2a1v2 = sderiv(sderiv(a1v2))
        bracket = [smul([a3[m]-d2a1[m]/8 for m in range(2)], inv2)[m]-smul(smul(a1, d3eps), inv3)[m]/12+d2a1v2[m]/24
                   for m in range(2)]
        q2 = bracket[1]                                                # d_x of the bracket at s = 0
        exact = ik.kernel_laurent_series(model, k, (1, 0), max_power=2)['A']
        mask = np.abs(v[0]) > 0.05*np.median(np.abs(v[0]))
        rows['C_q0'] = rel(exact[0].real[mask], q0[mask])
        rows['C_q2'] = rel(exact[2].real[mask], q2[mask])
        rows['C_imag_part_of_exact'] = float(max(np.max(np.abs(exact[0].imag[mask])), np.max(np.abs(exact[2].imag[mask])))
                                             /np.max(np.abs(exact[2].real[mask])))
        rows['masked_fraction'] = float(1-mask.mean())
        out[cid] = rows
        print(cid, {key: f'{val:.1e}' for key, val in rows.items()})
    summary = {key: max(r[key] for r in out.values()) for key in next(iter(out.values()))}
    print('max over models', {key: f'{val:.1e}' for key, val in summary.items()})
    write(HERE/'results'/'phase2a_series.json', dict(models=out, max_over_models=summary))


if __name__ == '__main__':
    main()
