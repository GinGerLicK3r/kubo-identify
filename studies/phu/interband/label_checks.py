"""Phase 3b Task F checks of the exact-series labels (labels.py).

python label_checks.py   (from this folder) -> results/label_checks.json

(a) Finite q, double precision: observables/interband_kernel.finite_q_coefficients (literal summand at 11 points
    t = j h, h = 0.02, degree-10 interpolation) along the polarization directions; compared with the exact series
    contracted with each direction, and polarized back to tensor components (component-wise comparison).
    3 random points per development model, every ordered pair, orders q^0, q^1, q^2.
(b) Independent route without jets: 40-digit mpmath literal summand (mpmath.eighe at k, k + t n, k - t n; analytic
    d_iH at k + t n/2) and 5-point central differences in t, step 1e-7 (truncation ~1e-28); polarized to
    components. 2 points of one model per (dimension, n).
(c) Gauge: labels from jets with random eigenvector phases, every grid point of every model.
(d) Band sum of the order-q^0 term over nu in an occupied set and gamma outside it, compared with
    sum_{nu occ} Omega^nu_ij: the least-squares factor c and the residual of Y-sum = c sum Omega, for every
    occupation pattern (contiguous and non-contiguous) of every model.
Also: the largest imaginary part of each order (the labels are real if it vanishes).
Grids 2D N = 8, 3D N = 4. Development models only (3a and 3b sets, two-band set); no held-out model is read.
"""
import itertools
import math
import numpy as np
import mpmath as mp
from common import HERE, models, build, grid, write
from labels import jet_context, all_pairs, pairs, multisets, directional, factorial
from qgeom.observables.interband_kernel import finite_q_coefficients, polarization_directions, polarize
from qgeom.geometry.multiband_jets import random_phases
from qgeom.geometry import multistate_invariants as mi

GRID = {2: 8, 3: 4}
MP_DPS, MP_STEP, MP_POINTS = 40, mp.mpf('1e-7'), 2
ORDER = 2


def rel(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/max(np.linalg.norm(np.ravel(a)), np.linalg.norm(np.ravel(b)), 1e-300))


def finite_q_check(model, d, n, rng):
    k = rng.uniform(-np.pi, np.pi, (3, d))
    Y = all_pairs(jet_context(model, k))
    out = {}
    for order in range(ORDER+1):
        dirs = polarization_directions(d, max(order, 1))
        exact_dir, fd_dir, comp_err = [], [], []
        for p, (a, b) in enumerate(pairs(n)):
            vals = []
            for u in dirs:
                fd = finite_q_coefficients(model, k, u, a, b, ORDER)[order]
                vals.append(fd)
                exact_dir.append(directional(Y[order][:, p], u, order))
                fd_dir.append(fd)
            if order > 0:
                comp, _ = polarize(vals, dirs, order)
                comp_err.append(rel(comp, Y[order][:, p]))
        out[order] = dict(directional=rel(np.array(fd_dir), np.array(exact_dir)),
                          components=max(comp_err) if comp_err else None)
    return out

# --- 40-digit literal summand ------------------------------------------------------------------------------


def mp_h(terms, k, axes=()):
    nb = terms[0][1].shape[0]
    h = mp.zeros(nb, nb)
    for nu, m in terms:
        f = mp.expj(sum(mp.mpf(int(a))*x for a, x in zip(nu, k)))
        for a in axes:
            f *= 1j*int(nu[a])
        if f == 0:
            continue
        for r in range(nb):
            for s in range(nb):
                h[r, s] += f*mp.mpc(m[r, s].real, m[r, s].imag)
    return h


def mp_summand(terms, k, q, d):
    """{(nu, gamma): d x d list} of Y^{nu gamma}_ij[k, q] in mpmath."""
    nb = terms[0][1].shape[0]
    add = lambda x, y, s: [a+s*b for a, b in zip(x, y)]
    e0, u0 = mp.eighe(mp_h(terms, k))
    ep, up = mp.eighe(mp_h(terms, add(k, q, 1)))
    em, um = mp.eighe(mp_h(terms, add(k, q, -1)))
    jp = [mp_h(terms, add(k, q, mp.mpf(1)/2), (a,)) for a in range(d)]
    jm = [mp_h(terms, add(k, q, -mp.mpf(1)/2), (a,)) for a in range(d)]
    col = lambda u, b: u[:, b]
    out = {}
    for a, b in itertools.permutations(range(nb), 2):
        v0, vp, vm = col(u0, a), col(up, b), col(um, b)
        # F_ij[k, q] = <a|J_i|b+><b+|J_j|a>
        Fp = [[(v0.H*jp[i]*vp)[0]*(vp.H*jp[j]*v0)[0] for j in range(d)] for i in range(d)]
        Fm = [[(v0.H*jm[i]*vm)[0]*(vm.H*jm[j]*v0)[0] for j in range(d)] for i in range(d)]
        out[a, b] = [[-1j*(Fp[i][j]/(e0[a]-ep[b])**2-Fm[j][i]/(e0[a]-em[b])**2) for j in range(d)] for i in range(d)]
    return out


def mp_check(model, d, n, rng):
    mp.mp.dps = MP_DPS
    terms = model.terms
    errs = {o: 0. for o in range(ORDER+1)}
    for _ in range(MP_POINTS):
        k0 = rng.uniform(-np.pi, np.pi, d)
        Y = all_pairs(jet_context(model, k0[None, :]))
        k = [mp.mpf(float(x)) for x in k0]
        for order in range(ORDER+1):
            dirs = polarization_directions(d, max(order, 1))
            per_dir = []
            for u in dirs:
                h = MP_STEP
                samples = {t: mp_summand(terms, k, [t*h*mp.mpf(float(x)) for x in u], d) for t in (-2, -1, 0, 1, 2)}
                f = lambda pr, i, j, t: samples[t][pr][i][j]
                coef = np.zeros((len(pairs(n)), d, d), dtype=complex)
                for p, pr in enumerate(pairs(n)):
                    for i, j in itertools.product(range(d), repeat=2):
                        if order == 0:
                            c = f(pr, i, j, 0)
                        elif order == 1:
                            c = (8*(f(pr, i, j, 1)-f(pr, i, j, -1))-(f(pr, i, j, 2)-f(pr, i, j, -2)))/(12*h)
                        else:
                            c = (-f(pr, i, j, 2)+16*f(pr, i, j, 1)-30*f(pr, i, j, 0)+16*f(pr, i, j, -1)-f(pr, i, j, -2))/(24*h*h)
                        coef[p, i, j] = complex(c)
                per_dir.append(coef)
            if order == 0:
                errs[0] = max(errs[0], rel(per_dir[0], Y[0][0, ..., 0]))
            else:
                comp, _ = polarize(per_dir, dirs, order)
                errs[order] = max(errs[order], rel(comp, Y[order][0]))
    return errs


def occupations(n):
    return [occ for size in range(1, n) for occ in itertools.combinations(range(n), size)]


def main():
    rng = np.random.default_rng(20261112)
    report, mp_done = {}, {}
    sets = models(('development', 'development_n5', 'development_3b', 'two_band'))
    for case, p in sets.items():
        d, n = p['dimension'], p['bands']
        model = build(p)
        k = grid(GRID[d], d).reshape(-1, d)
        ctx = jet_context(model, k)
        Y = all_pairs(ctx)
        ctx2 = jet_context(model, k, vectors=random_phases(ctx['vectors'], rng))
        Y2 = all_pairs(ctx2)
        r = dict(d=d, n=n, gauge={o: rel(Y2[o], Y[o]) for o in Y},
                 max_imag_over_max_abs={o: float(np.abs(Y[o].imag).max()/np.abs(Y[o]).max()) for o in Y},
                 finite_q=finite_q_check(model, d, n, rng))
        # (d) band sum of the order-q^0 term
        bs = {}
        for occ in occupations(n):
            ys = sum(Y[0][:, q, :, :, 0] for q, (a, b) in enumerate(pairs(n)) if a in occ and b not in occ)
            om = sum(np.stack([np.stack([mi.evaluate(ctx, mi.single('Omega', a, (i, j))).real for j in range(d)], -1)
                               for i in range(d)], -2) for a in occ)
            c = float(np.vdot(om.ravel(), ys.real.ravel()).real/np.vdot(om.ravel(), om.ravel()).real)
            bs[str(occ)] = dict(factor=c, residual=rel(ys, c*om), imag=float(np.abs(ys.imag).max()))
        r['band_sum_q0'] = bs
        if (d, n) not in mp_done:
            mp_done[(d, n)] = case
            r['mp'] = mp_check(model, d, n, rng)
        report[case] = r
        print(case, d, n, 'gauge', f"{max(r['gauge'].values()):.1e}",
              'fq', {o: f"{v['directional']:.1e}" for o, v in r['finite_q'].items()},
              'mp', {o: f'{v:.1e}' for o, v in r.get('mp', {}).items()},
              'bs', sorted({round(v['factor'], 10) for v in bs.values()}), f"{max(v['residual'] for v in bs.values()):.1e}",
              flush=True)
    summary = dict(
        gauge=max(max(r['gauge'].values()) for r in report.values()),
        finite_q_directional={o: max(r['finite_q'][o]['directional'] for r in report.values()) for o in range(ORDER+1)},
        finite_q_components={o: max(r['finite_q'][o]['components'] for r in report.values()) for o in range(1, ORDER+1)},
        mp={o: max(r['mp'][o] for r in report.values() if 'mp' in r) for o in range(ORDER+1)},
        band_sum_q0_factors=sorted({round(v['factor'], 12) for r in report.values() for v in r['band_sum_q0'].values()}),
        band_sum_q0_residual=max(v['residual'] for r in report.values() for v in r['band_sum_q0'].values()),
        max_imag_over_max_abs={o: max(r['max_imag_over_max_abs'][o] for r in report.values()) for o in range(ORDER+1)})
    write(HERE/'results'/'label_checks.json', dict(summary=summary, per_model=report,
                                                   settings=dict(grid=GRID, mp_dps=MP_DPS, mp_step=str(MP_STEP))))
    print(summary)


if __name__ == '__main__':
    main()
