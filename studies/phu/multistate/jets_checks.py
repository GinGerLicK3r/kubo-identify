"""Phase 3a Task A: exact per-band jets to fourth order, checked three ways.

python jets_checks.py   (from this folder; writes results/jets_checks.json)

On every development model (PHU_M1-M14) and every band alpha:
 1. algebra:  d^I (P^alpha P^beta) = delta^{alpha beta} d^I P^alpha, sum_alpha d^I P^alpha = 0 (I nonempty),
              sum_alpha d^I (eps^alpha P^alpha) = d^I H; max abs residual per derivative order, and the
              same divided by the largest |d^I P^alpha| entry at that order (2D N = 24, 3D N = 8);
 2. mpmath:   central finite differences at 80 digits (step 1e-12, O(h^2) truncation ~1e-24) of
              P^alpha[k] = |alpha><alpha| from mpmath.eighe, at 3 random points per model, every
              multi-index to order 4; max abs error per order;
 3. FFT:      d^I P^alpha from Fourier derivatives of P^alpha on the periodic grid, relative L2 error per
              order against the exact jets, as a convergence study in N (2D N = 64, 128, 256 to order 4;
              3D N = 16, 24, 32 to order 2, for memory). FFT accuracy is limited by how well the grid
              resolves P^alpha, whose momentum scale is ~ gap/velocity, so it converges slowly on small gaps.
"""
import numpy as np
import mpmath as mp
from common import HERE, models, build, grid, write
from qgeom.geometry.multiband_jets import model_band_jets, structure_residuals
from qgeom.geometry.periodic_fft import periodic_projector_jets
from qgeom.geometry.projector_jets import multi_indices

ORDER = 4
FFT_GRID = {2: (64, 128, 256), 3: (16, 24, 32)}
FFT_ORDER = {2: 4, 3: 2}
ALG_GRID = {2: 24, 3: 8}
MP_DPS, MP_STEP, MP_POINTS = 80, mp.mpf('1e-12'), 3


def fft_errors(model, d):
    out = {}
    for n in FFT_GRID[d]:
        ctx = model_band_jets(model, grid(n, d), FFT_ORDER[d])
        res = out.setdefault(n, {})
        for b in range(ctx['bands']):
            fft = periodic_projector_jets(ctx['P'][b][()], multi_indices(d, FFT_ORDER[d]), axes=tuple(range(d)))
            for index in multi_indices(d, FFT_ORDER[d]):
                exact = ctx['P'][b][index]
                err = float(np.linalg.norm(fft[index]-exact)/np.linalg.norm(exact))
                res[len(index)] = max(res.get(len(index), 0.), err)
        del ctx
    return out


def mp_projectors(terms, k, nb):
    h = mp.matrix(nb, nb)
    for nu, m in terms:
        phase = mp.expj(sum(mp.mpf(int(a))*x for a, x in zip(nu, k)))
        for r in range(nb):
            for c in range(nb):
                if m[r, c] != 0:
                    h[r, c] += phase*mp.mpc(m[r, c].real, m[r, c].imag)
    _, q = mp.eighe(h)
    return [np.array([[q[r, b]*mp.conj(q[c, b]) for c in range(nb)] for r in range(nb)], dtype=object)
            for b in range(nb)]


def mp_derivative(terms, k, index, nb, d):
    """Tensor-product central difference: prod over axes of sum_j (-1)^j C(m, j) f(x + (m/2 - j) h) / h^m."""
    orders = [index.count(a) for a in range(d)]
    grids = [[(mp.mpf(m)/2-j, (-1)**j*mp.binomial(m, j)) for j in range(m+1)] for m in orders]
    total = [np.zeros((nb, nb), dtype=object) for _ in range(nb)]
    for combo in np.ndindex(*[len(g) for g in grids]):
        weight, point = mp.mpf(1), list(k)
        for a, j in enumerate(combo):
            offset, w = grids[a][j]
            weight *= w
            point[a] = point[a]+offset*MP_STEP
        for b, pb in enumerate(mp_projectors(terms, point, nb)):
            total[b] = total[b]+weight*pb
    scale = MP_STEP**len(index)
    return [np.array([[complex(x/scale) for x in row] for row in t]) for t in total]


def mp_errors(model, d, rng):
    mp.mp.dps = MP_DPS
    nb = model.terms[0][1].shape[0]
    out = {}
    for _ in range(MP_POINTS):
        k = rng.uniform(-np.pi, np.pi, d)
        ctx = model_band_jets(model, k[None, :], ORDER)
        kmp = [mp.mpf(float(x)) for x in k]
        for index in multi_indices(d, ORDER):
            approx = mp_derivative(model.terms, kmp, index, nb, d)
            for b in range(nb):
                err = float(np.abs(approx[b]-ctx['P'][b][index][0]).max())
                out[len(index)] = max(out.get(len(index), 0.), err)
    return out


def algebra(model, d):
    ctx = model_band_jets(model, grid(ALG_GRID[d], d), ORDER)
    alg = structure_residuals(ctx)
    for o, r in alg.items():
        scale = max(float(np.abs(ctx['P'][b][i]).max()) for b in range(ctx['bands']) for i in ctx['P'][b] if len(i) == o)
        r.update({f'{key}_relative': v/scale for key, v in list(r.items())}, jet_scale=scale)
    return alg


def main():
    rng = np.random.default_rng(20261104)
    report = {}
    for cid, p in models('development').items():
        d, model = p['dimension'], build(p)
        report[cid] = dict(dimension=d, bands=p['bands'], min_gap=p['characterization']['min_gap'],
                           algebra=algebra(model, d), mpmath_max_abs=mp_errors(model, d, rng),
                           fft_relative=fft_errors(model, d))
        r = report[cid]
        print(cid, d, p['bands'], f"gap {r['min_gap']:.3f}",
              'alg', {o: f"{max(v[x] for x in v if x.endswith('_relative')):.0e}" for o, v in r['algebra'].items()},
              'mp', {o: f'{v:.0e}' for o, v in r['mpmath_max_abs'].items()},
              'fft', {n: {o: f'{v:.0e}' for o, v in e.items()} for n, e in r['fft_relative'].items()}, flush=True)
    orders = range(ORDER+1)
    summary = dict(
        algebra_relative={key: {o: max(r['algebra'][o][f'{key}_relative'] for r in report.values()) for o in orders}
                          for key in ('orthogonality', 'completeness', 'spectral')},
        mpmath_max_abs={o: max(r['mpmath_max_abs'][o] for r in report.values()) for o in range(1, ORDER+1)},
        mpmath_max_abs_over_jet_scale={o: max(r['mpmath_max_abs'][o]/r['algebra'][o]['jet_scale'] for r in report.values())
                                       for o in range(1, ORDER+1)})
    write(HERE/'results'/'jets_checks.json', dict(order=ORDER, fft_grid=FFT_GRID, fft_order=FFT_ORDER,
                                                   algebra_grid=ALG_GRID,
                                                   mpmath=dict(dps=MP_DPS, step=str(MP_STEP), points=MP_POINTS),
                                                   summary=summary, models=report))
    print('summary', summary)


if __name__ == '__main__':
    main()
