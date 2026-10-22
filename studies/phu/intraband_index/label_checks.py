"""Phase 2b Task A: checks of the labels F^{VV}_{ij,h_1..h_n} and C_n, n = 0..4, on the development models.

python label_checks.py   (from this folder; writes results/label_checks.json; development models only)

Error measure: relative L2 over all points and components, ||a - b||/||b||. Checks:
 (i)   multivariate series (labels.py) vs the exact directional Rayleigh-Schroedinger series of the raw
       observable (qgeom.observables.intraband_index) along polarization directions + polarization,
       centred and uncentred, all 18 development models (2D N = 16, 3D N = 6);
 (ii)  the same vs the literal correlator at finite q (h = 0.02, 13 points, degree-12 interpolation)
       + polarization, on PHU_A1, A6, A7, A11, B1, B4 (2D N = 8, 3D N = 5);
 (iii) centred C_n: even n real and symmetric in ij, odd n imaginary and antisymmetric;
 (iv)  gauge: random phases of every eigenvector of H and a random unitary inside the degenerate
       eps^C block (bands 1..n-1);
 (v)   C_0 = F_0 = v^V_i v^V_j with v^V_i = d_i eps^V from the model's scalar series;
 (vi)  d^A eps^V from the energy recursion on H equals the model's scalar jets (|A| <= 5); max abs
       difference over the largest max |d^A eps^V|.
"""
import numpy as np
from common import HERE, models, TwoEnergyModel, grid, write, relative
from labels import jet_context, correlator_coefficients, MAX_ORDER
from qgeom.geometry.projector_jets import energy_jets, multi_indices
import qgeom.observables.intraband_index as ii

FINITE_Q_MODELS = ('PHU_A1', 'PHU_A6', 'PHU_A7', 'PHU_A11', 'PHU_B1', 'PHU_B4')
H_STEP = 0.02


def development():
    out = {}
    for which in ('development_2d', 'development_3d'):
        out.update(models(which))
    return out


def polarized(route, model, k, d, centred):
    out = {}
    for n in range(MAX_ORDER+1):
        dirs = ii.polarization_directions(d, n)
        out[n] = ii.polarize([route(model, k, u, centred)[n] for u in dirs], dirs, n)[0]
    return out


def rs_route(model, k, u, centred):
    return ii.directional_series(model, k, u, MAX_ORDER, centred)


def fq_route(model, k, u, centred):
    return ii.finite_q_coefficients(model, k, u, MAX_ORDER, h=H_STEP, m=6, centred=centred)


def random_gauge(u, bands, rng):
    phases = np.exp(2j*np.pi*rng.random(u.shape[:-2]+(bands,)))
    block = rng.normal(size=u.shape[:-2]+(bands-1, bands-1))+1j*rng.normal(size=u.shape[:-2]+(bands-1, bands-1))
    unitary, _ = np.linalg.qr(block)
    v = u*phases[..., None, :]
    v[..., :, 1:] = v[..., :, 1:]@unitary
    return v


def symmetry(c, n):
    t = np.swapaxes(c, -2, -3)
    norm = np.linalg.norm(c)
    if n % 2 == 0:
        return dict(imaginary_part=float(np.linalg.norm(c.imag)/norm), antisymmetric_part=float(np.linalg.norm(c-t)/(2*norm)))
    return dict(real_part=float(np.linalg.norm(c.real)/norm), symmetric_part=float(np.linalg.norm(c+t)/(2*norm)))


def main():
    rng = np.random.default_rng(20261031)
    out = dict(settings=dict(grid_2d=16, grid_3d=6, finite_q=dict(models=FINITE_Q_MODELS, h=H_STEP, points=13, grid_2d=8, grid_3d=5)),
               models={})
    for cid, p in development().items():
        model, d = TwoEnergyModel(p), p['dimension']
        k = grid(16 if d == 2 else 6, d).reshape(-1, d)
        ctx = jet_context(model, k)
        rec = {}
        for centred in (True, False):
            tag = 'centred' if centred else 'uncentred'
            x = correlator_coefficients(ctx, centred=centred)
            rs = polarized(rs_route, model, k, d, centred)
            rec[f'i_rs_{tag}'] = [relative(rs[n], x[n]) for n in x]
            if centred:
                rec['iii_symmetry'] = {n: symmetry(x[n], n) for n in x if n}
                vv = np.stack([model.eps_v(k, (a,)) for a in range(d)], -1)
                rec['v_C0'] = relative(x[0][..., 0], vv[..., :, None]*vv[..., None, :])
                gauge = jet_context(model, k, vectors=random_gauge(np.linalg.eigh(ctx['H'][()])[1], p['bands'], rng))
                xg = correlator_coefficients(gauge, centred=True)
                rec['iv_gauge'] = [relative(xg[n], x[n]) for n in x]
            else:
                rec['v_F0'] = relative(x[0][..., 0], vv[..., :, None]*vv[..., None, :])
        e, u = np.linalg.eigh(ctx['H'][()])
        ej = energy_jets(e, u, ctx['H'], 0, multi_indices(d, MAX_ORDER+1))
        jets = multi_indices(d, MAX_ORDER+1)                   # some 3D jets vanish identically: scale by the largest
        rec['vi_energy_jets'] = float(max(np.abs(ej[a]-model.eps_v(k, a)).max() for a in jets)/max(np.abs(model.eps_v(k, a)).max() for a in jets))
        if cid in FINITE_Q_MODELS:
            kq = grid(8 if d == 2 else 5, d).reshape(-1, d)
            cq = jet_context(model, kq)
            for centred in (True, False):
                x = correlator_coefficients(cq, centred=centred)
                fq = polarized(fq_route, model, kq, d, centred)
                rec[f'ii_finite_q_{"centred" if centred else "uncentred"}'] = [relative(fq[n], x[n]) for n in x]
        out['models'][cid] = rec
        print(cid, {a: (np.round(np.log10(np.maximum(b, 1e-300)), 1).tolist() if isinstance(b, list) else b) for a, b in rec.items()
                    if a.startswith(('i_', 'ii_'))}, flush=True)
    summary = {}
    recs = out['models'].values()
    for key in ('i_rs_centred', 'i_rs_uncentred', 'ii_finite_q_centred', 'ii_finite_q_uncentred', 'iv_gauge'):
        rows = [r[key] for r in recs if key in r]
        summary[key] = np.max(rows, axis=0).tolist()
    summary['iii_symmetry'] = {n: {part: max(r['iii_symmetry'][n][part] for r in recs) for part in next(iter(recs))['iii_symmetry'][n]}
                               for n in range(1, MAX_ORDER+1)}
    for key in ('v_C0', 'v_F0', 'vi_energy_jets'):
        summary[key] = max(r[key] for r in recs)
    out['summary_max_over_models'] = summary
    write(HERE/'results'/'label_checks.json', out)
    print(summary)


if __name__ == '__main__':
    main()
