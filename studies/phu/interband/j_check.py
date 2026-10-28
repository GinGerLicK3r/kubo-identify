"""Phase 3b Task J: band-summed check and C2 tests on the fitted three-state terms (development data).

python j_check.py   (from this folder) -> results/j_check.json

A. Pointwise check for insulators (occupied = the lowest n_occ bands, n_occ = 1 .. n - 1) on the fit grids (2D N = 24,
   3D N = 8; cached labels of store_labels.py, every development model n = 3, 4, 5): the sum over nu occ, gamma unocc of
   the frozen pair-resolved formulas (order q^0; order q^1 inv_w2) and the frozen band-summed formula (oriented inv)
   against the summed exact labels; maximum pointwise error relative to max |label|.
   Independent route: at 3 random points per model, the order-q^0 and order-q^1 coefficients of the full B.1 summand
   sum_{nu occ} sum_{gamma unocc} Y^{nu gamma}[k, t n] from the literal finite-q summand (interband_kernel, 11-point
   interpolation along the polarization directions, polarized), against the band-summed formula.
B. C2 tests on the band-summed order-q^1 result, term by term (formula 'order q^1 summed oriented inv'):
   - the three-state term (the two w1-weighted triple sums together) against its computational form without an
     enumerated third band (I9, velocity insertion);
   - rank test: is it in the span of the band-summed two-state and single-state columns (oriented inv without triples)?
   - unoccupied split (occupied bands kept; split_model.split_context) and S4 (only P_occ kept;
     split_model.subspace_context): relative change of each term, 2 draws per pattern.
Grids for B: 2D N = 5, 3D N = 3.
"""
import itertools
import numpy as np
from common import HERE, models, build, grid, write, read
from formula_eval import terms, predict_pair, predict_summed
from fit_tools import model_ctx
from library_eval import axes_list, target, occupations, M5_SIZES
from labels import pair_coefficients, directional, multisets
from qgeom.geometry import band_library as bl
from qgeom.geometry import multistate_invariants as mi
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.observables.interband_kernel import finite_q_coefficients, polarization_directions, polarize
from named_library import extra_value
from split_model import split_context, subspace_context
from rank_tools import rank
import zlib

FINE = {2: 24, 3: 8}
COARSE = {2: 5, 3: 3}
SUMMED = 'order q^1 summed oriented inv'


def part_a():
    out = {}
    manifest = read(HERE/'results'/'labels_manifest_development.json')['labels']
    rng = np.random.default_rng(20261180)
    for case, p in models(('development', 'development_n5', 'development_3b')).items():
        n, d = p['bands'], p['dimension']
        data = np.load(HERE/manifest[case]['file'])
        k = data['k']
        ctx = model_band_jets(build(p), k, 3)
        prs = [tuple(x) for x in data['pairs']]
        r = {}
        for nocc in range(1, n):
            occ = tuple(range(nocc))
            sel = [q for q, pr in enumerate(prs) if pr[0] in occ and pr[1] not in occ]
            for order, pkey in ((0, 'order q^0 pair inv'), (1, 'order q^1 pair inv_w2')):
                Y = data[f'Y{order}']
                errs, scale = [], 0.
                for ax in axes_list(d, order):
                    y = sum(target(Y[:, q], ax, order) for q in sel)
                    f_pair = sum(predict_pair(ctx, pkey, prs[q][0], prs[q][1], ax) for q in sel)
                    f_sum = predict_summed(ctx, 'order q^0 summed oriented inv' if order == 0 else SUMMED, occ, ax)
                    errs.append((np.abs(f_pair-y).max(), np.abs(f_sum-y).max()))
                    scale = max(scale, np.abs(y).max())
                r[f'n_occ = {nocc}, order q^{order}'] = dict(summed_pair_formula=max(e[0] for e in errs)/scale,
                                                             band_summed_formula=max(e[1] for e in errs)/scale)
            mi.clear_cache(ctx)
        # independent route: literal finite-q summand
        kk = rng.uniform(-np.pi, np.pi, (3, d))
        cx = model_band_jets(build(p), kk, 3)
        lit = {}
        for nocc in range(1, n):
            occ = tuple(range(nocc))
            pairs = [(a, b) for a in occ for b in range(n) if b not in occ]
            fq = {}
            for u in polarization_directions(d, 1):
                c = [finite_q_coefficients(build(p), kk, u, a, b, 1, h=0.01, m=5) for a, b in pairs]
                fq[tuple(u)] = [sum(x[o] for x in c) for o in (0, 1)]
            dirs = list(fq)
            comp1, _ = polarize([fq[u][1] for u in dirs], [np.array(u) for u in dirs], 1)
            e0 = e1 = s0 = s1 = 0.
            for ax in axes_list(d, 0):
                y0 = fq[dirs[0]][0][..., ax[0], ax[1]].real
                f0 = predict_summed(cx, 'order q^0 summed oriented inv', occ, ax)
                e0, s0 = max(e0, np.abs(f0-y0).max()), max(s0, np.abs(y0).max())
            for ax in axes_list(d, 1):
                y1 = comp1[..., ax[0], ax[1], ax[2]].imag
                f1 = predict_summed(cx, SUMMED, occ, ax)
                e1, s1 = max(e1, np.abs(f1-y1).max()), max(s1, np.abs(y1).max())
            lit[f'n_occ = {nocc}'] = dict(order_q0=e0/s0, order_q1=e1/s1)
        out[case] = dict(d=d, n=n, category=p['category'], grid=r, literal_finite_q=lit)
        print(case, d, n, {k_: f"{v['summed_pair_formula']:.1e}/{v['band_summed_formula']:.1e}" for k_, v in r.items()},
              {k_: f"{v['order_q0']:.1e}/{v['order_q1']:.1e}" for k_, v in lit.items()}, flush=True)
    return out


def term_values(ctx, occ, ax, order=1):
    """Each term (coefficient included) of the band-summed formula, the three-state terms combined."""
    _, ts = terms(SUMMED)
    n = ctx['bands']
    pairs = [(a, b) for a in occ for b in range(n) if b not in occ]
    out = {}
    for c, obj, is_extra in ts:
        v = c*(extra_value(ctx, obj, occ, ax, order) if is_extra else sum(bl.value(ctx, obj, a, b, ax, order) for a, b in pairs))
        key = 'three-state: w1-weighted triple sums' if (not is_extra and obj.form and obj.form[0] == 'triple') else obj.name
        out[key] = out.get(key, 0)+v
    return out


def i9_form(ctx, occ, ax):
    """Computational form of the fitted three-state term without an enumerated third band (I9):
    2 sum_{nu occ} sum_{gamma unocc} Sym_ij (Im[-i Tr[P^nu d_iP^gamma P^gamma d_hP^gamma (1 - P^nu - P^gamma) d_jH]]
    - Im[-i Tr[P^nu d_iP^gamma P^gamma d_jP^gamma (1 - P^nu - P^gamma) d_hH]]) / (eps^gamma - eps^nu)."""
    n = ctx['bands']
    eps = ctx['eps']
    tot = 0
    for a in occ:
        for b in range(n):
            if b in occ:
                continue
            for (i, j, h), s in (((ax[0], ax[1], ax[2]), .5), ((ax[1], ax[0], ax[2]), .5)):
                v1 = mi.evaluate(ctx, mi.h_inserted('I9_trace', a, b, (i, h, j))).imag
                v2 = mi.evaluate(ctx, mi.h_inserted('I9_trace', a, b, (i, j, h))).imag
                tot = tot+s*2*(v1-v2)/(eps[b][()]-eps[a][()])
    return tot


def part_b():
    from fit_tools import summed_rows
    from named_library import full_columns, extras
    frozen = read(HERE/'library_frozen.json')['frozen']['order q^1']['summed']['oriented inv']['columns']
    cols = {c.name: c for c in full_columns(1)}
    ex = {e.name: e for e in extras(1, unrestricted=True)}
    two = [cols[nm] for nm in frozen if nm in cols and not (cols[nm].form and cols[nm].form[0] == 'triple')]
    extra = [ex[nm] for nm in frozen if nm in ex]
    params = [p for p in models(('development', 'development_n5', 'development_3b')).values() if p['bands'] in (4, 5)]
    out = dict(i9=0., rank={}, split={})
    Xr, Tr = [], []
    changes = {}
    for p in params:
        n, d = p['bands'], p['dimension']
        k = grid(COARSE[d], d).reshape(-1, d)
        model = build(p)
        ctx = model_band_jets(model, k, 3)
        for occ in occupations(n, M5_SIZES[n]):
            for ax in axes_list(d, 1)[::7]:
                tv = term_values(ctx, occ, ax)
                three = tv['three-state: w1-weighted triple sums']
                out['i9'] = max(out['i9'], float(np.abs(three-i9_form(ctx, occ, ax)).max()/max(np.abs(three).max(), 1e-300)))
                Xr.append(np.stack([sum(bl.value(ctx, c, a, b, ax, 1) for a in occ for b in range(n) if b not in occ) for c in two]
                                   + [extra_value(ctx, e, occ, ax, 1) for e in extra], -1))
                Tr.append(three)
            for draw in range(2):
                seed = zlib.crc32(f'{p["case_id"]}{occ}{draw}'.encode())
                for test, fn in (('unoccupied split', split_context), ('S4: only P_occ kept', subspace_context)):
                    ctx2, _ = fn(model, k, occ, 3, seed)
                    occ2 = tuple(range(len(occ)))
                    for ax in axes_list(d, 1)[::9]:
                        t1, t2 = term_values(ctx, occ, ax), term_values(ctx2, occ2, ax)
                        for key in t1:
                            c = changes.setdefault(test, {}).setdefault(key, [0., 0.])
                            c[0] += float(np.sum((t2[key]-t1[key])**2))
                            c[1] += float(np.sum(t1[key]**2))
                    mi.clear_cache(ctx2)
        mi.clear_cache(ctx)
    X, T = np.concatenate(Xr), np.concatenate(Tr)
    r0, r1 = rank(X)[0], rank(np.concatenate([X, T[:, None]], 1))[0]
    c, *_ = np.linalg.lstsq(X, T, rcond=None)
    out['rank'] = dict(two_and_single_state_columns=X.shape[1], rank=r0, rank_with_three_state_term=r1,
                       residual=float(np.linalg.norm(T-X@c)/np.linalg.norm(T)))
    out['split'] = {t: {k_: float(np.sqrt(v[0]/v[1])) for k_, v in d_.items()} for t, d_ in changes.items()}
    print('B', out, flush=True)
    return out


def main():
    a = part_a()
    summary = dict(grid_max={k: max(max(v['grid'][k]['summed_pair_formula'], v['grid'][k]['band_summed_formula']) for v in a.values() if k in v['grid'])
                             for k in {kk for v in a.values() for kk in v['grid']}},
                   literal_max={o: max(v['literal_finite_q'][kk][o] for v in a.values() for kk in v['literal_finite_q'])
                                for o in ('order_q0', 'order_q1')})
    print(summary, flush=True)
    b = part_b()
    write(HERE/'results'/'j_check.json', dict(summary=summary, pointwise=a, c2=b, settings=dict(fine=FINE, coarse=COARSE)))


if __name__ == '__main__':
    main()
