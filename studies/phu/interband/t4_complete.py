"""Phase 3b task T4, completion (user's audit, 2026-10-28): the items that t4_intrinsic.py left partial or did not run.

python t4_complete.py   (from this folder) -> results/t4_complete.json

1. 3D n = 2 (seeded models of t1_identities.py). The single-state metric g^alpha has rank <= 2 in 3D for two bands
   (CP^1 is two-dimensional), so (g^alpha)^{-1} does not exist and L2, L3 are not defined there (the specification
   says: for n = 2 use 2D models). The condition numbers are recorded; the controls and targets are tested against L1.
2. Labels per data set (2D and 3D separately; n = 2, 3, 4, 5 separately), orders q^0 and q^1, pair-resolved and
   band-summed (oriented, every M5 pattern), against the intrinsic libraries times energy factors:
     L1: library columns whose form is g, Omega, d g, d Omega or Re[Q] (= Gamma), or no form (energy factors);
     L2: L1 + the L2 contractions of the pair (nu, gamma) (unit energy factor);
     L3: L2 + single-state extrinsic forms: library columns with Im[Q^kappa] of nu, gamma or (summed) mu, with their
         energy factors, and for band sums sum_{nu occ} Im[Q^nu] (Im[Q] = T + 1/2 Gamma_tilde spans T^kappa and the
         sum_{a'} Omega_tilde K contractions together with L2).
   Reported: residual on L1, L2, L3; new functions beyond L3; and the intersection of the intrinsic span (L2) with
     (a) all extrinsic invariant columns, (b) the decomposed extrinsic columns only (Re[Torsion], Im[Torsion], T of
     two-state pairs and the triples; no Xi, no Im[Q]): the split is canonical in a basis when the intersection is 0.
   For 3D n = 2 only L1 (item 1). Points: those where every g^band is well conditioned (cond < 1e4) for L2, L3.
Library columns: those of results/t3_span.json (same as t4_intrinsic.py); grids 2D N = 5, 3D N = 3.
"""
from multiprocessing import Pool
import itertools
import numpy as np
from common import HERE, write
from t1_identities import model_sets
from rank_tools import contexts, blocks, matrix, new_functions, fit, rank
from t4_intrinsic import (L1, CONTROLS, TARGETS, metric, kept_columns, INTRINSIC_FORMS, label_contractions, prepare,
                          LABEL_GRID)
from library_eval import pair_block, band_sum, occupations, M5_SIZES
from t3_span import oriented_mask, form_values, extra_forms
from qgeom.geometry.multiband_jets import model_band_jets
from common import build, grid

GRID = {2: 6, 3: 4}
L3_FORMS = INTRINSIC_FORMS | {'ImQ3'}
DECOMPOSED_EXTRINSIC = {'ReTorsion', 'ImTorsion', 'T'}


def n2_3d():
    params = [p for p in model_sets().values() if p['dimension'] == 3 and p['bands'] == 2]
    ctxs = contexts(params, GRID)
    conds = [float(np.median(np.linalg.cond(metric(c, b)))) for c in ctxs for b in range(2)]
    blks = blocks(ctxs, 2, 3)
    x1 = matrix(L1(), blks)
    ref = np.sqrt(np.mean(x1**2, 0)).max()
    out = dict(median_condition_number_of_g=conds, library_rank_L1=rank(x1)[0])
    for name, f in list(CONTROLS.items())+list(TARGETS.items()):
        f = f[0] if isinstance(f, tuple) else f
        y = matrix({name: f}, blks)
        if np.sqrt(np.mean(y**2)) < 1e-12*ref:
            out[name] = 'identically zero'
        else:
            out[name] = dict(L1=dict(new=new_functions(x1, y)[0], residual=fit(x1, y[:, 0], [])['residual']),
                             L2='not defined (g^alpha singular in 3D for n = 2)', L3='not defined')
    return out


def classify(c):
    """'L1' (intrinsic), 'L3' (single-state Im[Q]), 'dec' (decomposed extrinsic), 'ext' (other extrinsic), None (H-inserted)."""
    if c.form and c.form[0] == 'hins':
        return None
    if c.form is None or c.form[1] in INTRINSIC_FORMS:
        return 'L1'
    if c.form[0] == 'single' and c.form[1] == 'ImQ3':
        return 'L3'
    if c.form[0] == 'triple' or (c.form[0] == 'two' and c.form[1] in DECOMPOSED_EXTRINSIC):
        return 'dec'
    return 'ext'


def model_data(p, order, contractions):
    d, n = p['dimension'], p['bands']
    ctx = model_band_jets(build(p), grid(LABEL_GRID[d], d).reshape(-1, d), 3)
    cols = kept_columns(order)
    X, Y, prs = pair_block(p, cols, order, LABEL_GRID, ctx=ctx)
    C = None
    if contractions and order == 1:
        prepare(ctx)
        C = label_contractions(ctx, prs, order)
    if contractions:
        prepare(ctx)
        good = np.all([ctx['_good'][b] for b in range(n)], 0)
    else:
        good = np.ones(X.shape[2], bool)
    ef = extra_forms(order)
    single = {b: {nm: form_values(ctx, 'single', nm, (b,), order, d) for nm in ef['single']} for b in range(n)}
    two = {pr: {nm: form_values(ctx, 'two', nm, pr, order, d) for nm in ef['two']} for pr in itertools.combinations(range(n), 2)}
    return dict(X=X, Y=Y, C=C, prs=prs, n=n, good=good, cols=cols, single=single, two=two)


def tier_rows(mods, summed, rng):
    cols = mods[0]['cols']
    cls = np.array([classify(c) for c in cols], dtype=object)
    if summed:
        orient = oriented_mask(cols)
        cls = np.where(orient, cls, None)
    tiers = {t: cls == t for t in ('L1', 'L3', 'dec', 'ext')}
    rows = {t: [] for t in ('L1', 'C', 'L3', 'dec', 'ext', 'Y')}
    for m in mods:
        g = m['good']
        flat = lambda a: a[:, :, g].reshape(a.shape[0]*a.shape[1]*int(g.sum()), a.shape[-1])
        units = []
        if not summed:
            units.append((m['X'], m['Y'], m['C'], None))
        else:
            for occ in occupations(m['n'], M5_SIZES[m['n']]):
                xs = band_sum(m['X'], m['prs'], occ)[None]
                ys = band_sum(m['Y'][..., None], m['prs'], occ)[None, ..., 0]
                cs = band_sum(m['C'], m['prs'], occ)[None] if m['C'] is not None else None
                ex = {}
                for nm in m['single'][0]:
                    ex[('single', nm)] = sum(m['single'][b][nm] for b in occ)[None]
                for nm in m['two'][(0, 1)]:
                    ex[('two', nm)] = sum((m['two'][pr][nm] for pr in itertools.combinations(occ, 2)), 0*m['two'][(0, 1)][nm])[None]
                units.append((xs, ys, cs, ex))
        for x, y, c, ex in units:
            parts = {t: [x[..., tiers[t]]] for t in ('L1', 'L3', 'dec', 'ext')}
            if ex is not None:
                for (kind, nm), v in ex.items():
                    if nm in INTRINSIC_FORMS:
                        parts['L1'].append(v)
                    elif kind == 'single' and nm == 'ImQ3':
                        parts['L3'].append(v)
                    elif kind == 'two' and nm in DECOMPOSED_EXTRINSIC | {'ReTorsion', 'ImTorsion'}:
                        parts['dec'].append(v)
                    else:
                        parts['ext'].append(v)
            for t in ('L1', 'L3', 'dec', 'ext'):
                rows[t].append(flat(np.concatenate(parts[t], -1)))
            rows['C'].append(flat(c) if c is not None else flat(x[..., :0]))
            rows['Y'].append(y[:, :, g].reshape(-1))
    out = {t: np.concatenate(v) for t, v in rows.items()}
    if len(out['Y']) > 60000:
        sel = np.sort(rng.choice(len(out['Y']), 60000, replace=False))
        out = {t: v[sel] for t, v in out.items()}
    return out


def labels_job(args):
    key, params, contractions = args
    rng = np.random.default_rng(20261190)
    out = {}
    for order in (0, 1):
        mods = [model_data(p, order, contractions) for p in params]
        for summed in (False, True):
            r = tier_rows(mods, summed, rng)
            Y = r['Y']
            L1m = r['L1']
            L2m = np.concatenate([L1m, r['C']], 1)
            L3m = np.concatenate([L2m, r['L3']], 1)
            E_all = np.concatenate([r['L3'], r['dec'], r['ext']], 1)
            E_dec = r['dec']
            res = lambda X: fit(X, Y, [])['residual'] if X.shape[1] else 1.
            rk = lambda X: rank(X)[0]
            entry = dict(points=int(len(Y)), residual_L1=res(L1m),
                         residual_L2=res(L2m) if contractions else 'not defined',
                         residual_L3=res(L3m) if contractions else 'not defined',
                         new_beyond_largest_library=new_functions(L3m, Y[:, None])[0], largest_library='L3' if contractions else 'L1',
                         residual_all_invariant_columns=res(np.concatenate([L3m, r['dec'], r['ext']], 1)),
                         intersection_intrinsic_with_all_extrinsic=rk(L2m)+rk(E_all)-rk(np.concatenate([L2m, E_all], 1)),
                         intersection_intrinsic_with_decomposed_extrinsic=rk(L2m)+rk(E_dec)-rk(np.concatenate([L2m, E_dec], 1)),
                         residual_intrinsic_plus_decomposed_extrinsic=res(np.concatenate([L2m, E_dec], 1)))
            out[f"order q^{order} {'band-summed (oriented)' if summed else 'pair-resolved'}"] = entry
    return key, out


def main():
    report = dict(n2_3d_targets=n2_3d())
    print('3D n = 2', report['n2_3d_targets'], flush=True)
    sets = {}
    for p in model_sets().values():
        sets.setdefault((p['dimension'], p['bands']), []).append(p)
    jobs = [(f'{d}D n = {n}', ps, not (d == 3 and n == 2)) for (d, n), ps in sorted(sets.items())]
    with Pool(8) as pool:
        labels = dict(pool.map(labels_job, jobs))
    for k, v in labels.items():
        for kk, e in v.items():
            print(k, kk, {a: (f'{b:.1e}' if isinstance(b, float) else b) for a, b in e.items()}, flush=True)
    report['labels'] = labels
    write(HERE/'results'/'t4_complete.json', dict(report=report, settings=dict(grid=GRID, label_grid=LABEL_GRID,
                                                                            l3_forms=sorted(L3_FORMS),
                                                                            decomposed_extrinsic=sorted(DECOMPOSED_EXTRINSIC))))


if __name__ == '__main__':
    main()
