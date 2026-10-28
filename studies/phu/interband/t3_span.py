"""Phase 3b task T3: do the labels lie in the span of the M5 invariant columns? (pair-resolved and band-summed)

python t3_span.py   (from this folder) -> results/t3_span.json

Columns: geometry/band_library.generate(order, h_inserted=True, w2=True), deduplicated on the most general data
(3D n = 5, PHU_F3: identically zero columns and columns equal up to sign to an earlier one are dropped; generation
order puts invariant columns first). Library variants (pair level):
  two_state   columns without a third band;
  inv         invariant columns (third-band sums with weights 1 and w1; triples with w1 only);
  inv_w2      inv + triples with weight w2 = (eps^g - eps^m)/(eps^g - eps^n) (so the unit-weight triple sum);
  inv_H       inv + H-inserted words (velocity-inserted words of 3a S2, velocity-dressed torsion);
  all         every column.
Band-summed labels: sum over nu in an occupied set and gamma outside it, every occupation pattern of M5
(n = 4: one and two occupied bands; n = 5: one, two and three; every subset, so non-adjacent ones too).
  oriented      pair columns summed over the pattern, without two-state forms of the pair (gamma, mu) and
                single-state forms of mu (tensors that would carry two unoccupied labels), plus occupied-only
                columns: sum_{nu occ} single-state forms of nu, sum_{nu < nu' occ} two-state forms of (nu, nu');
                internal third-band sums are kept whole (user's rule, 2026-10-27);
  unrestricted  every pair column summed, plus sum_{gamma unocc} single-state forms of gamma and
                sum_{gamma < gamma' unocc} two-state forms of (gamma, gamma') (diagnostic; always reported).
Reported per variant: library rank, rank with the label, relative least-squares residual.
Data: general set n = 4 and 5 (2D and 3D, development models of 3a and 3b), and separately n = 3 and n = 2.
Grids 2D N = 5, 3D N = 3.
"""
import itertools
from multiprocessing import Pool
import numpy as np
from common import HERE, models, write
from qgeom.geometry import band_library as bl
from qgeom.geometry import multistate_invariants as mi
from qgeom.geometry.multiband_jets import model_band_jets
from common import build, grid
from library_eval import pair_block, band_sum, occupations, dedup, axes_list, M5_SIZES
from rank_tools import rank

GRID = {2: 5, 3: 3}
DEDUP_MODEL = 'PHU_F3'


def variant_mask(cols, variant):
    out = []
    for c in cols:
        kind = c.form[0] if c.form else None
        hins = kind == 'hins'
        w2 = c.weight == 'w2'
        third = c.summed
        ok = dict(two_state=not third and not hins, inv=not hins and not w2, inv_w2=not hins,
                  inv_H=not w2, all=True)[variant]
        out.append(ok)
    return np.array(out)


def oriented_mask(cols):
    bad = lambda c: c.form and ((c.form[0] == 'two' and set(c.form[2]) == {'g', 'm'}) or
                                (c.form[0] == 'single' and c.form[2] == ('m',)))
    return np.array([not bad(c) for c in cols])


def form_values(ctx, kind, name, bands, order, d):
    """(axes, points, placements) for a form of rank 2 + order, (anti)symmetrized in ij like the target."""
    r = 2+order
    sign = -1 if order == 0 else 1
    perms = list(itertools.permutations(range(r)))
    out = []
    for ax in axes_list(d, order):
        sw = (ax[1], ax[0])+tuple(ax[2:])
        row = []
        for perm in perms:
            v = 0
            for a, s in ((ax, 1), (sw, sign)):
                v = v+s*mi.evaluate(ctx, bl._form_expr(kind, name, bands, tuple(a[q] for q in perm))).real
            row.append(.5*v)
        out.append(np.stack(row, -1))
    return np.stack(out, 0)


def extra_forms(order):
    if order == 0:
        return dict(single=('g', 'Omega'), two=('g', 'Omega'))
    return dict(single=('dg', 'dOmega', 'ReQ3', 'ImQ3'), two=('dg', 'dOmega', 'ReXi', 'ImXi', 'ReTorsion', 'ImTorsion', 'T'))


def model_job(args):
    case, p, cols_by_order = args
    d, n = p['dimension'], p['bands']
    ctx = model_band_jets(build(p), grid(GRID[d], d).reshape(-1, d), 3)
    out = {}
    for order, cols in cols_by_order.items():
        X, Y, prs = pair_block(p, cols, order, GRID, ctx=ctx)
        ef = extra_forms(order)
        single = {b: np.concatenate([form_values(ctx, 'single', nm, (b,), order, d) for nm in ef['single']], -1)
                  for b in range(n)}
        two = {pr: np.concatenate([form_values(ctx, 'two', nm, pr, order, d) for nm in ef['two']], -1)
               for pr in itertools.combinations(range(n), 2)}
        mi.clear_cache(ctx)
        out[order] = dict(X=X, Y=Y, prs=prs, single=single, two=two)
    return case, d, n, out


def pair_rows(res, order, mask):
    X = np.concatenate([r[order]['X'][..., mask].reshape(-1, mask.sum()) for r in res], 0)
    Y = np.concatenate([r[order]['Y'].reshape(-1) for r in res], 0)
    return X, Y


def summed_rows(res, n_of, order, mask, mode):
    Xs, Ys = [], []
    for r, n in zip(res, n_of):
        o = r[order]
        for occ in occupations(n, M5_SIZES[n]):
            unocc = [b for b in range(n) if b not in occ]
            xp = band_sum(o['X'][..., mask], o['prs'], occ)
            y = band_sum(o['Y'][..., None], o['prs'], occ)[..., 0]
            occ_single = sum(o['single'][b] for b in occ)
            occ_two = sum((o['two'][pr] for pr in itertools.combinations(occ, 2)), 0*o['two'][(0, 1)])
            extra = [occ_single, occ_two]
            if mode == 'unrestricted':
                extra += [sum(o['single'][b] for b in unocc),
                          sum((o['two'][pr] for pr in itertools.combinations(unocc, 2)), 0*o['two'][(0, 1)])]
            x = np.concatenate([xp]+extra, -1)
            Xs.append(x.reshape(-1, x.shape[-1]))
            Ys.append(y.reshape(-1))
    return np.concatenate(Xs, 0), np.concatenate(Ys, 0)


def span_test(X, Y):
    r0, s0 = rank(X)
    r1, s1 = rank(np.concatenate([X, Y[:, None]], 1))
    rms = np.sqrt(np.mean(X**2, 0))
    rms[rms == 0] = 1
    c, *_ = np.linalg.lstsq(X/rms, Y, rcond=None)
    resid = float(np.linalg.norm(Y-(X/rms)@c)/np.linalg.norm(Y))
    return dict(columns=int(X.shape[1]), rank=r0, rank_with_label=r1, in_span=r1 == r0, residual=resid)


def main():
    sets = models(('development', 'development_n5', 'development_3b', 'two_band'))
    full = {o: bl.generate(o, h_inserted=True, w2=True) for o in (0, 1)}
    # deduplicate on the most general data set (3D n = 5)
    _, _, _, ref = model_job((DEDUP_MODEL, sets[DEDUP_MODEL], full))
    kept = {o: [full[o][c] for c in dedup(ref[o]['X'].reshape(-1, len(full[o])))] for o in (0, 1)}
    print('kept columns', {o: len(v) for o, v in kept.items()}, flush=True)
    jobs = [(c, p, kept) for c, p in sets.items()]
    with Pool(8) as pool:
        results = pool.map(model_job, jobs)
    groups = dict(general=lambda d, n: n in (4, 5), n3=lambda d, n: n == 3, n2=lambda d, n: n == 2)
    report = {}
    for gname, sel in groups.items():
        for dims in ((2, 3), (2,), (3,)):
            res = [(r[3], r[2]) for r in results if sel(r[1], r[2]) and r[1] in dims]
            if not res:
                continue
            key = f"{gname} {'+'.join(f'{d}D' for d in dims)}"
            entry = {}
            for order in (0, 1):
                cols = kept[order]
                e = dict(pair={}, summed={})
                for v in ('two_state', 'inv', 'inv_w2', 'inv_H', 'all'):
                    m = variant_mask(cols, v)
                    e['pair'][v] = span_test(*pair_rows([x for x, _ in res], order, m))
                    if gname != 'n2' or v == 'two_state':
                        for mode in ('oriented', 'unrestricted'):
                            mm = m & oriented_mask(cols) if mode == 'oriented' else m
                            e['summed'][f'{mode} {v}'] = span_test(*summed_rows([x for x, _ in res], [n for _, n in res], order, mm, mode))
                entry[f'order q^{order}'] = e
            report[key] = entry
            print(key, {o: {k: (v['rank'], v['in_span'], f"{v['residual']:.1e}") for k, v in e['pair'].items()}
                        for o, e in entry.items()}, flush=True)
            print('   summed', {o: {k: (v['rank'], v['in_span'], f"{v['residual']:.1e}") for k, v in e['summed'].items()}
                                for o, e in entry.items()}, flush=True)
    write(HERE/'results'/'t3_span.json', dict(
        report=report, kept_columns={o: [c.name for c in v] for o, v in kept.items()},
        settings=dict(grid=GRID, dedup_model=DEDUP_MODEL, occupation_sizes=M5_SIZES)))


if __name__ == '__main__':
    main()
