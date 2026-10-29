"""Phase 4a Task G, part 2: exact trace-level fit of the pair-resolved order-q² label (ground truth), universality, band-summed
insulator check, frozen result.

python g_fit.py fit          -> results/g_fit.json, g_formula_frozen.json (the frozen trace-level result)
python g_fit.py universality -> results/g_universality.json
python g_fit.py bandsum      -> results/g_bandsum.json

Library: label_library.generate() (B.4 by rule, order-q² term). Target: Y^{νγ}_{ij,hl} (real; antisymmetric in ij, symmetric
in hl). Data: development models n = 4, 5 (normal, Chern and small gap; 3a and 3b sets), grids 2D N = 5, 3D N = 3, BLOCKS random
(pair, letter assignment) blocks per model; a second, disjoint draw for validation. Identically zero columns are found on a
first small draw and dropped. Basis: greedy independent subset in the order two-, three-, four-state (Phase 3b fit_tools),
then least squares with one pruning pass (the Phase 2b/3b learner), coefficients as fractions.
Universality: n = 5 and n = 6, the surviving three- and four-state terms split into one column per summed band (third bands
numbered by energy among the bands other than ν, γ; for the four-state terms the first summed band), refitted.
Band-summed check: the frozen formula summed over ν ∈ occ, γ ∉ occ against the summed exact labels, for n = 4 (one and two
occupied bands), n = 5 (one, two, three) and n = 6 (one, two, three), every subset (non-adjacent ones included),
fit grids 2D N = 8, 3D N = 4; and against the literal full summand of B.1 at finite q (independent route, 3 points per model).
"""
import sys
from collections import Counter
from fractions import Fraction
import itertools
import numpy as np
from common import HERE, models, write, read, build, grid, sha256
import label_library as ll
sys.path.insert(1, str(HERE.parent/'interband'))
from fit_tools import pair_rows, basis, fit, rational_residual  # noqa: E402
from labels import pair_coefficients, jet_context  # noqa: E402
from library_eval import axes_list  # noqa: E402
from labels import multisets  # noqa: E402
from qgeom.geometry import multistate_invariants as mi  # noqa: E402

GRID = {2: 5, 3: 3}


def target(Yn, axes, order=2):
    """Y^{νγ}_{ij,hl} (real) at letter axes (i, j, h, l): the component of the stored multiset (h, l)."""
    i, j, h, l = axes
    d = Yn.shape[-2]
    return Yn[..., i, j, list(multisets(d, 2)).index(tuple(sorted((h, l))))].real


import fit_tools  # noqa: E402
fit_tools.target = target          # the Phase 3b helper handles orders q^0 and q^1 only
BLOCKS = 60
ORDER = 2


def dev_params(bands):
    return [p for p in models(('development', 'development_n5', 'development_3b', 'development_4a')).values() if p['bands'] in bands]


def live_columns(cols, params, rng):
    X, _, _ = pair_rows(params[:4], cols, ll.value, ORDER, GRID, 12, rng)
    s = np.sqrt(np.mean(X**2, 0))
    return [c for c, v in zip(cols, s) if v > 1e-11*s.max()], int((s <= 1e-11*s.max()).sum())


def run_fit():
    cols = ll.generate()
    params = dev_params((4, 5))
    rng = np.random.default_rng(20261140)
    live, zero = live_columns(cols, params, rng)
    print('library', len(cols), 'live', len(live), flush=True)
    X, Y, _ = pair_rows(params, live, ll.value, ORDER, GRID, BLOCKS, rng)
    Xv, Yv, _ = pair_rows(params, live, ll.value, ORDER, GRID, BLOCKS, np.random.default_rng(20261141))
    order_idx = sorted(range(len(live)), key=lambda c: ('two', 'three', 'four').index(live[c].content))
    kept = basis(X, order_idx)
    names = [live[c].name for c in kept]
    res = fit(X[:, kept], Y, names)
    res['rational_residual'] = rational_residual(X[:, kept], Y, res)
    res['validation_residual'] = rational_residual(Xv[:, kept], Yv, res)
    surviving = Counter(live[kept[t['index']]].content for t in res['terms'])
    by_power = Counter(live[kept[t['index']]].power for t in res['terms'])
    res.pop('coefficients', None)
    out = dict(library=len(cols), library_by_content=dict(Counter(c.content for c in cols)), identically_zero=zero,
               live=len(live), basis=len(kept), basis_by_content=dict(Counter(live[c].content for c in kept)),
               surviving_by_content=dict(surviving), surviving_by_power=dict(by_power), rows=len(Y), **res)
    print({k: v for k, v in out.items() if k != 'terms'}, flush=True)
    for t in res['terms']:
        print(f"   {t['fraction']:>8}  ({t['deviation']:.0e})  {t['column']}", flush=True)
    frozen = [dict(column=t['column'], fraction=t['fraction'], spec=column_spec(live[kept[t['index']]])) for t in res['terms']]
    write(HERE/'results'/'g_fit.json', dict(fit=out, settings=dict(grid=GRID, blocks=BLOCKS)))
    write(HERE/'g_formula_frozen.json', dict(note='Trace-level result for the order-q² term, frozen before any held-out evaluation.',
                                             terms=frozen))


def column_spec(c):
    return dict(vi=list(c.vi), vj=list(c.vj), word=[list(w) for w in c.word], den=[list(x) for x in c.den], power=c.power,
                part=c.part, bands=list(c.bands))


def spec_column(s):
    t = lambda x: tuple(tuple(y) if isinstance(y, list) else y for y in x)
    den = tuple((k, tuple(v) if isinstance(v, list) else v) for k, v in s['den'])
    c = ll.Column('', (s['vi'][0], tuple(s['vi'][1])), (s['vj'][0], tuple(s['vj'][1])),
                  tuple((b, tuple(T)) for b, T in s['word']), den, s['power'], s['part'], tuple(s['bands']))
    c.name = ll.render(c)
    return c


def frozen():
    f = read(HERE/'g_formula_frozen.json')
    return [(spec_column(t['spec']), Fraction(t['fraction'])) for t in f['terms']]


def formula_value(ctx, terms, nu, ga, ax, per_band=None):
    return sum(float(c)*ll.value(ctx, col, nu, ga, ax) for col, c in terms)


def run_universality():
    terms = frozen()
    rng = np.random.default_rng(20261142)
    out = {}
    for n in (5, 6):
        params = [p for p in dev_params((n,)) if p['category'] != 'small_gap']
        cols, names, base = [], [], []
        for col, c in terms:
            if col.content == 'two':
                base.append((col, c))
                continue
            for r in range(n-2):
                cols.append((col, r))
                names.append(f'{col.name} [summed band {r+1}]')
        X, Y = [], []
        for p in params:
            ctx = jet_context(build(p), grid(GRID[p['dimension']], p['dimension']).reshape(-1, p['dimension']), 3)
            prs = list(itertools.permutations(range(n), 2))
            axs = axes_list(p['dimension'], ORDER)
            for b in rng.choice(len(prs)*len(axs), 40, replace=False):
                pr, ax = prs[b // len(axs)], axs[b % len(axs)]
                y = target(pair_coefficients(ctx, pr[0], pr[1], ORDER)[ORDER], ax, ORDER)
                y = y-sum(float(c)*ll.value(ctx, col, pr[0], pr[1], ax) for col, c in base)
                X.append(np.stack([ll.value(ctx, col, pr[0], pr[1], ax, per_band=('m', r)) for col, r in cols], -1))
                Y.append(y)
            mi.clear_cache(ctx)
        X, Y = np.concatenate(X), np.concatenate(Y)
        coef, *_ = np.linalg.lstsq(X, Y, rcond=None)
        tied = {col.name: float(c) for col, c in terms if col.content != 'two'}
        dev = max(abs(coef[t]-tied[cols[t][0].name])/max(abs(tied[cols[t][0].name]), 1e-300) for t in range(len(cols)))
        out[f'n = {n}'] = dict(models=[p['case_id'] for p in params], columns=len(cols), max_relative_deviation_from_tied=float(dev),
                               residual=float(np.linalg.norm(X@coef-Y)/np.linalg.norm(Y)),
                               rank=int(np.linalg.matrix_rank(X/np.maximum(np.sqrt(np.mean(X**2, 0)), 1e-300), tol=1e-9*np.sqrt(len(Y)))))
        print(n, out[f'n = {n}'], flush=True)
    write(HERE/'results'/'g_universality.json', out)


def occupations(n, sizes):
    return [occ for s in sizes for occ in itertools.combinations(range(n), s)]


SIZES = {4: (1, 2), 5: (1, 2, 3), 6: (1, 2, 3)}


def run_bandsum():
    terms = frozen()
    rng = np.random.default_rng(20261143)
    out = {}
    for p in dev_params((4, 5, 6)):
        d, n = p['dimension'], p['bands']
        model = build(p)
        k = grid({2: 8, 3: 4}[d], d).reshape(-1, d)
        ctx = jet_context(model, k, 3)
        prs = list(itertools.permutations(range(n), 2))
        Yp = {pr: pair_coefficients(ctx, pr[0], pr[1], ORDER)[ORDER] for pr in prs}
        axs = axes_list(d, ORDER)
        axs = [axs[t] for t in rng.choice(len(axs), min(12, len(axs)), replace=False)]
        err, scale = 0., 0.
        for ax in axs:
            F = {pr: formula_value(ctx, terms, pr[0], pr[1], ax) for pr in prs}
            for occ in occupations(n, SIZES[n]):
                sel = [pr for pr in prs if pr[0] in occ and pr[1] not in occ]
                lab = sum(target(Yp[pr], ax, ORDER) for pr in sel)
                fo = sum(F[pr] for pr in sel)
                err, scale = max(err, float(np.abs(fo-lab).max())), max(scale, float(np.abs(lab).max()))
        worst = err/scale        # largest pointwise error over the largest |summed label| of the model
        mi.clear_cache(ctx)
        out[p['case_id']] = dict(d=d, n=n, category=p['category'], worst_pointwise_over_max=worst)
        print(p['case_id'], d, n, f'{worst:.1e}', flush=True)
    write(HERE/'results'/'g_bandsum.json', out)


if __name__ == '__main__':
    dict(fit=run_fit, universality=run_universality, bandsum=run_bandsum)[sys.argv[1]]()
