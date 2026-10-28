"""Phase 3b Task H: named-form fits on the frozen libraries (development data only; no held-out model is read).

python fit_named.py   (from this folder) -> results/fit_named.json, formula_frozen.json

Libraries: library_frozen.json (rank-tested and committed before this script). Fits, per order q^0 and q^1:
  pair-resolved Y^{nu gamma}: inv (main library), inv_w2, inv_H;
  band-summed sum_{nu in occ} sum_{gamma not in occ} Y^{nu gamma} over every M5 occupation pattern:
    oriented inv (main library), unrestricted inv, unrestricted all.
Data: development n = 4 and 5 (2D and 3D); grids 2D N = 6, 3D N = 4 (other points than the freeze); fit rows and
validation rows are disjoint random draws (pair-resolved: 60 (pair, letter assignment) blocks per model; band-summed:
4 letter assignments per model x every pattern). Method: least squares on RMS-scaled columns, one pruning pass
(|scaled coefficient| < 1e-8 x max), refit; coefficients as fractions (denominator <= 4000); residual with the fractions
on the fit rows and on the validation rows. LASSO once (sparse_baseline.discover_formula, unchanged, Phase 2a/2b
options) on the main band-summed order-q^1 fit, for the methods comparison.
"""
from types import SimpleNamespace
import numpy as np
from common import HERE, models, write, read, sha256
from qgeom.geometry import band_library as bl
from qgeom.discovery.sparse_baseline import discover_formula
from named_library import full_columns, extras, extra_value, category, CATEGORY_NAMES
from fit_tools import pair_rows, summed_rows, fit, rational_residual

GRID = {2: 6, 3: 4}
PAIR_BLOCKS, SUM_AXES = 60, 4
FROZEN = read(HERE/'library_frozen.json')['frozen']
LASSO_OPTIONS = {'lasso_points': 61, 'lasso_decades': 10,
                 'lasso': {'kkt_normalized_tolerance': 1e-07, 'max_sweeps': 1000000, 'polish_every': 5},
                 'ridge': {'relative_penalties': [1e-08, 1e-06, 0.0001, 0.01, 1.0]},
                 'selection': {'response_relative_limit': 1e-08, 'tie_tolerance': 1e-12}}


def resolve(order, names):
    """Column objects (pair columns) and extras for a frozen list of names, in that order."""
    cols = {c.name: c for c in full_columns(order)}
    ex = {e.name: e for e in extras(order, unrestricted=True)}
    pair = [cols[n] for n in names if n in cols]
    extra = [ex[n] for n in names if n in ex]
    assert len(pair)+len(extra) == len(names)
    return pair, extra


def value(ctx, c, nu, ga, ax, o):
    return bl.value(ctx, c, nu, ga, ax, o)


def describe(res, pair, extra, order):
    objs = pair+extra
    out = []
    for t in res['terms']:
        o = objs[t['index']]
        cat = category(o) if o in pair else (1 if o.kind == 'single' else 2 if o.form in ('g', 'Omega', 'dg', 'dOmega') else 3)
        out.append(dict(t, category=CATEGORY_NAMES[cat]))
    return out


def run_fit(params, order, kind, variant, seed, lasso=False):
    pair, extra = resolve(order, FROZEN[f'order q^{order}'][kind][variant]['columns'])
    names = [c.name for c in pair]+[e.name for e in extra]          # the column order of X (pair columns, then extras)
    ex_fn = (lambda ctx, occ, ax: np.stack([extra_value(ctx, e, occ, ax, order) for e in extra], -1)) if extra else None
    if kind == 'pair':
        X, Y, ids = pair_rows(params, pair, value, order, GRID, PAIR_BLOCKS, np.random.default_rng(seed))
        Xv, Yv, _ = pair_rows(params, pair, value, order, GRID, PAIR_BLOCKS, np.random.default_rng(seed+1))
    else:
        X, Y, ids = summed_rows(params, pair, value, order, GRID, SUM_AXES, np.random.default_rng(seed), extra_fn=ex_fn)
        Xv, Yv, _ = summed_rows(params, pair, value, order, GRID, SUM_AXES, np.random.default_rng(seed+1), extra_fn=ex_fn)
    res = fit(X, Y, names)
    res['rational_residual'] = rational_residual(X, Y, res)
    res['validation_residual'] = rational_residual(Xv, Yv, res)
    res['max_fraction_deviation'] = max((t['deviation'] for t in res['terms']), default=0.)
    res['terms'] = describe(res, pair, extra, order)
    res.pop('coefficients')
    res.update(library_size=len(names), rows=len(Y), validation_rows=len(Yv), library_sha256=FROZEN[f'order q^{order}'][kind][variant]['sha256'])
    if lasso:
        cases = sorted({i[0] for i in ids})
        half = set(cases[::2])
        tr = {c: dict(X=X[[i for i, b in enumerate(ids) if b[0] == c]], y=Y[[i for i, b in enumerate(ids) if b[0] == c]])
              for c in cases if c in half}
        va = {c: dict(X=X[[i for i, b in enumerate(ids) if b[0] == c]], y=Y[[i for i, b in enumerate(ids) if b[0] == c]])
              for c in cases if c not in half}
        try:
            lr = discover_formula(tr, va, SimpleNamespace(names=names), LASSO_OPTIONS)
            sel = lr['selected']
            kept = {t['index'] for t in res['terms']}
            res['lasso'] = dict(selected_size=len(sel['support']) if sel else None,
                                selected_validation=max(e['relative_l2'] for e in sel['validation_errors'].values()) if sel else None,
                                contains_ols_support=kept <= set(sel['support']) if sel else None,
                                ols_support_size=len(kept), failure=None)
        except ArithmeticError as exc:
            res['lasso'] = dict(failure=str(exc))
    return res


def main():
    params = [p for p in models(('development', 'development_n5', 'development_3b')).values() if p['bands'] in (4, 5)]
    out = {}
    plan = [('pair', 'inv'), ('pair', 'inv_w2'), ('pair', 'inv_H'),
            ('summed', 'oriented inv'), ('summed', 'unrestricted inv'), ('summed', 'unrestricted all')]
    for order in (0, 1):
        for kind, variant in plan:
            key = f'order q^{order} {kind} {variant}'
            out[key] = run_fit(params, order, kind, variant, 20261150+10*order,
                               lasso=(order == 1 and kind == 'summed' and variant == 'oriented inv'))
            r = out[key]
            print(key, 'terms', r['n_terms'], 'of', r['library_size'], 'residual', f"{r['rational_residual']:.1e}",
                  'validation', f"{r['validation_residual']:.1e}", 'max fraction deviation', f"{r['max_fraction_deviation']:.0e}",
                  r.get('lasso', ''), flush=True)
    write(HERE/'results'/'fit_named.json', dict(fits=out, settings=dict(grid=GRID, pair_blocks=PAIR_BLOCKS, summed_axes=SUM_AXES,
                                                                       library_frozen_sha256=sha256(HERE/'library_frozen.json'))))
    formula = {k: dict(terms=[dict(column=t['column'], fraction=t['fraction'], category=t['category']) for t in v['terms']],
                       library_sha256=v['library_sha256'], residual=v['rational_residual'])
               for k, v in out.items()}
    write(HERE/'formula_frozen.json', dict(formula=formula, note='Frozen before any held-out model is read.'))


if __name__ == '__main__':
    main()
