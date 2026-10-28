"""Phase 3b Task I (development data): third-band universality on n = 5, reductions to n = 3 and n = 2, M5 n = 3 test.

python universality.py   (from this folder) -> results/universality.json

1. Untied fit (n = 5 development models; addendum M1): every third-band sum of the frozen order-q^1 formulas
   (pair-resolved 'inv_w2', band-summed 'oriented inv') is split into one column per third band, the third bands of a
   pair being numbered by energy (first, second, third band outside {nu, gamma}); the other terms are kept. Least
   squares; the per-third-band coefficients must equal the tied ones.
2. Reductions: the frozen formulas (orders q^0 and q^1, pair-resolved and band-summed) evaluated on n = 3
   (PHU_M1-M4, M9-M11) and n = 2 (PHU_T1-T4) development models, every pair / pattern, letter assignment, point:
   relative error.
3. M5 n = 3 test: can the order-q^1 label of n = 3 be written with two-state invariants and the energy ratios of the single
   third band alone (no triple, no velocity insertion)? Rank test of the label against the frozen 'inv' library without
   triple columns and without H-inserted words (pair-resolved and band-summed), and against inv_w2 (with triples).
Grids 2D N = 6, 3D N = 4.
"""
import itertools
import numpy as np
from common import HERE, models, write, read
from qgeom.geometry import band_library as bl
from formula_eval import terms, predict_pair, predict_summed
from fit_tools import model_ctx, pair_rows, summed_rows, fit, rational_residual
from library_eval import axes_list, target, occupations, M5_SIZES
from labels import pair_coefficients
from named_library import full_columns, extras, extra_value
from rank_tools import rank

GRID = {2: 6, 3: 4}
FROZEN = read(HERE/'library_frozen.json')['frozen']


def third_values(ctx, obj, nu, ga, ax, order):
    """Per-third-band values (third bands of (nu, gamma) in energy order) of a third-band-summed column."""
    others = [m for m in range(ctx['bands']) if m not in (nu, ga)]
    sign = -1 if order == 0 else 1
    sw = (ax[1], ax[0])+tuple(ax[2:])
    out = []
    for m in others:
        v = 0
        for a, s in ((tuple(ax), 1), (sw, sign)):
            v = v+s*bl._single_value(ctx, obj, dict(n=nu, g=ga, m=m), a)
        out.append(.5*v)
    return out


def untied(params, key, kind):
    order, ts = terms(key)
    rows_X, rows_Y, names = [], [], None
    rng = np.random.default_rng(20261160)
    for p in params:
        ctx = model_ctx(p, GRID)
        n, d = p['bands'], p['dimension']
        prs = list(itertools.permutations(range(n), 2))
        labels = {pr: pair_coefficients(ctx, pr[0], pr[1], order)[order] for pr in prs}
        axs = axes_list(d, order)
        axs = [axs[i] for i in sorted(rng.choice(len(axs), min(6, len(axs)), replace=False))]
        groups = [(pr,) for pr in prs] if kind == 'pair' else \
            [tuple((a, b) for a in occ for b in range(n) if b not in occ) for occ in occupations(n, M5_SIZES[n])]
        occs = [None]*len(prs) if kind == 'pair' else occupations(n, M5_SIZES[n])
        for ax in axs:
            for grp, occ in zip(groups, occs):
                cols, nm = [], []
                for c, obj, is_extra in ts:
                    if is_extra:
                        cols.append(extra_value(ctx, obj, occ, ax, order))
                        nm.append(obj.name)
                    elif obj.summed:
                        per = [sum(third_values(ctx, obj, a, b, ax, order)[r] for a, b in grp) for r in range(n-2)]
                        cols += per
                        nm += [f'{obj.name} [third band {r+1}]' for r in range(n-2)]
                    else:
                        cols.append(sum(bl.value(ctx, obj, a, b, ax, order) for a, b in grp))
                        nm.append(obj.name)
                rows_X.append(np.stack(cols, -1))
                rows_Y.append(sum(target(labels[pr], ax, order) for pr in grp))
                names = nm
    X, Y = np.concatenate(rows_X), np.concatenate(rows_Y)
    c, *_ = np.linalg.lstsq(X, Y, rcond=None)
    tied = {obj.name: coef for coef, obj, _ in ts}
    out = []
    for name, v in zip(names, c):
        base = name.split(' [third band')[0]
        out.append(dict(column=name, coefficient=float(v), tied=tied[base], deviation=abs(float(v)-tied[base])))
    return dict(residual=float(np.linalg.norm(Y-X@c)/np.linalg.norm(Y)), terms=out,
                max_deviation=max(t['deviation'] for t in out), rank=int(np.linalg.matrix_rank(X)), columns=X.shape[1])


def reduction(params, key, kind):
    order, _ = terms(key)
    num = den = 0.
    per_model = {}
    for p in params:
        ctx = model_ctx(p, GRID)
        n, d = p['bands'], p['dimension']
        nm = dn = 0.
        prs = list(itertools.permutations(range(n), 2))
        labels = {pr: pair_coefficients(ctx, pr[0], pr[1], order)[order] for pr in prs}
        for ax in axes_list(d, order):
            if kind == 'pair':
                for pr in prs:
                    y = target(labels[pr], ax, order)
                    e = predict_pair(ctx, key, pr[0], pr[1], ax)-y
                    nm += float(np.sum(e**2)); dn += float(np.sum(y**2))
            else:
                for occ in occupations(n, M5_SIZES[n]):
                    y = sum(target(labels[(a, b)], ax, order) for a in occ for b in range(n) if b not in occ)
                    e = predict_summed(ctx, key, occ, ax)-y
                    nm += float(np.sum(e**2)); dn += float(np.sum(y**2))
        per_model[p['case_id']] = float(np.sqrt(nm/dn))
        num += nm; den += dn
    return dict(relative_error=float(np.sqrt(num/den)), per_model=per_model)


def n3_test(params):
    out = {}
    for order in (1,):
        cols = {c.name: c for c in full_columns(order)}
        ex = {e.name: e for e in extras(order, unrestricted=True)}
        for kind, variant in (('pair', 'inv'), ('pair', 'inv_w2'), ('summed', 'oriented inv')):
            names = FROZEN[f'order q^{order}'][kind][variant]['columns']
            for drop_triples in (True, False):
                keep = [n for n in names if not (n in cols and cols[n].form and cols[n].form[0] in ('triple', 'hins'))
                        or not drop_triples]
                pair = [cols[n] for n in keep if n in cols]
                extra = [ex[n] for n in keep if n in ex]
                value = lambda ctx, c, nu, ga, ax, o: bl.value(ctx, c, nu, ga, ax, o)
                rng = np.random.default_rng(20261170)
                if kind == 'pair':
                    X, Y, _ = pair_rows(params, pair, value, order, GRID, 80, rng)
                else:
                    X, Y, _ = summed_rows(params, pair, value, order, GRID, 6, rng,
                                          extra_fn=(lambda ctx, occ, ax: np.stack([extra_value(ctx, e, occ, ax, order) for e in extra], -1)) if extra else None)
                r0, r1 = rank(X)[0], rank(np.concatenate([X, Y[:, None]], 1))[0]
                c, *_ = np.linalg.lstsq(X, Y, rcond=None)
                out[f'{kind} {variant}' + (' without triples' if drop_triples else '')] = dict(
                    in_span=r0 == r1, residual=float(np.linalg.norm(Y-X@c)/np.linalg.norm(Y)), columns=X.shape[1])
                print('   n = 3 test', kind, variant, 'without triples' if drop_triples else '', out[list(out)[-1]], flush=True)
    return out


def main():
    dev = models(('development', 'development_n5', 'development_3b', 'two_band'))
    n5 = [p for p in dev.values() if p['bands'] == 5]
    n3 = [p for p in dev.values() if p['bands'] == 3]
    n2 = [p for p in dev.values() if p['bands'] == 2]
    report = dict(untied={}, reductions={})
    for key, kind in (('order q^1 pair inv_w2', 'pair'), ('order q^1 summed oriented inv', 'summed')):
        report['untied'][key] = untied(n5, key, kind)
        print('untied', key, 'residual', report['untied'][key]['residual'], 'max deviation', report['untied'][key]['max_deviation'], flush=True)
    for key, kind in (('order q^0 pair inv', 'pair'), ('order q^0 summed oriented inv', 'summed'),
                      ('order q^1 pair inv_w2', 'pair'), ('order q^1 pair inv_H', 'pair'), ('order q^1 summed oriented inv', 'summed')):
        for name, ps in (('n = 3', n3), ('n = 2', n2)):
            r = reduction(ps, key, kind)
            report['reductions'][f'{key} on {name}'] = r
            print('reduction', key, name, f"{r['relative_error']:.1e}", flush=True)
    report['n3_test'] = n3_test(n3)
    write(HERE/'results'/'universality.json', dict(report=report, settings=dict(grid=GRID)))


if __name__ == '__main__':
    main()
