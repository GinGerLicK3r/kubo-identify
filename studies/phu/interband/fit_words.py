"""Phase 3b Task G: word-level fit of the pair-resolved labels at orders q^0 and q^1 (ground-truth representation).

python fit_words.py   (from this folder) -> results/fit_words.json

Library: word_library.generate(order) (Appendix B.4 by rule). Data: development n = 4 and 5 (2D and 3D; 3a, 3b sets);
grids 2D N = 5, 3D N = 3; 80 random (pair, letter assignment) blocks per model for the basis and fit; a second, disjoint
draw of 80 blocks per model for validation. Basis: greedy independent subset in the order two-state, three-state,
four-state words (generation order within each), then least squares with one pruning pass, fractions.
Targets: Y^{nu gamma}_{ij} (order q^0, real) and Im[Y^{nu gamma}_{ij,h}] (order q^1).
Reported: library size, zero columns, basis size, surviving terms by band content, coefficients as fractions,
residual (float and with the fractions), validation residual.
"""
from collections import Counter
import numpy as np
from common import HERE, models, write
from word_library import generate, value
from fit_tools import pair_rows, basis, fit, rational_residual

GRID = {2: 5, 3: 3}
BLOCKS = 80


def main():
    params = [p for p in models(('development', 'development_n5', 'development_3b')).values() if p['bands'] in (4, 5)]
    out = {}
    for order in (0, 1):
        cols = generate(order)
        rng = np.random.default_rng(20261120+order)
        X, Y, _ = pair_rows(params, cols, value, order, GRID, BLOCKS, rng)
        Xv, Yv, _ = pair_rows(params, cols, value, order, GRID, BLOCKS, np.random.default_rng(20261130+order))
        rank_order = sorted(range(len(cols)), key=lambda c: ('two', 'three', 'four').index(cols[c].content))
        kept = basis(X, rank_order)
        names = [cols[c].name for c in kept]
        res = fit(X[:, kept], Y, names)
        res['rational_residual'] = rational_residual(X[:, kept], Y, res)
        res['validation_residual'] = rational_residual(Xv[:, kept], Yv, res)
        surviving = Counter(cols[kept[t['index']]].content for t in res['terms'])
        zero = int(np.sum(np.sqrt(np.mean(X**2, 0)) < 1e-12*np.sqrt(np.mean(X**2, 0)).max()))
        res.pop('coefficients')
        out[f'order q^{order}'] = dict(library=len(cols), identically_zero=zero, basis=len(kept),
                                       library_by_content=dict(Counter(c.content for c in cols)),
                                       basis_by_content=dict(Counter(cols[c].content for c in kept)),
                                       surviving_by_content=dict(surviving), rows=len(Y), **res)
        print(f'order q^{order}', {k: v for k, v in out[f"order q^{order}"].items() if k != 'terms'}, flush=True)
        for t in res['terms']:
            print(f"   {t['fraction']:>8}  ({t['deviation']:.0e})  {t['column']}")
    write(HERE/'results'/'fit_words.json', dict(fits=out, settings=dict(grid=GRID, blocks=BLOCKS)))


if __name__ == '__main__':
    main()
