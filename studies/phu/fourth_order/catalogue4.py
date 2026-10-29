"""Phase 4a Task E: catalogue of the exact linear relations among the named fourth-order columns of each group.

python catalogue4.py   (from this folder) -> results/catalogue4.json, results/relations4.md

Columns per group F (band content exactly F): the census layers L0 (derivatives of the third-order named invariants), L1
(J3, J4, J6, J7 traces), L2 (unit-weight band sums of loops, ∂C, ∂∂Q, ∂(triple) and products sharing the summed band), and the
products of second-order invariants. Relations = null space of the RMS-scaled columns (rows: random blocks, at least 4 x
the column count). Each relation is reduced (row echelon form, exact fractions), dropping in this order: band sums, loops,
derivatives; products are kept to the end. Classes:
  conjugation/symmetry: two columns (index symmetry of a derivative, band exchange, a reversed loop);
  Leibniz: L0 and L1 columns only (derivatives of J1, J2 and of the triple, i.e. ∂C = J3 + J4 type, ∂(triple) = Σ J6);
  sum rule: a band-summed column is involved;
  products: products of second-order invariants with loops (J7 with a repeated band and the like);
  other.
General data: 3D n = 6. Relations that hold only in 2D (2D n = 6 nullity above 3D) and only for small n (3D n = 4, 5
nullity above n = 6) are counted per group. Readable forms: every sum rule and every 'other' relation (relations4.md);
the other classes are counted.
"""
import itertools
from fractions import Fraction
from collections import Counter
import numpy as np
from common import models, HERE, write
import census_tools as ct
import census as cs

GL = ct.GROUP_LABELS
L = ct.FREE_LETTERS
GRID = {2: 6, 3: 4}


def named(F, n):
    cols = [(c, 'L0') for c in cs.L0(F)]+[(c, 'L1') for c in cs.L1(F)]+[(c, 'L2') for c in cs.L2(F, n)]
    cols += [(c, 'P') for c in cs.products(F)]
    return cols


def nullspace(X):
    s = np.sqrt(np.mean(X*X, 0))
    keep = s > 1e-10*s.max()
    Xs = X[:, keep]/s[keep]
    _, sv, vt = np.linalg.svd(Xs, full_matrices=False)
    rank = int((sv/sv[0] > 1e-10).sum())
    N = np.zeros((vt.shape[0]-rank, X.shape[1]))
    N[:, keep] = vt[rank:]/s[keep]
    return N, rank, int((~keep).sum()), [float(sv[rank-1]/sv[0]), float(sv[rank]/sv[0]) if rank < len(sv) else None]


def rref(N, order):
    """Reduced row echelon form of the relation rows N with pivots chosen greedily in the preference order: a column
    becomes a pivot when it is independent of the pivots chosen so far (relative tolerance 1e-8); then R = N[:, piv]^-1 N.
    (The first version eliminated row by row without regard to pivot size and produced ill-conditioned rows.)"""
    k = N.shape[0]
    Q = np.zeros((k, 0))
    piv = []
    scale = np.linalg.norm(N, axis=0).max()
    for c in order:
        v = N[:, c]-Q@(Q.T@N[:, c])
        if np.linalg.norm(v) > 1e-8*scale:
            Q = np.column_stack([Q, v/np.linalg.norm(v)])
            piv.append(c)
            if len(piv) == k:
                break
    R = np.linalg.solve(N[:, piv], N)
    return R, piv


def fractions(terms, X, j):
    """Exact fractions (denominators up to 48, then 1000); None when neither reproduces the relation to 1e-10."""
    for limit in (48, 1000):
        fr = {c: Fraction(float(v)).limit_denominator(limit) for c, v in terms.items()}
        y = X[:, list(fr)]@np.array([float(f) for f in fr.values()])
        dev = float(np.linalg.norm(y)/max(np.linalg.norm(X[:, j]), 1e-300))
        if dev <= 1e-10:
            return {c: f for c, f in fr.items() if f != 0}, dev
    return None, dev


def classify(terms, kinds):
    ks = [kinds[c] for c in terms]
    if any(k == 'L2' for k in ks):
        return 'sum rule'
    if len(terms) <= 2:
        return 'conjugation/symmetry'
    if set(ks) <= {'L0', 'L1'}:
        return 'Leibniz'
    if 'P' in ks and set(ks) <= {'P', 'L1', 'L0'}:
        return 'products'
    return 'other'


def run_group(d, n, F, rng, full=True):
    ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
    data = ct.Data(ps, GRID[d])
    cols = named(F, n)
    cols = list({(c.key(), c.part): (c, k) for c, k in cols}.values())
    blocks = data.blocks(F, L, rng, max(80, 4*len(cols)//data.pts+1))
    X = ct.evaluate([c for c, _ in cols], blocks)
    N, rank, zero, gap = nullspace(X)
    res = dict(columns=len(cols), identically_zero=zero, rank=rank, nullity=N.shape[0], gap=gap)
    if full and N.shape[0]:
        pref = {'L2': 3, 'L1': 2, 'L0': 1, 'P': 0}
        order = sorted(range(len(cols)), key=lambda c: (pref[cols[c][1]], c), reverse=True)
        R, piv = rref(N, order)
        rels, cls, not_rational = [], Counter(), Counter()
        kinds = {c: cols[c][1] for c in range(len(cols))}
        for r, j in enumerate(piv):
            terms = {c: R[r, c] for c in range(len(cols)) if abs(R[r, c]) > 1e-9}
            fr, dev = fractions(terms, X, j)
            k = classify(list(terms), kinds)
            cls[k] += 1
            if fr is None:
                not_rational[k] += 1
                continue
            if k in ('sum rule', 'other'):
                rels.append(dict(cls=k, rational_residual=dev,
                                 text=' '.join(f"{'+' if fr[c] > 0 else '−'} {abs(fr[c]) if abs(fr[c]) != 1 else ''}{cols[c][0].display()}"
                                               for c in fr).lstrip('+ ')+' = 0'))
        res.update(classes=dict(cls), not_rational_by_class=dict(not_rational), readable=rels)
    return res


def main():
    import sys
    from common import read
    rng = np.random.default_rng(20261144)
    if sys.argv[1:] == ['readable']:      # redo only the 3D n = 6 reduction (stable pivots); keep the other counts
        rng = np.random.default_rng(20261151)
        out = read(HERE/'results'/'catalogue4.json')
        for f in (1, 2, 3, 4):
            out[['single', 'two', 'three', 'four'][f-1]]['3D n = 6'] = g6 = run_group(3, 6, GL[:f], rng, True)
            print(GL[:f], g6['columns'], g6['rank'], g6['nullity'], g6.get('classes'), g6.get('not_rational_by_class'), flush=True)
        return finish(out)
    out = {}
    for f in (1, 2, 3, 4):
        F = GL[:f]
        g = {}
        g['3D n = 6'] = run_group(3, 6, F, rng, True)
        for d, n in ((2, 6), (3, 5), (3, 4)):
            if n >= f:
                g[f'{d}D n = {n}'] = run_group(d, n, F, rng, False)
        g['2D-only relations'] = g['2D n = 6']['nullity']-g['3D n = 6']['nullity'] if '2D n = 6' in g else None
        out[['single', 'two', 'three', 'four'][f-1]] = g
        print(F, {k: (v['columns'], v['rank'], v['nullity']) if isinstance(v, dict) else v for k, v in g.items()},
              g['3D n = 6'].get('classes'), flush=True)
    finish(out)


def finish(out):
    write(HERE/'results'/'catalogue4.json', out)
    lines = ['# Phase 4a: readable fourth-order relations (sum rules and others), 3D n = 6', '']
    for gname, g in out.items():
        lines.append(f'## {gname}-state group: classes {g["3D n = 6"].get("classes")}; not reproduced by fractions with '
                     f'denominators up to 1000 (counted, not listed): {g["3D n = 6"].get("not_rational_by_class", {})}')
        for r in g['3D n = 6'].get('readable', []):
            lines.append(f"- [{r['cls']}, residual {r['rational_residual']:.1e}] {r['text']}")
        lines.append('')
    (HERE/'results'/'relations4.md').write_text('\n'.join(lines))


if __name__ == '__main__':
    main()
