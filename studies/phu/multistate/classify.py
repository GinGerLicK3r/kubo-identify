"""Phase 3a Task D: are all relations among band words elementary?

python classify.py [orders]   (from this folder; default 2 3; writes results/classify_<order>.json)

For each group with fixed labels F (f = 1, 2, 3) the full word library is built in group semantics
(word_algebra.library: every word over subsets of F, with summed labels running over the bands outside F,
each appearing at least twice). Its numerical null space on a data set is compared with the span of the
elementary relations E1-E6 of word_algebra (exact fractions):
  general  3D n = 5    E1, E2, E3, E6
  n4       3D n = 4    plus E4 when one band lies outside F (f = 3)
  n3       3D n = 3    plus E4 when one band lies outside F (f = 2); f = 3 has none outside
  2D       2D n = 5    plus E5 (antisymmetrization over three letters)
Reported per group and data set: library size, numerical nullity, rank of the elementary relations, the
largest residual of an elementary relation on the data (a check of the generator), and the number of
relations NOT generated (with readable forms). Zero means every exact relation found in Task D follows from
P^alpha P^beta = delta^{alpha beta} P^alpha (with derivatives and band selection), rank one, completeness
and, in 2D, the dimension. Where relations remain at order 3, the test is repeated with the two-state
structure identity E7 added (word_algebra docstring).
"""
import sys
from fractions import Fraction
import numpy as np
from common import HERE, write
from words_rank import contexts, rows_for, ROW_FACTOR, TOL, MAX_DENOMINATOR
from qgeom.geometry import band_words as bw
import word_algebra as wa

DATA = [('general', (3, 5), dict()), ('n4', (3, 4), dict(one_band_rule=True)),
        ('n3', (3, 3), dict(one_band_rule=True)), ('2D', (2, 5), dict())]


def columns_for(keys, F, n):
    summed = tuple(b for b in bw.LABELS if b not in F)
    cols = []
    for key in keys:
        used = tuple(s for s in summed if any(b == s for b, _ in key))
        if n-len(F) < len(used):
            continue                       # structurally zero: not enough bands outside F
        for part in (('re',) if bw.reverse(key) == key else ('re', 'im')):
            cols.append(bw.Column(key, part, F, used))
    return cols


def rank_of(m, tol=1e-9):
    if m.shape[0] == 0:
        return 0
    s = np.linalg.svd(m, compute_uv=False)
    return int((s > tol*s[0]).sum()) if s[0] > 0 else 0


def preference(col):
    """Pivot order (dropped first): summed words, then more factors."""
    return (len(col.summed), col.factors)


def readable_extras(xs, gz, nlib, cols, sc, nonzero, count):
    """Exact relations not in the span of the elementary ones, in readable form. The elementary relations are
    put in reduced row echelon form (pivots: summed and long words first); the data restricted to the remaining
    free columns (the simplest words) then has a null space of dimension `count`, whose reduced rows are the
    missing relations among simple words, modulo elementary ones."""
    order = sorted(range(nlib), key=lambda c: (preference(cols[c]), c), reverse=True)
    g = gz[:, :nlib][np.abs(gz[:, nlib:]).max(axis=1) < 1e-14] if gz.shape[1] > nlib else gz.copy()
    pivots = []
    for j in order:                                   # Gaussian elimination by columns in preference order
        if g.shape[0] == 0:
            break
        r = int(np.argmax(np.abs(g[:, j])))
        if abs(g[r, j]) < 1e-9:
            continue
        g[r] /= g[r, j]
        g -= np.outer(g[:, j], g[r])
        g[r, j] = 1.
        g[r] = g[r]
        pivots.append(j)
        g = np.delete(g, r, axis=0) if False else g
        g[r] = 0.                                     # this pivot row is used up
    free = [c for c in range(nlib) if c not in pivots and nonzero[c]]
    xf = xs[:, free]
    _, s, vt = np.linalg.svd(xf, full_matrices=False)
    null = vt[(s/s[0]) < TOL] if s.size else np.zeros((0, len(free)))
    out = []
    m = null.copy()
    fo = sorted(range(len(free)), key=lambda c: (preference(cols[free[c]]), c), reverse=True)
    piv = []
    for r in range(m.shape[0]):
        j = next(c for c in fo if c not in piv and abs(m[r, c]) > 1e-8*np.abs(m[r]).max())
        piv.append(j)
        m[r] /= m[r, j]
        for s_ in range(m.shape[0]):
            if s_ != r:
                m[s_] -= m[s_, j]*m[r]
    unscale = np.where(nonzero, sc, 1.)[free]
    for r, j in enumerate(piv):
        v = m[r]/unscale
        v = v/v[j]
        terms = {cols[free[c]].name: Fraction(float(-v[c])).limit_denominator(MAX_DENOMINATOR)
                 for c in range(len(free)) if c != j and abs(m[r, c]) > 1e-9}
        dev = max((abs(-v[c]-float(terms[cols[free[c]].name])) for c in range(len(free))
                   if c != j and abs(m[r, c]) > 1e-9), default=0.)
        out.append(dict(dropped=cols[free[j]].name, equals={k: str(t) for k, t in terms.items()},
                        max_fraction_deviation=float(dev), free_columns=len(free)))
    return out[:count] if len(out) >= count else out


def analyse(order, f, tag, ds, opts, data, rng, structure=False):
    F = bw.LABELS[:f]
    n = ds[1]
    keys = wa.library(order, F)
    cols = columns_for(keys, F, n)
    colkeys = [(c.word, c.part) for c in cols]
    x = rows_for(cols, data, order, f, rng, ROW_FACTOR*len(cols))
    sc = np.sqrt(np.mean(x*x, axis=0))
    nonzero = sc > 1e-12*np.median(sc[sc > 0])
    xs = x/np.where(nonzero, sc, 1.)
    xs[:, ~nonzero] = 0.
    s, vt = np.linalg.svd(xs, full_matrices=False)[1:]
    rank = int((s/s[0] >= TOL).sum())
    null = vt[rank:]                                                       # scaled coordinates
    zero_cols = int((~nonzero).sum())
    extra = f-1                                     # auxiliary summed labels for intermediate words
    rels = wa.generate(order, F, n, dimension=ds[0], extra=extra, structure=structure, **opts)
    rels = [dict(r) for r in {tuple(sorted(r.items())) for r in rels}]
    aux_keys = [k for k in wa.library(order, F, extra=extra) if k not in set(keys)]
    aux = [(k, p) for k in aux_keys for p in (('re',) if bw.reverse(k) == k else ('re', 'im'))]
    allkeys = colkeys+aux
    lib_index = {c: i for i, c in enumerate(colkeys)}
    rows = wa.real_rows(rels, allkeys, skip_missing=True)
    g = np.zeros((len(rows), len(allkeys)))
    for r, row in enumerate(rows):
        for c, v in row.items():
            g[r, c] = float(v)
    nlib = len(colkeys)
    g[:, :nlib] *= np.where(nonzero, sc, 1.)[None, :]
    norms = np.linalg.norm(g, axis=1)
    g = g[norms > 0]/norms[norms > 0][:, None]
    zero_rows = np.zeros((int((~nonzero).sum()), len(allkeys)))
    zero_rows[:, :nlib] = np.eye(nlib)[~nonzero]
    gz = np.concatenate([g, zero_rows], axis=0)
    # relations among library columns implied by the generated ones: rank(G) - rank(G restricted to auxiliary words)
    r_all = rank_of(gz)
    r_aux = rank_of(gz[:, nlib:]) if aux else 0
    r_gen = r_all-r_aux
    pure = gz[np.abs(gz[:, nlib:]).max(axis=1) < 1e-14][:, :nlib] if aux else gz
    resid = float(np.abs(xs@pure.T).max()/np.sqrt(xs.shape[0])) if pure.shape[0] else 0.
    null_full = np.zeros((null.shape[0], len(allkeys)))
    null_full[:, :nlib] = null
    r_union = rank_of(np.concatenate([gz, null_full], axis=0))-r_aux
    nullity = len(cols)-rank
    out = dict(library_columns=len(cols), auxiliary_columns=len(aux), identically_zero_columns=zero_cols, nullity=nullity,
               elementary_rank=r_gen, union_rank=r_union, generated_relations=len(rels),
               max_generated_residual=resid, not_generated=r_union-r_gen, elementary_outside_nullspace=r_gen-nullity)
    if r_union > r_gen:                     # list the relations not generated, in exact readable form
        out['not_generated_examples'] = readable_extras(xs, gz, nlib, cols, sc, nonzero, r_union-r_gen)
    return out


def main():
    orders = [int(a) for a in sys.argv[1:]] or [2, 3]
    rng = np.random.default_rng(20261109)
    data = {ds: contexts(*ds) for _, ds, _ in DATA}
    for order in orders:
        report = dict(order=order)
        for f in (1, 2, 3):
            for tag, ds, opts in DATA:
                if ds[1] < f:
                    continue
                r = analyse(order, f, tag, ds, opts, data[ds], rng)
                if r['not_generated'] and order == 3:          # retry with the two-state structure identity E7
                    r['with_structure_identity'] = {k: v for k, v in analyse(order, f, tag, ds, opts, data[ds], rng, True).items()
                                                    if k in ('elementary_rank', 'union_rank', 'not_generated', 'max_generated_residual',
                                                             'not_generated_examples')}
                report[f"{''.join(bw.GREEK[b] for b in bw.LABELS[:f])} {tag}"] = r
                print(order, f, tag, {k: (f'{v:.1e}' if isinstance(v, float) else v) for k, v in r.items()
                                      if k not in ('not_generated_examples', 'with_structure_identity')}, flush=True)
                if 'with_structure_identity' in r:
                    print('      with E7:', {k: v for k, v in r['with_structure_identity'].items() if k != 'not_generated_examples'}, flush=True)
        write(HERE/'results'/f'classify_{order}.json', report)


if __name__ == '__main__':
    main()
