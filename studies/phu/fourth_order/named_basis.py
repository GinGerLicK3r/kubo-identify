"""Phase 4a Task H.7: a spanning set of named fourth-order columns for the order-q² label, by state content (span test only).

python named_basis.py D n   (from this folder) -> results/named_basis_{D}D_n{n}.json

For each group (two-, three-, four-state): the count-4 geometric traces of the frozen formula's terms (g_post.trace_columns),
taken beyond B (lower groups and products, as in the census, census.run_dataset). Candidates are the named census columns
in the preference order L0 (derivatives and products of the named invariants through third order), L1 (the fourth-order loop
traces J3, J4, J6, J7), L2 (unit-weight band sums). Steps:
  1. an independent subset of the candidates beyond B, in preference order (census Span, order respecting);
  2. least squares of every label trace column on B and that subset; the candidates with a nonzero coefficient form the
     first spanning set;
  3. pruning from the least preferred end: a column is dropped when the label traces stay spanned without it
     (residual <= 1e-10); the result is irreducible (no column can be removed), not necessarily of smallest size.
Reported: the label rank beyond B, the spanning set's size per layer, its residual, and the columns.
No coefficients of named forms are reported (Phase 4b fits them).
"""
import sys
import time
from collections import Counter
import numpy as np
from common import HERE, write
import census_tools as ct
import census as cs
import g_fit as gf
import g_post as gp

TOL = 1e-10
ZERO = 1e-10


def residual(T, A):
    if A.shape[1] == 0:
        return 1.
    coef, *_ = np.linalg.lstsq(A, T, rcond=None)
    return float(np.linalg.norm(A@coef-T)/np.linalg.norm(T))


def main():
    d, n = int(sys.argv[1]), int(sys.argv[2])
    rng = np.random.default_rng(20261150+10*d+n)
    log = lambda s: print(s, flush=True)
    t0 = time.time()
    terms = gf.frozen()
    res, data, kept, state = cs.run_dataset(d, n, rng, log)
    out = dict(models=res['models'], d=d, n=n)
    for f, content in ((2, 'two'), (3, 'three'), (4, 'four')):
        if f not in state:
            continue
        st = state[f]
        F = cs.GL[:f]
        QB, blocks = st['QB'], st['blocks']
        off = lambda X: X-QB@(QB.T@X)
        X = ct.evaluate(gp.trace_columns(terms, content), blocks)
        T = off(X)
        keep = np.linalg.norm(T, axis=0) > ZERO*np.linalg.norm(X, axis=0).max()     # beyond B, relative to the raw size
        T = T[:, keep]
        if T.shape[1] == 0:
            out[content] = dict(label_trace_columns=int(X.shape[1]), label_rank_beyond_B=0, note='spanned by B')
            log(f'{d}D n = {n} {content}: label traces spanned by B')
            continue
        sv = np.linalg.svd(T, compute_uv=False)
        r_T = int((sv > 1e-8*np.linalg.norm(X, axis=0).max()).sum())
        cand, layer = [], []
        for name, cols in (('L0', cs.L0(F)), ('L1', cs.L1(F)), ('L2', cs.L2(F, data.n))):
            cand += cols
            layer += [name]*len(cols)
        sp = ct.Span(blocks.rows)
        sp.Q = QB.copy()
        acc, _ = sp.add_cols(cand, blocks)
        N = off(ct.evaluate([cand[j] for j in acc], blocks))
        N /= np.linalg.norm(N, axis=0)
        coef, *_ = np.linalg.lstsq(N, T, rcond=None)
        r0 = float(np.linalg.norm(N@coef-T)/np.linalg.norm(T))
        sel = [t for t in range(len(acc)) if np.abs(coef[t]).max() > 1e-8*np.abs(coef).max()]
        first = len(sel)
        for t in reversed(list(sel)):
            trial = [s for s in sel if s != t]
            if residual(T, N[:, trial]) <= TOL:
                sel = trial
        final = residual(T, N[:, sel])
        names = [(layer[acc[t]], cand[acc[t]].display()) for t in sel]
        out[content] = dict(label_trace_columns=int(T.shape[1]), label_rank_beyond_B=r_T, candidates=len(cand),
                            independent_candidates=len(acc), residual_on_all_independent=r0, first_spanning_set=first,
                            irreducible_set=len(sel), residual=final, by_layer=dict(Counter(l for l, _ in names)),
                            columns=[dict(layer=l, column=nm) for l, nm in names])
        log(f'{d}D n = {n} {content}: label rank beyond B {r_T}, first spanning set {first}, irreducible {len(sel)} '
            f'{out[content]["by_layer"]}, residual {final:.1e}  [{time.time()-t0:.0f} s]')
    write(HERE/'results'/f'named_basis_{d}D_n{n}.json', out)


if __name__ == '__main__':
    main()
