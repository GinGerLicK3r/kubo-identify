"""Shared fit machinery for Phase 3b Tasks G-J (study code).

rows(): design rows for pair-resolved labels (blocks = (model, ordered pair, letter assignment), drawn at random) or
band-summed labels (blocks = (model, occupation pattern, letter assignment)); the label comes from the exact series
(labels.pair_coefficients). value_fn(ctx, column, nu, gamma, axes, order) evaluates a column.
basis(): greedy independent subset in a given column order (a column is kept if it raises the rank of the kept
RMS-scaled columns by more than TOL relative), i.e. the pivot choice of a rank test with a stated preference.
fit(): least squares on the kept columns (RMS-scaled), one pruning pass (|scaled coefficient| < PRUNE x max),
refit; coefficients as fractions (limit_denominator(MAX_DENOMINATOR)) with their deviation; relative residual.
The learner is the same as Phase 2b (least squares with one pruning pass); sparse_solvers is not modified.
"""
from fractions import Fraction
import itertools
import numpy as np
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import multistate_invariants as mi
from common import build, grid
from labels import pair_coefficients
from library_eval import axes_list, target, occupations, M5_SIZES

TOL = 1e-10
PRUNE = 1e-8
MAX_DENOMINATOR = 4000


def model_ctx(p, grid_n, k=None):
    d = p['dimension']
    k = grid(grid_n[d], d).reshape(-1, d) if k is None else k
    return model_band_jets(build(p), k, 3)


def pair_rows(params, cols, value_fn, order, grid_n, blocks_per_model, rng, extra=None):
    """X (rows, columns), Y (rows), and block ids [(case, (nu, gamma), axes)]."""
    X, Y, ids = [], [], []
    for p in params:
        ctx = model_ctx(p, grid_n)
        n, d = p['bands'], p['dimension']
        blks = [(pr, ax) for pr in itertools.permutations(range(n), 2) for ax in axes_list(d, order)]
        if blocks_per_model and len(blks) > blocks_per_model:
            blks = [blks[i] for i in sorted(rng.choice(len(blks), blocks_per_model, replace=False))]
        labels = {}
        for pr, ax in blks:
            if pr not in labels:
                labels[pr] = pair_coefficients(ctx, pr[0], pr[1], order)[order]
            X.append(np.stack([value_fn(ctx, c, pr[0], pr[1], ax, order) for c in cols], -1))
            Y.append(target(labels[pr], ax, order))
            ids.append((p['case_id'], pr, ax))
        mi.clear_cache(ctx)
    return np.concatenate(X), np.concatenate(Y), ids


def summed_rows(params, cols, value_fn, order, grid_n, axes_per_model, rng, extra_fn=None, sizes=M5_SIZES):
    """Band-summed rows: sum over nu in occ, gamma not in occ, every M5 occupation pattern; extra_fn(ctx, occ, axes)
    returns extra (occupied-only) column values. Returns X, Y, ids [(case, occ, axes)]."""
    X, Y, ids = [], [], []
    for p in params:
        ctx = model_ctx(p, grid_n)
        n, d = p['bands'], p['dimension']
        axs = axes_list(d, order)
        if axes_per_model and len(axs) > axes_per_model:
            axs = [axs[i] for i in sorted(rng.choice(len(axs), axes_per_model, replace=False))]
        prs = list(itertools.permutations(range(n), 2))
        labels = {pr: pair_coefficients(ctx, pr[0], pr[1], order)[order] for pr in prs}
        for ax in axs:
            per_pair = {pr: np.stack([value_fn(ctx, c, pr[0], pr[1], ax, order) for c in cols], -1) for pr in prs}
            for occ in occupations(n, sizes[n]):
                sel = [pr for pr in prs if pr[0] in occ and pr[1] not in occ]
                x = sum(per_pair[pr] for pr in sel)
                if extra_fn is not None:
                    x = np.concatenate([x, extra_fn(ctx, occ, ax)], -1)
                X.append(x)
                Y.append(sum(target(labels[pr], ax, order) for pr in sel))
                ids.append((p['case_id'], occ, ax))
        mi.clear_cache(ctx)
    return np.concatenate(X), np.concatenate(Y), ids


def scale(X):
    s = np.sqrt(np.mean(X**2, 0))
    s[s == 0] = 1
    return s


def basis(X, order_idx, zero_tol=1e-12):
    """Greedy independent subset of the columns, visited in order_idx (incremental Gram-Schmidt, twice)."""
    s = scale(X)
    ref = s.max()
    Q = []
    kept = []
    for c in order_idx:
        if s[c] < zero_tol*ref or np.sqrt(np.mean(X[:, c]**2)) < zero_tol*ref:
            continue
        v = X[:, c]/s[c]
        norm0 = np.linalg.norm(v)
        for _ in range(2):
            for q in Q:
                v = v-q*(q@v)
        if np.linalg.norm(v) > TOL*norm0*1e2:
            Q.append(v/np.linalg.norm(v))
            kept.append(c)
    return kept


def fit(X, Y, names, prune=True):
    s = scale(X)
    Xs = X/s
    c, *_ = np.linalg.lstsq(Xs, Y, rcond=None)
    keep = np.arange(X.shape[1])
    if prune:
        keep = np.where(np.abs(c) >= PRUNE*np.abs(c).max())[0]
        c2, *_ = np.linalg.lstsq(Xs[:, keep], Y, rcond=None)
        c = np.zeros(X.shape[1])
        c[keep] = c2
    coef = c/s
    resid = float(np.linalg.norm(Y-X@coef)/np.linalg.norm(Y))
    terms = []
    for k in keep:
        f = Fraction(float(coef[k])).limit_denominator(MAX_DENOMINATOR)
        terms.append(dict(index=int(k), column=names[k], value=float(coef[k]), fraction=str(f),
                          deviation=abs(float(f)-float(coef[k]))/max(abs(float(coef[k])), 1e-300)))
    return dict(residual=resid, n_terms=len(keep), terms=terms, coefficients=coef)


def rational_residual(X, Y, result):
    """Residual with the coefficients replaced by their fractions."""
    coef = np.zeros(X.shape[1])
    for t in result['terms']:
        coef[t['index']] = float(Fraction(t['fraction']))
    return float(np.linalg.norm(Y-X@coef)/np.linalg.norm(Y))
