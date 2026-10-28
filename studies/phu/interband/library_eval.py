"""Evaluate band-labelled library columns and labels on model grids (Phase 3b T3, G, H).

pair_block(params, cols, order, grid_n): for one model, the pair-level design array and label,
    X (pairs, axes, points, columns), Y (pairs, axes, points),
with pairs = every ordered (nu, gamma), axes = every assignment of momentum axes to the letters (i, j[, h]).
Targets: order q^0, Y^{nu gamma}_{ij} (real, antisymmetric in ij); order q^1, Im[Y^{nu gamma}_{ij,h}]
(the order-q^1 term is purely imaginary, symmetric in ij; label_checks.py).
band_sum(X, pairs, occ): sum over nu in occ and gamma not in occ.
dedup(X): drop identically zero columns and columns equal to an earlier one up to sign (on the given rows).
"""
import itertools
import numpy as np
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import band_library as bl
from common import build, grid
from labels import pair_coefficients, pairs as all_pairs


def axes_list(d, order):
    return list(itertools.product(range(d), repeat=2+order))


def target(Yn, axes, order):
    i, j = axes[:2]
    return Yn[..., i, j, 0].real if order == 0 else Yn[..., i, j, axes[2]].imag


def pair_block(p, cols, order, grid_n, k=None, ctx=None, with_label=True):
    d, n = p['dimension'], p['bands']
    if ctx is None:
        k = grid(grid_n[d], d).reshape(-1, d) if k is None else k
        ctx = model_band_jets(build(p), k, 3)
    prs, axs = all_pairs(n), axes_list(d, order)
    npts = ctx['energies'].shape[0]
    X = np.zeros((len(prs), len(axs), npts, len(cols)))
    Y = np.zeros((len(prs), len(axs), npts))
    for a, (nu, ga) in enumerate(prs):
        Yp = pair_coefficients(ctx, nu, ga, order)[order] if with_label else None
        for b, ax in enumerate(axs):
            for c, col in enumerate(cols):
                X[a, b, :, c] = bl.value(ctx, col, nu, ga, ax, order)
            if with_label:
                Y[a, b] = target(Yp, ax, order)
        mi_clear(ctx)
    return X, Y, prs


def mi_clear(ctx):
    from qgeom.geometry import multistate_invariants as mi
    mi.clear_cache(ctx)


def band_sum(X, prs, occ):
    idx = [a for a, (nu, ga) in enumerate(prs) if nu in occ and ga not in occ]
    return X[idx].sum(0)


def occupations(n, sizes=None):
    sizes = sizes or range(1, n)
    return [occ for s in sizes for occ in itertools.combinations(range(n), s)]


M5_SIZES = {3: (1, 2), 4: (1, 2), 5: (1, 2, 3), 2: (1,)}


def dedup(X, tol=1e-11):
    """Indices of kept columns: nonzero and not equal (up to sign) to an earlier kept column."""
    rms = np.sqrt(np.mean(X**2, axis=0))
    ref = rms.max()
    keep, normed = [], []
    for c in range(X.shape[1]):
        if rms[c] < 1e-12*ref:
            continue
        v = X[:, c]/rms[c]
        if any(min(np.abs(v-u).max(), np.abs(v+u).max()) < tol*max(1., np.abs(v).max()) for u in normed):
            continue
        keep.append(c)
        normed.append(v)
    return keep
