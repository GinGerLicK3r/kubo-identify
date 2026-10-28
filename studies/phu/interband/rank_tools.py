"""Rank tests with covariant columns (Phase 3b T2-T4; same method as the Phase 3a rank test).

A column is a real function of (band assignment, index-letter assignment) evaluated on the grid points of a
model context: column(ctx, bands, axes) -> real array over points. `bands` assigns distinct code bands to the
symbolic labels (e.g. (alpha, beta)); `axes` assigns momentum axes to the free index letters (e.g. a, i, j).
One coefficient per column for all rows: rows are every point x band assignment x letter assignment x model
(blocks drawn at random when there are more than max_blocks). Columns are RMS-scaled; the rank counts singular
values above TOL x the largest one.
"""
import itertools
from fractions import Fraction
import numpy as np
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import multistate_invariants as mi
from common import build, grid

TOL = 1e-10
ZERO_TOL = 1e-12          # a column whose RMS is below ZERO_TOL x the largest column RMS of the test is identically zero
MAX_DENOMINATOR = 2000


def contexts(params, grid_n, order=3):
    out = []
    for p in params:
        d = p['dimension']
        ctx = model_band_jets(build(p), grid(grid_n[d], d).reshape(-1, d), order)
        out.append(ctx)
    return out


def blocks(ctxs, slots, letters, rng=None, max_blocks=None):
    """[(ctx, bands, axes)] for every model, ordered band assignment and letter assignment."""
    out = [(c, b, a) for c in ctxs for b in itertools.permutations(range(c['bands']), slots)
           for a in itertools.product(range(c['dimension']), repeat=letters)]
    if max_blocks and len(out) > max_blocks:
        idx = rng.choice(len(out), max_blocks, replace=False)
        out = [out[i] for i in sorted(idx)]
    return out


def matrix(columns, blks):
    """Design matrix (rows, columns) from {name: callable}; one row block per (ctx, bands, axes)."""
    rows = []
    for ctx, bands, axes in blks:
        rows.append(np.stack([np.asarray(f(ctx, bands, axes), dtype=float).ravel() for f in columns.values()], -1))
    return np.concatenate(rows, 0)


def scaled(x):
    s = np.sqrt(np.mean(x**2, axis=0))
    s[s == 0] = 1
    return x/s, s


def drop_zero(x, ref=None):
    """Zero out columns that vanish identically (RMS below ZERO_TOL x ref, default the largest column RMS)."""
    rms = np.sqrt(np.mean(x**2, axis=0))
    ref = rms.max() if ref is None else ref
    x = x.copy()
    x[:, rms < ZERO_TOL*ref] = 0
    return x


def rank(x, tol=TOL, ref=None):
    if x.shape[1] == 0:
        return 0, []
    sv = np.linalg.svd(scaled(drop_zero(x, ref))[0], compute_uv=False)
    r = int(np.sum(sv > tol*sv[0])) if sv[0] > 0 else 0
    return r, sv


def gap(sv, r):
    """(last kept, first dropped) singular values relative to the largest."""
    if len(sv) == 0 or sv[0] == 0:
        return None
    kept = float(sv[r-1]/sv[0]) if r > 0 else None
    dropped = float(sv[r]/sv[0]) if r < len(sv) else None
    return [kept, dropped]


def new_functions(span, target, ref=None):
    """rank(span + target) - rank(span), with singular-value gaps; zero columns judged against ref
    (default: the largest column RMS of span and target together)."""
    both = np.concatenate([span, target], 1)
    ref = np.sqrt(np.mean(both**2, axis=0)).max() if ref is None else ref
    r0, s0 = rank(span, ref=ref)
    r1, s1 = rank(both, ref=ref)
    return r1-r0, dict(span_rank=r0, total_rank=r1, gap=gap(s1, r1))


def fit(span, target, names):
    """Least squares target ~ span; coefficients as fractions where they are close; relative residual."""
    xs, s = scaled(span)
    c, *_ = np.linalg.lstsq(xs, target, rcond=None)
    c = c/s
    resid = float(np.linalg.norm(target-span@c)/max(np.linalg.norm(target), 1e-300))
    terms = []
    for name, v in zip(names, c):
        if abs(v) < 1e-9:
            continue
        f = Fraction(float(v)).limit_denominator(MAX_DENOMINATOR)
        terms.append(dict(column=name, value=float(v), fraction=str(f), deviation=abs(float(f)-float(v))))
    return dict(residual=resid, terms=terms)


def real_part(expr):
    return lambda ctx: mi.evaluate(ctx, expr).real
