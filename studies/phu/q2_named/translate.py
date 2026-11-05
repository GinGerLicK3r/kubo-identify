"""Phase 4b Task C3: exact translation of the frozen order-q² formula into named invariants, block by block.

python translate.py d n [block-substring]   -> results/translate_<d>D_n<n>.json, log results/log_translate_<d>D_n<n>.txt

For each energy block (blocks.py) the geometric coefficient G_M (from the frozen traces, nothing fitted) is expressed in the
ordered named columns of named_columns.py by preference-ordered elimination:
  1. the columns, projected like G_M (stabilizer of the monomial in {e, (ij), (hk), (ij)(hk)} with signs; μ ↔ λ for
     w^μ w^λ), are added in the fixed order to an orthonormal span (census_tools.Span: a column is kept when its residual
     after projection on the kept ones exceeds 1e-9 of its norm; earlier columns are kept first);
  2. G_M must lie in the span (relative residual reported);
  3. least squares of G_M on the kept columns (unique), rational reconstruction with denominators <= 1000, accepted only if
     the rational coefficients reproduce G_M to <= 1e-11 (relative).
Rows: tensor-identity rows (model, ordered band assignment, letter assignment, grid point), ROWFAC x (number of columns).
Monomials containing ε^ν: their coefficient must vanish (common energy shift); checked, ratio ||Σ|| / Σ ||term||.
Models: development models of (d, n) with normal or Chern gaps (at most 3), grids 2D N = 8, 3D N = 4 (as the census).
"""
import math
import sys
import time
from fractions import Fraction
import numpy as np
from common4b import HERE, models, write, log
import census_tools as ct
import blocks as bk
import named_columns as nc

GRID = {2: 8, 3: 4}
ROWFAC = 3.5
ACCEPT = 1e-11
DEN = 1000
MIN_BLOCKS = 40          # at least this many (model, bands, letters) blocks, so every letter pattern is sampled


def combine(pairs):
    c0 = pairs[0][1]
    terms = [(c*cc, fs) for c, col in pairs for cc, fs in col.terms]
    return ct.Col(terms, c0.part, c0.fixed, c0.summed, c0.name, c0.kind)


def target_pairs(b):
    out = bk.target_col(b)
    if b['swap']:
        out = [(c/2, x) for c, x in out]+[(c/2, x.relabel(dict(mu='la', la='mu'))) for c, x in out]
    return out


def target_values(pairs, blk):
    return sum(c*col.values(blk) for c, col in pairs)


def cap_of(b):
    return 2-sum(1 for x in b['fixed'] if x in ('mu', 'la'))


DECOMPOSED = False          # Task F1: Γ, Γ̃ (and their derivatives) listed before ∂g, ∂Ω


def ordered_columns(b, n, decomposed=None):
    """The block's ordered named columns, projected like G_M, exact duplicates removed (deterministic: the order of C2)."""
    dec = DECOMPOSED if decomposed is None else decomposed
    raw, items = nc.columns(b['fixed'], b['letters'], n, cap_of(b), dec)
    cols, its = [], []
    seen = set()
    for c, it in zip(raw, items):
        s = combine(bk.symmetrize(c, b))
        k = (s.key(), s.part)
        if k in seen:
            continue
        seen.add(k)
        cols.append(s)
        its.append(it)
    return cols, its


def translate_block(b, data, rng, say):
    t0 = time.time()
    cols, its = ordered_columns(b, data.n)
    nb = max(MIN_BLOCKS, math.ceil(ROWFAC*len(cols)/data.pts))
    blk = data.blocks(b['fixed'], b['letters'], rng, nb)
    y = target_values(target_pairs(b), blk)
    ny = float(np.linalg.norm(y))
    sp = ct.Span(blk.rows)
    acc, zero = sp.add_cols(cols, blk)
    res = dict(block=b['name'], monomial=[list(map(str, f)) for f in b['monomial']], fixed=list(b['fixed']),
               letters=''.join(b['letters']), stabilizer=len(b['stab']), mu_la_symmetrized=b['swap'], cap=cap_of(b),
               columns=len(cols), columns_by_item={str(i): its.count(i) for i in sorted(set(its))}, zero=len(zero),
               kept=len(acc), kept_by_item={str(i): sum(1 for j in acc if its[j] == i) for i in sorted(set(its))},
               rows=blk.rows, gap=sp.gap(), target_norm=ny)
    if ny == 0:
        res.update(note='G_M vanishes identically on these rows', terms=[])
        return res
    span_res = float(np.linalg.norm(y-sp.Q@(sp.Q.T@y))/ny)
    XK = ct.evaluate([cols[j] for j in acc], blk)
    coef, *_ = np.linalg.lstsq(XK, y, rcond=None)
    fr = [Fraction(float(c)).limit_denominator(DEN) for c in coef]
    yr = XK@np.array([float(f) for f in fr])
    rres = float(np.linalg.norm(yr-y)/ny)
    terms = [dict(fraction=str(f), float=float(c), item=its[acc[t]], index=int(acc[t]), column=cols[acc[t]].display())
             for t, (f, c) in enumerate(zip(fr, coef)) if f != 0]
    small = [float(abs(c)) for f, c in zip(fr, coef) if f == 0]
    res.update(span_residual=span_res, float_residual=float(np.linalg.norm(XK@coef-y)/ny), rational_residual=rres,
               accepted=rres <= ACCEPT, largest_dropped_coefficient=max(small, default=0.),
               worst_rounding=max((abs(float(f)-float(c)) for f, c in zip(fr, coef)), default=0.),
               n_terms=len(terms), terms_by_item={str(i): sum(1 for t in terms if t['item'] == i) for i in range(1, 7)},
               terms=terms, kept_columns=[cols[j].display() for j in acc], seconds=time.time()-t0)
    say(f"  {b['name']} F={','.join(b['fixed'])} L={res['letters']}: {len(cols)} columns ({len(zero)} zero) -> kept {len(acc)}; "
        f"rows {blk.rows}; span residual {span_res:.1e}; {len(terms)} terms; rational residual {rres:.1e} "
        f"{'ACCEPTED' if rres <= ACCEPT else 'NOT ACCEPTED'}  [{time.time()-t0:.0f} s]")
    return res


def shift_check(b, data, rng):
    nb = max(1, math.ceil(2000/data.pts))
    blk = data.blocks(b['fixed'], b['letters'], rng, nb)
    pairs = target_pairs(b)
    vals = [c*col.values(blk) for c, col in pairs]
    tot = float(np.linalg.norm(sum(vals)))
    scale = float(sum(np.linalg.norm(v) for v in vals))
    return dict(block=b['name'], terms=len(pairs), ratio=tot/scale if scale else 0.)


def main():
    d, n = int(sys.argv[1]), int(sys.argv[2])
    only = sys.argv[3] if len(sys.argv) > 3 else None
    tag = f'{d}D_n{n}'+(f'_{only}' if only else '')
    fh = open(HERE/'results'/f'log_translate_{tag}.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261210+10*d+n)
    ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
    data = ct.Data(ps, GRID[d], order=4)
    say(f'{d}D n = {n}: models {[p["case_id"] for p in ps]}, grid {GRID[d]}, {data.pts} points')
    out = dict(d=d, n=n, models=[p['case_id'] for p in ps], grid=GRID[d], rowfac=ROWFAC, shift={}, blocks=[])
    for b in bk.blocks(shift=True):
        if (only and only not in b['name']) or len(b['fixed']) > n:
            continue
        r = shift_check(b, data, rng)
        out['shift'][b['name']] = r
        say(f"  shift check {b['name']}: ratio {r['ratio']:.1e}")
    write(HERE/'results'/f'translate_{tag}.json', out)
    for b in bk.blocks():
        if only and only not in b['name']:
            continue
        if len(b['fixed']) > n:                 # n = 2, 3: no band for the monomial's μ (or λ); the block is absent
            out['blocks'].append(dict(block=b['name'], fixed=list(b['fixed']), absent=f'needs {len(b["fixed"])} bands', terms=[]))
            say(f"  {b['name']}: absent for n = {n}")
            continue
        out['blocks'].append(translate_block(b, data, rng, say))
        write(HERE/'results'/f'translate_{tag}.json', out)
    acc = [r.get('accepted', r.get('note') is not None or 'absent' in r) for r in out['blocks']]
    say(f'done: {sum(acc)}/{len(acc)} blocks accepted')


if __name__ == '__main__':
    main()
