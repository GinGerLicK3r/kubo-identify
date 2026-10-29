"""Phase 4a Task C: the 2 three-state fourth-order functions left unspanned in Phase 3a Task E (B.5), and the four-point
projector invariant.

python leftover.py   (from this folder) -> results/leftover.json

Part 1, the Phase 3a leftover. Data as in Phase 3a Task E: 3D n = 5 (PHU_F3, PHU_F4), grid N = 5, group (ν, γ, μ).
  S_old (the Phase 3a span): lower traces with at most 4 factors (single- and two-state groups, relabeled), products of
  second-order invariants covering the three bands, d(triple), and triples with one second derivative on a link,
  Tr[P^x d_h d_aP^y P^y d_iP^z P^z d_kP^x] (every link, orientation and placement).
  E: the Taylor coefficients of Tr[P^ν[k + x] P^γ[k + y] P^μ[k + z]] at fourth order (the traces Tr[d^I P^ν d^J P^γ d^K P^μ],
  |I| + |J| + |K| = 4, every distribution of the letters).
  The leftover is rank(S_old + E) - rank(S_old) (Phase 3a: 2). Candidate sets are then added in the census layer order:
    L1: the loop traces J6 (every link and orientation) and J3, J4 of the three pairs;
    lower5: lower traces with 5 factors (single- and two-state groups, band sums included);
    L2: unit-weight band sums over a fourth band of J7, sum_{σ∉{ν,γ,μ}} Tr[e e e e] (every cyclic order and placement);
  and each set is also tried alone on top of S_old. For the first set that closes the leftover, a minimal subset of its
  columns is found greedily (simplest first), and the leftover expansion coefficients are written as exact-fraction
  combinations of those columns modulo span(S_old).
Part 2, the four-point invariant Tr[P^ν[k + x] P^γ[k + y] P^μ[k + z] P^λ[k + w]] for distinct bands: orders 0-3 must vanish;
at fourth order every coefficient is fitted on J7 (every cyclic order and placement), products of second-order invariants,
J6, d(triple), J3, J4 of the bands, with exact fractions. Data 3D n = 5 and 3D n = 6 (development, normal gaps), grid N = 4.
"""
import itertools
from fractions import Fraction
import numpy as np
from common import models, HERE, write
import census_tools as ct
import census as cs
from qgeom.geometry import multistate_invariants as mi, band_words as bw

GL = ct.GROUP_LABELS
L = ct.FREE_LETTERS
PERMS = list(itertools.permutations(L))
F3 = GL[:3]
F4 = GL[:4]


def lower_traces(F, max_factors, min_factors=1):
    cols = []
    for size in range(1, len(F)):
        for sub in itertools.combinations(F, size):
            mapping = dict(zip(GL[:size], sub))
            cols += [c.relabel(mapping) for c in cs.group_traces(GL[:size], max_factors) if min_factors <= c.factors]
    return ct.unique(cols)


def expansion(F):
    """Tr[d^I P^F0 d^J P^F1 ...] with every distribution of the four letters over the factors (Re and Im)."""
    cols = []
    for slots in itertools.product(range(len(F)), repeat=4):
        word = tuple((F[s], tuple(l for l, t in zip(L, slots) if t == s)) for s in range(len(F)))
        if bw.vanishes(word):
            continue
        cols += [ct.trace_col(word, p, F) for p in ('re', 'im')]
    return ct.unique(cols)


def second_triples(F):
    cols = []
    for x, y, z in itertools.permutations(F):
        for s in PERMS:
            for link in range(3):
                letters = [s[:2], s[2:3], s[3:]] if link == 0 else [s[:1], s[1:3], s[3:]] if link == 1 else [s[:1], s[1:2], s[2:]]
                word = ((x, ()), (y, tuple(sorted(letters[0]))), (y, ()), (z, tuple(sorted(letters[1]))), (z, ()),
                        (x, tuple(sorted(letters[2]))))
                cols += [ct.trace_col(word, p, F) for p in ('re', 'im')]
    return ct.unique(cols)


def L1_three(F):
    cols = cs.L1(F)
    for x, y in itertools.combinations(F, 2):
        cols += [c.relabel(dict(nu=x, ga=y)) for c in cs.L1(GL[:2])]
    return ct.unique([ct.Col(c.terms, c.part, F, c.summed, c.name, c.kind) for c in cols])


def fit_exact(X, y, names, den=48):
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    fr = [Fraction(float(c)).limit_denominator(den) for c in coef]
    yr = X@np.array([float(f) for f in fr])
    return dict(residual=float(np.linalg.norm(X@coef-y)/np.linalg.norm(y)),
                rational_residual=float(np.linalg.norm(yr-y)/np.linalg.norm(y)),
                terms={names[t]: str(f) for t, f in enumerate(fr) if f != 0})


def part1(rng, log):
    ps = [p for p in models(('development_n5',), 3, 5).values()]
    data = ct.Data(ps, 5)
    blocks = data.blocks(F3, L, rng, 400)
    sets = dict(lower=lower_traces(F3, 4), products=cs.products(F3), d_triple=cs.L0(F3), second=second_triples(F3))
    sp = ct.Span(blocks.rows)
    ranks = {}
    for k in ('lower', 'products', 'd_triple', 'second'):
        sp.add_cols(sets[k], blocks)
        ranks[k] = sp.rank
    log(f'  S_old ranks {ranks}')
    Q_old = sp.Q.copy()
    E = expansion(F3)
    XE = ct.evaluate(E, blocks)
    XEn, keepE = ct.drop_zero(XE)
    E = [c for c, k in zip(E, keepE) if k]
    XE = XE[:, keepE]
    left0, sv0 = ct.rank_beyond(XEn, Q_old, tol=1e-7)
    # directions of E outside S_old
    R = XEn-Q_old@(Q_old.T@XEn)
    U, s, _ = np.linalg.svd(R, full_matrices=False)
    Wleft = U[:, :left0]
    log(f'  leftover of the expansion beyond S_old: {left0} (singular values {np.round(sv0[:4], 8)})')
    # greedy choice of expansion columns representing the leftover
    reps, Qr = [], Q_old.copy()
    for j in range(len(E)):
        r = XEn[:, j]-Qr@(Qr.T@XEn[:, j])
        if np.linalg.norm(r) > 1e-6:
            reps.append(j)
            Qr = np.concatenate([Qr, (r/np.linalg.norm(r))[:, None]], axis=1)
        if len(reps) == left0:
            break
    candidates = dict(L1=L1_three(F3), lower5=lower_traces(F3, 5, min_factors=5), L2=cs.L2(F3, data.n))
    res = dict(S_old_ranks=ranks, expansion_columns=len(E), leftover=left0, leftover_singular_values=sv0[:6],
               representatives=[E[j].display() for j in reps], alone={}, cumulative={})
    Xc = {}
    for name, cols in candidates.items():
        Xc[name] = ct.evaluate(cols, blocks)
        sp2 = ct.Span(blocks.rows)
        sp2.Q = Q_old.copy()
        sp2.add(Xc[name])
        res['alone'][name] = ct.rank_beyond(Wleft, sp2.Q[:, Q_old.shape[1]:], tol=1e-7)[0]
        log(f'  S_old + {name} alone: leftover {res["alone"][name]}')
    sp3 = ct.Span(blocks.rows)
    sp3.Q = Q_old.copy()
    first = None
    for name in candidates:
        sp3.add(Xc[name])
        left = ct.rank_beyond(Wleft, sp3.Q[:, Q_old.shape[1]:], tol=1e-7)[0]
        res['cumulative'][name] = left
        log(f'  S_old + ... + {name}: leftover {left}')
        if left == 0 and first is None:
            first = name
    # the first set that closes the leftover alone (or cumulatively): minimal subset, explicit combination
    closing = next((n for n in candidates if res['alone'][n] == 0), first)
    res['closing_set'] = closing
    if closing:
        cols, X = candidates[closing], Xc[closing]
        nX = np.linalg.norm(X, axis=0)
        Xn = X/np.where(nX > ct.ZERO_TOL*nX.max(), nX, np.inf)
        Xn = Xn-Q_old@(Q_old.T@Xn)
        chosen, Qc = [], np.zeros((blocks.rows, 0))
        order = sorted(range(len(cols)), key=lambda j: (len(cols[j].display()), j))
        for j in order:
            if np.linalg.norm(Xn[:, j]) < 1e-9:
                continue
            trial = np.concatenate([Qc, Xn[:, j:j+1]], axis=1)
            q, _ = np.linalg.qr(trial)
            before = ct.rank_beyond(Wleft, Qc, tol=1e-7)[0] if Qc.shape[1] else left0
            after = ct.rank_beyond(Wleft, q, tol=1e-7)[0]
            if after < before:
                chosen.append(j)
                Qc = q
            if after == 0:
                break
        res['minimal_columns'] = [cols[j].display() for j in chosen]
        # e_r = S_old part + sum_t alpha_rt k_t ; solve with S_old basis (orthonormal) and the chosen columns
        K = X[:, chosen]
        fits = {}
        for j in reps:
            y = XE[:, j]
            A = np.concatenate([Q_old, K], axis=1)
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            alpha = coef[Q_old.shape[1]:]
            fr = [Fraction(float(a)).limit_denominator(48) for a in alpha]
            resid = np.linalg.norm(A@coef-y)/np.linalg.norm(y)
            coef2 = coef.copy()
            coef2[Q_old.shape[1]:] = [float(f) for f in fr]
            # refit the S_old part with the rational alpha fixed
            y2 = y-K@coef2[Q_old.shape[1]:]
            c_old = Q_old.T@y2
            resid2 = np.linalg.norm(Q_old@c_old-y2)/np.linalg.norm(y)
            fits[E[j].display()] = dict(residual=float(resid), rational_residual=float(resid2),
                                        alpha={cols[chosen[t]].display(): str(fr[t]) for t in range(len(chosen)) if fr[t] != 0},
                                        alpha_float=[float(a) for a in alpha])
        res['explicit'] = fits
        log(f'  minimal closing columns: {res["minimal_columns"]}')
        for k, v in fits.items():
            log(f'  {k} ≡ {v["alpha"]} (mod span S_old), residual {v["rational_residual"]:.1e}')
    return res


def part2(rng, log):
    out = {}
    for d, n in ((3, 5), (3, 6)):
        ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
        data = ct.Data(ps, 4)
        blocks = data.blocks(F4, L, rng, 300)
        orders = {}
        ref = None
        for order in range(0, 5):
            cols = []
            for slots in itertools.product(range(4), repeat=order):
                word = tuple((F4[s], tuple(l for l, t in zip(L[:order], slots) if t == s)) for s in range(4))
                cols += [ct.trace_col(word, p, F4) for p in ('re', 'im')]
            cols = ct.unique(cols)
            blk = data.blocks(F4, L[:order], rng, 200) if order else data.blocks(F4, (), rng, 200)
            X = ct.evaluate(cols, blk) if order < 4 else ct.evaluate(cols, blocks)
            orders[order] = (cols, X)
        rms = {o: float(np.sqrt(np.mean(X**2))) for o, (_, X) in orders.items()}
        cols4, X4 = orders[4]
        lib = []
        for o in cs.cyclic_orders(F4):
            for s in PERMS:
                lib += cs.both(cs.J7(*o, s)[0], F4, cs.J7(*o, s)[1])
        lib += cs.products(F4)
        lib_sub = []
        for size in (1, 2, 3):
            for sub in itertools.combinations(F4, size):
                for c in cs.L0(GL[:size])+cs.L1(GL[:size])+cs.products(GL[:size]):
                    lib_sub.append(c.relabel(dict(zip(GL[:size], sub))))
        lib += [ct.Col(c.terms, c.part, F4, c.summed, c.name, c.kind) for c in ct.unique(lib_sub)]
        lib = ct.unique(lib)
        XL = ct.evaluate(lib, blocks)
        sp = ct.Span(blocks.rows)
        acc, _ = sp.add(XL)
        basis = acc
        Xb = XL[:, basis]
        names = [lib[j].display() for j in basis]
        fits, worst = {}, 0.
        nonzero = [j for j in range(len(cols4)) if np.linalg.norm(X4[:, j]) > 1e-10*np.linalg.norm(X4)]
        for j in nonzero:
            f = fit_exact(Xb, X4[:, j], names)
            worst = max(worst, f['rational_residual'])
            fits[cols4[j].display()] = f
        out[f'{d}D n = {n}'] = dict(rms_by_order=rms, relative_to_order4={o: rms[o]/rms[4] for o in rms},
                                    order4_columns=len(cols4), order4_nonzero=len(nonzero), library=len(lib), basis=len(basis),
                                    worst_rational_residual=worst, fits=fits)
        log(f'  four-point invariant {d}D n = {n}: rms by order {rms}; order-4 fits worst {worst:.1e}')
    return out


def main():
    rng = np.random.default_rng(20261135)
    log = lambda s: print(s, flush=True)
    out = dict(part1=part1(rng, log), part2=part2(rng, log))
    write(HERE/'results'/'leftover.json', out)


if __name__ == '__main__':
    main()
