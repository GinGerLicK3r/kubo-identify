"""Phase 4a Task C: label-free fourth-order census by state content, named spans in layers L0-L2 (L3, L4 appended later).

python census.py [d n ...]   (from this folder) -> results/census_<d>D_n<n>.json

Traces. Tr[d^{I1}P^{b1} ... d^{Im}P^{bm}] with m <= 5 factors, the four index letters a, i, j, k each used once (total
derivative count 4), band labels: the group labels F (all of them present) and summed labels s1, s2 (rendered σ, τ) that
run over the bands outside F, each appearing at least twice (a label that appears once sums linearly and reduces by
sum_alpha P^alpha = 1). Duplicates under cyclic rotation and under renaming summed labels are removed; each trace is
paired with its reverse (its complex conjugate); real and imaginary parts are separate columns. Traces that vanish by
band selection are dropped by rule (band_words.vanishes) or found identically zero numerically.

Group F = (ν), (ν, γ), (ν, γ, μ), (ν, γ, μ, λ). Columns, in this order (an incremental rank test keeps earlier columns first):
  lower:     the kept columns of every smaller group of the same data set, relabeled onto each subset of F;
  products:  products of two second-order invariants (Re and Im of Q^x_ab, Q^{xy}_ab, x, y in F) whose band labels
             together are exactly F (lower-order products);
  traces:    the group's own traces (labels exactly F plus summed labels).
New independent real functions of the group = rank(lower + products + traces) - rank(lower + products).

Layers (named columns with band content exactly F; each layer contains the previous ones):
  L0: derivatives of the named invariants through third order: d d Q^x, d Q^x_{a,ij}, Q^x_{a,ijk} (the single-state
      fourth-order form, named: Λ, Λ̃), d d Q^{xy}, d C^{xy} (C = Ξ + 1/2 T, so Ξ, the torsion and T^{xy} are inside), d(triple);
      products of second-order invariants are already in the baseline;
  L1: L0 + the fourth-order loop traces J3, J4 (pairs), J6 (triples, every link and orientation), J7 (quadruples);
  L2: L1 + unit-weight band sums over bands outside F of loops, of d C, d d Q, d(triple), and of products sharing the summed band.
remaining after Lk = rank(B + Lk + traces) - rank(B + Lk), B = lower + products. "Named outside the trace span" =
rank(B + Lk + traces) - rank(B + traces).

Data: development models of one (dimension, n), normal and Chern gaps (small-gap models left out of rank tests), grids 2D
N = 8, 3D N = 4, random blocks (model, band assignment, letter assignment) until ROWS rows.
"""
import itertools
import sys
import time
import numpy as np
from common import models, HERE, write, read
import census_tools as ct
from qgeom.geometry import band_words as bw, dipole_loops as dl, multistate_invariants as mi

GL = ct.GROUP_LABELS
S1, S2 = 's1', 's2'
L = ct.FREE_LETTERS
PERMS = list(itertools.permutations(L))
GRID = {2: 8, 3: 4}
ROWS = {1: 12000, 2: 20000, 3: 30000, 4: 40000}


# --- columns ------------------------------------------------------------------------------------------


def group_traces(F, max_factors=5):
    f = len(F)
    labels = tuple(F)+(S1, S2)[:max(0, min(2, (max_factors-f)//2))]
    out = {}
    for w in bw.enumerate_words(4, max_factors, labels):
        labs = bw.labels_of(w)
        if not set(F) <= labs:
            continue
        extra = tuple(s for s in (S1, S2) if s in labs)
        if extra and extra != (S1, S2)[:len(extra)]:
            continue
        if any(sum(1 for b, _ in w if b == e) < 2 for e in extra):
            continue
        key = bw.label_canonical(w, F, extra) if extra else w
        out[key] = extra
    cols = []
    for w, extra in sorted(out.items(), key=lambda t: (len(t[1]), len(t[0]), t[0])):
        parts = ('re',) if bw.reverse(w) == w else ('re', 'im')
        cols += [ct.trace_col(w, p, F, extra) for p in parts]
    return cols


def second_order(F):
    """Second-order invariants (complex expressions) with their band labels."""
    out = [((x,), lambda a, b, x=x: mi.single('Q2', x, (a, b)), f'Q^{ct.lab(x)}') for x in F]
    out += [((x, y), lambda a, b, x=x, y=y: mi.two_state('Q2_ab', x, y, (a, b)), f'Q^{{{ct.lab(x)}{ct.lab(y)}}}')
            for x, y in itertools.combinations(F, 2)]
    return out


def PN(p):
    return 'Re' if p == 're' else 'Im'


def products(F):
    cols = []
    sec = second_order(F)
    for u, v in itertools.combinations_with_replacement(range(len(sec)), 2):
        (bu, eu, nu_), (bv, ev, nv) = sec[u], sec[v]
        if set(bu) | set(bv) != set(F):
            continue
        for s in PERMS:
            for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                cols.append(ct.product_col(eu(s[0], s[1]), p1, ev(s[2], s[3]), p2, F,
                                           name=f'{PN(p1)}[{nu_}_{{{s[0]}{s[1]}}}] {PN(p2)}[{nv}_{{{s[2]}{s[3]}}}]'))
    return ct.unique(cols)


def both(expr, F, name, summed=(), kind='named'):
    pre = ct.sum_prefix(summed, F)
    return [ct.expr_col(expr, p, F, summed, f'{pre}{PN(p)}[{name}]', kind) for p in ('re', 'im')]


def d2Q_pair(x, y, s):
    return mi.derivative(mi.two_state('Q2_ab', x, y, (s[2], s[3])), (s[0], s[1])), \
        f'∂_{s[0]}∂_{s[1]}Q^{{{ct.lab(x)}{ct.lab(y)}}}_{{{s[2]}{s[3]}}}'


def dC(x, y, s):
    return mi.derivative(mi.two_state('C_ab', x, y, (s[1], s[2], s[3])), (s[0],)), \
        f'∂_{s[0]}C^{{{ct.lab(x)}{ct.lab(y)}}}_{{{s[1]},{s[2]}{s[3]}}}'


def dtriple(x, y, z, s):
    return mi.derivative(mi.three_state('triple', x, y, z, (s[1], s[2], s[3])), (s[0],)), \
        f'∂_{s[0]}Tr[e^{{{ct.lab(x)}{ct.lab(y)}}}_{s[1]} e^{{{ct.lab(y)}{ct.lab(z)}}}_{s[2]} e^{{{ct.lab(z)}{ct.lab(x)}}}_{s[3]}]'


def J3(x, y, s):
    return dl.loop2_dd(x, y, *s), f'Tr[e^{{{ct.lab(y)}{ct.lab(x)}}}_{s[0]} ∂_{s[1]}∂_{s[2]} e^{{{ct.lab(x)}{ct.lab(y)}}}_{s[3]}]'


def J4(x, y, s):
    return dl.loop2_d_d(x, y, *s), f'Tr[∂_{s[0]} e^{{{ct.lab(y)}{ct.lab(x)}}}_{s[1]} ∂_{s[2]} e^{{{ct.lab(x)}{ct.lab(y)}}}_{s[3]}]'


def J6(x, y, z, s):
    return dl.loop3_d(x, y, z, *s), \
        f'Tr[e^{{{ct.lab(x)}{ct.lab(y)}}}_{s[0]} e^{{{ct.lab(y)}{ct.lab(z)}}}_{s[1]} ∂_{s[2]} e^{{{ct.lab(z)}{ct.lab(x)}}}_{s[3]}]'


def J7(x, y, z, w, s):
    return dl.loop4(x, y, z, w, *s), (f'Tr[e^{{{ct.lab(x)}{ct.lab(y)}}}_{s[0]} e^{{{ct.lab(y)}{ct.lab(z)}}}_{s[1]} '
                                      f'e^{{{ct.lab(z)}{ct.lab(w)}}}_{s[2]} e^{{{ct.lab(w)}{ct.lab(x)}}}_{s[3]}]')


def cyclic_orders(labels):
    """Distinct cyclic orders (first label fixed), consecutive labels distinct including the closing link."""
    first, rest = labels[0], labels[1:]
    out = []
    for p in set(itertools.permutations(rest)):
        o = (first,)+p
        if all(o[t] != o[(t+1) % len(o)] for t in range(len(o))):
            out.append(o)
    return sorted(out)


def L0(F):
    cols = []
    f = len(F)
    for s in PERMS:
        if f == 1:
            x = F[0]
            cols += both(mi.derivative(mi.single('Q2', x, (s[2], s[3])), (s[0], s[1])), F,
                         f'∂_{s[0]}∂_{s[1]}Q^{ct.lab(x)}_{{{s[2]}{s[3]}}}')
            cols += both(mi.derivative(mi.single('Q3', x, s[1:]), (s[0],)), F, f'∂_{s[0]}Q^{ct.lab(x)}_{{{s[1]},{s[2]}{s[3]}}}')
            cols += both(mi.single('Q4', x, s), F, f'Q^{ct.lab(x)}_{{{s[0]},{s[1]}{s[2]}{s[3]}}}')
        if f == 2:
            cols += both(*d2Q_pair(F[0], F[1], s)[:1], F, d2Q_pair(F[0], F[1], s)[1])
            cols += both(*dC(F[0], F[1], s)[:1], F, dC(F[0], F[1], s)[1])
        if f == 3:
            e, nm = dtriple(*F, s)
            cols += both(e, F, nm)
    return ct.unique(cols)


def L1(F):
    cols = []
    f = len(F)
    for s in PERMS:
        if f == 2:
            for x, y in ((F[0], F[1]), (F[1], F[0])):
                cols += both(*J3(x, y, s)[:1], F, J3(x, y, s)[1])
                cols += both(*J4(x, y, s)[:1], F, J4(x, y, s)[1])
        if f == 3:
            for o in itertools.permutations(F):
                cols += both(J6(*o, s)[0], F, J6(*o, s)[1])
        if f == 4:
            for o in cyclic_orders(F):
                cols += both(J7(*o, s)[0], F, J7(*o, s)[1])
    return ct.unique(cols)


def L2(F, n):
    """Unit-weight band sums over bands outside F (content after the sum exactly F)."""
    cols = []
    f = len(F)
    outside = n-f
    if outside < 1:
        return []
    for s in PERMS:
        if f == 1:
            x = F[0]
            for a, b in ((x, S1), (S1, x)):
                cols += both(J3(a, b, s)[0], F, J3(a, b, s)[1], (S1,))
                cols += both(J4(a, b, s)[0], F, J4(a, b, s)[1], (S1,))
                cols += both(dC(a, b, s)[0], F, dC(a, b, s)[1], (S1,))
            cols += both(d2Q_pair(x, S1, s)[0], F, d2Q_pair(x, S1, s)[1], (S1,))
            for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                for e1, n1, e2, n2 in ((mi.two_state('Q2_ab', x, S1, s[:2]), f'Q^{{{ct.lab(x)}{ct.lab(S1)}}}_{{{s[0]}{s[1]}}}',
                                        mi.two_state('Q2_ab', x, S1, s[2:]), f'Q^{{{ct.lab(x)}{ct.lab(S1)}}}_{{{s[2]}{s[3]}}}'),
                                       (mi.two_state('Q2_ab', x, S1, s[:2]), f'Q^{{{ct.lab(x)}{ct.lab(S1)}}}_{{{s[0]}{s[1]}}}',
                                        mi.single('Q2', S1, s[2:]), f'Q^{ct.lab(S1)}_{{{s[2]}{s[3]}}}')):
                    cols.append(ct.product_col(e1, p1, e2, p2, F, (S1,), f'{ct.sum_prefix((S1,), F)}{PN(p1)}[{n1}] {PN(p2)}[{n2}]'))
            if outside >= 2:
                for o in itertools.permutations((x, S1, S2)):
                    cols += both(J6(*o, s)[0], F, J6(*o, s)[1], (S1, S2))
                cols += both(dtriple(x, S1, S2, s)[0], F, dtriple(x, S1, S2, s)[1], (S1, S2))
                for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                    for e1, n1, e2, n2 in ((mi.two_state('Q2_ab', x, S1, s[:2]), f'Q^{{{ct.lab(x)}{ct.lab(S1)}}}_{{{s[0]}{s[1]}}}',
                                            mi.two_state('Q2_ab', S1, S2, s[2:]), f'Q^{{{ct.lab(S1)}{ct.lab(S2)}}}_{{{s[2]}{s[3]}}}'),
                                           (mi.two_state('Q2_ab', x, S1, s[:2]), f'Q^{{{ct.lab(x)}{ct.lab(S1)}}}_{{{s[0]}{s[1]}}}',
                                            mi.two_state('Q2_ab', x, S2, s[2:]), f'Q^{{{ct.lab(x)}{ct.lab(S2)}}}_{{{s[2]}{s[3]}}}')):
                        cols.append(ct.product_col(e1, p1, e2, p2, F, (S1, S2),
                                                   f'{ct.sum_prefix((S1, S2), F)}{PN(p1)}[{n1}] {PN(p2)}[{n2}]'))
        if f == 2:
            for o in itertools.permutations(F+(S1,)):
                cols += both(J6(*o, s)[0], F, J6(*o, s)[1], (S1,))
            cols += both(dtriple(F[0], F[1], S1, s)[0], F, dtriple(F[0], F[1], S1, s)[1], (S1,))
            for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                for e1, n1, e2, n2 in ((mi.two_state('Q2_ab', F[0], S1, s[:2]), f'Q^{{{ct.lab(F[0])}{ct.lab(S1)}}}_{{{s[0]}{s[1]}}}',
                                        mi.two_state('Q2_ab', S1, F[1], s[2:]), f'Q^{{{ct.lab(S1)}{ct.lab(F[1])}}}_{{{s[2]}{s[3]}}}'),):
                    cols.append(ct.product_col(e1, p1, e2, p2, F, (S1,), f'{ct.sum_prefix((S1,), F)}{PN(p1)}[{n1}] {PN(p2)}[{n2}]'))
            if outside >= 2:
                for o in cyclic_orders(F+(S1, S2)):
                    cols += both(J7(*o, s)[0], F, J7(*o, s)[1], (S1, S2))
        if f == 3:
            for o in cyclic_orders(F+(S1,)):
                cols += both(J7(*o, s)[0], F, J7(*o, s)[1], (S1,))
    return ct.unique(cols)


# --- the run ------------------------------------------------------------------------------------------


def run_group(data, F, kept_lower, rng, log):
    f = len(F)
    t0 = time.time()
    blocks = data.blocks(F, L, rng, -(-ROWS[f]//data.pts))
    lower = []
    for size in range(1, f):
        for sub in itertools.combinations(F, size):
            mapping = dict(zip(GL[:size], sub))
            lower += [c.relabel(mapping) for c in kept_lower.get(size, [])]
    lower = ct.unique(lower)
    prods = products(F)
    traces = group_traces(F)
    sp = ct.Span(blocks.rows)
    acc_l, z_l = sp.add_cols(lower, blocks)
    r_lower = sp.rank
    acc_p, z_p = sp.add_cols(prods, blocks)
    r_B = sp.rank
    QB = sp.Q.copy()
    acc_t, z_t = sp.add_cols(traces, blocks)
    r_BT = sp.rank
    W = sp.Q[:, r_B:]
    log(f'  group {f}: lower {len(lower)} -> {r_lower}, products {len(prods)} -> +{r_B-r_lower}, traces {len(traces)} '
        f'({len(z_t)} zero) -> +{r_BT-r_B}  [{time.time()-t0:.0f} s, rows {blocks.rows}]')
    layers = {}
    spL = ct.Span(blocks.rows)
    spL.Q = QB.copy()
    named = {}
    for name, cols in (('L0', L0(F)), ('L1', L1(F)), ('L2', L2(F, data.n))):
        acc, z = spL.add_cols(cols, blocks)
        U = spL.Q[:, r_B:]
        remain, sv = ct.rank_beyond(W, U)
        outside, _ = ct.rank_beyond(U, W)
        named[name] = [cols[j].display() for j in acc]
        layers[name] = dict(columns=len(cols), zero=len(z), rank_beyond_B=U.shape[1], remaining=remain,
                            named_outside_trace_span=outside, smallest_singular_values=sorted(sv)[:6])
        log(f'    {name}: {len(cols)} columns, rank beyond B {U.shape[1]}, remaining {remain}, outside trace span {outside}')
    kept = [prods[j] for j in acc_p]+[traces[j] for j in acc_t]
    res = dict(rows=blocks.rows, blocks=blocks.B, lower_columns=len(lower), rank_lower=r_lower, product_columns=len(prods),
               rank_products_beyond_lower=r_B-r_lower, trace_pairs=len({c.key() for c in traces}), trace_columns=len(traces),
               trace_zero=len(z_t), new_functions=r_BT-r_B, rank_total=r_BT, layers=layers, gap=sp.gap(), gap_layers=spL.gap(),
               kept_traces=[traces[j].display() for j in acc_t], kept_products=[prods[j].display() for j in acc_p],
               named_kept=named, seconds=time.time()-t0)
    if r_BT > blocks.rows/3:
        res['warning'] = 'rank above rows/3'
    return res, kept, dict(W=W, QB=QB, blocks=blocks, spL=spL, sp=sp)


def run_dataset(d, n, rng, log=print):
    ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
    data = ct.Data(ps, GRID[d])
    out = dict(models=[p['case_id'] for p in ps], d=d, n=n, grid=GRID[d], groups={})
    kept = {}
    state = {}
    for f in range(1, min(4, n)+1):
        F = GL[:f]
        res, k, st = run_group(data, F, kept, rng, log)
        kept[f] = k
        state[f] = st
        out['groups'][['single', 'two', 'three', 'four'][f-1]] = res
    return out, data, kept, state


def main():
    args = [int(a) for a in sys.argv[1:]]
    pairs = list(zip(args[::2], args[1::2])) or [(d, n) for d in (2, 3) for n in (4, 5, 6)]
    rng = np.random.default_rng(20261134)
    for d, n in pairs:
        print(f'{d}D n = {n}', flush=True)
        log = lambda s: print(s, flush=True)
        out, *_ = run_dataset(d, n, rng, log)
        write(HERE/'results'/f'census_{d}D_n{n}.json', out)


if __name__ == '__main__':
    main()
