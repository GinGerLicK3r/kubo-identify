"""Phase 4a Task D: normal-frame contractions, rule-generated and reduced frame-free (B.4 lemma), checked against an explicit
normal frame, and expressed in invariants.

python normal_frame.py   (from this folder) -> results/normal_frame.json

Rule (the user's decision, 2026-10-28). Columns sum_{a'} X^{μa'} Re[Tr[N^μ_{a'} Y]] and sum_{a'} X^{μa'} Im[Tr[N^μ_{a'} Y]], with
  X^{μa'} in {K^{μa'}_ik = 1/2 Tr[N_{a'} d_i d_kP^μ], Ω̃^μ_{ha'} = Tr[N_{a'} i(P^μ d_hP^μ - d_hP^μ P^μ)]} (derivative count 2, 1);
  Y an open chain of one to three dipole operators, e^{x0 x1}_{j1} e^{x1 x2}_{j2} ..., consecutive bands distinct, with
  momentum derivatives on the links, bands from the group;
  μ a band of the group; total derivative count 3 or 4.
Band patterns are canonical: μ is ν, the other chain bands are named γ, μ, λ in order of first appearance. Every
derivative distribution over the links; representative letters: X's letters first, then the link letters, then the
derivative letters (a, i, j, k in that order). A column is identically zero when its values vanish on the data (≤ 1e-12
of the typical size); the reason is recorded from the band pattern.

Reduction (B.4 lemma, P = P^μ). With X_op = d_i d_kP (for K) or 2i(P d_hP - d_hP P) (for Ω̃), and Z = (Y + Y†)/2 (Re) or
(Y - Y†)/(2i) (Im), both Hermitian:
  column = 2 [ 1/2 Tr[X_off Z] - (g^μ)^{bc} 1/2 Tr[d_bP X_op] 1/2 Tr[d_cP Z] ],   X_off = P X_op (1 - P) + (1 - P) X_op P,
with 1/2 Tr[d_bP X_op] = Γ^μ_{b,ik} (K) or Ω^μ_{hb} (Ω̃). The polynomial part T1 = 1/2 Tr[X_off Z] and the vector
V_c = 1/2 Tr[d_cP Z] are then fitted (exact fractions) on invariant libraries of the group (single-state forms, two- and
three-state invariants, loops, products and unit-weight band sums). A column needs an inverse metric (flagged) when V_c
is not identically zero.
Check: an explicit real-orthonormal normal frame (geometry/normal_bundle.normal_frame) at every grid point of n = 3, 4, 5
development models (2D and 3D), compared with the frame-free value, every pattern, both parts, points where cond(g^μ) < 1e4.
"""
import itertools
from fractions import Fraction
import numpy as np
from common import models, HERE, write
import census_tools as ct
import census as cs
from qgeom.geometry import multistate_invariants as mi, dipole_loops as dl
from qgeom.geometry.normal_bundle import normal_frame, mixing_operators

GL = ct.GROUP_LABELS
LET = ('a', 'i', 'j', 'k')
GRID = {2: 6, 3: 4}


def patterns():
    """(chain bands, derivative counts per link, X type) with total count 3 or 4."""
    out = []
    for links in (1, 2, 3):
        for seq in itertools.product(GL, repeat=links+1):
            if any(seq[t] == seq[t+1] for t in range(links)):
                continue
            order = [b for b in dict.fromkeys(seq) if b != 'nu']
            if order != list(GL[1:1+len(order)]):
                continue
            for X, cx in (('K', 2), ('Ot', 1)):
                for total in (3, 4):
                    extra = total-cx-links
                    if extra < 0:
                        continue
                    for dist in itertools.product(range(extra+1), repeat=links):
                        if sum(dist) == extra:
                            out.append((seq, dist, X, total))
    return out


def build(seq, dist, X, total):
    """Operator expressions X_op, Y with representative letters; returns (Xop, Y, letters used, text)."""
    letters = list(LET[:total])
    if X == 'K':
        xi, xk = letters[:2]
        Xop = [(1, (('nu', (xi, xk)),))]
        xtext = f'K^{{⟨nu⟩a′}}_{{{xi}{xk}}}'
        rest = letters[2:]
    else:
        xh = letters[0]
        Xop = [(2j, (('nu', ()), ('nu', (xh,)))), (-2j, (('nu', (xh,)), ('nu', ())))]
        xtext = f'Ω̃^⟨nu⟩_{{{xh}a′}}'
        rest = letters[1:]
    links = len(seq)-1
    link_letters = rest[:links]
    der = rest[links:]
    ops, ytext, p = [], [], 0
    for t in range(links):
        dl_ = tuple(der[p:p+dist[t]])
        p += dist[t]
        op = mi.derivative(dl.e_op(seq[t], seq[t+1], link_letters[t]), dl_)
        ops.append(op)
        ytext.append(''.join(f'∂_{x}' for x in dl_)+f'e^{{{ct.lab(seq[t])}{ct.lab(seq[t+1])}}}_{link_letters[t]}')
    return Xop, dl.op_product(*ops), ' '.join(ytext), xtext


def dagger(op):
    return [(np.conj(c), tuple(reversed(f))) for c, f in op]


def herm_part(Y, part):
    if part == 're':
        return mi.add(mi.scale(Y, .5), mi.scale(dagger(Y), .5))
    return mi.add(mi.scale(Y, -.5j), mi.scale(dagger(Y), .5j))


def frame_free(seq, dist, X, total, part):
    """Contraction column (frame-free) and its pieces T1 (expr), U_b, V_c (exprs)."""
    Xop, Y, ytext, xtext = build(seq, dist, X, total)
    Z = herm_part(Y, part)
    P = [(1, (('nu', ()),))]
    T1 = mi.add(dl.op_product(P, Xop, Z), dl.op_product(Xop, P, Z), mi.scale(dl.op_product(P, Xop, P, Z), -2))
    T1 = mi.scale(T1, .5)
    dbP = [(1, (('nu', ('b',)),))]
    dcP = [(1, (('nu', ('c',)),))]
    U = mi.scale(dl.op_product(dbP, Xop), .5)
    V = mi.scale(dl.op_product(dcP, Z), .5)
    F = tuple(GL[:len(set(seq) | {'nu'})])
    name = f"Σ_a′ {xtext} {'Re' if part == 're' else 'Im'}[Tr[N^⟨nu⟩_a′ {ytext}]]"
    col = ct.Contraction([(-2., ct.expr_col(U, 're', F), ct.expr_col(V, 're', F), 'nu')], F,
                         poly=ct.expr_col(mi.scale(T1, 2.), 're', F), name=name)
    return col, T1, U, V, F, Xop, Y


def op_matrix(ctx, op, bands, axes, idx=slice(None)):
    out = 0
    for c, f in op:
        m = None
        for s, l in f:
            a = ctx['P'][bands[s]][tuple(sorted(axes[x] for x in l))][idx]
            m = a if m is None else m@a
        out = out+c*m
    return out


def explicit_check(data, rng):
    """Max relative difference between the explicit-frame sum and the frame-free column, per pattern and part."""
    res = {}
    pats = patterns()
    for (seq, dist, X, total) in pats:
        for part in ('re', 'im'):
            col, T1, U, V, F, Xop, Y = frame_free(seq, dist, X, total, part)
            if len(F) > data.n:
                continue
            blocks = data.blocks(F, LET[:total], rng, 12)
            ff = col.complex_values(blocks)
            num, den = 0., 0.
            for b in range(blocks.B):
                ctx = data.ctxs[blocks.model[b]]
                bands = {l: blocks.assign[b, t] for t, l in enumerate(F)}
                axes = {x: blocks.axes[b, t] for t, x in enumerate(LET[:total])}
                mu = bands['nu']
                pj = ctx['P'][mu]
                frame = normal_frame(ctx['vectors'], pj, band=mu)
                if frame.shape[-1] == 0:
                    ex = np.zeros(data.pts)
                else:
                    N = mixing_operators(ctx['vectors'], frame, band=mu)               # (pts, f, n, n)
                    Xm = op_matrix(ctx, Xop, bands, axes)
                    Ym = op_matrix(ctx, Y, bands, axes)
                    xa = 0.5*np.einsum('pfij,pji->pf', N, Xm).real
                    ty = np.einsum('pfij,pji->pf', N, Ym)
                    ex = np.sum(xa*(ty.real if part == 're' else ty.imag), axis=-1)
                ok = np.isfinite(ff[b])
                num += float(np.sum((ff[b][ok]-ex[ok])**2))
                den += float(np.sum(ex[ok]**2))
            res[(seq, dist, X, total, part)] = (np.sqrt(num), np.sqrt(den))
    return res


def inv_library(F, letters, n):
    """Invariant columns with band content within F and exactly the given letters (count = len(letters))."""
    m = len(letters)
    perms = list(itertools.permutations(letters))
    cols = []
    two = lambda e, nm, S=(), fixed=F: [ct.expr_col(e, p, fixed, S, f"{ct.sum_prefix(S, fixed)}{'Re' if p == 're' else 'Im'}[{nm}]")
                                         for p in ('re', 'im')]
    lab = ct.lab
    if m == 2:
        for p in perms:
            for x in F:
                cols += two(mi.single('Q2', x, p), f'Q^{lab(x)}_{{{p[0]}{p[1]}}}')
            for x, y in itertools.combinations(F, 2):
                cols += two(mi.two_state('Q2_ab', x, y, p), f'Q^{{{lab(x)}{lab(y)}}}_{{{p[0]}{p[1]}}}')
    if m == 3:
        for p in perms:
            for x in F:
                cols += two(mi.single('Q3', x, p), f'Q^{lab(x)}_{{{p[0]},{p[1]}{p[2]}}}')
                cols += two(mi.derivative(mi.single('Q2', x, p[1:]), p[:1]), f'∂_{p[0]}Q^{lab(x)}_{{{p[1]}{p[2]}}}')
                cols += two(mi.two_state('C_ab', x, 's1', p), f'C^{{{lab(x)}σ}}_{{{p[0]},{p[1]}{p[2]}}}', ('s1',))
                cols += two(mi.two_state('C_ab', 's1', x, p), f'C^{{σ{lab(x)}}}_{{{p[0]},{p[1]}{p[2]}}}', ('s1',))
            for x, y in itertools.combinations(F, 2):
                cols += two(mi.two_state('C_ab', x, y, p), f'C^{{{lab(x)}{lab(y)}}}_{{{p[0]},{p[1]}{p[2]}}}')
                cols += two(mi.derivative(mi.two_state('Q2_ab', x, y, p[1:]), p[:1]), f'∂_{p[0]}Q^{{{lab(x)}{lab(y)}}}_{{{p[1]}{p[2]}}}')
            for x, y in itertools.permutations(F, 2):
                cols += two(mi.three_state('triple', x, y, 's1', p), f'Tr[e^{{{lab(x)}{lab(y)}}}_{p[0]} e^{{{lab(y)}σ}}_{p[1]} e^{{σ{lab(x)}}}_{p[2]}]', ('s1',))
            for x, y, z in itertools.permutations(F, 3):
                if x == F[0]:
                    cols += two(mi.three_state('triple', x, y, z, p),
                                f'Tr[e^{{{lab(x)}{lab(y)}}}_{p[0]} e^{{{lab(y)}{lab(z)}}}_{p[1]} e^{{{lab(z)}{lab(x)}}}_{p[2]}]')
    if m == 4:
        mp = dict(zip(ct.FREE_LETTERS, letters))
        for size in range(1, len(F)+1):
            for sub in itertools.combinations(F, size):
                for c in cs.products(GL[:size])+cs.L0(GL[:size])+cs.L1(GL[:size])+cs.L2(GL[:size], n):
                    cols.append(c.relabel(dict(zip(GL[:size], sub))).rename_letters(mp))
    out = []
    for c in ct.unique(cols):
        out.append(ct.Col(c.terms, c.part, c.fixed, c.summed, c.name, c.kind))
    return out


_LIB = {}


def fit(data, F, letters, target_expr, rng, n):
    key = (F, tuple(letters))
    if key not in _LIB:
        lib = inv_library(F, letters, n)
        blocks = data.blocks(F, letters, rng, max(60, 3*len(lib)//data.pts+40))
        X = ct.evaluate(lib, blocks)
        sp = ct.Span(blocks.rows)
        acc, _ = sp.add(X)
        _LIB[key] = (lib, blocks, X, acc)
    lib, blocks, X, acc = _LIB[key]
    y = ct.expr_col(target_expr, 're', F).values(blocks)
    if np.linalg.norm(y) < 1e-12*max(1., np.abs(X).max()):
        return dict(identically_zero=True)
    Xb = X[:, acc]
    coef, *_ = np.linalg.lstsq(Xb, y, rcond=None)
    resid = float(np.linalg.norm(Xb@coef-y)/np.linalg.norm(y))
    fr = [Fraction(float(c)).limit_denominator(48) for c in coef]
    rres = float(np.linalg.norm(Xb@np.array([float(f) for f in fr])-y)/np.linalg.norm(y))
    return dict(residual=resid, rational_residual=rres, library=len(lib), basis=len(acc),
                terms={lib[acc[t]].display(): str(f) for t, f in enumerate(fr) if f != 0})


def sub_letters(expr, mapping):
    return mi.simplify([(c, tuple((s, tuple(mapping.get(x, x) for x in l)) for s, l in w)) for c, w in expr])


def main():
    rng = np.random.default_rng(20261136)
    out = dict(patterns=len(patterns()), check={}, columns={})
    # explicit-frame check, n = 3, 4, 5, 2D and 3D
    worst = {}
    for d in (2, 3):
        for n in (3, 4, 5):
            ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:2]
            data = ct.Data(ps, GRID[d])
            r = explicit_check(data, rng)
            for key, (num, den) in r.items():
                k = str(key)
                w = worst.setdefault(k, dict(num=0., den=0.))
                w['num'] = max(w['num'], num)
                w['den'] = max(w['den'], den)
            rel = max((num/den for num, den in r.values() if den > 1e-10), default=0.)
            zero_sizes = sorted(den for num, den in r.values())
            out['check'][f'{d}D n = {n}'] = dict(models=[p['case_id'] for p in ps], worst_relative=rel,
                                                 worst_absolute_on_vanishing=max((num for num, den in r.values() if den <= 1e-10), default=0.))
            print(f'{d}D n = {n}: explicit frame vs frame-free, worst relative {rel:.1e}', flush=True)
    # vanishing and reductions (3D n = 5, development)
    ps = [p for p in models(dimension=3, bands=5).values() if p['category'] != 'small_gap'][:2]
    data = ct.Data(ps, GRID[3])
    for (seq, dist, X, total) in patterns():
        for part in ('re', 'im'):
            col, T1, U, V, F, Xop, Y = frame_free(seq, dist, X, total, part)
            key = f"{col.display()} [count {total}]"
            letters = LET[:total]
            blocks = data.blocks(F, letters, rng, 40)
            val = col.complex_values(blocks)
            ok = np.isfinite(val)
            size = float(np.sqrt(np.mean(val[ok]**2)))
            vval = ct.expr_col(V, 're', F).values(blocks, dict(c=0))
            entry = dict(bands=list(seq), derivatives=list(dist), X=X, total_count=total, part=part,
                         rms=size, mu_is_chain_end=seq[0] == 'nu' or seq[-1] == 'nu', mu_in_chain='nu' in seq,
                         content=len(F))
            out['columns'][key] = entry
    sizes = [e['rms'] for e in out['columns'].values()]
    typical = float(np.median([s for s in sizes if s > 0]))
    for key, e in out['columns'].items():
        e['vanishes'] = e['rms'] <= 1e-12*typical
    print('columns', len(out['columns']), 'vanishing', sum(e['vanishes'] for e in out['columns'].values()), flush=True)
    # reductions of the surviving columns: T1 and V_c fitted on invariants
    for (seq, dist, X, total) in patterns():
        for part in ('re', 'im'):
            col, T1, U, V, F, Xop, Y = frame_free(seq, dist, X, total, part)
            key = f"{col.display()} [count {total}]"
            e = out['columns'][key]
            if e['vanishes']:
                continue
            letters = LET[:total]
            e['T1_fit'] = fit(data, F, letters, T1, rng, data.n)
            # V_c: rename c to the next free letter
            Vr = sub_letters(V, {'c': 'z'})
            fl = tuple(sorted(set(x for _, w in Vr for _, l in w for x in l)))
            e['V_fit'] = fit(data, F, fl, Vr, rng, data.n) if len(fl) in (2, 3, 4) else dict(note=f'letters {fl}')
            e['needs_inverse_metric'] = not e['V_fit'].get('identically_zero', False)
            print(key, 'T1', e['T1_fit'].get('rational_residual', e['T1_fit']), 'V', e['V_fit'].get('rational_residual', e['V_fit']),
                  flush=True)
    write(HERE/'results'/'normal_frame.json', out)


if __name__ == '__main__':
    main()
