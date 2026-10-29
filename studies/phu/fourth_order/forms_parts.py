"""Phase 4a Task B: the fourth-order Hermitian forms (J3, J4, J6, J7 traces): parts, band exchange, relations to lower orders,
algebraic identities, and the n = 2 limit of the two-state parts.

python forms_parts.py   (from this folder) -> results/forms_parts.json

Tensors (letters a, i, j, k fill the four index slots in every order; rows hold every letter-to-axis assignment, so a
"part" is counted as a tensor identity, one coefficient per column for all rows):
  J3   Tr[e^{γν}_{s0} ∂_{s1}∂_{s2} e^{νγ}_{s3}]          slots (i; a, b; j), symmetric in (s1, s2)
  J4   Tr[∂_{s0} e^{γν}_{s1} ∂_{s2} e^{νγ}_{s3}]          slots (a, i; b, j), Hermitian in (s0, s1) <-> (s2, s3)
  J6   Tr[e^{νγ}_{s0} e^{γμ}_{s1} ∂_{s2} e^{μν}_{s3}]     derivative on the third link; the other links by cyclic relabeling
  J7   Tr[e^{νγ}_{s0} e^{γμ}_{s1} e^{μλ}_{s2} e^{λν}_{s3}]
Parts: real and imaginary parts; parts of definite symmetry under slot permutations (listed per tensor); and the S_4
isotypic parts under relabeling the letters (irreducible representations [4], [3,1], [2,2], [2,1,1], [1^4]).
"Independent real functions" of a part = the rank of the span of the part over every letter placement.

Spans for the relations to lower orders (content within the group, every placement):
  der:   derivatives of lower-order invariants: d d Q^{xy}, d C^{xy} of the pairs, d d Q^x, d Q^x_{a,ij} of the bands,
         d(triple) of the ordered triples (one orientation, all placements; the other orientation is its conjugate);
  der4:  der plus the single-state fourth-order forms Q^x_{a,ijk} (Λ, Λ̃) of the bands;
  prod:  der4 plus products of two second-order invariants (real and imaginary parts of Q^x, Q^{xy}), all with content in
         the group;
  sums:  prod plus unit-weight band sums over bands outside the group of d C, d(triple) and of products sharing the summed band;
  other: sums plus the other fourth-order loop tensors of the group (all of J3, J4, J6, J7 with content in the group).
Data: development models, normal and Chern gaps (small-gap models are left out of rank tests, as in Phase 3), 2D N = 6,
3D N = 4, at most MAX_BLOCKS random (model, band assignment, letter assignment) blocks.
"""
import itertools
from fractions import Fraction
import numpy as np
from common import models, HERE, write
import census_tools as ct
from qgeom.geometry import dipole_loops as dl, multistate_invariants as mi

L = ct.FREE_LETTERS
PERMS = list(itertools.permutations(L))
GRID = {2: 6, 3: 4}
MAX_BLOCKS = 150
SV_TOL = 1e-8
CHAR = {'[4]': {(1, 1, 1, 1): 1, (2, 1, 1): 1, (2, 2): 1, (3, 1): 1, (4,): 1},
        '[3,1]': {(1, 1, 1, 1): 3, (2, 1, 1): 1, (2, 2): -1, (3, 1): 0, (4,): -1},
        '[2,2]': {(1, 1, 1, 1): 2, (2, 1, 1): 0, (2, 2): 2, (3, 1): -1, (4,): 0},
        '[2,1,1]': {(1, 1, 1, 1): 3, (2, 1, 1): -1, (2, 2): -1, (3, 1): 0, (4,): 1},
        '[1^4]': {(1, 1, 1, 1): 1, (2, 1, 1): -1, (2, 2): 1, (3, 1): 1, (4,): -1}}
DIM = {'[4]': 1, '[3,1]': 3, '[2,2]': 2, '[2,1,1]': 3, '[1^4]': 1}


def cycle_type(perm):
    seen, out = set(), []
    for s in range(len(perm)):
        if s in seen:
            continue
        c, t = 0, s
        while t not in seen:
            seen.add(t)
            t = perm[t]
            c += 1
        out.append(c)
    return tuple(sorted(out, reverse=True))


def slot_operator(terms):
    """24 x 24 matrix: column sigma of the part = sum coef * M[sigma o tau] (tau a permutation of the slots)."""
    Pi = np.zeros((24, 24))
    idx = {p: t for t, p in enumerate(PERMS)}
    for s, sigma in enumerate(PERMS):
        for coef, tau in terms:
            Pi[idx[tuple(sigma[tau[q]] for q in range(4))], s] += coef
    return Pi


def letter_operator(irrep):
    Pi = np.zeros((24, 24))
    idx = {p: t for t, p in enumerate(PERMS)}
    pos = {l: t for t, l in enumerate(L)}
    for g in itertools.permutations(range(4)):
        chi = CHAR[irrep][cycle_type(g)]
        if chi == 0:
            continue
        for s, sigma in enumerate(PERMS):
            Pi[idx[tuple(L[g[pos[x]]] for x in sigma)], s] += DIM[irrep]*chi/24
    return Pi


E = (0, 1, 2, 3)


def swap(p, q):
    t = list(E)
    t[p], t[q] = t[q], t[p]
    return tuple(t)


def compose(*ts):
    out = E
    for t in ts:
        out = tuple(out[t[q]] for q in range(4))
    return out


TOTAL = [(1/24, t) for t in itertools.permutations(range(4))]
PARTS = {
    'J3': {'all': [(1, E)],
           'sym in (i, j)': [(.5, E), (.5, swap(0, 3))], 'antisym in (i, j)': [(.5, E), (-.5, swap(0, 3))],
           'sym in (i, j), sym under (i, j) <-> (a, b)': [(.25, E), (.25, swap(0, 3)), (.25, (1, 0, 3, 2)), (.25, (1, 3, 0, 2))],
           'sym in (i, j), antisym under (i, j) <-> (a, b)': [(.25, E), (.25, swap(0, 3)), (-.25, (1, 0, 3, 2)), (-.25, (1, 3, 0, 2))],
           'totally symmetric': TOTAL},
    'J4': {'all': [(1, E)],
           'sym in (a, b)': [(.5, E), (.5, swap(0, 2))], 'antisym in (a, b)': [(.5, E), (-.5, swap(0, 2))],
           'sym in (i, j)': [(.5, E), (.5, swap(1, 3))], 'antisym in (i, j)': [(.5, E), (-.5, swap(1, 3))],
           'sym in (a, b) and in (i, j)': [(.25, E), (.25, swap(0, 2)), (.25, swap(1, 3)), (.25, compose(swap(0, 2), swap(1, 3)))],
           'antisym in (a, b) and in (i, j)': [(.25, E), (-.25, swap(0, 2)), (-.25, swap(1, 3)), (.25, compose(swap(0, 2), swap(1, 3)))],
           'totally symmetric': TOTAL},
    'J6': {'all': [(1, E)],
           'sym in the last two slots': [(.5, E), (.5, swap(2, 3))], 'antisym in the last two slots': [(.5, E), (-.5, swap(2, 3))],
           'totally symmetric': TOTAL},
    'J7': {'all': [(1, E)],
           'sym in the last two slots': [(.5, E), (.5, swap(2, 3))], 'antisym in the last two slots': [(.5, E), (-.5, swap(2, 3))],
           'totally symmetric': TOTAL},
}


def j3(x, y, s):
    return dl.loop2_dd(x, y, s[0], s[1], s[2], s[3])


def j4(x, y, s):
    return dl.loop2_d_d(x, y, s[0], s[1], s[2], s[3])


def j6(x, y, z, s):
    return dl.loop3_d(x, y, z, s[0], s[1], s[2], s[3])


def j7(x, y, z, w, s):
    return dl.loop4(x, y, z, w, s[0], s[1], s[2], s[3])


def placement_cols(fn, fixed, summed=()):
    """Real and imaginary columns of a tensor at every placement."""
    return ([ct.expr_col(fn(s), 're', fixed, summed) for s in PERMS], [ct.expr_col(fn(s), 'im', fixed, summed) for s in PERMS])


def tensor_cols(name, F):
    """{orientation label: (re cols, im cols)} for the target tensor in the group F."""
    if name == 'J3':
        return {'(ν, γ)': placement_cols(lambda s: j3(F[0], F[1], s), F), '(γ, ν)': placement_cols(lambda s: j3(F[1], F[0], s), F)}
    if name == 'J4':
        return {'(ν, γ)': placement_cols(lambda s: j4(F[0], F[1], s), F)}
    if name == 'J6':
        out = {}
        for o in itertools.permutations(F):
            out['('+', '.join(ct.GREEK[x] for x in o)+')'] = placement_cols(lambda s, o=o: j6(*o, s), F)
        return out
    if name == 'J7':
        out = {}
        for o in itertools.permutations(F[1:]):
            o = (F[0],)+o
            out['('+', '.join(ct.GREEK[x] for x in o)+')'] = placement_cols(lambda s, o=o: j7(*o, s), F)
        return out


def lower_cols(F, level):
    """Columns of the spans der / der4 / prod / sums (cumulative up to `level`), content within F."""
    cols = []
    levels = ['der', 'der4', 'prod', 'sums']
    upto = levels[:levels.index(level)+1]
    perms = PERMS
    if 'der' in upto:
        for x, y in itertools.combinations(F, 2):
            for s in perms:
                e = mi.derivative(mi.two_state('Q2_ab', x, y, (s[2], s[3])), (s[0], s[1]))
                cols += [ct.expr_col(e, p, F) for p in ('re', 'im')]
                e = mi.derivative(mi.two_state('C_ab', x, y, (s[1], s[2], s[3])), (s[0],))
                cols += [ct.expr_col(e, p, F) for p in ('re', 'im')]
        for x in F:
            for s in perms:
                e = mi.derivative(mi.single('Q2', x, (s[2], s[3])), (s[0], s[1]))
                cols += [ct.expr_col(e, p, F) for p in ('re', 'im')]
                e = mi.derivative(mi.single('Q3', x, (s[1], s[2], s[3])), (s[0],))
                cols += [ct.expr_col(e, p, F) for p in ('re', 'im')]
        for x, y, z in itertools.permutations(F, 3):
            if x != F[0] and len(F) == 3:
                continue
            for s in perms:
                e = mi.derivative(mi.three_state('triple', x, y, z, (s[1], s[2], s[3])), (s[0],))
                cols += [ct.expr_col(e, p, F) for p in ('re', 'im')]
    if 'der4' in upto:
        for x in F:
            for s in perms:
                cols += [ct.expr_col(mi.single('Q4', x, s), p, F) for p in ('re', 'im')]
    if 'prod' in upto:
        second = []
        for x in F:
            second.append(lambda a, b, x=x: mi.single('Q2', x, (a, b)))
        for x, y in itertools.combinations(F, 2):
            second.append(lambda a, b, x=x, y=y: mi.two_state('Q2_ab', x, y, (a, b)))
        for u, v in itertools.combinations_with_replacement(range(len(second)), 2):
            for s in perms:
                for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                    cols.append(ct.product_col(second[u](s[0], s[1]), p1, second[v](s[2], s[3]), p2, F))
    if 'sums' in upto and len(F) <= 3:
        s1 = 's1'
        for x in F:
            for s in perms:
                for e in (mi.derivative(mi.two_state('C_ab', x, s1, (s[1], s[2], s[3])), (s[0],)),
                          mi.derivative(mi.two_state('C_ab', s1, x, (s[1], s[2], s[3])), (s[0],))):
                    cols += [ct.expr_col(e, p, F, (s1,)) for p in ('re', 'im')]
        for x, y in itertools.permutations(F, 2):
            for s in perms:
                e = mi.derivative(mi.three_state('triple', x, y, s1, (s[1], s[2], s[3])), (s[0],))
                cols += [ct.expr_col(e, p, F, (s1,)) for p in ('re', 'im')]
                for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                    cols.append(ct.product_col(mi.two_state('Q2_ab', x, s1, (s[0], s[1])), p1,
                                               mi.two_state('Q2_ab', s1, y, (s[2], s[3])), p2, F, (s1,)))
                    cols.append(ct.product_col(mi.two_state('Q2_ab', x, s1, (s[0], s[1])), p1,
                                               mi.two_state('Q2_ab', y, s1, (s[2], s[3])), p2, F, (s1,)))
        if len(F) == 1:
            x = F[0]
            for s in perms:
                for p1, p2 in itertools.product(('re', 'im'), repeat=2):
                    cols.append(ct.product_col(mi.two_state('Q2_ab', x, s1, (s[0], s[1])), p1,
                                               mi.two_state('Q2_ab', x, s1, (s[2], s[3])), p2, F, (s1,)))
    return cols


def other_tensor_cols(target, F):
    cols = []
    for name in ('J3', 'J4', 'J6', 'J7'):
        size = dict(J3=2, J4=2, J6=3, J7=4)[name]
        for sub in itertools.combinations(F, size):
            if name == target and sub == tuple(F):
                continue
            for re_c, im_c in tensor_cols(name, sub).values():
                cols += re_c+im_c
    return cols


def span_of(cols, blocks):
    sp = ct.Span(blocks.rows)
    sp.add_cols(cols, blocks)
    return sp


PART_ZERO = 1e-11


def rank_of(X, ref):
    """Rank of the part columns X; columns below PART_ZERO x ref (the largest column norm of the whole tensor) vanish."""
    if X.shape[1] == 0:
        return 0
    n = np.linalg.norm(X, axis=0)
    X = X[:, n > PART_ZERO*ref]
    if X.shape[1] == 0:
        return 0
    s = np.linalg.svd(X/np.linalg.norm(X, axis=0), compute_uv=False)
    return int((s > SV_TOL*s[0]).sum())


def beyond(X, Q, ref):
    """Rank of the columns of X outside span(Q) (Q orthonormal)."""
    if X.shape[1] == 0:
        return 0
    n = np.linalg.norm(X, axis=0)
    keep = n > PART_ZERO*ref
    if not keep.any():
        return 0
    X = X[:, keep]/n[keep]
    R = X-Q@(Q.T@X)
    s = np.linalg.svd(R, compute_uv=False)
    return int((s > SV_TOL).sum())


def analyse_group(data, F, targets, rng):
    blocks = data.blocks(F, L, rng, MAX_BLOCKS)
    spans = {}
    for level in ('der', 'der4', 'prod', 'sums'):
        cols = ct.unique(lower_cols(F, level))
        spans[level] = span_of(cols, blocks)
    out = {}
    for target in targets:
        tc = tensor_cols(target, F)
        other = ct.unique(other_tensor_cols(target, F))
        sp_other = ct.Span(blocks.rows)
        sp_other.Q = spans['sums'].Q.copy()
        sp_other.add_cols(other, blocks)
        res = {}
        M = {o: (ct.evaluate(r, blocks), ct.evaluate(i, blocks)) for o, (r, i) in tc.items()}
        Mall_re = np.concatenate([m[0] for m in M.values()], axis=1)
        Mall_im = np.concatenate([m[1] for m in M.values()], axis=1)
        parts = dict(PARTS[target])
        for irrep in CHAR:
            parts[f'isotypic {irrep}'] = None
        for pname, op in parts.items():
            Pi = slot_operator(op) if op is not None else letter_operator(pname.split()[-1])
            row = {}
            for comp, Mc in (('Re', [m[0] for m in M.values()]), ('Im', [m[1] for m in M.values()])):
                X = np.concatenate([m@Pi for m in Mc], axis=1)
                ref = max(np.linalg.norm(m, axis=0).max() for m in Mc)
                r = dict(rank=rank_of(X, ref))
                for level in ('der', 'der4', 'prod', 'sums'):
                    r[f'beyond {level}'] = beyond(X, spans[level].Q, ref)
                r['beyond other loops'] = beyond(X, sp_other.Q, ref)
                row[comp] = r
            res[pname] = row
        # band exchange (two-state): J3 of (γ, ν) against the conjugate structure; J4 Hermitian check
        if target == 'J4':
            Mre, Mim = M['(ν, γ)']
            Pi = slot_operator([(1, (2, 3, 0, 1))])
            res['Hermitian check: Re symmetric, Im antisymmetric under (a, i) <-> (b, j)'] = dict(
                re=float(np.linalg.norm(Mre@Pi-Mre)/np.linalg.norm(Mre)), im=float(np.linalg.norm(Mim@Pi+Mim)/np.linalg.norm(Mim)))
        out[target] = dict(parts=res, orientations=list(M.keys()), span_ranks={k: v.rank for k, v in spans.items()},
                           span_gaps={k: v.gap() for k, v in spans.items()}, rank_with_other_loops=sp_other.rank,
                           blocks=blocks.B, rows=blocks.rows)
    return out


# --- algebraic identities ------------------------------------------------------------------------------


def algebraic(data, rng):
    """Pointwise nonlinear identities (complex), relative error, on all blocks of the group."""
    res = {}
    F2, F3, F4 = ('nu', 'ga'), ('nu', 'ga', 'mu'), ('nu', 'ga', 'mu', 'la')
    ex = lambda e, F, part: ct.expr_col(e, part, F)
    # letters b, c, d are extra letters, fixed to random axes in each repetition
    def blocks_for(F):
        b = data.blocks(F, L, rng, 200)
        return b
    nu, ga, mu, la = F4
    worst = {}
    for rep in range(3):
        extra = dict(b=int(rng.integers(data.d)), c=int(rng.integers(data.d)))
        B2 = blocks_for(F2)
        val = lambda e, B, F: ex(e, F, 're').values(B, extra)+1j*ex(e, F, 'im').values(B, extra)
        a, i, j, k, b, c = 'a', 'i', 'j', 'k', 'b', 'c'
        # N1: nabA_nabA(a, i; b, j) Q^{νγ}_{kc} = -C^{νγ}_{k,bj} (C^{νγ}_{c,ai})*
        lhs = (val(dl.loop2_d_d(nu, ga, a, i, b, j), B2, F2)
               + (val(dl.Q_single(nu, a, b), B2, F2)+val(dl.Q_single(ga, b, a), B2, F2))*val(dl.Q_pair(nu, ga, i, j), B2, F2))\
            * val(dl.Q_pair(nu, ga, k, c), B2, F2)
        rhs = -val(mi.two_state('C_ab', nu, ga, (k, b, j)), B2, F2)*np.conj(val(mi.two_state('C_ab', nu, ga, (c, a, i)), B2, F2))
        worst.setdefault('N1 ∇_aA^{γν}_i ∇_bA^{νγ}_j Q^{νγ}_{kc} = −C^{νγ}_{k,bj} (C^{νγ}_{c,ai})*', []).append(
            np.linalg.norm(lhs-rhs)/np.linalg.norm(rhs))
        # N2: A_nab2A(i; a, b; j) Q^{νγ}_{kc} = A_nab2A(k; a, b; j) Q^{νγ}_{ic}
        def poly_val(poly, B, F):
            col_r, col_i = ct.poly_col(poly, 're', F), ct.poly_col(poly, 'im', F)
            return col_r.values(B, extra)+1j*col_i.values(B, extra)
        lhs = poly_val(dl.A_nab2A(nu, ga, i, a, b, j), B2, F2)*val(dl.Q_pair(nu, ga, k, c), B2, F2)
        rhs = poly_val(dl.A_nab2A(nu, ga, k, a, b, j), B2, F2)*val(dl.Q_pair(nu, ga, i, c), B2, F2)
        worst.setdefault('N2 A^{γν}_i ∇_b∇_aA^{νγ}_j Q^{νγ}_{kc} = A^{γν}_k ∇_b∇_aA^{νγ}_j Q^{νγ}_{ic}', []).append(
            np.linalg.norm(lhs-rhs)/np.linalg.norm(rhs))
        # N3: J6 conj(triple) = -Q^{γν}_{a b} Q^{μγ}_{i c} (C^{νμ}_{k', y k})*  with the triple letters (b, c, k')
        B3 = blocks_for(F3)
        extra['d'] = int(rng.integers(data.d))
        dd = 'd'
        lhs = val(dl.loop3_d(nu, ga, mu, a, i, j, k), B3, F3)*np.conj(val(dl.loop3(nu, ga, mu, b, c, dd), B3, F3))
        rhs = -val(dl.Q_pair(ga, nu, a, b), B3, F3)*val(dl.Q_pair(mu, ga, i, c), B3, F3)\
            * np.conj(val(mi.two_state('C_ab', nu, mu, (dd, j, k)), B3, F3))
        worst.setdefault('N3 Tr[e^{νγ}_a e^{γμ}_i ∂_j e^{μν}_k] (Tr[e^{νγ}_b e^{γμ}_c e^{μν}_d])* = −Q^{γν}_{ab} Q^{μγ}_{ic} (C^{νμ}_{d,jk})*', []).append(
            np.linalg.norm(lhs-rhs)/np.linalg.norm(rhs))
        if data.n >= 4:
            B4 = blocks_for(F4)
            lhs = val(dl.loop4(nu, ga, mu, la, a, i, j, k), B4, F4)*np.conj(val(dl.loop3(nu, ga, mu, b, c, dd), B4, F4))
            rhs = val(dl.Q_pair(ga, nu, a, b), B4, F4)*val(dl.Q_pair(mu, ga, i, c), B4, F4)*val(dl.loop3(mu, la, nu, j, k, dd), B4, F4)
            worst.setdefault('N4 Tr[e^{νγ}_a e^{γμ}_i e^{μλ}_j e^{λν}_k] (Tr[e^{νγ}_b e^{γμ}_c e^{μν}_d])* = Q^{γν}_{ab} Q^{μγ}_{ic} Tr[e^{μλ}_j e^{λν}_k e^{νμ}_d]', []).append(
                np.linalg.norm(lhs-rhs)/np.linalg.norm(rhs))
    return {k: float(max(v)) for k, v in worst.items()}


# --- n = 2 limit ---------------------------------------------------------------------------------------


def n2_limit(rng):
    """J3 and J4 parts for n = 2 against single-state fourth-order forms of ν (exact fractions)."""
    from multiband_model import random_parameters
    out = {}
    sets = dict(models('two_band', 2, 2))
    r2 = np.random.default_rng(20261110)
    for r in range(2):
        p = random_parameters(r2, 2, 3, 1.25, 0.25)
        sets[f'3D_n2_seed{r}'] = dict(p, case_id=f'3D_n2_seed{r}')
    F = ('nu', 'ga')
    for d in (2, 3):
        ps = [p for p in sets.values() if p['dimension'] == d]
        data = ct.Data(ps, GRID[d])
        blocks = data.blocks(F, L, rng, MAX_BLOCKS)
        lib, names = [], []
        for s in PERMS:
            for nm, e in ((f'Q^ν_{{{s[0]},{s[1]}{s[2]}{s[3]}}}', mi.single('Q4', 'nu', s)),
                          (f'∂_{s[0]}Q^ν_{{{s[1]},{s[2]}{s[3]}}}', mi.derivative(mi.single('Q3', 'nu', s[1:]), (s[0],))),
                          (f'∂_{s[0]}∂_{s[1]}Q^ν_{{{s[2]}{s[3]}}}', mi.derivative(mi.single('Q2', 'nu', s[2:]), s[:2]))):
                for p in ('re', 'im'):
                    lib.append(ct.expr_col(e, p, F))
                    names.append(f"{'Re' if p == 're' else 'Im'}[{nm}]")
            for p1, p2 in (('re', 're'), ('im', 'im'), ('re', 'im')):
                lib.append(ct.product_col(mi.single('Q2', 'nu', s[:2]), p1, mi.single('Q2', 'nu', s[2:]), p2, F))
                names.append(f"{'Re' if p1 == 're' else 'Im'}[Q^ν_{{{s[0]}{s[1]}}}] {'Re' if p2 == 're' else 'Im'}[Q^ν_{{{s[2]}{s[3]}}}]")
        X = ct.evaluate(lib, blocks)
        sp = ct.Span(blocks.rows)
        acc, zero = sp.add(X)
        basis = [c for c in acc]
        Xb = X[:, basis]
        res = {}
        canon = ('i', 'a', 'j', 'k')   # J3 slots (i; a, b; j) -> letters i; a, j; k
        targets = {'Re[Tr[e^{γν}_i ∂_a∂_j e^{νγ}_k]]': ct.expr_col(j3('nu', 'ga', ('i', 'a', 'j', 'k')), 're', F),
                   'Im[Tr[e^{γν}_i ∂_a∂_j e^{νγ}_k]]': ct.expr_col(j3('nu', 'ga', ('i', 'a', 'j', 'k')), 'im', F),
                   'Re[Tr[∂_a e^{γν}_i ∂_j e^{νγ}_k]]': ct.expr_col(j4('nu', 'ga', ('a', 'i', 'j', 'k')), 're', F),
                   'Im[Tr[∂_a e^{γν}_i ∂_j e^{νγ}_k]]': ct.expr_col(j4('nu', 'ga', ('a', 'i', 'j', 'k')), 'im', F)}
        for tname, col in targets.items():
            y = col.values(blocks)
            coef, *_ = np.linalg.lstsq(Xb, y, rcond=None)
            resid = np.linalg.norm(Xb@coef-y)/np.linalg.norm(y)
            fr = [Fraction(float(c)).limit_denominator(64) for c in coef]
            yr = Xb@np.array([float(f) for f in fr])
            res[tname] = dict(residual=float(resid), rational_residual=float(np.linalg.norm(yr-y)/np.linalg.norm(y)),
                              terms={names[basis[t]]: str(f) for t, f in enumerate(fr) if f != 0})
        out[f'{d}D'] = dict(models=[p['case_id'] for p in ps], library=len(lib), basis=len(basis), fits=res)
    return out


def main():
    import sys
    rng = np.random.default_rng(20261133)
    out = dict(datasets={}, algebraic={})
    trial = 'trial' in sys.argv
    args = [int(a) for a in sys.argv[1:] if a.isdigit()]
    todo = list(zip(args[::2], args[1::2])) if args else ([(3, 4)] if trial else [(d, n) for d in (2, 3) for n in (4, 5, 6)])
    only_n2 = 'n2' in sys.argv
    for d, n in ([] if only_n2 else todo):
        if True:
            ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
            data = ct.Data(ps, GRID[d])
            key = f'{d}D n = {n}'
            res = {}
            res.update(analyse_group(data, ('nu', 'ga'), ('J3', 'J4'), rng))
            res.update(analyse_group(data, ('nu', 'ga', 'mu'), ('J6',), rng))
            res.update(analyse_group(data, ('nu', 'ga', 'mu', 'la'), ('J7',), rng))
            out['datasets'][key] = dict(models=[p['case_id'] for p in ps], results=res)
            out['algebraic'][key] = algebraic(data, rng)
            print(key, {t: {p: (v['Re']['rank'], v['Im']['rank']) for p, v in r['parts'].items() if not p.startswith('Herm')}
                        for t, r in res.items()}, flush=True)
            print(key, out['algebraic'][key], flush=True)
    if only_n2:
        out = dict(n2_limit=n2_limit(rng))
    tag = 'n2' if only_n2 else '_'.join(f'{d}D_n{n}' for d, n in todo)
    write(HERE/'results'/f'forms_parts_{tag}.json', out)


if __name__ == '__main__':
    main()
