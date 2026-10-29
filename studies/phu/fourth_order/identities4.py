"""Phase 4a Task E: fourth-order sum rules (unit weight and energy weight, with computational forms) and partition-type
identities.

python identities4.py [sums|partition]   (from this folder) -> results/identities4_sums.json, results/identities4_partition.json
python identities4.py sums D n          one data set -> results/identities4_sums_{D}D_n{n}.json

Sum rules (3D n = 5 and n = 6, 2D n = 6; development models, normal and Chern gaps; grids 2D N = 6, 3D N = 4):
  SR1  Σ_{β≠α} of the J3 traces Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j], Tr[e^{αβ}_i ∂_a∂_b e^{βα}_j] and of the J4 trace
       Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j], against single-state fourth-order forms of α (Q^α_{a,ijk}, ∂Q^α_{a,ij}, ∂∂Q^α_ij,
       products of Q^α), then with unit-weight double band sums of loops added;
  SR2  Σ_{λ∉{α,β}} J6 with λ in each position, against two-state forms of the pair (α, β) (census L0, L1, products, and the
       single-state forms of α and β);
  SR3  Σ_{μ∉{λ,α}} Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l] (μ = β included), its parts symmetric and antisymmetric in
       (k, l), against three-state forms (J6, ∂(triple), products, lower) — the antisymmetric part is J8;
  SR4  the same sums with the energy weight ε^σ − ε^ν (σ the summed band, ν = α), split as (ε^σ − ε^x) + (ε^x − ε^ν) with x
       the band next to σ on the loop: the second piece is a constant times the unit-weight sum; the first equals a
       computational form with one velocity insertion (∂H; not an invariant), checked as an identity, and the weighted sum
       is tested against energy differences of the group times invariants of the group (does it reduce?).
Partition-type identities (3D and 2D, n = 5 and n = 6): for every split of all bands into 𝒜 and ℬ, cross sums
Σ_{α∈𝒜} Σ_{β∈ℬ} X^{αβ} of two-state fourth-order traces and invariants X of the pair (their internal third-band sums kept
whole), with one coefficient per X for all splits, against within-group invariants: Σ_{α∈𝒜} single-state forms,
Σ_{α<α′∈𝒜} two-state named forms, Σ over ordered triples and quadruples of 𝒜 of three- and four-state named forms, and the
same within ℬ. The intersection of the two spans, written with exact fractions, is the set of partition-type identities.
"""
import itertools
import sys
from fractions import Fraction
import numpy as np
from common import models, HERE, write
import census_tools as ct
import census as cs
from qgeom.geometry import dipole_loops as dl, multistate_invariants as mi

GL = ct.GROUP_LABELS
L = ct.FREE_LETTERS
PERMS = list(itertools.permutations(L))
GRID = {2: 6, 3: 4}
S1, S2 = 's1', 's2'
lab = ct.lab


def both(expr, F, name, summed=(), weight=None):
    pre = ct.sum_prefix(summed, F)
    out = []
    for p in ('re', 'im'):
        c = ct.expr_col(expr, p, F, summed, f"{pre}{'Re' if p == 're' else 'Im'}[{name}]")
        c.weight = weight
        out.append(c)
    return out


def named_upto(F, n, exact=False):
    """Named columns (census products, L0, L1, L2) of every subset of F (relabeled), or of F only."""
    cols = []
    subs = [F] if exact else [s for size in range(1, len(F)+1) for s in itertools.combinations(F, size)]
    for sub in subs:
        size = len(sub)
        for c in cs.products(GL[:size])+cs.L0(GL[:size])+cs.L1(GL[:size])+cs.L2(GL[:size], n):
            c2 = c.relabel(dict(zip(GL[:size], sub)))
            cols.append(ct.Col(c2.terms, c2.part, c2.fixed, c2.summed, c2.name, c2.kind, weight=c2.weight))
    return ct.unique(cols)


def test(target, library, blocks, fit_first=True, mask=None):
    """Residual of the targets on the library, number of independent functions beyond it, and an exact-fraction fit of the
    first target column."""
    X = ct.evaluate(library, blocks)
    T = ct.evaluate(target, blocks)
    if mask is not None:
        X, T = X[mask], T[mask]
    sp = ct.Span(X.shape[0])
    acc, _ = sp.add(X)
    Tn, keep = ct.drop_zero(T)
    if Tn.shape[1] == 0:
        return dict(identically_zero=True)
    R = Tn-sp.Q@(sp.Q.T@Tn)
    s = np.linalg.svd(R, compute_uv=False)
    out = dict(library=len(library), library_rank=sp.rank, targets=Tn.shape[1], beyond=int((s > 1e-8).sum()),
               residual=float(np.linalg.norm(R)/np.linalg.norm(Tn)), gap=sp.gap())
    if fit_first and out['beyond'] == 0:
        j = int(np.argmax(keep))
        y = T[:, j]
        Xb = X[:, acc]
        coef, *_ = np.linalg.lstsq(Xb, y, rcond=None)
        fr = [Fraction(float(c)).limit_denominator(48) for c in coef]
        out['example'] = dict(target=target[j].display(),
                              rational_residual=float(np.linalg.norm(Xb@np.array([float(f) for f in fr])-y)/np.linalg.norm(y)),
                              terms={library[acc[t]].display(): str(f) for t, f in enumerate(fr) if f != 0})
    return out


def single_state(F):
    x = F[0]
    cols = []
    for s in PERMS:
        cols += both(mi.single('Q4', x, s), F, f'Q^{lab(x)}_{{{s[0]},{s[1]}{s[2]}{s[3]}}}')
        cols += both(mi.derivative(mi.single('Q3', x, s[1:]), s[:1]), F, f'∂_{s[0]}Q^{lab(x)}_{{{s[1]},{s[2]}{s[3]}}}')
        cols += both(mi.derivative(mi.single('Q2', x, s[2:]), s[:2]), F, f'∂_{s[0]}∂_{s[1]}Q^{lab(x)}_{{{s[2]}{s[3]}}}')
    return ct.unique(cols+cs.products(F))


def independent(cols, blocks):
    """The columns of an independent subset spanning cols on these blocks (order respected). Exact for weighted libraries:
    a relation that holds on every row still holds after every row is multiplied by its own energy weight."""
    sp = ct.Span(blocks.rows)
    acc, _ = sp.add(ct.evaluate(cols, blocks))
    return [cols[t] for t in acc]


class Results(dict):
    """Logs every entry as soon as it is computed."""
    def __init__(self, key, log):
        super().__init__()
        self.key, self.log = key, log

    def __setitem__(self, k, v):
        super().__setitem__(k, v)
        self.log(f'  {self.key} {k}: {v if isinstance(v, float) else {kk: v[kk] for kk in ("beyond", "residual") if kk in v}}')


def sums(rng, log, only=None):
    out = {}
    for d, n in ((3, 5), (3, 6), (2, 6)):
        if only and (d, n) != only:
            continue
        ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:3]
        data = ct.Data(ps, GRID[d])
        key = f'{d}D n = {n}'
        res = Results(key, log)
        # SR1
        F1 = ('nu',)
        b1 = data.blocks(F1, L, rng, 250)
        targets = []
        for s in PERMS:
            targets += both(dl.loop2_dd('nu', S1, *s), F1, cs.J3('nu', S1, s)[1], (S1,))
            targets += both(dl.loop2_dd(S1, 'nu', *s), F1, cs.J3(S1, 'nu', s)[1], (S1,))
            targets += both(dl.loop2_d_d('nu', S1, *s), F1, cs.J4('nu', S1, s)[1], (S1,))
        targets = ct.unique(targets)
        lib = single_state(F1)
        res['SR1 against single-state forms of α'] = test(targets, lib, b1)
        res['SR1 with single-state forms and the census L2 of a single band (two summed bands)'] = test(targets, lib+named_upto(F1, n), b1)
        # SR2
        F2 = ('nu', 'ga')
        b2 = data.blocks(F2, L, rng, 300)
        t2 = []
        for o in itertools.permutations(F2+(S1,)):
            for s in PERMS:
                t2 += both(dl.loop3_d(*o, *s), F2, cs.J6(*o, s)[1], (S1,))
        t2 = ct.unique(t2)
        lib2 = named_upto(F2, n)
        lib2_noL2 = [c for c in lib2 if not c.summed]
        res['SR2 against two-state forms of the pair (no band sums)'] = test(t2, lib2_noL2, b2)
        res['SR2 against two-state forms of the pair with band-summed loops'] = test(t2, lib2, b2)
        # SR3: sum over μ not in {λ, α} (β included); α = ν, β = γ, λ = μ
        F3 = ('nu', 'ga', 'mu')
        b3 = data.blocks(F3, L, rng, 400)
        sym, anti = [], []
        for s in PERMS:
            e = dl.loop4('nu', 'ga', 'mu', S1, *s)
            e2 = dl.loop4('nu', 'ga', 'mu', S1, s[0], s[1], s[3], s[2])
            for p in ('re', 'im'):
                sym.append(ct.Col([(.5, (('c', e),)), (.5, (('c', e2),))], p, ('mu', 'nu'), (S1,), f'sym {p} {"".join(s)}'))
                anti.append(ct.Col([(.5, (('c', e),)), (-.5, (('c', e2),))], p, ('mu', 'nu'), (S1,), f'antisym {p} {"".join(s)}'))
        lib3 = named_upto(F3, n)
        n_lib3 = len(lib3)
        lib3 = independent(lib3, b3)          # same span, far fewer columns for the tests below and the energy library
        log(f'  {key} three-state library: {n_lib3} columns, {len(lib3)} independent')
        j6only = [c for c in named_upto(F3, n, exact=True) if c.kind == 'named' and 'e^' in c.name and '∂_' in c.name and 'Σ' not in c.name]
        res['SR3 antisymmetric in (k, l) (J8) against J6, ∂(triple) and products of the three bands'] = test(ct.unique(anti), j6only+cs.products(F3), b3)
        res['SR3 antisymmetric in (k, l) against three-state forms'] = test(ct.unique(anti), lib3, b3)
        res['SR3 symmetric in (k, l) against three-state forms'] = test(ct.unique(sym), lib3, b3)
        # SR4: energy weights
        w_targets, comp_lhs, comp_rhs = [], [], []
        for s in PERMS:
            # Σ_μ (ε^μ − ε^ν) J7(ν, γ, λ, μ) with λ = mu: weight eps^s1 - eps^nu
            e = dl.loop4('nu', 'ga', 'mu', S1, *s)
            for p in ('re', 'im'):
                w_targets.append(ct.Col([(1, (('c', e),))], p, ('mu', 'nu'), (S1,), f'Σ_σ (ε^σ − ε^ν) {p} J7 {"".join(s)}',
                                        weight=[(1, S1), (-1, 'nu')]))
            # identity: Σ_{σ∉{λ,α}} (ε^σ − ε^λ) Tr[e^{αβ}_a e^{βλ}_i e^{λσ}_k e^{σα}_l]
            #           = −Tr[e^{αβ}_a e^{βλ}_i P^λ ∂_kH R ∂_lP^α P^α],  R = 1 − P^λ − P^α
            comp_lhs.append(ct.Col([(1, (('c', e),))], 're', ('mu', 'nu'), (S1,), weight=[(1, S1), (-1, 'mu')]))
            comp_lhs.append(ct.Col([(1, (('c', e),))], 'im', ('mu', 'nu'), (S1,), weight=[(1, S1), (-1, 'mu')]))
            R = [(1, (('I', ()),)), (-1, (('mu', ()),)), (-1, (('nu', ()),))]
            comp = mi.scale(dl.op_product(dl.e_op('nu', 'ga', s[0]), dl.e_op('ga', 'mu', s[1]), [(1, (('mu', ()),))],
                                          [(1, (('H', (s[2],)),))], R, [(1, (('nu', (s[3],)),))], [(1, (('nu', ()),))]), -1)
            comp_rhs.append(ct.expr_col(comp, 're', F3))
            comp_rhs.append(ct.expr_col(comp, 'im', F3))
        A = ct.evaluate(comp_lhs, b3)
        B = ct.evaluate(comp_rhs, b3)
        res['SR4 computational form: Σ_{σ∉{λ,α}} (ε^σ − ε^λ) Tr[e^{αβ}_a e^{βλ}_i e^{λσ}_k e^{σα}_l] = '
            '−Tr[e^{αβ}_a e^{βλ}_i P^λ ∂_kH (𝕀 − P^λ − P^α) ∂_lP^α P^α] (velocity insertion; not an invariant)'] = \
            float(np.linalg.norm(A-B)/np.linalg.norm(A))
        energy_lib = []
        for c in lib3+ct.unique(sym+anti):
            for x in ('ga', 'mu'):
                energy_lib.append(ct.Col(c.terms, c.part, c.fixed, c.summed, f'(ε^{lab(x)} − ε^⟨nu⟩) {c.name}', c.kind,
                                         weight=[(1, x), (-1, 'nu')]))
        res['SR4 Σ_σ (ε^σ − ε^ν) J7 against energy differences of the group times invariants of the group'] = \
            test(ct.unique(w_targets), energy_lib, b3, fit_first=False)
        res['SR4 the same with the velocity-inserted traces added'] = \
            test(ct.unique(w_targets), energy_lib+comp_rhs, b3, fit_first=False)
        res['three-state library columns (independent)'] = dict(columns=n_lib3, independent=len(lib3))
        out[key] = dict(res)
    return out


# --- partition-type identities ------------------------------------------------------------------------


def splits(n):
    out = []
    for r in range(1, n):
        for A in itertools.combinations(range(n), r):
            out.append((list(A), [b for b in range(n) if b not in A]))
    return out


class SplitBlocks:
    """Rows: (split, model, letter assignment, point)."""
    def __init__(self, data, letters, rng, n_comps):
        comps = list(itertools.product(range(data.d), repeat=len(letters)))
        sel = rng.choice(len(comps), min(n_comps, len(comps)), replace=False)
        self.comps = [comps[t] for t in sel]
        self.data, self.letters = data, letters
        self.splits = splits(data.n)


def pair_values(col, data, letters, comps, pairs, labels):
    """Complex values of a column for every listed band tuple: dict tuple -> (models, comps, pts)."""
    M, C, T = len(data.ctxs), len(comps), len(pairs)
    model = np.tile(np.repeat(np.arange(M), C), T)
    assign = np.repeat(np.array(pairs), M*C, axis=0)
    axes = np.tile(np.array(comps), (M*T, 1))
    blk = ct.Blocks(data, labels, letters, model, assign, axes)
    v = col.complex_values(blk).reshape(T, M, C, data.pts)
    return {tup: v[t] for t, tup in enumerate(pairs)}


def partition(rng, log):
    out = {}
    for d, n in ((3, 5), (2, 5), (3, 6)):
        ps = [p for p in models(dimension=d, bands=n).values() if p['category'] != 'small_gap'][:2]
        data = ct.Data(ps, 3 if d == 3 else 5)
        comps = SplitBlocks(data, L, rng, 12 if d == 3 else 16).comps
        sp_list = splits(n)
        F2 = ('nu', 'ga')
        cross = [c for c in cs.group_traces(F2)]+[c for c in cs.L0(F2)+cs.L1(F2)+cs.products(F2)]
        cross += [c for c in cs.L2(F2, n)]
        cross = ct.unique(cross)
        log(f'  {d}D n = {n}: {len(cross)} cross columns, {len(sp_list)} splits')
        pairs = list(itertools.permutations(range(n), 2))
        # cross sums
        Xc = []
        for c in cross:
            v = pair_values(c, data, L, comps, pairs, F2)
            rows = []
            for A, B in sp_list:
                z = sum(v[(a, b)] for a in A for b in B)
                rows.append(np.real(z) if c.part == 're' else np.imag(z))
            Xc.append(np.concatenate([r.reshape(-1) for r in rows]))
        Xc = np.stack(Xc, axis=1)
        # within-group columns: named forms of single bands, pairs, triples, quadruples, summed over the group (A or B)
        within_cols = []
        for size in (1, 2, 3, 4):
            if size > n:
                continue
            F = GL[:size]
            for c in cs.products(F)+cs.L0(F)+cs.L1(F)+(cs.L2(F, n) if size < 4 else []):
                within_cols.append((size, c))
        Xw = []
        names_w = []
        for side in ('A', 'B'):
            for size, c in within_cols:
                tuples = list(itertools.permutations(range(n), size))
                v = pair_values(c, data, L, comps, tuples, GL[:size])
                rows = []
                for A, B in sp_list:
                    G = A if side == 'A' else B
                    z = sum(v[t] for t in tuples if all(b in G for b in t)) if len(G) >= size else 0*v[tuples[0]]
                    rows.append(np.real(z) if c.part == 're' else np.imag(z))
                Xw.append(np.concatenate([r.reshape(-1) for r in rows]))
                names_w.append(f'Σ_{side} {c.display()}')
        Xw = np.stack(Xw, axis=1)
        spw = ct.Span(Xw.shape[0])
        accw, _ = spw.add(Xw)
        spc = ct.Span(Xc.shape[0])
        accc, zc = spc.add(Xc)
        Xb = Xc[:, accc]
        Xbn = Xb/np.linalg.norm(Xb, axis=0)
        R = Xbn-spw.Q@(spw.Q.T@Xbn)
        U, s, Vt = np.linalg.svd(R, full_matrices=False)
        k = int((s < 1e-8).sum())
        log(f'    cross rank {spc.rank}, within rank {spw.rank}, intersection {k} (smallest singular values {np.round(np.sort(s)[:k+2], 12)})')
        identities = []
        if k:
            N = Vt[-k:]                                   # combinations of the cross basis columns inside the within span
            # sparsify: reduced row echelon form with exact fractions, preferring named columns
            order = sorted(range(len(accc)), key=lambda t: (cross[accc[t]].kind != 'named', -t))
            Nr = N.copy()
            piv = []
            for r in range(k):
                j = next(t for t in order if t not in piv and abs(Nr[r, t]) > 1e-8*np.abs(Nr[r]).max())
                piv.append(j)
                Nr[r] /= Nr[r, j]
                for q in range(k):
                    if q != r:
                        Nr[q] -= Nr[q, j]*Nr[r]
            for r in range(k):
                coef = Nr[r]/np.linalg.norm(Xb, axis=0)      # back to unscaled columns
                coef = coef/coef[piv[r]]
                y = Xb@coef
                cw, *_ = np.linalg.lstsq(Xw[:, accw], y, rcond=None)
                frc = {cross[accc[t]].display(): str(Fraction(float(coef[t])).limit_denominator(24)) for t in range(len(accc))
                       if abs(coef[t]) > 1e-9}
                frw = {names_w[accw[t]]: str(Fraction(float(cw[t])).limit_denominator(24)) for t in range(len(accw)) if abs(cw[t]) > 1e-9}
                yr = Xb@np.array([float(Fraction(float(c)).limit_denominator(24)) if abs(c) > 1e-9 else 0. for c in coef])
                wr = Xw[:, accw]@np.array([float(Fraction(float(c)).limit_denominator(24)) if abs(c) > 1e-9 else 0. for c in cw])
                identities.append(dict(cross=frc, within=frw, rational_residual=float(np.linalg.norm(yr-wr)/np.linalg.norm(yr))))
        out[f'{d}D n = {n}'] = dict(cross_columns=len(cross), cross_rank=spc.rank, within_columns=int(Xw.shape[1]),
                                     within_rank=spw.rank, intersection=k, identities=identities, rows=int(Xc.shape[0]))
    return out


def main():
    rng = np.random.default_rng(20261138)
    log = lambda s: print(s, flush=True)
    what = sys.argv[1] if len(sys.argv) > 1 else 'sums'
    if what == 'sums' and len(sys.argv) == 4:      # one data set: sums D n -> results/identities4_sums_{D}D_n{n}.json
        d, n = int(sys.argv[2]), int(sys.argv[3])
        rng = np.random.default_rng(20261138+10*d+n)
        write(HERE/'results'/f'identities4_sums_{d}D_n{n}.json', sums(rng, log, (d, n)))
    elif what == 'sums':
        write(HERE/'results'/'identities4_sums.json', sums(rng, log))
    else:
        write(HERE/'results'/'identities4_partition.json', partition(rng, log))


if __name__ == '__main__':
    main()
