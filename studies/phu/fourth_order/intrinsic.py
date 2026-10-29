"""Phase 4a Task F: intrinsic versus extrinsic at fourth order (the user's definition, conventions v12 Section 3).

python intrinsic.py [d n ...]   (from this folder) -> results/intrinsic_<d>D_n<n>.json

Intrinsic = obtainable by an explicit covariant construction from g^{αβ}, Ω^{αβ} of all pairs (hence g^α, Ω^α) and their
derivatives. Tested as linear spans with constant coefficients (one coefficient per column for every row: grid point,
band assignment, letter assignment, model), letters a, i, j, k, every placement:
  L1: ∂∂g^{xy}, ∂∂Ω^{xy} of the pairs of the group and ∂∂g^x, ∂∂Ω^x of its bands, and unit-weight band sums over bands
      outside the group of ∂∂g^{xσ}, ∂∂Ω^{xσ};
  L2: L1 + products of second-order intrinsic forms (g g, g Ω, Ω Ω of pairs and bands of the group) + inverse-metric
      contractions X_{..b..} (g^κ)^{-1 bc} Y_{..c..} with X, Y in {Γ^{xy}, Γ̃^{xy}, Γ^x, Γ̃^x} and κ a band of the group
      (the contracted slot is the first or the second index of each), restricted to band content exactly the group (flagged);
      Γ^κ (g^κ)^{-1} Γ^κ products contain the Christoffel symbols of the second kind, so the intrinsic curvature of g^κ is in L2;
  L3: L2 + single-state extrinsic forms of the bands (∂T^x, Λ^x, Λ̃^x, and Σ_a′ K K of each band through the frame-free
      lemma, flagged) + one derivative of the third-order two-state extrinsic candidates (∂T^{xy}, ∂Re[𝒯^{xy}], ∂Im[𝒯^{xy}]). (Products of a third-order form with a first-order intrinsic
      form do not exist: there is no first-order intrinsic form; so "times one-derivative intrinsic forms" is read as one
      derivative of the third-order candidates.)
Controls (must pass): the Gauss combination Σ_a′ (K_{ac}K_{bd} − K_{ad}K_{bc}) of a band is in L2 for every n;
Σ_a′ K_{ai}K_{jk} as a whole is not in L2 for n >= 3.
Targets: the parts of J3, J4 (pairs), J6 (triples), J7 (quadruples) of Task B; the band-summed loops of the census L2.
Rows: points where every g^x of the group has condition number < 1e4. Two-band (2D n = 2) uses PHU_T1-T4.
"""
import itertools
import sys
import numpy as np
from common import models, HERE, write
import census_tools as ct
import census as cs
import forms_parts as fp
from qgeom.geometry import multistate_invariants as mi

GL = ct.GROUP_LABELS
L = ct.FREE_LETTERS
PERMS = list(itertools.permutations(L))
GRID = {2: 6, 3: 4}
lab = ct.lab


def two(expr, F, name, summed=()):
    return [ct.expr_col(expr, p, F, summed, f"{ct.sum_prefix(summed, F)}{'Re' if p == 're' else 'Im'}[{name}]") for p in ('re', 'im')]


def real(expr, F, name, summed=()):
    return [ct.expr_col(expr, 're', F, summed, f'{ct.sum_prefix(summed, F)}{name}')]


def g_of(x, y, a, b):
    return mi.single('g', x, (a, b)) if y is None else mi.two_state('g_ab', x, y, (a, b))


def om_of(x, y, a, b):
    return mi.single('Omega', x, (a, b)) if y is None else mi.two_state('Omega_ab', x, y, (a, b))


def objects(F):
    """(bands, label, kind) of the second-order intrinsic forms of the group."""
    out = [((x,), None) for x in F]+[((x, y), y) for x, y in itertools.combinations(F, 2)]
    return out


def L1(F, n):
    cols = []
    for s in PERMS:
        for bands, _ in objects(F):
            x, y = bands[0], (bands[1] if len(bands) > 1 else None)
            nm = f"{lab(x)}{lab(y) if y else ''}"
            cols += real(mi.derivative(g_of(x, y, s[2], s[3]), s[:2]), F, f'∂_{s[0]}∂_{s[1]}g^{{{nm}}}_{{{s[2]}{s[3]}}}')
            cols += real(mi.derivative(om_of(x, y, s[2], s[3]), s[:2]), F, f'∂_{s[0]}∂_{s[1]}Ω^{{{nm}}}_{{{s[2]}{s[3]}}}')
        if n > len(F):
            for x in F:
                cols += real(mi.derivative(mi.two_state('g_ab', x, 's1', s[2:]), s[:2]), F, f'∂_{s[0]}∂_{s[1]}g^{{{lab(x)}σ}}_{{{s[2]}{s[3]}}}', ('s1',))
                cols += real(mi.derivative(mi.two_state('Omega_ab', x, 's1', s[2:]), s[:2]), F, f'∂_{s[0]}∂_{s[1]}Ω^{{{lab(x)}σ}}_{{{s[2]}{s[3]}}}', ('s1',))
    return ct.unique(cols)


def intrinsic_products(F):
    cols = []
    obs = objects(F)
    for u, v in itertools.combinations_with_replacement(range(len(obs)), 2):
        for s in PERMS:
            for f1, n1 in ((g_of, 'g'), (om_of, 'Ω')):
                for f2, n2 in ((g_of, 'g'), (om_of, 'Ω')):
                    (b1, _), (b2, _) = obs[u], obs[v]
                    e1 = f1(b1[0], b1[1] if len(b1) > 1 else None, s[0], s[1])
                    e2 = f2(b2[0], b2[1] if len(b2) > 1 else None, s[2], s[3])
                    cols.append(ct.product_col(e1, 're', e2, 're', F, name=f'{n1}{n2}'))
    return ct.unique(cols)


def christoffel(kind, bands, x, i, j):
    """Γ_{x,ij} or Γ̃_{x,ij} of a pair or a band, as an expression."""
    if len(bands) == 2:
        return mi.two_state('Gamma_ab' if kind == 'G' else 'Gamma_tilde_ab', bands[0], bands[1], (x, i, j))
    return mi.single('Gamma' if kind == 'G' else 'Gamma_tilde', bands[0], (x, i, j))


def contractions(F):
    """X_{p b} (g^κ)^{-1 bc} Y_{c q}, content exactly F; X, Y in {Γ, Γ̃} of pairs and bands; slot of b, c: first or second."""
    obs = [((x,),) for x in F]+[((x, y),) for x, y in itertools.combinations(F, 2)]
    items = [(k, b[0]) for b in obs for k in ('G', 'T')]
    cols = []
    for (u, v) in itertools.combinations_with_replacement(range(len(items)), 2):
        (k1, b1), (k2, b2) = items[u], items[v]
        for kappa in F:
            if set(b1) | set(b2) | {kappa} != set(F):
                continue
            for slot1 in (0, 1):
                for slot2 in (0, 1):
                    for s in PERMS:
                        def idx(slot, dummy, l1, l2):
                            return (dummy, l1, l2) if slot == 0 else (l1, dummy, l2)
                        X = christoffel(k1, b1, *idx(slot1, 'b', s[0], s[1]))
                        Y = christoffel(k2, b2, *idx(slot2, 'c', s[2], s[3]))
                        name = f'{k1}{"".join(b1)}[{slot1}] (g^{kappa})^-1 {k2}{"".join(b2)}[{slot2}] {"".join(s)}'
                        cols.append(ct.Contraction([(1., ct.expr_col(X, 're', F), ct.expr_col(Y, 're', F), kappa)], F, name=name))
    return cols


def KK(x, a, c, b, d, F):
    """Σ_a′ K^{x a′}_{ac} K^{x a′}_{bd} frame-free: 1/2 Tr[(∂_a∂_cP)_off ∂_b∂_dP] − g^{ef} Γ_{e,ac} Γ_{f,bd} (flagged)."""
    P = [(1, ((x, ()),))]
    Xo = [(1, ((x, (a, c)),))]
    Z = [(1, ((x, (b, d)),))]
    from qgeom.geometry import dipole_loops as dl
    T1 = mi.scale(mi.add(dl.op_product(P, Xo, Z), dl.op_product(Xo, P, Z), mi.scale(dl.op_product(P, Xo, P, Z), -2)), .5)
    U = mi.single('Gamma', x, ('b', a, c))
    V = mi.single('Gamma', x, ('c', b, d))
    return ct.Contraction([(-1., ct.expr_col(U, 're', F), ct.expr_col(V, 're', F), x)], F, poly=ct.expr_col(T1, 're', F),
                          name=f'Σ_a′ K^{{{lab(x)}a′}}_{{{a}{c}}} K^{{{lab(x)}a′}}_{{{b}{d}}}')


def L3(F):
    cols = []
    for s in PERMS:
        for x in F:
            cols += real(mi.derivative(mi.single('T', x, s[1:]), s[:1]), F, f'∂_{s[0]}T^{lab(x)}_{{{s[1]}{s[2]}{s[3]}}}')
            cols += real(mi.single('Lambda', x, s), F, f'Λ^{lab(x)}_{{{s[0]},{s[1]}{s[2]}{s[3]}}}')
            cols += real(mi.single('Lambda_tilde', x, s), F, f'Λ̃^{lab(x)}_{{{s[0]},{s[1]}{s[2]}{s[3]}}}')
            cols.append(KK(x, s[0], s[1], s[2], s[3], F))
        for x, y in itertools.combinations(F, 2):
            cols += real(mi.derivative(mi.two_state('T_ab', x, y, s[1:]), s[:1]), F, f'∂_{s[0]}T^{{{lab(x)}{lab(y)}}}_{{{s[1]}{s[2]}{s[3]}}}')
            tor = mi.derivative(mi.two_state('Torsion_ab', x, y, s[1:]), s[:1])
            cols += two(tor, F, f'∂_{s[0]}𝒯^{{{lab(x)}{lab(y)}}}_{{{s[1]},{s[2]}{s[3]}}}')
    return [c for c in cols if not isinstance(c, ct.Col)] + ct.unique([c for c in cols if isinstance(c, ct.Col)])


def targets(F, n):
    out = {}
    f = len(F)
    if f == 2:
        tc = fp.tensor_cols('J3', F)
        out['J3'] = [c for r, i in tc.values() for c in r+i]
        tc = fp.tensor_cols('J4', F)
        out['J4'] = [c for r, i in tc.values() for c in r+i]
    if f == 3:
        tc = fp.tensor_cols('J6', F)
        out['J6'] = [c for r, i in tc.values() for c in r+i]
        if n > 3:
            out['Σ_σ J7 over a fourth band (census L2)'] = cs.L2(F, n)
    if f == 4:
        tc = fp.tensor_cols('J7', F)
        out['J7'] = [c for r, i in tc.values() for c in r+i]
    if f == 2 and n > 2:
        out['Σ_σ J6 over a third band (census L2)'] = [c for c in cs.L2(F, n)]
    return {k: v for k, v in out.items() if v}


def controls(F):
    x = F[0]
    gauss, kk = [], []
    for s in PERMS:
        a, c, b, d = s
        g1, g2 = KK(x, a, c, b, d, F), KK(x, a, d, b, c, F)
        gauss.append(ct.Contraction(g1.terms+[(-cf, U, V, k) for cf, U, V, k in g2.terms], F,
                                    poly=ct.Col(g1.poly.terms+[(-cf, fs) for cf, fs in g2.poly.terms], 're', F),
                                    name=f'Gauss {a}{c}{b}{d}'))
        kk.append(g1)
    return dict(gauss=gauss, KK=kk)


def span(cols, blocks, mask, base=None):
    ct.clear_contraction_cache()
    sp = ct.Span(int(mask.sum()))
    if base is not None:
        sp.Q = base.Q.copy()
        sp.ref = base.ref
    sp.add_cols(cols, blocks, mask=mask)
    return sp


def residual(target_cols, sp, blocks, mask):
    X = ct.evaluate(target_cols, blocks)[mask]
    Xn, _ = ct.drop_zero(X)
    if Xn.shape[1] == 0:
        return dict(identically_zero=True)
    R = Xn-sp.Q@(sp.Q.T@Xn)
    s = np.linalg.svd(R, compute_uv=False)
    return dict(residual=float(np.linalg.norm(R)/np.linalg.norm(Xn)), beyond=int((s > 1e-8).sum()), columns=Xn.shape[1])


def run(d, n, rng, log):
    ps = [p for p in (models(('two_band',), d, n) if n == 2 else models(dimension=d, bands=n)).values()
          if p['category'] != 'small_gap'][:3] if n > 2 else list(models(('two_band',), d, n).values())
    data = ct.Data(ps, GRID[d])
    out = dict(models=[p['case_id'] for p in ps], groups={})
    for f in range(1, min(4, n)+1):
        F = GL[:f]
        blocks = data.blocks(F, L, rng, 150 if f < 4 else 200)
        mask = ct.metric_mask(blocks, F)
        log(f'  group {f}: rows {mask.sum()} of {blocks.rows} (cond < 1e4)')
        s1 = span(L1(F, n), blocks, mask)
        s2 = span(intrinsic_products(F)+contractions(F), blocks, mask, s1)
        s3 = span(L3(F), blocks, mask, s2)
        res = dict(ranks=dict(L1=s1.rank, L2=s2.rank, L3=s3.rank), rows=int(mask.sum()), targets={}, controls={})
        if f == 1 and n >= 2:
            for name, cols in controls(F).items():
                res['controls'][name] = {lv: residual(cols, sp, blocks, mask) for lv, sp in (('L1', s1), ('L2', s2), ('L3', s3))}
                log(f'    control {name}: ' + ', '.join(f"{lv} {r.get('residual', r)}" for lv, r in res['controls'][name].items()))
        for name, cols in targets(F, n).items():
            res['targets'][name] = {lv: residual(cols, sp, blocks, mask) for lv, sp in (('L1', s1), ('L2', s2), ('L3', s3))}
            log(f'    {name}: ' + ', '.join(f"{lv} {r.get('residual', 0):.2e} (+{r.get('beyond', 0)})" for lv, r in res['targets'][name].items()))
        out['groups'][['single', 'two', 'three', 'four'][f-1]] = res
    return out


def main():
    args = [int(a) for a in sys.argv[1:]]
    pairs = list(zip(args[::2], args[1::2])) or [(2, 2), (2, 3), (3, 3), (2, 4), (3, 4), (2, 5), (3, 5)]
    rng = np.random.default_rng(20261137)
    for d, n in pairs:
        print(f'{d}D n = {n}', flush=True)
        out = run(d, n, rng, lambda s: print(s, flush=True))
        write(HERE/'results'/f'intrinsic_{d}D_n{n}.json', out)


if __name__ == '__main__':
    main()
