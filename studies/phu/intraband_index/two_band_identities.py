"""Phase 2b two-band check, part 2: express each difference group through two-band identities, exactly.

python two_band_identities.py   (from this folder; writes results/two_band_identities.json)

For two bands the other space is one state |C>, and d_aP has no V-V block, so every Q_{a,B} = Tr[P d_aP d^BP]
factorizes, Q_{a,B} = <V|d_aP|C><C|d^BP|V>. Hence the bilinear two-band identities
    W_{a,B;c,D} = Q_{a,B} Q_{c,D} - Q_{a,D} Q_{c,B} = 0     (a, c single indices; B, D multisets),
with Q_{a,b} = g_ab - (i/2) Omega_ab, Q_{a,bc} = Gamma_{a,bc} + i (T_abc - 1/6 (d_bOmega_ac + d_cOmega_ab)),
Q_{a,bcd} = Lambda_{a,bcd} - (i/2) Lambda_tilde_{a,bcd}; Lambda_tilde is written through the Lambda_tilde identity
(I4, valid for every n). Re and Im of W, their momentum derivatives and products with forms are the
candidates, together with the Lambda antisymmetry relation (every n), which lets Lambda components cancel. Members: W_{x,x;y,y} gives Omega_xy^2 = 4 det[g]; rank-3 members give X = 0 and Omega_xy x (two-band
T formula). The difference D (two_band_check.py) between the general result at q || x and Phase 2 is split by
energy monomial; each geometric part is solved exactly (sympy, rationals) over the candidates of matching order
and index content, preferring the named identities (Y = Omega_xy^2 - 4 det[g], 16 X, Z_abc) when they suffice.
Every identity used is then evaluated on the n = 2 models (must vanish) and on n = 3, 4 (PHU_A1, PHU_A7).
"""
from collections import Counter
from fractions import Fraction
import itertools
import numpy as np
import sympy as sp
from qgeom.geometry.intraband_library import geometric_products
import two_band_check as T
from common import HERE, models, TwoEnergyModel, grid, write

b = lambda f, i, d=(): T.form_atom(f, i, d)[0]


def poly1(atom, c=1):
    a, s = atom
    return {(a,): Fraction(c)*s} if s else {}


def lin(*terms):
    return T.add(*terms)


def d(poly, axis):
    out = {}
    for atoms, c in poly.items():
        for i in range(len(atoms)):
            new = tuple(sorted(atoms[:i]+(T.d_atom(atoms[i], axis),)+atoms[i+1:]))
            out[new] = out.get(new, 0)+c
    return {k: v for k, v in out.items() if v}


def lam_tilde(a, i, j, k):
    """I4: Lambda_tilde_{a,ijk} through d T, d d Omega and g Omega (every n)."""
    f = T.form_atom
    terms = [(1, poly1(f('T', (i, j, k), (a,))))]
    for (p, q, r) in ((i, j, k), (j, k, i), (k, i, j)):
        terms += [(-1, poly1(f('T', (q, r, a), (p,)))), (Fraction(1, 6), poly1(f('Omega', (a, r), (p, q)))),
                  (-2, T.mul(poly1(f('g', (p, q))), poly1(f('Omega', (a, r)))))]
    return lin(*terms)


def q_form(a, B):
    """(Re, Im) of Q_{a,B} as polynomials."""
    f = T.form_atom
    if len(B) == 1:
        return poly1(f('g', (a, B[0]))), poly1(f('Omega', (a, B[0])), Fraction(-1, 2))
    if len(B) == 2:
        bb, c = B
        re = lin((Fraction(1, 2), poly1(f('g', (a, c), (bb,)))), (Fraction(1, 2), poly1(f('g', (a, bb), (c,)))),
                 (Fraction(-1, 2), poly1(f('g', (bb, c), (a,)))))
        im = lin((1, poly1(f('T', (a, bb, c)))), (Fraction(-1, 6), poly1(f('Omega', (a, c), (bb,)))),
                 (Fraction(-1, 6), poly1(f('Omega', (a, bb), (c,)))))
        return re, im
    return poly1(f('Lambda', (a,)+tuple(B))), lin((Fraction(-1, 2), lam_tilde(a, *B)))


def cmul(x, y):
    return lin((1, T.mul(x[0], y[0])), (-1, T.mul(x[1], y[1]))), lin((1, T.mul(x[0], y[1])), (1, T.mul(x[1], y[0])))


def W(a, B, c, D):
    p, q = cmul(q_form(a, B), q_form(c, D)), cmul(q_form(a, D), q_form(c, B))
    return lin((1, p[0]), (-1, q[0])), lin((1, p[1]), (-1, q[1]))


def lambda_antisym(a, i, jk):
    """Lambda_{a,ijk} - Lambda_{i,ajk} - d_iGamma_{a,jk} + d_aGamma_{i,jk} = 0 (every n)."""
    ga, gi = q_form(a, jk)[0], q_form(i, jk)[0]
    return lin((1, poly1(T.form_atom('Lambda', (a, i)+tuple(jk)))), (-1, poly1(T.form_atom('Lambda', (i, a)+tuple(jk)))),
               (-1, d(ga, i)), (1, d(gi, a)))


def content(poly):
    keys = {tuple(sorted(x for a in k if a[0] == 'B' for x in a[2]+a[3])) for k in poly}
    assert len(keys) <= 1, keys
    return keys.pop() if keys else None


def order(poly):
    return len(content(poly))


def r6():
    """The rank-6 two-band relation of the Phase 2 rank test (library n4_yy), not in the span of the members above."""
    terms = [(1, (('Omega', (0, 1)), ('Omega', (0, 1)), ('g', (0, 0)))), (Fraction(1, 12), (('Omega', (0, 1)), ('Omega', (0, 1), (0, 0)))),
             (Fraction(-1, 2), (('Omega', (0, 1)), ('T', (0, 0, 1), (0,)))), (Fraction(1, 2), (('Omega', (0, 1)), ('T', (0, 0, 0), (1,)))),
             (Fraction(-1, 2), (('g', (0, 0), (0,)), ('g', (1, 1), (0,)))), (1, (('g', (0, 0), (1,)), ('g', (0, 1), (0,)))),
             (Fraction(-1, 2), (('g', (0, 0), (1,)), ('g', (0, 0), (1,))))]
    return {tuple(sorted(b(*a) for a in atoms)): Fraction(c) for c, atoms in terms}


def named(with_r6=False):
    ids = T.named_identities()
    out = {'Y': ids['Omega_xy^2 - 4 det[g]'], '16X': ids['16 X']}
    if with_r6:
        out['R6'] = r6()
    for abc in itertools.combinations_with_replacement(range(2), 3):
        out['Z_'+''.join('xy'[x] for x in abc)] = z(*abc)
    return out


def z(a, bb, c):
    """Z_abc = Omega_xy T_abc - (2/3) sum_cyc eps^{ee'} g_{ae'} Gamma_{e,bc}: Omega_xy x (two-band T formula), Omega^2 = 4det[g] used."""
    poly = {tuple(sorted((b('Omega', (0, 1)), b('T', (a, bb, c))))): Fraction(1)}
    for (p, q, r) in ((a, bb, c), (bb, c, a), (c, a, bb)):
        for (e, e2), s in {(0, 1): 1, (1, 0): -1}.items():
            for w, atom in ((Fraction(1, 2), b('g', (e, r), (q,))), (Fraction(1, 2), b('g', (e, q), (r,))), (Fraction(-1, 2), b('g', (q, r), (e,)))):
                k = tuple(sorted((b('g', (p, e2)), atom)))
                poly[k] = poly.get(k, 0)-Fraction(2, 3)*s*w
    return {k: v for k, v in poly.items() if v}


def derivatives(poly, label, max_extra):
    out = {}
    for m in range(max_extra+1):
        for beta in itertools.combinations_with_replacement(range(2), m):
            p = poly
            for ax in beta:
                p = d(p, ax)
            if p:
                out[label+(''.join(f' ∂_{"xy"[x]}' for x in beta) and ', ∂'+''.join('xy'[x] for x in beta))] = p
    return out


def candidates(target_order, target_content, use_family, with_r6=False):
    base = dict(named(with_r6))
    if use_family:
        for total in range(4, target_order+1):
            for nb in range(1, total-2):
                nd = total-2-nb
                if nd < 1 or nd > 3 or nb > 3:
                    continue
                for a, c in itertools.product(range(2), repeat=2):
                    for B in itertools.combinations_with_replacement(range(2), nb):
                        for D in itertools.combinations_with_replacement(range(2), nd):
                            re, im = W(a, B, c, D)
                            tag = f"W[{'xy'[a]},{''.join('xy'[x] for x in B)};{'xy'[c]},{''.join('xy'[x] for x in D)}]"
                            if re:
                                base['Re '+tag] = re
                            if im:
                                base['Im '+tag] = im
        for a, i in itertools.combinations(range(2), 2):
            for jk in itertools.combinations_with_replacement(range(2), 2):
                base[f"Λ antisym[{'xy'[a]},{'xy'[i]},{''.join('xy'[x] for x in jk)}]"] = lambda_antisym(a, i, jk)
    out = {}
    for label, poly in base.items():
        o = order(poly)
        for extra in range(0, target_order-o+1):
            for dl, dp in derivatives(poly, label, extra).items():
                if order(dp) != o+extra:
                    continue
                rest = target_order-o-extra
                for m in geometric_products(rest):
                    mp = {(): Fraction(1)}
                    for blk in m:
                        mp = T.mul(mp, poly1(T.form_atom(blk.form, blk.indices, blk.derivative)))
                    if not mp:
                        continue
                    full = T.mul(mp, dp)
                    if full and content(full) == target_content:
                        out[(' '.join(T.name((k,)) for k in [a for kk in mp for a in kk])+' · ' if m else '')+dl] = full
    return out


def solve(target_poly, cands):
    mons = sorted(set(target_poly).union(*cands.values()))
    names = list(cands)
    A = sp.Matrix([[sp.Rational(cands[n].get(m, 0).numerator, cands[n].get(m, 0).denominator) if m in cands[n] else 0 for n in names] for m in mons])
    rhs = sp.Matrix([sp.Rational(target_poly.get(m, Fraction(0)).numerator, target_poly.get(m, Fraction(0)).denominator) for m in mons])
    try:
        sol, params = A.gauss_jordan_solve(rhs)
    except ValueError:
        return None
    sol = sol.subs({p: 0 for p in params})
    return {n: str(v) for n, v in zip(names, sol) if v != 0}


def main():
    ctxs = {cid: T.AtomContext(TwoEnergyModel(p), grid(24, 2).reshape(-1, 2)) for cid, p in models('two_band').items()}
    multi = {cid: T.AtomContext(TwoEnergyModel(models('development_2d')[cid]), grid(24, 2).reshape(-1, 2)) for cid in ('PHU_A1', 'PHU_A7')}
    out = dict(groups={}, identities={})
    for target in ('n2_yy', 'n3_xy_im', 'n3_yy', 'n4_xy', 'n4_xy_im', 'n4_yy'):
        n, ij = int(target[1]), target[3:5]
        re, im = T.uncentred(n, 'xy'.index(ij[0]), 'xy'.index(ij[1]))
        D = T.add((1, im if target.endswith('_im') else re), (-1, T.p2_formula(target)))
        groups = {}
        for k, v in D.items():
            e = tuple(a for a in k if a[0] == 'E')
            groups.setdefault(e, {})[tuple(a for a in k if a[0] == 'B')] = v
        for e, g in groups.items():
            o, c = order(g), content(g)
            sol, how = solve(g, candidates(o, c, False)), 'named identities (Y, 16X, Z_abc) and derivatives, times forms'
            if sol is None:
                family = solve(g, candidates(o, c, True))
                out.setdefault('not_in_family_span', []).append(key := f'{target} | {T.name(e)}') if family is None else None
                sol, how = (family, 'bilinear factorization family W (+ Lambda antisymmetry)') if family else \
                    (solve(g, candidates(o, c, False, with_r6=True)), 'named identities plus R6')
            key = f'{target} | {T.name(e)}'
            out['groups'][key] = dict(difference={T.name(k): str(v) for k, v in g.items()}, combination=sol, solved_with=how)
            print(key, '=', sol, '|', how, flush=True)
    # verify the identities themselves: vanish on n = 2, not on n = 3, 4
    base = dict(named(with_r6=True))
    used = {label.split(', ∂')[0].split(' · ')[-1] for grp in out['groups'].values() for label in (grp['combination'] or {})}
    for label in sorted(used):
        poly = base[label]
        rel = lambda ctx: float(np.linalg.norm(ctx.evaluate(poly))/max(np.linalg.norm(ctx.evaluate({k: v})) for k, v in poly.items()))
        out['identities'][label] = dict(terms={T.name(k): str(v) for k, v in poly.items()},
                                        two_band=max(rel(c) for c in ctxs.values()), n3_n4=min(rel(c) for c in multi.values()))
        print(label, out['identities'][label]['two_band'], out['identities'][label]['n3_n4'])
    write(HERE/'results'/'two_band_identities.json', out)


if __name__ == '__main__':
    main()
