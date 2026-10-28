"""Phase 3b task T2: rank classification of the parts of the two-state connection C^{alpha beta}.

python t2_rank.py   (from this folder) -> results/t2_rank.json

Parts (every placement of the free letters a, i, j in the slots): Re[Xi^{ab}_{a,ij}], Im[Xi^{ab}_{a,ij}],
Re[Torsion^{ab}_{a,ij}], Im[Torsion^{ab}_{a,ij}], T^{ab}_{aij}. For each part, the number of new independent real
functions beyond
  (a) d_x g^{ab}_{yz}, d_x Omega^{ab}_{yz} (every placement (x, y, z) of (a, i, j));
  (b) (a) plus the third-order single-state forms of alpha and beta: Re[Q^alpha_{x,yz}], Im[Q^alpha_{x,yz}],
      d_x g^alpha_{yz}, d_x Omega^alpha_{yz} (and the same for beta);
  (c) (b) plus the other four parts.
One band order per pair (columns carry (alpha, beta); rows run over both orders). Rank test of rank_tools:
rows are every point, ordered pair and letter assignment, one coefficient per column.
Also: the n = 2 limit of each part in single-state forms of alpha (exact fractions, residual), and the totally
antisymmetric part of Im[Torsion^{ab}] against the cyclic derivative d_aOmega^{ab}_ij + d_iOmega^{ab}_ja +
d_jOmega^{ab}_ai (3D).
Data: development models (3a, 3b, two-band; plus the seeded 3D n = 2 models of t1_identities). Grids 2D N = 6,
3D N = 4.
"""
import itertools
import numpy as np
from common import HERE, models, write
from rank_tools import contexts, blocks, matrix, new_functions, fit
from t1_identities import model_sets
from qgeom.geometry import multistate_invariants as mi

GRID = {2: 6, 3: 4}
PLACEMENTS = list(itertools.permutations(range(3)))
LETTERS = 'aij'
PARTS = dict(ReXi=('Xi_ab', 'real'), ImXi=('Xi_ab', 'imag'), ReTorsion=('Torsion_ab', 'real'),
             ImTorsion=('Torsion_ab', 'imag'), T_ab=('T_ab', 'real'))


def place(perm, axes):
    return tuple(axes[p] for p in perm)


def label(name, perm):
    return f'{name}_{LETTERS[perm[0]]},{LETTERS[perm[1]]}{LETTERS[perm[2]]}'


def two_col(name, part, perm):
    def f(ctx, bands, axes):
        v = mi.evaluate(ctx, mi.two_state(name, bands[0], bands[1], place(perm, axes)))
        return v.real if part == 'real' else v.imag
    return f


def deriv_col(name, which, perm, band_slot=None):
    """d_x of a second-order form at placement (x, y, z): two-state (band_slot None) or single-state of one band."""
    def f(ctx, bands, axes):
        x, y, z = place(perm, axes)
        e = (mi.two_state(name+'_ab', bands[0], bands[1], (y, z)) if band_slot is None
             else mi.single(name, bands[band_slot], (y, z)))
        return mi.evaluate(ctx, mi.derivative(e, (x,))).real
    return f


def single_col(name, part, perm, band_slot):
    def f(ctx, bands, axes):
        v = mi.evaluate(ctx, mi.single(name, bands[band_slot], place(perm, axes)))
        return v.real if part == 'real' else v.imag
    return f


def spans():
    a = {}
    for perm in PLACEMENTS:
        a['d'+label('g_ab', perm)] = deriv_col('g', 'two', perm)
        a['d'+label('Omega_ab', perm)] = deriv_col('Omega', 'two', perm)
    b = dict(a)
    for slot, band in ((0, 'alpha'), (1, 'beta')):
        for perm in PLACEMENTS:
            b[label(f'ReQ3^{band}', perm)] = single_col('Q3', 'real', perm, slot)
            b[label(f'ImQ3^{band}', perm)] = single_col('Q3', 'imag', perm, slot)
            b['d'+label(f'g^{band}', perm)] = deriv_col('g', 'single', perm, slot)
            b['d'+label(f'Omega^{band}', perm)] = deriv_col('Omega', 'single', perm, slot)
    return a, b


def part_columns(part):
    name, kind = PARTS[part]
    return {label(part, perm): two_col(name, kind, perm) for perm in PLACEMENTS}


def n2_limits(ctxs):
    """Each part on n = 2 data against Gamma^alpha, Gamma_tilde^alpha (three placements each) and T^alpha."""
    basis = {}
    for perm in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        basis[label('Gamma^alpha', perm)] = single_col('Gamma', 'real', perm, 0)
        basis[label('Gamma_tilde^alpha', perm)] = single_col('Gamma_tilde', 'real', perm, 0)
    basis['T^alpha_aij'] = single_col('T', 'real', (0, 1, 2), 0)
    blks = blocks(ctxs, 2, 3)
    x = matrix(basis, blks)
    out = {}
    for part in PARTS:
        y = matrix({part: part_columns(part)[label(part, (0, 1, 2))]}, blks)[:, 0]
        out[part+'_a,ij'] = fit(x, y, list(basis))
    return out


def antisymmetric_torsion(ctxs):
    blks = blocks(ctxs, 2, 3)

    def anti(ctx, bands, axes):
        sign = lambda p: np.linalg.det(np.eye(3)[list(p)])
        return sum(sign(p)*mi.evaluate(ctx, mi.two_state('Torsion_ab', bands[0], bands[1], place(p, axes))).imag
                   for p in PLACEMENTS)/6

    def cyclic(ctx, bands, axes):
        a, i, j = axes
        om = lambda x, y, z: mi.evaluate(ctx, mi.derivative(mi.two_state('Omega_ab', bands[0], bands[1], (y, z)), (x,))).real
        return om(a, i, j)+om(i, j, a)+om(j, a, i)
    x = matrix(dict(cyclic=cyclic), blks)
    y = matrix(dict(anti=anti), blks)[:, 0]
    return fit(x, y, ['d_aOmega^{ab}_ij + d_iOmega^{ab}_ja + d_jOmega^{ab}_ai'])


def antisymmetric_re_torsion(blks, xb, parts):
    """Totally antisymmetric part of Re[Torsion^{ab}] (user, 2026-10-28) and the rest of Re[Torsion^{ab}]:
    new functions beyond span (c) without Re[Torsion], and Re[Torsion] - A beyond (c)."""
    A = matrix({'A': lambda ctx, bands, axes: mi.evaluate(ctx, mi.two_state('Torsion_A_ab', bands[0], bands[1], axes)).real},
               blks)
    rest = matrix({label('ReTorsion_rest', perm): (lambda perm: lambda ctx, bands, axes:
                   mi.evaluate(ctx, mi.two_state('Torsion_ab', bands[0], bands[1], place(perm, axes))).real
                   - mi.evaluate(ctx, mi.two_state('Torsion_A_ab', bands[0], bands[1], place(perm, axes))).real)(perm)
                   for perm in PLACEMENTS}, blks)
    others = np.concatenate([xb]+[parts[q] for q in PARTS if q != 'ReTorsion'], 1)
    ref = np.sqrt(np.mean(xb**2, axis=0)).max()
    zero = np.sqrt(np.mean(A**2)) < 1e-12*ref
    out = dict(A_identically_zero=bool(zero))
    if not zero:
        out['A_beyond_c_without_ReTorsion'] = new_functions(others, A)[0]
        out['A_beyond_c_with_ReTorsion_rest'] = new_functions(np.concatenate([others, rest], 1), A)[0]
        out['ReTorsion_rest_beyond_c'] = new_functions(others, rest)[0]
        out['ReTorsion_beyond_c_plus_A'] = new_functions(np.concatenate([others, A], 1), parts['ReTorsion'])[0]
        out['rank_ReTorsion_rest'] = new_functions(rest[:, :0], rest, ref=ref)[0]
    return out


def datasets():
    sets = model_sets()
    out = {}
    for case, p in sets.items():
        out.setdefault((p['dimension'], p['bands']), []).append(p)
    return out


def main():
    span_a, span_b = spans()
    report = {}
    for (d, n), params in sorted(datasets().items()):
        ctxs = contexts(params, GRID)
        blks = blocks(ctxs, 2, 3)
        xa, xb = matrix(span_a, blks), matrix(span_b, blks)
        parts = {p: matrix(part_columns(p), blks) for p in PARTS}
        r = {}
        for p, xp in parts.items():
            others = np.concatenate([parts[q] for q in PARTS if q != p], 1)
            na, ia = new_functions(xa, xp)
            nb, ib = new_functions(xb, xp)
            nc, ic = new_functions(np.concatenate([xb, others], 1), xp)
            r[p] = dict(beyond_a=na, beyond_b=nb, beyond_c=nc, own_rank=new_functions(xp[:, :0], xp, ref=np.sqrt(np.mean(xb**2, axis=0)).max())[0],
                        detail=dict(a=ia, b=ib, c=ic))
        entry = dict(models=[q['case_id'] for q in params], parts=r)
        if n == 2:
            entry['n2_limits'] = n2_limits(ctxs)
        if d == 3:
            entry['antisymmetric_ImTorsion_vs_cyclic_dOmega'] = antisymmetric_torsion(ctxs)
        if n >= 3:
            entry['antisymmetric_ReTorsion'] = antisymmetric_re_torsion(blks, xb, parts)
            print('   antisymmetric part of Re[Torsion]', entry['antisymmetric_ReTorsion'], flush=True)
        report[f'{d}D n = {n}'] = entry
        print(f'{d}D n = {n}', {p: (v['own_rank'], v['beyond_a'], v['beyond_b'], v['beyond_c']) for p, v in r.items()},
              flush=True)
    write(HERE/'results'/'t2_rank.json', dict(report=report, settings=dict(grid=GRID, tol=1e-10)))


if __name__ == '__main__':
    main()
