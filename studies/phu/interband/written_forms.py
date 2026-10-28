"""Phase 3b Task K: numerical check of the index expressions written in docs/results/phu_phase3b.md (development data).

python written_forms.py   (from this folder) -> results/written_forms.json

Each expression is implemented directly from its written form (trace expressions of multistate_invariants, not the
library columns) and compared with the exact labels: every ordered pair / every M5 occupation pattern, every component,
every point (grids 2D N = 6, 3D N = 4), development models n = 2, 3, 4, 5. Identities used in the rewriting:
I6 (Re[Xi_{i,jh} + Xi_{j,ih}] = d_h g_ij + 1/2 Re[Torsion_{i,jh} + Torsion_{j,ih}]), I11 (third-band resolution of the
torsion), Gamma_{i,jh} + Gamma_{j,ih} = d_h g_ij, and band exchange (I2). Written forms (sym = 1/2 (X_ij + X_ji)):
  Y^{ng}_{ij} = -Omega^{ng}_{ij};    sum_{n occ} sum_{g unocc} Y^{ng}_{ij} = -sum_{n occ} Omega^n_{ij}.
  Im[Y^{ng}_{ij,h}] = d_h g^{ng}_ij + Re[T^{ng}_{i,jh} + T^{ng}_{j,ih}]
      + [(v^n_i + v^g_i) g^{ng}_hj + (v^n_j + v^g_j) g^{ng}_hi - 2 (v^n_h + v^g_h) g^{ng}_ij]/(e^g - e^n)
      + 2 sum_mu ((e^mu - e^n)/(e^g - e^n)) sym Re[R^{gn mu}_{i,hj}]        (R: I11 third-band term of T^{gn})
      + 2 sum_mu sym Im[Tr[e^{ng}_i e^{gm}_h e^{mn}_j]]                       (unit weight: not an invariant)
  band-summed: sum_{n occ} sum_{g unocc} (the same without the unit-weight term)
      + sum_{n < n' occ} Re[T^{nn'}_{i,jh} + T^{nn'}_{j,ih}]
      (from the fitted columns with the sum rule sum_{n occ} sum_{g unocc} g^{ng} = -sum_n g^n - 2 sum_{n<n'} g^{nn'}).
  n = 2: Im[Y^{ng}_{ij,h}] = -d_h g^n_ij - [(v^n_i + v^g_i) g^n_hj + (v^n_j + v^g_j) g^n_hi - 2 (v^n_h + v^g_h) g^n_ij]/(e^g - e^n).
"""
import itertools
import numpy as np
from common import HERE, models, write
from fit_tools import model_ctx
from labels import pair_coefficients
from library_eval import occupations, M5_SIZES
from qgeom.geometry import multistate_invariants as mi

GRID = {2: 6, 3: 4}


def E(ctx, e):
    return mi.evaluate(ctx, e)


def g2(ctx, a, b, i, j):
    return E(ctx, mi.two_state('g_ab', a, b, (i, j))).real


def dg2(ctx, a, b, h, i, j):
    return E(ctx, mi.derivative(mi.two_state('g_ab', a, b, (i, j)), (h,))).real


def retor(ctx, a, b, x, y, z):
    return E(ctx, mi.two_state('Torsion_ab', a, b, (x, y, z))).real


def triple(ctx, a, b, l, x, y, z):
    return E(ctx, mi.three_state('triple', a, b, l, (x, y, z)))


def pair_q1(ctx, n, g, i, j, h, unit=True):
    eps = ctx['eps']
    v = lambda b, x: eps[b][(x,)]
    D = eps[g][()]-eps[n][()]
    out = dg2(ctx, n, g, h, i, j)+retor(ctx, n, g, i, j, h)+retor(ctx, n, g, j, i, h)
    out = out+((v(n, i)+v(g, i))*g2(ctx, n, g, h, j)+(v(n, j)+v(g, j))*g2(ctx, n, g, h, i)
               - 2*(v(n, h)+v(g, h))*g2(ctx, n, g, i, j))/D
    for m in range(ctx['bands']):
        if m in (n, g):
            continue
        w = (eps[m][()]-eps[n][()])/D
        res = lambda x, y, z: (-1j*(triple(ctx, n, g, m, x, y, z)-triple(ctx, n, g, m, x, z, y))).real   # I11 term of T^{gn}
        out = out+w*(res(i, h, j)+res(j, h, i))
        if unit:
            out = out+(triple(ctx, n, g, m, i, h, j)+triple(ctx, n, g, m, j, h, i)).imag
    return out


def pair_q1_compact(ctx, n, g, i, j, h):
    """Compact form: the torsion terms combined, using sum_mu R^{gn mu}_{i,hj} = Re[T^{gn}_{i,hj}] = -Re[T^{ng}_{i,jh}] (I11, I2):
    Re[T^{ng}_{i,jh} + T^{ng}_{j,ih}] + sum_mu w1 (R_ihj + R_jhi) = -sum_mu ((e^g - e^mu)/(e^g - e^n)) (R_ihj + R_jhi)."""
    eps = ctx['eps']
    v = lambda b, x: eps[b][(x,)]
    D = eps[g][()]-eps[n][()]
    out = dg2(ctx, n, g, h, i, j)+((v(n, i)+v(g, i))*g2(ctx, n, g, h, j)+(v(n, j)+v(g, j))*g2(ctx, n, g, h, i)
                                   - 2*(v(n, h)+v(g, h))*g2(ctx, n, g, i, j))/D
    for m in range(ctx['bands']):
        if m in (n, g):
            continue
        w2 = (eps[g][()]-eps[m][()])/D
        res = lambda x, y, z: (-1j*(triple(ctx, n, g, m, x, y, z)-triple(ctx, n, g, m, x, z, y))).real
        out = out-w2*(res(i, h, j)+res(j, h, i))+(triple(ctx, n, g, m, i, h, j)+triple(ctx, n, g, m, j, h, i)).imag
    return out


def unit_term_summed(ctx, occ, i, j, h):
    """sum_{n occ} sum_{g unocc} Re[Tr[P^n d_iP^g d_hP^g d_jP^n] + Tr[P^n d_jP^g d_hP^g d_iP^n]] (= the unit-weight triple term)."""
    n_b = ctx['bands']
    w = lambda a, b, x, y, z: E(ctx, [(1, ((a, ()), (b, (x,)), (b, (y,)), (a, (z,))))]).real
    return sum(w(a, b, i, h, j)+w(a, b, j, h, i) for a in occ for b in range(n_b) if b not in occ)


def summed_q1(ctx, occ, i, j, h):
    n_b = ctx['bands']
    out = sum(pair_q1(ctx, a, b, i, j, h, unit=False) for a in occ for b in range(n_b) if b not in occ)
    for a, b in itertools.combinations(occ, 2):
        out = out+retor(ctx, a, b, i, j, h)+retor(ctx, a, b, j, i, h)
    return out


def n2_q1(ctx, n, g, i, j, h):
    eps = ctx['eps']
    v = lambda b, x: eps[b][(x,)]
    gs = lambda x, y: E(ctx, mi.single('g', n, (x, y))).real
    D = eps[g][()]-eps[n][()]
    return -E(ctx, mi.derivative(mi.single('g', n, (i, j)), (h,))).real-(
        (v(n, i)+v(g, i))*gs(h, j)+(v(n, j)+v(g, j))*gs(h, i)-2*(v(n, h)+v(g, h))*gs(i, j))/D


def main():
    acc = {}

    def add(key, f, y):
        a = acc.setdefault(key, [0., 0.])
        a[0] += float(np.sum((f-y)**2)); a[1] += float(np.sum(y**2))
    for case, p in models(('development', 'development_n5', 'development_3b', 'two_band')).items():
        ctx = model_ctx(p, GRID)
        n, d = p['bands'], p['dimension']
        prs = list(itertools.permutations(range(n), 2))
        Y = {pr: pair_coefficients(ctx, pr[0], pr[1], 1) for pr in prs}
        tag = f'n = {n}'
        for pr in prs:
            for i, j in itertools.product(range(d), repeat=2):
                add(f'order q^0 pair-resolved, {tag}', -E(ctx, mi.two_state('Omega_ab', pr[0], pr[1], (i, j))).real, Y[pr][0][..., i, j, 0].real)
                for h in range(d):
                    y = Y[pr][1][..., i, j, h].imag
                    add(f'order q^1 pair-resolved, {tag}', pair_q1(ctx, pr[0], pr[1], i, j, h), y)
                    add(f'order q^1 pair-resolved compact form, {tag}', pair_q1_compact(ctx, pr[0], pr[1], i, j, h), y)
                    if n == 2:
                        add('order q^1 pair-resolved, n = 2 written form', n2_q1(ctx, pr[0], pr[1], i, j, h), y)
        for occ in occupations(n, M5_SIZES[n]):
            sel = [(a, b) for a in occ for b in range(n) if b not in occ]
            for i, j in itertools.product(range(d), repeat=2):
                add(f'order q^0 band-summed, {tag}', -sum(E(ctx, mi.single('Omega', a, (i, j))).real for a in occ),
                    sum(Y[pr][0][..., i, j, 0].real for pr in sel))
                for h in range(d):
                    add(f'order q^1 band-summed, {tag}', summed_q1(ctx, occ, i, j, h), sum(Y[pr][1][..., i, j, h].imag for pr in sel))
                    if n >= 3:
                        unit = sum((triple(ctx, a, b, m, i, h, j)+triple(ctx, a, b, m, j, h, i)).imag for a, b in sel
                                   for m in range(n) if m not in (a, b))
                        add(f'unit-weight term = second word of C (B.3.5), {tag}', unit_term_summed(ctx, occ, i, j, h), unit)
                        tor = sum(retor(ctx, a, b, i, j, h)+retor(ctx, a, b, j, i, h) for a, b in itertools.combinations(occ, 2))
                        add(f'band-summed unit-weight term = occupied-pair real torsion, {tag}', tor, unit)
        mi.clear_cache(ctx)
        print(case, flush=True)
    out = {k: float(np.sqrt(v[0]/v[1])) for k, v in sorted(acc.items())}
    for k, v in out.items():
        print(f'{v:.1e}  {k}')
    write(HERE/'results'/'written_forms.json', dict(relative_error=out, settings=dict(grid=GRID)))


if __name__ == '__main__':
    main()
