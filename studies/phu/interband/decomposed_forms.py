"""Decomposed-invariant forms of the frozen order-q^1 formulas (conventions v11 building-block rule), checked against the
frozen formulas themselves (formula_frozen.json) on development rows. The held-out sets are not read.

python decomposed_forms.py   (from this folder) -> results/decomposed_forms.json

Substitutions: Re[Xi^{ab}_{a,ij}] = Gamma^{ab}_{a,ij} - 1/2 Re[T^{ab}_{i,ja} + T^{ab}_{j,ia}] (I5);
Re[Q^nu_{a,ij}] = Gamma^nu_{a,ij}; Re[K^{ab}_{h,ij} + K^{ab}_{h,ji}] = -Re[T^{ab}_{i,jh} + T^{ab}_{j,ih}] (I12);
T = torsion. The triples stay (three-state invariants, I11 terms). Forms (each symmetrized in ij like the label):
  D1 pair, direct substitution in the frozen 'order q^1 pair inv_w2' columns;
  D2 band-summed, direct substitution in the frozen 'order q^1 summed oriented inv' columns;
  S1 pair, simplified: Gamma^{ng}_{i,jh} + Gamma^{ng}_{j,ih} + velocity-metric terms + Re[T^{ng}_{i,jh} + T^{ng}_{j,ih}]
     + energy-weighted third-band torsion terms + the second trace of C^{gn} (not an invariant; n >= 4);
  S2 band-summed, simplified: sum over pairs of S1 without the second trace + sum_{n<n' occ} Re[T^{nn'}_{i,jh} + T^{nn'}_{j,ih}];
  K1, K2: S1, S2 with the torsion pairs written with the contorsion, -Re[K_{h,ij} + K_{h,ji}].
Data: development n = 2, 3, 4, 5, 2D and 3D, every pair / M5 pattern, every letter assignment; grids 2D N = 5, 3D N = 3.
"""
import itertools
import numpy as np
from common import HERE, models, write
from fit_tools import model_ctx
from formula_eval import predict_pair, predict_summed
from library_eval import occupations, M5_SIZES
from qgeom.geometry import multistate_invariants as mi

GRID = {2: 5, 3: 3}


def E(ctx, e):
    return mi.evaluate(ctx, e)


def two(ctx, name, a, b, idx):
    return E(ctx, mi.two_state(name, a, b, idx))


def Gam(ctx, a, b, x, y, z):
    return two(ctx, 'Gamma_ab', a, b, (x, y, z)).real


def RT(ctx, a, b, x, y, z):
    return two(ctx, 'Torsion_ab', a, b, (x, y, z)).real


def RK(ctx, a, b, x, y, z):
    return two(ctx, 'Contorsion_ab', a, b, (x, y, z)).real


def g2(ctx, a, b, x, y):
    return two(ctx, 'g_ab', a, b, (x, y)).real


def tri(ctx, a, b, m, x, y, z):
    return E(ctx, mi.three_state('triple', a, b, m, (x, y, z)))


def sym(f, i, j, h):
    return .5*(f(i, j, h)+f(j, i, h))


def vel(ctx, n, g, i, j, h):
    eps = ctx['eps']
    v = lambda b, x: eps[b][(x,)]
    D = eps[g][()]-eps[n][()]
    return ((v(n, i)+v(g, i))*g2(ctx, n, g, h, j)-(v(n, h)+v(g, h))*g2(ctx, n, g, j, i))*2/D


def thirds(ctx, n, g, i, j, h, w):
    eps = ctx['eps']
    D = eps[g][()]-eps[n][()]
    out = 0
    for m in range(ctx['bands']):
        if m in (n, g):
            continue
        wt = dict(w1=(eps[m][()]-eps[n][()])/D, w2=(eps[g][()]-eps[m][()])/D)[w]
        out = out+wt*tri(ctx, n, g, m, i, h, j).imag if w == 'w2' else out+wt*(2*tri(ctx, n, g, m, i, h, j).imag-tri(ctx, n, g, m, i, j, h).imag)
    return out


def D1(ctx, n, g, i, j, h):
    """Frozen pair columns with Re[Xi^{ng}_{i,hj}] -> Gamma^{ng}_{i,hj} - 1/2 Re[T^{ng}_{h,ji} + T^{ng}_{j,hi}]."""
    def f(i, j, h):
        dg = E(ctx, mi.derivative(mi.two_state('g_ab', n, g, (j, i)), (h,))).real
        rexi = Gam(ctx, n, g, i, h, j)-.5*(RT(ctx, n, g, h, j, i)+RT(ctx, n, g, j, h, i))
        return -dg+vel(ctx, n, g, i, j, h)+4*rexi+2*thirds(ctx, n, g, i, j, h, 'w1')+2*thirds(ctx, n, g, i, j, h, 'w2')
    return sym(f, i, j, h)


def D2(ctx, occ, i, j, h):
    n_b = ctx['bands']
    pairs = [(a, b) for a in occ for b in range(n_b) if b not in occ]

    def f(i, j, h):
        tot = 0
        for a, b in pairs:
            rexi = Gam(ctx, a, b, i, h, j)-.5*(RT(ctx, a, b, h, j, i)+RT(ctx, a, b, j, h, i))
            eps = ctx['eps']
            w1 = lambda m: (eps[m][()]-eps[a][()])/(eps[b][()]-eps[a][()])
            trip = sum(w1(m)*(tri(ctx, a, b, m, i, h, j).imag-tri(ctx, a, b, m, i, j, h).imag)
                       for m in range(n_b) if m not in (a, b))
            tot = tot+vel(ctx, a, b, i, j, h)+4*rexi+2*trip          # frozen band-summed: +2 and -2 on the w1 triples
        tot = tot+2*sum(E(ctx, mi.single('Gamma', a, (i, j, h))).real for a in occ)
        for a, b in itertools.combinations(occ, 2):
            tot = tot+4*(Gam(ctx, a, b, i, j, h)-.5*(RT(ctx, a, b, j, h, i)+RT(ctx, a, b, h, j, i)))
        return tot
    return sym(f, i, j, h)


def third_torsion(ctx, n, g, i, j, h):
    eps = ctx['eps']
    D = eps[g][()]-eps[n][()]
    out = 0
    for m in range(ctx['bands']):
        if m in (n, g):
            continue
        res = lambda x, y, z: (-1j*(tri(ctx, n, g, m, x, y, z)-tri(ctx, n, g, m, x, z, y))).real
        out = out+(eps[m][()]-eps[n][()])/D*(res(i, h, j)+res(j, h, i))
    return out


def second_trace(ctx, n, g, i, j, h):
    w = lambda x, y, z: E(ctx, [(1, ((n, ()), (g, (x,)), (g, (y,)), (n, (z,))))]).real
    return w(i, h, j)+w(j, h, i)


def S1(ctx, n, g, i, j, h, contorsion=False, trace=True):
    gam = Gam(ctx, n, g, i, j, h)+Gam(ctx, n, g, j, i, h)
    tor = -(RK(ctx, n, g, h, i, j)+RK(ctx, n, g, h, j, i)) if contorsion else RT(ctx, n, g, i, j, h)+RT(ctx, n, g, j, i, h)
    out = gam+sym(lambda a, b, c: vel(ctx, n, g, a, b, c), i, j, h)+tor+third_torsion(ctx, n, g, i, j, h)
    return out+(second_trace(ctx, n, g, i, j, h) if trace else 0)


def S2(ctx, occ, i, j, h, contorsion=False):
    n_b = ctx['bands']
    out = sum(S1(ctx, a, b, i, j, h, contorsion, trace=False) for a in occ for b in range(n_b) if b not in occ)
    for a, b in itertools.combinations(occ, 2):
        out = out+(-(RK(ctx, a, b, h, i, j)+RK(ctx, a, b, h, j, i)) if contorsion else RT(ctx, a, b, i, j, h)+RT(ctx, a, b, j, i, h))
    return out


def main():
    acc = {}

    def add(key, f, y):
        a = acc.setdefault(key, [0., 0.])
        a[0] += float(np.sum((f-y)**2)); a[1] += float(np.sum(y**2))
    for case, p in models(('development', 'development_n5', 'development_3b', 'two_band')).items():
        ctx = model_ctx(p, GRID)
        n, d = p['bands'], p['dimension']
        tag = f'n = {n}'
        for i, j, h in itertools.product(range(d), repeat=3):
            for a, b in itertools.permutations(range(n), 2):
                ref = predict_pair(ctx, 'order q^1 pair inv_w2', a, b, (i, j, h))
                add(f'D1 pair, direct substitution, {tag}', D1(ctx, a, b, i, j, h), ref)
                add(f'S1 pair, simplified (torsion), {tag}', S1(ctx, a, b, i, j, h), ref)
                add(f'K1 pair, simplified (contorsion), {tag}', S1(ctx, a, b, i, j, h, contorsion=True), ref)
            for occ in occupations(n, M5_SIZES[n]):
                ref = predict_summed(ctx, 'order q^1 summed oriented inv', occ, (i, j, h))
                add(f'D2 band-summed, direct substitution, {tag}', D2(ctx, occ, i, j, h), ref)
                add(f'S2 band-summed, simplified (torsion), {tag}', S2(ctx, occ, i, j, h), ref)
                add(f'K2 band-summed, simplified (contorsion), {tag}', S2(ctx, occ, i, j, h, contorsion=True), ref)
        mi.clear_cache(ctx)
    out = {k: float(np.sqrt(v[0]/v[1])) for k, v in sorted(acc.items())}
    for k, v in out.items():
        print(f'{v:.1e}  {k}')
    write(HERE/'results'/'decomposed_forms.json', dict(relative_difference_to_frozen_formula=out, settings=dict(grid=GRID)))


if __name__ == '__main__':
    main()
