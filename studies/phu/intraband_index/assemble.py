"""Phase 2b Task D: the intraband conductivity integrand from the fitted C1-C3, checked pointwise against exact Kubo.

python assemble.py   (from this folder; development models only; writes results/assembly_check.json)

Assembly (Background of the Phase 2b specification, Section 3; v_m = v^V_m; q = t n with |n| = 1, so
q^h d_h = t d_n and q^kq^lq^m d_k d_l v_m = t^3 d_n^3 eps^V):
  order 1/q:  (-i) d_n( v_i v_j/(v.n)^2 )
  order q^0:  (-i) d_n( C1(n)/(v.n)^2 )
  order q^1:  (-i) [ d_n( C2(n)/(v.n)^2 - d_n^3 eps^V v_i v_j/(12 (v.n)^3) ) + 1/24 d_n^3( v_i v_j/(v.n)^2 ) ]
  order q^2:  (-i) [ d_n( C3(n)/(v.n)^2 - d_n^3 eps^V C1(n)/(12 (v.n)^3) ) + 1/24 d_n^3( C1(n)/(v.n)^2 ) ]
with Cr(n) = Cr_{ij,h..} n^h.. from the frozen predictors (results/selection_freeze_C<r>.json).
Derivatives along n are exact: every factor (energy jets, forms) is expanded as a Taylor series in s at
k + s n from exact projector jets (hermitian_form with extra derivative indices) and the model's scalar
jets, and combined by series arithmetic; d_n^m X = m! x (coefficient of s^m). The column contraction
with n is the full sum over the dummy axes (independent of the h-symmetrization code of the library).

Exact reference: qgeom.observables.intraband_index.integrand_laurent (Rayleigh-Schroedinger series of
the literal integrand along n). Mask: |v.n| < 5% of its median over the grid. Error measures per model
and order: relative L2 over unmasked points and all ij; and the largest pointwise |assembled - exact|
divided by the RMS of the exact coefficient (unmasked). Also checked: the t^-2 coefficient vanishes,
and Cr(n) from the predictors equals the exact label contracted with n.
"""
import itertools
import math
import numpy as np
from qgeom.geometry.hermitian_forms import hermitian_form
from qgeom.geometry.index_library import generate_index_library, _flat, groups
import qgeom.observables.intraband_index as ii
from common import HERE, models, TwoEnergyModel, grid, read, write
from labels import jet_context, correlator_coefficients, contract

ORDER = 3                        # Taylor order in s of every factor
GRID = {2: 32, 3: 10}
DIRECTIONS = {2: dict(x=(1., 0.), y=(0., 1.), generic=(np.cos(0.7), np.sin(0.7))),
              3: dict(x=(1., 0., 0.), y=(0., 1., 0.), generic=tuple(np.array([0.6, -0.48, 0.64])/np.linalg.norm([0.6, -0.48, 0.64])))}
MASK = 0.05


class Series:
    """Truncated Taylor series in s: coefficients c[0..ORDER] (arrays over points)."""

    def __init__(self, c):
        self.c = list(c)

    def __add__(self, o):
        o = o if isinstance(o, Series) else Series([o]+[0]*ORDER)
        return Series([a+b for a, b in zip(self.c, o.c)])
    __radd__ = __add__

    def __sub__(self, o):
        return self+(-1)*o

    def __mul__(self, o):
        if not isinstance(o, Series):
            return Series([a*o for a in self.c])
        return Series([sum(self.c[i]*o.c[m-i] for i in range(m+1)) for m in range(ORDER+1)])
    __rmul__ = __mul__

    def reciprocal(self):
        out = [1/self.c[0]]
        for m in range(1, ORDER+1):
            out.append(-sum(self.c[i]*out[m-i] for i in range(1, m+1))/self.c[0])
        return Series(out)

    def derivative(self, m):
        """d_n^m at s = 0."""
        return math.factorial(m)*self.c[m]

    def shift(self):
        """Series of d/ds (one order lost; padded with zero)."""
        return Series([(m+1)*self.c[m+1] for m in range(ORDER)]+[0*self.c[0]])


def directional(f, n, d):
    """Series of f(derivative multi-index) along n: coefficient m = sum_{|beta| = m} n^beta/beta! f(beta)."""
    out = []
    for m in range(ORDER+1):
        total = 0
        for beta in itertools.combinations_with_replacement(range(d), m):
            w = math.prod(n[a] for a in beta)/math.prod(math.factorial(beta.count(a)) for a in set(beta))
            if w:
                total = total+w*f(beta)
        out.append(total)
    return Series(out)


class SeriesContext:
    def __init__(self, model, k, n):
        self.model, self.k, self.n, self.d = model, k, np.asarray(n), model.dimension
        self.P = model.projector_jets(k, 3+ORDER)          # forms in C1-C3 need d^3P; ORDER more derivatives
        self.cache = {}

    def factor(self, factor, values):
        key = (factor, values)
        if key not in self.cache:
            kind, dd = factor
            if kind == 'Delta':
                f = lambda b: self.model.delta(self.k, tuple(sorted(values+b)))
            elif kind == 'epsV':
                f = lambda b: self.model.eps_v(self.k, tuple(sorted(values+b)))
            else:
                der, idx = values[:dd], values[dd:]
                f = lambda b: hermitian_form(kind, self.P, idx, tuple(sorted(der+b)))
            self.cache[key] = directional(f, self.n, self.d)
        return self.cache[key]

    def eps(self, order):
        """Series of d_n^order eps^V at k + s n."""
        def f(b):
            return sum(math.prod(self.n[a] for a in extra)*self.model.eps_v(self.k, tuple(sorted(extra+b)))
                       for extra in itertools.product(range(self.d), repeat=order))
        return directional(f, self.n, self.d)


def pattern_series(column, sc, i, j):
    """Series of pattern(i, j) contracted with n on every dummy slot."""
    factors, labels = _flat(column.pattern)
    total = 0
    for axes in itertools.product(range(sc.d), repeat=labels.count('h')):
        w = math.prod(sc.n[a] for a in axes)
        if not w:
            continue
        it = iter(axes)
        values = [i if c == 'i' else j if c == 'j' else next(it) for c in labels]
        pos, prod = 0, 1.
        for f in factors:
            size = sum(s for s, _ in groups(f))
            prod = sc.factor(f, tuple(values[pos:pos+size]))*prod
            pos += size
        total = total+w*prod
    return total


def predictor_series(r, sc, i, j):
    """Series of Cr(n) for the frozen predictor (times i for odd r)."""
    freeze = read(HERE/'results'/f'selection_freeze_C{r}.json')
    pool = {c.code: c for c in generate_index_library(r)}
    total = 0
    for idx in freeze['support']:
        column = pool[freeze['codes'][idx]]
        s = 1 if column.parity == 'sym' else -1
        total = total+freeze['beta'][idx]*0.5*(pattern_series(column, sc, i, j)+s*pattern_series(column, sc, j, i))
    return total*(1j if r % 2 else 1)


def assembled(sc, i, j):
    vn = sc.eps(1)
    v3 = sc.eps(3)
    vi, vj = sc.factor(('epsV', 1), (i,)), sc.factor(('epsV', 1), (j,))
    inv2 = (vn*vn).reciprocal()
    inv3 = (vn*vn*vn).reciprocal()
    c = {r: predictor_series(r, sc, i, j) for r in (1, 2, 3)}
    vv = vi*vj
    return {-1: -1j*(vv*inv2).derivative(1),
            0: -1j*(c[1]*inv2).derivative(1),
            1: -1j*((c[2]*inv2-(1/12)*v3*vv*inv3).derivative(1)+(1/24)*(vv*inv2).derivative(3)),
            2: -1j*((c[3]*inv2-(1/12)*v3*c[1]*inv3).derivative(1)+(1/24)*(c[1]*inv2).derivative(3))}, c


def check_model(p):
    d = p['dimension']
    model = TwoEnergyModel(p)
    k = grid(GRID[d], d).reshape(-1, d)
    ctx = jet_context(model, k, order=3)
    labels = correlator_coefficients(ctx, order=3, centred=True)
    out = {}
    for dname, n in DIRECTIONS[d].items():
        n = np.asarray(n)
        exact = ii.integrand_laurent(model, k, n, max_power=2)
        sc = SeriesContext(model, k, n)
        vn = np.abs(sc.eps(1).c[0])
        mask = vn >= MASK*np.median(vn)
        rec = dict(masked_fraction=float(1-mask.mean()), orders={}, c_vs_label={})
        num = {p_: 0. for p_ in range(-1, 3)}
        den = {p_: 0. for p_ in range(-1, 3)}
        worst = {p_: 0. for p_ in range(-1, 3)}
        rms = {p_: np.sqrt(np.mean(np.abs(exact[p_][mask])**2)) for p_ in range(-1, 3)}
        cnum = {r: 0. for r in (1, 2, 3)}
        cden = {r: 0. for r in (1, 2, 3)}
        for i, j in itertools.product(range(d), repeat=2):
            a, c = assembled(sc, i, j)
            for p_ in range(-1, 3):
                diff = (a[p_]-exact[p_][:, i, j])[mask]
                num[p_] += np.sum(np.abs(diff)**2)
                den[p_] += np.sum(np.abs(exact[p_][:, i, j][mask])**2)
                worst[p_] = max(worst[p_], float(np.abs(diff).max()/rms[p_]))
            for r in (1, 2, 3):
                lab = contract(labels[r], n, r)[:, i, j]
                cnum[r] += np.sum(np.abs(c[r].c[0]-lab)**2)
                cden[r] += np.sum(np.abs(lab)**2)
        for p_ in range(-1, 3):
            rec['orders'][str(p_)] = dict(relative_l2=float(np.sqrt(num[p_]/den[p_])), max_pointwise_over_rms=worst[p_],
                                          exact_rms=float(rms[p_]))
        rec['t_minus2_over_t_minus1'] = float(np.sqrt(np.mean(np.abs(exact[-2][mask])**2))/rms[-1])
        rec['c_vs_label'] = {str(r): float(np.sqrt(cnum[r]/cden[r])) for r in (1, 2, 3)}
        out[dname] = rec
        print(p['case_id'], dname, f"mask {rec['masked_fraction']:.3f}",
              {o: f"{v['relative_l2']:.1e}/{v['max_pointwise_over_rms']:.1e}" for o, v in rec['orders'].items()},
              'C', {r: f'{v:.0e}' for r, v in rec['c_vs_label'].items()}, f"t^-2 {rec['t_minus2_over_t_minus1']:.0e}", flush=True)
    return out


def main():
    out = dict(models={})
    for which in ('development_2d', 'development_3d'):
        for cid, p in models(which).items():
            out['models'][cid] = check_model(p)
            write(HERE/'results'/'assembly_check.json', out)
    summary = {}
    for o in ('-1', '0', '1', '2'):
        summary[o] = dict(relative_l2=max(r[dn]['orders'][o]['relative_l2'] for r in out['models'].values() for dn in r),
                          max_pointwise_over_rms=max(r[dn]['orders'][o]['max_pointwise_over_rms'] for r in out['models'].values() for dn in r))
    summary['masked_fraction_range'] = [min(r[dn]['masked_fraction'] for r in out['models'].values() for dn in r),
                                        max(r[dn]['masked_fraction'] for r in out['models'].values() for dn in r)]
    summary['t_minus2'] = max(r[dn]['t_minus2_over_t_minus1'] for r in out['models'].values() for dn in r)
    summary['c_vs_label'] = {c: max(r[dn]['c_vs_label'][c] for r in out['models'].values() for dn in r) for c in ('1', '2', '3')}
    out['summary_max_over_models_and_directions'] = summary
    write(HERE/'results'/'assembly_check.json', out)
    print(summary)


if __name__ == '__main__':
    main()
