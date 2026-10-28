"""Phase 3b task T1: verify the identities I0-I12 of addendum M7 (conventions v10, Section 3) in repository code.

python t1_identities.py   (from this folder) -> results/t1_identities.json

Exact jets (multiband_jets, order 3) and the trace expressions of geometry/multistate_invariants. Gauge-invariant
products of interband connections come from multistate_forms.cycle. Error measure, per identity and model:
||LHS - RHS|| / max(||LHS||, ||RHS||, floor) over every point, component and band choice; the floor is the
norm of a reference object of the same order (stated per identity), so identities whose sides vanish
(e.g. torsion for n = 2) are measured against that scale. Maximum over models per (dimension, n).

Covariant derivative (I0, I1, covariant form of Xi): at 2 random points per model of one model per
(dimension, n), 60-digit mpmath. Eigenvectors in a smooth gauge (phase of the largest component at the
base point fixed real positive on the stencil); A^{ab}_j = i<a|d_jH|b>/(eps^b - eps^a) for a != b,
A^{aa}_j = i<a|d_ja> by a central difference of the gauge-fixed vector; d_iA^{ab}_j by central differences,
step 1e-15 (truncation ~1e-30). Gauge covariance uses a second smooth gauge e^{i phi^a[k]}.

Data: development models of 3a and 3b (n = 3, 4, 5; 2D and 3D), two-band PHU_T1-T4 (2D, n = 2) and two
seeded 3D n = 2 models generated here (seed 20261110; identity checks only). Grids 2D N = 6, 3D N = 4.
"""
import itertools
import numpy as np
import mpmath as mp
from common import HERE, models, build, grid, write
from multiband_model import random_parameters
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import multistate_forms as ms, multistate_invariants as mi

GRID = {2: 6, 3: 4}
MP_DPS, MP_STEP, MP_POINTS = 60, mp.mpf('1e-15'), 2


def comps(d, r):
    return list(itertools.product(range(d), repeat=r))


class Collector:
    """Accumulates LHS, RHS and floor norms per identity for one model."""
    def __init__(self):
        self.data = {}

    def add(self, name, lhs, rhs, floor=0., diff=None):
        """diff (optional): LHS - RHS computed before rounding (60-digit checks)."""
        e = self.data.setdefault(name, [0., 0., 0., 0.])
        e[0] += float(np.sum(np.abs(np.asarray(lhs)-np.asarray(rhs) if diff is None else np.asarray(diff))**2))
        e[1] += float(np.sum(np.abs(lhs)**2))
        e[2] += float(np.sum(np.abs(rhs)**2))
        e[3] += float(np.sum(np.abs(floor)**2))

    def result(self):
        return {k: np.sqrt(v[0])/max(np.sqrt(v[1]), np.sqrt(v[2]), np.sqrt(v[3]), 1e-300) for k, v in self.data.items()}


def ev(ctx, expr):
    return mi.evaluate(ctx, expr)


def two(ctx, name, a, b, idx):
    return ev(ctx, mi.two_state(name, a, b, idx))


def check_model(p):
    d, n = p['dimension'], p['bands']
    model = build(p)
    ctx = model_band_jets(model, grid(GRID[d], d).reshape(-1, d), 3)
    e = [ctx['eps'][b][()] for b in range(n)]
    c = Collector()
    pairs = list(itertools.permutations(range(n), 2))
    for a, b in pairs:
        lam = ms.others(ctx, a, b)
        for x, i, j in comps(d, 3):
            C = two(ctx, 'C_ab', a, b, (x, i, j))
            Tor = two(ctx, 'Torsion_ab', a, b, (x, i, j))
            # I2 band exchange
            c.add('I2 C^{ba} = (C^{ab})*', two(ctx, 'C_ab', b, a, (x, i, j)), np.conj(C))
            c.add('I2 Xi^{ba} = (Xi^{ab})*', two(ctx, 'Xi_ab', b, a, (x, i, j)), np.conj(two(ctx, 'Xi_ab', a, b, (x, i, j))))
            c.add('I2 Torsion^{ba} = (Torsion^{ab})*', two(ctx, 'Torsion_ab', b, a, (x, i, j)), np.conj(Tor), C)
            # I3 torsion is three-state
            rhs = sum(-1j*(ms.cycle(ctx, (b, a, l, ), (x, i, j))-ms.cycle(ctx, (b, a, l), (x, j, i))) for l in lam) if lam else 0*C
            c.add('I3 torsion = three-state sum', Tor, rhs, C)
            # I11 third-band resolution
            rhs = sum(ev(ctx, mi.three_state('torsion_resolved', a, b, l, (x, i, j))) for l in lam) if lam else 0*C
            c.add('I11 torsion = sum of resolved triples', Tor, rhs, C)
            # I4 compatibility
            c.add('I4 compatibility', ev(ctx, mi.derivative(mi.two_state('Q2_ab', a, b, (x, j)), (i,))),
                  C+np.conj(two(ctx, 'C_ab', a, b, (j, i, x))))
            # I5 real and imaginary parts of Xi
            S = two(ctx, 'Torsion_ab', a, b, (i, j, x))+two(ctx, 'Torsion_ab', a, b, (j, i, x))
            Xi = two(ctx, 'Xi_ab', a, b, (x, i, j))
            c.add('I5 Re[Xi]', Xi.real, two(ctx, 'Gamma_ab', a, b, (x, i, j)).real-.5*S.real)
            c.add('I5 Im[Xi]', Xi.imag, (two(ctx, 'T_ab', a, b, (x, i, j))+.5*two(ctx, 'Gamma_tilde_ab', a, b, (x, i, j))).real
                  + S.imag/6, C)
            # T^{ab} = six-ordering average of Im[C^{ab}]
            six = sum(two(ctx, 'C_ab', a, b, q).imag for q in itertools.permutations((x, i, j)))/6
            c.add('T^{ab} = six-ordering average of Im[C]', two(ctx, 'T_ab', a, b, (x, i, j)).real, six, C)
            # I6 symmetric combination (here h = x)
            lhs = (two(ctx, 'Xi_ab', a, b, (i, j, x))+two(ctx, 'Xi_ab', a, b, (j, i, x))).real
            rhs = ev(ctx, mi.derivative(mi.two_state('g_ab', a, b, (i, j)), (x,))).real+.5*S.real
            c.add('I6 symmetric combination', lhs, rhs, C)
            # I12 contorsion
            K = two(ctx, 'Contorsion_ab', a, b, (x, i, j))
            G = two(ctx, 'Gamma_ab', a, b, (x, i, j)).real
            rhs = G+1j*(two(ctx, 'T_ab', a, b, (x, i, j))+.5*two(ctx, 'Gamma_tilde_ab', a, b, (x, i, j))).real+K
            c.add('I12 C = Gamma + i(T + Gamma_tilde/2) + K', C, rhs)
            c.add('I12 Re[K] = Re[C] - Gamma', K.real, C.real-G, C)
            c.add('I12 Re[K_{h,ij} + K_{h,ji}] = -Re[Torsion_{i,jh} + Torsion_{j,ih}]',
                  (K+two(ctx, 'Contorsion_ab', a, b, (x, j, i))).real, -S.real, C)
            c.add('I12 K^{ba} = (K^{ab})*', two(ctx, 'Contorsion_ab', b, a, (x, i, j)), np.conj(K), C)
            c.add('I12 K has no totally symmetric part',
                  sum(two(ctx, 'Contorsion_ab', a, b, q) for q in itertools.permutations((x, i, j)))/6, 0*C, C)
            # I9 energy-weighted band sum, velocity form
            rhs = sum((e[l]-e[a])*ms.cycle(ctx, (a, b, l), (x, i, j)) for l in lam) if lam else 0*C
            c.add('I9 energy-weighted band sum', ev(ctx, mi.h_inserted('I9_trace', a, b, (x, i, j))), rhs,
                  (e[b]-e[a])*C)
            if n == 2:
                c.add('I5 n = 2: Re[Xi] = Gamma^{ab}', Xi.real, G, C)
                c.add('I5 n = 2: T^{ab} = (T^a - T^b)/2', two(ctx, 'T_ab', a, b, (x, i, j)).real,
                      .5*(ev(ctx, mi.single('T', a, (x, i, j)))-ev(ctx, mi.single('T', b, (x, i, j)))).real, C)
        for i, j in comps(d, 2):
            Q = two(ctx, 'Q2_ab', a, b, (i, j))
            c.add('I2 Q^{ba} = (Q^{ab})*', two(ctx, 'Q2_ab', b, a, (i, j)), np.conj(Q))
            c.add('Q^{ab} = g^{ab} - (i/2) Omega^{ab}', Q, two(ctx, 'g_ab', a, b, (i, j))-.5j*two(ctx, 'Omega_ab', a, b, (i, j)))
        if d == 3:
            for x, i, j in comps(d, 3):
                om = lambda p, q, r: ev(ctx, mi.derivative(mi.two_state('Omega_ab', a, b, (q, r)), (p,)))
                lhs = om(x, i, j)+om(i, j, x)+om(j, x, i)
                rhs = -2*(two(ctx, 'Torsion_ab', b, a, (x, i, j))+two(ctx, 'Torsion_ab', b, a, (i, j, x))
                          + two(ctx, 'Torsion_ab', b, a, (j, x, i))).imag
                c.add('I10 two-state Bianchi identity', lhs, rhs, two(ctx, 'C_ab', a, b, (x, i, j)))
    for a in range(n):
        rest = [b for b in range(n) if b != a]
        for x, i, j in comps(d, 3):
            lhs = sum(two(ctx, 'C_ab', b, a, (x, i, j)) for b in rest)
            extra = sum(ms.cycle(ctx, (a, b, l), (x, i, j)) for b in rest for l in ms.others(ctx, a, b))
            c.add('I7 connection sum rule', lhs, -ev(ctx, mi.single('Q3', a, (x, i, j)))-1j*extra)
            c.add('I7 Christoffel band sum', sum(two(ctx, 'Gamma_ab', b, a, (x, i, j)) for b in rest).real,
                  -ev(ctx, mi.single('Gamma', a, (x, i, j))).real)
        for i, j in comps(d, 2):
            c.add('I7 Q band sum', sum(two(ctx, 'Q2_ab', b, a, (i, j)) for b in rest), -ev(ctx, mi.single('Q2', a, (i, j))))
            c.add('I10 sum_{g != n} Omega^{ng} = Omega^n', sum(two(ctx, 'Omega_ab', a, b, (i, j)) for b in rest),
                  ev(ctx, mi.single('Omega', a, (i, j))))
    # I8 partition identity: every split of all bands into two nonempty groups A, B
    if n >= 3:
        for size in range(1, n):
            for A in itertools.combinations(range(n), size):
                B = [b for b in range(n) if b not in A]
                for i, j, h in comps(d, 3):
                    word = lambda al, be, p, q, r: ev(ctx, [(1, ((be, ()), (al, (p,)), (al, (q,)), (be, (r,))))])
                    lhs = sum((word(al, be, i, j, h)+word(al, be, j, i, h)).real for al in A for be in B)
                    rhs = -sum((two(ctx, 'Torsion_ab', al, al2, (i, j, h))+two(ctx, 'Torsion_ab', al, al2, (j, i, h))).real
                               for al, al2 in itertools.combinations(A, 2)) if len(A) > 1 else 0*lhs
                    c.add('I8 partition identity' + (' (non-adjacent splits)' if max(A)-min(A)+1 != len(A) else ''),
                          lhs, rhs, two(ctx, 'C_ab', A[0], B[0], (i, j, h)))
    return c.result()

# --- covariant derivative in 60-digit arithmetic ---------------------------------------------------


def mp_h(terms, k, axes=()):
    nb = terms[0][1].shape[0]
    h = mp.zeros(nb, nb)
    for nu, m in terms:
        f = mp.expj(sum(mp.mpf(int(a))*x for a, x in zip(nu, k)))
        for a in axes:
            f *= 1j*int(nu[a])
        if f == 0:
            continue
        for r in range(nb):
            for s in range(nb):
                h[r, s] += f*mp.mpc(m[r, s].real, m[r, s].imag)
    return h


class Gauge:
    """Smooth gauge near a base point: the largest component of each eigenvector at the base point is real positive,
    then multiplied by exp(i phi^alpha[k]) for a smooth phase phi (zero for the reference gauge)."""
    def __init__(self, terms, k0, phase=None):
        self.terms, self.phase = terms, phase
        _, u = mp.eighe(mp_h(terms, k0))
        nb = u.rows
        self.ref = [max(range(nb), key=lambda r: abs(u[r, b])) for b in range(nb)]

    def vectors(self, k):
        e, u = mp.eighe(mp_h(self.terms, k))
        nb = u.rows
        out = []
        for b in range(nb):
            v = [u[r, b] for r in range(nb)]
            ph = abs(v[self.ref[b]])/v[self.ref[b]]
            if self.phase is not None:
                ph *= mp.expj(self.phase(b, k))
            out.append([x*ph for x in v])
        return [e[b] for b in range(nb)], out


def bra_ket(u, m, v):
    return sum(mp.conj(u[r])*m[r, s]*v[s] for r in range(len(u)) for s in range(len(v)))


def shifted(k, axis, t):
    k = list(k)
    k[axis] += t
    return k


def connections(gauge, k):
    """A^{ab}_j at k for all a, b, j (interband from d_jH, intraband by a central difference)."""
    e, u = gauge.vectors(k)
    nb, d = len(e), len(k)
    A = {}
    for j in range(d):
        hj = mp_h(gauge.terms, k, (j,))
        _, up = gauge.vectors(shifted(k, j, MP_STEP))
        _, um = gauge.vectors(shifted(k, j, -MP_STEP))
        for a in range(nb):
            for b in range(nb):
                if a == b:
                    dv = [(x-y)/(2*MP_STEP) for x, y in zip(up[a], um[a])]
                    A[a, b, j] = 1j*sum(mp.conj(x)*y for x, y in zip(u[a], dv))
                else:
                    A[a, b, j] = 1j*bra_ket(u[a], hj, u[b])/(e[b]-e[a])
    return A


def nabla(gauge, k):
    """nabla_iA^{ab}_j for a != b, and A at k."""
    A = connections(gauge, k)
    d = len(k)
    nb = int(round((len(A)/d)**.5))
    Ap = [connections(gauge, shifted(k, i, MP_STEP)) for i in range(d)]
    Am = [connections(gauge, shifted(k, i, -MP_STEP)) for i in range(d)]
    N = {}
    for a, b in itertools.permutations(range(nb), 2):
        for i in range(d):
            for j in range(d):
                dA = (Ap[i][a, b, j]-Am[i][a, b, j])/(2*MP_STEP)
                N[a, b, i, j] = dA-1j*(A[a, a, i]-A[b, b, i])*A[a, b, j]
    return A, N, Ap, Am


def mp_checks(p, rng):
    mp.mp.dps = MP_DPS
    d, n = p['dimension'], p['bands']
    model = build(p)
    terms = model.terms
    out = Collector()
    for _ in range(MP_POINTS):
        k0 = rng.uniform(-np.pi, np.pi, d)
        ctx = model_band_jets(model, k0[None, :], 3)
        k = [mp.mpf(float(x)) for x in k0]
        g1 = Gauge(terms, k)
        coeffs = rng.normal(size=(n, d, 2))
        phi = lambda b, kk: sum(coeffs[b, t, 0]*mp.sin(kk[t])+coeffs[b, t, 1]*mp.cos(kk[t]) for t in range(d))
        g2 = Gauge(terms, k, phi)
        A, N, Ap, Am = nabla(g1, k)
        A2, N2, _, _ = nabla(g2, k)
        c = lambda z: complex(z)
        for a, b in itertools.permutations(range(n), 2):
            lam = [l for l in range(n) if l not in (a, b)]
            dphase = mp.expj(phi(b, k)-phi(a, k))
            for x, i, j in comps(d, 3):
                Cv = complex(two(ctx, 'C_ab', a, b, (x, i, j))[0])
                out.add('I1 covariant form C = -A^{ba}_a nabla_iA^{ab}_j', c(-A[b, a, x]*N[a, b, i, j]), Cv)
                Xi = complex(two(ctx, 'Xi_ab', a, b, (x, i, j))[0])
                out.add('Xi covariant form', c(-A[b, a, x]*(N[a, b, i, j]+N[a, b, j, i])/2), Xi)
            for i, j in comps(d, 2):
                pair = lambda name, l, r, f=0.: out.add(name, c(l), c(r), f, diff=c(l-r))
                pair('I0 gauge covariance', N2[a, b, i, j], dphase*N[a, b, i, j])
                pair('I0 conjugation (nabla_iA^{ab}_j)* = nabla_iA^{ba}_j', mp.conj(N[a, b, i, j]), N[b, a, i, j])
                curl = 1j*sum((A[a, l, i]*A[l, b, j]-A[a, l, j]*A[l, b, i] for l in lam), mp.mpc(0))
                pair('I0 curl', N[a, b, i, j]-N[a, b, j, i], curl, c(N[a, b, i, j]))
                for x in range(d):
                    lhs = (Ap[i][b, a, x]*Ap[i][a, b, j]-Am[i][b, a, x]*Am[i][a, b, j])/(2*MP_STEP)
                    pair('I0 product rule', lhs, N[b, a, i, x]*A[a, b, j]+A[b, a, x]*N[a, b, i, j])
    return out.result()


def model_sets():
    sets = models(('development', 'development_n5', 'development_3b', 'two_band'))
    rng = np.random.default_rng(20261110)
    for r in range(2):
        p = random_parameters(rng, 2, 3, 1.25, 0.25)
        sets[f'T1_3D_n2_seed{r}'] = dict(p, case_id=f'T1_3D_n2_seed{r}')
    return sets


def main():
    rng = np.random.default_rng(20261111)
    per_model, mp_models = {}, {}
    done_mp = set()
    for case, p in model_sets().items():
        d, n = p['dimension'], p['bands']
        per_model[case] = dict(d=d, n=n, errors=check_model(p))
        if (d, n) not in done_mp:
            done_mp.add((d, n))
            mp_models[case] = dict(d=d, n=n, errors=mp_checks(p, rng))
        print(case, d, n, f"{max(per_model[case]['errors'].values()):.1e}", flush=True)
    summary = {}
    for src in (per_model, mp_models):
        for case, r in src.items():
            for name, err in r['errors'].items():
                key = f"{r['d']}D n = {r['n']}"
                s = summary.setdefault(name, {})
                s[key] = max(s.get(key, 0.), err)
    write(HERE/'results'/'t1_identities.json', dict(
        summary=summary, worst={k: max(v.values()) for k, v in summary.items()}, per_model=per_model,
        mp=mp_models, settings=dict(grid=GRID, mp_dps=MP_DPS, mp_step=str(MP_STEP), mp_points=MP_POINTS,
                                   seeded_3d_n2=20261110)))
    for k, v in summary.items():
        print(f'{max(v.values()):.1e}  {k}')


if __name__ == '__main__':
    main()
