"""Phase 4a Task A: the dipole-loop layer (geometry/dipole_loops.py) and the identities J1-J8 of conventions v12, Section 3b.

python loops_checks.py [quick]   (from this folder) -> results/loops_checks.json

Three routes, every (dimension, n) with n = 3, 4, 5, 6 in 2D and 3D:
1. Projector traces in double precision on small grids (2D N = 6, 3D N = 4), every ordered band choice and every
   component (development models, at most 3 per (dimension, n)):
   - random-phase gauge test of every loop and covariant form;
   - loop4 equals the 5-factor trace Tr[P^a d_xP^b d_iP^l d_kP^m d_wP^a] (band selection);
   - J5 in projector form: A_nab2A(x = b, y = a) - A_nab2A(x = a, y = b) = i(Omega^a_ab - Omega^b_ab) Q^{ab}_ij;
   - J8 closed by A^{ab}_x A^{bl}_i (an invariant form): sum_{mu not in {l, a}} (loop4(a, b, l, mu; x, i, k, w) - (k <-> w))
     = -i (loop3_d(a, b, l; x, i, k, w) - (k <-> w)), with loop3_d(x, i, y, k) = A^{ab}_x A^{bl}_i nabla_y A^{la}_k;
     reported with the sum and per fourth band mu (relative size of each term).
2. Independent smooth-gauge route (90-digit mpmath, step 1e-20 for every central difference; truncation ~1e-40,
   rounding ~1e-30 after three nested differences), 2 random points of one model per (dimension, n):
   A^{ab}_j = i<a|d_jH|b>/(eps^b - eps^a) (a != b), A^{aa}_j = i<a|d_ja> (central difference of the gauge-fixed
   vector), nabla_iA^{ab}_j and nabla_y nabla_x A^{ab}_j by central differences of the gauge-fixed objects.
   Single-state Q^a_xy = sum_{c != a} A^{ac}_x A^{ca}_y and Omega^a_xy = i(Q^a_xy - Q^a_yx) from the same route.
   J1-J4, J6, J7: the double-precision trace against the 90-digit covariant side. J5 and J8: entirely in 90 digits
   (gauge-covariant sides), so the error is at the 1e-30 level.
3. Two-point expansion: W^{ab}_ij[k + t u, k + t v] in 40-digit arithmetic at t = m 1e-3, m = -4 ... 4, with
   e^{ba}_i = i P^b d_iH P^a/(eps^a - eps^b) (gauge free); a degree-8 polynomial fit in t gives the coefficients of
   t^0, t^1, t^2, compared with the conventions formula evaluated from traces at k. Three random (u, v) per point.
Error measure: ||LHS - RHS|| / max(||LHS||, ||RHS||, floor), floor = the norm of a reference object of the same order.
"""
import itertools
import sys
import numpy as np
import mpmath as mp
from common import models, build, grid, write, HERE, MODEL_FILES, DEVELOPMENT
from qgeom.geometry.multiband_jets import model_band_jets, random_phases
from qgeom.geometry import multistate_invariants as mi, dipole_loops as dl

GRID = {2: 6, 3: 4}
QUICK = 'quick' in sys.argv
MP_DPS, MP_STEP, MP_POINTS = 90, mp.mpf('1e-20'), (1 if QUICK else 2)
EXP_DPS, EXP_H, EXP_M = 40, mp.mpf('1e-3'), 4


def comps(d, r):
    return list(itertools.product(range(d), repeat=r))


class Collector:
    def __init__(self):
        self.data, self.sizes = {}, {}

    def add(self, name, lhs, rhs, floor=0., diff=None):
        e = self.data.setdefault(name, [0., 0., 0., 0.])
        e[0] += float(np.sum(np.abs(np.asarray(lhs)-np.asarray(rhs) if diff is None else np.asarray(diff))**2))
        e[1] += float(np.sum(np.abs(lhs)**2))
        e[2] += float(np.sum(np.abs(rhs)**2))
        e[3] += float(np.sum(np.abs(floor)**2))

    def result(self):
        return {k: np.sqrt(v[0])/max(np.sqrt(v[1]), np.sqrt(v[2]), np.sqrt(v[3]), 1e-300) for k, v in self.data.items()}


ev = mi.evaluate
evp = dl.evaluate_poly


def sample_choices(rng, items, cap):
    items = list(items)
    if len(items) <= cap:
        return items
    return [items[r] for r in rng.choice(len(items), cap, replace=False)]


# --- route 1: projector traces ---------------------------------------------------------------------


def trace_checks(p, rng):
    d, n = p['dimension'], p['bands']
    model = build(p)
    k = grid(GRID[d], d).reshape(-1, d)
    ctx = model_band_jets(model, k, 3)
    ctx2 = model_band_jets(model, k, 3, vectors=random_phases(ctx['vectors'], rng))
    c = Collector()
    cap = 6 if QUICK else 24
    for a, b in itertools.permutations(range(n), 2):
        for x, i, y, j in sample_choices(rng, comps(d, 4), cap):
            for name, expr in (('loop2_dd', dl.loop2_dd(a, b, i, x, y, j)), ('loop2_d_d', dl.loop2_d_d(a, b, x, i, y, j))):
                v = ev(ctx, expr)
                c.add(f'gauge {name}', ev(ctx2, expr), v)
            for name, poly in (('A_nab2A', dl.A_nab2A(a, b, i, x, y, j)), ('nabA_nabA', dl.nabA_nabA(a, b, x, i, y, j))):
                c.add(f'gauge {name}', evp(ctx2, poly), evp(ctx, poly))
            # J5 in projector form
            lhs = evp(ctx, dl.A_nab2A(a, b, i, y, x, j))-evp(ctx, dl.A_nab2A(a, b, i, x, y, j))
            om = ev(ctx, mi.single('Omega', a, (x, y)))-ev(ctx, mi.single('Omega', b, (x, y)))
            rhs = 1j*om*ev(ctx, dl.Q_pair(a, b, i, j))
            c.add('J5 projector form (J3 antisymmetric part)', lhs, rhs, evp(ctx, dl.A_nab2A(a, b, i, x, y, j)))
    for a, b, l in itertools.permutations(range(n), 3):
        for x, i, y, kk in sample_choices(rng, comps(d, 4), cap):
            expr = dl.loop3_d(a, b, l, x, i, y, kk)
            c.add('gauge loop3_d', ev(ctx2, expr), ev(ctx, expr))
            # J8 closed by A^{ab}_x A^{bl}_i, indices k = y, w = kk
            terms = {m: ev(ctx, dl.loop4(a, b, l, m, x, i, y, kk))-ev(ctx, dl.loop4(a, b, l, m, x, i, kk, y))
                     for m in range(n) if m not in (l, a)}
            lhs = sum(terms.values())
            rhs = -1j*(ev(ctx, dl.loop3_d(a, b, l, x, i, y, kk))-ev(ctx, dl.loop3_d(a, b, l, x, i, kk, y)))
            c.add('J8 (closed by A^{ab}_x A^{bl}_i), band sum', lhs, rhs, ev(ctx, expr))
            for m, t in (terms.items() if y != kk else ()):
                c.sizes.setdefault('J8 ||single fourth-band term|| / ||band sum||', []).append(
                    float(np.linalg.norm(t)/max(np.linalg.norm(lhs), 1e-300)))
    for a, b, l, m in itertools.permutations(range(n), 4):
        for x, i, y, w in sample_choices(rng, comps(d, 4), cap):
            e4 = ev(ctx, dl.loop4(a, b, l, m, x, i, y, w))
            c.add('gauge loop4', ev(ctx2, dl.loop4(a, b, l, m, x, i, y, w)), e4)
            c.add('loop4 = 5-factor trace Tr[P^a d_xP^b d_iP^l d_kP^m d_wP^a]', ev(ctx, dl.loop4_short(a, b, l, m, x, i, y, w)), e4)
    out = c.result()
    out.update({k: dict(min=min(v), median=float(np.median(v)), max=max(v)) for k, v in c.sizes.items()})
    return out


# --- route 2: smooth gauge, 90 digits ----------------------------------------------------------------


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
    """Smooth gauge near a base point: the largest component (at the base point) of each eigenvector is real positive."""
    def __init__(self, terms, k0):
        self.terms = terms
        _, u = mp.eighe(mp_h(terms, k0))
        self.ref = [max(range(u.rows), key=lambda r: abs(u[r, b])) for b in range(u.rows)]
        self.cache = {}

    def vectors(self, k):
        key = tuple(k)
        if key not in self.cache:
            e, u = mp.eighe(mp_h(self.terms, k))
            out = []
            for b in range(u.rows):
                v = [u[r, b] for r in range(u.rows)]
                ph = abs(v[self.ref[b]])/v[self.ref[b]]
                out.append([x*ph for x in v])
            self.cache[key] = ([e[b] for b in range(u.rows)], out)
        return self.cache[key]


def shifted(k, axis, t):
    k = list(k)
    k[axis] += t
    return k


def connections(gauge, k):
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
                    A[a, b, j] = 1j*sum(mp.conj(u[a][r])*hj[r, s]*u[b][s] for r in range(nb) for s in range(nb))/(e[b]-e[a])
    return A


def nabla(gauge, k):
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
    return A, N


def nabla2(gauge, k):
    """A, N[a, b, i, j] = nabla_iA^{ab}_j, NN[a, b, y, x, j] = nabla_y nabla_x A^{ab}_j."""
    A, N = nabla(gauge, k)
    d = len(k)
    nb = int(round((len(A)/d)**.5))
    Np = [nabla(gauge, shifted(k, y, MP_STEP))[1] for y in range(d)]
    Nm = [nabla(gauge, shifted(k, y, -MP_STEP))[1] for y in range(d)]
    NN = {}
    for a, b in itertools.permutations(range(nb), 2):
        for y, x, j in itertools.product(range(d), repeat=3):
            dN = (Np[y][a, b, x, j]-Nm[y][a, b, x, j])/(2*MP_STEP)
            NN[a, b, y, x, j] = dN-1j*(A[a, a, y]-A[b, b, y])*N[a, b, x, j]
    return A, N, NN


def mp_checks(p, rng):
    mp.mp.dps = MP_DPS
    d, n = p['dimension'], p['bands']
    model = build(p)
    out = Collector()
    for _ in range(MP_POINTS):
        k0 = rng.uniform(-np.pi, np.pi, d)
        ctx = model_band_jets(model, k0[None, :], 3)
        k = [mp.mpf(float(x)) for x in k0]
        A, N, NN = nabla2(Gauge(model.terms, k), k)
        c = complex
        Qs = {(a, x, y): sum((A[a, g, x]*A[g, a, y] for g in range(n) if g != a), mp.mpc(0))
              for a in range(n) for x in range(d) for y in range(d)}
        for a in range(n):
            for x, y in comps(d, 2):
                out.add('check: single-state Q^a from connections vs trace', c(Qs[a, x, y]), complex(ev(ctx, dl.Q_single(a, x, y))[0]))
        Om = lambda a, x, y: 1j*(Qs[a, x, y]-Qs[a, y, x])
        tr = lambda expr: complex(ev(ctx, expr)[0])
        for a, b in itertools.permutations(range(n), 2):
            for i, j in comps(d, 2):
                Qab = -A[b, a, i]*A[a, b, j]
                out.add('J1 Tr[e^{ba}_i e^{ab}_j] = A^{ba}_i A^{ab}_j', tr(dl.loop2(a, b, i, j)), c(A[b, a, i]*A[a, b, j]))
                out.add('J1 = -Q^{ab}_ij', tr(dl.loop2(a, b, i, j)), -tr(dl.Q_pair(a, b, i, j)))
                for x in range(d):
                    out.add('J2 Tr[e^{ba}_i d_x e^{ab}_j] = A^{ba}_i nabla_xA^{ab}_j',
                            tr(dl.loop((b, a), (i, j), ((), (x,)))), c(A[b, a, i]*N[a, b, x, j]))
                    out.add('J2 = -C^{ab}_{i,xj}', tr(dl.loop((b, a), (i, j), ((), (x,)))), -tr(mi.two_state('C_ab', a, b, (i, x, j))))
                    out.add('J2 Tr[d_x e^{ba}_i e^{ab}_j] = -(C^{ab}_{j,xi})*', tr(dl.loop((b, a), (i, j), ((x,), ()))),
                            -np.conj(tr(mi.two_state('C_ab', a, b, (j, x, i)))))
                    for y in range(d):
                        rhs = A[b, a, i]*NN[a, b, y, x, j]+(Qs[a, y, x]+Qs[b, x, y])*Qab
                        out.add('J3 Tr[e^{ba}_i d_x d_y e^{ab}_j]', tr(dl.loop2_dd(a, b, i, x, y, j)), c(rhs))
                        out.add('J3 covariant form A_nab2A (projector-only)', complex(evp(ctx, dl.A_nab2A(a, b, i, x, y, j))[0]),
                                c(A[b, a, i]*NN[a, b, y, x, j]))
                for x, y in comps(d, 2):
                    rhs = N[b, a, x, i]*N[a, b, y, j]-(Qs[a, x, y]+Qs[b, y, x])*Qab
                    out.add('J4 Tr[d_x e^{ba}_i d_y e^{ab}_j]', tr(dl.loop2_d_d(a, b, x, i, y, j)), c(rhs))
                    out.add('J4 covariant form nabA_nabA (projector-only)', complex(evp(ctx, dl.nabA_nabA(a, b, x, i, y, j))[0]),
                            c(N[b, a, x, i]*N[a, b, y, j]))
            for x, y, j in comps(d, 3):
                l = NN[a, b, x, y, j]-NN[a, b, y, x, j]
                r = -1j*(Om(a, x, y)-Om(b, x, y))*A[a, b, j]
                out.add('J5 Ricci identity (90 digits, gauge covariant)', c(l), c(r), c(NN[a, b, x, y, j]), diff=c(l-r))
        for a, b, l in itertools.permutations(range(n), 3):
            for x, i, y, kk in comps(d, 4):
                out.add('J6 Tr[e^{ab}_x e^{bl}_i d_y e^{la}_k] = A^{ab}_x A^{bl}_i nabla_yA^{la}_k',
                        tr(dl.loop3_d(a, b, l, x, i, y, kk)), c(A[a, b, x]*A[b, l, i]*N[l, a, y, kk]))
            for kk, w in comps(d, 2):
                lhs = sum((A[l, m, kk]*A[m, a, w]-A[l, m, w]*A[m, a, kk] for m in range(n) if m not in (l, a)), mp.mpc(0))
                rhs = -1j*(N[l, a, kk, w]-N[l, a, w, kk])
                out.add('J8 curl (90 digits, gauge covariant)', c(lhs), c(rhs), c(N[l, a, kk, w]), diff=c(lhs-rhs))
        for a, b, l in itertools.permutations(range(n), 3):
            for x, i, kk, y in comps(d, 4):
                lhs = tr(mi.derivative(dl.loop3(a, b, l, x, i, kk), (y,)))
                rhs = tr(dl.loop((a, b, l), (x, i, kk), ((y,), (), ())))+tr(dl.loop((a, b, l), (x, i, kk), ((), (y,), ())))\
                    + tr(dl.loop3_d(a, b, l, x, i, y, kk))
                out.add('J6 d_y triple = sum of the three placements', lhs, rhs)
                rhs_cov = A[a, b, x]*A[b, l, i]*N[l, a, y, kk]+A[a, b, x]*N[b, l, y, i]*A[l, a, kk]+N[a, b, y, x]*A[b, l, i]*A[l, a, kk]
                out.add('J6 d_y triple, covariant (90 digits)', lhs, c(rhs_cov))
        for a, b, l, m in itertools.permutations(range(n), 4):
            for x, i, kk, w in comps(d, 4):
                out.add('J7 Tr[e^{ab}_x e^{bl}_i e^{lm}_k e^{ma}_w] = A A A A', tr(dl.loop4(a, b, l, m, x, i, kk, w)),
                        c(A[a, b, x]*A[b, l, i]*A[l, m, kk]*A[m, a, w]))
    return out.result()


# --- route 3: two-point expansion by finite displacement ---------------------------------------------


def mp_eops(terms, k, n, d):
    """e^{ab}_i at k for all a != b, i (gauge free: i P^a d_iH P^b/(eps^b - eps^a))."""
    e, u = mp.eighe(mp_h(terms, k))
    P = [u[:, a]*u[:, a].H for a in range(n)]
    out = {}
    for i in range(d):
        hi = mp_h(terms, k, (i,))
        for a, b in itertools.permutations(range(n), 2):
            out[a, b, i] = 1j*P[a]*hi*P[b]/(e[b]-e[a])
    return out


def mp_trace(m):
    return sum(m[r, r] for r in range(m.rows))


def expansion_checks(p, rng):
    mp.mp.dps = EXP_DPS
    d, n = p['dimension'], p['bands']
    model = build(p)
    out = Collector()
    ts = [m*EXP_H for m in range(-EXP_M, EXP_M+1)]
    for _ in range(MP_POINTS):
        k0 = rng.uniform(-np.pi, np.pi, d)
        ctx = model_band_jets(model, k0[None, :], 3)
        tr = lambda expr: complex(ev(ctx, expr)[0])
        for _ in range(1 if QUICK else 3):
            u, v = rng.normal(size=d), rng.normal(size=d)
            ku = [[mp.mpf(float(k0[s]))+t*mp.mpf(float(u[s])) for s in range(d)] for t in ts]
            kv = [[mp.mpf(float(k0[s]))+t*mp.mpf(float(v[s])) for s in range(d)] for t in ts]
            Eu = [mp_eops(model.terms, kk, n, d) for kk in ku]
            Ev = [mp_eops(model.terms, kk, n, d) for kk in kv]
            V = mp.matrix([[t**q for q in range(2*EXP_M+1)] for t in ts])
            Vinv = mp.inverse(V)
            for a, b in itertools.permutations(range(n), 2):
                for i, j in comps(d, 2):
                    w = mp.matrix([mp_trace(Eu[s][b, a, i]*Ev[s][a, b, j]) for s in range(len(ts))])
                    coef = Vinv*w
                    c0 = -tr(dl.Q_pair(a, b, i, j))
                    c1 = sum(-u[x]*np.conj(tr(mi.two_state('C_ab', a, b, (j, x, i))))-v[x]*tr(mi.two_state('C_ab', a, b, (i, x, j)))
                             for x in range(d))
                    c2 = 0
                    for x, y in comps(d, 2):
                        c2 += .5*u[x]*u[y]*np.conj(tr(dl.loop2_dd(a, b, j, x, y, i)))+u[x]*v[y]*tr(dl.loop2_d_d(a, b, x, i, y, j))\
                            + .5*v[x]*v[y]*tr(dl.loop2_dd(a, b, i, x, y, j))
                    out.add('two-point expansion, order 0', complex(coef[0]), c0)
                    out.add('two-point expansion, order 1', complex(coef[1]), c1)
                    out.add('two-point expansion, order 2', complex(coef[2]), c2)
    return out.result()


def model_choice():
    sets = models(tuple(w for w in DEVELOPMENT if MODEL_FILES[w].exists()))
    per = {}
    for case, p in sets.items():
        per.setdefault((p['dimension'], p['bands']), []).append(case)
    return sets, {key: sorted(v, key=lambda c: (c[:5], int(c[5:])))[:3] for key, v in per.items() if key[1] >= 3}


def main():
    rng = np.random.default_rng(20261130)
    sets, chosen = model_choice()
    res = dict(trace={}, mp={}, expansion={})
    for (d, n), cases in sorted(chosen.items()):
        if QUICK and n > 4:
            continue
        for case in cases:
            res['trace'][case] = dict(d=d, n=n, errors=trace_checks(sets[case], rng))
            print('trace', case, d, n, f"{max(v for v in res['trace'][case]['errors'].values() if isinstance(v, float)):.1e}",
                  flush=True)
        case = cases[0]
        res['mp'][case] = dict(d=d, n=n, errors=mp_checks(sets[case], rng))
        print('mp', case, d, n, f"{max(res['mp'][case]['errors'].values()):.1e}", flush=True)
        res['expansion'][case] = dict(d=d, n=n, errors=expansion_checks(sets[case], rng))
        print('expansion', case, d, n, f"{max(res['expansion'][case]['errors'].values()):.1e}", flush=True)
    summary = {}
    for route, rr in res.items():
        for case, r in rr.items():
            for name, err in r['errors'].items():
                key = f"{r['d']}D n = {r['n']}"
                if isinstance(err, dict):
                    old = summary.setdefault(name, {}).get(key, dict(min=np.inf, max=0))
                    summary[name][key] = dict(min=min(old['min'], err['min']), max=max(old['max'], err['max']))
                    continue
                summary.setdefault(name, {})[key] = max(summary.get(name, {}).get(key, 0), err)
    res['summary'] = summary
    res['models'] = {f'{d}D n = {n}': c for (d, n), c in sorted(chosen.items())}
    write(HERE/'results'/('loops_checks_quick.json' if QUICK else 'loops_checks.json'), res)
    for name, s in summary.items():
        print(f'{name:75s}', '  '.join(f'{k}: {v:.1e}' if isinstance(v, float) else f"{k}: {v['min']:.2f}-{v['max']:.2f}"
                                         for k, v in s.items()))


if __name__ == '__main__':
    main()
