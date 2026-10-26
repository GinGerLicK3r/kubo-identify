"""Phase 3a Tasks B (gauge invariance) and C (Background identities B.3.1-B.3.7), numerically.

python identities.py   (from this folder; writes results/identities.json)

Development models PHU_M1-M14 (2D N = 16, 3D N = 6), exact per-band jets, every ordered choice of
distinct bands and every tensor component. Error measure per identity: relative L2,
||LHS - RHS|| / max(||LHS||, ||RHS||) over all grid points and components, maximum over band choices
and models. For identities whose sides vanish (B.3.1 first part), the maximum abs value divided by
max |d_iP| is reported.

B.3.7, connection sum rule: the exact form of Mitscherling et al. Eq. (33) is not in the repo; what is
checked here is the reduction of sum_{beta != alpha} C^{beta alpha}_{a,ij} that follows from
sum_beta d P^beta = 0 alone (see `connection_sum` below). The comparison with their Eq. (33) is the user's.
"""
import itertools
import numpy as np
from common import HERE, models, build, grid, write
from qgeom.geometry.multiband_jets import model_band_jets, random_phases
from qgeom.geometry import multistate_forms as ms

ORDER = 3
GRID = {2: 16, 3: 6}


def rel(a, b, floor=1e-300):
    """Relative L2 difference; `floor` (a natural scale) guards sides that vanish identically."""
    a, b = np.asarray(a), np.asarray(b)
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(a), np.linalg.norm(b), floor))


def comps(d, r):
    return list(itertools.product(range(d), repeat=r))


def check_model(p, rng):
    d, nb = p['dimension'], p['bands']
    model = build(p)
    k = grid(GRID[d], d).reshape(-1, d)
    ctx = model_band_jets(model, k, ORDER)
    P, eps = ctx['P'], ctx['eps']
    scale = max(float(np.abs(P[a][(i,)]).max()) for a in range(nb) for i in range(d))
    out = {}

    # B.3.1 band selection
    zero = max(float(np.abs(P[a][()]@P[l][(i,)]@P[b][()]).max())
               for a in range(nb) for b in range(nb) for l in range(nb) if l not in (a, b) for i in range(d))
    out['B31_selection_zero'] = zero/scale
    lhs, rhs = [], []
    for a, b in itertools.permutations(range(nb), 2):
        for i in range(d):
            lhs.append(P[a][()]@P[a][(i,)]@P[b][()])
            rhs.append(-P[a][()]@P[b][(i,)]@P[b][()])
    out['B31_swap'] = rel(lhs, rhs)
    lhs, rhs = [], []
    for a, b in itertools.product(range(nb), repeat=2):
        for i in range(d):
            lhs.append(P[a][()]@ctx['H'][(i,)]@P[b][()])
            r = (eps[b][()]-eps[a][()])[:, None, None]*P[a][()]@P[b][(i,)]@P[b][()]
            if a == b:
                r = r+eps[a][(i,)][:, None, None]*P[a][()]
            rhs.append(r)
    out['B31_velocity'] = rel(lhs, rhs)

    # B.3.2 rank-one form and Q^{ab}_ij = -A^{ba}_i A^{ab}_j
    u = ctx['vectors']
    lhs, rhs, q_l, q_r = [], [], [], []
    for a, b in itertools.permutations(range(nb), 2):
        for i in range(d):
            lhs.append(ms.e_dip(ctx, a, b, i))
            rhs.append(ms._connection(ctx, a, b, i)[:, None, None]*np.einsum('kr,ks->krs', u[:, :, a], u[:, :, b].conj()))
        for i, j in comps(d, 2):
            q_l.append(ms.form(ctx, 'Q2_ab', (a, b), (i, j)))
            q_r.append(-ms.cycle(ctx, (b, a), (i, j)))
    out['B32_rank_one'] = rel(lhs, rhs)
    out['B32_Q_cycle'] = rel(q_l, q_r)

    lhs3, rhs3, lhs4, rhs4, tr_cycle = [], [], [], [], []
    if nb >= 3:
        for a, b, l in itertools.permutations(range(nb), 3):
            # B.3.3 modulus of the triple, on a random sample of 40 index sets (a, i, k; a', i', k')
            for _ in range(40):
                x, i, kk, x2, i2, k2 = rng.integers(d, size=6)
                lhs3.append(ms.triple(ctx, a, b, l, x, i, kk)*ms.triple(ctx, a, l, b, k2, i2, x2))
                rhs3.append(-ms.form(ctx, 'Q2_ab', (a, b), (x2, x))*ms.form(ctx, 'Q2_ab', (b, l), (i2, i))
                            * ms.form(ctx, 'Q2_ab', (l, a), (k2, kk)))
            for x, i, kk in comps(d, 3):
                # B.3.4 three-point leading term
                lhs4.append(ms.band_trace(ctx, ((a, (x,)), (b, (i,)), (l, (kk,)))))
                rhs4.append(1j*(ms.cycle(ctx, (l, a, b), (x, i, kk))-ms.cycle(ctx, (a, b, l), (x, i, kk))))
                # triple = cycle (conventions Section 3)
                tr_cycle.append((ms.triple(ctx, a, b, l, x, i, kk), ms.cycle(ctx, (a, b, l), (x, i, kk))))
        out['B33_modulus'] = rel(lhs3, rhs3)
        out['B34_three_point'] = rel(lhs4, rhs4)
        out['triple_equals_cycle'] = rel([t[0] for t in tr_cycle], [t[1] for t in tr_cycle])

    # B.3.5 unit-weight band sum, and its antisymmetric part = torsion
    l5, r5, lt, rt, l6, r6 = [], [], [], [], [], []
    for a, b in itertools.permutations(range(nb), 2):
        for x, i, j in comps(d, 3):
            l5.append(ms.band_trace(ctx, ((b, ()), (a, (x,)), (a, (i,)), (b, (j,)))))
            r5.append(-1j*sum(ms.cycle(ctx, (b, a, m), (x, i, j)) for m in ms.others(ctx, a, b)))
            lt.append(ms.form(ctx, 'Torsion_ab', (a, b), (x, i, j)))
            rt.append(-1j*sum(ms.cycle(ctx, (b, a, m), (x, i, j))-ms.cycle(ctx, (b, a, m), (x, j, i))
                              for m in ms.others(ctx, a, b)))
            # B.3.6 energy-weighted band sum (nu = a, gamma = b)
            l6.append(ms.energy_weighted_triple(ctx, a, b, x, i, j))
            r6.append(ms.energy_weighted_triple_trace(ctx, a, b, x, i, j))
    c_scale = np.linalg.norm([ms.form(ctx, 'C_ab', ab, idx) for ab in itertools.permutations(range(nb), 2) for idx in comps(d, 3)])
    out['torsion_definition'] = rel(lt, [ms.form(ctx, 'C_ab', ab, (x, i, j))-ms.form(ctx, 'C_ab', ab, (x, j, i))
                                         for ab in itertools.permutations(range(nb), 2) for x, i, j in comps(d, 3)], c_scale)
    if nb >= 3:
        out['B35_unit_sum'] = rel(l5, r5)
        out['B35_torsion'] = rel(lt, rt)
        out['B36_energy_sum'] = rel(l6, r6)
    else:   # no third band: the left sides must vanish identically (relative to the scale of C^{alpha beta})
        cscale = max(float(np.abs(ms.form(ctx, 'C_ab', (0, 1), idx)).max()) for idx in comps(d, 3))
        out['B35_two_band_vanishes'] = float(np.abs(l5).max())/cscale
        out['B35_torsion_two_band_vanishes'] = float(np.abs(lt).max())/cscale

    # B.3.7 sum rules
    l7, r7, lc, rc = [], [], [], []
    for a in range(nb):
        for i, j in comps(d, 2):
            l7.append(sum(ms.form(ctx, 'Q2_ab', (b, a), (i, j)) for b in ms.others(ctx, a)))
            r7.append(-ms.single_form(ctx, 'Q2', a, (i, j)))
        for x, i, j in comps(d, 3):
            lc.append(sum(ms.form(ctx, 'C_ab', (b, a), (x, i, j)) for b in ms.others(ctx, a)))
            rc.append(connection_sum(ctx, a, x, i, j))
    out['B37_Q_sum_rule'] = rel(l7, r7)
    out['B37_connection_sum'] = rel(lc, rc)
    extra = [lc_-(-ms.single_form(ctx, 'Q3', a, (x, i, j)))
             for a in range(nb) for (x, i, j), lc_ in zip(comps(d, 3), lc[a*d**3:(a+1)*d**3])]
    out['B37_connection_extra_term_norm'] = float(np.linalg.norm(extra)/np.linalg.norm(lc))

    # Task B: gauge invariance of every implemented object under random eigenvector phases.
    # Each object is compared over all its components and band choices at once (some components,
    # e.g. the torsion at i = j, vanish identically and would otherwise compare roundoff with roundoff).
    ctx2 = model_band_jets(model, k, ORDER, vectors=random_phases(ctx['vectors'], rng))
    pairs = {}

    def add(name, f):
        a_, b_ = pairs.setdefault(name, ([], []))
        a_.append(f(ctx))
        b_.append(f(ctx2))
    for a, b in itertools.permutations(range(nb), 2):
        for name in ms.TWO_STATE:
            for idx in comps(d, ms.RANK[name]):
                add(name, lambda c: ms.form(c, name, (a, b), idx))
        for i, j in comps(d, 2):
            add('cycle_2', lambda c: ms.cycle(c, (a, b), (i, j)))
            add('d_Q2_ab', lambda c: ms.form(c, 'Q2_ab', (a, b), (i, j), (0,)))
        for i in range(d):
            add('e_dip', lambda c: ms.e_dip(c, a, b, i))
        if nb >= 3:
            for x, i, j in comps(d, 3):
                add('energy_weighted_triple', lambda c: ms.energy_weighted_triple(c, a, b, x, i, j))
    if nb >= 3:
        for a, b, l in itertools.permutations(range(nb), 3):
            for x, i, j in comps(d, 3):
                add('triple', lambda c: ms.triple(c, a, b, l, x, i, j))
                add('cycle_3', lambda c: ms.cycle(c, (a, b, l), (x, i, j)))
    for a in range(nb):
        for name, r in (('g', 2), ('Omega', 2), ('Gamma', 3), ('T', 3), ('Lambda', 4)):
            for idx in comps(d, r):
                add(name, lambda c: ms.single_form(c, name, a, idx))
    # an object that vanishes identically (the torsion for n = 2) is compared on the scale of C^{alpha beta}
    out['gauge'] = {name: rel(a_, b_, 1e-300 if name != 'Torsion_ab' else c_scale) for name, (a_, b_) in pairs.items()}
    g = max(out['gauge'].values())
    out['gauge_max_relative_change'] = g
    # control: a single interband connection is NOT gauge invariant
    out['gauge_control_single_A'] = rel(ms._connection(ctx, 0, 1, 0), ms._connection(ctx2, 0, 1, 0))
    return out


def connection_sum(ctx, a, x, i, j):
    """sum_{beta != alpha} C^{beta alpha}_{a,ij} reduced with sum_beta d P^beta = 0 and B.3.5:
    = -Q^alpha_{x,ij} - i sum_{beta != alpha} sum_{lambda != alpha, beta} A^{alpha beta}_x A^{beta lambda}_i A^{lambda alpha}_j.
    (first term: Tr[P^alpha d_xP^beta d_i d_jP^alpha] summed; second: B.3.5 with the band labels of C^{beta alpha}.)
    """
    first = -ms.single_form(ctx, 'Q3', a, (x, i, j))
    second = -1j*sum(ms.cycle(ctx, (a, b, l), (x, i, j)) for b in ms.others(ctx, a) for l in ms.others(ctx, a, b))
    return first+second


def main():
    rng = np.random.default_rng(20261105)
    report = {}
    for cid, p in list(models('development').items())+list(models('two_band').items()):
        report[cid] = dict(dimension=p['dimension'], bands=p['bands'], **check_model(p, rng))
        print(cid, {kk: (f'{v:.1e}' if isinstance(v, float) else v) for kk, v in report[cid].items() if kk != 'gauge'}, flush=True)
    keys = sorted({kk for r in report.values() for kk, v in r.items() if isinstance(v, float)})
    summary = {'gauge': {name: max(r['gauge'].get(name, 0.) for r in report.values())
                         for name in sorted({x for r in report.values() for x in r['gauge']})}}
    print('gauge', {a: f'{b:.1e}' for a, b in summary['gauge'].items()})
    summary = dict(gauge_by_object=summary['gauge'])
    for kk in keys:
        for (d, n) in [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4)]:
            vals = [r[kk] for r in report.values() if r['dimension'] == d and r['bands'] == n and r.get(kk) is not None]
            if vals:
                summary.setdefault(kk, {})[f'{d}D_n{n}'] = max(vals)
    write(HERE/'results'/'identities.json', dict(grid=GRID, order=ORDER, summary=summary, models=report))
    for kk in keys:
        print(f'{kk:34s}', {a: f'{b:.1e}' for a, b in summary[kk].items()})


if __name__ == '__main__':
    main()
