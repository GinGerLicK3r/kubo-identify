"""Phase 3a Task C2: band-summation tests S1-S4 for the three-state triple.

python band_sums.py   (from this folder; writes results/band_sums.json)

The triple is used in its cycle form, A^{x y}_a A^{y z}_i A^{z x}_j = Tr[e^{xy}_a e^{yz}_i e^{zx}_j] (checked in
identities.py). A "placement" assigns the three free index letters (a, i, j) to the three links of the cycle;
there are six. Data: development models, 3D n = 5, 4, 3 and 2D n = 5, 4, 3 (2D N = 8, 3D N = 5); every
ordered choice of the fixed bands and every component.

S1 (one band summed, unit weight). For each ordered pair (alpha, beta) and each placement (x, y, z) of (a, i, j):
   sum_{lambda != alpha, beta} A^{beta alpha}_x A^{alpha lambda}_y A^{lambda beta}_z
   is fitted (Re and Im separately, exact fractions) to named two-state forms of the pair: C^{alpha beta},
   C^{beta alpha}, d Q^{alpha beta}, d Q^{beta alpha}, and single-state Q^alpha_{x,yz}, Q^beta_{x,yz},
   d Q^alpha, d Q^beta, all index placements; then (if that fails) also with the first word of C,
   Tr[P^beta d_xP^alpha d_y d_zP^beta], and its alpha <-> beta partner, which are two-state but not named alone.
   Reported: both fits (expression and residual).
S2 (one band summed, energy weight). For the pair (nu, gamma), weights from {eps^mu - eps^nu, eps^gamma - eps^mu,
   eps^gamma - eps^nu}; each splits into (eps^gamma - eps^nu) x [S1 sum] plus a multiple of
   R = sum_{mu != nu, gamma} (eps^mu - eps^nu) x (triple), so only R needs testing. All placements, both
   orientations ((gamma, nu, mu) and (nu, gamma, mu)), Re and Im: 24 real quantities. They are rank-tested against
     (A) two-state forms of the pair times energy factors of the pair: (eps^gamma - eps^nu) x (the S1 basis,
         with the separate words of C),
         and v^nu_x, v^gamma_x x (Q^{nu gamma}, Q^{gamma nu}, Q^nu, Q^gamma), all placements;
     (A+B) the same plus two-state words with one velocity insertion,
         Tr[P^s d_xP^t P^t d_yH d_zP^s P^s] and Tr[P^s d_xP^t d_yH d_zP^s], (s, t) = (gamma, nu), (nu, gamma).
   Reported: dim of span(R) and of span(R) intersected with span(A), span(A+B), with the combinations.
S3 (two bands summed). For each band alpha and placement: D = sum_{beta != alpha} sum_{lambda != alpha, beta}
   A^{alpha beta}_x A^{beta lambda}_y A^{lambda alpha}_z. Invariance test: H' = eps' P^alpha + (1 - P^alpha) M (1 - P^alpha),
   with M a random smooth Hermitian Fourier matrix and eps' below the rest of the spectrum, has the same P^alpha[k]
   (and so the same derivatives) but different other bands. If D changes, it does not reduce to single-state
   forms of alpha.
S4 (occupied/unoccupied sums). With the n_occ lowest bands occupied (n_occ = 1, 2),
   sum_{nu occ} sum_{gamma unocc} sum_{mu in M} A^{nu gamma}_x A^{gamma mu}_y A^{mu nu}_z, for M = all bands
   other than nu, gamma; M = unoccupied; M = occupied. Invariance test: H' = P_occ M1 P_occ + P_unocc M2 P_unocc
   (M1 shifted below M2) keeps P_occ[k] and changes the bands inside each subspace.
"""
import itertools
from fractions import Fraction
import numpy as np
from common import HERE, models, build, grid, write
from multiband_model import random_parameters
from qgeom.geometry.multiband_jets import model_band_jets, band_jets, leibniz_splits
from qgeom.geometry.projector_jets import multi_indices
from qgeom.geometry import multistate_forms as ms

ORDER = 3
GRID = {2: 8, 3: 5}
DATA = [(3, 5), (3, 4), (3, 3), (2, 5), (2, 4), (2, 3)]
TOL = 1e-10
MAX_DENOMINATOR = 2000
L = ('a', 'i', 'j')
PLACEMENTS = list(itertools.permutations(L))


def contexts(d, n):
    out = []
    for cid, p in models('development_n5' if n == 5 else 'development', d, n).items():
        out.append(dict(model_band_jets(build(p), grid(GRID[d], d).reshape(-1, d), ORDER), case_id=cid, params=p))
    return out


def comps(d):
    return list(itertools.product(range(d), repeat=3))


def cyc(ctx, bands, place, ax):
    return ms.cycle(ctx, bands, [ax[t] for t in place])


# ---------- named bases --------------------------------------------------------------------------
def pair_basis(ctx, a, b, ax, with_words=False):
    """Named two-state (and single-state) forms of the pair (a, b) with three free letters, every placement."""
    cols = {}
    for q in PLACEMENTS:
        x, y, z = (ax[t] for t in q)
        tag = f'{q[0]},{q[1]}{q[2]}'
        cols[f'C^{{αβ}}_{{{tag}}}'] = ms.form(ctx, 'C_ab', (a, b), (x, y, z))
        cols[f'C^{{βα}}_{{{tag}}}'] = ms.form(ctx, 'C_ab', (b, a), (x, y, z))
        cols[f'∂_{q[0]}Q^{{αβ}}_{{{q[1]}{q[2]}}}'] = ms.form(ctx, 'Q2_ab', (a, b), (y, z), (x,))
        cols[f'∂_{q[0]}Q^{{βα}}_{{{q[1]}{q[2]}}}'] = ms.form(ctx, 'Q2_ab', (b, a), (y, z), (x,))
        cols[f'Q^α_{{{tag}}}'] = ms.single_form(ctx, 'Q3', a, (x, y, z))
        cols[f'Q^β_{{{tag}}}'] = ms.single_form(ctx, 'Q3', b, (x, y, z))
        cols[f'∂_{q[0]}Q^α_{{{q[1]}{q[2]}}}'] = ms.single_form(ctx, 'Q2', a, (y, z), (x,))
        cols[f'∂_{q[0]}Q^β_{{{q[1]}{q[2]}}}'] = ms.single_form(ctx, 'Q2', b, (y, z), (x,))
    if with_words:   # the two words of C^{alpha beta} separately (each two-state, neither named alone)
        for q in PLACEMENTS:
            x, y, z = (ax[t] for t in q)
            cols[f'Tr[P^β ∂_{q[0]}P^α ∂_{q[1]}∂_{q[2]}P^β]'] = ms.band_trace(ctx, ((b, ()), (a, (x,)), (b, tuple(sorted((y, z))))))
            cols[f'Tr[P^α ∂_{q[0]}P^β ∂_{q[1]}∂_{q[2]}P^α]'] = ms.band_trace(ctx, ((a, ()), (b, (x,)), (a, tuple(sorted((y, z))))))
    return cols


def real_columns(cols):
    out = {}
    for name, v in cols.items():
        out[f'Re[{name}]'] = v.real
        out[f'Im[{name}]'] = v.imag
    return out


def stack(blocks):
    """blocks: list of dicts name -> array (one per (model, bands, component)); returns names, matrix."""
    names = list(blocks[0])
    return names, np.concatenate([np.stack([np.broadcast_to(b[n], b[names[0]].shape) for n in names], axis=-1)
                                  for b in blocks], axis=0)


def independent(x, order=None, tol=1e-9):
    """Greedy independent subset of columns (in the given order), by orthogonal accumulation."""
    order = list(range(x.shape[1])) if order is None else order
    q = np.zeros((x.shape[0], 0))
    keep = []
    for c in order:
        n = np.linalg.norm(x[:, c])
        if n == 0:
            continue
        v = x[:, c]/n
        r = v-q@(q.T@v)
        if np.linalg.norm(r) > tol:
            keep.append(c)
            q = np.concatenate([q, (r/np.linalg.norm(r))[:, None]], axis=1)
    return keep


def fit(target, x, names):
    """Least squares of target on an independent subset of the columns; exact fractions and residual."""
    keep = independent(x)
    beta, *_ = np.linalg.lstsq(x[:, keep], target, rcond=None)
    resid = float(np.linalg.norm(target-x[:, keep]@beta)/max(np.linalg.norm(target), 1e-300))
    terms = {names[c]: b for c, b in zip(keep, beta) if abs(b) > 1e-9}
    fr = {n: Fraction(b).limit_denominator(MAX_DENOMINATOR) for n, b in terms.items()}
    dev = max((abs(b-float(fr[n])) for n, b in terms.items()), default=0.)
    return dict(relative_residual=resid, terms={n: str(f) for n, f in fr.items()}, max_fraction_deviation=dev,
                independent_columns=len(keep))


def render(terms):
    s = ' '.join(f"{'−' if v.startswith('-') else '+'} {'' if v.lstrip('-') == '1' else v.lstrip('-')+' '}{n}"
                 for n, v in terms.items())
    return s.lstrip('+ ') or '0'


# ---------- S1 ------------------------------------------------------------------------------------
def s1(data):
    out = {}
    for place in PLACEMENTS:
        res = {}
        for words in (False, True):
            for part in ('re', 'im'):
                blocks = []
                for ctx in data:
                    if ctx['bands'] < 3:
                        continue
                    for a, b in itertools.permutations(range(ctx['bands']), 2):
                        for comp in comps(ctx['dimension']):
                            ax = dict(zip(L, comp))
                            t = sum(cyc(ctx, (b, a, l), place, ax) for l in ms.others(ctx, a, b))
                            blk = real_columns(pair_basis(ctx, a, b, ax, words))
                            blk['__target'] = t.real if part == 're' else t.imag
                            blocks.append(blk)
                names, x = stack(blocks)
                cols = [c for c, n in enumerate(names) if n != '__target']
                r = fit(x[:, names.index('__target')], x[:, cols], [names[c] for c in cols])
                r['expression'] = render(r['terms'])
                res[('named_and_words ' if words else 'named ')+part] = r
        key = f'Σ_{{λ∉{{α,β}}}} A^{{βα}}_{place[0]} A^{{αλ}}_{place[1]} A^{{λβ}}_{place[2]}'
        out[key] = res
    return out


# ---------- S2 ------------------------------------------------------------------------------------
def s2_blocks(ctx, nu, ga, comp):
    ax = dict(zip(L, comp))
    e = ctx['eps']
    dE = e[ga][()]-e[nu][()]
    targets = {}
    for orient, label in (((ga, nu), 'γνμ'), ((nu, ga), 'νγμ')):
        for place in PLACEMENTS:
            r = sum((e[m][()]-e[nu][()])*cyc(ctx, orient+(m,), place, ax) for m in ms.others(ctx, nu, ga))
            key = f'Σ_μ (ε^μ−ε^ν) cycle[{label}; {"".join(place)}]'
            targets['T Re '+key] = r.real
            targets['T Im '+key] = r.imag
    a_cols = {f'(ε^γ−ε^ν) {n}': dE*v for n, v in real_columns(pair_basis(ctx, nu, ga, ax, True)).items()}
    for x in L:
        y, z = (t for t in L if t != x)
        for vb, vname in ((nu, 'ν'), (ga, 'γ')):
            v = e[vb][(ax[x],)]
            for (p, q) in ((y, z), (z, y)):
                forms = {f'Q^{{νγ}}_{{{p}{q}}}': ms.form(ctx, 'Q2_ab', (nu, ga), (ax[p], ax[q])),
                         f'Q^{{γν}}_{{{p}{q}}}': ms.form(ctx, 'Q2_ab', (ga, nu), (ax[p], ax[q])),
                         f'Q^ν_{{{p}{q}}}': ms.single_form(ctx, 'Q2', nu, (ax[p], ax[q])),
                         f'Q^γ_{{{p}{q}}}': ms.single_form(ctx, 'Q2', ga, (ax[p], ax[q]))}
                for n, f in real_columns(forms).items():
                    a_cols[f'v^{vname}_{x} {n}'] = v*f
    b_cols = {}
    P, H = ctx['P'], ctx['H']
    tr = lambda m: np.trace(m, axis1=-2, axis2=-1)
    for (s, t), lab in (((ga, nu), ('γ', 'ν')), ((nu, ga), ('ν', 'γ'))):
        for q in PLACEMENTS:
            x, y, z = (ax[c] for c in q)
            w1 = tr(P[s][()]@P[t][(x,)]@P[t][()]@H[(y,)]@P[s][(z,)]@P[s][()])
            w2 = tr(P[s][()]@P[t][(x,)]@H[(y,)]@P[s][(z,)])
            b_cols.update(real_columns({f'Tr[P^{lab[0]} ∂_{q[0]}P^{lab[1]} P^{lab[1]} ∂_{q[1]}H ∂_{q[2]}P^{lab[0]} P^{lab[0]}]': w1,
                                        f'Tr[P^{lab[0]} ∂_{q[0]}P^{lab[1]} ∂_{q[1]}H ∂_{q[2]}P^{lab[0]}]': w2}))
    return targets, a_cols, b_cols


def rank(x, tol=TOL):
    if x.shape[1] == 0:
        return 0
    s = np.linalg.svd(x/np.maximum(np.sqrt(np.mean(x*x, axis=0)), 1e-300), compute_uv=False)
    return int((s/s[0] >= tol).sum())


def intersection(t, a, tnames):
    """Combinations of the target columns that lie in span(a): the target part of the null space of [t | a]."""
    xa = np.concatenate([t, a], axis=1)
    sc = np.maximum(np.sqrt(np.mean(xa*xa, axis=0)), 1e-300)
    _, s, vt = np.linalg.svd(xa/sc, full_matrices=False)
    nt = t.shape[1]
    tpart = vt[(s/s[0]) < TOL][:, :nt]          # unit null vectors in scaled coordinates, target part
    if tpart.shape[0] == 0:
        return 0, []
    _, s2_, vt2 = np.linalg.svd(tpart, full_matrices=False)
    # null vectors of a alone have a target part at roundoff level: keep directions with weight > 1e-6
    m = vt2[s2_ > 1e-6]/sc[None, :nt]
    combos = []
    for r in range(m.shape[0]):                       # reduced row echelon form, readable combinations
        j = int(np.argmax(np.abs(m[r])))
        m[r] /= m[r, j]
        for s_ in range(m.shape[0]):
            if s_ != r:
                m[s_] -= m[s_, j]*m[r]
    for r in range(m.shape[0]):
        combos.append({tnames[c]: str(Fraction(float(m[r, c])).limit_denominator(MAX_DENOMINATOR))
                       for c in range(m.shape[1]) if abs(m[r, c]) > 1e-9})
    return m.shape[0], combos


def s2(data):
    blocks_t, blocks_a, blocks_b = [], [], []
    for ctx in data:
        if ctx['bands'] < 3:
            continue
        for nu, ga in itertools.permutations(range(ctx['bands']), 2):
            for comp in comps(ctx['dimension']):
                t, a, b = s2_blocks(ctx, nu, ga, comp)
                blocks_t.append(t)
                blocks_a.append(a)
                blocks_b.append(b)
    tn, t = stack(blocks_t)
    an, a = stack(blocks_a)
    bn, b = stack(blocks_b)
    ti = independent(t/np.sqrt(np.mean(t*t, axis=0)))       # targets modulo their own symmetry relations
    sym = {}                                                  # dependent targets in terms of independent ones
    for c in range(t.shape[1]):
        if c not in ti:
            r = fit(t[:, c], t[:, ti], [tn[j] for j in ti])
            sym[tn[c]] = dict(equals=r['terms'], relative_residual=r['relative_residual'])
    t, tn = t[:, ti], [tn[c] for c in ti]
    rt, ra, rab = rank(t), rank(a), rank(np.concatenate([a, b], axis=1))
    k_a, combos_a = intersection(t, a, tn)
    k_ab, _ = intersection(t, np.concatenate([a, b], axis=1), tn)
    return dict(targets=len(blocks_t[0]), independent_targets=tn, rank_targets=rt, rank_A=ra, rank_A_plus_B=rab,
                dim_targets_in_span_A=k_a, dim_targets_in_span_A_plus_B=k_ab, combinations_in_span_A=combos_a,
                symmetry_relations_among_targets=sym)


# ---------- S3 and S4: invariance -----------------------------------------------------------------
def leibniz3(a, b, c, index):
    return sum(a[x]@b[y]@c[z] for x, rest in leibniz_splits(index) for y, z in leibniz_splits(rest))


def jets_of(hj, d):
    e, u = np.linalg.eigh(hj[()])
    return band_jets(hj, e, u, d, 1)


def random_m(ctx, rng, scale=1.):
    p = ctx['params']
    return build(random_parameters(rng, p['bands'], p['dimension'], scale*(p['bands']-1), 0.3))


def m_jets(model, k, d):
    return {I: model.hamiltonian_jet(k, I) for I in [()]+multi_indices(d, 1)}


def compressed_gap(hj):
    e = np.linalg.eigvalsh(hj[()])
    return float((e[..., 1:]-e[..., :-1]).min())


def invariance(x, xs):
    """x: (rows, q) real quantities for H; xs: list of the same for H' draws. Returns the rank of x and the
    combinations (over an independent subset of the q columns) that do not change in any draw."""
    scale = np.sqrt(np.mean(x*x, axis=0))
    keep = independent(x/np.maximum(scale, 1e-300))
    if not keep:
        return 0, [], 0.
    d = np.concatenate([(x-y)[:, keep]/scale[keep] for y in xs], axis=0)
    _, s, vt = np.linalg.svd(d, full_matrices=False)
    floor = np.sqrt(x.shape[0])                        # norm of a unit-scaled column of x
    null = vt[s < 1e-9*floor]/scale[keep][None, :]
    change = float(s.min()/floor) if s.size else 0.
    return len(keep), null, change


def triple_columns(ctx, quantity, d):
    """{name: complex array over (component, point)} of a band-summed triple, every placement."""
    out = {}
    for place in PLACEMENTS:
        v = np.stack([quantity(ctx, place, dict(zip(L, comp))) for comp in comps(d)])
        out[f'Re {"".join(place)}'] = v.real.ravel()
        out[f'Im {"".join(place)}'] = v.imag.ravel()
    return out


def run_invariance(base, primes, quantity, d):
    xh = triple_columns(base, quantity, d)
    names = list(xh)
    x = np.stack([xh[n] for n in names], axis=1)
    xs = [np.stack([triple_columns(c, quantity, d)[n] for n in names], axis=1) for c in primes]
    q, null, change = invariance(x, xs)
    keep = independent(x/np.maximum(np.sqrt(np.mean(x*x, axis=0)), 1e-300))
    combos = [{names[keep[c]]: str(Fraction(float(v/row[np.argmax(np.abs(row))])).limit_denominator(MAX_DENOMINATOR))
               for c, v in enumerate(row) if abs(v) > 1e-9*np.abs(row).max()} for row in null]
    rel_change = float(np.max([np.linalg.norm(x-y)/np.linalg.norm(x) for y in xs]))
    return dict(independent_quantities=q, invariant_combinations=combos, smallest_scaled_change=change,
                max_relative_change=rel_change, norm=float(np.sqrt(np.mean(x*x))))


DRAWS = 3


def s3(data, rng):
    out = {}
    for ctx in data:
        d, n = ctx['dimension'], ctx['bands']
        if n < 3:
            continue
        k = grid(GRID[d], d).reshape(-1, d)
        for alpha in range(n):
            P = ctx['P'][alpha]
            Q = {I: (np.eye(n)-P[()]) if I == () else -P[I] for I in [()]+multi_indices(d, 1)}
            primes, kept = [], 0.
            for _ in range(DRAWS):
                for attempt in range(20):
                    mj = m_jets(random_m(ctx, rng), k, d)
                    shift = -float(np.abs(np.linalg.eigvalsh(mj[()])).max())-3.
                    hj = {I: shift*P[I]+leibniz3(Q, mj, Q, I) for I in [()]+multi_indices(d, 1)}
                    if compressed_gap(hj) > 0.05:
                        break
                c2 = jets_of(hj, d)
                c2['alpha'] = 0                                 # in H' band 0 is alpha
                kept = max(kept, float(max(np.abs(c2['P'][0][I]-P[I]).max() for I in [()]+multi_indices(d, 1))))
                primes.append(c2)
            base = dict(ctx, alpha=alpha)
            quantity = lambda c, place, ax: sum(cyc(c, (c['alpha'], b, l), place, ax)
                                                for b in ms.others(c, c['alpha']) for l in ms.others(c, c['alpha'], b))
            r = run_invariance(base, primes, quantity, d)
            r['P_alpha_kept_max_abs'] = kept
            out[f"{ctx['case_id']} α={alpha}"] = r
    return out


def s4(data, rng):
    out = {}
    for ctx in data:
        d, n = ctx['dimension'], ctx['bands']
        if n < 3:
            continue
        k = grid(GRID[d], d).reshape(-1, d)
        for nocc in (1, 2):
            occ = list(range(nocc))
            Po = {I: sum(ctx['P'][b][I] for b in occ) for I in [()]+multi_indices(d, 1)}
            Pu = {I: (np.eye(n)-Po[()]) if I == () else -Po[I] for I in Po}
            primes, kept = [], 0.
            for _ in range(DRAWS):
                for attempt in range(20):
                    m1, m2 = m_jets(random_m(ctx, rng), k, d), m_jets(random_m(ctx, rng), k, d)
                    shift = -2*float(np.abs(np.linalg.eigvalsh(m1[()])).max())-2*float(np.abs(np.linalg.eigvalsh(m2[()])).max())-3.
                    hj = {I: leibniz3(Po, m1, Po, I)+shift*Po[I]+leibniz3(Pu, m2, Pu, I) for I in Po}
                    if compressed_gap(hj) > 0.05:
                        break
                c2 = jets_of(hj, d)
                kept = max(kept, float(np.abs(sum(c2['P'][b][()] for b in occ)-Po[()]).max()))
                primes.append(c2)
            for mset in ('all', 'unocc', 'occ'):
                def quantity(c, place, ax, mset=mset):
                    tot = 0
                    for nu in occ:
                        for ga in range(nocc, n):
                            for m in ms.others(c, nu, ga):
                                if mset == 'all' or (mset == 'unocc') == (m >= nocc):
                                    tot = tot+cyc(c, (nu, ga, m), place, ax)
                    return np.broadcast_to(tot, k.shape[:1])
                key = f"{ctx['case_id']} n_occ={nocc} μ∈{mset}"
                if mset == 'occ' and nocc == 1:
                    out[key] = dict(empty=True)
                    continue
                r = run_invariance(ctx, primes, quantity, d)
                r['P_occ_kept_max_abs'] = kept
                out[key] = r
    return out


def main():
    rng = np.random.default_rng(20261108)
    report = dict(grid=GRID, tol=TOL)
    for ds in DATA:
        data = contexts(*ds)
        tag = f'{ds[0]}D_n{ds[1]}'
        r = dict(S1=s1(data), S2=s2(data), S3=s3(data, rng), S4=s4(data, rng))
        report[tag] = r
        print(tag, 'S1 worst residual named', max(v[p]['relative_residual'] for v in r['S1'].values() for p in v if p.startswith('named ')),
              'named+words', max(v[p]['relative_residual'] for v in r['S1'].values() for p in v if p.startswith('named_and')),
              '| S2', {k: v for k, v in r['S2'].items() if k != 'combinations_in_span_A'},
              '| S3 invariant combos', sum(len(v['invariant_combinations']) for v in r['S3'].values()),
              'min change', min((v['max_relative_change'] for v in r['S3'].values()), default=None),
              '| S4 invariant combos', {k.split(' ', 1)[1]: len(v['invariant_combinations']) for k, v in r['S4'].items() if 'empty' not in v},
              flush=True)
        write(HERE/'results'/'band_sums.json', report)


if __name__ == '__main__':
    main()
