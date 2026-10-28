"""Phase 3b task T4: intrinsic versus extrinsic two-state quantities (user's definition, conventions v10 Section 3).

python t4_intrinsic.py   (from this folder) -> results/t4_intrinsic.json

Intrinsic: obtainable by an explicit covariant construction from g^{ab}, Omega^{ab} of all pairs (hence g^a,
Omega^a) and their derivatives. Test: linear span with constant coefficients over every point, ordered pair,
letter assignment and model (rank_tools), at third order (one derivative), letters a, i, j, every placement.
  L1: d g, d Omega of (alpha, beta), of alpha, of beta, and sum_{lambda != alpha, beta} of d g, d Omega of
      (alpha, lambda), (beta, lambda) and lambda;
  L2: L1 + X_{pb} (g^kappa)^{-1 bc} Y_{c,qr}, X in {g^{ab}, Omega^{ab}, g^a, Omega^a, g^b, Omega^b}, kappa in {alpha, beta},
      Y in {Gamma^{ab}, Gamma_tilde^{ab}, Gamma^a, Gamma_tilde^a, Gamma^b, Gamma_tilde^b}; the contracted index of X in
      either slot, of Y in any slot; free letters in every placement. Only points where both g^alpha and g^beta
      have condition number < 1e4 (for n = 2 only 2D models, where g^alpha is invertible where Omega^alpha != 0);
  L3: L2 + T^kappa and Im[Q^kappa_{x,yz}] (kappa in {alpha, beta}); by conventions Section 2,
      Im[Q_{a,ij}] = -1/2 (Omega_ab Gamma^b_ij + sum_{a'} Omega_tilde_{aa'} K^{a'}_ij), so L3 spans the sum_{a'} Omega_tilde K
      contractions of alpha and beta.
Controls: Gamma^{ab} and the cyclic part of Im[Torsion^{ab}] in L1; T^alpha in L2 for n = 2 and not for n >= 3.
Targets: T^{ab}; Re[Torsion]; Im[Torsion] cyclic part and non-cyclic part; Re[Xi]; Im[Xi]; Re[K], Im[K] (contorsion).
Labels: order q^0 and q^1, pair-resolved and band-summed (oriented occupation patterns of M5): residual on the
intrinsic library (energy factors x L-columns, from band_library: every column whose geometric form is g, Omega
or their derivatives, plus L2 contractions with unit energy factor) and the dimension of the intersection of the
intrinsic and extrinsic spans (the decomposition is canonical when it is zero).
Jacobian sanity check (n = 2, 3; 3D; one point): ranks of d(intrinsic data)/d(theta) and of
d(intrinsic data, third-order quantity)/d(theta), with theta the Hermitian Taylor coefficients of H up to order 3;
fourth-order central differences in theta (step 1e-3); intrinsic data = g^{ab}, Omega^{ab} of all pairs and their
first and second derivatives.
Grids 2D N = 6, 3D N = 4.
"""
import itertools
import numpy as np
from common import HERE, models, build, grid, write, read
from library_eval import axes_list
from rank_tools import contexts, matrix, new_functions, fit, rank, scaled
from t1_identities import model_sets
from qgeom.geometry import multistate_invariants as mi
from qgeom.geometry.multiband_jets import band_jets
from qgeom.geometry.projector_jets import multi_indices

GRID = {2: 6, 3: 4}
PERMS = list(itertools.permutations(range(3)))
COND_MAX = 1e4


def ev(ctx, e):
    return mi.evaluate(ctx, e)


def place(perm, axes):
    return tuple(axes[p] for p in perm)

# --- point masks and inverse metrics -----------------------------------------------------------------


def metric(ctx, band):
    d = ctx['dimension']
    return np.stack([np.stack([ev(ctx, mi.single('g', band, (i, j))).real for j in range(d)], -1) for i in range(d)], -2)


def prepare(ctx):
    """Inverse single-state metrics and well-conditioned point masks per band."""
    if '_ginv' in ctx:
        return
    ctx['_ginv'], ctx['_good'] = {}, {}
    for b in range(ctx['bands']):
        g = metric(ctx, b)
        c = np.linalg.cond(g)
        ctx['_good'][b] = c < COND_MAX
        ctx['_ginv'][b] = np.linalg.inv(np.where(ctx['_good'][b][:, None, None], g, np.eye(g.shape[-1])))

# --- columns ------------------------------------------------------------------------------------------


def two_d(name, pair, perm):
    """d_x (two-state or single-state second-order form)_{yz} at placement (x, y, z); pair = slots of (alpha, beta)."""
    def f(ctx, bands, axes):
        x, y, z = place(perm, axes)
        b = tuple(bands[s] for s in pair)
        e = mi.two_state(name+'_ab', b[0], b[1], (y, z)) if len(b) == 2 else mi.single(name, b[0], (y, z))
        return ev(ctx, mi.derivative(e, (x,))).real
    return f


def summed_d(name, which, perm):
    """sum_{lambda != alpha, beta} d_x form_{yz} of (alpha, lambda), (beta, lambda) or lambda."""
    def f(ctx, bands, axes):
        x, y, z = place(perm, axes)
        tot = np.zeros(ctx['energies'].shape[:-1])
        for l in range(ctx['bands']):
            if l in bands:
                continue
            if which == 'single':
                e = mi.single(name, l, (y, z))
            else:
                e = mi.two_state(name+'_ab', bands[which], l, (y, z))
            tot = tot+ev(ctx, mi.derivative(e, (x,))).real
        return tot
    return f


def L1():
    cols = {}
    for perm in PERMS:
        for name in ('g', 'Omega'):
            cols[f'd{name}^ab {perm}'] = two_d(name, (0, 1), perm)
            cols[f'd{name}^a {perm}'] = two_d(name, (0,), perm)
            cols[f'd{name}^b {perm}'] = two_d(name, (1,), perm)
            cols[f'sum d{name}^al {perm}'] = summed_d(name, 0, perm)
            cols[f'sum d{name}^bl {perm}'] = summed_d(name, 1, perm)
            cols[f'sum d{name}^l {perm}'] = summed_d(name, 'single', perm)
    return cols


def second(ctx, kind, bands, idx):
    """g or Omega (two-state of bands = (a, b), or single-state of (a,)) at idx."""
    if len(bands) == 2:
        return ev(ctx, mi.two_state(kind+'_ab', bands[0], bands[1], idx)).real
    return ev(ctx, mi.single(kind, bands[0], idx)).real


def third(ctx, kind, bands, idx):
    """Gamma or Gamma_tilde (two-state or single-state) at idx."""
    if len(bands) == 2:
        return ev(ctx, mi.two_state(kind+'_ab', bands[0], bands[1], idx)).real
    return ev(ctx, mi.single(kind, bands[0], idx)).real


def _tensor2(ctx, kind, bands):
    key = ('t2', kind, bands)
    cache = ctx.setdefault('_tcache', {})
    if key not in cache:
        d = ctx['dimension']
        cache[key] = np.stack([np.stack([second(ctx, kind, bands, (i, j)) for j in range(d)], -1) for i in range(d)], -2)
    return cache[key]                     # (points, d, d)


def _tensor3(ctx, kind, bands):
    key = ('t3', kind, bands)
    cache = ctx.setdefault('_tcache', {})
    if key not in cache:
        d = ctx['dimension']
        cache[key] = np.stack([np.stack([np.stack([third(ctx, kind, bands, (a, i, j)) for j in range(d)], -1)
                                         for i in range(d)], -2) for a in range(d)], -3)
    return cache[key]                     # (points, d, d, d)


def contraction(X, Xslot, kappa, Y, Yslot, perm):
    """X_{.b.} (g^kappa)^{-1 bc} Y_{..c..}: X's contracted slot Xslot in {0, 1}, Y's Yslot in {0, 1, 2};
    free letters (a, i, j) placed by perm into (X free slot, Y free slots in order)."""
    xk, xb = X
    yk, yb = Y

    def f(ctx, bands, axes):
        prepare(ctx)
        key = ('c', X, Xslot, kappa, Y, Yslot, bands)
        cache = ctx.setdefault('_tcache', {})
        if key not in cache:
            xt = _tensor2(ctx, xk, tuple(bands[s] for s in xb))
            if Xslot == 0:
                xt = np.swapaxes(xt, -1, -2)          # now (points, free, contracted)
            yt = _tensor3(ctx, yk, tuple(bands[s] for s in yb))
            yt = np.moveaxis(yt, 1+Yslot, 1)          # (points, contracted, free, free)
            cache[key] = np.einsum('npb,nbc,ncqr->npqr', xt, ctx['_ginv'][bands[kappa]], yt)
        p, q, r = place(perm, axes)
        return cache[key][:, p, q, r]
    return f


def L2_extra():
    cols = {}
    Xs = [(k, b) for k in ('g', 'Omega') for b in ((0, 1), (0,), (1,))]
    Ys = [(k, b) for k in ('Gamma', 'Gamma_tilde') for b in ((0, 1), (0,), (1,))]
    for X in Xs:
        for Y in Ys:
            for kappa in (0, 1):
                for Xslot in (0, 1):
                    for Yslot in (0, 1, 2):
                        for perm in PERMS:
                            cols[f'{X}{Xslot} ginv{kappa} {Y}{Yslot} {perm}'] = contraction(X, Xslot, kappa, Y, Yslot, perm)
    return cols


def L3_extra():
    cols = {}
    for s in (0, 1):
        for perm in PERMS:
            cols[f'T^{s} {perm}'] = (lambda s, perm: lambda ctx, bands, axes:
                                     ev(ctx, mi.single('T', bands[s], place(perm, axes))).real)(s, perm)
            cols[f'ImQ3^{s} {perm}'] = (lambda s, perm: lambda ctx, bands, axes:
                                        ev(ctx, mi.single('ImQ3', bands[s], place(perm, axes))).real)(s, perm)
    return cols

# --- targets -----------------------------------------------------------------------------------------


def part(name, kind):
    def f(ctx, bands, axes):
        v = ev(ctx, mi.two_state(name, bands[0], bands[1], axes))
        return v.real if kind == 'real' else v.imag
    return f


def cyclic_im_torsion(ctx, bands, axes):
    a, i, j = axes
    t = lambda x, y, z: ev(ctx, mi.two_state('Torsion_ab', bands[0], bands[1], (x, y, z))).imag
    return (t(a, i, j)+t(i, j, a)+t(j, a, i))/3


def noncyclic_im_torsion(ctx, bands, axes):
    return part('Torsion_ab', 'imag')(ctx, bands, axes)-cyclic_im_torsion(ctx, bands, axes)


TARGETS = {
    'T^{ab}': part('T_ab', 'real'), 'Re[Torsion]': part('Torsion_ab', 'real'),
    'Im[Torsion] cyclic part': cyclic_im_torsion, 'Im[Torsion] non-cyclic part': noncyclic_im_torsion,
    'Re[Xi]': part('Xi_ab', 'real'), 'Im[Xi]': part('Xi_ab', 'imag'),
    'Re[K]': part('Contorsion_ab', 'real'), 'Im[K]': part('Contorsion_ab', 'imag'),
    'Re[Torsion] totally antisymmetric part': part('Torsion_A_ab', 'real'),
    'Re[Torsion] rest': lambda ctx, bands, axes: part('Torsion_ab', 'real')(ctx, bands, axes)-part('Torsion_A_ab', 'real')(ctx, bands, axes),
}
NEW_TARGETS = ('Re[Torsion] totally antisymmetric part', 'Re[Torsion] rest')
CONTROLS = {
    'control Gamma^{ab} in L1': (part('Gamma_ab', 'real'), 'L1'),
    'control cyclic Im[Torsion] in L1': (cyclic_im_torsion, 'L1'),
    'control T^alpha in L2': (lambda ctx, bands, axes: ev(ctx, mi.single('T', bands[0], axes)).real, 'L2'),
}


MAX_BLOCKS = 300


def good_blocks(ctxs, rng):
    """Blocks (at most MAX_BLOCKS, drawn at random), and the row mask of points where g^alpha and g^beta are
    well conditioned."""
    blks = [(c, bands, axes) for c in ctxs for bands in itertools.permutations(range(c['bands']), 2)
            for axes in itertools.product(range(c['dimension']), repeat=3)]
    if len(blks) > MAX_BLOCKS:
        blks = [blks[i] for i in sorted(rng.choice(len(blks), MAX_BLOCKS, replace=False))]
    masks = []
    for c, bands, _ in blks:
        prepare(c)
        masks.append(c['_good'][bands[0]] & c['_good'][bands[1]])
    return blks, np.concatenate(masks)


def test(mats, y, libs):
    ref = max(np.sqrt(np.mean(m**2, 0)).max() for m in mats.values())
    if np.sqrt(np.mean(y**2)) < 1e-12*ref:
        return 'identically zero'
    return {L: dict(new=new_functions(mats[L], y)[0], residual=fit(mats[L], y[:, 0], [])['residual']) for L in libs}


def run_dataset(params, seed=20261114, only=None):
    ctxs = contexts(params, GRID)
    blks, mask = good_blocks(ctxs, np.random.default_rng(seed))
    libs = dict(L1=L1())
    libs['L2'] = dict(libs['L1'], **L2_extra())
    libs['L3'] = dict(libs['L2'], **L3_extra())
    mats = {}
    for name in ('L1', 'L2', 'L3'):
        extra = {k: v for k, v in libs[name].items() if k not in (libs.get({'L2': 'L1', 'L3': 'L2'}.get(name, ''), {}))}
        m = matrix(extra, blks)[mask]
        mats[name] = m if name == 'L1' else np.concatenate([mats[{'L2': 'L1', 'L3': 'L2'}[name]], m], 1)
    out = dict(points_used=int(mask.sum()), rows_total=int(mask.size), library_ranks={k: rank(v)[0] for k, v in mats.items()})
    for cname, (f, lib) in CONTROLS.items():
        out[cname] = test(mats, matrix({cname: f}, blks)[mask], ('L1', 'L2'))
    for tname, f in TARGETS.items():
        if only and tname not in only:
            continue
        out[tname] = test(mats, matrix({tname: f}, blks)[mask], ('L1', 'L2', 'L3'))
    return out

# --- Jacobian sanity check ---------------------------------------------------------------------------


def jet_quantities(hjets, d, which):
    e, u = np.linalg.eigh(hjets[()])
    ctx = band_jets(hjets, e, u, d, 3)
    n = ctx['bands']
    vals = []
    for a, b in itertools.combinations(range(n), 2):
        if which == 'intrinsic':
            for name in ('g_ab', 'Omega_ab'):
                for c in itertools.product(range(d), repeat=2):
                    ex = mi.two_state(name, a, b, c)
                    vals.append(ev(ctx, ex).real)
                    for x in range(d):
                        vals.append(ev(ctx, mi.derivative(ex, (x,))).real)
                        for y in range(x, d):
                            vals.append(ev(ctx, mi.derivative(ex, (x, y))).real)
        else:
            for c in itertools.product(range(d), repeat=3):
                v = ev(ctx, mi.two_state(which, a, b, c))
                vals += [v.real, v.imag]
    return np.concatenate([np.ravel(v) for v in vals])


def jacobian_check(p, rng, step=1e-3):
    d, n = p['dimension'], p['bands']
    from qgeom.geometry.projector_jets import model_jets
    k = rng.uniform(-np.pi, np.pi, (1, d))
    idx = [()]+multi_indices(d, 4)
    base = model_jets(build(p), k, {}, idx)
    params = [(I, r, s, part) for I in [()]+multi_indices(d, 3) for r in range(n) for s in range(r, n)
              for part in ((0,) if r == s else (0, 1))]

    def perturbed(t, which):
        hj = {I: v.copy() for I, v in base.items()}
        I, r, s, prt = t[0]
        e = np.zeros((n, n), dtype=complex)
        e[r, s] = 1 if prt == 0 else 1j
        e = e+e.conj().T if r != s else e
        hj[I] = hj[I]+t[1]*e
        return jet_quantities(hj, d, which)

    def J(which):
        cols = []
        for prm in params:
            f = lambda h: perturbed((prm, h), which)
            cols.append((8*(f(step)-f(-step))-(f(2*step)-f(-2*step)))/(12*step))
        return np.stack(cols, 1)
    Ji = J('intrinsic')
    out = dict(params=len(params), intrinsic_rank=None)
    sv = np.linalg.svd(Ji, compute_uv=False)
    ri = int(np.sum(sv > 1e-7*sv[0]))
    out['intrinsic_rank'] = ri
    out['intrinsic_gap'] = [float(sv[ri-1]/sv[0]), float(sv[ri]/sv[0]) if ri < len(sv) else None]
    for which in ('T_ab', 'Torsion_ab', 'Xi_ab'):
        Jt = J(which)
        both = np.concatenate([Ji, Jt], 0)
        s2 = np.linalg.svd(both, compute_uv=False)
        r2 = int(np.sum(s2 > 1e-7*s2[0]))
        out[which] = dict(rank_with_target=r2, determined=r2 == ri,
                          gap=[float(s2[r2-1]/s2[0]), float(s2[r2]/s2[0]) if r2 < len(s2) else None])
    return out


# --- labels: intrinsic part ---------------------------------------------------------------------------
INTRINSIC_FORMS = {'g', 'Omega', 'dg', 'dOmega', 'ReQ3'}      # Re[Q_{a,ij}] = Gamma_{a,ij}
LABEL_GRID = {2: 5, 3: 3}
LABEL_BLOCKS = 600


def kept_columns(order):
    from qgeom.geometry import band_library as bl
    names = read(HERE/'results'/'t3_span.json')['kept_columns'][str(order)]
    full = {c.name: c for c in bl.generate(order, h_inserted=True, w2=True)}
    return [full[nm] for nm in names]


def is_intrinsic(c):
    return c.form is None or c.form[1] in INTRINSIC_FORMS


def label_contractions(ctx, prs, order):
    """L2 contractions of the pair (nu, gamma) as label columns (unit energy factor), (anti)symmetrized in ij."""
    if order == 0:
        return None
    cols = L2_extra()
    sign = 1
    out = np.zeros((len(prs), len(axes_list(ctx['dimension'], 1)), ctx['energies'].shape[0], len(cols)))
    for a, pr in enumerate(prs):
        for b, ax in enumerate(axes_list(ctx['dimension'], 1)):
            sw = (ax[1], ax[0], ax[2])
            for c, f in enumerate(cols.values()):
                out[a, b, :, c] = .5*(f(ctx, pr, ax)+sign*f(ctx, pr, sw))
    return out


def label_model(p, order):
    from qgeom.geometry.multiband_jets import model_band_jets
    from library_eval import pair_block
    from t3_span import form_values, extra_forms
    d, n = p['dimension'], p['bands']
    ctx = model_band_jets(build(p), grid(LABEL_GRID[d], d).reshape(-1, d), 3)
    prepare(ctx)
    cols = kept_columns(order)
    X, Y, prs = pair_block(p, cols, order, LABEL_GRID, ctx=ctx)
    C = label_contractions(ctx, prs, order)
    ef = extra_forms(order)
    single = {b: {nm: form_values(ctx, 'single', nm, (b,), order, d) for nm in ef['single']} for b in range(n)}
    two = {pr: {nm: form_values(ctx, 'two', nm, pr, order, d) for nm in ef['two']} for pr in itertools.combinations(range(n), 2)}
    good = np.all([ctx['_good'][b] for b in range(n)], 0)
    return dict(X=X, Y=Y, C=C, prs=prs, single=single, two=two, good=good, n=n, cols=cols)


def label_rows(models_out, order, summed, rng):
    """Row matrices (intrinsic without contractions, contractions, extrinsic) and the label, on good points."""
    from library_eval import band_sum, occupations, M5_SIZES
    from t3_span import oriented_mask
    cols = models_out[0]['cols']
    intr = np.array([is_intrinsic(c) and not (c.form and c.form[0] == 'hins') for c in cols])
    extr = np.array([not is_intrinsic(c) and not (c.form and c.form[0] == 'hins') for c in cols])
    if summed:
        orient = oriented_mask(cols)
        intr, extr = intr & orient, extr & orient
    I, Cn, E, Yv = [], [], [], []
    for m in models_out:
        units = [(None, m['X'], m['Y'], m['C'])] if not summed else []
        if summed:
            for occ in occupations(m['n'], M5_SIZES[m['n']]):
                xs = band_sum(m['X'], m['prs'], occ)
                ys = band_sum(m['Y'][..., None], m['prs'], occ)[..., 0]
                cs = band_sum(m['C'], m['prs'], occ) if m['C'] is not None else None
                si = [sum(m['single'][b][nm] for b in occ) for nm in m['single'][0]]
                tw = [sum((m['two'][pr][nm] for pr in itertools.combinations(occ, 2)), 0*m['two'][(0, 1)][nm])
                      for nm in m['two'][(0, 1)]]
                nms_s, nms_t = list(m['single'][0]), list(m['two'][(0, 1)])
                ext_i = [v for nm, v in zip(nms_s, si) if nm in INTRINSIC_FORMS]+[v for nm, v in zip(nms_t, tw) if nm in INTRINSIC_FORMS]
                ext_e = [v for nm, v in zip(nms_s, si) if nm not in INTRINSIC_FORMS]+[v for nm, v in zip(nms_t, tw) if nm not in INTRINSIC_FORMS]
                xi = np.concatenate([xs[..., intr]]+ext_i, -1)
                xe = np.concatenate([xs[..., extr]]+ext_e, -1) if (extr.any() or ext_e) else xs[..., :0]
                units.append((xi[None], xe[None], ys[None], cs[None] if cs is not None else None))
        for u in units:
            if not summed:
                _, x, y, c = u
                xi, xe = x[..., intr], x[..., extr]
            else:
                xi, xe, y, c = u
            g = m['good']
            flat = lambda a: a[:, :, g].reshape(a.shape[0]*a.shape[1]*int(g.sum()), a.shape[-1])
            I.append(flat(xi))
            E.append(flat(xe))
            Yv.append(y[:, :, g].reshape(-1))
            if c is not None:
                Cn.append(flat(c))
    I, E, Yv = np.concatenate(I), np.concatenate(E), np.concatenate(Yv)
    Cn = np.concatenate(Cn) if Cn else I[:, :0]
    if len(Yv) > 60000:
        sel = np.sort(rng.choice(len(Yv), 60000, replace=False))
        I, E, Yv, Cn = I[sel], E[sel], Yv[sel], Cn[sel]
    return I, Cn, E, Yv


def label_decomposition(params):
    rng = np.random.default_rng(20261115)
    out = {}
    for order in (0, 1):
        mods = [label_model(p, order) for p in params]
        for summed in (False, True):
            if summed and all(m['n'] == 2 for m in mods) and order == 0:
                pass
            I, Cn, E, Y = label_rows(mods, order, summed, rng)
            IL2 = np.concatenate([I, Cn], 1)
            rI, rI2, rE = rank(I)[0], rank(IL2)[0], rank(E)[0]
            rIE = rank(np.concatenate([IL2, E], 1))[0]
            key = f"order q^{order} {'band-summed (oriented)' if summed else 'pair-resolved'}"
            out[key] = dict(
                intrinsic_rank_L1=rI, intrinsic_rank_L2=rI2, extrinsic_rank=rE, union_rank=rIE,
                intersection_dimension=rI2+rE-rIE,
                residual_on_intrinsic_L1=fit(I, Y, [])['residual'] if I.shape[1] else 1.,
                residual_on_intrinsic_L2=fit(IL2, Y, [])['residual'] if IL2.shape[1] else 1.,
                residual_on_union=fit(np.concatenate([IL2, E], 1), Y, [])['residual'],
                new_beyond_intrinsic_L2=new_functions(IL2, Y[:, None])[0])
            print('   ', key, {k: (f'{v:.1e}' if isinstance(v, float) else v) for k, v in out[key].items()}, flush=True)
    return out


def dataset_job(args):
    key, params = args
    return key, run_dataset(params)


def main():
    from multiprocessing import Pool
    sets = {}
    for case, p in model_sets().items():
        sets.setdefault((p['dimension'], p['bands']), []).append(p)
    jobs = [(f'{d}D n = {n}', params) for (d, n), params in sorted(sets.items()) if not (n == 2 and d == 3)]
    with Pool(7) as pool:
        report = dict(pool.map(dataset_job, jobs))
    for key, r in report.items():
        print(key, r['library_ranks'], {k: (v if isinstance(v, str) else {L: v_['new'] for L, v_ in v.items()})
                                        for k, v in r.items() if k in CONTROLS or k in TARGETS}, flush=True)
    labels = {}
    groups = dict(general=lambda d, n: n in (4, 5), n3=lambda d, n: n == 3, n2_2D=lambda d, n: n == 2 and d == 2)
    allp = [p for ps in sets.values() for p in ps]
    for g, sel in groups.items():
        print('labels', g, flush=True)
        labels[g] = label_decomposition([p for p in allp if sel(p['dimension'], p['bands'])])
    rng = np.random.default_rng(20261113)
    jac = {}
    for (d, n) in ((3, 2), (3, 3)):
        p = sets[(d, n)][0]
        jac[f'{d}D n = {n} ({p["case_id"]})'] = jacobian_check(p, rng)
        print('Jacobian', d, n, jac[f'{d}D n = {n} ({p["case_id"]})'], flush=True)
    write(HERE/'results'/'t4_intrinsic.json', dict(report=report, labels=labels, jacobian=jac,
                                                   settings=dict(grid=GRID, label_grid=LABEL_GRID, cond_max=COND_MAX,
                                                                 max_blocks=MAX_BLOCKS)))


def antisym_job(args):
    key, params = args
    return key, run_dataset(params, only=NEW_TARGETS)


def main_antisym():
    """Classify the totally antisymmetric part of Re[Torsion] and the rest (user, 2026-10-28); same libraries, blocks and
    seed as main(), so the controls are reproduced too. -> results/t4_antisym.json"""
    from multiprocessing import Pool
    sets = {}
    for case, p in model_sets().items():
        sets.setdefault((p['dimension'], p['bands']), []).append(p)
    jobs = [(f'{d}D n = {n}', params) for (d, n), params in sorted(sets.items()) if not (n == 2 and d == 3)]
    with Pool(7) as pool:
        report = dict(pool.map(antisym_job, jobs))
    for key, r in report.items():
        print(key, {k: r[k] for k in NEW_TARGETS}, flush=True)
    write(HERE/'results'/'t4_antisym.json', dict(report=report, settings=dict(grid=GRID, cond_max=COND_MAX, max_blocks=MAX_BLOCKS)))


if __name__ == '__main__':
    import sys
    main_antisym() if sys.argv[1:] == ['antisym'] else main()
