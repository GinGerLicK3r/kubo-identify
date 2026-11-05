"""Phase 4b Task E: validation of the named order-q² result against the exact labels.

python e_validate.py MODE RESULT N_SOURCE   (RESULT = results/translate_<tag>.json, N_SOURCE = its n)
  pointwise  development models n = 4, 5, 6 (2D and 3D; normal, Chern, small gap): pair-resolved, every ordered pair,
             12 random letter assignments, 16 random points; and band-summed over ν ∈ occ, γ ∉ occ for every occupation
             pattern with 1 … 3 occupied bands (non-adjacent included)          -> results/e_pointwise.json
  finiteq    3 models: the literal summand of manuscript Eq. (23) (observables/interband_kernel.literal_summand) at
             q = ±t u, t = 0.04, 0.02, 0.01; c(t) = (Y[tu] + Y[−tu] − 2 Y[0]) / (2 t²), Richardson in t² twice; compared
             with Y_{ij,hk} u^h u^k of the named result (Einstein sum; the stored components are the symmetric tensor); 3 points, every pair, 3 directions -> results/e_finiteq.json
  universality  n = 6 (PHU_S1-S4, S6): every term of a block with a summed band split into one column per summed band
             (μ ranked by energy among the bands other than ν, γ); least squares on the labels minus the two-state
             blocks; deviation from the tied coefficients                       -> results/e_universality.json
  symmetry   every named term, with its images: real by construction; ij-antisymmetry and hk-symmetry checked
             numerically per term                                                -> results/e_symmetry.json
  heldout    PHU_U1-U9, once, after the result is frozen (as pointwise)         -> results/e_heldout.json
Labels: studies/phu/interband/labels.py (exact series of manuscript Eq. (23); never the expanded formulas).
"""
import itertools
import sys
import numpy as np
from common4b import HERE, models, build, write, log
import named_result as nr
import blocks as bk
import g_fit as gf
from labels import jet_context, pair_coefficients, multisets  # noqa: E402
from library_eval import axes_list  # noqa: E402
from qgeom.observables.interband_kernel import literal_summand  # noqa: E402

SIZES = {4: (1, 2), 5: (1, 2, 3), 6: (1, 2, 3)}


def occupations(n):
    return [occ for s in SIZES[n] for occ in itertools.combinations(range(n), s)]


def compare_model(p, result, rng, n_ax=12, pts=16):
    d, n = p['dimension'], p['bands']
    model = build(p)
    k = rng.uniform(-np.pi, np.pi, (pts, d))
    data = nr.DataK([p], k)
    ctx = jet_context(model, k, 3)
    prs = list(itertools.permutations(range(n), 2))
    Yp = {pr: pair_coefficients(ctx, pr[0], pr[1], 2)[2] for pr in prs}
    axs = axes_list(d, 2)
    axs = [axs[t] for t in rng.choice(len(axs), min(n_ax, len(axs)), replace=False)]
    num = den = err_bs = scale_bs = worst = 0.
    rows = [(0, pr[0], pr[1], ax) for ax in axs for pr in prs]
    V = nr.rows_value(data, rows, result)
    for a, ax in enumerate(axs):
        F = {pr: V[a*len(prs)+t] for t, pr in enumerate(prs)}
        Y = {pr: gf.target(Yp[pr], ax) for pr in prs}
        for pr in prs:
            num += float(np.sum((F[pr]-Y[pr])**2))
            den += float(np.sum(Y[pr]**2))
            worst = max(worst, float(np.abs(F[pr]-Y[pr]).max()))
        for occ in occupations(n):
            sel = [pr for pr in prs if pr[0] in occ and pr[1] not in occ]
            lab = sum(Y[pr] for pr in sel)
            err_bs = max(err_bs, float(np.abs(sum(F[pr] for pr in sel)-lab).max()))
            scale_bs = max(scale_bs, float(np.abs(lab).max()))
    scale = max(float(np.abs(Yp[pr]).max()) for pr in prs)
    return dict(d=d, n=n, category=p['category'], pair_resolved_relative_L2=float(np.sqrt(num/den)),
                pair_resolved_worst_over_max=worst/scale, band_summed_worst_over_max=err_bs/scale_bs)


def run_pointwise(result, heldout=False):
    rng = np.random.default_rng(20261220+int(heldout))
    sets = models('heldout_4b') if heldout else {c: p for c, p in models().items() if p['bands'] in (4, 5, 6)}
    out = {}
    for case, p in sets.items():
        out[case] = compare_model(p, result, rng)
        log(f'{case}: {out[case]}')
    write(HERE/'results'/('e_heldout.json' if heldout else 'e_pointwise.json'), out)


def run_finiteq(result):
    rng = np.random.default_rng(20261221)
    sets = models()
    out = {}
    for case in ('PHU_F3', 'PHU_S3', 'PHU_S6'):
        p = sets[case]
        d, n = p['dimension'], p['bands']
        model = build(p)
        k = rng.uniform(-np.pi, np.pi, (3, d))
        data = nr.DataK([p], k)
        worst = 0.
        for nu, ga in itertools.permutations(range(n), 2):
            for _ in range(3):
                u = rng.normal(size=d)
                u /= np.linalg.norm(u)
                Y0 = literal_summand(model, k, np.zeros(d), nu, ga)
                c = []
                for t in (0.04, 0.02, 0.01):
                    c.append((literal_summand(model, k, t*u, nu, ga)+literal_summand(model, k, -t*u, nu, ga)-2*Y0)/(2*t*t))
                r1 = [(4*c[1]-c[0])/3, (4*c[2]-c[1])/3]
                rich = ((16*r1[1]-r1[0])/15).real
                named = np.zeros_like(rich)
                ms = multisets(d, 2)
                rows = [(0, nu, ga, (i, j, h, kk)) for h, kk in ms for i in range(d) for j in range(d)]
                V = nr.rows_value(data, rows, result)
                for t, (_, _, _, (i, j, h, kk)) in enumerate(rows):
                    named[:, i, j] += (1 if h == kk else 2)*u[h]*u[kk]*V[t]     # Y_{ij,hk} q^h q^k, h ≤ k listed once
                worst = max(worst, float(np.abs(named-rich).max()/max(np.abs(rich).max(), 1e-300)))
        out[case] = dict(d=d, n=n, category=p['category'], worst_relative=worst)
        log(f'{case}: {out[case]}')
    write(HERE/'results'/'e_finiteq.json', out)


def run_universality(result):
    rng = np.random.default_rng(20261222)
    sets = models()
    out = {}
    base = [(b, t) for b, t in result if not any(l in b['fixed'] for l in ('mu', 'la'))]
    split = [(b, t) for b, t in result if any(l in b['fixed'] for l in ('mu', 'la'))]
    for n in (6,):
        ps = [p for p in sets.values() if p['bands'] == n and p['category'] != 'small_gap']
        names, X, Y, tied = [], [], [], []
        for b, terms in split:
            for c, col in terms:
                for r in range(n-2):
                    names.append(f"{b['name']} | {col.display()} [summed band {r+1}]")
                    tied.append(float(c))
        for p in ps:
            d = p['dimension']
            k = rng.uniform(-np.pi, np.pi, (8, d))
            data = nr.DataK([p], k)
            ctx = jet_context(build(p), k, 3)
            prs = list(itertools.permutations(range(n), 2))
            axs = axes_list(d, 2)
            sel = [(prs[t // len(axs)], axs[t % len(axs)]) for t in rng.choice(len(prs)*len(axs), 30, replace=False)]
            rows = [(0, pr[0], pr[1], ax) for pr, ax in sel]
            y = np.concatenate([gf.target(pair_coefficients(ctx, pr[0], pr[1], 2)[2], ax) for pr, ax in sel])
            y = y-nr.rows_value(data, rows, base).reshape(-1)
            cols_ = []
            for b, terms in split:
                for r in range(n-2):
                    cols_.append(nr.block_rows(data, rows, b, [col for _, col in terms], mu_rank=r))
            # column order as `names`: per block, per term, per rank
            blocks_out = []
            t0 = 0
            for b, terms in split:
                per_rank = cols_[t0:t0+n-2]
                t0 += n-2
                for ti in range(len(terms)):
                    for r in range(n-2):
                        blocks_out.append(per_rank[r][:, ti])
            X.append(np.stack(blocks_out, -1))
            Y.append(y)
            log(f"universality n = {n}: {p['case_id']} rows {sum(len(v) for v in Y)}")
        X, Y = np.concatenate(X), np.concatenate(Y)
        coef, *_ = np.linalg.lstsq(X, Y, rcond=None)
        tied = np.array(tied)
        dev = float(np.max(np.abs(coef-tied)/np.maximum(np.abs(tied), 1e-300)))
        sc = np.maximum(np.sqrt(np.mean(X**2, 0)), 1e-300)
        out[f'n = {n}'] = dict(models=[p['case_id'] for p in ps], columns=len(names), rows=len(Y),
                               rank=int(np.linalg.matrix_rank(X/sc, tol=1e-9*np.sqrt(len(Y)))),
                               max_relative_deviation_from_tied=dev, residual=float(np.linalg.norm(X@coef-Y)/np.linalg.norm(Y)))
        log(f'universality n = {n}: {out[f"n = {n}"]}')
    write(HERE/'results'/'e_universality.json', out)


def run_symmetry(result):
    rng = np.random.default_rng(20261223)
    p = models()['PHU_F3']
    d, n = p['dimension'], p['bands']
    k = rng.uniform(-np.pi, np.pi, (8, d))
    data = nr.DataK([p], k)
    worst_a = worst_s = 0.
    bad = []
    for b, terms in result:
        for c, col in terms:
            for nu, ga in ((0, 2), (3, 1)):
                for ax in [tuple(rng.integers(0, d, 4)) for _ in range(6)]:
                    i, j, h, kk = ax
                    v = nr.block_value(data, 0, nu, ga, ax, b, [(1, col)])
                    va = nr.block_value(data, 0, nu, ga, (j, i, h, kk), b, [(1, col)])
                    vs = nr.block_value(data, 0, nu, ga, (i, j, kk, h), b, [(1, col)])
                    s = max(float(np.abs(v).max()), 1e-300)
                    ea, es = float(np.abs(v+va).max())/s, float(np.abs(v-vs).max())/s
                    if s <= 1e-12:              # the component vanishes (e.g. i = j); no ratio
                        continue
                    worst_a, worst_s = max(worst_a, ea), max(worst_s, es)
                    if ea > 1e-12 or es > 1e-12:
                        bad.append(f"{b['name']} | {col.display()}")
    out = dict(model='PHU_F3', terms=sum(len(t) for _, t in result), worst_ij_antisymmetry=worst_a,
               worst_hk_symmetry=worst_s, failing=sorted(set(bad)))
    log(f'symmetry: {out}')
    write(HERE/'results'/'e_symmetry.json', out)


if __name__ == '__main__':
    mode, path, n_src = sys.argv[1], sys.argv[2], int(sys.argv[3])
    res = nr.load(HERE/path, n_src)
    dict(pointwise=lambda: run_pointwise(res), finiteq=lambda: run_finiteq(res), universality=lambda: run_universality(res),
         symmetry=lambda: run_symmetry(res), heldout=lambda: run_pointwise(res, heldout=True))[mode]()
