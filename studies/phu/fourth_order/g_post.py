"""Phase 4a Task G, part 3: unoccupied-split test, state-content census of the label, held-out evaluation (run once).

python g_post.py split    -> results/g_split.json
python g_post.py census   -> results/g_census.json
python g_post.py heldout  -> results/g_heldout.json   (PHU_V1-V9; only after the frozen formula is committed)

Frozen formula: g_formula_frozen.json (commit a1217b6). Its terms are grouped by state content (two-, three-, four-state).
Only the count-4 traces (terms whose energy factors carry no momentum derivative) belong to the fourth-order census; the
traces of terms with velocity or acceleration factors have derivative count 3 or 2 and are counted separately.
Unoccupied split (as Phase 3b T3): H′ = Σ_{ν∈occ} ε^ν P^ν + P^u M P^u + E₀ P^u keeps every occupied P^ν[k] and ε^ν[k] and
changes how the unoccupied subspace splits into bands (studies/phu/interband/split_model.py). For each band-summed part
Σ_{ν∈occ} Σ_{γ∉occ} (terms of one content), the relative change between H and H′; three draws of M per pattern; development
n = 4, 5, 6 (normal gaps), every occupation pattern with 1 … 3 occupied bands (non-adjacent included); grids 2D N = 6, 3D N = 3.
State-content census: the geometric traces of the formula's terms (each summand before its band sums, with the summed
bands as group labels; every placement of the letters) against the census spaces of their group (census.py on the same data
set): rank beyond B (lower groups + products), and the number remaining after L0, L1, L2. This is a span test (ranks and
residuals only).
Held-out: the frozen formula against the exact labels on PHU_V1-V9, pair-resolved (every ordered pair, 24 letter assignments)
and band-summed (every pattern with 1 … 3 occupied bands); grids 2D N = 8, 3D N = 4.
"""
import itertools
import sys
import numpy as np
from common import HERE, models, write, build, grid
import g_fit as gf
import label_library as ll
import census_tools as ct
import census as cs
sys.path.insert(1, str(HERE.parent/'interband'))
from split_model import split_context  # noqa: E402
from labels import pair_coefficients, jet_context  # noqa: E402
from library_eval import axes_list  # noqa: E402
from qgeom.geometry import multistate_invariants as mi  # noqa: E402

SIZES = {4: (1, 2), 5: (1, 2, 3), 6: (1, 2, 3)}


def parts(terms):
    out = {'two-state terms': [], 'three-state terms': [], 'four-state terms': []}
    for col, c in terms:
        out[f'{col.content}-state terms'].append((col, c))
    out['whole label'] = terms
    return out


def summed(ctx, part, occ, ax, n):
    return sum(gf.formula_value(ctx, part, nu, ga, ax) for nu in occ for ga in range(n) if ga not in occ)


def run_split():
    terms = gf.frozen()
    P = parts(terms)
    rng = np.random.default_rng(20261145)
    out = {}
    only = sys.argv[2:]
    for p in gf.dev_params((4, 5, 6)):
        if p['category'] == 'small_gap' or (only and p['case_id'] not in only):
            continue
        d, n = p['dimension'], p['bands']
        model = build(p)
        k = grid({2: 6, 3: 3}[d], d).reshape(-1, d)
        ctx = jet_context(model, k, 3)
        axs = axes_list(d, 2)
        axs = [axs[t] for t in rng.choice(len(axs), 6, replace=False)]
        res = {name: [] for name in P}
        for occ in gf.occupations(n, SIZES[n]):
            for draw in range(3):
                for attempt in range(6):
                    try:
                        ctx2, _ = split_context(model, k, list(occ), 3, seed=int(rng.integers(1 << 30)))
                        break
                    except ValueError:      # the split jets failed the absolute Hermiticity check (1e-12) of projector_jets
                        ctx2 = None
                if ctx2 is None:
                    continue
                occ2 = list(range(len(occ)))
                for name, part in P.items():
                    if not part:
                        continue
                    a = np.concatenate([summed(ctx, part, occ, ax, n) for ax in axs])
                    b = np.concatenate([summed(ctx2, part, occ2, ax, n) for ax in axs])
                    if np.linalg.norm(a) > 0:
                        res[name].append(float(np.linalg.norm(b-a)/np.linalg.norm(a)))
                mi.clear_cache(ctx2)
        mi.clear_cache(ctx)
        out[p['case_id']] = {name: dict(min=min(v), max=max(v)) for name, v in res.items() if v}
        print(p['case_id'], d, n, {k_: f"{v['min']:.1e}..{v['max']:.1e}" for k_, v in out[p['case_id']].items()}, flush=True)
    write(HERE/'results'/('g_split_rest.json' if only else 'g_split.json'), out)


MAP_B = dict(n='nu', g='ga', m='mu', l='la')
MAP_L = {0: 'a', 1: 'i', 2: 'j', 3: 'k'}


def trace_count(col):
    return sum(len(T) for _, T in col.word)


def trace_columns(terms, content):
    """Count-4 geometric traces of the terms of one content (the terms whose energy factors carry no derivative)."""
    cols = []
    for col, _ in terms:
        if col.content != content or trace_count(col) != 4:
            continue
        F = tuple(cs.GL[:{'two': 2, 'three': 3, 'four': 4}[content]])
        for perm in itertools.permutations(range(4)):
            word = tuple((MAP_B[b], tuple(sorted(MAP_L[perm[s]] for s in T))) for b, T in col.word)
            cols += [ct.trace_col(word, p, F) for p in ('re', 'im')]
    return ct.unique(cols)


def run_census():
    terms = gf.frozen()
    rng = np.random.default_rng(20261146)
    out = dict(terms_by_content_and_trace_count={f'{c}-state, trace count {k}': sum(1 for col, _ in terms if col.content == c and
                                                                               trace_count(col) == k)
                                                 for c in ('two', 'three', 'four') for k in (2, 3, 4)})
    print(out, flush=True)
    for d, n in ((3, 5),):
        res, data, kept, state = cs.run_dataset(d, n, rng, lambda s: print(s, flush=True))
        r = {}
        for f, content in ((2, 'two'), (3, 'three'), (4, 'four')):
            cols = trace_columns(terms, content)
            st = state[f]
            X = ct.evaluate(cols, st['blocks'])
            Xn, _ = ct.drop_zero(X)
            QB = st['QB']
            beyond_B, _ = ct.rank_beyond(Xn, QB)
            layers = res['groups'][['single', 'two', 'three', 'four'][f-1]]['layers']
            rB = QB.shape[1]
            remain = {}
            for name in ('L0', 'L1', 'L2'):
                U = st['spL'].Q[:, :rB+layers[name]['rank_beyond_B']]
                remain[name], _ = ct.rank_beyond(Xn, U)
            in_traces, _ = ct.rank_beyond(Xn, st['sp'].Q)
            r[content] = dict(label_trace_columns=len(cols), new_functions_beyond_B=beyond_B, remaining_after=remain,
                              outside_census_trace_span=in_traces)
            print(f'{d}D n = {n} {content}: {r[content]}', flush=True)
        out[f'{d}D n = {n}'] = r
    write(HERE/'results'/'g_census.json', out)


def run_heldout():
    terms = gf.frozen()
    rng = np.random.default_rng(20261147)
    out = {}
    for case, p in models('heldout_4a').items():
        d, n = p['dimension'], p['bands']
        ctx = jet_context(build(p), grid({2: 8, 3: 4}[d], d).reshape(-1, d), 3)
        prs = list(itertools.permutations(range(n), 2))
        Yp = {pr: pair_coefficients(ctx, pr[0], pr[1], 2)[2] for pr in prs}
        axs = axes_list(d, 2)
        axs = [axs[t] for t in rng.choice(len(axs), min(24, len(axs)), replace=False)]
        num = den = 0.
        err_bs = scale_bs = 0.
        for ax in axs:
            F = {pr: gf.formula_value(ctx, terms, pr[0], pr[1], ax) for pr in prs}
            Y = {pr: gf.target(Yp[pr], ax) for pr in prs}
            for pr in prs:
                num += float(np.sum((F[pr]-Y[pr])**2))
                den += float(np.sum(Y[pr]**2))
            for occ in gf.occupations(n, SIZES[n]):
                sel = [pr for pr in prs if pr[0] in occ and pr[1] not in occ]
                lab = sum(Y[pr] for pr in sel)
                err_bs = max(err_bs, float(np.abs(sum(F[pr] for pr in sel)-lab).max()))
                scale_bs = max(scale_bs, float(np.abs(lab).max()))
        mi.clear_cache(ctx)
        out[case] = dict(d=d, n=n, category=p['category'], pair_resolved_relative_L2=float(np.sqrt(num/den)),
                         band_summed_worst_pointwise_over_max=err_bs/scale_bs)
        print(case, out[case], flush=True)
    write(HERE/'results'/'g_heldout.json', out)


if __name__ == '__main__':
    dict(split=run_split, census=run_census, heldout=run_heldout)[sys.argv[1]]()
