"""Phase 5 Task D: the trace-level formula of each energy block, by a fit (D1, ML route) and by exact substitution (D2).

python d_trace.py library   D1: rule-generated trace library per block, reduced to an independent spanning subset
                            -> d1_library_frozen.json (commit before the fit)
python d_trace.py fit       D1: least squares with one pruning pass per block on the frozen library -> results/d1_fit.json
python d_trace.py compare   D2 (exact), D1 against D2 as functions, the frozen correction formula against the labels
                            -> results/d_compare.json, correction_trace_frozen.json (commit)

Blocks (Task C, Phase 4b monomials): energy factor over (ε^γ − ε^ν) times a geometric coefficient G:
  '1'       (ε^γ − ε^ν)/(ε^γ − ε^ν) = 1                 count-4 traces, bands ν, γ
  'w^μ'     (ε^μ − ε^ν)/(ε^γ − ε^ν), one μ ∉ {ν, γ}      count-4 traces, bands ν, γ, μ (μ present)
  'v^b'     v^b_a/(ε^γ − ε^ν), b = ν, γ, μ               count-3 traces (the letter a on i, j, h or k), bands ν, γ (and μ)
  '∂∂ε^b'   ∂_a∂_cε^b/(ε^γ − ε^ν), b = ν, γ              count-2 traces (a, c on two of i, j, h, k), bands ν, γ
Target: G from Task C (cache/blocks_<case>.npz): the coefficient of the block's energy variable, as a tensor in the energy
letters and (i, j, h, k), for every pair (and μ). Data: the six Task C data sets (2D and 3D, n = 4, 5, 6), 16 points each.

D1 library, by rule (the B.4 trace shape of Phase 4a): Re and Im of Tr[P^ν ∂^T P^λ ∂^B P^γ ∂^{T′} P^{λ′}], λ, λ′ in the block's
bands, the block's free letters distributed over T, B, T′ in every way; energy letters in every placement among the slots
i, j, h, k. A column is the indicator of its energy letters (they must equal the energy variable's letters) times the trace,
antisymmetrized in i, j and symmetrized in h, k (weights ¼, sign −1 per i, j exchange), as the label. Rows: tensor-identity
rows (data set, pair, μ, energy letters, letter assignment, point), at least 3.5 rows per column. Reduction: greedy
independent subset in the order two-state before three-state, generation order within (fit_tools.basis).
D2 (exact): from the trace form of Appendix B3 and the expansion of Appendix B4,
  correction = (1/(12 (ε^γ − ε^ν))) (Re[Tr[P^ν ∂_h∂_k∂_iH e^{γν}_j]] − Re[Tr[P^ν ∂_h∂_k∂_jH e^{γν}_i]]),
  e^{γν}_j = i P^γ ∂_jP^ν P^ν, so Re[Tr[P^ν X e^{γν}_j]] = −Im[Tr[P^ν X P^γ ∂_jP^ν]];
  ∂_h∂_k∂_iH = Σ_α Σ_{S ⊆ {i, h, k}} ∂^Sε^α ∂^{T}P^α (T the complement; Leibniz over positions).
  The two terms are each other's −(i ↔ j) image, and each is symmetric in h, k, so the correction is
  −(1/6)/(ε^γ − ε^ν) × the projected column of Σ_α Σ_S ∂^Sε^α Im[Tr[P^ν ∂^TP^α P^γ ∂_jP^ν]].
  Band selection: P^ν P^α P^γ = 0 for every α, and P^ν ∂_aP^α P^γ = 0 for α ∉ {ν, γ}. The ε^ν part of the zeroth order
  cancels by completeness (Σ_α ∂ⁿP^α = 0), so ε^γ → ε^γ − ε^ν (block '1') and ε^μ → ε^μ − ε^ν (block 'w^μ').
"""
import ast
import itertools
import json
import math
import sys
from fractions import Fraction
import numpy as np
from common5 import HERE, RESULTS, models, build, write, read, sha256, log
from qgeom.geometry.multiband_jets import model_band_jets
from qgeom.geometry import multistate_invariants as mi
from labels import pairs, multisets
import fit_tools as ft

LET = 'ijhk'
GROUP = [((0, 1, 2, 3), 1), ((1, 0, 2, 3), -1), ((0, 1, 3, 2), 1), ((1, 0, 3, 2), -1)]
BLOCKS = [
    dict(name='1', kind='1', role=None, bands=('n', 'g'), energy=0),
    dict(name='w^μ', kind='w', role='m', bands=('n', 'g', 'm'), energy=0),
    dict(name='v^ν', kind='d', role='n', bands=('n', 'g'), energy=1),
    dict(name='v^γ', kind='d', role='g', bands=('n', 'g'), energy=1),
    dict(name='v^μ', kind='d', role='m', bands=('n', 'g', 'm'), energy=1),
    dict(name='∂∂ε^ν', kind='d', role='n', bands=('n', 'g'), energy=2),
    dict(name='∂∂ε^γ', kind='d', role='g', bands=('n', 'g'), energy=2),
]
SYM = dict(n='ν', g='γ', m='μ')
ROWFAC = 3.5
CASES = ['PHU_M5', 'PHU_F1', 'PHU_S1', 'PHU_M12', 'PHU_F3', 'PHU_S6']
LIB = HERE/'d1_library_frozen.json'
FROZEN = HERE/'correction_trace_frozen.json'


# --- columns --------------------------------------------------------------------------------------------------------

def generate(block):
    """Rule-generated trace columns of one block: dict(S (energy slots), word, part)."""
    out, seen = [], set()
    for S in itertools.combinations(range(4), block['energy']):
        free = [s for s in range(4) if s not in S]
        for dist in itertools.product(range(3), repeat=len(free)):
            T = tuple(s for s, t in zip(free, dist) if t == 0)
            B = tuple(s for s, t in zip(free, dist) if t == 1)
            T2 = tuple(s for s, t in zip(free, dist) if t == 2)
            for lam, lam2 in itertools.product(block['bands'], repeat=2):
                if 'm' in block['bands'] and 'm' not in (lam, lam2):
                    continue
                word = (('n', ()), (lam, T), ('g', B), (lam2, T2))
                key = (S, word)
                if key in seen:
                    continue
                seen.add(key)
                for part in ('Re', 'Im'):
                    out.append(dict(S=S, word=word, part=part))
    return out


def content(col):
    return 'three' if any(b == 'm' for b, _ in col['word']) else 'two'


def render(block, col):
    f = lambda b, T: (f'P^{SYM[b]}' if not T else f'∂_{"".join(LET[s] for s in T)}P^{SYM[b]}')
    e = ''
    if block['energy'] == 1:
        e = f'v^{SYM[block["role"]]}_{LET[col["S"][0]]} '
    elif block['energy'] == 2:
        e = f'∂_{LET[col["S"][0]]}∂_{LET[col["S"][1]]}ε^{SYM[block["role"]]} '
    elif block['kind'] == 'w':
        e = '(ε^μ − ε^ν) '
    else:
        e = '(ε^γ − ε^ν) '
    pre = 'Σ_{μ∉{ν,γ}} ' if 'm' in block['bands'] else ''
    return f'{pre}{e}{col["part"]}[Tr[{" ".join(f(b, T) for b, T in col["word"])}]] / (ε^γ − ε^ν)'


def col_value(ctx, col, bmap, axes, I):
    """Projected column value (points,) for band map bmap, letter values axes = (i, j, h, k), energy letters I (sorted)."""
    total = np.zeros(ctx['energies'].shape[:-1])
    for perm, sign in GROUP:
        ax = tuple(axes[perm[s]] for s in range(4))
        if tuple(sorted(ax[s] for s in col['S'])) != I:
            continue
        expr = [(1, tuple((bmap[b], tuple(sorted(ax[s] for s in T))) for b, T in col['word']))]
        w = mi.evaluate(ctx, expr)
        total = total+sign*(w.real if col['part'] == 'Re' else w.imag)
    return .25*total


def block_value(ctx, block, col, bmap, axes):
    """Block-form term at the model's own energies: projected (energy factor) x part(Tr[word]) / (ε^γ − ε^ν); the energy
    factor is ε^γ − ε^ν (block '1'), ε^μ − ε^ν ('w^μ') or the energy jet of the block's band at the letters S."""
    E = ctx['eps']
    total = np.zeros(ctx['energies'].shape[:-1])
    for perm, sign in GROUP:
        ax = tuple(axes[perm[s]] for s in range(4))
        if block['kind'] == '1':
            f = E[bmap['g']][()]-E[bmap['n']][()]
        elif block['kind'] == 'w':
            f = E[bmap['m']][()]-E[bmap['n']][()]
        else:
            f = E[bmap[block['role']]][tuple(sorted(ax[s] for s in col['S']))]
        w = mi.evaluate(ctx, [(1, tuple((bmap[b], tuple(sorted(ax[s] for s in T))) for b, T in col['word']))])
        total = total+sign*f*(w.real if col['part'] == 'Re' else w.imag)
    return .25*total/(E[bmap['g']][()]-E[bmap['n']][()])


def block_formula_value(ctx, bterms, nu, ga, axes, n):
    """The correction from the block form (internal sums over μ explicit)."""
    others = [m for m in range(n) if m not in (nu, ga)]
    out = 0.
    for block in BLOCKS:
        for c, col in bterms[block['name']]:
            for m in (others if 'm' in block['bands'] else [None]):
                bmap = dict(n=nu, g=ga) if m is None else dict(n=nu, g=ga, m=m)
                out = out+float(c)*block_value(ctx, block, col, bmap, axes)
    return out


def frozen_blocks():
    """{block: [(Fraction, col)]} of the frozen correction (block form)."""
    f = read(FROZEN)['block_terms']
    return {k: [(Fraction(t['fraction']), dict(S=tuple(t['S']), word=tuple((w[0], tuple(w[1])) for w in t['word']), part=t['part']))
                for t in v] for k, v in f.items()}


# --- data -----------------------------------------------------------------------------------------------------------

def load_sets():
    sets = models()
    meta = read(RESULTS/'c_blocks.json')['models']
    out = []
    for case in CASES:
        z = np.load(HERE/meta[case]['file'])
        assert sha256(HERE/meta[case]['file']) == meta[case]['sha256'], case
        p = sets[case]
        ctx = model_band_jets(build(p), z['k'], 4, h_order=4)     # traces with up to four derivatives on one projector
        var = [(int(b), tuple(ast.literal_eval(str(s)))) for b, s in zip(z['var_band'], z['var_index'])]
        out.append(dict(case=case, p=p, ctx=ctx, G=z['G'], G1=z['G1'], var=var, pairs=[tuple(x) for x in z['pairs']]))
    return out


def row_blocks(ds, block):
    """All (pair index, bmap, I, axes) of one data set for a block."""
    d, n = ds['p']['dimension'], ds['p']['bands']
    out = []
    Is = [()] if block['energy'] == 0 else [tuple(x) for x in multisets(d, block['energy'])]
    axes = [(i, j, h, k) for i in range(d) for j in range(d) for h, k in multisets(d, 2)]
    for t, (nu, ga) in enumerate(ds['pairs']):
        mus = [m for m in range(n) if m not in (nu, ga)] if 'm' in block['bands'] else [None]
        for mu in mus:
            bmap = dict(n=nu, g=ga) if mu is None else dict(n=nu, g=ga, m=mu)
            for I in Is:
                for ax in axes:
                    out.append((t, bmap, I, ax))
    return out


def target(ds, block, t, bmap, I, ax):
    d = ds['p']['dimension']
    c = list(multisets(d, 2)).index(tuple(sorted(ax[2:])))
    if block['kind'] == '1':
        return ds['G1'][:, t, ax[0], ax[1], c]
    band = bmap[block['role']]
    return ds['G'][ds['var'].index((band, I)), :, t, ax[0], ax[1], c]


def rows(sets, block, cols, nb, rng):
    X, Y = [], []
    for ds in sets:
        allb = row_blocks(ds, block)
        sel = rng.choice(len(allb), min(nb, len(allb)), replace=False)
        for s in sorted(sel):
            t, bmap, I, ax = allb[s]
            X.append(np.stack([col_value(ds['ctx'], c, bmap, ax, I) for c in cols], -1))
            Y.append(target(ds, block, t, bmap, I, ax))
    return np.concatenate(X), np.concatenate(Y)


def blocks_per_set(ncols, sets):
    return max(40, math.ceil(ROWFAC*ncols/(len(sets)*16))+5)


# --- D1 -------------------------------------------------------------------------------------------------------------

def run_library():
    rng = np.random.default_rng(20261125)
    sets = load_sets()
    lib = dict(note='Phase 5 Task D1: rule-generated trace library per block, reduced to an independent spanning subset; '
                    'frozen before the fit.', blocks=[])
    for block in BLOCKS:
        cols = generate(block)
        nb = blocks_per_set(len(cols), sets)
        X, _ = rows(sets, block, cols, nb, rng)
        order = sorted(range(len(cols)), key=lambda c: (('two', 'three').index(content(cols[c])), c))
        kept = ft.basis(X, order)
        s = np.sqrt(np.mean(X**2, 0))
        zero = int((s <= 1e-12*s.max()).sum())
        lib['blocks'].append(dict(block=block['name'], generated=len(cols), identically_zero=zero, independent=len(kept),
                                  rows=int(X.shape[0]), columns=[dict(S=list(cols[c]['S']), word=[[b, list(T)] for b, T in cols[c]['word']],
                                                                     part=cols[c]['part'], name=render(block, cols[c])) for c in kept]))
        log(f"D1 library {block['name']}: generated {len(cols)}, zero {zero}, independent {len(kept)}, rows {X.shape[0]} "
            f"({X.shape[0]*X.shape[1]*8/2**20:.0f} MB)")
        for ds in sets:
            mi.clear_cache(ds['ctx'])
    write(LIB, lib)
    log(f'frozen library {LIB.name}: SHA-256 {sha256(LIB)}')


def frozen_library():
    lib = read(LIB)
    out = {}
    for b in lib['blocks']:
        out[b['block']] = [dict(S=tuple(c['S']), word=tuple((w[0], tuple(w[1])) for w in c['word']), part=c['part'], name=c['name'])
                           for c in b['columns']]
    return out


def run_fit():
    sets = load_sets()
    lib = frozen_library()
    out = dict(library_sha256=sha256(LIB), blocks=[])
    for block in BLOCKS:
        cols = lib[block['name']]
        nb = blocks_per_set(len(cols), sets)
        X, Y = rows(sets, block, cols, nb, np.random.default_rng(20261126))
        Xv, Yv = rows(sets, block, cols, nb, np.random.default_rng(20261127))
        res = ft.fit(X, Y, [c['name'] for c in cols])
        res['rational_residual'] = ft.rational_residual(X, Y, res)
        res['validation_residual'] = ft.rational_residual(Xv, Yv, res)
        res.pop('coefficients')
        for t in res['terms']:
            t['spec'] = dict(S=list(cols[t['index']]['S']), word=[[b, list(T)] for b, T in cols[t['index']]['word']],
                             part=cols[t['index']]['part'])
        out['blocks'].append(dict(block=block['name'], columns=len(cols), rows=int(len(Y)), **res))
        log(f"D1 fit {block['name']}: {len(cols)} columns, rows {len(Y)}; {res['n_terms']} terms; residual {res['residual']:.1e}, "
            f"rational {res['rational_residual']:.1e}, validation {res['validation_residual']:.1e}")
        for t in res['terms']:
            log(f"     {t['fraction']:>7}  {t['column']}")
        for ds in sets:
            mi.clear_cache(ds['ctx'])
        write(RESULTS/'d1_fit.json', out)


# --- D2 -------------------------------------------------------------------------------------------------------------

def d2_terms():
    """{block: [(Fraction, col)]} of the exact derivation (header). Letters: slot 0 = i, 1 = j, 2 = h, 3 = k."""
    out = {b['name']: [] for b in BLOCKS}
    vi = (0, 2, 3)
    for r in range(0, 3):
        for S in itertools.combinations(vi, r):
            T = tuple(s for s in vi if s not in S)
            for alpha in ('n', 'g', 'm'):
                if r == 2 and alpha == 'm':
                    continue                        # P^ν ∂_aP^μ P^γ = 0 (band selection)
                if r == 0:
                    if alpha == 'n':
                        continue                    # ε^ν: weight ε^ν − ε^ν = 0 after completeness
                    name = '1' if alpha == 'g' else 'w^μ'
                else:
                    name = {1: 'v^', 2: '∂∂ε^'}[r]+SYM[alpha]
                col = dict(S=S, word=(('n', ()), (alpha, T), ('g', ()), ('n', (1,))), part='Im')
                out[name].append((Fraction(-1, 6), col))
    # merge columns equal under the h, k symmetrization (S or T related by exchanging slots 2 and 3)
    merged = {}
    for name, terms in out.items():
        acc = {}
        for c, col in terms:
            sw = lambda x: tuple(sorted({2: 3, 3: 2}.get(s, s) for s in x))
            alt = dict(S=sw(col['S']), word=tuple((b, sw(T)) for b, T in col['word']), part=col['part'])
            key = min(json.dumps([col['S'], col['word']]), json.dumps([alt['S'], alt['word']]))
            if key in acc:
                acc[key] = (acc[key][0]+c, acc[key][1])
            else:
                acc[key] = (c, col)
        merged[name] = list(acc.values())
    return merged


def frozen_schema(d2):
    """The correction in the schema of fourth_order/g_formula_frozen.json (raw energies over (ε^γ − ε^ν)², for the Phase 4b
    block and translation code): 1/(ε^γ − ε^ν) = (ε^γ − ε^ν)/(ε^γ − ε^ν)², and the energies of block '1' and 'w^μ' as
    raw energies (ε^γ, ε^μ, with the cancelling ε^ν terms of every band restored: Σ_α ε^α T^α with α = ν, γ, μ)."""
    terms = []
    for name, ts in d2.items():
        for c, col in ts:
            S = list(col['S'])
            alpha = col['word'][1][0]
            vis = [(alpha, S)]
            if name == '1':
                vis = [('g', S), ('n', S)]          # (ε^γ − ε^ν) T: the ν term has the word with P^ν in place of P^γ
            for vb in vis:
                word = [list(w) for w in col['word']]
                word = [[w[0], list(w[1])] for w in word]
                coef = c
                if name == '1' and vb[0] == 'n':
                    word[1][0] = 'n'
                for vj, s in (('g', 1), ('n', -1)):
                    spec = dict(vi=[vb[0], S], vj=[vj, []], word=word, den=[], power=2, part='Im',
                                bands=[word[1][0], 'n'])
                    terms.append(dict(fraction=str(coef*s), spec=spec))
    return terms


def run_compare():
    sets = load_sets()
    d2 = d2_terms()
    fit = {b['block']: b for b in read(RESULTS/'d1_fit.json')['blocks']}
    out = dict(blocks=[])
    rng = np.random.default_rng(20261128)
    for block in BLOCKS:
        f = fit[block['name']]
        d1 = [(Fraction(t['fraction']), dict(S=tuple(t['spec']['S']), word=tuple((w[0], tuple(w[1])) for w in t['spec']['word']),
                                             part=t['spec']['part'])) for t in f['terms']]
        cols = [c for _, c in d1]+[c for _, c in d2[block['name']]]
        nb = 60
        X, Y = rows(sets, block, cols, nb, rng)
        v1 = X[:, :len(d1)]@np.array([float(c) for c, _ in d1])
        v2 = X[:, len(d1):]@np.array([float(c) for c, _ in d2[block['name']]])
        scale = float(np.abs(Y).max())
        r = dict(block=block['name'], d1_terms=len(d1), d2_terms=len(d2[block['name']]), rows=int(len(Y)),
                 d1_vs_d2=float(np.abs(v1-v2).max()/scale), d2_vs_target=float(np.abs(v2-Y).max()/scale),
                 d1_vs_target=float(np.abs(v1-Y).max()/scale),
                 d2=[dict(fraction=str(c), column=render(block, col)) for c, col in d2[block['name']]],
                 d1=[dict(fraction=str(c), column=render(block, col)) for c, col in d1])
        # D2 columns in the D1 kept columns of this block (the relations that map one onto the other)
        if len(d1):
            A = X[:, :len(d1)]
            rel = []
            for t, (c, col) in enumerate(d2[block['name']]):
                y = X[:, len(d1)+t]
                coef, *_ = np.linalg.lstsq(A, y, rcond=None)
                fr = [Fraction(float(x)).limit_denominator(1000) for x in coef]
                res = float(np.linalg.norm(A@np.array([float(x) for x in fr])-y)/max(np.linalg.norm(y), 1e-300))
                rel.append(dict(d2_column=render(block, col), in_d1_columns={render(block, d1[s][1]): str(fr[s]) for s in range(len(fr)) if fr[s] != 0},
                                residual=res))
            r['d2_in_d1'] = rel
        out['blocks'].append(r)
        log(f"compare {block['name']}: D1 {len(d1)} terms, D2 {r['d2_terms']} terms; D1 vs D2 {r['d1_vs_d2']:.1e}; "
            f"D2 vs target {r['d2_vs_target']:.1e}")
        for ds in sets:
            mi.clear_cache(ds['ctx'])
    # the frozen formula (raw-energy schema) against the B1 labels
    terms = frozen_schema(d2)
    write(FROZEN, dict(note='Phase 5: the trace-level correction (conserved minus midpoint current, order-q² term), '
                            'from the exact route D2 (agreed with the fit D1); schema of fourth_order/g_formula_frozen.json; '
                            'frozen before any held-out evaluation.', terms=terms,
                       blocks={k: [dict(fraction=str(c), column=render(next(b for b in BLOCKS if b['name'] == k), col)) for c, col in v]
                               for k, v in d2.items()},
                       block_terms={k: [dict(fraction=str(c), S=list(col['S']), word=[[w[0], list(w[1])] for w in col['word']],
                                             part=col['part']) for c, col in v] for k, v in d2.items()}))
    out['frozen'] = dict(file=FROZEN.name, sha256=sha256(FROZEN), terms=len(terms))
    out['frozen_vs_labels'] = frozen_vs_labels()
    write(RESULTS/'d_compare.json', out)
    log(f"frozen {FROZEN.name}: {len(terms)} terms, SHA-256 {out['frozen']['sha256']}; against the B1 labels {out['frozen_vs_labels']}")


def frozen_terms():
    """[(Column of fourth_order/label_library, Fraction)] of the frozen correction formula."""
    import g_fit as gf
    return [(gf.spec_column(t['spec']), Fraction(t['fraction'])) for t in read(FROZEN)['terms']]


def frozen_vs_labels(cases=('PHU_M1', 'PHU_M12', 'PHU_F3', 'PHU_S1', 'PHU_S4', 'PHU_S6'), points=32):
    """Frozen correction (label_library.value with fourth_order's antisymmetrization) against the stored B1 labels."""
    import label_library as ll
    terms = frozen_terms()
    sets = models()
    meta = read(RESULTS/'b_labels.json')['models']
    rng = np.random.default_rng(20261129)
    out = {}
    for case in cases:
        z = np.load(HERE/meta[case]['file'])
        sel = rng.choice(len(z['k']), points, replace=False)
        p = sets[case]
        d = p['dimension']
        ctx = model_band_jets(build(p), z['k'][sel], 3)
        bterms = frozen_blocks()
        err = err_b = scale = 0.
        for t, (nu, ga) in enumerate(pairs(p['bands'])):
            for ax in itertools.product(range(d), repeat=4):
                f = sum(float(c)*ll.value(ctx, col, nu, ga, ax) for col, c in terms)
                fb = block_formula_value(ctx, bterms, nu, ga, ax, p['bands'])
                y = z['C2'][sel, t, ax[0], ax[1], list(multisets(d, 2)).index(tuple(sorted(ax[2:])))]
                err, err_b = max(err, float(np.abs(f-y).max())), max(err_b, float(np.abs(fb-y).max()))
                scale = max(scale, float(np.abs(y).max()))
        big = max(float(np.abs(ctx['P'][b][a]).max()) for b in range(p['bands']) for a in ctx['P'][b] if len(a) == 3)
        mi.clear_cache(ctx)
        out[case] = dict(block_form=err_b/scale, raw_energy_schema=err/scale, largest_third_derivative_of_P_over_largest_correction=big/scale)
    return out


if __name__ == '__main__':
    dict(library=run_library, fit=run_fit, compare=run_compare)[sys.argv[1]]()
