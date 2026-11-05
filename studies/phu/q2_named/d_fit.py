"""Phase 4b Task D, part 2: one named-level least-squares fit (with one pruning pass) and LASSO once, against the labels.

python d_fit.py -> results/d_fit.json, results/log_d_fit.txt

Library: d_library_frozen.json (rule-generated energy factors × reduced composite named columns; frozen and committed before
this fit). Column = Σ over the images of the energy factor (ij-antisymmetry, hk-symmetry) and over the summed bands μ (λ)
of [energy factor × geometric column] / (ε^γ − ε^ν)². Rows: the exact pair-resolved order-q² labels (manuscript Eq. (23),
studies/phu/interband/labels.py) of the 3D n = 5 development models PHU_F3, F4, D6, random (pair, letter assignment) blocks
at 16 random points per model, 3.5 rows per column; a second, disjoint draw for validation.
Fit: the Phase 3b learner (fit_tools.fit: least squares on RMS-scaled columns, one pruning pass at 1e-8 of the largest
coefficient, refit; fractions with denominators <= 4000). LASSO: the collaborator's solver (discovery.sparse_solvers.lasso,
used unchanged), on the same scaled columns, λ = 1e-6 × max |X^T Y| / rows, once.
Comparison with Task C, block by block: the fitted geometric coefficient Σ_c coef_c × column_c of each energy factor against
the canonical G_M (translate_3D_n5.json) on tensor-identity rows (relative difference); energy factors absent from the
frozen formula must get a zero coefficient.
"""
import itertools
import math
import time
import numpy as np
from common4b import HERE, models, build, read, write, sha256, log
import census_tools as ct
import blocks as bk
import d_library as dlib
import named_result as nr
import g_fit as gf
from fit_tools import fit, rational_residual  # noqa: E402
from labels import jet_context, pair_coefficients  # noqa: E402
from library_eval import axes_list  # noqa: E402
from qgeom.discovery.sparse_solvers import lasso  # noqa: E402

PTS = 16
ROWFAC = 3.5


def label_rows(ps, data, rng, nblocks):
    rows, Y = [], []
    ctxs = [jet_context(build(p), data.k, 3) for p in ps]
    for _ in range(nblocks):
        m = int(rng.integers(len(ps)))
        n, d = ps[m]['bands'], ps[m]['dimension']
        prs = list(itertools.permutations(range(n), 2))
        pr = prs[rng.integers(len(prs))]
        axs = axes_list(d, 2)
        ax = axs[rng.integers(len(axs))]
        rows.append((m, pr[0], pr[1], ax))
        Y.append(gf.target(pair_coefficients(ctxs[m], pr[0], pr[1], 2)[2], ax))
    return rows, np.concatenate(Y)


def main():
    fh = open(HERE/'results'/'log_d_fit.txt', 'w')
    say = lambda s: log(s, fh)
    lib = read(HERE/'d_library_frozen.json')
    say(f"library d_library_frozen.json SHA-256 {sha256(HERE/'d_library_frozen.json')}: {lib['columns_after_reduction']} columns")
    by_name = {b['name']: b for b in dlib.rule_blocks()}
    ps = [models()[c] for c in lib['models']]
    rng = np.random.default_rng(20261231)
    k = rng.uniform(-np.pi, np.pi, (PTS, 3))
    data = nr.DataK(ps, k)
    data.k = k
    cols, names, owner = [], [], []
    for e in lib['blocks']:
        b = by_name[e['block']]
        allc = dlib.projected(b, data.n)
        for j in e['kept']:
            cols.append((b, allc[j]))
            names.append(f"{e['block']} | {allc[j].display()}")
            owner.append(e['block'])
    nblocks = math.ceil(ROWFAC*len(cols)/PTS)
    out = dict(library_sha256=sha256(HERE/'d_library_frozen.json'), columns=len(cols), models=lib['models'])
    t0 = time.time()
    mats = {}
    for tag, seed in (('fit', 1), ('validation', 2)):
        r = np.random.default_rng(20261231+seed)
        rows, Y = label_rows(ps, data, r, nblocks)
        X = np.zeros((len(Y), len(cols)))
        start = 0
        for e in lib['blocks']:
            sel = [t for t in range(len(cols)) if owner[t] == e['block']]
            if sel:
                X[:, sel] = nr.block_rows(data, rows, by_name[e['block']], [cols[t][1] for t in sel])
        mats[tag] = (X, Y)
        say(f'{tag} rows {len(Y)} x {len(cols)} columns ({X.nbytes/2**30:.2f} GB)  [{time.time()-t0:.0f} s]')
    X, Y = mats['fit']
    res = fit(X, Y, names)
    res['rational_residual'] = rational_residual(X, Y, res)
    res['validation_residual'] = rational_residual(*mats['validation'], res)
    coef = res.pop('coefficients')
    say(f"least squares + pruning: {res['n_terms']} terms, residual {res['residual']:.1e}, rational {res['rational_residual']:.1e}, "
        f"validation {res['validation_residual']:.1e}")
    out['least_squares'] = res
    # LASSO once
    s = np.sqrt(np.mean(X**2, 0))
    s[s == 0] = 1
    Xs = X/s
    g = Xs.T@Xs/len(Y)
    v = Xs.T@Y/len(Y)
    lam = 1e-6*float(np.abs(v).max())
    t1 = time.time()
    L = lasso(g, v, lam, np.zeros(len(v)), 1e-8, 20000, 50)
    b_l = np.array(L['scaled_coefficients'])/s
    out['lasso'] = dict(lam=lam, converged=L['converged'], sweeps=L['sweeps'], kkt_normalized=L['kkt_normalized'],
                        selected=len(L['support']), residual=float(np.linalg.norm(X@b_l-Y)/np.linalg.norm(Y)),
                        validation_residual=float(np.linalg.norm(mats['validation'][0]@b_l-mats['validation'][1]) /
                                                  np.linalg.norm(mats['validation'][1])), seconds=time.time()-t1)
    say(f"LASSO: {out['lasso']}")
    # comparison with the canonical form of Task C, block by block
    canon = {b['name']: t for b, t in nr.load(HERE/'results'/'translate_3D_n5.json', 5)}
    cmp_ = {}
    rngc = np.random.default_rng(20261232)
    dgeo = ct.Data(ps, 4, order=4)
    for e in lib['blocks']:
        b = by_name[e['block']]
        sel = [t for t in range(len(cols)) if owner[t] == e['block'] and coef[t] != 0]
        key = bk.orbit_key(b['monomial'])
        cb = next((nm for nm in canon if bk.orbit_key(next(x for x in bk.blocks() if x['name'] == nm)['monomial']) == key), None)
        blk = dgeo.blocks(b['fixed'], b['letters'], rngc, 40)
        fitted = sum(coef[t]*cols[t][1].values(blk) for t in sel) if sel else np.zeros(blk.rows)
        ref = sum(float(c)*col.values(blk) for c, col in canon[cb]) if cb else np.zeros(blk.rows)
        nref = float(np.linalg.norm(ref))
        cmp_[e['block']] = dict(in_frozen_formula=cb is not None, fitted_terms=len(sel),
                                canonical_terms=len(canon[cb]) if cb else 0,
                                relative_difference=float(np.linalg.norm(fitted-ref)/nref) if nref else float(np.linalg.norm(fitted)))
    out['comparison_with_C'] = cmp_
    worst = max(v['relative_difference'] for v in cmp_.values())
    say(f"comparison with the canonical form: worst block difference {worst:.1e}; terms fitted {sum(v['fitted_terms'] for v in cmp_.values())} "
        f"vs canonical {sum(v['canonical_terms'] for v in cmp_.values())}")
    write(HERE/'results'/'d_fit.json', out)


if __name__ == '__main__':
    main()
