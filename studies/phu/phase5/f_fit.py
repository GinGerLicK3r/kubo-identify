"""Phase 5 Task F: cross-check of the canonical correction by one named-level least-squares fit (one pruning pass) and
LASSO once, against the correction labels.

python f_fit.py library  -> f_library_frozen.json (commit before the fit), results/log_f_library.txt
python f_fit.py fit      -> results/f_fit.json, results/log_f_fit.txt

Library by rule: the energy factors found in Task C (the 12 blocks of the frozen correction, Phase 4b monomials over
(ε^γ − ε^ν)²) times the Phase 4b ordered named columns C2 of each block (translate.ordered_columns, projected like the
block). Reduction (guardrail 3): per energy factor, the columns are reduced to an independent spanning subset in the C2
order (census_tools.Span) on tensor-identity rows of the 3D n = 5 development models (PHU_F3, F4, D6), 3.5 rows per column;
then frozen and committed. Only then are they multiplied by the energy factor.
Fit rows: the correction labels (B1, correction.pair_coefficients with the weight difference) of the same models, random
(pair, letter assignment) blocks at 16 random points, 3.5 rows per column; a second, disjoint draw for validation.
Learner: fit_tools.fit (the Phase 2b/3b learner: least squares on RMS-scaled columns, one pruning pass at 1e-8, refit,
fractions with denominators <= 4000). LASSO: the collaborator's solver (discovery.sparse_solvers.lasso, unchanged), on the
same scaled columns, λ = 1e-6 × max |Xᵀ Y| / rows, once (Phase 4b settings).
Comparison: the fitted geometric coefficient of each energy factor against the canonical form of Task E (3D n = 6, and the
3D n = 5 elimination) on tensor-identity rows of 3D n = 6 (PHU_S6) and 3D n = 5.
"""
import itertools
import math
import sys
import time
import numpy as np
from common5 import HERE, RESULTS, models, build, read, write, sha256, log
import frozen5
frozen5.use('correction')
import census_tools as ct  # noqa: E402
import blocks as bk  # noqa: E402
import translate as tr  # noqa: E402
import named_result as nr  # noqa: E402
import correction as cr  # noqa: E402
from fit_tools import fit, rational_residual  # noqa: E402
from labels import jet_context, multisets  # noqa: E402
from qgeom.discovery.sparse_solvers import lasso  # noqa: E402

LIB = HERE/'f_library_frozen.json'
MODELS = ['PHU_F3', 'PHU_F4', 'PHU_D6']
PTS = 16
ROWFAC = 3.5


def run_library():
    fh = open(RESULTS/'log_f_library.txt', 'w')
    say = lambda s: log(s, fh)
    rng = np.random.default_rng(20261150)
    ps = [models()[c] for c in MODELS]
    data = ct.Data(ps, 4, order=4)
    out = dict(models=MODELS, grid=4, rowfac=ROWFAC, blocks=[])
    for b in bk.blocks():
        t0 = time.time()
        cols, _ = tr.ordered_columns(b, 5)
        nb = max(40, math.ceil(ROWFAC*len(cols)/data.pts))
        blk = data.blocks(b['fixed'], b['letters'], rng, nb)
        sp = ct.Span(blk.rows)
        acc, zero = sp.add_cols(cols, blk)
        out['blocks'].append(dict(block=b['name'], listed=len(cols), zero=len(zero), kept=[int(j) for j in acc],
                                  kept_columns=[cols[j].display() for j in acc], rows=blk.rows))
        say(f"  {b['name']}: {len(cols)} C2 columns ({len(zero)} zero) -> {len(acc)} independent; rows {blk.rows} "
            f"({blk.rows*len(cols)*8/2**20:.0f} MB)  [{time.time()-t0:.0f} s]")
        write(LIB, out)
    out['columns_listed'] = sum(e['listed'] for e in out['blocks'])
    out['columns_after_reduction'] = sum(len(e['kept']) for e in out['blocks'])
    write(LIB, out)
    say(f"library: {out['columns_listed']} listed, {out['columns_after_reduction']} after reduction; SHA-256 {sha256(LIB)}")


def label_rows(ps, ctxs, rng, nblocks):
    rows, Y = [], []
    cache = {}
    for _ in range(nblocks):
        m = int(rng.integers(len(ps)))
        n, d = ps[m]['bands'], ps[m]['dimension']
        prs = list(itertools.permutations(range(n), 2))
        pr = prs[rng.integers(len(prs))]
        ax = tuple(int(x) for x in rng.integers(0, d, 4))
        if (m, pr) not in cache:
            cache[(m, pr)] = cr.pair_coefficients(ctxs[m], pr[0], pr[1], 'difference', 2)[2]
        rows.append((m, pr[0], pr[1], ax))
        Y.append(cache[(m, pr)][..., ax[0], ax[1], list(multisets(d, 2)).index(tuple(sorted(ax[2:])))].real)
    return rows, np.concatenate(Y)


def run_fit():
    fh = open(RESULTS/'log_f_fit.txt', 'w')
    say = lambda s: log(s, fh)
    lib = read(LIB)
    say(f"library f_library_frozen.json SHA-256 {sha256(LIB)}: {lib['columns_after_reduction']} columns")
    by_name = {b['name']: b for b in bk.blocks()}
    ps = [models()[c] for c in lib['models']]
    rng = np.random.default_rng(20261151)
    k = rng.uniform(-np.pi, np.pi, (PTS, 3))
    data = nr.DataK(ps, k)
    ctxs = [jet_context(build(p), k, 3) for p in ps]
    cols, names, owner = [], [], []
    for e in lib['blocks']:
        b = by_name[e['block']]
        allc, _ = tr.ordered_columns(b, 5)
        for j in e['kept']:
            cols.append((b, allc[j]))
            names.append(f"{e['block']} | {allc[j].display()}")
            owner.append(e['block'])
    nblocks = math.ceil(ROWFAC*len(cols)/PTS)
    out = dict(library_sha256=sha256(LIB), columns=len(cols), models=lib['models'])
    t0 = time.time()
    mats = {}
    for tag, seed in (('fit', 2), ('validation', 3)):
        rows, Y = label_rows(ps, ctxs, np.random.default_rng(20261150+seed), nblocks)
        X = np.zeros((len(Y), len(cols)))
        for e in lib['blocks']:
            sel = [t for t in range(len(cols)) if owner[t] == e['block']]
            if sel:
                X[:, sel] = nr.block_rows(data, rows, by_name[e['block']], [cols[t][1] for t in sel])
            say(f"  {tag}: block {e['block']} done  [{time.time()-t0:.0f} s]")
        mats[tag] = (X, Y)
        say(f'{tag} rows {len(Y)} x {len(cols)} columns ({X.nbytes/2**30:.3f} GB)  [{time.time()-t0:.0f} s]')
    X, Y = mats['fit']
    res = fit(X, Y, names)
    res['rational_residual'] = rational_residual(X, Y, res)
    res['validation_residual'] = rational_residual(*mats['validation'], res)
    coef = res.pop('coefficients')
    say(f"least squares + pruning: {res['n_terms']} terms, residual {res['residual']:.1e}, rational {res['rational_residual']:.1e}, "
        f"validation {res['validation_residual']:.1e}")
    out['least_squares'] = res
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
    # comparison with the canonical forms of Task E
    canon = {n: {b['name']: t for b, t in nr.load(RESULTS/f'translate_3D_n{n}.json', n)} for n in (5, 6)}
    cmp_ = {}
    rngc = np.random.default_rng(20261152)
    for n, case in ((6, ['PHU_S6']), (5, MODELS)):
        dgeo = ct.Data([models()[c] for c in case], 4, order=4)
        for e in lib['blocks']:
            b = by_name[e['block']]
            sel = [t for t in range(len(cols)) if owner[t] == e['block'] and coef[t] != 0]
            blk = dgeo.blocks(b['fixed'], b['letters'], rngc, 40)
            fitted = sum(coef[t]*cols[t][1].values(blk) for t in sel) if sel else np.zeros(blk.rows)
            ref6 = sum(float(c)*col.values(blk) for c, col in canon[6].get(e['block'], []))
            ref5 = sum(float(c)*col.values(blk) for c, col in canon[5].get(e['block'], []))
            lt = sum(1 for t in range(len(cols)) if owner[t] == e['block'] and abs(b_l[t]) > 0)
            cmp_.setdefault(e['block'], {})[f'3D n = {n} rows'] = dict(
                fitted_terms=len(sel), lasso_terms=lt, canonical_terms_n6=len(canon[6].get(e['block'], [])),
                canonical_terms_n5=len(canon[5].get(e['block'], [])),
                fit_vs_canonical_n6=float(np.linalg.norm(fitted-ref6)/max(np.linalg.norm(ref6), 1e-300)),
                fit_vs_canonical_n5=float(np.linalg.norm(fitted-ref5)/max(np.linalg.norm(ref5), 1e-300)))
            # term-by-term identity with the canonical forms (same columns, same fractions)
        say(f'comparison on 3D n = {n} rows done')
    for e in lib['blocks']:
        fit_terms = {names[t['index']].split(' | ', 1)[1]: t['fraction'] for t in res['terms'] if owner[t['index']] == e['block']}
        for n in (5, 6):
            ref = {col.display(): str(c) for c, col in canon[n].get(e['block'], [])}
            cmp_[e['block']][f'term_by_term_equal_to_canonical_n{n}'] = fit_terms == ref
    out['comparison_with_E'] = cmp_
    out['lasso_selected_vs_E_terms'] = dict(lasso=out['lasso']['selected'], least_squares=res['n_terms'],
                                           canonical_n6=sum(len(t) for t in canon[6].values()),
                                           canonical_n5=sum(len(t) for t in canon[5].values()))
    write(RESULTS/'f_fit.json', out)
    say(f"summary: {out['lasso_selected_vs_E_terms']}")


if __name__ == '__main__':
    dict(library=run_library, fit=run_fit)[sys.argv[1]]()
