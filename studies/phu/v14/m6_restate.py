"""v14 migration, Task M6: the old-Λ terms of the frozen Phase 2b C4 and of the Phase 2 order-q⁴ fits, restated by exact rewriting.

python m6_restate.py 2b    (frozen C4 of studies/phu/intraband_index)  -> results/m6_C4.json
python m6_restate.py 2     (frozen F^(4) of studies/phu/intraband)     -> results/m6_F4.json

Identities (conventions v14 Section 6), contracted with the momenta of the formula:
  Re[Q_{h,klm}] q^h q^k q^l q^m = Λ_hklm q^h q^k q^l q^m,
  Re[Q_{k,lmj}] q^k q^l q^m = (Λ_klmj + ¼(∂_j∂_l g_mk − ∂_l∂_m g_jk)) q^k q^l q^m,
  Re[Q_{x,xxx}] = Λ_xxxx,   Re[Q_{x,xxy}] = Λ_xxxy + ¼(∂_x∂_y g_xx − ∂_x∂_x g_xy).
The frozen coefficients are not changed: an old-Λ column keeps its coefficient on the kurtosis column, and the g pieces are added to
the coefficients of the ∂³g columns already in the formula. No fit, no library: the frozen columns are evaluated on development
models and the restated value is compared with the frozen value. The kurtosis form is added to the column evaluator here only.
"""
import dataclasses
import json
import signal
import sys
import time
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
start = time.time()
signal.signal(signal.SIGALRM, lambda *_: sys.exit('STOPPED at the 280 s limit'))
signal.alarm(280)


def say(*a):
    print(f'[{time.time()-start:.0f} s]', *a, flush=True)


def phase2b():
    sys.path.insert(0, str(HERE.parent/'intraband_index'))
    import qgeom.geometry.index_library as il
    import fit as F
    from common import HERE as STUDY, read
    il.FORMS['Kurtosis'] = il.FORMS['Lambda']
    freeze = read(STUDY/'results'/'selection_freeze_C4.json')
    fractions = {t['code']: Fraction(t['fraction']) for t in read(STUDY/'results'/'fit_C4.json')['pruned']['terms']}
    support = freeze['support']
    beta = np.asarray(freeze['beta'], float)
    beta = beta[support] if len(beta) != len(support) else beta
    every = F.frozen_columns(4)
    cols = [every[i] for i in support]
    codes = [c.code for c in cols]

    def renamed(c):
        rep = lambda part: tuple(((('Kurtosis', f[1]) if f[0] == 'Lambda' else f), gs) for f, gs in part)
        return dataclasses.replace(c, pattern=(rep(c.pattern[0]), rep(c.pattern[1])))
    new_cols = [renamed(c) if 'Lambda' in c.code else c for c in cols]
    src = 'Delta*di_epsV | dh_Lambda_h,hhj [sym]'
    a, b = 'Delta*di_epsV | dhhh_g_hj [sym]', 'Delta*di_epsV | dhhj_g_hh [sym]'
    new_beta = beta.copy()
    new_beta[codes.index(a)] -= beta[codes.index(src)]/4
    new_beta[codes.index(b)] += beta[codes.index(src)]/4
    frac = dict(fractions)
    frac[a] -= fractions[src]/4
    frac[b] += fractions[src]/4
    rational = np.array([float(frac[c]) for c in codes])
    out = dict(terms=len(cols), coefficients={k: dict(frozen_column=str(fractions[k]), restated_column=str(frac[k]),
                                                      frozen_written=str(fractions[k]/2), restated_written=str(frac[k]/2)) for k in (a, b)},
               rank4_columns=[c for c in codes if 'Lambda' in c], models={})
    for p in F.all_models().values():
        d = p['dimension']
        block = F.model_block(p, 4, cols)
        model = F.TwoEnergyModel(p)
        k = F.grid(F.CONFIG['grids'][str(d)], d).reshape(-1, d)
        rows = F.components(d, 4, cols[0].parity)
        X2 = F.design_matrix(new_cols, F.index_context(model, k), rows)
        frozen = (block['X']@beta).real
        scale = np.abs(frozen).max()
        rec = dict(d=d, frozen_against_label=float(np.linalg.norm(frozen-block['y'].real)/np.linalg.norm(block['y'].real)),
                   restated_against_frozen=float(np.abs(X2.real@new_beta-frozen).max()/scale),
                   rational_restated_against_frozen=float(np.abs(X2.real@rational-frozen).max()/scale))
        out['models'][p['case_id']] = rec
        say(p['case_id'], rec)
        json.dump(out, open(HERE/'results'/'m6_C4.json', 'w'), indent=1, ensure_ascii=False)
    return out


def phase2():
    sys.path.insert(0, str(HERE.parent/'intraband'))
    from common import HERE as STUDY, ROOT, grid, read, make_model
    from fit import library_columns, CONFIG
    from qgeom.geometry.projector_jets import model_jets, multi_indices
    from qgeom.geometry.intraband_library import intraband_context, design_matrix
    from qgeom.geometry.hermitian_forms import hermitian_form as hf
    models = read(ROOT/'configs/Q1_2B_T005.json')['models']
    out = dict(targets={}, models={})
    frozen = {}
    for t in ('n4_xx', 'n4_xy', 'n4_yy'):
        fz = read(STUDY/'results'/f'selection_freeze_{t}_main.json')
        cols = library_columns(CONFIG['targets'][t]['library'], 'main')
        names = [c.name for c in cols]
        assert names == fz['names']
        beta = np.asarray(fz['pruned_beta'], float)
        new = {n: b for n, b in zip(names, beta) if b}
        changes = {}
        rank4 = []
        for n, b in list(new.items()):
            if 'Lambda' not in n:
                continue
            energy, form = n.split(' | ')
            rank4.append(n)
            if form == 'dx_Lambda_x,xxy':
                for g, s in (('dxdxdy_g_xx', .25), ('dxdxdx_g_xy', -.25)):
                    key = f'{energy} | {g}'
                    changes.setdefault(key, [new.get(key, 0.), None])
                    new[key] = new.get(key, 0.)+s*b
                    changes[key][1] = new[key]
            assert form in ('Lambda_x,xxx', 'Lambda_x,xxy', 'dx_Lambda_x,xxx', 'dx_Lambda_x,xxy', 'dy_Lambda_x,xxx'), form
        frozen[t] = (cols, names, beta, new, rank4)
        out['targets'][t] = dict(rank4_terms={n: float(new[n]) for n in rank4}, changed_g_coefficients=changes)
    for p in models[:6]:
        model = make_model(p)
        k = grid(64).reshape(-1, 2)
        jets = model_jets(model, k, {}, multi_indices(2, 5))
        e, u = np.linalg.eigh(jets[()])
        ctx = intraband_context(e, u, jets)
        rec = {}
        for t, (cols, names, beta, new, rank4) in frozen.items():
            by = dict(zip(names, cols))
            val = design_matrix(cols, ctx)@beta
            res = 0
            for n, b in new.items():
                c = by[n]
                if 'Lambda' in n:
                    blk = c.geometry[0]
                    der = tuple(blk.derivative)
                    x = c.energy[0].evaluate(ctx)*c.energy[1].evaluate(ctx)*hf('Kurtosis', ctx['pj'], blk.indices, der)
                    res = res+b*x
                else:
                    res = res+b*c.evaluate(ctx)
            rec[t] = float(np.abs(res-val).max()/np.abs(val).max())
        out['models'][p['case_id']] = rec
        say(p['case_id'], rec)
        json.dump(out, open(HERE/'results'/'m6_F4.json', 'w'), indent=1, ensure_ascii=False)
    return out


result = dict(p2b=phase2b, p2=phase2)['p'+sys.argv[1]]()
say('done')
